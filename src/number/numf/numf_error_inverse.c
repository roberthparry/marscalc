/**
 * @file numf_error_inverse.c
 * @brief Native real inverse-error work with staged residual certification.
 *
 * Halley refinement locates a positive root using a seed only. Final acceptance instead encloses
 * the original target's forward residual and a monotone derivative lower bound on a small root
 * neighbourhood. Complementary probabilities stay direct in the tails. Non-finite endpoints are
 * rejected; the numc module owns non-real continuation, while the value layer owns publication.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMF_NORMAL_INTERNAL_ACCESS
#include "numf_normal.h"
#define MARS_NUMF_ERROR_INVERSE_INTERNAL_ACCESS
#include "numf_error_inverse.h"
#define MARS_ERROR_INVERSE_GRID_ACCESS
#include "numf_error_inverse_data.h"

typedef struct {
    numf_t *value;
    bool complement;
    bool negative;
} inverse_profile_t;

/* On |r|<=.36 the omitted degree-eighteen tail is below2^-78. Nine paired steps
 * retain ample room inside the enclosing native error allowance while shortening both chains. */
long double numf_exponential_native_reduced(long double argument, long exponent)
{
    long double squared = argument * argument, even = 0, odd = 0;
    for (unsigned pair = 9; pair; --pair) {
        unsigned index = 2 * (pair - 1);
        even = inverse_exponential_coefficients[index] + squared * even;
        odd = inverse_exponential_coefficients[index + 1] + squared * odd;
    }
    long double value = even + argument * odd;
    if (exponent >= -1022 && exponent <= 1023) {
        uint64_t bits = (uint64_t)(exponent + 1023) << 52;
        double scale;
        memcpy(&scale, &bits, sizeof(scale));
        return value * scale;
    }
    return ldexpl(value, (int)exponent);
}

static long double native_exponential_square(long double point)
{
    long double square = point * point;
    long exponent = (long)(-square * 1.44269504088896340736L - .5L);
    long double ln2 = (long double)QF_LN2.hi + (long double)QF_LN2.lo;
    long double argument = -square - exponent * ln2;
    return fabsl(argument) <= .36L ? numf_exponential_native_reduced(argument, exponent) : 0;
}

/* Positive Stieltjes convergents alternate around erfcx(x); the adjacent gap bounds
 * truncation independently of an asymptotic assumption. Positive numerator/denominator
 * recurrence accumulates at most8*N native relative units. Square/range reduction and
 * reduced exponential work fit8*x*x+32 more units in every host mode. */
static long double native_complement(long double point, long double *exponential, long double *radius)
{
    unsigned terms = point >= 32 ? 10 : point >= 16 ? 12 : point >= 8 ? 16 : 20;
    long double previous_p = 1, p = point, previous_q = 0, q = 1;
    for (unsigned n = 1; n <= terms; ++n) {
        long double next_p = point * p + .5L * n * previous_p;
        long double next_q = point * q + .5L * n * previous_q;
        previous_p = p;
        previous_q = q;
        p = next_p;
        q = next_q;
    }
    long double upper = q / p, lower = previous_q / previous_p;
    long double factor = (long double)QF_SQRT1ONPI.hi + (long double)QF_SQRT1ONPI.lo;
    *exponential = native_exponential_square(point);
    long double normaliser = factor * *exponential;
    long double value = upper * normaliser;
    *radius = fabsl(upper - lower) * normaliser +
              fabsl(value) * (8 * point * point + 16 * terms + 128) * 0x1p-64L;
    return value;
}

/* Export only the centre/radius required by independent developer probes. */
bool numf_error_complement_native(long double input, long double *value, long double *radius)
{
    if (!value || !radius || value == radius || !(input >= 5) || input > 100)
        return false;
    long double exponential;
    *value = native_complement(input, &exponential, radius);
    return *value > 0 && isfinite(*value) && *radius > 0 && isfinite(*radius);
}

/* A tightly enclosed Halley correction avoids another full complementary evaluation.
 * D differs from the true central slope by at most eta relatively. The monotone residual
 * locates the root within K<1/(64*x). There |f''/f'|=2*x and f'''/f'=4*x*x-2
 * bound the cubic Halley remainder by32*(x*x+1)*K^3.
 * Capture, division and final native subtraction fit the additional four relative units. */
static int native_tail_correction(long double point, long double probability, bool negative,
                                   size_t precision, numf_t **result)
{
    long double exponential, error, forward = native_complement(point, &exponential, &error);
    if (!(forward > 0) || !(exponential > 0))
        return 0;
    long double factor = -((long double)QF_NEG_TWO_OVER_SQRT_PI.hi + (long double)QF_NEG_TWO_OVER_SQRT_PI.lo);
    long double slope = factor * exponential, residual = forward - probability;
    long double neighbourhood = 2 * (fabsl(residual) + error) / (point * forward);
    if (!(neighbourhood < 1 / (64 * point)))
        return 0;
    long double correction = -residual / (slope - point * residual);
    long double eta = (8 * point * point + 64) * 0x1p-64L;
    long double radius = 2 * error / slope + (2 * eta + 4 * 0x1p-64L) * fabsl(correction) +
                         32 * (point * point + 1) * neighbourhood * neighbourhood * neighbourhood +
                         4 * point * 0x1p-64L;
    point -= correction;
    radius *= 1 + 0x1p-50L;
    int exponent, radius_exponent;
    frexpl(point, &exponent);
    frexpl(radius, &radius_exponent);
    int accurate = exponent - 1 - radius_exponent;
    if (accurate <= (int)precision || accurate > 120)
        return 0;
    if (negative)
        point = -point;
    double high = (double)point, low = (double)(point - (long double)high);
    return numf_round_qfloat_interval((qfloat_t){high, low}, (unsigned)accurate, precision, result);
}

static int native_tail(long double probability, bool negative, size_t precision, numf_t **result)
{
    if (!(probability > 0) || probability > 0x1p-39L)
        return 0;
    bool double_seed = probability >= 0x1p-1000L;
    long double point;
    if (double_seed) {
        double logarithm = -log((double)probability) - .572364942924700087;
        point = sqrt(logarithm - .5 * log(logarithm));
    } else {
        long double logarithm = -logl(probability) - .572364942924700087L;
        point = sqrtl(logarithm - .5L * logl(logarithm));
    }
    if (!(point >= 5) || point > 100)
        return 0;
    long double factor = -((long double)QF_NEG_TWO_OVER_SQRT_PI.hi + (long double)QF_NEG_TWO_OVER_SQRT_PI.lo);
    if (double_seed) {
        double value = (double)point, target = (double)probability;
        for (unsigned iteration = 0; iteration < 1; ++iteration) {
            double residual = erfc(value) - target, slope = -1.12837916709551257390 * exp(-value * value);
            value -= residual / (slope + value * residual);
        }
        point = value;
        int status = native_tail_correction(point, probability, negative, precision, result);
        if (status)
            return status;
    }
    for (unsigned iteration = 0; iteration < (double_seed ? 1u : 2u); ++iteration) {
        long double exponential, error, forward = native_complement(point, &exponential, &error);
        long double residual = forward - probability, slope = -factor * exponential;
        long double correction = residual / (slope + point * residual);
        if (!isfinite(correction) || fabsl(correction) >= point / 8)
            return 0;
        point -= correction;
    }
    long double exponential, error, forward = native_complement(point, &exponential, &error);
    if (!(forward > 0))
        return 0;
    long double radius = (fabsl(forward - probability) + error) / (point * forward);
    if (!(radius < 1 / (16 * point)))
        return 0;
    int exponent, radius_exponent;
    frexpl(point, &exponent);
    frexpl(radius, &radius_exponent);
    int accurate = exponent - 1 - radius_exponent;
    if (accurate <= (int)precision || accurate > 120)
        return 0;
    if (negative)
        point = -point;
    double high = (double)point, low = (double)(point - (long double)high);
    return numf_round_qfloat_interval((qfloat_t){high, low}, (unsigned)accurate, precision, result);
}

/* Positive inverse-series coefficients have tail below2*(1.5*(16-centre_index))^(-N)<2^-81
 * on each nearest-centre interval. Generated320-bit arithmetic leaves coefficient uncertainty
 * far below the native capture. Weighted Horner/coefficients contribute below32 native units
 * relatively; the larger2^-58 interval includes their capture and the omitted analytic tail.
 * The origin row factors its exact zero coefficient, retaining a relative bound for tiny inputs. */
int numf_error_inverse_short(const numf_t *target, bool complement, size_t precision, numf_t **result)
{
    if (precision > 106)
        return 0;
    if (LDBL_MANT_DIG != 64 || precision > 53)
        return numf_error_inverse_pair(target, complement, precision, result);
    numf_view_t view;
    if (!numf_borrow(target, &view))
        return -1;
    if (view.count != 1 || 64u - (unsigned)__builtin_clzll(view.words[0]) > 53 ||
        view.scale < -16000 || view.scale > 2)
        return 0;
    long double original = ldexpl((long double)view.words[0], (int)view.scale);
    if (view.negative)
        original = -original;
    if (complement && (original <= 0 || original >= 2))
        return 0;
    long double input = complement ? 1 - original : original, absolute = fabsl(input);
    if (absolute == 0)
        return 0;
    if (absolute > .90625L) {
        long double probability = complement ? original > 1 ? 2 - original : original : 1 - absolute;
        return native_tail(probability, input < 0, precision, result);
    }
    if (view.scale < -900)
        return 0;
    long double normaliser = (long double)QF_SQRT_PI_OVER_TWO.hi + (long double)QF_SQRT_PI_OVER_TWO.lo;
    if (absolute < 0x1p-36L) {
        long double value = normaliser * input;
        /* This interval exceeds twice the existing grid radius. Native endpoint arithmetic has
         * another five guard bits; the admitted source scale keeps both endpoints normal in binary64. */
        if (precision == 53 && fegetround() == FE_TONEAREST) {
            long double radius = fabsl(value) * 0x1p-58L;
            double lower = (double)(value - radius), upper = (double)(value + radius);
            if (lower == upper) {
                *result = numf_capture_native_rounded(lower, precision);
                return *result ? 1 : -1;
            }
        }
        double high = (double)value, low = (double)(value - (long double)high);
        return numf_round_qfloat_interval((qfloat_t){high, low}, 60, precision, result);
    }
    unsigned row = (unsigned)(absolute * 16 + .5L);
    if (row >= 15)
        return 0;
    long double delta = absolute - (long double)row / 16;
    if (fabsl(delta) > .03125L)
        return 0;
    unsigned start = inverse_grid_offsets[row], end = inverse_grid_offsets[row + 1];
    unsigned terms = end - start, pairs = terms / 2;
    long double square = delta * delta;
    long double even = terms & 1 ? inverse_grid_coefficients[end - 1] : 0, odd = 0;
    for (unsigned pair = pairs; pair; --pair) {
        unsigned index = start + 2 * (pair - 1);
        even = inverse_grid_coefficients[index] + square * even;
        odd = inverse_grid_coefficients[index + 1] + square * odd;
    }
    long double point = even + delta * odd;
    if (input < 0)
        point = -point;
    double high = (double)point, low = (double)(point - (long double)high);
    return numf_round_qfloat_interval((qfloat_t){high, low}, 58, precision, result);
}

/* Two leading words retain a useful seed when the top word contains only a few significant bits. */
static double seed_double(const numf_t *source)
{
    numf_view_t view;
    if (!numf_borrow(source, &view) || !view.count)
        return 0;
    return numf_trial_value(&view);
}

static numf_t *inverse_seed(const inverse_profile_t *profile, size_t precision, bool *shortened)
{
    *shortened = false;
    numf_t *captured = numf_with_precision(profile->value, 53), *rounded = NULL;
    int status = captured ? numf_error_inverse_short(captured, profile->complement, 53, &rounded) : -1;
    if (!status)
        status = numf_error_inverse_pair(captured, profile->complement, 53, &rounded);
    numf_free(captured);
    if (status < 0)
        return NULL;
    if (status > 0) {
        numf_t *result = numf_with_precision(rounded, precision);
        numf_free(rounded);
        *shortened = result != NULL;
        return result;
    }
    if (!profile->complement) {
        const numf_t *factor = numf_constant_borrow(NUMF_CONST_SQRT_PI, precision);
        numf_t *product = factor ? numf_binary(profile->value, factor, NUMF_MULTIPLY, precision) : NULL;
        return numf_scaled_take(product, -1, false);
    }
    numf_t *logarithm = numf_eval_work(NUMF_LOG, profile->value, 64);
    if (!logarithm)
        return NULL;
    double q = seed_double(profile->value), l = seed_double(logarithm) + log(2.0 - q);
    numf_free(logarithm);
    double centre = 2.0 / (3.14159265358979323846 * .147) + .5 * l;
    double root = sqrt(centre * centre - l / .147);
    double square = centre >= 0 ? -l / (.147 * (root + centre)) : root - centre;
    double value = sqrt(square);
    if (!(value > 0) || !isfinite(value)) {
        errno = ERANGE;
        return NULL;
    }
    return numf_from_qfloat((qfloat_t){value, 0}, precision);
}

static int inverse_profile(const numf_t *target, bool complement, bool exact, size_t working,
                             inverse_profile_t *profile)
{
    numf_view_t view;
    if (!numf_borrow(target, &view))
        return -1;
    numf_t *one = numf_small(1, working), *two = complement ? numf_small(2, working) : NULL;
    numf_t *absolute = numf_scaled(target, 0, view.negative, working);
    int status = -1;
    if (!one || !absolute || (complement && !two))
        goto finish;
    int endpoint = numf_order(absolute, complement ? two : one);
    if ((complement && view.negative && view.count) || endpoint > 0) {
        errno = EDOM;
        goto finish;
    }
    if (endpoint == 0 || (complement && !view.count)) {
        errno = exact ? ERANGE : 0;
        status = exact ? -1 : 0;
        goto finish;
    }
    profile->negative = complement ? numf_order(absolute, one) > 0 : view.negative;
    if (complement && profile->negative) {
        if (!numf_replace(&absolute, numf_binary(two, absolute, NUMF_SUBTRACT, working)))
            goto finish;
    }
    numf_t *half = numf_scaled(one, -1, false, working);
    if (!half)
        goto finish;
    bool smaller = numf_order(absolute, half) <= 0;
    numf_free(half);
    profile->complement = complement ? smaller : !smaller;
    if (!smaller) {
        if (!numf_replace(&absolute, numf_binary(one, absolute, NUMF_SUBTRACT, working)))
            goto finish;
    }
    profile->value = absolute;
    absolute = NULL;
    status = 1;
finish:
    numf_free(one);
    numf_free(two);
    numf_free(absolute);
    return status;
}

static numf_t *inverse_derivative(const numf_t *point, size_t stage, bool complement)
{
    __int128 top = numf_top(point);
    size_t extra = top > 0 ? (size_t)(2 * top) : 0;
    if (stage > SIZE_MAX - 64 - extra) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t precision = stage / 2 + 64 + extra;
    numf_t *square = numf_binary(point, point, NUMF_MULTIPLY, precision);
    numf_t *negative = square ? numf_scaled(square, 0, true, precision) : NULL;
    numf_t *exponential = negative ? numf_eval_work(NUMF_EXP, negative, precision) : NULL;
    const numf_t *constant = exponential ? numf_constant_borrow(NUMF_CONST_2_SQRTPI, precision) : NULL;
    numf_t *derivative = constant ? numf_binary(constant, exponential, NUMF_MULTIPLY, precision) : NULL;
    numf_free(square);
    numf_free(negative);
    numf_free(exponential);
    if (complement && derivative && !numf_replace(&derivative, numf_scaled(derivative, 0, true, precision))) {
        numf_free(derivative);
        derivative = NULL;
    }
    return derivative;
}

static __int128 residual_radius(const numf_t *residual, const numf_t *forward, const numf_t *target,
                                 __int128 forward_error, __int128 target_error, size_t precision)
{
    __int128 a = numf_top(forward), b = numf_top(target);
    __int128 radius = (a > b ? a : b) - precision + 2;
    if (forward_error > radius)
        radius = forward_error;
    if (target_error > radius)
        radius = target_error;
    if (residual && numf_top(residual) > radius)
        radius = numf_top(residual);
    return radius + 2;
}

/* For delta<min(x/8,1/(8*x)), the derivative changes by less than a factor of two on
 * [x-delta,x+delta]. A power below one quarter of the independently evaluated central slope
 * is therefore a lower bound. A residual smaller than delta times that bound locates the unique
 * positive root inside the neighbourhood and supplies an absolute root enclosure. */
static int inverse_round(const numf_t *point, const numf_t *derivative, __int128 residual_error,
                           bool negative, size_t precision, numf_t **result)
{
    __int128 top = numf_top(point), slope = numf_top(derivative);
    if (top == INT64_MIN || slope == INT64_MIN)
        return 0;
    __int128 delta = (top < 0 ? top : -top) - 4;
    __int128 radius = residual_error - slope + 3;
    if (radius >= delta)
        return 0;
    numf_view_t view;
    if (!numf_borrow(point, &view))
        return -1;
    __int128 allowance = radius - top + view.precision;
    if (allowance > UINT_MAX)
        return 0;
    numf_t *rounded = NULL;
    int status = numf_round_relative(point, allowance < 0 ? 0 : (unsigned)allowance, precision, &rounded);
    if (status > 0 && negative && !numf_replace(&rounded, numf_scaled(rounded, 0, true, precision))) {
        numf_free(rounded);
        return -1;
    }
    if (status > 0)
        *result = rounded;
    return status;
}

static numf_t *inverse_forward(const numf_t *point, bool complement, size_t working,
                                size_t target, __int128 *error, numf_t **slope)
{
    numf_t *result = NULL;
    int status = numf_error_short(point, complement, working, &result);
    if (status < 0)
        return NULL;
    if (status > 0) {
        *error = numf_top(result) - working;
        *slope = inverse_derivative(point, target, complement);
        if (!*slope) {
            numf_free(result);
            return NULL;
        }
        return result;
    }
    return numf_error_slope_work(point, complement, working, target, error, slope);
}

/* Only a final monotone root enclosure may publish an answer; iteration agreement merely advances work. */
int numf_error_inverse_work(const numf_t *target, bool complement, bool exact, size_t working,
                                  size_t precision, numf_t **result)
{
    if (!target || !result || working < 32 || working <= precision || working > 65500 ||
        !num_precision_valid(working + 64) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t input;
    if (!numf_borrow(target, &input))
        return -1;
    if (!complement && !input.count) {
        *result = numf_with_precision(target, precision);
        return *result ? 1 : -1;
    }
    if (exact) {
        int short_result = numf_error_inverse_short(target, complement, precision, result);
        if (short_result)
            return short_result;
    }
    numf_t *one = complement ? numf_small(1, working) : NULL;
    if (complement && !one)
        return -1;
    bool unit = one && numf_order(target, one) == 0;
    numf_free(one);
    if (unit) {
        if (!exact)
            return 0;
        *result = numf_small(0, precision);
        return *result ? 1 : -1;
    }
    inverse_profile_t profile = {0};
    int status = inverse_profile(target, complement, exact, working + 64, &profile);
    if (status <= 0)
        return status;
    bool shortened = false;
    numf_t *point = inverse_seed(&profile, 96, &shortened);
    status = -1;
    if (!point)
        goto finish;
    if (exact && shortened && precision <= 106 && profile.complement) {
        status = numf_error_inverse_tail(profile.value, point, profile.negative, precision, result);
        if (status)
            goto finish;
        status = -1;
    }
    __int128 target_error = exact ? INT64_MIN : numf_top(target) - working + 1;
    size_t stage = 32;
    if (shortened) {
        stage = working;
        while (stage > 128)
            stage = (stage + 1) / 2;
    }
    for (;;) {
        size_t bits = stage + 64;
        if (!numf_replace(&point, numf_with_precision(point, bits)))
            goto finish;
        bool advanced = false;
        for (unsigned iteration = 0; iteration < 64; ++iteration) {
            __int128 error = 0;
            numf_t *values[6] = {0};
            values[0] = inverse_forward(point, profile.complement, bits, stage, &error, values + 2);
            values[1] = values[0] ? numf_binary(values[0], profile.value, NUMF_SUBTRACT, bits) : NULL;
            if (!values[1] || !values[2]) {
                numf_clear(values, 6);
                goto finish;
            }
            __int128 uncertainty = residual_radius(NULL, values[0], profile.value, error, target_error, bits);
            if (stage == working) {
                __int128 radius = residual_radius(values[1], values[0], profile.value, error, target_error, bits);
                status = inverse_round(point, values[2], radius, profile.negative, precision, result);
                if (status) {
                    numf_clear(values, 6);
                    goto finish;
                }
                status = -1;
            }
            if (numf_top(values[1]) <= uncertainty + 1) {
                numf_clear(values, 6);
                advanced = true;
                break;
            }
            values[3] = numf_binary(point, values[1], NUMF_MULTIPLY, bits);
            values[4] = values[3] ? numf_binary(values[2], values[3], NUMF_ADD, bits) : NULL;
            values[5] = values[4] ? numf_binary(values[1], values[4], NUMF_DIVIDE, bits) : NULL;
            if (!values[5]) {
                numf_clear(values, 6);
                goto finish;
            }
            numf_view_t correction;
            if (!numf_borrow(values[5], &correction)) {
                numf_clear(values, 6);
                goto finish;
            }
            if (numf_top(values[5]) >= numf_top(point) - 1 &&
                !numf_replace(values + 5, numf_scaled(point, -2, correction.negative, bits))) {
                numf_clear(values, 6);
                goto finish;
            }
            bool close = numf_top(values[5]) <= numf_top(point) - (__int128)stage - 4;
            numf_t *next = numf_binary(point, values[5], NUMF_SUBTRACT, bits);
            if (!next) {
                numf_clear(values, 6);
                goto finish;
            }
            close = close || numf_same_rounding(point, next);
            numf_free(point);
            point = next;
            numf_clear(values, 6);
            if (close) {
                advanced = true;
                break;
            }
        }
        if (!advanced) {
            errno = ERANGE;
            goto finish;
        }
        if (stage == working) {
            status = 0;
            goto finish;
        }
        stage = stage > working / 2 ? working : stage * 2;
    }
finish:
    numf_free(point);
    numf_free(profile.value);
    return status;
}
