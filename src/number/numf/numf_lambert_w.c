/**
 * @file numf_lambert_w.c
 * @brief Native real Lambert branches with original-source capture and residual root enclosures.
 *
 * Progressive Newton/Halley work selects points on either real branch of w*exp(w). A local interval stays
 * away from w=-1 and zero, where its derivative keeps its sign and is bounded below by one quarter
 * of the centre derivative. Explicit exponential, input and arithmetic radii certify final rounding.
 * Negative arguments first resolve the distance from -1/e before choosing a branch-point seed.
 * This numerical implementation contains no calls to a reference numerical engine.
 */
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"

typedef struct {
    numr_t source;
    size_t precision;
    bool lower;
    bool positive;
} request_t;

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static __int128 minimum(__int128 left, __int128 right)
{
    return left < right ? left : right;
}

static unsigned length(size_t value)
{
    return 64u - (unsigned)__builtin_clzll(value);
}

static numf_t *capture(const numr_t *source, size_t precision)
{
    numf_t *owned = NULL;
    const numf_t *borrowed = numr_float_operand(source, precision + 32, &owned);
    numf_t *result = borrowed ? numf_with_precision(borrowed, precision) : NULL;
    numf_free(owned);
    return result;
}

static unsigned __int128 grid_multiply(unsigned __int128 left, unsigned __int128 right)
{
    uint64_t a[2] = {(uint64_t)left, left >> 64}, b[2] = {(uint64_t)right, right >> 64}, product[4];
    num_integer_multiply_pair_span(product, a, b);
    return numf_series_pair_floor(product, 124);
}

/* W(z)/z=1-z+3*z*z/2-8*z*z*z/3+R, |R|<6*|z|^4 on |z|<2^-32. The normalised
 * polynomial's tail is below one Q124 unit. Truncated products, coefficients and any128-bit
 * source capture fit below sixteen more. Multiplying the original significand by both enclosing
 * factors retains relative precision for106-bit output without building intermediate owners. */
static int tiny_principal(const numr_t *source, size_t precision, numf_t **result)
{
    if (precision > 106)
        return 0;
    numf_t *owned = NULL;
    const numf_t *input = numr_float_operand(source, 128, &owned);
    numf_view_t view;
    if (!input || !numf_borrow(input, &view)) {
        numf_free(owned);
        return -1;
    }
    int status = 0;
    if (view.count == 1) {
        unsigned bits = 64u - (unsigned)__builtin_clzll(view.words[0]);
        __int128 top = (__int128)view.scale + bits;
        /* A representable source is separated from either rounding boundary by at least
         * 2^(top-p-2), whereas |W(z)-z|<2*z*z here. Capture uncertainty is smaller still. */
        if (bits <= precision && top <= -(__int128)precision - 4) {
            *result = numf_with_precision(input, precision);
            status = *result ? 1 : -1;
        } else if (view.scale >= -124 && top >= -60 && top <= -32) {
            unsigned __int128 argument = (unsigned __int128)view.words[0] << (unsigned)(view.scale + 124);
            unsigned __int128 square = grid_multiply(argument, argument);
            unsigned __int128 cubic = 8 * grid_multiply(square, argument) / 3;
            unsigned __int128 unit = (unsigned __int128)1 << 124;
            unsigned __int128 factor = view.negative ? unit + argument : unit - argument;
            factor += 3 * square / 2;
            factor = view.negative ? factor + cubic : factor - cubic;
            unsigned __int128 lower = factor - 32, upper = factor + 32;
            uint64_t low[2] = {(uint64_t)lower, lower >> 64}, high[2] = {(uint64_t)upper, upper >> 64};
            uint64_t input_words[2] = {view.words[0], 0}, lower_product[4], upper_product[4];
            num_integer_multiply_pair_span(lower_product, input_words, low);
            num_integer_multiply_pair_span(upper_product, input_words, high);
            status = numf_round_interval_words(lower_product, upper_product, 4, view.scale - 124,
                                              view.negative, precision, result);
        }
    }
    numf_free(owned);
    return status;
}

/* The negative real domain is decided with a source/constant radius, not a rounded comparison.
 * A symbolic exact branch point is an identity belonging to the public representation dispatcher. */
static bool magnitude_le_power(const numf_t *value, int64_t exponent)
{
    numf_view_t view;
    return numf_borrow(value, &view) && (numf_top(value) <= exponent ||
        (view.count == 1 && view.words[0] == 1 && view.scale == exponent));
}

static int branch_distance(const numr_t *source, size_t *guard)
{
    for (size_t bits = 160;; bits = bits > 32736 ? 65472 : bits * 2) {
        numf_t *target = capture(source, bits);
        /* A quarter-sized capture, including its rounding radius, is separated from -1/e.
         * The derivative conditioning is bounded on both corresponding real branches. */
        if (target && magnitude_le_power(target, -2)) {
            numf_free(target);
            *guard = 0;
            return 1;
        }
        const numf_t *boundary = numf_constant_borrow(NUMF_CONST_NEG_INV_E, bits + 32);
        numf_t *distance = target && boundary ? numf_binary(target, boundary, NUMF_SUBTRACT, bits) : NULL;
        numf_view_t view;
        bool ok = distance && numf_borrow(distance, &view);
        __int128 top = distance ? numf_top(distance) : INT64_MIN;
        __int128 scale = target ? maximum(numf_top(target), 0) : 0;
        bool resolved = ok && top > scale - bits + 12;
        bool negative = ok && view.negative;
        numf_free(target);
        numf_free(distance);
        if (!ok)
            return -1;
        if (resolved) {
            if (negative) {
                errno = EDOM;
                return -1;
            }
            /* The root conditioning loses half the branch-distance exponent. The independent
             * base guards already cover seed/capture arithmetic; padding this loss again
             * only widens every moderate negative call without strengthening its certificate. */
            *guard = top < 0 ? (size_t)((-top + 1) / 2) : 0;
            return 1;
        }
        if (bits == 65472)
            break;
    }
    errno = ERANGE;
    return -1;
}

static bool trial_double(const numf_view_t *source, double *result)
{
    if (!source->count)
        return false;
    __int128 scale = (__int128)source->scale + 64 * (source->count - 1);
    if (scale < -900 || scale > 900)
        return false;
    *result = numf_trial_value(source);
    return true;
}

/* Binary64 supplies only a trial point. Every accepted digit still follows the native residual
 * enclosure, including under directed host rounding and after recapturing a wider original. */
static int native_seed(const numf_view_t *source, bool lower, size_t working, numf_t **result)
{
    int saved = errno;
    double target;
    if (!trial_double(source, &target))
        return 0;
    double distance = 1 + 2.71828182845904523536 * target, point;
    if (target < 0 && distance < 0x1p-20) {
        errno = saved;
        return 0;
    }
    if (target < 0 && distance < .25)
        point = -1 + (lower ? -1 : 1) * sqrt(2 * distance);
    else if (lower) {
        point = log(-target);
        point -= log(-point);
    } else if (target < 1)
        point = target;
    else {
        point = log1p(target);
        if (point > 1)
            point -= log(point);
    }
    bool valid = true;
    for (unsigned iteration = 0; iteration < 12; ++iteration) {
        double exponential = exp(point), offset = point + 1;
        double residual = point * exponential - target;
        double derivative = exponential * offset - (point + 2) * residual / (2 * offset);
        double correction = residual / derivative, next = point - correction;
        valid = isfinite(next) && (lower ? next < -1 : next > -1) &&
                (target < 0 ? next < 0 : next > 0);
        if (!valid)
            break;
        point = next;
        if (fabs(correction) <= 4 * DBL_EPSILON * fabs(point))
            break;
    }
    errno = saved;
    if (!valid)
        return 0;
    *result = numf_from_qfloat((qfloat_t){point, 0}, working);
    return *result ? 1 : -1;
}

static numf_t *seed(const numf_t *target, bool lower, size_t working)
{
    numf_view_t view;
    if (!numf_borrow(target, &view))
        return NULL;
    numf_t *v[6] = {0}, *result = NULL;
    int native = native_seed(&view, lower, working, &result);
    if (native)
        return result;
    if (view.negative) {
        const numf_t *e = numf_constant_borrow(NUMF_CONST_E, working + 32);
        v[0] = e ? numf_binary(target, e, NUMF_MULTIPLY, working) : NULL;
        v[1] = v[0] ? numf_with_long(v[0], 1, NUMF_ADD, working) : NULL;
        if (!v[1])
            goto finish;
        if (numf_top(v[1]) <= -2) {
            v[2] = numf_scaled(v[1], 1, false, working);
            v[3] = v[2] ? numf_sqrt(v[2], working) : NULL;
            if (v[3] && lower)
                v[3] = numf_scaled_take(v[3], 0, true);
            result = v[3] ? numf_with_long(v[3], -1, NUMF_ADD, working) : NULL;
        } else if (lower) {
            v[2] = numf_scaled(target, 0, true, working);
            v[3] = v[2] ? numf_eval_work(NUMF_LOG, v[2], working) : NULL;
            v[4] = v[3] ? numf_scaled(v[3], 0, true, working) : NULL;
            v[5] = v[4] ? numf_eval_work(NUMF_LOG, v[4], working) : NULL;
            result = v[5] ? numf_binary(v[3], v[5], NUMF_SUBTRACT, working) : NULL;
        } else
            result = numf_with_precision(target, working);
    } else if (numf_top(target) <= -1)
        result = numf_with_precision(target, working);
    else {
        v[0] = numf_eval_work(NUMF_LOG1P, target, working);
        if (v[0] && numf_top(v[0]) >= 1) {
            v[1] = numf_eval_work(NUMF_LOG, v[0], working);
            result = v[1] ? numf_binary(v[0], v[1], NUMF_SUBTRACT, working) : NULL;
        } else {
            result = v[0];
            v[0] = NULL;
        }
    }
finish:
    numf_clear(v, 6);
    return result;
}

/* Reduced exponential recurrence error is bounded by128*q*q relative work units; the shared paired
 * allowance is14+bit_length(q), with at most seven small-argument reconstructions. Binary ln(2)
 * reduction reserves top(w)+8 input guards separately. This larger bound includes their arithmetic
 * and coefficient captures, as well as the final product by w and derivative construction. */
static __int128 exponential_radius_bits(const numf_t *w, size_t working)
{
    return 32 + maximum(numf_top(w), 0) + 2 * length(working);
}

/* F(t)=t*exp(t) has F'(t)>=1 for every t>=0. If the enclosed residual is below z/4,
 * then F(t)>z/2 throughout the segment from w to the unique non-negative root, and
 * F'(t)>F(t)>z/2 there too. This global bound avoids constructing a final slope owner. */
static int certify_positive(const numf_t *w, const numf_t *target, const numf_t *value,
                            const numf_t *residual, size_t precision, numf_t **result)
{
    size_t working = numf_precision(w);
    __int128 top = numf_top(w), target_top = numf_top(target);
    __int128 allowance = exponential_radius_bits(w, working);
    if (top == INT64_MIN || target_top == INT64_MIN || (__int128)working <= allowance + 8)
        return 0;
    __int128 radius = maximum(numf_top(residual), numf_top(value) - working + allowance);
    radius = maximum(radius, target_top - working + 3) + 2;
    if (radius >= target_top - 4)
        return 0;
    __int128 lower = maximum(0, target_top - 3);
    __int128 bits = radius - lower - top + working;
    return bits > UINT_MAX ? 0 : numf_round_relative(w, bits < 0 ? 0 : (unsigned)bits, precision, result);
}

/* Quarter-sized captures imply |z|<33/128 even after source uncertainty. Since e<11/4,
 * F(-1/2)<-33/128 and F(-2)<-33/128. Principal roots therefore lie above -1/2, where
 * F'>1/4. Lower roots lie below -2; if R<|z|/4, the complete root segment has
 * |F'|=|F|*(1-1/|t|)>|z|/4. These global bounds avoid a final derivative owner. */
static int certify_negative(const request_t *request, const numf_t *w, const numf_t *target,
                            const numf_t *value, const numf_t *residual, numf_t **result)
{
    if (!magnitude_le_power(target, -2) ||
        (request->lower ? numf_top(w) < 2 : !magnitude_le_power(w, -1)))
        return 0;
    size_t working = numf_precision(w);
    __int128 top = numf_top(w), target_top = numf_top(target);
    __int128 allowance = exponential_radius_bits(w, working);
    if (top == INT64_MIN || target_top == INT64_MIN || (__int128)working <= allowance + 8)
        return 0;
    __int128 radius = maximum(numf_top(residual), numf_top(value) - working + allowance);
    radius = maximum(radius, target_top - working + 3) + 2;
    if (request->lower && radius >= target_top - 4)
        return 0;
    __int128 lower = request->lower ? target_top - 4 : -2;
    __int128 bits = radius - lower - top + working;
    return bits > UINT_MAX ? 0 : numf_round_relative(w, bits < 0 ? 0 : (unsigned)bits,
                                                   request->precision, result);
}

/* G(t)=t-z*exp(-t) has G'(t)=1+z*exp(-t)>=1 for every real t when z>0. Its
 * residual therefore bounds root distance globally, without constructing a wide slope product.
 * G(w)/(1+w) equals the original F(w)/F'(w), so the ordinary trial corrections remain valid. */
static int certify_normalised(const numf_t *w, const numf_t *value, const numf_t *residual,
                              size_t precision, unsigned padding, numf_t **result)
{
    size_t working = numf_precision(w);
    __int128 top = numf_top(w), value_top = numf_top(value);
    __int128 allowance = exponential_radius_bits(w, working) + padding;
    if (top == INT64_MIN || (__int128)working <= allowance + 8)
        return 0;
    __int128 radius = maximum(numf_top(residual), value_top - working + allowance);
    radius = maximum(radius, maximum(top, value_top) - working + 4) + 2;
    __int128 bits = radius - top + working;
    return bits > UINT_MAX ? 0 : numf_round_relative(w, bits < 0 ? 0 : (unsigned)bits, precision, result);
}

/* For d=old-next, z*exp(-next)=z*exp(-old)*(1+d+d*d/2+R), |R|<2*|d|^3
 * when |d|<1/8. The test places that omitted tail below the existing exponential radius.
 * Four additional powers cover propagation of the old radius, rounded products/additions and
 * a possible adjacent-binade change. Exact close-point subtraction retains the actual update,
 * rather than assuming its unrounded trial correction. The same global G' bound certifies it. */
static int certify_transported(const numf_t *old, const numf_t *next, const numf_t *value,
                               size_t precision, numf_t **result)
{
    size_t working = numf_precision(next);
    numf_t *v[6] = {numf_binary(old, next, NUMF_SUBTRACT, working)};
    int status = -1;
    if (!v[0])
        goto finish;
    __int128 top = numf_top(v[0]);
    __int128 allowance = exponential_radius_bits(next, working);
    if (top == INT64_MIN || top >= -3 || 3 * top + 8 > -(__int128)working + allowance) {
        status = 0;
        goto finish;
    }
    v[1] = numf_binary(v[0], v[0], NUMF_MULTIPLY, working);
    v[1] = numf_scaled_take(v[1], -1, false);
    v[2] = v[1] ? numf_binary(v[0], v[1], NUMF_ADD, working) : NULL;
    v[3] = v[2] ? numf_with_long(v[2], 1, NUMF_ADD, working) : NULL;
    v[4] = v[3] ? numf_binary(value, v[3], NUMF_MULTIPLY, working) : NULL;
    v[5] = v[4] ? numf_binary(next, v[4], NUMF_SUBTRACT, working) : NULL;
    if (v[5])
        status = certify_normalised(next, v[4], v[5], precision, 4, result);
finish:
    numf_clear(v, 6);
    return status;
}

/* For |h|<=min(|w|/2,|w+1|/2,1/2), exp(w+h)/exp(w)>1/2 and
 * |w+1+h|>=|w+1|/2. The centre derivative is itself enclosed below before use. */
static int certify(const numf_t *w, const numf_t *target, const numf_t *value,
                   const numf_t *residual, const numf_t *offset, const numf_t *derivative,
                   size_t precision, numf_t **result)
{
    size_t working = numf_precision(w);
    __int128 top = numf_top(w), offset_top = numf_top(offset), derivative_top = numf_top(derivative);
    if (top == INT64_MIN || offset_top == INT64_MIN || derivative_top == INT64_MIN)
        return 0;
    __int128 allowance = exponential_radius_bits(w, working);
    if ((__int128)working <= allowance + 8)
        return 0;
    __int128 radius = maximum(numf_top(residual), numf_top(value) - working + allowance);
    radius = maximum(radius, numf_top(target) - working + 3) + 2;
    __int128 lower = derivative_top - 2;
    __int128 local = minimum(minimum(top - 2, offset_top - 2), -1);
    if (radius - lower >= local - 2)
        return 0;
    __int128 root_radius = radius - lower + 2;
    __int128 bits = root_radius - top + working;
    return bits > UINT_MAX ? 0 : numf_round_relative(w, bits < 0 ? 0 : (unsigned)bits, precision, result);
}

static numf_t *newton_step(const numf_t *w, const numf_t *residual, const numf_t *offset,
                          const numf_t *derivative, size_t working)
{
    (void)w;
    (void)offset;
    return numf_binary(residual, derivative, NUMF_DIVIDE, working);
}

static numf_t *halley_step(const numf_t *w, const numf_t *residual, const numf_t *offset,
                          const numf_t *derivative, size_t working)
{
    numf_t *v[5] = {numf_with_long(w, 2, NUMF_ADD, working)};
    v[1] = v[0] ? numf_binary(v[0], residual, NUMF_MULTIPLY, working) : NULL;
    v[2] = v[1] ? numf_scaled(offset, 1, false, working) : NULL;
    v[3] = v[2] ? numf_binary(v[1], v[2], NUMF_DIVIDE, working) : NULL;
    v[4] = v[3] ? numf_binary(derivative, v[3], NUMF_SUBTRACT, working) : NULL;
    numf_t *result = v[4] ? numf_binary(residual, v[4], NUMF_DIVIDE, working) : NULL;
    numf_clear(v, 5);
    return result;
}

/* A binary64 curvature is sufficient for a cubic trial from a short seed: its uncertainty multiplies
 * the squared Newton correction. It never certifies digits. Wider work and near-branch points retain
 * full native Halley curvature; the same residual enclosure accepts either kind of trial point. */
static numf_t *short_cubic_step(const numf_t *w, const numf_t *residual, const numf_t *offset,
                               const numf_t *derivative, size_t working)
{
    numf_view_t view;
    if (!numf_borrow(w, &view))
        return NULL;
    double point;
    if (!trial_double(&view, &point) || fabs(point + 1) < .0625)
        return halley_step(w, residual, offset, derivative, working);
    double curvature = (point + 2) / (2 * (point + 1));
    int64_t scale;
    bool negative;
    uint64_t word = numf_double_parts(curvature, &scale, &negative);
    numf_view_t coefficient = {.words = &word, .count = word != 0, .precision = 53,
                               .scale = scale, .negative = negative};
    numf_t *v[3] = {numf_binary(residual, derivative, NUMF_DIVIDE, working)};
    v[1] = v[0] ? numf_binary(v[0], v[0], NUMF_MULTIPLY, working) : NULL;
    numf_view_t square;
    v[2] = v[1] && numf_borrow(v[1], &square) ?
        numf_binary_views(&square, &coefficient, NUMF_MULTIPLY, working) : NULL;
    numf_t *result = v[2] ? numf_binary(v[0], v[2], NUMF_ADD, working) : NULL;
    numf_clear(v, 3);
    return result;
}

typedef numf_t *(*step_function_t)(const numf_t *, const numf_t *, const numf_t *, const numf_t *, size_t);

typedef struct {
    step_function_t step;
    size_t initial_stage;
    size_t guards;
    bool polish;
    bool normalised;
} work_policy_t;

static const work_policy_t policies[] = {
    {newton_step,      53,  72, true,  false},
    {short_cubic_step, 53, 112, false, true },
    {halley_step,      53, 128, false, false}
};

static int solve(const request_t *request, size_t guard, size_t goal, numf_t **result)
{
    const work_policy_t *policy = policies + (request->precision > 64) + (request->precision > 106);
    size_t stage = guard + 32 > policy->initial_stage ? guard + 32 : policy->initial_stage;
    if (goal < stage)
        goal = stage;
    numf_t *w = NULL;
    int status = -1;
    for (;;) {
        if (stage > 65376 - guard) {
            errno = ERANGE;
            goto finish;
        }
        size_t working = stage + guard + policy->guards;
        numf_t *target = capture(&request->source, working);
        if (!target)
            goto finish;
        if (!w)
            w = seed(target, request->lower, working);
        else if (!numf_replace(&w, numf_with_precision(w, working))) {
            numf_free(target);
            goto finish;
        }
        if (!w) {
            numf_free(target);
            goto finish;
        }
        bool advanced = false, polished = false;
        for (unsigned iteration = 0; iteration < 128; ++iteration) {
            bool normalised = policy->normalised && request->positive && numf_top(w) <= 12;
            numf_t *opposite = normalised ? numf_scaled(w, 0, true, working) : NULL;
            numf_t *v[7] = {normalised && !opposite ? NULL :
                numf_eval_work(NUMF_EXP, normalised ? opposite : w, working)};
            numf_free(opposite);
            v[1] = v[0] ? numf_binary(normalised ? target : w, v[0], NUMF_MULTIPLY, working) : NULL;
            v[2] = v[1] ? numf_binary(normalised ? w : v[1], normalised ? v[1] : target,
                                     NUMF_SUBTRACT, working) : NULL;
            if (v[2] && working >= request->precision + 16) {
                status = request->positive ?
                    (normalised ? certify_normalised(w, v[1], v[2], request->precision, 0, result) :
                                  certify_positive(w, target, v[1], v[2], request->precision, result)) :
                    certify_negative(request, w, target, v[1], v[2], result);
                if (status) {
                    numf_clear(v, 7);
                    numf_free(target);
                    goto finish;
                }
                status = -1;
            }
            v[3] = v[2] ? numf_with_long(w, 1, NUMF_ADD, working) : NULL;
            v[4] = v[3] && !normalised ? numf_binary(v[0], v[3], NUMF_MULTIPLY, working) : NULL;
            const numf_t *derivative = normalised ? v[3] : v[4];
            if (!derivative || numf_top(derivative) == INT64_MIN) {
                if (derivative)
                    errno = ERANGE;
                numf_clear(v, 7);
                numf_free(target);
                goto finish;
            }
            if (!normalised && working >= request->precision + 16) {
                status = certify(w, target, v[1], v[2], v[3], v[4], request->precision, result);
                if (status) {
                    numf_clear(v, 7);
                    numf_free(target);
                    goto finish;
                }
                status = -1;
            }
            v[5] = policy->step(w, v[2], v[3], derivative, working);
            numf_view_t correction;
            if (!v[5] || !numf_borrow(v[5], &correction)) {
                numf_clear(v, 7);
                numf_free(target);
                goto finish;
            }
            bool close = numf_top(v[5]) <= numf_top(w) - stage - 6;
            __int128 local = minimum(minimum(numf_top(w) - 2, numf_top(v[3]) - 2), -1);
            if (numf_top(v[5]) > local) {
                uint64_t one = 1;
                if (local < INT64_MIN || local > INT64_MAX ||
                    !numf_replace(v + 5, numf_from_words(&one, 1, (int64_t)local,
                                                        correction.negative, working))) {
                    if (local < INT64_MIN || local > INT64_MAX)
                        errno = EOVERFLOW;
                    numf_clear(v, 7);
                    numf_free(target);
                    goto finish;
                }
            }
            v[6] = numf_binary(w, v[5], NUMF_SUBTRACT, working);
            if (!v[6]) {
                numf_clear(v, 7);
                numf_free(target);
                goto finish;
            }
            if (normalised && working >= request->precision + 16) {
                status = certify_transported(w, v[6], v[1], request->precision, result);
                if (status) {
                    numf_clear(v, 7);
                    numf_free(target);
                    goto finish;
                }
                status = -1;
            }
            close |= numf_same_rounding(w, v[6]);
            numf_free(w);
            w = v[6];
            v[6] = NULL;
            numf_clear(v, 7);
            if (close) {
                if (policy->polish && !polished && (__int128)working >= request->precision +
                    exponential_radius_bits(w, working) + 4) {
                    polished = true;
                    continue;
                }
                advanced = true;
                break;
            }
        }
        numf_free(target);
        if (!advanced) {
            errno = ERANGE;
            goto finish;
        }
        if (stage == goal) {
            status = 0;
            goto finish;
        }
        stage = stage > goal / 2 ? goal : stage * 2;
    }
finish:
    numf_free(w);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    size_t guard = 0;
    if (numr_sign(&request->source) < 0 && branch_distance(&request->source, &guard) < 0)
        return NULL;
    for (size_t extra = 64; extra <= 16384; extra *= 2) {
        if (request->precision > 65376 - guard - extra) {
            errno = ERANGE;
            return NULL;
        }
        numf_t *result = NULL;
        int status = solve(request, guard, request->precision + extra, &result);
        if (status < 0)
            return NULL;
        if (status > 0) {
            if (!numf_escape(&result)) {
                numf_free(result);
                return NULL;
            }
            return result;
        }
    }
    errno = ERANGE;
    return NULL;
}

/* Keep both real branch iterations private until their public continuation dispatcher is installed. */
numf_t *numf_lambert_w(const numr_t *source, bool lower, size_t precision)
{
    if (numr_kind(source) == NUMR_INVALID || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    int sign = numr_sign(source);
    if (lower && sign >= 0) {
        errno = EDOM;
        return NULL;
    }
    if (!sign)
        return numr_float_copy(source, precision);
    if (!lower) {
        numf_t *result = NULL;
        int tiny = tiny_principal(source, precision, &result);
        if (tiny)
            return result;
    }
    request_t request = {.source = *source, .precision = precision, .lower = lower, .positive = sign > 0};
    return numf_workspace_run(evaluate, &request);
}
