/**
 * @file numf_polygamma_order.c
 * @brief General real derivatives of digamma using normalised reciprocal sums and Gamma coefficients.
 *
 * The sum is normalised by (order-1)! until its final multiplication. This keeps high orders compact
 * and lets the same native Bernoulli coefficients serve every order. A positive convergent series
 * handles rapidly decaying high-order arguments; ordinary arguments use recurrence and the first
 * omitted differentiated Stirling term. Negative arguments split into positive fractional sums,
 * independently of the number of preceding poles. No external numerical backend is used.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_ZETA_INTERNAL_ACCESS
#include "number_zeta.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

static unsigned bit_length(uint64_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

/* Binary powers have logarithmic cost in the derivative order, including UINT_MAX. */
static numf_t *positive_power(const numf_t *value, uint64_t exponent, size_t precision)
{
    if (!exponent)
        return numf_small(1, precision);
    numf_t *result = numf_with_precision(value, precision);
    for (int bit = (int)bit_length(exponent) - 2; result && bit >= 0; --bit) {
        if (!numf_replace(&result, numf_binary(result, result, NUMF_MULTIPLY, precision)))
            goto failure;
        if (((exponent >> bit) & 1) &&
            !numf_replace(&result, numf_binary(result, value, NUMF_MULTIPLY, precision)))
            goto failure;
    }
    return result;
failure:
    numf_free(result);
    return NULL;
}

static numf_t *reciprocal_power(const numf_t *value, uint64_t exponent, size_t precision)
{
    numf_t *one = numf_small(1, precision);
    numf_t *inverse = one ? numf_binary(one, value, NUMF_DIVIDE, precision) : NULL;
    numf_free(one);
    if (exponent && !(exponent & (exponent - 1))) {
        while (inverse && exponent > 1) {
            if (!numf_replace(&inverse, numf_binary(inverse, inverse, NUMF_MULTIPLY, precision))) {
                numf_free(inverse);
                return NULL;
            }
            exponent >>= 1;
        }
        return inverse;
    }
    numf_t *result = inverse ? positive_power(inverse, exponent, precision) : NULL;
    numf_free(inverse);
    return result;
}

/* Share the established binary-power kernel without repeating its multiplication recurrence. */
numf_t *numf_integer_power_work(const numf_t *source, uint64_t exponent, size_t precision)
{
    if (!source || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    return positive_power(source, exponent, precision);
}

/* Each unsummed decreasing tail is at most m*a^(-m-1)+a^(-m). This integral bound avoids
 * assuming that adjacent positive terms have a fixed geometric ratio. */
static numf_t *positive_series(const numf_t *x, unsigned order, size_t precision, __int128 *error)
{
    numf_t *v[3] = {numf_with_precision(x, precision), numf_small(0, precision)};
    numf_t *result = NULL;
    __int128 peak = INT64_MIN;
    size_t count = 0;
    if (!v[0] || !v[1])
        goto finish;
    for (;;) {
        v[2] = reciprocal_power(v[0], (uint64_t)order + 1, precision);
        if (!v[2] || !numf_replace(v + 2, numf_with_long(v[2], order, NUMF_MULTIPLY, precision)))
            goto finish;
        __int128 top = numf_top(v[2]);
        if (!count)
            peak = top;
        __int128 integral = numf_top(v[0]) - (bit_length(order) - 1);
        __int128 tail = top + (integral > 0 ? integral : 0) + 3;
        if (count && tail < peak - precision + 12) {
            *error = peak - precision + 20 + 2 * bit_length(precision + count) + 2 * bit_length(order);
            if (tail + 2 > *error)
                *error = tail + 2;
            result = v[1];
            v[1] = NULL;
            break;
        }
        if (!numf_replace(v + 1, numf_binary(v[1], v[2], NUMF_ADD, precision)) ||
            !numf_replace(v + 0, numf_with_long(v[0], 1, NUMF_ADD, precision)))
            goto finish;
        numf_free(v[2]);
        v[2] = NULL;
        if (++count > 8 * precision + 128) {
            errno = ERANGE;
            goto finish;
        }
    }
finish:
    numf_clear(v, 3);
    return result;
}

/* Normalised differentiated coefficients are c_n*(m)_(2n)/(2n-2)!, with the same c_n as Gamma.
 * The rising ratio advances with four small integer operations rather than order many products. */
static numf_t *positive_expansion(const numf_t *x, unsigned order, size_t precision, __int128 *error)
{
    static const struct { unsigned divisor, offset; } reductions[3] = {
        [0] = { 8,  2},
        [1] = {12, 14},
        [2] = { 6,  8},
    };
    unsigned reduction = (precision > 192) + (precision >= 512);
    size_t target = precision / reductions[reduction].divisor + reductions[reduction].offset + order, shift = 0;
    numf_t *v[9] = {numf_with_precision(x, precision)};
    numf_t *result = NULL;
    if (!v[0])
        goto finish;
    numf_view_t original;
    if (!numf_borrow(x, &original))
        goto finish;
    if (original.negative || numf_top(x) <= bit_length(target)) {
        numf_t *limit = numf_small((long)target, precision);
        if (!limit)
            goto finish;
        number_t nearest = numf_nearest_integer(x);
        long integral = 0;
        bool valid = num_is_valid(nearest) && num_to_long(nearest, &integral);
        num_destroy(&nearest);
        __int128 offset = (__int128)target - integral;
        if (!valid || offset > LONG_MAX) {
            numf_free(limit);
            if (valid)
                errno = EOVERFLOW;
            goto finish;
        }
        /* One exact integer offset replaces a preliminary walk through every recurrence point.
         * The nearest integer leaves at most one final correction before the asymptotic boundary. */
        shift = offset > 0 ? (size_t)offset : 0;
        if (shift && !numf_replace(v + 0, numf_with_long(x, (long)shift, NUMF_ADD, precision))) {
            numf_free(limit);
            goto finish;
        }
        if (numf_order(v[0], limit) < 0) {
            if (!numf_replace(v + 0, numf_with_long(v[0], 1, NUMF_ADD, precision))) {
                numf_free(limit);
                goto finish;
            }
            ++shift;
        }
        numf_free(limit);
    }
    v[1] = numf_small(1, precision);
    v[2] = v[1] ? numf_binary(v[1], v[0], NUMF_DIVIDE, precision) : NULL;
    v[3] = v[2] ? numf_binary(v[2], v[2], NUMF_MULTIPLY, precision) : NULL;
    v[4] = v[3] ? positive_power(v[2], order, precision) : NULL;
    v[5] = v[4] ? numf_with_long(v[2], order, NUMF_MULTIPLY, precision) : NULL;
    if (!v[5])
        goto finish;
    v[5] = numf_scaled_take(v[5], -1, false);
    if (!v[5] || !numf_replace(v + 5, numf_with_long(v[5], 1, NUMF_ADD, precision)) ||
        !numf_replace(v + 5, numf_binary(v[5], v[4], NUMF_MULTIPLY, precision)))
        goto finish;
    __int128 peak = numf_top(v[5]);
    if (!numf_replace(v + 4, numf_binary(v[4], v[3], NUMF_MULTIPLY, precision)))
        goto finish;
    if (order <= 16) {
        v[7] = numf_polygamma_tail(v[3], v[4], order, precision, peak - precision + 12);
        if (!v[7] || !numf_replace(v + 5, numf_binary(v[5], v[7], NUMF_ADD, precision)))
            goto finish;
    } else {
        __int128 previous = INT64_MAX;
        v[6] = numf_small(order, precision);
        if (!v[6] || !numf_replace(v + 6, numf_with_long(v[6], (long)order + 1, NUMF_MULTIPLY, precision)))
            goto finish;
        for (size_t n = 1;; ++n) {
            const numf_t *coefficient = numf_stirling_borrow(n, precision);
            v[7] = coefficient ? numf_binary(coefficient, v[6], NUMF_MULTIPLY, precision) : NULL;
            if (!v[7] || !numf_replace(v + 7, numf_binary(v[7], v[4], NUMF_MULTIPLY, precision)))
                goto finish;
            __int128 top = numf_top(v[7]);
            if (top < peak - precision + 12)
                break;
            if (top >= previous || n > precision) {
                errno = ERANGE;
                goto finish;
            }
            previous = top;
            if (!numf_replace(v + 5, numf_binary(v[5], v[7], NUMF_ADD, precision)) ||
                !numf_replace(v + 4, numf_binary(v[4], v[3], NUMF_MULTIPLY, precision)) ||
                !numf_polygamma_ratio_advance(v + 6, order, n, precision))
                goto finish;
            numf_free(v[7]);
            v[7] = NULL;
        }
    }
    numf_free(v[0]);
    v[0] = numf_with_precision(x, precision);
    if (!v[0])
        goto finish;
    __int128 capture_loss = 0, recurrence_error = INT64_MIN;
    bool blocked = order <= 4 && precision >= 512 && shift >= 32;
    if (blocked) {
        v[8] = numf_polygamma_reciprocals(x, shift, order + 1, precision, &recurrence_error);
        if (!v[8] || !numf_replace(v + 8, numf_with_long(v[8], order, NUMF_MULTIPLY, precision)))
            goto finish;
        recurrence_error += bit_length(order) + 2;
        if (numf_top(v[8]) > peak)
            peak = numf_top(v[8]);
        if (!numf_replace(v + 5, numf_binary(v[5], v[8], NUMF_ADD, precision)))
            goto finish;
    }
    if (!blocked && shift)
        v[6] = numf_small(0, precision);
    if (!blocked && shift && !v[6])
        goto finish;
    for (size_t k = 0; !blocked && k < shift; ++k) {
        __int128 loss = numf_top(x) - numf_top(v[0]);
        if (loss > capture_loss)
            capture_loss = loss;
        numf_free(v[8]);
        v[8] = reciprocal_power(v[0], (uint64_t)order + 1, precision);
        if (!v[8])
            goto finish;
        if (numf_top(v[8]) + bit_length(order) > peak)
            peak = numf_top(v[8]) + bit_length(order);
        if (!numf_replace(v + 6, numf_binary(v[6], v[8], NUMF_ADD, precision)) ||
            !numf_replace(v + 0, numf_with_long(v[0], 1, NUMF_ADD, precision)))
            goto finish;
    }
    if (!blocked && shift &&
        (!numf_replace(v + 6, numf_with_long(v[6], order, NUMF_MULTIPLY, precision)) ||
         !numf_replace(v + 5, numf_binary(v[5], v[6], NUMF_ADD, precision))))
        goto finish;
    *error = peak - precision + 24 + capture_loss +
             2 * bit_length(precision + shift) + 2 * bit_length(order);
    if (recurrence_error + 2 > *error)
        *error = recurrence_error + 2;
    result = v[5];
    v[5] = NULL;
finish:
    numf_clear(v, 9);
    return result;
}

static numf_t *positive_normalised(const numf_t *x, unsigned order, size_t precision, __int128 *error)
{
    size_t bound = precision + (size_t)order;
    if (order > precision / 2 && numf_top(x) <= bit_length(bound))
        return positive_series(x, order, precision, error);
    return positive_expansion(x, order, precision, error);
}

/* Reuse the normalised positive sum directly, without constructing and then removing a factorial. */
numf_t *numf_hurwitz_integer_work(const numf_t *shift, unsigned power, size_t working, __int128 *error)
{
    if (!shift || !error || power < 2 || working < 32 || !num_precision_valid(working)) {
        errno = EINVAL; return NULL;
    }
    if (working > SIZE_MAX - ((size_t)power - 1)) { errno = EOVERFLOW; return NULL; }
    numf_view_t view;
    if (!numf_borrow(shift, &view)) return NULL;
    if (!view.count || view.negative) { errno = EDOM; return NULL; }
    __int128 inherited;
    /* For x<2 and working<=4*(power-1), the positive integral-tail bound requires
     * only a few dozen decreasing terms. Do not build an asymptotic recurrence for
     * this short sum merely because its order is below the Gamma family's stricter threshold. */
    bool short_series = power >= 32 && (uint64_t)working <= 4 * ((uint64_t)power - 1) && numf_top(shift) <= 1;
    numf_t *normalised = short_series ? positive_series(shift, power - 1, working, &inherited) :
                                      positive_normalised(shift, power - 1, working, &inherited);
    numf_t *result = normalised ? numf_with_long(normalised, (long)power - 1, NUMF_DIVIDE, working) : NULL;
    numf_free(normalised);
    if (!result) return NULL;
    inherited -= bit_length(power - 1) - 1;
    inherited += 2;
    __int128 rounding = numf_top(result) - (__int128)working + 2;
    *error = (inherited > rounding ? inherited : rounding) + 1;
    return result;
}

/* Q_0(t)=t, Q_(m+1)(t)=(1+t*t)*Q'_m(t). Positive integer coefficients avoid cancellation
 * inside cotangent's derivative polynomial. For m<=16 every coefficient is at most 2^m*m!,
 * which fits a signed64-bit integer. Exact fractional reduction keeps negative poles distinct. */
static numf_t *reflected_normalised(const numf_t *x, unsigned order, size_t precision, __int128 *error)
{
    bool negative_gamma, upper_half;
    numf_t *v[10] = {numf_reflection_distance(x, precision, &negative_gamma, &upper_half)};
    numf_t *result = NULL;
    __int128 base_error = 0;
    if (!v[0])
        goto finish;
    v[1] = numf_scaled(x, 0, true, precision);
    if (!v[1] || !numf_replace(v + 1, numf_with_long(v[1], 1, NUMF_ADD, precision)))
        goto finish;
    v[2] = positive_normalised(v[1], order, precision, &base_error);
    numf_view_t distance;
    if (!v[2] || !numf_borrow(v[0], &distance))
        goto finish;
    bool half = distance.count == 1 && distance.words[0] == 1 && distance.scale == -1;
    if (half && !(order & 1)) {
        result = numf_scaled_take(v[2], 0, true);
        v[2] = NULL;
        *error = base_error;
        goto finish;
    }
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, precision);
    if (!pi)
        goto finish;
    if (half)
        v[5] = numf_small(0, precision);
    else {
        v[3] = numf_binary(v[0], pi, NUMF_MULTIPLY, precision);
        if (!v[3] || !numf_sincos_work(v[3], precision, v + 4, v + 5) ||
            !numf_replace(v + 5, numf_binary(v[5], v[4], NUMF_DIVIDE, precision)))
            goto finish;
    }
    uint64_t coefficients[18] = {0, 1};
    for (unsigned derivative = 0; derivative < order; ++derivative) {
        uint64_t next[18] = {0};
        for (unsigned degree = 1; degree <= derivative + 1; ++degree) {
            uint64_t weighted = coefficients[degree] * degree;
            next[degree - 1] += weighted;
            next[degree + 1] += weighted;
        }
        for (unsigned degree = 0; degree <= derivative + 2; ++degree)
            coefficients[degree] = next[degree];
    }
    v[6] = v[5] ? numf_binary(v[5], v[5], NUMF_MULTIPLY, precision) : NULL;
    v[7] = v[6] ? numf_small((long)coefficients[order + 1], precision) : NULL;
    if (!v[7])
        goto finish;
    for (int degree = (int)order - 1; degree >= 0; degree -= 2) {
        if (!numf_replace(v + 7, numf_binary(v[7], v[6], NUMF_MULTIPLY, precision)) ||
            !numf_replace(v + 7, numf_with_long(v[7], (long)coefficients[degree], NUMF_ADD, precision)))
            goto finish;
    }
    if (!(order & 1) && !numf_replace(v + 7, numf_binary(v[7], v[5], NUMF_MULTIPLY, precision)))
        goto finish;
    v[8] = positive_power(pi, order + 1, precision);
    uint64_t factorial = 1;
    for (unsigned k = 2; k < order; ++k)
        factorial *= k;
    if (!v[8] || !numf_replace(v + 8, numf_with_long(v[8], (long)factorial, NUMF_DIVIDE, precision)) ||
        !numf_replace(v + 7, numf_binary(v[7], v[8], NUMF_MULTIPLY, precision)))
        goto finish;
    __int128 peak = numf_top(v[7]), near_half_bound = 3 * order + 3 + bit_length(order);
    if (near_half_bound > peak)
        peak = near_half_bound;
    if (!(order & 1) && upper_half)
        v[7] = numf_scaled_take(v[7], 0, true);
    if (!v[7])
        goto finish;
    result = numf_binary(v[7], v[2], NUMF_SUBTRACT, precision);
    __int128 loss = numf_top(x) - numf_top(v[0]);
    if (loss < 0)
        loss = 0;
    /* At |cot|<=1 the polynomial and its derivative are bounded by their positive coefficient
     * sums. Outside that interval their relative sensitivity is at most degree. The absolute
     * radius therefore survives zeros of the derivative polynomial and final subtraction. */
    *error = peak - precision + 32 + loss + 2 * bit_length(precision) + 2 * bit_length(order);
    if (base_error + 2 > *error)
        *error = base_error + 2;
finish:
    numf_clear(v, 10);
    return result;
}

/* A finite prefix of the meromorphic reciprocal series becomes a difference of positive sums.
 * The two fractional sums have opposite signs at even order; exact halves cancel structurally. */
static numf_t *negative_normalised(const numf_t *x, unsigned order, size_t precision, __int128 *error)
{
    if (order <= 16 && numf_top(x) >= 6)
        return reflected_normalised(x, order, precision, error);
    if (order <= 16 && numf_top(x) <= bit_length(precision + order)) {
        numf_t *value = positive_expansion(x, order, precision, error);
        return value && !(order & 1) ? numf_scaled_take(value, 0, true) : value;
    }
    bool negative_gamma, upper_half;
    numf_t *v[7] = {numf_reflection_distance(x, precision, &negative_gamma, &upper_half)};
    numf_t *result = NULL;
    __int128 errors[3] = {INT64_MIN, INT64_MIN, INT64_MIN};
    if (!v[0])
        goto finish;
    v[1] = numf_scaled(x, 0, true, precision);
    if (!v[1] || !numf_replace(v + 1, numf_with_long(v[1], 1, NUMF_ADD, precision)))
        goto finish;
    v[2] = positive_normalised(v[1], order, precision, errors);
    if (!v[2])
        goto finish;
    numf_view_t distance;
    if (!numf_borrow(v[0], &distance))
        goto finish;
    bool half = distance.count == 1 && distance.words[0] == 1 && distance.scale == -1;
    __int128 peak = (uint64_t)order + 4 + bit_length(order);
    if (half && !(order & 1)) {
        result = numf_scaled_take(v[2], 0, true);
        v[2] = NULL;
    } else {
        v[3] = positive_normalised(v[0], order, precision, errors + 1);
        v[4] = numf_scaled(v[0], 0, true, precision);
        if (!v[3] || !v[4] || !numf_replace(v + 4, numf_with_long(v[4], 1, NUMF_ADD, precision)))
            goto finish;
        v[5] = half ? numf_with_precision(v[3], precision) :
                      positive_normalised(v[4], order, precision, errors + 2);
        if (!v[5])
            goto finish;
        if (half)
            errors[2] = errors[1];
        peak = numf_top(v[3]) > numf_top(v[5]) ? numf_top(v[3]) : numf_top(v[5]);
        /* upper_half tells whether frac(abs(x)) is 1-distance rather than distance. */
        v[6] = numf_binary(upper_half ? v[5] : v[3], upper_half ? v[3] : v[5],
                          order & 1 ? NUMF_ADD : NUMF_SUBTRACT, precision);
        result = v[6] ? numf_binary(v[6], v[2], NUMF_SUBTRACT, precision) : NULL;
    }
    if (result) {
        __int128 loss = numf_top(x) - numf_top(v[0]);
        if (loss < 0)
            loss = 0;
        *error = peak - precision + 26 + loss + 2 * bit_length(precision) + 2 * bit_length(order);
        for (unsigned i = 0; i < 3; ++i)
            if (errors[i] + 3 > *error)
                *error = errors[i] + 3;
    }
finish:
    numf_clear(v, 7);
    return result;
}

/* Tiny orders keep an exact native factorial. Large orders use Gamma's bounded floating path,
 * retaining only significant bits rather than materialising the complete integer factorial. */
numf_t *numf_polygamma_factorial_scale(unsigned order, size_t precision)
{
    if (!order || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    if (order <= 256) {
        number_t exact = num_factorial(order - 1);
        numf_t *result = num_is_valid(exact) ? numf_from_fraction(exact, NUM_ONE, precision) : NULL;
        num_destroy(&exact);
        return result;
    }
    size_t extra = 64;
    for (;;) {
        if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
            errno = EOVERFLOW;
            return NULL;
        }
        numf_t *source = numf_small(order, precision + extra), *result = NULL;
        int status = source ? numf_gamma_enclosed(source, false, precision + extra, precision, &result) : -1;
        numf_free(source);
        if (status < 0 || status > 0)
            return result;
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            return NULL;
        }
        extra *= 2;
    }
}

/* Advance the normalised differentiated Stirling factor without constructing large factorials. */
bool numf_polygamma_ratio_advance(numf_t **ratio, unsigned order, size_t index, size_t precision)
{
    if (!ratio || !*ratio || !order || !index || !num_precision_valid(precision)) {
        errno = EINVAL;
        return false;
    }
    if ((unsigned __int128)order + 2 * (unsigned __int128)index + 1 > LONG_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    numf_t *next = numf_with_long(*ratio, (long)order + 2 * (long)index, NUMF_MULTIPLY, precision);
    if (!next || !numf_replace(&next,
            numf_with_long(next, (long)order + 2 * (long)index + 1, NUMF_MULTIPLY, precision)) ||
        !numf_replace(&next, numf_with_long(next, 2 * (long)index, NUMF_DIVIDE, precision)) ||
        !numf_replace(&next, numf_with_long(next, 2 * (long)index - 1, NUMF_DIVIDE, precision))) {
        numf_free(next);
        return false;
    }
    numf_free(*ratio);
    *ratio = next;
    return true;
}

/* Establish absolute bounds before the final factorial rescaling and nearest-even publication. */
int numf_polygamma_order_enclosed(const numf_t *x, unsigned order, size_t working,
                                    size_t precision, numf_t **result)
{
    if (!x || !result || order < 3 || working < 32 || working <= precision ||
        !num_precision_valid(working) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t source;
    if (!numf_borrow(x, &source))
        return -1;
    if (!source.count || (source.negative && source.scale >= 0))
        return 0;
    int fixed = numf_polygamma_order_fixed(x, order, working, precision, result);
    if (fixed)
        return fixed;
    __int128 error = 0;
    numf_t *value = source.negative ? negative_normalised(x, order, working, &error) :
                                     positive_normalised(x, order, working, &error);
    numf_t *factorial = value ? numf_polygamma_factorial_scale(order, working) : NULL;
    __int128 radius = value ? error - numf_top(value) + working : 0;
    if (!factorial || !numf_replace(&value, numf_binary(value, factorial, NUMF_MULTIPLY, working))) {
        numf_free(value);
        numf_free(factorial);
        return -1;
    }
    numf_free(factorial);
    if (!source.negative && !(order & 1))
        value = numf_scaled_take(value, 0, true);
    int status = value && radius >= 0 && radius <= UINT_MAX - 4 ?
        numf_round_relative(value, (unsigned)radius + 4, precision, result) : 0;
    numf_free(value);
    return status;
}
