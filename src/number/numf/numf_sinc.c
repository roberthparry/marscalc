/**
 * @file numf_sinc.c
 * @brief Native original-source normalised sinc with exact turns and bounded circular enclosures.
 *
 * An exact integer has a structural zero. Other real arguments are reduced by an integer
 * turn and, when needed, reflected around a half turn so every circular work argument is below
 * pi/4. Capture, product and quotient errors are included separately from the shared circular
 * work budget. Tiny arguments can use |1-sinc(x)|<2*x*x without evaluating a transcendental.
 * No external numerical implementation supplies result digits or coefficients.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct {
    numr_t source;
    size_t precision;
} request_t;

static unsigned length(size_t value)
{
    return 64u - (unsigned)__builtin_clzll(value);
}

static numf_t *dyadic(unsigned numerator, int64_t shift, size_t precision)
{
    uint64_t word = numerator;
    return numf_from_words(&word, numerator != 0, shift, false, precision);
}

/* Tiny sine work uses its direct odd recurrence. Its term count is below the working budget;
 * capture, recurrence, summation and tail allowances fit the conservative quadratic-ulp budget.
 * Larger reduced inputs use the existing fixed-grid paired certificate. */
static unsigned work_error(const numf_t *argument, const numf_t *factor, size_t working)
{
    __int128 top = numf_top(argument);
    if (top == INT64_MIN || top < -16)
        return 24 + 2 * length(working);
    return numf_pair_error_bits(top, numf_top(factor), false, working);
}

static int attempt(const numr_t *source, size_t precision, size_t working, numf_t **result)
{
    numf_t *owned = NULL, *v[11] = {0};
    const numf_t *x = numr_float_operand(source, working + 32, &owned);
    int status = -1;
    number_t turn = {0};
    if (!x)
        return -1;
    __int128 top = numf_top(x);
    if (top != INT64_MIN && 2 * top + precision + 5 < 0) {
        *result = numf_small(1, precision);
        numf_free(owned);
        return *result ? 1 : -1;
    }
    if (top > 32768) {
        numf_free(owned);
        errno = ERANGE;
        return -1;
    }
    turn = numf_nearest_integer(x);
    if (!num_is_valid(turn))
        goto finish;
    number_integer_view_t turns;
    if (!num_integer_borrow(&turn, &turns))
        goto finish;
    v[0] = numf_from_fraction(turn, NUM_ONE, working);
    v[1] = v[0] ? numf_binary(x, v[0], NUMF_SUBTRACT, working) : NULL;
    numf_view_t remainder;
    if (!v[1] || !numf_borrow(v[1], &remainder))
        goto finish;
    v[2] = numf_scaled(v[1], 0, remainder.negative, working);
    v[3] = dyadic(1, -2, working);
    if (!v[2] || !v[3])
        goto finish;
    int quarter = numf_order(v[2], v[3]);
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
    unsigned error = 4;
    bool negative = turns.count && (turns.words[0] & 1);
    if (!pi)
        goto finish;
    if (!quarter) {
        /* Exact quarter turns use sqrt(1/2). A source that merely captures to the quarter
         * still has its capture/subtraction uncertainty covered by the enclosing radius. */
        v[8] = numf_constant_work(NUMF_CONST_SQRT_HALF, working);
        negative ^= remainder.negative;
    } else {
        bool cosine = quarter > 0;
        if (cosine) {
            v[4] = dyadic(1, -1, working);
            if (!v[4] || !numf_replace(v + 4, numf_binary(v[4], v[2], NUMF_SUBTRACT, working)))
                goto finish;
        } else
            v[4] = numf_with_precision(v[1], working);
        v[5] = v[4] ? numf_binary(pi, v[4], NUMF_MULTIPLY, working) : NULL;
        if (!v[5] || !numf_sincos_work(v[5], working, v + 6, v + 7))
            goto finish;
        error = work_error(v[5], v[cosine ? 7 : 6], working);
        if (!error) {
            status = 0;
            goto finish;
        }
        v[8] = numf_with_precision(v[cosine ? 7 : 6], working);
        if (cosine)
            negative ^= remainder.negative;
    }
    if (!v[8] || (negative && !numf_replace(v + 8, numf_scaled(v[8], 0, true, working))))
        goto finish;
    v[9] = numf_binary(pi, x, NUMF_MULTIPLY, working);
    v[10] = v[9] ? numf_binary(v[8], v[9], NUMF_DIVIDE, working) : NULL;
    if (!v[10])
        goto finish;
    /* |sinc(x)|<=1. The circular factor's relative work error becomes absolute on division
     * by pi*x: sine is bounded by |pi*x| near zero and by one elsewhere. Turn subtraction,
     * original-source capture, pi multiplication and the final quotient fit12 further bits. */
    __int128 output_top = numf_top(v[10]);
    __int128 radius = (__int128)error + 12 - output_top;
    status = output_top == INT64_MIN || radius > UINT_MAX ? 0 :
        numf_round_relative(v[10], radius < 0 ? 0 : (unsigned)radius, precision, result);
finish:
    numf_clear(v, 11);
    numf_free(owned);
    num_destroy(&turn);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    size_t first = 48 + 2 * length(request->precision);
    numf_t *owned = NULL;
    const numf_t *coarse = numr_float_operand(&request->source, 64, &owned);
    if (!coarse)
        return NULL;
    __int128 top = numf_top(coarse);
    numf_free(owned);
    if (top > 32768) {
        errno = ERANGE;
        return NULL;
    }
    /* Retain every integer-turn bit before subtraction. Original exact fractions can have
     * far more integer places than the requested output mantissa; plan that phase once. */
    size_t phase = top > 0 && top + 64 > request->precision + first ? (size_t)top : 0;
    for (size_t extra = first; extra <= 49152; extra *= 2) {
        size_t working = request->precision + extra + phase;
        if (working < 96)
            working = 96;
        if (working > 65504) {
            errno = ERANGE;
            return NULL;
        }
        numf_t *value = NULL;
        int status = attempt(&request->source, request->precision, working, &value);
        if (status < 0)
            return NULL;
        if (status > 0) {
            if (!numf_escape(&value)) {
                numf_free(value);
                return NULL;
            }
            return value;
        }
    }
    errno = ERANGE;
    return NULL;
}

/* The complex coordinator can preserve its enclosing precision on a mathematically real axis. */
numf_t *numf_sinc(const numr_t *source, size_t precision)
{
    if (numr_kind(source) == NUMR_INVALID || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(source))
        return numf_small(1, precision);
    if (numr_is_integer(source))
        return numf_small(0, precision);
    request_t request = {.source = *source, .precision = precision};
    return numf_workspace_run(evaluate, &request);
}

static void *imaginary_axis(void *context)
{
    const request_t *request = context;
    size_t first = 44 + length(request->precision);
    for (size_t extra = first; extra <= 49152; extra *= 2) {
        size_t working = request->precision + extra;
        if (working < 96)
            working = 96;
        if (working > 65504) {
            errno = ERANGE;
            return NULL;
        }
        numf_t *owned = NULL, *angle = NULL, *sinh_value = NULL, *cosh_value = NULL, *value = NULL, *rounded = NULL;
        const numf_t *captured = numr_float_operand(&request->source, working + 32, &owned);
        const numf_t *pi = captured ? numf_constant_borrow(NUMF_CONST_PI, working + 32) : NULL;
        __int128 top = captured ? numf_top(captured) : INT64_MIN;
        int status = -1;
        if (captured && top > 16) {
            numf_free(owned);
            errno = ERANGE;
            return NULL;
        }
        if (captured && 2 * top + request->precision + 8 < 0) {
            rounded = numf_small(1, request->precision);
            status = rounded ? 1 : -1;
        } else {
            angle = pi ? numf_binary(pi, captured, NUMF_MULTIPLY, working) : NULL;
            if (angle && numf_top(angle) > 0) {
                /* Here |angle|>=1, so the reciprocal subtraction loses fewer than three
                 * relative bits. One exponential avoids expm1's unit reconstruction. */
                bool negative = numr_sign(&request->source) < 0;
                numf_t *magnitude_owner = negative ? numf_scaled(angle, 0, true, working) : NULL;
                const numf_t *magnitude = negative ? magnitude_owner : angle;
                numf_t *exponential = !magnitude ? NULL : working >= 256 && working < 512 ?
                    numf_exp_binary_scale_work(magnitude, working) : numf_eval_work(NUMF_EXP, magnitude, working);
                uint64_t one = 1;
                numf_view_t unit = {.words = &one, .count = 1, .precision = working}, exponential_view;
                numf_t *reciprocal = exponential && numf_borrow(exponential, &exponential_view) ?
                    numf_binary_views(&unit, &exponential_view, NUMF_DIVIDE, working) : NULL;
                sinh_value = reciprocal ? numf_binary(exponential, reciprocal, NUMF_SUBTRACT, working) : NULL;
                sinh_value = numf_scaled_take(sinh_value, -1, negative);
                numf_free(magnitude_owner);
                numf_free(exponential);
                numf_free(reciprocal);
            } else if (angle && !numf_sinhcosh_work(angle, working, &sinh_value, &cosh_value))
                sinh_value = NULL;
            value = sinh_value ? numf_binary(sinh_value, angle, NUMF_DIVIDE, working) : NULL;
            /* Reduced pairs contribute at most128*q relative ulps. Moderate exponential
             * squaring multiplies this by at most2^(top+6); binary reduction adds guards
             * internally. Source/pi capture, two divisions and the separated subtraction
             * fit below2^(32+ceil(log2(q))+max(top+3,0)) relative ulps. */
            __int128 radius = 32 + length(working) + (top > -3 ? top + 3 : 0);
            status = !value ? -1 : radius > UINT_MAX ? 0 :
                numf_round_relative(value, (unsigned)radius, request->precision, &rounded);
        }
        numf_free(owned);
        numf_free(angle);
        numf_free(sinh_value);
        numf_free(cosh_value);
        numf_free(value);
        if (status < 0)
            return NULL;
        if (status > 0) {
            if (!numf_escape(&rounded)) {
                numf_free(rounded);
                return NULL;
            }
            return rounded;
        }
    }
    errno = ERANGE;
    return NULL;
}

/* Pure imaginary sinc is the real even quotient sinh(pi*y)/(pi*y), with original-source guards. */
numf_t *numf_sinc_imaginary(const numr_t *source, size_t precision)
{
    if (numr_kind(source) == NUMR_INVALID || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(source))
        return numf_small(1, precision);
    request_t request = {.source = *source, .precision = precision};
    return numf_workspace_run(imaginary_axis, &request);
}
