/**
 * @file numc_log_exact.c
 * @brief Exact original-source radial logarithms for Numc's integer/rational component pairs.
 *
 * The norm and log1p translation remain exact until the scalar logarithm captures their distance
 * from one. Unit-circle identities produce structural real zero. Separately enclosed atan2 work
 * preserves angular precision and branch sides; bounded final divisions supply base-two/ten logs.
 * Ordinary finite components retain the existing direct Cartesian path without exact conversion.
 * Undefined zero radial norms report EDOM consistently with ordinary finite logarithm poles.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMC_LOG_INTERNAL_ACCESS
#include "numc_log.h"

typedef struct {
    bool selected;
    bool translate;
    unsigned base;
} logarithm_t;

static const logarithm_t logarithms[NUMF_MATH_COUNT] = {
    [NUMF_LOG]   = {true, false, 0},
    [NUMF_LOG1P] = {true, true,  0},
    [NUMF_LOG2]  = {true, false, NUMF_CONST_LN2 + 1},
    [NUMF_LOG10] = {true, false, NUMF_CONST_LN10 + 1},
};

static int round_component(const numf_t *value, bool structural_zero, size_t precision, numf_t **result)
{
    if (!structural_zero && !numf_is_named(value))
        return numf_round_relative(value, 3, precision, result);
    *result = numf_with_precision(value, precision);
    return *result ? 1 : -1;
}

static int evaluate(const numr_t *real, const numr_t *imaginary, number_t norm,
                    unsigned base, bool unit, size_t precision, numc_t **result)
{
    bool angular_zero = !numr_sign(imaginary) && numr_sign(real) > 0;
    for (size_t extra = 32; extra <= 32768; extra *= 2) {
        if (precision > 65504 - extra - 64) {
            errno = ERANGE;
            return -1;
        }
        size_t working = precision + extra, capture = working + 64;
        number_t logarithm = unit ? (number_t){0} : num_unary_math_work(norm, NUMF_LOG, working);
        numf_t *owned[3] = {0}, *values[2] = {0}, *rounded[2] = {0};
        const numf_t *r = unit || num_is_valid(logarithm) ? numr_float_operand(real, capture, owned) : NULL;
        const numf_t *i = r ? numr_float_operand(imaginary, capture, owned + 1) : NULL;
        int status = -1;
        if (!r || !i)
            goto finish;
        status = numf_atan2_enclosed(i, r, capture, working, values + 1);
        if (status <= 0)
            goto finish;
        status = -1;
        if (unit)
            values[0] = numf_from_words(NULL, 0, 0, false, working);
        else {
            numr_t radial = num_real_borrow(logarithm);
            const numf_t *value = numr_float_operand(&radial, working, owned + 2);
            values[0] = value ? numf_scaled(value, -1, false, working) : NULL;
        }
        if (!values[0])
            goto finish;
        if (base) {
            const numf_t *divisor = numf_constant_borrow((numf_constant_t)(base - 1), working);
            if (!divisor ||
                !numf_replace(values, numf_binary(values[0], divisor, NUMF_DIVIDE, working)) ||
                !numf_replace(values + 1, numf_binary(values[1], divisor, NUMF_DIVIDE, working)))
                goto finish;
        }
        /* Correctly rounded scalar logarithm/atan2 values contribute at most one working ulp.
         * Exact halving and a base-constant division add fewer than four; eight enclose the chain. */
        status = round_component(values[0], unit, precision, rounded);
        if (status > 0)
            status = round_component(values[1], angular_zero, precision, rounded + 1);
        if (status > 0) {
            *result = numc_capture_floats(rounded[0], rounded[1]);
            status = *result ? 1 : -1;
        }
finish:
        numf_clear(owned, 3);
        numf_clear(values, 2);
        numf_clear(rounded, 2);
        num_destroy(&logarithm);
        if (status)
            return status;
    }
    errno = ERANGE;
    return -1;
}

/* Exact norm arithmetic is confined to this storage dispatch; ordinary floating calls decline immediately. */
int numc_log_exact(const numc_t *source, unsigned operation, size_t precision, numc_t **result)
{
    if (!source || !result || operation >= NUMF_MATH_COUNT || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (!logarithms[operation].selected)
        return 0;
    const numr_t *real = numc_component(source, NUMC_REAL), *imaginary = numc_component(source, NUMC_IMAGINARY);
    if (numr_kind(real) == NUMR_FLOAT || numr_kind(imaginary) == NUMR_FLOAT)
        return 0;
    const logarithm_t *rule = logarithms + operation;
    numr_t one = num_real_borrow(NUM_ONE), shifted = {0}, squares[2] = {0}, norm = {0};
    shifted = rule->translate ? numr_binary(real, &one, NUMR_ADD, precision) : numr_clone(real);
    if (numr_kind(&shifted) != NUMR_INVALID)
        squares[0] = numr_binary(&shifted, &shifted, NUMR_MULTIPLY, precision);
    if (numr_kind(squares) != NUMR_INVALID)
        squares[1] = numr_binary(imaginary, imaginary, NUMR_MULTIPLY, precision);
    if (numr_kind(squares + 1) != NUMR_INVALID)
        norm = numr_binary(squares, squares + 1, NUMR_ADD, precision);
    number_t exact = numr_kind(&norm) != NUMR_INVALID ? numr_exact_copy(&norm) : (number_t){0};
    int status = -1;
    if (num_is_valid(exact)) {
        if (!numr_sign(&norm))
            errno = EDOM;
        else
            status = evaluate(&shifted, imaginary, exact, rule->base, num_eq(exact, NUM_ONE), precision, result);
    }
    num_destroy(&exact);
    numr_destroy(&norm);
    numr_destroy(squares + 1);
    numr_destroy(squares);
    numr_destroy(&shifted);
    return status;
}
