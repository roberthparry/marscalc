/**
 * @file numf_beta.c
 * @brief Native real beta reconstruction from the Gamma family's shared work values and enclosures.
 *
 * The public family supplies independently captured original arguments and their sum, rejects proved
 * poles and resolves exact cancellations. Finite Gamma work avoids rounding three intermediate public
 * results. Propagated relative radii enclose their quotient. Logarithmic output rounds the combined
 * log-Gamma interval directly; the same work reconstructs beta when an intermediate Gamma overflows.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

static bool captured_pole(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && (!view.count || (view.negative && view.scale >= 0));
}

/* Three relative input intervals smaller than 1/16 propagate through one product and one quotient
 * with amplification below eight. Two arithmetic roundings add fewer than eight working ulps. */
static int beta_quotient(const numf_t *const sources[3], size_t working, size_t precision, numf_t **result)
{
    numf_t *values[4] = {0};
    __int128 relative = -(__int128)working + 4;
    int status = -1;
    for (unsigned i = 0; i < 3; ++i) {
        __int128 error = 0;
        values[i] = numf_gamma_value_work(sources[i], working, &error);
        if (!values[i])
            goto finish;
        /* Gamma has no finite zeros. Saturated factors require the logarithmic ratio,
         * just as an exponent-range failure did before endpoint publication. */
        if (numf_classification(values[i]) == NUMF_CLASS_INFINITY || numf_is_zero(values[i])) {
            errno = EOVERFLOW;
            goto finish;
        }
        __int128 radius = error - numf_top(values[i]);
        if (radius > relative)
            relative = radius;
    }
    if (relative >= -4) {
        status = 0;
        goto finish;
    }
    values[3] = numf_binary(values[0], values[1], NUMF_MULTIPLY, working);
    if (!values[3] || !numf_replace(values + 3, numf_binary(values[3], values[2], NUMF_DIVIDE, working)))
        goto finish;
    __int128 allowance = relative + working + 4;
    status = allowance >= 0 && allowance <= UINT_MAX ?
        numf_round_relative(values[3], (unsigned)allowance, precision, result) : 0;
finish:
    numf_clear(values, 4);
    return status;
}

/* Preserve the common logarithmic interval before either Beta or a larger family composition rounds it. */
numf_t *numf_logbeta_value_work(const numf_t *const sources[3], size_t working,
                                bool *negative_beta, __int128 *error)
{
    if (!sources || !sources[0] || !sources[1] || !sources[2] || !negative_beta || !error ||
        working < 32 || !num_precision_valid(working)) {
        errno = EINVAL;
        return NULL;
    }
    numf_t *values[4] = {0}, *result = NULL;
    __int128 radius_max = INT64_MIN, peak = 0;
    bool negative = false;
    for (unsigned i = 0; i < 3; ++i) {
        bool sign = false;
        __int128 radius = 0;
        values[i] = numf_lgamma_value_work(sources[i], working, &sign, &radius);
        if (!values[i])
            goto finish;
        if (radius > radius_max)
            radius_max = radius;
        if (numf_top(values[i]) > peak)
            peak = numf_top(values[i]);
        negative ^= sign;
    }
    radius_max += 2;
    __int128 arithmetic = peak - working + 3;
    if (arithmetic > radius_max)
        radius_max = arithmetic;
    values[3] = numf_binary(values[0], values[1], NUMF_ADD, working);
    if (!values[3] || !numf_replace(values + 3, numf_binary(values[3], values[2], NUMF_SUBTRACT, working)))
        goto finish;
    result = values[3];
    values[3] = NULL;
    *negative_beta = negative;
    *error = radius_max;
finish:
    numf_clear(values, 4);
    return result;
}

/* The final exponential requires a log interval narrower than1/4; logarithmic output keeps its absolute radius. */
static int beta_logarithmic(const numf_t *const sources[3], bool logarithmic,
                            size_t working, size_t precision, numf_t **result)
{
    __int128 error = 0;
    bool negative = false;
    numf_t *value = numf_logbeta_value_work(sources, working, &negative, &error), *exponential_value = NULL;
    int status = -1;
    if (!value)
        goto finish;
    if (logarithmic) {
        if (negative) {
            errno = EDOM;
            goto finish;
        }
        status = numf_round_absolute(value, error + 1, precision, result);
        goto finish;
    }
    if (error >= -2) {
        status = 0;
        goto finish;
    }
    __int128 allowance = error + working + 4;
    __int128 exponential = numf_top(value) + 20 + 64u - (unsigned)__builtin_clzll(working);
    if (exponential > allowance)
        allowance = exponential;
    exponential_value = numf_eval_work(NUMF_EXP, value, working);
    if (!exponential_value)
        goto finish;
    if (negative)
        exponential_value = numf_take_scaled(&exponential_value, 0, true);
    if (!exponential_value)
        goto finish;
    status = allowance >= 0 && allowance <= UINT_MAX ?
        numf_round_relative(exponential_value, (unsigned)allowance, precision, result) : 0;
finish:
    numf_free(value);
    numf_free(exponential_value);
    return status;
}

/* The public family distinguishes actual poles from temporary captures rounded onto them. */
int numf_beta_enclosed(const numf_t *a, const numf_t *b, const numf_t *sum, bool logarithmic,
                       size_t working, size_t precision, numf_t **result)
{
    if (!a || !b || !sum || !result || working < 32 || working <= precision ||
        !num_precision_valid(working) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    const numf_t *sources[] = {a, b, sum};
    for (unsigned i = 0; i < 3; ++i)
        if (captured_pole(sources[i]))
            return 0;
    if (logarithmic)
        return beta_logarithmic(sources, true, working, precision, result);
    int status = beta_quotient(sources, working, precision, result);
    if (status >= 0 || errno != EOVERFLOW)
        return status;
    return beta_logarithmic(sources, false, working, precision, result);
}
