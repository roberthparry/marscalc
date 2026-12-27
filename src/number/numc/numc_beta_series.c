/**
 * @file numc_beta_series.c
 * @brief Convergent complex Beta expansions near positive integral real shape coordinates.
 *
 * The Euler terms cancel using an independently retained original sum. Factored symmetric power
 * differences retain unequal tiny imaginary coordinates without subtracting large Gamma values.
 * Short rising factors use log1p of squared ratios and atan, preserving their tiny real parts.
 * A geometric zeta-series tail limits truncation; final independent widened rounded agreement
 * remains experimental rather than a universal rounding certificate. Only complete Numr-based
 * owners leave the temporary workspace, and no external numerical engine supplies digits.
 */
#include <errno.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numr_t *sources;
    unsigned first, second;
    size_t precision;
    number_t normalisation;
    __int128 smallest_scale;
    bool logarithmic;
    int status;
} series_request_t;

enum { Y, Z, W, YZ, W_SQUARED, EVEN, ODD, W_POWER, REAL, IMAGINARY, SERIES_VALUES };

static __int128 maximum(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

/* If d_k=y^k+z^k-(y+z)^k=-yz*h_(k-2), even h and odd h/(y+z)
 * have stable two-step recurrences. This avoids cancellation when one input is far smaller. */
static bool advance_powers(numf_t **v, size_t working)
{
    numf_t *temporary[5] = {0};
    bool ok = numf_replace(v + W_POWER, numf_binary(v[W_POWER], v[W_SQUARED], NUMF_MULTIPLY, working));
    if (ok) temporary[0] = numf_binary(v[W_SQUARED], v[ODD], NUMF_MULTIPLY, working);
    temporary[1] = temporary[0] ? numf_binary(v[YZ], v[EVEN], NUMF_MULTIPLY, working) : NULL;
    temporary[2] = temporary[1] ? numf_binary(temporary[0], temporary[1], NUMF_SUBTRACT, working) : NULL;
    temporary[3] = temporary[2] ? numf_binary(temporary[2], v[W_POWER], NUMF_ADD, working) : NULL;
    temporary[4] = temporary[3] ? numf_binary(v[YZ], v[ODD], NUMF_MULTIPLY, working) : NULL;
    ok = temporary[4] && numf_replace(v + ODD, numf_binary(temporary[3], temporary[4], NUMF_SUBTRACT, working)) &&
         numf_replace(v + ODD, numf_binary(v[ODD], v[W_POWER], NUMF_ADD, working));
    if (ok) { numf_free(v[EVEN]); v[EVEN] = temporary[3]; temporary[3] = NULL; }
    numf_clear(temporary, 5);
    return ok;
}

static bool rising_corrections(numf_t **v, const series_request_t *request, size_t working)
{
    const unsigned count[] = {request->first - 1, request->second - 1, request->first + request->second - 1};
    for (unsigned side = 0; side < 3; ++side) {
        for (unsigned index = 1; index <= count[side]; ++index) {
            numf_t *term[4] = {numf_with_long(v[Y + side], index, NUMF_DIVIDE, working + 32)};
            term[1] = term[0] ? numf_binary(term[0], term[0], NUMF_MULTIPLY, working) : NULL;
            term[2] = term[1] ? numf_eval_work(NUMF_LOG1P, term[1], working) : NULL;
            term[3] = term[2] ? numf_eval_work(NUMF_ATAN, term[0], working) : NULL;
            if (term[2]) term[2] = numf_scaled_take(term[2], -1, false);
            numf_operation_t operation = side == 2 ? NUMF_SUBTRACT : NUMF_ADD;
            bool ok = term[2] && term[3] &&
                      numf_replace(v + REAL, numf_binary(v[REAL], term[2], operation, working)) &&
                      numf_replace(v + IMAGINARY, numf_binary(v[IMAGINARY], term[3], operation, working));
            numf_clear(term, 4);
            if (!ok) return false;
        }
    }
    return true;
}

static int series_parts(const series_request_t *request, size_t working, numf_t **rounded)
{
    numf_t *v[SERIES_VALUES] = {0}, *exponential[2] = {0};
    int status = -1;
    for (unsigned index = 0; index < 3; ++index) {
        v[Y + index] = numr_float_copy(request->sources + 1 + 2 * index, working + 32);
        if (!v[Y + index]) goto finish;
    }
    v[YZ] = numf_binary(v[Y], v[Z], NUMF_MULTIPLY, working + 32);
    v[W_SQUARED] = v[YZ] ? numf_binary(v[W], v[W], NUMF_MULTIPLY, working) : NULL;
    v[EVEN] = v[W_SQUARED] ? numf_small(2, working) : NULL;
    v[ODD] = v[EVEN] ? numf_small(3, working) : NULL;
    v[W_POWER] = v[ODD] ? numf_small(1, working) : NULL;
    numr_t normalisation = num_real_borrow(request->normalisation);
    numf_t *constant = v[W_POWER] ? numr_float_copy(&normalisation, working + 32) : NULL;
    v[REAL] = constant ? numf_eval_work(NUMF_LOG, constant, working) : NULL;
    numf_free(constant);
    v[IMAGINARY] = v[REAL] ? numf_small(0, working) : NULL;
    if (!v[IMAGINARY]) goto finish;
    __int128 rho = maximum(numf_top(v[Y]), maximum(numf_top(v[Z]), numf_top(v[W]))) + 1;
    bool completed = false;
    for (unsigned order = 2; order <= NUMF_LOGGAMMA_SERIES_MAX_ORDER; ++order) {
        if (!(order & 1) && order > 2 && !advance_powers(v, working)) goto finish;
        numf_t *factor = order & 1 ? numf_binary(v[W], v[ODD], NUMF_MULTIPLY, working) :
                                    numf_with_precision(v[EVEN], working);
        numf_t *term = factor ? numf_binary(v[YZ], factor, NUMF_MULTIPLY, working) : NULL;
        numf_free(factor);
        const numf_t *coefficient = term ? numf_loggamma_series_coefficient(order, working + 32) : NULL;
        if (!coefficient || !numf_replace(&term, numf_binary(term, coefficient, NUMF_MULTIPLY, working))) {
            numf_free(term);
            goto finish;
        }
        /* d_k contributes a minus sign; (-i)^k adds the alternating real/imaginary phase. */
        if ((order & 3) == 0 || (order & 3) == 3) term = numf_scaled_take(term, 0, true);
        unsigned coordinate = order & 1 ? IMAGINARY : REAL;
        bool ok = term && numf_replace(v + coordinate, numf_binary(v[coordinate], term, NUMF_ADD, working));
        numf_free(term);
        if (!ok) goto finish;
        /* zeta(k)<2 and rho<1/2 bound all three remaining power series by8*rho^(k+1). */
        if (((__int128)order + 1) * rho + 3 < request->smallest_scale - working - 16) {
            completed = true;
            break;
        }
    }
    if (!completed) { status = 0; goto finish; }
    if (!rising_corrections(v, request, working)) goto finish;
    numf_t **work = v + REAL;
    if (!request->logarithmic) {
        if (!numc_elementary_work_parts(v[REAL], v[IMAGINARY], NUMF_EXP, working,
                                         exponential, exponential + 1)) goto finish;
        work = exponential;
    }
    for (unsigned part = 0; part < 2; ++part) {
        if (numf_is_zero(work[part])) { status = 0; goto finish; }
        rounded[part] = numf_with_precision(work[part], request->precision);
        if (!rounded[part]) goto finish;
    }
    status = 1;
finish:
    numf_clear(v, SERIES_VALUES); numf_clear(exponential, 2);
    if (status < 1) numf_clear(rounded, 2);
    return status;
}

static void *series_workspace(void *context)
{
    series_request_t *request = context;
    request->status = 0;
    numf_t *previous[2] = {0};
    numc_t *answer = NULL;
    for (size_t extra = 96; extra <= 1536 && request->precision <= 63840 - extra; extra *= 2) {
        numf_t *rounded[2] = {0};
        int status = series_parts(request, request->precision + extra, rounded);
        if (status < 1) { request->status = status; break; }
        bool accepted = numf_same_rounding(previous[0], rounded[0]) && numf_same_rounding(previous[1], rounded[1]);
        numf_clear(previous, 2);
        if (accepted) {
            answer = numc_capture_floats(rounded[0], rounded[1]);
            numf_clear(rounded, 2);
            request->status = answer ? 1 : -1;
            break;
        }
        previous[0] = rounded[0]; previous[1] = rounded[1];
    }
    numf_clear(previous, 2);
    return answer;
}

/* Original-sum and sign admissions protect the short expansion's component scales and branch. */
int numc_beta_near_integers(const numr_t sources[6], unsigned first, unsigned second, bool logarithmic,
                             size_t precision, numc_t **result)
{
    if (!sources || !result || !first || !second || first > 8 || second > 8 || first + second > 8 ||
        !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (precision > 63680 || numr_is_zero(sources + 1) || numr_is_zero(sources + 3) ||
        numr_is_zero(sources + 5)) return 0;
    if ((first != 1 || second != 1) && numr_sign(sources + 1) != numr_sign(sources + 3)) return 0;
    int saved_errno = errno;
    numf_t *probe[3] = {0};
    __int128 top[3];
    for (unsigned index = 0; index < 3; ++index) {
        probe[index] = numr_float_copy(sources + 1 + 2 * index, 64);
        if (!probe[index]) { numf_clear(probe, 3); return -1; }
        top[index] = numf_top(probe[index]);
    }
    numf_clear(probe, 3);
    __int128 largest = maximum(top[0], top[1]);
    __int128 real_scale = first == 1 && second == 1 ? 2 * largest - 8 : -2;
    __int128 imaginary_scale = first == 1 && second == 1 ? top[2] - 4 : largest - 8;
    __int128 smallest = real_scale < imaginary_scale ? real_scale : imaginary_scale;
    __int128 rho = maximum(largest, top[2]) + 1;
    /* The same geometric tail used by the evaluator must fit both initial widened attempts.
     * Below1/64 the linear/quadratic component bounds retain more than six bits of slack. */
    if (largest > -6 || top[2] < largest - 16 ||
        (NUMF_LOGGAMMA_SERIES_MAX_ORDER + 1) * rho + 3 >= smallest - (__int128)precision - 224) {
        errno = saved_errno;
        return 0;
    }
    number_t factors[5] = {0};
    factors[0] = num_factorial(first - 1);
    factors[1] = num_factorial(second - 1);
    factors[2] = num_factorial(first + second - 1);
    factors[3] = num_mul(factors[0], factors[1]);
    factors[4] = num_div(factors[3], factors[2]);
    series_request_t request = {.sources = sources, .first = first, .second = second,
        .precision = precision, .normalisation = factors[4], .logarithmic = logarithmic, .status = -1};
    request.smallest_scale = smallest;
    numc_t *answer = num_is_valid(factors[4]) ? numf_workspace_run(series_workspace, &request) : NULL;
    for (unsigned index = 0; index < 5; ++index) num_destroy(factors + index);
    if (answer) { *result = answer; errno = saved_errno; return 1; }
    if (!request.status) errno = saved_errno;
    return request.status;
}
