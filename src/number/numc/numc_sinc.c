/**
 * @file numc_sinc.c
 * @brief Native Cartesian sinc work with independent original-source component refinement.
 *
 * The public coordinator selects real-valued axes separately. Non-axis work retains the original
 * coordinates until each retry and evaluates sin(pi*z)/(pi*z). A magnitude-dependent error budget
 * includes phase sensitivity, hyperbolic growth and division by the original non-zero denominator.
 * Separate component endpoints must agree before publication; unresolved cancellation reports a
 * numerical resource failure rather than returning an unconverged approximation.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numr_t *source[2];
    size_t precision;
} request_t;

static int attempt(const request_t *request, size_t working, numc_t **result)
{
    numf_t *owned[2] = {0}, *angle[2] = {0}, *sine[2] = {0}, *value[2] = {0}, *rounded[2] = {0};
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
    int status = -1;
    if (!pi)
        goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        const numf_t *captured = numr_float_operand(request->source[c], working + 32, owned + c);
        if (!captured)
            goto finish;
        angle[c] = numf_binary(pi, captured, NUMF_MULTIPLY, working);
        if (!angle[c])
            goto finish;
    }
    if (!numc_elementary_work_parts(angle[0], angle[1], NUMF_SIN, working, sine, sine + 1))
        goto finish;
    const numf_t *numerator[2] = {sine[0], sine[1]}, *denominator[2] = {angle[0], angle[1]};
    if (!numc_quotient_work_parts(numerator, denominator, working, value))
        goto finish;
    /* |cos(w)| <= 1+|sin(w)| in the complex plane. Capture and elementary work therefore cost
     * at most a polynomial working-ulp budget times (1+|w|)*(1+|sin(w)|). Division contributes
     * the inverse denominator magnitude. Max-coordinate norms differ by at most sqrt(2); eighty
     * error powers include those conversions, pi capture and the fused Cartesian quotient. */
    unsigned length = 64u - (unsigned)__builtin_clzll(working);
    __int128 a = numf_top(angle[0]), b = numf_top(angle[1]);
    __int128 denominator_top = a > b ? a : b;
    a = numf_top(sine[0]); b = numf_top(sine[1]);
    __int128 growth = a > b ? a : b;
    if (growth < 0) growth = 0;
    __int128 phase = denominator_top > 0 ? denominator_top : 0;
    __int128 absolute_allowance = 80 + 2 * length + growth + phase - denominator_top;
    for (unsigned c = 0; c < 2; ++c) {
        __int128 top = numf_top(value[c]);
        __int128 radius = absolute_allowance - top;
        status = top == INT64_MIN || radius > UINT_MAX ? 0 :
            numf_round_relative(value[c], radius < 0 ? 0 : (unsigned)radius,
                                request->precision, rounded + c);
        if (status <= 0)
            goto finish;
    }
    *result = numc_capture_floats(rounded[0], rounded[1]);
    status = *result ? 1 : -1;
finish:
    numf_clear(owned, 2);
    numf_clear(angle, 2);
    numf_clear(sine, 2);
    numf_clear(value, 2);
    numf_clear(rounded, 2);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    for (size_t extra = 112; extra <= 28672; extra *= 2) {
        if (request->precision > SIZE_MAX - extra - 32 ||
            !num_precision_valid(request->precision + extra + 32)) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = request->precision + extra;
        numc_t *value = NULL;
        int status = attempt(request, working, &value);
        if (status < 0)
            return NULL;
        if (status > 0)
            return value;
    }
    errno = ERANGE;
    return NULL;
}

/* Retain independently typed original coordinates until the complete component enclosure succeeds. */
numc_t *numc_sinc(const numr_t *real, const numr_t *imaginary, size_t precision)
{
    if (numr_kind(real) == NUMR_INVALID || numr_kind(imaginary) == NUMR_INVALID ||
        !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    request_t request = {.source = {real, imaginary}, .precision = precision};
    return numf_workspace_run(evaluate, &request);
}
