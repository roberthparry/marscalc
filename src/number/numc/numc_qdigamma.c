/**
 * @file numc_qdigamma.c
 * @brief Bounded Cartesian q-digamma series for positive real bases using native double-double work.
 *
 * Each public source retains its own real-only component. Native guarded logarithms and Cartesian
 * exponential work prepare the series, which creates no numerical owners per term. Separate absolute
 * coordinate intervals decide final rounding; unsupported or ambiguous work falls back to wider native
 * Cartesian evaluation. No reference numerical engine or host-mode mutation enters this implementation.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <math.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numr_t *sources;
    size_t precision;
    int status;
} request_t;

/* A true binary base scales both double-double coordinates exactly, removing accumulated power error. */
static int exact_binary_source(const request_t *request, const numf_t *base, bool reciprocal)
{
    if (numr_is_named(request->sources)) return 0;
    numf_view_t view;
    if (!numf_borrow(base, &view)) return -1;
    if (view.count != 1 || view.words[0] != 1 || view.scale > -1 || view.scale < -16) return 0;
    number_t candidate = num_ldexp(NUM_ONE, reciprocal ? -(int)view.scale : (int)view.scale);
    if (!num_is_valid(candidate)) return -1;
    numr_t expected = num_real_borrow(candidate);
    numr_t difference = numr_binary(request->sources, &expected, NUMR_SUBTRACT, 160);
    int status = numr_kind(&difference) ? numr_is_zero(&difference) : -1;
    numr_destroy(&difference); num_destroy(&candidate);
    return status;
}

static void *evaluate(void *context)
{
    request_t *request = context;
    const size_t working = 160;
    numf_t *input[3] = {0}, *one = NULL, *base = NULL, *gap = NULL, *logarithm = NULL, *gap_log = NULL;
    numf_t *product[2] = {0}, *power[2] = {0}, *rounded[2] = {0};
    numc_t *result = NULL;
    for (unsigned i = 0; i < 3; ++i) {
        input[i] = numr_float_copy(request->sources + i, working);
        if (!input[i]) goto finish;
    }
    double original = numf_to_double(input[0]), real = numf_to_double(input[1]), imaginary = numf_to_double(input[2]);
    bool reciprocal = original > 1;
    double reduced = reciprocal ? 1 / original : original;
    if (!isfinite(original) || reduced < .0625 || reduced > .9375 ||
        !isfinite(real) || real < -4 || real > 32 || !isfinite(imaginary) || fabs(imaginary) > 4) {
        request->status = 0; goto finish;
    }
    one = numf_small(1, working);
    logarithm = numf_eval_work(NUMF_LOG, input[0], working);
    base = reciprocal ? (one ? numf_binary(one, input[0], NUMF_DIVIDE, working) : NULL) :
                        numf_with_precision(input[0], working);
    if (!one || !logarithm || !base) goto finish;
    if (reciprocal && !numf_replace(&logarithm, numf_scaled(logarithm, 0, true, working))) goto finish;
    gap = numf_binary(one, base, NUMF_SUBTRACT, working);
    gap_log = gap ? numf_eval_work(NUMF_LOG, gap, working) : NULL;
    for (unsigned i = 0; i < 2; ++i) product[i] = numf_binary(logarithm, input[i + 1], NUMF_MULTIPLY, working);
    if (!gap_log || !product[0] || !product[1] ||
        !numc_elementary_work_parts(product[0], product[1], NUMF_EXP, working, power, power + 1)) goto finish;
    qfloat_t q = numf_to_qfloat(base), l = numf_to_qfloat(logarithm);
    qfloat_t p[] = {numf_to_qfloat(power[0]), numf_to_qfloat(power[1])};
    qfloat_t sum[] = {numf_to_qfloat(gap_log), QF_ZERO};
    sum[0].hi = -sum[0].hi; sum[0].lo = -sum[0].lo;
    if (hypot(p[0].hi, p[1].hi) > 65536) { request->status = 0; goto finish; }
    bool done = false;
    for (unsigned k = 0; k < 4096; ++k) {
        qfloat_t dr = qf_sub(QF_ONE, p[0]);
        if (hypot(dr.hi, p[1].hi) < .0078125) { request->status = 0; goto finish; }
        qfloat_t norm = qf_add(qf_mul(dr, dr), qf_mul(p[1], p[1]));
        /* p/(1-p)=1/(1-p)-1; the imaginary numerator is exactly Im(p). */
        qfloat_t quotient[] = {qf_sub(qf_div(dr, norm), QF_ONE), qf_div(p[1], norm)};
        for (unsigned i = 0; i < 2; ++i) {
            sum[i] = qf_add(sum[i], qf_mul(l, quotient[i]));
            p[i] = qf_mul(p[i], q);
        }
        if ((k & 7u) == 7u && hypot(p[0].hi, p[1].hi) < 0x1p-100) { done = true; break; }
    }
    if (!done || !isfinite(sum[0].hi) || !isfinite(sum[1].hi)) { request->status = 0; goto finish; }
    if (reciprocal) {
        qfloat_t offset = qf_sub(numf_to_qfloat(input[1]), (qfloat_t){1.5, 0});
        sum[0] = qf_sub(sum[0], qf_mul(offset, l));
        sum[1] = qf_sub(sum[1], qf_mul(numf_to_qfloat(input[2]), l));
    }
    int binary = exact_binary_source(request, base, reciprocal);
    if (binary < 0) goto finish;
    /* With exact binary rescaling there are fewer than128 rounded term additions. The separated
     * first denominator, exact later scaling and106-bit captures bound both absolute errors by2^-80. */
    __int128 radius = binary ? -80 : -62;
    request->status = 1;
    for (unsigned i = 0; i < 2; ++i) {
        numf_t *value = numf_from_qfloat(sum[i], 106);
        __int128 coordinate_radius = radius;
        /* For a real base below one, all imaginary series terms have the same sign. When the
         * initial imaginary power is separated from the capture error, no cancellation amplifies
         * its relative error; the bounded work and double-double recurrence retain68 bits. */
        if (value && i == 1 && !reciprocal && numf_top(power[1]) >= -60 &&
            numf_top(value) - 68 < coordinate_radius) coordinate_radius = numf_top(value) - 68;
        int status = value ? numf_round_absolute(value, coordinate_radius, request->precision, rounded + i) : -1;
        numf_free(value);
        if (status <= 0) { request->status = status; goto finish; }
    }
    result = numc_capture_floats(rounded[0], rounded[1]);
    if (!result) request->status = -1;
finish:
    numf_clear(input, 3); numf_free(one); numf_free(base); numf_free(gap); numf_free(logarithm); numf_free(gap_log);
    numf_clear(product, 2); numf_clear(power, 2); numf_clear(rounded, 2);
    return result;
}

/* A separated denominator and bounded power sum keep both coordinate errors below2^-62. */
int numc_qdigamma_short(const numr_t sources[3], size_t precision, numc_t **result)
{
    if (!sources || !result || !num_precision_valid(precision)) { errno = EINVAL; return -1; }
    if (precision > 53 || fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 0;
    request_t request = {sources, precision, -1};
    numc_t *answer = numf_workspace_run(evaluate, &request);
    if (request.status > 0 && answer) *result = answer;
    else if (answer) { numc_free(answer); request.status = -1; errno = EINVAL; }
    return request.status;
}
