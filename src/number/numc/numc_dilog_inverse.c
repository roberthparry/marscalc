/**
 * @file numc_dilog_inverse.c
 * @brief Residual-certified native inverse dilogarithm germ over two original Numr coordinates.
 *
 * Captured targets have L1 norm at most33/128; source uncertainty keeps the original norm below9/32.
 * On |z|=1/3, |Li2(z)-z|<=1/24<1/3-9/32, so Rouche isolates one root in that disk.
 * Trials remain within17/32. There |Li2'(z)-1|<=17/30, hence root distance is at most
 * 30/13 times the forward residual norm. A factor eight bounds each root-coordinate error
 * from a shared Cartesian residual bound. Only final component enclosures accept a result.
 * Newton arithmetic proposes trials; it never supplies an acceptance certificate. Persistent
 * Numc storage remains two independent Numr values, with all original coordinates recaptured.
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
    const numc_t *source;
    size_t precision;
} request_t;

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static const numf_t *part(const numc_t *value, unsigned coordinate)
{
    return numr_ordinary_float_borrow(numc_component(value, coordinate));
}

static __int128 top(const numc_t *value)
{
    return maximum(numf_top(part(value, 0)), numf_top(part(value, 1)));
}

static numc_t *capture(const numc_t *source, size_t working)
{
    numf_t *values[2] = {0};
    numc_t *result = NULL;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
        numf_t *owned = NULL;
        const numf_t *value = numr_float_operand(numc_component(source, coordinate), working + 32, &owned);
        values[coordinate] = value ? numf_with_precision(value, working) : NULL;
        numf_free(owned);
        if (!values[coordinate])
            goto finish;
    }
    result = numc_capture_floats(values[0], values[1]);
finish:
    numf_clear(values, 2);
    return result;
}

/* At >=96 work bits, source/candidate rounding is far below the mathematical
 * slack between33/128 and9/32, or between1/2 and17/32 respectively. */
static int within(const numc_t *value, uint64_t numerator, int scale, size_t working)
{
    numf_t *absolute[2] = {0}, *sum = NULL;
    numf_t *bound = numf_from_words(&numerator, 1, scale, false, working);
    int status = -1;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
        const numf_t *component = part(value, coordinate);
        numf_view_t view;
        if (!component || !numf_borrow(component, &view))
            goto finish;
        absolute[coordinate] = numf_scaled(component, 0, view.negative, working + 32);
        if (!absolute[coordinate])
            goto finish;
    }
    sum = numf_binary(absolute[0], absolute[1], NUMF_ADD, working + 32);
    if (sum && bound)
        status = numf_order(sum, bound) <= 0;
finish:
    numf_clear(absolute, 2);
    numf_free(sum);
    numf_free(bound);
    return status;
}

static numc_t *slope(const numc_t *point, size_t working)
{
    numc_t *opposite = numc_neg(point), *logarithm = NULL, *result = NULL;
    numf_t *logs[2] = {0};
    if (opposite && numc_elementary_work_parts(part(opposite, 0), part(opposite, 1), NUMF_LOG1P,
                                               working, logs, logs + 1))
        logarithm = numc_capture_floats(logs[0], logs[1]);
    if (logarithm)
        result = numc_binary(logarithm, opposite, NUMR_DIVIDE, working);
    numf_clear(logs, 2);
    numc_free(opposite);
    numc_free(logarithm);
    return result;
}

static int certify(const numc_t *point, const numc_t *target, const numc_t *value,
                   const numc_t *residual, __int128 forward_error,
                   size_t working, size_t precision, numc_t **result)
{
    __int128 error = INT64_MIN;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
        __int128 forward_top = numf_top(part(value, coordinate));
        __int128 target_top = numf_top(part(target, coordinate));
        error = maximum(error, numf_top(part(residual, coordinate)));
        error = maximum(error, forward_error);
        error = maximum(error, target_top - working + 2);
        error = maximum(error, maximum(forward_top, target_top) - working + 3);
    }
    /* Four forward/capture/arithmetic terms fit in two extra bits; the global
     * inverse derivative bound and Euclidean norm cost fewer than three more. */
    error += 5;
    numf_t *rounded[2] = {0};
    int status = 0;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
        const numf_t *component = part(point, coordinate);
        __int128 exponent = numf_top(component);
        __int128 allowance = error - exponent + numf_precision(component);
        if (exponent == INT64_MIN || allowance > UINT_MAX) {
            status = 0;
            goto finish;
        }
        status = numf_round_relative(component, allowance < 0 ? 0 : (unsigned)allowance,
                                      precision, rounded + coordinate);
        if (status <= 0)
            goto finish;
    }
    *result = numc_capture_floats(rounded[0], rounded[1]);
    status = *result ? 1 : -1;
finish:
    numf_clear(rounded, 2);
    return status;
}

static void clear(numc_t **values, size_t count)
{
    for (size_t index = 0; index < count; ++index)
        numc_free(values[index]);
}

static int solve(const request_t *request, size_t goal, numc_t **result)
{
    numc_t *point = NULL;
    int status = -1;
    for (size_t stage = 32;; stage = stage > goal / 2 ? goal : stage * 2) {
        size_t working = stage + 64;
        numc_t *target = capture(request->source, working);
        numc_t *expanded = target ? point ? numc_with_precision(point, working) : numc_clone(target) : NULL;
        if (!expanded) {
            numc_free(target);
            goto finish;
        }
        numc_free(point);
        point = expanded;
        bool advanced = false;
        for (unsigned iteration = 0; iteration < 48; ++iteration) {
            numf_t *forward_parts[2] = {0};
            __int128 forward_error = 0;
            int evaluated = request->precision <= 64 && stage <= 64 ?
                numc_dilog_work_parts(part(point, 0), part(point, 1), 106,
                                       forward_parts, forward_parts + 1, &forward_error) : 0;
            /* The fixed grid may be accurate enough for low-budget roots, but
             * its absolute radius must still resolve the current Newton scale.
             * Later stages always use progressively wider logarithmic work. */
            if (evaluated > 0 && forward_error > top(point) - (__int128)stage - 16) {
                numf_clear(forward_parts, 2);
                evaluated = 0;
            }
            if (!evaluated)
                evaluated = numc_dilog_work_parts(part(point, 0), part(point, 1), working + 80,
                                                   forward_parts, forward_parts + 1, &forward_error);
            numc_t *v[5] = {evaluated > 0 ? numc_capture_floats(forward_parts[0], forward_parts[1]) : NULL};
            numf_clear(forward_parts, 2);
            if (!evaluated)
                errno = ERANGE;
            v[1] = v[0] ? numc_binary(v[0], target, NUMR_SUBTRACT, working) : NULL;
            if (!v[1]) {
                clear(v, 5);
                numc_free(target);
                goto finish;
            }
            if (working >= request->precision + 16) {
                status = certify(point, target, v[0], v[1], forward_error, working, request->precision, result);
                if (status) {
                    clear(v, 5);
                    numc_free(target);
                    goto finish;
                }
                status = -1;
            }
            v[2] = slope(point, working);
            v[3] = v[2] ? numc_binary(v[1], v[2], NUMR_DIVIDE, working) : NULL;
            v[4] = v[3] ? numc_binary(point, v[3], NUMR_SUBTRACT, working) : NULL;
            int admitted = v[4] ? within(v[4], 1, -1, working) : -1;
            if (!admitted) {
                numc_free(v[4]);
                v[4] = numc_binary(point, target, NUMR_ADD, working);
                numf_t *halves[2] = {0};
                for (unsigned coordinate = 0; v[4] && coordinate < 2; ++coordinate)
                    halves[coordinate] = numf_scaled(part(v[4], coordinate), -1, false, working);
                numc_t *midpoint = halves[0] && halves[1] ? numc_capture_floats(halves[0], halves[1]) : NULL;
                numf_clear(halves, 2);
                numc_free(v[4]);
                v[4] = midpoint;
                admitted = v[4] ? within(v[4], 1, -1, working) : -1;
            }
            if (admitted <= 0) {
                clear(v, 5);
                numc_free(target);
                if (!admitted)
                    errno = ERANGE;
                goto finish;
            }
            bool close = top(v[3]) < top(point) - (__int128)stage - 4;
            close |= numf_same_rounding(part(point, 0), part(v[4], 0)) &&
                     numf_same_rounding(part(point, 1), part(v[4], 1));
            numc_free(point);
            point = v[4];
            v[4] = NULL;
            clear(v, 5);
            if (close) {
                advanced = true;
                break;
            }
        }
        numc_free(target);
        if (!advanced) {
            errno = ERANGE;
            goto finish;
        }
        if (stage == goal) {
            status = 0;
            goto finish;
        }
    }
finish:
    numc_free(point);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    if (numr_is_zero(numc_component(request->source, NUMC_REAL))) {
        numf_t *parts[2] = {0};
        int status = numf_dilog_inverse_imaginary_parts(numc_component(request->source, NUMC_IMAGINARY),
                                                       request->precision, parts, parts + 1);
        numc_t *result = status > 0 ? numc_capture_floats(parts[0], parts[1]) : NULL;
        numf_clear(parts, 2);
        if (status)
            return result;
    }
    numc_t *initial = capture(request->source, 96);
    int admitted = initial ? within(initial, 33, -7, 96) : -1;
    numc_free(initial);
    if (admitted <= 0) {
        if (!admitted)
            errno = EDOM;
        return NULL;
    }
    bool tried_exact = false;
    for (size_t extra = 64; extra <= 16384; extra *= 2) {
        if (request->precision > 63872 - extra) {
            errno = ERANGE;
            return NULL;
        }
        numc_t *result = NULL;
        int status = solve(request, request->precision + extra, &result);
        if (status < 0)
            return NULL;
        if (status > 0)
            return result;
        if (!tried_exact) {
            tried_exact = true;
            numf_t *parts[2] = {0};
            status = numf_dilog_inverse_small_parts(numc_component(request->source, NUMC_REAL),
                                                     numc_component(request->source, NUMC_IMAGINARY),
                                                     request->precision, parts, parts + 1);
            result = status > 0 ? numc_capture_floats(parts[0], parts[1]) : NULL;
            numf_clear(parts, 2);
            if (status)
                return result;
        }
    }
    errno = ERANGE;
    return NULL;
}

/* Retain both original real-only coordinates until the selected local root is independently enclosed. */
numc_t *numc_dilog_inverse(const numc_t *source, size_t precision)
{
    if (!source || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numc_is_real(source)) {
        errno = EDOM;
        return NULL;
    }
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
        const numr_t *component = numc_component(source, coordinate);
        if (numr_kind(component) == NUMR_INTEGER && !numr_is_zero(component)) {
            errno = EDOM;
            return NULL;
        }
    }
    request_t request = {source, precision};
    return numf_workspace_run(evaluate, &request);
}
