/**
 * @file numf_sinc_inverse.c
 * @brief Native inverse normalised sinc with original-target defects and residual-certified roots.
 *
 * The real branch decreases from one to zero on [0,1]. Its derivative magnitude is at least x/4,
 * by restricting the integral pi*integral(t*sin(pi*x*t),t=0..1) to [0,1/2]. A residual R<x*x/16
 * places the root above x/2 and bounds its distance by8*R/x. Tiny roots use a cancellation-free
 * defect series; ordinary roots reuse native circular pairs. No reference numerical engine is used.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    numr_t source;
    size_t precision;
    bool defect;
} request_t;

static unsigned length(size_t value)
{
    return 64u - (unsigned)__builtin_clzll(value);
}

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static numf_t *target_capture(const numr_t *source, bool defect, size_t working)
{
    numr_t distance = {0};
    const numr_t *target = source;
    if (defect) {
        numr_t unit = num_real_borrow(NUM_ONE);
        distance = numr_binary(&unit, source, NUMR_SUBTRACT, working + 32);
        if (numr_kind(&distance) == NUMR_INVALID)
            return NULL;
        target = &distance;
    }
    numf_t *owned = NULL;
    const numf_t *captured = numr_float_operand(target, working + 32, &owned);
    numf_t *result = captured ? numf_with_precision(captured, working) : NULL;
    numf_free(owned);
    numr_destroy(&distance);
    return result;
}

/* On x<1/4 the alternating defect and its positive slope retain their leading x*x and x factors.
 * Successive terms shrink by at least32 after the first. The rounded recurrence, weighted slope
 * sum, source/pi captures and omitted tail fit below2^(32+2*bit_length(q)) relative working ulps. */
static bool defect_series(const numf_t *x, size_t working, numf_t **value, numf_t **slope, __int128 *error)
{
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
    numf_t *v[7] = {pi ? numf_binary(pi, x, NUMF_MULTIPLY, working) : NULL};
    bool ok = false;
    v[1] = v[0] ? numf_binary(v[0], v[0], NUMF_MULTIPLY, working) : NULL;
    v[2] = v[1] ? numf_with_long(v[1], 6, NUMF_DIVIDE, working) : NULL;
    v[3] = v[2] ? numf_clone(v[2]) : NULL;
    v[4] = v[2] ? numf_clone(v[2]) : NULL;
    if (!v[3] || !v[4])
        goto finish;
    for (long k = 2; k < 32768; ++k) {
        if (!numf_replace(v + 2, numf_binary(v[2], v[1], NUMF_MULTIPLY, working)) ||
            !numf_replace(v + 2, numf_with_long(v[2], (2 * k) * (2 * k + 1), NUMF_DIVIDE, working)))
            goto finish;
        v[2] = numf_scaled_take(v[2], 0, true);
        if (!v[2] || !numf_replace(v + 3, numf_binary(v[3], v[2], NUMF_ADD, working)) ||
            !numf_replace(v + 5, numf_with_long(v[2], k, NUMF_MULTIPLY, working)) ||
            !numf_replace(v + 4, numf_binary(v[4], v[5], NUMF_ADD, working)))
            goto finish;
        if (numf_top(v[2]) < numf_top(v[3]) - working - 12) {
            v[6] = numf_binary(v[4], x, NUMF_DIVIDE, working);
            v[6] = numf_scaled_take(v[6], 1, false);
            if (!v[6])
                goto finish;
            *value = v[3];
            *slope = v[6];
            *error = numf_top(v[3]) - working + 32 + 2 * length(working);
            v[3] = v[6] = NULL;
            ok = true;
            break;
        }
    }
    if (!ok)
        errno = ERANGE;
finish:
    numf_clear(v, 7);
    return ok;
}

static bool circular_pair(const numf_t *x, bool defect, size_t working,
                          numf_t **value, numf_t **slope, __int128 *error)
{
    numf_t *v[8] = {numf_small(1, working)}, *sine = NULL, *cosine = NULL;
    uint64_t one = 1;
    numf_t *half = numf_from_words(&one, 1, -1, false, working);
    bool reflected = half && numf_order(x, half) > 0, ok = false;
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
    v[1] = !half || !v[0] ? NULL : reflected ? numf_binary(v[0], x, NUMF_SUBTRACT, working) : numf_clone(x);
    v[2] = pi && v[1] ? numf_binary(pi, v[1], NUMF_MULTIPLY, working) : NULL;
    if (!v[2] || !numf_sincos_work(v[2], working, &sine, &cosine))
        goto finish;
    if (reflected)
        cosine = numf_scaled_take(cosine, 0, true);
    v[3] = cosine ? numf_binary(pi, x, NUMF_MULTIPLY, working) : NULL;
    v[4] = v[3] ? numf_binary(sine, v[3], NUMF_DIVIDE, working) : NULL;
    v[5] = v[4] ? numf_binary(cosine, v[4], NUMF_SUBTRACT, working) : NULL;
    v[6] = v[5] ? numf_binary(v[5], x, NUMF_DIVIDE, working) : NULL;
    if (defect) {
        v[7] = v[6] ? numf_binary(v[0], v[4], NUMF_SUBTRACT, working) : NULL;
        v[6] = numf_scaled_take(v[6], 0, true);
    } else {
        v[7] = v[4];
        v[4] = NULL;
    }
    if (!v[6] || !v[7])
        goto finish;
    *value = v[7];
    *slope = v[6];
    *error = -(__int128)working + 32 + 2 * length(working);
    v[6] = v[7] = NULL;
    ok = true;
finish:
    numf_free(half);
    numf_free(sine);
    numf_free(cosine);
    numf_clear(v, 8);
    return ok;
}

static numf_t *seed(const numf_t *target, bool defect, size_t working)
{
    numf_t *temporary = defect ? numf_with_long(target, 6, NUMF_MULTIPLY, working) :
                               numf_with_long(target, 1, NUMF_ADD, working);
    numf_t *value = NULL;
    if (defect) {
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
        numf_t *root = temporary ? numf_sqrt(temporary, working) : NULL;
        value = root && pi ? numf_binary(root, pi, NUMF_DIVIDE, working) : NULL;
        numf_free(root);
    } else {
        numf_t *one = numf_small(1, working);
        value = temporary && one ? numf_binary(one, temporary, NUMF_DIVIDE, working) : NULL;
        numf_free(one);
    }
    numf_free(temporary);
    return value;
}

static int certify(const numf_t *x, const numf_t *target, const numf_t *value,
                    const numf_t *residual, __int128 forward_error, size_t precision, numf_t **result)
{
    size_t working = numf_precision(x);
    __int128 top = numf_top(x);
    __int128 error = maximum(forward_error, numf_top(residual));
    error = maximum(error, numf_top(target) - working + 2);
    error = maximum(error, maximum(numf_top(value), numf_top(target)) - working + 3) + 2;
    if (top == INT64_MIN || error >= 2 * top - 6)
        return 0;
    __int128 root_error = error + 4 - top;
    __int128 radius = root_error - top + working;
    return radius > UINT_MAX ? 0 :
        numf_round_relative(x, radius < 0 ? 0 : (unsigned)radius, precision, result);
}

static int solve(const request_t *request, size_t goal, numf_t **result)
{
    numf_t *x = NULL;
    int status = -1;
    size_t stage = 32;
    for (;;) {
        size_t working = stage + 64;
        numf_t *target = target_capture(&request->source, request->defect, working);
        if (!target)
            goto finish;
        bool ready = x ? numf_replace(&x, numf_with_precision(x, working)) :
                         (x = seed(target, request->defect, working)) != NULL;
        if (!ready) {
            numf_free(target);
            goto finish;
        }
        bool advanced = false;
        for (unsigned iteration = 0; iteration < 64; ++iteration) {
            numf_t *v[6] = {0};
            __int128 error;
            bool ok = request->defect && numf_top(x) < -1 ?
                defect_series(x, working, v, v + 1, &error) :
                circular_pair(x, request->defect, working, v, v + 1, &error);
            v[2] = ok ? numf_binary(v[0], target, NUMF_SUBTRACT, working) : NULL;
            if (!v[2]) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            if (working >= request->precision + 16) {
                status = certify(x, target, v[0], v[2], error, request->precision, result);
                if (status) {
                    numf_clear(v, 6);
                    numf_free(target);
                    goto finish;
                }
                status = -1;
            }
            v[3] = numf_binary(v[2], v[1], NUMF_DIVIDE, working);
            numf_view_t correction;
            if (!v[3] || !numf_borrow(v[3], &correction)) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            bool close = numf_top(v[3]) <= numf_top(x) - stage - 6;
            if (numf_top(v[3]) >= numf_top(x) - 1 &&
                !numf_replace(v + 3, numf_scaled(x, -1, correction.negative, working))) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            v[4] = numf_binary(x, v[3], NUMF_SUBTRACT, working);
            v[5] = numf_small(1, working);
            if (!v[4] || !v[5]) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            if (numf_order(v[4], v[5]) > 0) {
                if (!numf_replace(v + 4, numf_with_long(x, 1, NUMF_ADD, working))) {
                    numf_clear(v, 6);
                    numf_free(target);
                    goto finish;
                }
                v[4] = numf_scaled_take(v[4], -1, false);
            }
            close |= v[4] && numf_same_rounding(x, v[4]);
            if (!v[4]) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            numf_free(x);
            x = v[4];
            v[4] = NULL;
            numf_clear(v, 6);
            if (close) {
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
    numf_free(x);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    for (size_t extra = 64; extra <= 16384; extra *= 2) {
        if (request->precision > 65440 - extra) {
            errno = ERANGE;
            return NULL;
        }
        numf_t *result = NULL;
        int status = solve(request, request->precision + extra, &result);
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

/* The source's exact distance from one is retained before selecting the stable inverse equation. */
numf_t *numf_sinc_inverse(const numr_t *source, size_t precision)
{
    if (numr_kind(source) == NUMR_INVALID || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_sign(source) < 0) {
        errno = EDOM;
        return NULL;
    }
    if (numr_is_zero(source))
        return numf_small(1, precision);
    numf_t *distance = target_capture(source, true, 64);
    numf_view_t view;
    if (!distance || !numf_borrow(distance, &view)) {
        numf_free(distance);
        return NULL;
    }
    bool negative = view.negative && view.count, zero = !view.count;
    bool defect = numf_top(distance) < 0;
    numf_free(distance);
    if (negative) {
        errno = EDOM;
        return NULL;
    }
    if (zero)
        return numf_small(0, precision);
    request_t request = {.source = *source, .precision = precision, .defect = defect};
    return numf_workspace_run(evaluate, &request);
}
