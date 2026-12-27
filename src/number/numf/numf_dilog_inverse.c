/**
 * @file numf_dilog_inverse.c
 * @brief Native selected real inverse dilogarithm with original-target residual bounds.
 *
 * Li2 increases on (-infinity,1]. Its slope is at least one on [0,1] and at least
 * 1/(1+abs(x)) on the negative axis. A sufficiently small enclosed forward residual
 * therefore bounds root distance without trusting Newton convergence. Staged trial
 * corrections use native logarithms; original targets regenerate at each work budget.
 * Exact tiny dyadics use the strictly negative inverse tail to resolve halfway rounding.
 * This file supplies private finite real work; public and complex dispatch remain separate.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"

typedef struct {
    const numr_t *source;
    size_t precision;
} request_t;

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static numf_t *capture(const numr_t *source, size_t working)
{
    numf_t *owned = NULL;
    const numf_t *value = numr_float_operand(source, working + 32, &owned);
    numf_t *result = value ? numf_with_precision(value, working) : NULL;
    numf_free(owned);
    return result;
}

/* On |y|<=1/4 the selected root has |x|<=2*|y|, and 0<y-x<2*y*y.
 * Requiring that tail below both a canonical source bit and a quarter output ulp
 * permits the existing one-sided exact-dyadic rounding primitive. */
static int tiny_original(const numr_t *source, size_t precision, numf_t **result)
{
    numf_t *original = NULL;
    int status = numr_capture_dyadic(source, 65024, &original);
    if (status <= 0)
        return status;
    numf_view_t view;
    if (!numf_borrow(original, &view)) {
        numf_free(original);
        return -1;
    }
    __int128 top = numf_top(original), tail = 2 * top + 1;
    if (!view.count || top > -2 || tail >= view.scale || tail >= top - (__int128)precision - 2) {
        numf_free(original);
        return 0;
    }
    *result = numf_round_tail(view.words, view.count, view.scale, view.negative, precision,
                             view.negative ? 1 : -1);
    numf_free(original);
    return *result ? 1 : -1;
}

/* No finite dyadic or rational equals pi*pi/6. Refine its separation from the
 * exact boundary rather than comparing two coincident rounded snapshots. */
static bool domain(const numr_t *source)
{
    if (numr_sign(source) <= 0)
        return true;
    for (size_t working = 96; working <= 49152; working *= 2) {
        numf_t *target = capture(source, working);
        const numf_t *square = target ? numf_constant_borrow(NUMF_CONST_PI_SQUARED, working + 32) : NULL;
        numf_t *endpoint = square ? numf_with_long(square, 6, NUMF_DIVIDE, working) : NULL;
        numf_t *difference = endpoint ? numf_binary(endpoint, target, NUMF_SUBTRACT, working) : NULL;
        numf_view_t view;
        bool valid = difference && numf_borrow(difference, &view);
        bool separated = valid && view.count && numf_top(difference) > -(__int128)working + 8;
        bool accepted = valid && !view.negative;
        numf_free(target);
        numf_free(endpoint);
        numf_free(difference);
        if (!valid)
            return false;
        if (separated) {
            if (!accepted)
                errno = EDOM;
            return accepted;
        }
    }
    errno = ERANGE;
    return false;
}

static numf_t *seed(const numf_t *target, bool negative, size_t working)
{
    if (!negative) {
        if (numf_top(target) <= -1)
            return numf_with_precision(target, working);
        uint64_t one = 1;
        return numf_from_words(&one, 1, -1, false, working);
    }
    if (numf_top(target) <= 2)
        return numf_scaled(target, numf_top(target) > 0 ? 1 : 0, false, working);
    numf_t *v[4] = {numf_scaled(target, 1, true, working)}, *result = NULL;
    const numf_t *square = v[0] ? numf_constant_borrow(NUMF_CONST_PI_SQUARED, working + 32) : NULL;
    v[1] = square ? numf_with_long(square, 3, NUMF_DIVIDE, working) : NULL;
    v[2] = v[1] ? numf_binary(v[0], v[1], NUMF_SUBTRACT, working) : NULL;
    v[3] = v[2] ? numf_sqrt(v[2], working) : NULL;
    result = v[3] ? numf_eval_work(NUMF_EXP, v[3], working) : NULL;
    result = numf_scaled_take(result, 0, true);
    numf_clear(v, 4);
    return result;
}

static numf_t *forward(const numf_t *point, size_t working)
{
    numr_t source = numr_from_float(point);
    numf_t *result = numr_kind(&source) == NUMR_FLOAT ? numf_dilog_real(&source, working - 32) : NULL;
    numr_destroy(&source);
    return result;
}

/* A low-precision trial can round to the endpoint while the true root is still
 * distinct at the requested precision. Regenerate its gap before returning inside;
 * an unresolved gap schedules wider work without evaluating log1p(-1). */
static int endpoint_seed(const numf_t *target, const numf_t *point, size_t working, numf_t **result)
{
    const numf_t *square = numf_constant_borrow(NUMF_CONST_PI_SQUARED, working + 32);
    numf_t *endpoint = square ? numf_with_long(square, 6, NUMF_DIVIDE, working) : NULL;
    numf_t *gap = endpoint ? numf_binary(endpoint, target, NUMF_SUBTRACT, working) : NULL;
    numf_view_t view;
    int status = gap && numf_borrow(gap, &view) ? 0 : -1;
    if (!status && view.count && numf_top(gap) >= -16)
        status = 2;
    else if (!status && view.count && !view.negative && numf_top(gap) > -(__int128)working + 8) {
        numf_t *unit = numf_small(1, working);
        numf_t *distance = unit ? numf_binary(unit, point, NUMF_SUBTRACT, working) : NULL;
        numf_view_t delta;
        if (!distance || !numf_borrow(distance, &delta))
            status = -1;
        else if (delta.count && numf_top(distance) <= numf_top(gap) + 4)
            status = 2;
        else {
            numf_t *logarithm = numf_eval_work(NUMF_LOG, gap, working);
            logarithm = numf_scaled_take(logarithm, 0, true);
            numf_t *deficit = logarithm ? numf_binary(gap, logarithm, NUMF_DIVIDE, working) : NULL;
            *result = deficit ? numf_binary(unit, deficit, NUMF_SUBTRACT, working) : NULL;
            numf_free(logarithm);
            numf_free(deficit);
            status = *result ? 1 : -1;
        }
        numf_free(unit);
        numf_free(distance);
    }
    numf_free(endpoint);
    numf_free(gap);
    return status;
}

static numf_t *slope(const numf_t *point, size_t working)
{
    numf_t *opposite = numf_scaled(point, 0, true, working);
    numf_t *logarithm = opposite ? numf_eval_work(NUMF_LOG1P, opposite, working) : NULL;
    numf_t *result = logarithm ? numf_binary(logarithm, opposite, NUMF_DIVIDE, working) : NULL;
    numf_free(opposite);
    numf_free(logarithm);
    return result;
}

/* For a negative trial and R<1/4, the interval of radius (1+|x|)/2 has
 * slope >=2/(3*(1+|x|)). Its endpoint variation exceeds 1/3, so the root lies
 * inside and its distance is <2*(1+|x|)*R. Positive trials use the global slope>=1. */
static int certify(const numf_t *point, const numf_t *target, const numf_t *value,
                   const numf_t *residual, bool negative, size_t precision, numf_t **result)
{
    size_t working = numf_precision(point);
    __int128 top = numf_top(point);
    __int128 error = maximum(numf_top(residual), numf_top(value) - working + 33);
    error = maximum(error, numf_top(target) - working + 2);
    error = maximum(error, maximum(numf_top(value), numf_top(target)) - working + 3) + 2;
    if (top == INT64_MIN || (negative && error >= -4))
        return 0;
    __int128 root_error = error + (negative ? maximum(top, 0) + 2 : 0);
    __int128 allowance = root_error - top + working;
    return allowance > UINT_MAX ? 0 :
        numf_round_relative(point, allowance < 0 ? 0 : (unsigned)allowance, precision, result);
}

static int solve(const request_t *request, size_t goal, numf_t **result)
{
    bool negative = numr_sign(request->source) < 0;
    numf_t *point = NULL;
    int status = -1;
    for (size_t stage = 32;; stage = stage > goal / 2 ? goal : stage * 2) {
        size_t working = stage + 64;
        numf_t *target = capture(request->source, working);
        bool ready = target && (point ? numf_replace(&point, numf_with_precision(point, working)) :
                               (point = seed(target, negative, working)) != NULL);
        if (!ready) {
            numf_free(target);
            goto finish;
        }
        if (!negative && numf_top(target) >= 1) {
            numf_t *inside = NULL;
            int selected = endpoint_seed(target, point, working, &inside);
            if (selected < 0) {
                numf_free(target);
                goto finish;
            }
            if (!selected)
                inside = numf_small(1, working);
            if (selected <= 1) {
                if (!inside) {
                    numf_free(target);
                    goto finish;
                }
                numf_free(point);
                point = inside;
            }
        }
        bool advanced = false;
        for (unsigned iteration = 0; iteration < 96; ++iteration) {
            numf_t *v[6] = {forward(point, working)};
            v[1] = v[0] ? numf_binary(v[0], target, NUMF_SUBTRACT, working) : NULL;
            if (!v[1]) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            if (working >= request->precision + 16) {
                status = certify(point, target, v[0], v[1], negative, request->precision, result);
                if (status) {
                    numf_clear(v, 6);
                    numf_free(target);
                    goto finish;
                }
                status = -1;
            }
            numf_view_t point_view;
            if (!numf_borrow(point, &point_view)) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            if (!negative && point_view.count == 1 && point_view.words[0] == 1 && !point_view.scale) {
                int reseeded = endpoint_seed(target, point, working, v + 4);
                if (reseeded == 2) {
                    v[4] = seed(target, false, working);
                    reseeded = v[4] ? 1 : -1;
                }
                if (reseeded > 0) {
                    numf_free(point);
                    point = v[4];
                    v[4] = NULL;
                    numf_clear(v, 6);
                    continue;
                }
                numf_clear(v, 6);
                if (!reseeded) {
                    advanced = true;
                    break;
                }
                numf_free(target);
                goto finish;
            }
            v[2] = slope(point, working);
            v[3] = v[2] ? numf_binary(v[1], v[2], NUMF_DIVIDE, working) : NULL;
            if (!v[3]) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            bool close = numf_top(v[3]) <= numf_top(point) - (__int128)stage - 4;
            v[4] = numf_binary(point, v[3], NUMF_SUBTRACT, working);
            v[5] = v[4] ? numf_small(negative ? 0 : 1, working) : NULL;
            numf_view_t next;
            if (!v[5] || !numf_borrow(v[4], &next)) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            bool outside = negative ? !next.count || !next.negative :
                           !next.count || next.negative || numf_order(v[4], v[5]) >= 0;
            if (outside) {
                numf_t *bounded = negative || next.negative || !next.count ?
                    numf_scaled(point, -1, false, working) :
                    numf_binary(point, v[5], NUMF_ADD, working);
                if (!negative && next.count && !next.negative)
                    bounded = numf_scaled_take(bounded, -1, false);
                numf_free(v[4]);
                v[4] = bounded;
            }
            close |= v[4] && numf_same_rounding(point, v[4]);
            if (!v[4]) {
                numf_clear(v, 6);
                numf_free(target);
                goto finish;
            }
            numf_free(point);
            point = v[4];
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
    }
finish:
    numf_free(point);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    numf_t *result = NULL;
    int tiny = tiny_original(request->source, request->precision, &result);
    if (tiny < 0)
        return NULL;
    if (!tiny) {
        if (!domain(request->source))
            return NULL;
        for (size_t extra = 64; extra <= 16384; extra *= 2) {
            if (request->precision > 63872 - extra) {
                errno = ERANGE;
                return NULL;
            }
            int status = solve(request, request->precision + extra, &result);
            if (status < 0)
                return NULL;
            if (status > 0)
                break;
        }
    }
    if (!result) {
        errno = ERANGE;
        return NULL;
    }
    if (!numf_escape(&result)) {
        numf_free(result);
        return NULL;
    }
    return result;
}

/* Preserve the original real target until its selected root is enclosed and rounded once. */
numf_t *numf_dilog_inverse(const numr_t *source, size_t precision)
{
    if (numr_kind(source) == NUMR_INVALID || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(source))
        return numf_scaled_take(numf_small(0, precision), 0, numr_signbit(source));
    request_t request = {source, precision};
    return numf_workspace_run(evaluate, &request);
}
