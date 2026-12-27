/**
 * @file numf_hurwitz_inverse.c
 * @brief Original-source staged monotone Hurwitz inverses and inverse Riemann-zeta derivative.
 *
 * The monotone branches share bracketed Newton iteration and the existing native
 * Hurwitz expansion. Targets and fixed parameters regenerate from their original real sources at
 * every stage. Independent wider solves must agree before publication; this experimental agreement
 * policy is not a universal correct-rounding certificate. No reference engine supplies result digits.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_ZETA_INTERNAL_ACCESS
#include "number_zeta.h"
#define MARS_NUMBER_HURWITZ_INVERSE_INTERNAL_ACCESS
#include "number_hurwitz_inverse.h"

typedef struct _request_t request_t;

typedef struct {
    numf_t *(*seed)(const request_t *, const numf_t *, const numf_t *, const numf_t *, size_t);
    bool (*work)(const request_t *, const numf_t *, const numf_t *, const numf_t *, size_t, numf_t **, numf_t **);
    bool shift_root;
    unsigned pole_order;
    bool one_target_limit;
} inverse_profile_t;

struct _request_t {
    const numr_t *target, *parameter;
    numr_t parameter_offset, target_offset;
    size_t precision, guard;
    unsigned riemann_shift;
    const inverse_profile_t *profile;
};

static numf_t *capture(const numr_t *source, size_t working)
{
    return numr_float_copy(source, working + 32);
}

static numf_t *capture_offset(const numr_t *source, size_t working)
{
    numr_t one = num_real_borrow(NUM_ONE);
    numr_t offset = numr_binary(source, &one, NUMR_SUBTRACT, working + 64);
    numf_t *result = numr_kind(&offset) != NUMR_INVALID ? capture(&offset, working) : NULL;
    numr_destroy(&offset);
    return result;
}

static bool positive(const numf_t *point)
{
    numf_view_t view;
    return numf_borrow(point, &view) && view.count && !view.negative;
}

/* Shift differentiation uses the established identity -s*zeta(s+1,a). A later fused
 * finite-sum implementation can omit its repeated powers without changing the root controller. */
static bool expansion(const request_t *request, const numf_t *point, const numf_t *parameter,
                       const numf_t *parameter_offset, size_t working, numf_t **value, numf_t **slope)
{
    numf_t *one = numf_small(1, working + 32), *zero = numf_small(0, working + 32);
    numf_t *point_offset = !request->profile->shift_root && one ?
        numf_binary(point, one, NUMF_SUBTRACT, working + 32) : NULL;
    const numf_t *exponent[] = {request->profile->shift_root ? parameter : point, zero};
    const numf_t *offset[] = {request->profile->shift_root ? parameter_offset : point_offset, zero};
    const numf_t *shift = request->profile->shift_root ? point : parameter;
    numf_t *parts[2] = {0}, *derivatives[2] = {0}, *next_order = NULL, *next_value[2] = {0};
    bool riemann = request->riemann_shift != 0;
    bool ok = one && zero && offset[0];
    if (ok) ok = riemann ? numc_zeta_work_parts(exponent, offset, working, 0, parts, derivatives) :
        numc_hurwitz_work_parts(exponent, offset, shift, working, parts,
                                  request->profile->shift_root ? NULL : derivatives);
    if (ok && riemann && request->riemann_shift == 2)
        ok = numf_replace(parts, numf_with_long(parts[0], 1, NUMF_SUBTRACT, working));
    if (ok && request->profile->shift_root) {
        next_order = numf_with_long(parameter, 1, NUMF_ADD, working + 32);
        const numf_t *next_exponent[] = {next_order, zero}, *next_offset[] = {parameter, zero};
        ok = next_order && numc_hurwitz_work_parts(next_exponent, next_offset, shift, working, next_value, NULL);
        if (ok) derivatives[0] = numf_binary(parameter, next_value[0], NUMF_MULTIPLY, working);
        derivatives[0] = numf_scaled_take(derivatives[0], 0, true);
        ok = ok && derivatives[0];
    }
    if (ok) {
        *value = parts[0]; parts[0] = NULL;
        *slope = derivatives[0]; derivatives[0] = NULL;
    }
    numf_free(one); numf_free(zero); numf_free(point_offset); numf_free(next_order);
    numf_clear(parts, 2); numf_clear(derivatives, 2); numf_clear(next_value, 2);
    return ok;
}

/* A centred difference supplies only a locating slope, as in the established inverse. Its
 * step is tied to the Newton stage rather than the extra source-cancellation guards, avoiding
 * subtraction below the forward expansion's resolution for tiny target magnitudes. */
static bool derivative_expansion(const request_t *request, const numf_t *point, const numf_t *parameter,
                                  const numf_t *offset, size_t working, numf_t **value, numf_t **slope)
{
    numf_t *v[13] = {0};
    bool ok = expansion(request, point, parameter, offset, working, v, v + 1);
    v[2] = ok ? numf_small(1, working + 32) : NULL;
    v[3] = v[2] ? numf_binary(point, v[2], NUMF_SUBTRACT, working + 32) : NULL;
    size_t stage = working > request->guard ? working - request->guard : 32;
    const numf_t *scale = v[3] && numf_order(v[3], v[2]) < 0 ? v[3] : v[2];
    if (scale && positive(scale))
        v[4] = numf_scaled(scale, -(int64_t)(stage / 3 + 8), false, working + 32);
    v[5] = v[4] ? numf_binary(point, v[4], NUMF_ADD, working + 32) : NULL;
    v[6] = v[4] ? numf_binary(point, v[4], NUMF_SUBTRACT, working + 32) : NULL;
    ok = v[5] && v[6] && expansion(request, v[5], parameter, offset, working, v + 7, v + 8) &&
         expansion(request, v[6], parameter, offset, working, v + 9, v + 10);
    if (ok) v[11] = numf_binary(v[8], v[10], NUMF_SUBTRACT, working);
    v[12] = v[11] ? numf_scaled(v[4], 1, false, working) : NULL;
    numf_t *result = v[12] ? numf_scaled(v[1], 0, true, working) : NULL;
    numf_t *derivative = result ? numf_binary(v[11], v[12], NUMF_DIVIDE, working) : NULL;
    derivative = numf_scaled_take(derivative, 0, true);
    ok = result && derivative;
    numf_clear(v, 13);
    if (ok) { *value = result; *slope = derivative; }
    else { numf_free(result); numf_free(derivative); }
    return ok;
}

/* Both integral and first-term roots lie below the positive shift root. Their maximum
 * supplies a useful starting point; bracket expansion, rather than this seed, decides the domain. */
static numf_t *seed(const request_t *request, const numf_t *target, const numf_t *parameter,
                    const numf_t *offset, size_t working)
{
    numf_t *v[7] = {0}, *result = NULL;
    if (!request->profile->shift_root) {
        v[0] = numf_small(1, working);
        if (v[0] && request->profile->one_target_limit && request->riemann_shift == 1 && numf_top(target) <= 1) {
            /* zeta(s)-1>=2^-s. Retain the original near-one target gap before
             * taking its logarithm; capturing1+gap first would erase a useful seed. */
            v[1] = capture_offset(request->target, working);
            result = v[1] ? numf_eval_work(NUMF_LOG2, v[1], working) : NULL;
            result = numf_scaled_take(result, 0, true);
            v[2] = result ? numf_small(2, working) : NULL;
            if (v[2] && numf_order(result, v[2]) < 0 &&
                !numf_replace(&result, numf_with_precision(v[2], working))) result = NULL;
        } else if (v[0] && numf_order(target, v[0]) <= 0) {
            /* For a>1, the first Dirichlet term gives s>=-log(y)/log(a).
             * A pole-based 1+1/y seed instead grows without bound for tiny targets. */
            v[1] = numf_eval_work(NUMF_LOG, target, working);
            v[2] = v[1] ? numf_eval_work(NUMF_LOG, parameter, working) : NULL;
            result = v[2] ? numf_binary(v[1], v[2], NUMF_DIVIDE, working) : NULL;
            result = numf_scaled_take(result, 0, true);
            v[3] = result ? numf_small(2, working) : NULL;
            if (v[3] && numf_order(result, v[3]) < 0 &&
                !numf_replace(&result, numf_with_precision(v[3], working))) result = NULL;
        } else {
            v[1] = v[0] ? numf_binary(v[0], target, NUMF_DIVIDE, working) : NULL;
            if (v[1]) result = numf_binary(v[0], v[1], NUMF_ADD, working);
        }
        if (result && numf_order(result, v[0]) == 0) {
            numf_free(result); result = numf_small(2, working);
        }
    } else {
        v[0] = numf_eval_work(NUMF_LOG, target, working);
        v[1] = v[0] ? numf_binary(v[0], parameter, NUMF_DIVIDE, working) : NULL;
        v[1] = numf_scaled_take(v[1], 0, true);
        v[2] = v[1] ? numf_eval_work(NUMF_EXP, v[1], working) : NULL;
        v[3] = numf_binary(target, offset, NUMF_MULTIPLY, working);
        v[4] = v[3] ? numf_eval_work(NUMF_LOG, v[3], working) : NULL;
        v[5] = v[4] ? numf_binary(v[4], offset, NUMF_DIVIDE, working) : NULL;
        v[5] = numf_scaled_take(v[5], 0, true);
        v[6] = v[5] ? numf_eval_work(NUMF_EXP, v[5], working) : NULL;
        if (v[2] && v[6]) result = numf_with_precision(numf_order(v[2], v[6]) > 0 ? v[2] : v[6], working);
    }
    numf_clear(v, 7);
    return result;
}

/* These positive trial points locate the root; neither asymptotic approximation is published. */
static numf_t *derivative_seed(const request_t *request, const numf_t *target, const numf_t *parameter,
                                const numf_t *offset, size_t working)
{
    (void)request; (void)parameter; (void)offset;
    numf_t *v[4] = {numf_small(1, working)}, *result = NULL;
    if (v[0] && numf_order(target, v[0]) >= 0) {
        v[1] = numf_sqrt(target, working);
        v[2] = v[1] ? numf_binary(v[0], v[1], NUMF_DIVIDE, working) : NULL;
        result = v[2] ? numf_binary(v[0], v[2], NUMF_ADD, working) : NULL;
    } else if (v[0]) {
        const numf_t *logarithm = numf_constant_borrow(NUMF_CONST_LN2, working + 32);
        v[1] = logarithm ? numf_binary(logarithm, target, NUMF_DIVIDE, working) : NULL;
        result = v[1] ? numf_eval_work(NUMF_LOG2, v[1], working) : NULL;
        v[2] = result ? numf_small(2, working) : NULL;
        if (v[2] && numf_order(result, v[2]) < 0 &&
            !numf_replace(&result, numf_with_precision(v[2], working))) result = NULL;
    }
    numf_clear(v, 4);
    return result;
}

static bool bracket(const request_t *request, const numf_t *target, const numf_t *parameter,
                    const numf_t *offset, size_t working, numf_t **point, numf_t **lower, numf_t **upper)
{
    numf_t *trial = request->profile->seed(request, target, parameter, offset, working);
    if (!trial) return false;
    bool ok = true, bounded = false;
    if (!request->profile->shift_root) *lower = numf_small(1, working);
    for (unsigned iteration = 0; ok && iteration < 256; ++iteration) {
        if (!number_work_step("Hurwitz inverse bracket")) { ok = false; break; }
        numf_t *value = NULL, *slope = NULL;
        ok = request->profile->work(request, trial, parameter, offset, working, &value, &slope);
        int relation = ok ? numf_order(value, target) : 0;
        numf_free(value); numf_free(slope);
        if (!ok) break;
        if (relation > 0) {
            ok = numf_replace(lower, numf_with_precision(trial, working));
            if (*upper) { bounded = true; break; }
            ok = ok && numf_replace(&trial, numf_scaled(trial, 1, false, working));
        } else {
            ok = numf_replace(upper, numf_with_precision(trial, working));
            if (*lower) { bounded = true; break; }
            ok = ok && numf_replace(&trial, numf_scaled(trial, -1, false, working));
        }
    }
    if (ok && bounded) {
        numf_t *one = !request->profile->shift_root ? numf_small(1, working) : NULL;
        bool usable_lower = request->profile->shift_root || (one && numf_order(*lower, one) > 0);
        /* Every supported forward magnitude is positive, decreasing and convex. Newton
         * from a finite lower endpoint therefore approaches from below; replacing a
         * close Dirichlet/integral seed by the midpoint would discard its useful digits. */
        if (usable_lower) *point = numf_with_precision(*lower, working);
        else if (one) {
            numf_t *sum = numf_binary(*lower, *upper, NUMF_ADD, working);
            *point = numf_scaled_take(sum, -1, false);
        }
        numf_free(one);
        ok = *point != NULL;
    } else if (ok) { errno = ERANGE; ok = false; }
    numf_free(trial);
    return ok;
}

/* A bound established at an earlier stage can be on the wrong side of a nearby
 * root once more digits become visible. Recheck only a bound that would reject
 * the Newton proposal, and move a contradicted bound towards its domain limit.
 * Reuse the current value at a coincident endpoint rather than evaluating twice. */
static bool repair_boundary(const request_t *request, const numf_t *target, const numf_t *parameter,
                            const numf_t *offset, const numf_t *point, const numf_t *value,
                            size_t working, bool lower, numf_t **boundary)
{
    numf_t *domain = numf_small(request->profile->shift_root ? 0 : 1, working);
    if (!domain) return false;
    if (lower && numf_order(*boundary, domain) <= 0) { numf_free(domain); return true; }
    numf_t *evaluated = NULL, *slope = NULL;
    bool coincident = numf_order(*boundary, point) == 0;
    bool ok = coincident || request->profile->work(request, *boundary, parameter, offset,
                                                   working, &evaluated, &slope);
    int relation = ok ? numf_order(coincident ? value : evaluated, target) : 0;
    if (ok && (lower ? relation <= 0 : relation >= 0)) {
        numf_t *replacement = lower ? numf_binary(*boundary, domain, NUMF_ADD, working) :
            numf_scaled(*boundary, 1, false, working);
        if (lower) replacement = numf_scaled_take(replacement, -1, false);
        ok = replacement && numf_replace(boundary, replacement);
    }
    numf_free(domain); numf_free(evaluated); numf_free(slope);
    return ok;
}

static numf_t *solve(const request_t *request, size_t extra)
{
    numf_t *point = NULL, *lower = NULL, *upper = NULL, *result = NULL;
    size_t goal = request->precision + extra, stage = 32;
    for (;;) {
        size_t working = stage + request->guard;
        if (working + 64 > 32768) { errno = ERANGE; break; }
        numf_t *target = capture(request->target, working), *parameter = capture(request->parameter, working);
        numf_t *offset = capture_offset(request->parameter, working);
        bool ok = target && parameter && offset;
        if (ok && !point) ok = bracket(request, target, parameter, offset, working, &point, &lower, &upper);
        if (ok) ok = numf_replace(&point, numf_with_precision(point, working)) &&
            numf_replace(&lower, numf_with_precision(lower, working)) &&
            numf_replace(&upper, numf_with_precision(upper, working));
        bool advanced = false;
        for (unsigned iteration = 0; ok && iteration < 128; ++iteration) {
            if (!number_work_step("Hurwitz inverse refinement")) { ok = false; break; }
            numf_t *value = NULL, *slope = NULL, *residual = NULL, *correction = NULL, *proposal = NULL;
            ok = request->profile->work(request, point, parameter, offset, working, &value, &slope);
            if (ok) residual = numf_binary(value, target, NUMF_SUBTRACT, working);
            if (residual && numf_top(slope) != INT64_MIN)
                correction = numf_binary(residual, slope, NUMF_DIVIDE, working);
            ok = correction != NULL;
            if (ok) {
                advanced = numf_top(correction) <= numf_top(point) - (__int128)stage - 12;
                if (!advanced) {
                    proposal = numf_binary(point, correction, NUMF_SUBTRACT, working);
                    if (proposal && numf_order(proposal, lower) <= 0)
                        ok = repair_boundary(request, target, parameter, offset, point, value, working, true, &lower);
                    if (ok && proposal && numf_order(proposal, upper) >= 0)
                        ok = repair_boundary(request, target, parameter, offset, point, value, working, false, &upper);
                    numf_t **boundary = numf_order(value, target) > 0 ? &lower : &upper;
                    if (ok) ok = numf_replace(boundary, numf_with_precision(point, working));
                    if (proposal && (numf_order(proposal, lower) <= 0 || numf_order(proposal, upper) >= 0 ||
                        !positive(proposal))) { numf_free(proposal); proposal = NULL; }
                    if (!proposal && ok) {
                        proposal = numf_binary(lower, upper, NUMF_ADD, working);
                        proposal = numf_scaled_take(proposal, -1, false);
                    }
                    ok = ok && proposal && numf_replace(&point, proposal);
                    proposal = NULL;
                }
            }
            numf_free(value); numf_free(slope); numf_free(residual); numf_free(correction); numf_free(proposal);
            if (advanced) break;
        }
        numf_free(target); numf_free(parameter); numf_free(offset);
        if (!ok) break;
        if (!advanced) { errno = ERANGE; break; }
        if (stage == goal) { result = numf_with_precision(point, request->precision); break; }
        stage = stage > goal / 2 ? goal : stage * 2;
    }
    numf_free(point); numf_free(lower); numf_free(upper);
    return result;
}

static bool original_guard(request_t *request)
{
    request->guard = 96;
    const numr_t *sources[] = {&request->parameter_offset, &request->target_offset};
    unsigned count = request->profile->one_target_limit && request->riemann_shift == 1 ? 2 : 1;
    for (unsigned c = 0; c < count; ++c) {
        numf_t *point = numr_float_copy(sources[c], 64);
        if (!point) return false;
        __int128 top = numf_top(point);
        numf_free(point);
        if (top != INT64_MIN && top < -16 && 96 - top > (__int128)request->guard) {
            if (96 - top > 16384) { errno = ERANGE; return false; }
            request->guard = (size_t)(96 - top);
        }
    }
    numf_t *target = numr_float_copy(request->target, 64);
    if (!target) return false;
    __int128 top = numf_top(target);
    numf_free(target);
    __int128 required = 96 + (top < 0 ? -top : top);
    if (required > 16384) { errno = ERANGE; return false; }
    if (required > (__int128)request->guard) request->guard = (size_t)required;
    return true;
}

static const inverse_profile_t profiles[NUMBER_INVERSE_ZETA_COUNT] = {
    [NUMBER_INVERSE_HURWITZ_SHIFT]    = {seed,            expansion,            true,  1, false},
    [NUMBER_INVERSE_HURWITZ_EXPONENT] = {seed,            expansion,            false, 1, true },
    [NUMBER_INVERSE_ZETA_DERIVATIVE]  = {derivative_seed, derivative_expansion, false, 2, false},
};

static void *evaluate(void *context)
{
    request_t *request = context;
    /* The inverse Gamma family already encloses these two exact fixed-order cases. */
    numr_t two = num_real_borrow(NUM_TWO);
    numr_t difference = numr_binary(request->parameter, &two, NUMR_SUBTRACT, 64);
    numr_t next_difference = numr_binary(&request->parameter_offset, &two, NUMR_SUBTRACT, 64);
    bool parameter_two = numr_is_zero(&difference);
    bool trigamma = request->profile->shift_root && parameter_two;
    bool tetragamma = request->profile->shift_root && numr_is_zero(&next_difference);
    bool valid = numr_kind(&difference) != NUMR_INVALID && numr_kind(&next_difference) != NUMR_INVALID;
    numr_destroy(&difference); numr_destroy(&next_difference);
    if (!valid) return NULL;
    if (!request->profile->shift_root) request->riemann_shift = numr_is_zero(&request->parameter_offset) ? 1 :
        parameter_two ? 2 : 0;
    if (trigamma || tetragamma) {
        size_t working = request->precision + 96;
        while (working + 64 <= 32768) {
            numf_t *target = capture(request->target, working), *result = NULL;
            if (tetragamma) target = numf_scaled_take(target, 1, true);
            int status = target ? numf_polygamma_inverse_enclosed(target, trigamma ? 1 : 2,
                working, request->precision, &result) : -1;
            numf_free(target);
            if (status > 0) { if (numf_escape(&result)) return result; numf_free(result); return NULL; }
            if (status < 0) return NULL;
            working += working / 2;
        }
        errno = ERANGE; return NULL;
    }
    if (!request->profile->shift_root) {
        numf_t *target = numr_float_copy(request->target, 64);
        if (!target) return NULL;
        __int128 top = numf_top(target);
        numf_free(target);
        /* For a>=1, zeta(1+u,a)<=1+1/u. Also -zeta_prime(1+u)<=1/u^2+1:
         * its positive summand is unimodal, and its sum is bounded by the integral
         * plus its maximum, below one. The derivative root is therefore within
         * 2/sqrt(y) of one when y>=4. Both strict bounds settle this rounded endpoint. */
        __int128 threshold = (__int128)request->profile->pole_order * (request->precision + 4);
        if (top > threshold) {
            numf_t *one = numf_small(1, request->precision);
            if (one && numf_escape(&one)) return one;
            numf_free(one); return NULL;
        }
    }
    if (!original_guard(request)) return NULL;
    for (size_t extra = 32; extra <= 2048; extra *= 2) {
        numf_t *lower = solve(request, extra), *higher = lower ? solve(request, extra + 32) : NULL;
        bool ok = lower && higher;
        bool agreement = ok && numf_order(lower, higher) == 0;
        numf_free(lower);
        if (agreement && numf_escape(&higher)) return higher;
        numf_free(higher);
        if (!ok) return NULL;
    }
    errno = ERANGE;
    return NULL;
}

/* Borrow originals throughout staged work and publish only an independently accepted owner. */
numf_t *numf_hurwitz_inverse(const numr_t *target, const numr_t *parameter,
                             number_zeta_inverse_kind_t kind, size_t precision)
{
    if (!target || !parameter || !precision || precision > 8192 || (unsigned)kind >= NUMBER_INVERSE_ZETA_COUNT) {
        errno = EINVAL; return NULL;
    }
    bool derivative = kind == NUMBER_INVERSE_ZETA_DERIVATIVE;
    if (derivative ? numr_sign(target) >= 0 : numr_sign(target) <= 0) { errno = EDOM; return NULL; }
    numr_t magnitude = derivative ? numr_neg(target) : (numr_t){0};
    if (derivative && numr_kind(&magnitude) == NUMR_INVALID) return NULL;
    const numr_t *original = derivative ? &magnitude : target;
    numr_t one = num_real_borrow(NUM_ONE);
    request_t request = {.target = original, .parameter = parameter, .profile = profiles + kind, .precision = precision};
    request.parameter_offset = numr_binary(parameter, &one, NUMR_SUBTRACT, precision + 64);
    request.target_offset = numr_binary(original, &one, NUMR_SUBTRACT, precision + 64);
    numf_t *result = NULL;
    if (numr_kind(&request.parameter_offset) != NUMR_INVALID && numr_kind(&request.target_offset) != NUMR_INVALID)
        result = numf_workspace_run(evaluate, &request);
    numr_destroy(&request.parameter_offset); numr_destroy(&request.target_offset);
    numr_destroy(&magnitude);
    return result;
}
