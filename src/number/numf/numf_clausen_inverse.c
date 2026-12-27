/**
 * @file numf_clausen_inverse.c
 * @brief Native increasing-branch inverse Clausen work with original-target residual certificates.
 *
 * The selected root lies between zero and pi/3. Native forward enclosures separate the original
 * target from the stationary maximum. A proved maximum-defect bound supplies a derivative floor
 * on the complete residual neighbourhood; only the resulting root enclosure accepts rounding.
 * Staged Newton proposals stay strictly inside the increasing branch. Tiny targets use a scaled
 * logarithmic trial, retaining relative rather than unit-sized tolerances. Near the maximum,
 * a curvature enclosure can establish endpoint rounding without claiming equality to a snapshot.
 * Public and Cartesian dispatch belong to the containing Number and Numc families.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numr_t *source;
    size_t precision;
} request_t;

typedef struct {
    __int128 lower, upper, target_top;
} domain_t;

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static __int128 floor_half(__int128 value)
{
    return value / 2 - (value < 0 && value % 2 != 0);
}

static bool negative(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && view.negative;
}

static numf_t *capture(const numr_t *source, size_t working)
{
    numf_t *owned = NULL;
    const numf_t *value = numr_float_operand(source, working + 32, &owned);
    numf_t *result = value ? numf_with_precision(value, working) : NULL;
    numf_free(owned);
    return result;
}

/* Forward rounding at a narrower budget leaves an explicit, independently propagated ulp radius. */
static numf_t *forward(const numf_t *point, size_t precision)
{
    numr_t source = numr_from_float(point);
    numf_t *result = numr_kind(&source) ? numf_clausen2(&source, precision) : NULL;
    numr_destroy(&source);
    return result;
}

/* M>Cl2(1)>1+1/72 follows from the positive origin coefficients and pi>3.
 * Thus a96-bit capture at most one has original maximum defect greater than1/128.
 * Other targets require a separated forward enclosure; no rationality claim about M is used. */
static bool domain(const request_t *request, domain_t *result)
{
    if (numr_sign(request->source) < 0) {
        errno = EDOM;
        return false;
    }
    for (size_t working = 96; working <= 63808;) {
        numf_t *target = capture(request->source, working);
        numf_view_t view;
        if (!target || !numf_borrow(target, &view)) {
            numf_free(target);
            return false;
        }
        __int128 top = numf_top(target);
        bool small = top <= 0 || (view.count == 1 && view.words[0] == 1 && !view.scale);
        if (small) {
            *result = (domain_t){.lower = -7, .upper = 1, .target_top = top};
            numf_free(target);
            return true;
        }
        numr_t endpoint = num_real_borrow(NUM_PI_3);
        numf_t *maximum_value = numf_clausen2(&endpoint, working);
        numf_t *gap = maximum_value ? numf_binary(maximum_value, target, NUMF_SUBTRACT, working) : NULL;
        bool valid = gap && numf_borrow(gap, &view);
        __int128 gap_top = valid ? numf_top(gap) : INT64_MIN;
        bool separated = valid && view.count && gap_top > maximum(1, top) - (__int128)working + 6;
        bool accepted = valid && !view.negative;
        numf_free(target);
        numf_free(maximum_value);
        numf_free(gap);
        if (!valid)
            return false;
        if (separated) {
            if (!accepted) {
                errno = EDOM;
                return false;
            }
            *result = (domain_t){.lower = gap_top - 2, .upper = gap_top + 1, .target_top = top};
            return true;
        }
        size_t next = working * 2;
        if (working < request->precision + 64 && next > request->precision + 64)
            next = request->precision + 64;
        if (next <= working || next > 63808)
            break;
        working = next;
    }
    errno = ERANGE;
    return false;
}

/* -Cl2''>=sqrt(3)/2 implies pi/3-root<2*sqrt(M-y). Endpoint rounding uses that
 * whole interval and the pi/3 capture radius, never an equality to a rounded maximum. */
static int endpoint_round(const request_t *request, const domain_t *bounds, numf_t **result)
{
    if (bounds->upper >= -2 * (__int128)request->precision - 8)
        return 0;
    size_t working = request->precision + 64;
    const numf_t *endpoint = numf_constant_borrow(NUMF_CONST_PI_3, working);
    if (!endpoint)
        return -1;
    __int128 root_radius = bounds->upper / 2 + (bounds->upper > 0 && bounds->upper % 2 != 0) + 1;
    root_radius = maximum(root_radius, 1 - (__int128)working) + 1;
    __int128 allowance = root_radius - numf_top(endpoint) + numf_precision(endpoint);
    return allowance > UINT_MAX ? 0 :
        numf_round_relative(endpoint, allowance < 0 ? 0 : (unsigned)allowance, request->precision, result);
}

/* Two working ulps below a captured pi/3 remains strictly inside despite both rounding steps. */
static numf_t *upper_bound(size_t working)
{
    const numf_t *endpoint = numf_constant_borrow(NUMF_CONST_PI_3, working);
    uint64_t one = 1;
    numf_t *margin = endpoint ? numf_from_words(&one, 1, 2 - (int64_t)working, false, working) : NULL;
    numf_t *result = margin ? numf_binary(endpoint, margin, NUMF_SUBTRACT, working) : NULL;
    numf_free(margin);
    return result;
}

static numf_t *seed(const numf_t *target, size_t working)
{
    numf_t *logarithm = numf_eval_work(NUMF_LOG, target, working);
    logarithm = numf_scaled_take(logarithm, 0, true);
    numf_t *denominator = logarithm ? numf_with_long(logarithm, 1, NUMF_ADD, working) : NULL;
    numf_t *result = denominator ? numf_binary(target, denominator, NUMF_DIVIDE, working) : NULL;
    numf_free(logarithm);
    numf_free(denominator);
    return result;
}

/* The original defect bounds the root's endpoint distance by2*sqrt(D). A binary upper
 * bound can jump over many stationary half-steps while staying below the selected root.
 * Coarse work retains several interior ulps until that small distance is representable. */
static bool endpoint_seed(const domain_t *bounds, const numf_t *upper, size_t working, numf_t **point)
{
    if (bounds->upper >= -4)
        return true;
    __int128 exponent = bounds->upper / 2 + (bounds->upper > 0 && bounds->upper % 2 != 0) + 1;
    exponent = maximum(exponent, 2 - (__int128)working);
    numf_t *gap = numf_binary(upper, *point, NUMF_SUBTRACT, working);
    if (!gap)
        return false;
    bool improve = !negative(gap) && numf_top(gap) > exponent + 1;
    numf_free(gap);
    if (!improve)
        return true;
    uint64_t one = 1;
    numf_t *distance = numf_from_words(&one, 1, (int64_t)exponent, false, working);
    numf_t *next = distance ? numf_binary(upper, distance, NUMF_SUBTRACT, working) : NULL;
    numf_free(distance);
    return numf_replace(point, next);
}

static numf_t *slope(const numf_t *point, size_t working)
{
    numf_t *half = numf_scaled(point, -1, false, working);
    numf_t *value = half ? numf_eval_work(NUMF_SIN, half, working) : NULL;
    value = numf_scaled_take(value, 1, false);
    numf_t *result = value ? numf_eval_work(NUMF_LOG, value, working) : NULL;
    result = numf_scaled_take(result, 0, true);
    numf_free(half);
    numf_free(value);
    return result;
}

/* If R<(M-y)/4, every intermediate ordinate has maximum defect at least(M-y)/2.
 * Above pi/6 its derivative exceeds(3/4)*sqrt((M-y)/2); below pi/6 it exceeds1/2.
 * The smaller binary floor below therefore holds along the complete root/trial interval. */
static __int128 slope_floor(const domain_t *bounds)
{
    __int128 exponent = floor_half(bounds->lower - 1) - 2;
    return exponent < -2 ? exponent : -2;
}

static int certify(const request_t *request, const domain_t *bounds, const numf_t *point,
                   const numf_t *target, const numf_t *value, const numf_t *residual, numf_t **result)
{
    size_t working = numf_precision(point);
    __int128 error = maximum(numf_top(residual), numf_top(value) - (__int128)numf_precision(value) + 1);
    error = maximum(error, numf_top(target) - (__int128)working + 2);
    error = maximum(error, maximum(numf_top(value), numf_top(target)) - (__int128)working + 3) + 2;
    if (error >= bounds->lower - 2 || numf_top(point) == INT64_MIN)
        return 0;
    __int128 root_error = error - slope_floor(bounds);
    __int128 allowance = root_error - numf_top(point) + working;
    return allowance > UINT_MAX ? 0 :
        numf_round_relative(point, allowance < 0 ? 0 : (unsigned)allowance, request->precision, result);
}

static int solve(const request_t *request, const domain_t *bounds, size_t goal, numf_t **result)
{
    numf_t *point = NULL;
    int status = -1;
    for (size_t stage = 32;; stage = stage > goal / 2 ? goal : stage * 2) {
        size_t working = stage + 32;
        if (working < 96)
            working = 96;
        numf_t *target = capture(request->source, working), *upper = target ? upper_bound(working) : NULL;
        bool ready = upper && (point ? numf_replace(&point, numf_with_precision(point, working)) :
                              (point = seed(target, working)) != NULL);
        if (!ready) {
            numf_free(target);
            numf_free(upper);
            goto finish;
        }
        if ((negative(point) || numf_top(point) == INT64_MIN || numf_order(point, upper) >= 0) &&
            !numf_replace(&point, numf_scaled(upper, -1, false, working))) {
            numf_free(target);
            numf_free(upper);
            goto finish;
        }
        if (!endpoint_seed(bounds, upper, working, &point)) {
            numf_free(target);
            numf_free(upper);
            goto finish;
        }
        bool advanced = false;
        for (unsigned iteration = 0; point && iteration < 128; ++iteration) {
            numf_t *v[5] = {forward(point, working - 32)};
            v[1] = v[0] ? numf_binary(v[0], target, NUMF_SUBTRACT, working) : NULL;
            if (!v[1]) {
                numf_clear(v, 5);
                numf_free(target);
                numf_free(upper);
                goto finish;
            }
            if (working >= request->precision + 16) {
                status = certify(request, bounds, point, target, v[0], v[1], result);
                if (status) {
                    numf_clear(v, 5);
                    numf_free(target);
                    numf_free(upper);
                    goto finish;
                }
                status = -1;
            }
            /* A rounded coarse forward value cannot resolve a smaller residual. This advances
             * proposals only; final acceptance still requires the original-target root enclosure. */
            __int128 unresolved = maximum(numf_top(v[0]), numf_top(target)) - (__int128)working + 36;
            if (numf_top(v[1]) == INT64_MIN || numf_top(v[1]) < unresolved) {
                numf_clear(v, 5);
                advanced = true;
                break;
            }
            v[2] = slope(point, working);
            v[3] = v[2] ? numf_binary(v[1], v[2], NUMF_DIVIDE, working) : NULL;
            v[4] = v[3] ? numf_binary(point, v[3], NUMF_SUBTRACT, working) : NULL;
            if (!v[4]) {
                numf_clear(v, 5);
                numf_free(target);
                numf_free(upper);
                goto finish;
            }
            bool close = numf_top(v[3]) <= numf_top(point) - (__int128)stage - 6;
            if (negative(v[4]) || numf_top(v[4]) == INT64_MIN)
                numf_replace(v + 4, numf_scaled(point, -1, false, working));
            else if (numf_order(v[4], upper) >= 0) {
                numf_replace(v + 4, numf_binary(point, upper, NUMF_ADD, working));
                v[4] = numf_scaled_take(v[4], -1, false);
            }
            if (!v[4]) {
                numf_clear(v, 5);
                numf_free(target);
                numf_free(upper);
                goto finish;
            }
            close |= numf_same_rounding(point, v[4]);
            numf_free(point);
            point = v[4];
            v[4] = NULL;
            numf_clear(v, 5);
            if (close) {
                advanced = true;
                break;
            }
        }
        numf_free(target);
        numf_free(upper);
        if (!advanced || stage == goal) {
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
    domain_t bounds;
    if (!domain(request, &bounds))
        return NULL;
    numf_t *result = NULL;
    int endpoint = endpoint_round(request, &bounds, &result);
    if (endpoint < 0)
        return NULL;
    if (!endpoint) {
        __int128 guard = 16 - slope_floor(&bounds);
        if (bounds.target_top < -1) {
            unsigned __int128 magnitude = (unsigned __int128)-bounds.target_top;
            uint64_t high = magnitude >> 64;
            guard += high ? 128 - __builtin_clzll(high) : 64 - __builtin_clzll((uint64_t)magnitude);
            guard += 2;
        }
        for (size_t extra = (size_t)guard; extra <= 32768; extra *= 2) {
            size_t goal = request->precision + extra;
            if (goal < 32)
                goal = 32;
            if (goal > 63744) {
                errno = ERANGE;
                return NULL;
            }
            int status = solve(request, &bounds, goal, &result);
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

/* Enclose the increasing real branch without replacing the original target by its work snapshot. */
numf_t *numf_clausen2_inverse(const numr_t *source, size_t precision)
{
    if (!source || !num_precision_valid(precision) || precision > 63680) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(source))
        return numf_small(0, precision);
    request_t request = {source, precision};
    return numf_workspace_run(evaluate, &request);
}
