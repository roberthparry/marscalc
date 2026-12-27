/**
 * @file numc_clausen_inverse.c
 * @brief Residual-enclosed inverse Clausen trials on the increasing branch's upper continuation.
 *
 * In the convex strip 0<Re(z)<pi, Im(z)>0, the imaginary part of Cl2'(z) is strictly negative.
 * Integrating that derivative along a segment proves injectivity. An accepted Newton neighbourhood
 * lies inside this strip and satisfies explicit derivative/curvature contraction bounds, proving
 * existence and the selected root independently of trial convergence. Conjugation supplies the
 * lower continuation. Near the real axis, an analytic inverse disk supplies distinct quadratic
 * and cubic tail bounds, retaining tiny transverse coordinates without unit-sized error floors.
 * This private implementation admits positive-real targets. Its Number facade owns public
 * precision and real-axis policies; exhaustive image/resource qualification remains open.
 * Original independent Numr coordinates are recaptured throughout refinement; no reference engine
 * or public intermediate supplies a numerical result.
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
    bool conjugate;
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

static void clear(numc_t **values, size_t count)
{
    for (size_t index = 0; index < count; ++index)
        numc_free(values[index]);
}

static bool positive(const numf_t *value)
{
    numf_view_t view;
    return value && numf_borrow(value, &view) && view.count && !view.negative;
}

static numc_t *capture(const request_t *request, size_t working)
{
    numf_t *values[2] = {0};
    numc_t *result = NULL;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
        numf_t *owned = NULL;
        const numf_t *value = numr_float_operand(numc_component(request->source, coordinate),
                                                 working + 32, &owned);
        values[coordinate] = value ? numf_scaled(value, 0, coordinate && request->conjugate, working) : NULL;
        numf_free(owned);
        if (!values[coordinate])
            goto finish;
    }
    result = numc_capture_floats(values[0], values[1]);
finish:
    numf_clear(values, 2);
    return result;
}

/* A deliberately strict interior region also keeps all independent reference series geometric. */
static int interior(const numc_t *value, size_t working)
{
    if (!positive(part(value, 0)) || !positive(part(value, 1)))
        return 0;
    const numf_t *endpoint = numf_constant_borrow(NUMF_CONST_PI_2, working);
    numf_t *four = endpoint ? numf_small(4, working) : NULL;
    int status = four ? numf_order(part(value, 0), endpoint) < 0 && numf_order(part(value, 1), four) < 0 : -1;
    numf_free(four);
    return status;
}

/* Elementary arithmetic proposes a Newton direction only; it is not used to certify the root. */
static numc_t *slope(const numc_t *point, size_t working)
{
    numf_t *half[2] = {0}, *sine[2] = {0}, *logarithm[2] = {0};
    numc_t *result = NULL;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate)
        half[coordinate] = numf_scaled(part(point, coordinate), -1, false, working);
    if (!half[0] || !half[1] ||
        !numc_elementary_work_parts(half[0], half[1], NUMF_SIN, working, sine, sine + 1))
        goto finish;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate)
        sine[coordinate] = numf_scaled_take(sine[coordinate], 1, false);
    if (!sine[0] || !sine[1] ||
        !numc_elementary_work_parts(sine[0], sine[1], NUMF_LOG, working, logarithm, logarithm + 1))
        goto finish;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate)
        logarithm[coordinate] = numf_scaled_take(logarithm[coordinate], 0, true);
    if (logarithm[0] && logarithm[1])
        result = numc_capture_floats(logarithm[0], logarithm[1]);
finish:
    numf_clear(half, 2);
    numf_clear(sine, 2);
    numf_clear(logarithm, 2);
    return result;
}

static numc_t *seed(const request_t *request, const numc_t *target, size_t working)
{
    int saved = errno;
    numf_t *values[2] = {numf_clausen2_inverse(numc_component(request->source, 0), 64)};
    if (!values[0] && errno != EDOM)
        return NULL;
    if (!values[0])
        values[0] = numf_scaled_take(numf_small(1, working), -1, false);
    else
        numf_replace(values, numf_with_precision(values[0], working));
    values[1] = numf_small(0, working);
    numc_t *axis = values[0] && values[1] ? numc_capture_floats(values[0], values[1]) : NULL;
    numc_t *derivative = axis ? slope(axis, working) : NULL;
    numf_t *imaginary = derivative ? numf_binary(part(target, 1), part(derivative, 0), NUMF_DIVIDE, working) : NULL;
    numc_t *result = NULL;
    if (imaginary) {
        if (!positive(imaginary) || numf_top(imaginary) > 0)
            numf_replace(&imaginary, numf_small(1, working));
        if (imaginary)
            result = numc_capture_floats(values[0], imaginary);
    }
    numf_clear(values, 2);
    numf_free(imaginary);
    numc_free(axis);
    numc_free(derivative);
    if (result)
        errno = saved;
    return result;
}

/* The captured pi/2 gate is below8/5 at every work precision, hence cot(x/2)>3/4.
 * For0<y<=1, tanh(y/2)>y/3 and atan(t)>t/2 for0<t<=1; larger y uses monotonicity.
 * Thus |Im(F')|=atan(cot(x/2)*tanh(y/2))>min(y,1)/8, including capture uncertainty.
 * If x<=1,y<=1/8, |2sin(z/2)|^2 <=1-1/12+1/360+1/32<exp(-1/32),
 * so -log|2sin(z/2)|>1/64 supplies an additional real-axis derivative floor. */
static __int128 derivative_floor(const numc_t *point)
{
    __int128 floor = numf_top(part(point, 1)) - 4;
    if (floor > -4)
        floor = -4;
    numf_view_t view;
    const numf_t *real = part(point, 0);
    bool small = numf_top(real) <= 0 ||
                 (numf_borrow(real, &view) && view.count == 1 && view.words[0] == 1 && !view.scale);
    if (small && numf_top(part(point, 1)) <= -3 && floor < -6)
        floor = -6;
    return floor;
}

/* On a disk of radius at most x/4 inside the strip, |F''|<.5+4/x<2^(max(1,6-top(x))).
 * For exact centre derivative A and residual norm R, r=4R/A and Mr/A<=1/4 make
 * z-(F(z)-target)/F'(centre) a self-map contraction. Its unique root is the strip's
 * unique preimage. Thus numeric derivative error never enters the acceptance proof. */
static int certify(const request_t *request, const numc_t *point, const numc_t *target,
                   const numc_t *value, const numc_t *residual, size_t working, numc_t **result)
{
    __int128 error = INT64_MIN;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
        __int128 f = numf_top(part(value, coordinate)), y = numf_top(part(target, coordinate));
        error = maximum(error, numf_top(part(residual, coordinate)));
        error = maximum(error, f - (__int128)numf_precision(part(value, coordinate)) + 1);
        error = maximum(error, y - (__int128)working + 2);
        error = maximum(error, maximum(f, y) - (__int128)working + 3);
    }
    error += 2;
    __int128 a = derivative_floor(point), radius = error + 3 - a;
    __int128 x = numf_top(part(point, 0)), y = numf_top(part(point, 1));
    __int128 curvature = maximum(1, 6 - x);
    if (radius > x - 3 || radius > y - 3 || radius + curvature - a > -2)
        return 0;
    numf_t *rounded[2] = {0};
    int status = 0;
    for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
        const numf_t *component = part(point, coordinate);
        __int128 allowance = radius - numf_top(component) + numf_precision(component);
        if (allowance > UINT_MAX) {
            status = 0;
            goto finish;
        }
        status = numf_round_relative(component, allowance < 0 ? 0 : (unsigned)allowance,
                                      request->precision, rounded + coordinate);
        if (status <= 0)
            goto finish;
    }
    if (request->conjugate)
        rounded[1] = numf_scaled_take(rounded[1], 0, true);
    *result = rounded[1] ? numc_capture_floats(rounded[0], rounded[1]) : NULL;
    status = *result ? 1 : -1;
finish:
    numf_clear(rounded, 2);
    return status;
}

static numc_t *proposal(const numc_t *point, const numc_t *correction, size_t working)
{
    numf_t *step[2] = {0};
    numc_t *result = NULL;
    for (unsigned reduction = 0; reduction < 128; ++reduction) {
        for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
            step[coordinate] = numf_scaled(part(correction, coordinate), -(int64_t)reduction, false, working);
            if (step[coordinate]) {
                numf_t *next = numf_binary(part(point, coordinate), step[coordinate], NUMF_SUBTRACT, working);
                numf_replace(step + coordinate, next);
            }
        }
        if (!step[0] || !step[1])
            break;
        result = numc_capture_floats(step[0], step[1]);
        numf_clear(step, 2);
        int admitted = result ? interior(result, working) : -1;
        if (admitted > 0)
            break;
        numc_free(result);
        result = NULL;
        if (admitted < 0)
            break;
    }
    numf_clear(step, 2);
    if (!result && !errno)
        errno = ERANGE;
    return result;
}

static unsigned exponent_length(__int128 exponent)
{
    unsigned __int128 magnitude = exponent < 0 ? (unsigned __int128)-exponent : (unsigned __int128)exponent;
    uint64_t high = magnitude >> 64;
    return high ? 128u - (unsigned)__builtin_clzll(high) :
           magnitude ? 64u - (unsigned)__builtin_clzll((uint64_t)magnitude) : 0;
}

static numf_t *real_forward(const numf_t *point, size_t precision)
{
    numr_t source = numr_from_float(point);
    numf_t *result = numr_kind(&source) ? numf_clausen2(&source, precision) : NULL;
    numr_destroy(&source);
    return result;
}

/* A symmetric difference encloses the true slope without depending on an uncertified
 * elementary work derivative. On this interval |F'''|<2^(10-2*top(x)); the truncation
 * error is at most that bound times h^2. Correctly rounded wider forward values, exact
 * dyadic offsets/scaling and the real-root capture supply the remaining explicit radii. */
static int axis_slope(const numf_t *point, __int128 gap_top, size_t working,
                      numf_t **result, __int128 *error)
{
    __int128 x = numf_top(point), half = (working + 97) / 2;
    __int128 step = x - half - 4;
    if (step > gap_top - 6)
        step = gap_top - 6;
    __int128 forward_top = x + exponent_length(x) + 4;
    __int128 budget = forward_top - step + working + 64;
    if (budget > 63808 || step < INT64_MIN + 1 || step > INT64_MAX - 1)
        return 0;
    size_t wide = (size_t)budget;
    uint64_t one = 1;
    numf_t *v[6] = {numf_from_words(&one, 1, (int64_t)step, false, wide)};
    v[1] = v[0] ? numf_binary(point, v[0], NUMF_SUBTRACT, wide) : NULL;
    v[2] = v[0] ? numf_binary(point, v[0], NUMF_ADD, wide) : NULL;
    v[3] = v[1] ? real_forward(v[1], wide) : NULL;
    v[4] = v[2] ? real_forward(v[2], wide) : NULL;
    v[5] = v[3] && v[4] ? numf_binary(v[4], v[3], NUMF_SUBTRACT, wide) : NULL;
    numf_t *s = v[5] ? numf_scaled(v[5], -(int64_t)step - 1, false, working) : NULL;
    int status = s ? 1 : -1;
    if (s) {
        __int128 numerical = maximum(numf_top(v[3]), numf_top(v[4])) - budget - step + 4;
        __int128 truncation = 10 - 2 * x + 2 * step;
        __int128 root_capture = maximum(1, 6 - x) + x - (__int128)working;
        *error = maximum(maximum(numerical, truncation), maximum(root_capture,
                         numf_top(s) - (__int128)working + 2)) + 3;
        *result = s;
    }
    numf_clear(v, 6);
    return status;
}

/* Let a be the original real target and x its real root. An inverse disk with source
 * radius rho=A*r/4 and |G(a+w)-x|<r follows from |F'(x)|>=A and M*r<=A/16.
 * Its real coefficients give real tail <2*r*(|b|/rho)^2 and imaginary tail
 * <2*r*(|b|/rho)^3 for |b|/rho<=1/4. Linear imaginary work therefore retains its
 * own tiny exponent, while real-root, slope and original capture radii stay separate. */
static int near_axis(const request_t *request, numc_t **result)
{
    numf_t *owned = NULL;
    const numf_t *imaginary = numr_float_operand(numc_component(request->source, 1), 96, &owned);
    bool available = imaginary != NULL, small = imaginary && numf_top(imaginary) <= -16;
    numf_free(owned);
    if (!available)
        return -1;
    if (!small)
        return 0;
    int saved = errno;
    for (size_t extra = 96; extra <= 12288; extra *= 2) {
        size_t working = request->precision + extra;
        if (working > 40000)
            return 0;
        numf_t *v[7] = {numf_clausen2_inverse(numc_component(request->source, 0), working)};
        if (!v[0]) {
            if (errno == EDOM || errno == ERANGE) {
                errno = saved;
                return 0;
            }
            return -1;
        }
        const numf_t *endpoint = numf_constant_borrow(NUMF_CONST_PI_3, working);
        v[1] = endpoint ? numf_binary(endpoint, v[0], NUMF_SUBTRACT, working) : NULL;
        numc_t *target = v[1] ? capture(request, working) : NULL;
        int status = -1;
        if (!target)
            goto finish;
        __int128 x = numf_top(v[0]), gap = numf_top(v[1]), b = numf_top(part(target, 1));
        status = 0;
        if (!positive(v[1]) || gap <= 8 - (__int128)working)
            goto finish;
        __int128 a = gap - 3, curvature = maximum(1, 6 - x);
        __int128 radius = x - 5;
        if (radius > gap - 5)
            radius = gap - 5;
        if (radius > a - curvature - 4)
            radius = a - curvature - 4;
        __int128 rho = a + radius - 2, ratio = b + 1 - rho;
        if (ratio > -2)
            goto decline;
        __int128 real_tail = radius + 2 * ratio + 1, imaginary_tail = radius + 3 * ratio + 1;
        /* More arithmetic bits cannot reduce the omitted analytic terms. Leave room for
         * final rounding here; the full nonlinear solver owns targets needing those terms. */
        if (real_tail >= x - (__int128)request->precision - 8)
            goto decline;
        __int128 derivative_error = 0;
        status = axis_slope(v[0], gap, working, v + 2, &derivative_error);
        if (status <= 0)
            goto finish;
        status = 0;
        if (!positive(v[2]) || derivative_error >= a - 2)
            goto finish;
        v[3] = numf_binary(part(target, 1), v[2], NUMF_DIVIDE, working);
        if (!v[3]) {
            status = -1;
            goto finish;
        }
        if (imaginary_tail >= numf_top(v[3]) - (__int128)request->precision - 8)
            goto decline;
        __int128 finite_errors[2] = {
            x - (__int128)working,
            maximum(maximum(b + derivative_error + 2 - 2 * a, b - (__int128)working + 3 - a),
                    numf_top(v[3]) - (__int128)working + 1),
        };
        __int128 tails[2] = {real_tail, imaginary_tail};
        __int128 errors[2] = {maximum(finite_errors[0], tails[0]) + 2,
                             maximum(finite_errors[1], tails[1]) + 2};
        for (unsigned coordinate = 0; coordinate < 2; ++coordinate) {
            const numf_t *component = v[coordinate ? 3 : 0];
            __int128 allowance = errors[coordinate] - numf_top(component) + numf_precision(component);
            status = allowance > UINT_MAX ? 0 :
                     numf_round_relative(component, allowance < 0 ? 0 : (unsigned)allowance,
                                         request->precision, v + 4 + coordinate);
            if (!status && tails[coordinate] >= finite_errors[coordinate] + 4)
                goto decline;
            if (status <= 0)
                goto finish;
        }
        if (request->conjugate)
            v[5] = numf_scaled_take(v[5], 0, true);
        *result = v[5] ? numc_capture_floats(v[4], v[5]) : NULL;
        status = *result ? 1 : -1;
finish:
        numc_free(target);
        numf_clear(v, 7);
        if (status)
            return status;
        continue;
decline:
        numc_free(target);
        numf_clear(v, 7);
        errno = saved;
        return 0;
    }
    errno = saved;
    return 0;
}

static int solve(const request_t *request, size_t goal, numc_t **result)
{
    numc_t *point = NULL;
    int status = -1;
    for (size_t stage = 32;; stage = stage > goal / 2 ? goal : stage * 2) {
        size_t working = maximum(96, stage + 64);
        numc_t *target = capture(request, working);
        numc_t *expanded = target ? point ? numc_with_precision(point, working) : seed(request, target, working) : NULL;
        if (!expanded) {
            numc_free(target);
            goto finish;
        }
        numc_free(point);
        point = expanded;
        bool advanced = false;
        for (unsigned iteration = 0; iteration < 128; ++iteration) {
            numc_t *v[5] = {numc_clausen2(point, working - 32)};
            v[1] = v[0] ? numc_binary(v[0], target, NUMR_SUBTRACT, working) : NULL;
            if (!v[1]) {
                clear(v, 5);
                numc_free(target);
                goto finish;
            }
            if (working >= request->precision + 16) {
                status = certify(request, point, target, v[0], v[1], working, result);
                if (status) {
                    clear(v, 5);
                    numc_free(target);
                    goto finish;
                }
                status = -1;
            }
            if (top(v[1]) < maximum(top(v[0]), top(target)) - (__int128)working + 36) {
                clear(v, 5);
                advanced = true;
                break;
            }
            v[2] = slope(point, working);
            v[3] = v[2] ? numc_binary(v[1], v[2], NUMR_DIVIDE, working) : NULL;
            v[4] = v[3] ? proposal(point, v[3], working) : NULL;
            if (!v[4]) {
                clear(v, 5);
                numc_free(target);
                goto finish;
            }
            bool close = top(v[3]) < top(point) - (__int128)stage - 8;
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
        if (!advanced || stage == goal) {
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
    numc_t *nearby = NULL;
    int special = near_axis(request, &nearby);
    if (special)
        return nearby;
    for (size_t extra = 96; extra <= 16384; extra *= 2) {
        if (request->precision > 63744 - extra) {
            errno = ERANGE;
            return NULL;
        }
        numc_t *result = NULL;
        int status = solve(request, request->precision + extra, &result);
        if (status)
            return result;
    }
    errno = ERANGE;
    return NULL;
}

/* Certify a selected strip preimage while retaining both original real-only target coordinates. */
numc_t *numc_clausen2_inverse(const numc_t *source, size_t precision)
{
    if (!source || numc_is_real(source) || !num_precision_valid(precision) || precision > 63648) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_sign(numc_component(source, 0)) <= 0) {
        errno = EDOM;
        return NULL;
    }
    request_t request = {source, precision, numr_signbit(numc_component(source, 1))};
    return numf_workspace_run(evaluate, &request);
}
