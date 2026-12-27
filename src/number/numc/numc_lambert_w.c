/**
 * @file numc_lambert_w.c
 * @brief Native Lambert germ and selected branches with root-disk and phase enclosures.
 *
 * Non-zero source coordinates are bounded by one eighth. Their norm is below 3/16, so Rouche's
 * theorem places the unique principal zero of w*exp(w)-z inside |w|<1/4. Trial coordinates bounded
 * by one quarter remain in |w|<1/2. There Re(1+z*exp(-w))>1/2, making twice the complex residual
 * of G(w)=w-z*exp(-w) a root-distance bound. Binary64 Halley work supplies only a trial seed;
 * native cubic refinement and explicit component endpoints decide the result. Original Numr
 * coordinates regenerate on retries, and the final Numc owner contains two independent Numr values.
 * A second policy admits finite original coordinates and integer-selected branches. Its local
 * Rouche disk encloses a root of G; disjoint quadrant phase windows identify the requested branch.
 * Mathematically real roots and named axial identities belong to the owning Number frontend.
 * Both policies share refinement and component rounding. Logarithmic seeds retain out-of-binary64 exponents;
 * unresolved local disks or branch windows report failure rather than returning an unverified iterate.
 */
#include <complex.h>
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct _lambert_request_t request_t;

typedef struct {
    int64_t source_exponent;
    int64_t point_exponent;
    bool (*seed)(const request_t *request, numf_t *const target[2], size_t working, numf_t **point);
    int (*certify)(const request_t *request, numf_t *const point[2], numf_t *const target[2],
                   numf_t *const value[2], numf_t *const residual[2], unsigned padding, numc_t **result);
} root_policy_t;

struct _lambert_request_t {
    const numr_t *source[2];
    size_t precision;
    int branch;
    const root_policy_t *policy;
};

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static __int128 pair_top(numf_t *const values[2])
{
    return maximum(numf_top(values[0]), numf_top(values[1]));
}

static bool inside_coordinate(const numf_t *value, int64_t exponent)
{
    numf_view_t view;
    return numf_borrow(value, &view) && (numf_top(value) <= exponent ||
        (view.count == 1 && view.words[0] == 1 && view.scale == exponent));
}

/* Ordinary floats retain all source bits. An exact fraction rounded onto the endpoint needs an exact comparison. */
static int inside_source(const numr_t *original, const numf_t *captured, int64_t exponent)
{
    if (!inside_coordinate(captured, exponent))
        return 0;
    if (exponent == INT64_MAX)
        return 1;
    numf_view_t view;
    if (!numf_borrow(captured, &view))
        return -1;
    if (numr_kind(original) == NUMR_FLOAT || view.count != 1 || view.words[0] != 1 || view.scale != exponent)
        return 1;
    number_t exact = numr_exact_copy(original), magnitude = {0}, boundary = {0};
    if (num_is_valid(exact)) {
        magnitude = num_abs(exact);
        boundary = num_create_from_frac(exponent < 0 ? 1 : 1L << exponent,
                                        exponent < 0 ? 1UL << -exponent : 1);
    }
    int status = num_is_valid(magnitude) && num_is_valid(boundary) ? num_le(magnitude, boundary) : -1;
    num_destroy(&exact);
    num_destroy(&magnitude);
    num_destroy(&boundary);
    return status;
}

static bool product(numf_t *const left[2], numf_t *const right[2], size_t working, numf_t **result)
{
    const numf_t *a[2] = {left[0], left[1]}, *b[2] = {right[0], right[1]};
    return numc_product_work_parts(a, b, working, result);
}

static bool trial_coordinates(numf_t *const target[2], double complex *source)
{
    numf_view_t view[2];
    if (!numf_borrow(target[0], view) || !numf_borrow(target[1], view + 1))
        return false;
    *source = CMPLX(numf_trial_value(view), numf_trial_value(view + 1));
    return true;
}

static bool finish_seed(double complex source, double complex w, size_t working, numf_t **point)
{
    for (unsigned step = 0; step < 16; ++step) {
        double complex exponential = cexp(w), offset = w + 1;
        double complex residual = w * exponential - source;
        double complex correction = residual / (exponential * offset - (w + 2) * residual / (2 * offset));
        double complex next = w - correction;
        if (!isfinite(creal(next)) || !isfinite(cimag(next)))
            break;
        w = next;
        if (cabs(correction) <= 4 * DBL_EPSILON * cabs(w))
            break;
    }
    if (!isfinite(creal(w)) || !isfinite(cimag(w))) {
        errno = ERANGE;
        return false;
    }
    point[0] = numf_from_qfloat((qfloat_t){creal(w), 0}, working);
    point[1] = point[0] ? numf_from_qfloat((qfloat_t){cimag(w), 0}, working) : NULL;
    return point[0] && point[1];
}

static bool seed_germ(const request_t *request, numf_t *const target[2], size_t working, numf_t **point)
{
    (void)request;
    int saved = errno;
    double complex source;
    if (!trial_coordinates(target, &source))
        return false;
    errno = saved;
    bool ok = finish_seed(source, source, working, point);
    if (ok)
        errno = saved;
    return ok;
}

/* The logarithmic seed keeps a finite target's exponent separate, including values outside binary64's range. */
static bool seed_large_branch(const request_t *request, numf_t *const target[2], size_t working, numf_t **point)
{
    numf_t *first[2] = {0}, *second[2] = {0}, *turn = NULL;
    bool ok = numc_elementary_work_parts(target[0], target[1], NUMF_LOG, working, first, first + 1);
    if (ok && request->branch) {
        turn = numf_constant_work(NUMF_CONST_2PI, working);
        ok = turn && numf_replace(&turn, numf_with_long(turn, request->branch, NUMF_MULTIPLY, working)) &&
             numf_replace(first + 1, numf_binary(first[1], turn, NUMF_ADD, working));
    }
    ok = ok && numc_elementary_work_parts(first[0], first[1], NUMF_LOG, working, second, second + 1);
    for (unsigned c = 0; ok && c < 2; ++c) {
        point[c] = numf_binary(first[c], second[c], NUMF_SUBTRACT, working);
        ok = point[c] != NULL;
    }
    numf_free(turn);
    numf_clear(first, 2);
    numf_clear(second, 2);
    return ok;
}

/* Branch-point and logarithmic expansions choose only a trial. Native phase windows identify the final branch. */
static bool seed_branch(const request_t *request, numf_t *const target[2], size_t working, numf_t **point)
{
    int saved = errno;
    double complex source;
    if (!trial_coordinates(target, &source))
        return false;
    if (!isfinite(creal(source)) || !isfinite(cimag(source)) ||
        (creal(source) == 0 && cimag(source) == 0))
        return seed_large_branch(request, target, working, point);
    double complex local = 0x1.5bf0a8b145769p+1 * source + 1, w;
    bool lower_local = request->branch == -1 && cimag(source) > 0;
    if ((request->branch == 0 || lower_local) && cabs(local) < .25) {
        double complex p = csqrt(2 * local);
        if (lower_local)
            p = -p;
        w = -1 + p - p * p / 3 + 11 * p * p * p / 72;
    } else if (request->branch == 0) {
        w = cabs(source) < .5 ? source : creal(source) >= 0 ? clog(1 + source) : clog(source);
    } else {
        double complex first = clog(source) + CMPLX(0, 0x1.921fb54442d18p+2 * request->branch);
        double complex second = clog(first);
        w = first - second + second / first;
    }
    errno = saved;
    if (creal(w) == -1 && cimag(w) == 0) {
        errno = ERANGE;
        return false;
    }
    bool ok = finish_seed(source, w, working, point);
    if (ok)
        errno = saved;
    return ok;
}

/* Chebyshev uses one complex reciprocal and three products. Its trial is never accepted by agreement. */
static bool update(numf_t *const point[2], numf_t *const residual[2], size_t working,
                   numf_t **next, __int128 *step_top)
{
    numf_t *one = numf_small(1, working), *zero = numf_small(0, working);
    numf_t *offset = one && zero ? numf_with_long(point[0], 1, NUMF_ADD, working) : NULL;
    numf_t *reciprocal[2] = {0}, *correction[2] = {0}, *square[2] = {0};
    numf_t *coefficient[2] = {0}, *cubic[2] = {0}, *candidate[2] = {0};
    const numf_t *numerator[2] = {one, zero}, *denominator[2] = {offset, point[1]};
    bool ok = offset && numc_quotient_work_parts(numerator, denominator, working, reciprocal);
    if (!ok || !product(residual, reciprocal, working, correction) ||
        !product(correction, correction, working, square)) {
        ok = false;
        goto finish;
    }
    coefficient[0] = numf_with_long(reciprocal[0], 1, NUMF_ADD, working);
    coefficient[0] = numf_scaled_take(coefficient[0], -1, false);
    coefficient[1] = coefficient[0] ? numf_scaled(reciprocal[1], -1, false, working) : NULL;
    if (!coefficient[1] || !product(square, coefficient, working, cubic)) {
        ok = false;
        goto finish;
    }
    *step_top = maximum(pair_top(correction), pair_top(cubic)) + 2;
    for (unsigned c = 0; c < 2; ++c) {
        candidate[c] = numf_binary(point[c], correction[c], NUMF_SUBTRACT, working);
        if (!candidate[c] || !numf_replace(candidate + c,
                numf_binary(candidate[c], cubic[c], NUMF_SUBTRACT, working))) {
            ok = false;
            goto finish;
        }
    }
    next[0] = candidate[0];
    next[1] = candidate[1];
    candidate[0] = candidate[1] = NULL;
finish:
    numf_free(one);
    numf_free(zero);
    numf_free(offset);
    numf_clear(reciprocal, 2);
    numf_clear(correction, 2);
    numf_clear(square, 2);
    numf_clear(coefficient, 2);
    numf_clear(cubic, 2);
    numf_clear(candidate, 2);
    return ok;
}

/* Bounded exponential/trigonometric work, capture, products and subtraction fit this absolute budget.
 * The shared scalar exponential has 32+2*bit_length(q) relative work powers; eight extra powers
 * contain the bounded Cartesian composition. Three further powers combine the separate radii;
 * two convert max-component residual to twice its Euclidean norm through the global G' bound. */
static int round_disk(numf_t *const point[2], __int128 radius, size_t precision, numc_t **result)
{
    size_t working = numf_precision(point[0]);
    numf_t *rounded[2] = {0};
    int status = 0;
    for (unsigned c = 0; c < 2; ++c) {
        __int128 top = numf_top(point[c]), allowance = radius - top + working;
        if (top == INT64_MIN || allowance > UINT_MAX) {
            status = 0;
            goto finish;
        }
        status = numf_round_relative(point[c], allowance < 0 ? 0 : (unsigned)allowance,
                                      precision, rounded + c);
        if (status <= 0)
            goto finish;
    }
    *result = numc_capture_floats(rounded[0], rounded[1]);
    status = *result ? 1 : -1;
finish:
    numf_clear(rounded, 2);
    return status;
}

static int certify_germ(const request_t *request, numf_t *const point[2], numf_t *const target[2],
                        numf_t *const value[2], numf_t *const residual[2], unsigned padding, numc_t **result)
{
    size_t working = numf_precision(point[0]);
    unsigned logarithm = 64u - (unsigned)__builtin_clzll(working);
    __int128 scale = maximum(maximum(pair_top(point), pair_top(target)), pair_top(value));
    __int128 radius = maximum(pair_top(residual), scale - working + 40 + 2 * logarithm + padding) + 5;
    return round_disk(point, radius, request->precision, result);
}

/* Each quadrant supplies an open interval of length pi/2 for the principal argument.
 * Therefore y lies in ((4k+d-1)*pi/2,(4k+d+1)*pi/2), d=quadrant(z)-quadrant(w).
 * An axial source has a singleton argument interval and a narrower window. The windows are
 * disjoint for distinct integer k. A disk avoiding both root axes fixes
 * w's quadrant. Forty-eight error powers include the pi capture, endpoint products and
 * subtraction at the actual coordinate exponent. Ambiguous 128-bit windows retry at the native
 * point's full precision. The admitted margin contains both endpoint and root-disk errors. */
static int phase_window_work(const request_t *request, numf_t *const point[2], __int128 radius, size_t precision)
{
    static const int lower_quadrant[] = {0, 1, -1, -2};
    if (radius > -40 || radius > numf_top(point[0]) - 4 || radius > numf_top(point[1]) - 4)
        return 0;
    numf_view_t view[2];
    if (!numf_borrow(point[0], view) || !numf_borrow(point[1], view + 1))
        return -1;
    int source_low, source_high;
    if (numr_is_zero(request->source[0]))
        source_low = source_high = numr_sign(request->source[1]) < 0 ? -1 : 1;
    else if (numr_is_zero(request->source[1]))
        source_low = source_high = numr_sign(request->source[0]) > 0 ? 0 :
            numr_signbit(request->source[1]) ? -2 : 2;
    else {
        unsigned quadrant = (numr_sign(request->source[0]) < 0) | ((numr_sign(request->source[1]) < 0) << 1);
        source_low = lower_quadrant[quadrant];
        source_high = source_low + 1;
    }
    unsigned root_quadrant = view[0].negative | (view[1].negative << 1);
    int64_t lower_coefficient = 4 * (int64_t)request->branch + source_low - lower_quadrant[root_quadrant] - 1;
    int64_t upper_coefficient = 4 * (int64_t)request->branch + source_high - lower_quadrant[root_quadrant];
    if (lower_coefficient < LONG_MIN || upper_coefficient > LONG_MAX) {
        errno = ERANGE;
        return -1;
    }
    numf_t *pi = numf_constant_work(NUMF_CONST_PI, precision);
    pi = numf_scaled_take(pi, -1, false);
    numf_t *lower = pi ? numf_with_long(pi, (long)lower_coefficient, NUMF_MULTIPLY, precision) : NULL;
    numf_t *upper = lower ? numf_with_long(pi, (long)upper_coefficient, NUMF_MULTIPLY, precision) : NULL;
    numf_t *left = upper ? numf_binary(point[1], lower, NUMF_SUBTRACT, precision) : NULL;
    numf_t *right = left ? numf_binary(upper, point[1], NUMF_SUBTRACT, precision) : NULL;
    int status = -1;
    __int128 separation = maximum(radius, 48 + maximum(0, pair_top(point)) - (__int128)precision) + 3;
    if (right && numf_borrow(left, view) && numf_borrow(right, view + 1))
        status = view[0].count && view[1].count && !view[0].negative && !view[1].negative &&
                 numf_top(left) > separation && numf_top(right) > separation;
    numf_free(pi);
    numf_free(lower);
    numf_free(upper);
    numf_free(left);
    numf_free(right);
    return status;
}

static int phase_window(const request_t *request, numf_t *const point[2], __int128 radius)
{
    int status = phase_window_work(request, point, radius, 128);
    size_t working = numf_precision(point[0]);
    return status || working <= 128 ? status : phase_window_work(request, point, radius, working);
}

/* Rouche on a local disk uses G=w-z*exp(-w), D=1+z*exp(-w).
 * If |D|>=2^(d-2), the chosen dyadic radius makes the linear boundary term exceed
 * the residual sixteenfold. The second-order remainder is bounded by |z*exp(-w)|*r*r
 * for r<=1/256. Its additional admission leaves another 64-fold margin. Independent
 * forward errors include phase reduction through the argument's magnitude exponent. Source-capture
 * error is transported through exp(-w): its absolute scale follows the resulting product, rather
 * than the potentially enormous unscaled target. Complex norms differ from max-coordinate norms
 * by at most a factor of sqrt(2); the existing forty error powers cover this norm conversion. */
static int certify_branch(const request_t *request, numf_t *const point[2], numf_t *const target[2],
                          numf_t *const value[2], numf_t *const residual[2], unsigned padding, numc_t **result)
{
    size_t working = numf_precision(point[0]);
    unsigned logarithm = 64u - (unsigned)__builtin_clzll(working);
    __int128 argument = maximum(0, pair_top(point));
    (void)target;
    __int128 scale = maximum(0, maximum(pair_top(point), pair_top(value)));
    __int128 forward = scale - working + 40 + 2 * logarithm + padding + argument;
    numf_t *derivative[2] = {numf_with_long(value[0], 1, NUMF_ADD, working), value[1]};
    if (!derivative[0])
        return -1;
    __int128 d = pair_top(derivative);
    numf_free(derivative[0]);
    if (d == INT64_MIN || d <= forward + 8)
        return 0;
    __int128 centre = maximum(pair_top(residual), forward) + 3;
    __int128 radius = centre - d + 6;
    __int128 factor = maximum(pair_top(value), forward) + 3;
    if (radius > -8 || radius > d - factor - 8)
        return 0;
    int status = round_disk(point, radius, request->precision, result);
    if (status <= 0)
        return status;
    int phase = phase_window(request, point, radius);
    if (phase <= 0) {
        numc_free(*result);
        *result = NULL;
    }
    return phase;
}

/* For d=old-next, exp(-next)=exp(-old)*(1+d+d*d/2+R), |R|<2*|d|^3.
 * The max-component norm gains fewer than one binary power in each conversion. The admission
 * test puts the omitted product below the original forward radius; four extra powers cover
 * propagation, the intervening Cartesian operations and an adjacent-binade change. */
static int transported(const request_t *request, numf_t *const old[2], numf_t *const next[2],
                       numf_t *const target[2], numf_t *const value[2], numc_t **result)
{
    if (!inside_coordinate(next[0], request->policy->point_exponent) ||
        !inside_coordinate(next[1], request->policy->point_exponent))
        return 0;
    size_t working = numf_precision(next[0]);
    unsigned logarithm = 64u - (unsigned)__builtin_clzll(working);
    numf_t *delta[2] = {numf_binary(old[0], next[0], NUMF_SUBTRACT, working),
                        numf_binary(old[1], next[1], NUMF_SUBTRACT, working)};
    numf_t *square[2] = {0}, *factor[2] = {0}, *updated[2] = {0}, *residual[2] = {0};
    int status = -1;
    if (!delta[0] || !delta[1])
        goto finish;
    __int128 top = pair_top(delta);
    if (top == INT64_MIN || top >= -4 || 3 * top + 8 > -(__int128)working + 40 + 2 * logarithm) {
        status = 0;
        goto finish;
    }
    if (!product(delta, delta, working, square))
        goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        square[c] = numf_scaled_take(square[c], -1, false);
        factor[c] = square[c] ? numf_binary(delta[c], square[c], NUMF_ADD, working) : NULL;
        if (!factor[c])
            goto finish;
    }
    if (!numf_replace(factor, numf_with_long(factor[0], 1, NUMF_ADD, working)) ||
        !product(value, factor, working, updated))
        goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        residual[c] = numf_binary(next[c], updated[c], NUMF_SUBTRACT, working);
        if (!residual[c])
            goto finish;
    }
    status = request->policy->certify(request, next, target, updated, residual, 4, result);
finish:
    numf_clear(delta, 2);
    numf_clear(square, 2);
    numf_clear(factor, 2);
    numf_clear(updated, 2);
    numf_clear(residual, 2);
    return status;
}

static int solve(const request_t *request, size_t goal, numc_t **result)
{
    /* The wider row retains four forward-error powers after exponential transport, within three initial words. */
    static const size_t guards[] = {80, 132};
    size_t guard = guards[request->precision > 64], stage = 53;
    if (goal < stage)
        goal = stage;
    numf_t *point[2] = {0};
    int status = -1;
    for (;;) {
        if (stage > SIZE_MAX - guard - 32 || !num_precision_valid(stage + guard + 32)) {
            errno = ERANGE;
            goto finish;
        }
        size_t working = stage + guard;
        if (!number_work_step("Lambert W precision refinement"))
            goto finish;
        numf_t *target[2] = {0}, *owned[2] = {0};
        bool valid = true;
        for (unsigned c = 0; c < 2 && valid; ++c) {
            const numf_t *source = numr_float_operand(request->source[c], working + 32, owned + c);
            int admitted = source ? inside_source(request->source[c], source, request->policy->source_exponent) : -1;
            if (!admitted)
                errno = EDOM;
            target[c] = admitted > 0 ? numf_with_precision(source, working) : NULL;
            valid = target[c] != NULL;
        }
        numf_clear(owned, 2);
        if (!valid) {
            numf_clear(target, 2);
            goto finish;
        }
        if (!point[0])
            valid = request->policy->seed(request, target, working, point);
        else
            for (unsigned c = 0; c < 2 && valid; ++c)
                valid = numf_replace(point + c, numf_with_precision(point[c], working));
        if (!valid) {
            numf_clear(target, 2);
            goto finish;
        }
        bool advanced = false;
        for (unsigned iteration = 0; iteration < 32; ++iteration) {
            if (!number_work_step("Lambert W iteration")) {
                numf_clear(target, 2);
                goto finish;
            }
            if (!inside_coordinate(point[0], request->policy->point_exponent) ||
                !inside_coordinate(point[1], request->policy->point_exponent)) {
                errno = ERANGE;
                numf_clear(target, 2);
                goto finish;
            }
            numf_t *opposite[2] = {numf_scaled(point[0], 0, true, working),
                                   numf_scaled(point[1], 0, true, working)};
            numf_t *exponential[2] = {0}, *value[2] = {0}, *residual[2] = {0}, *next[2] = {0};
            bool ok = opposite[0] && opposite[1] &&
                numc_elementary_work_parts(opposite[0], opposite[1], NUMF_EXP, working,
                                            exponential, exponential + 1) &&
                product(target, exponential, working, value);
            for (unsigned c = 0; c < 2 && ok; ++c) {
                residual[c] = numf_binary(point[c], value[c], NUMF_SUBTRACT, working);
                ok = residual[c] != NULL;
            }
            numf_clear(opposite, 2);
            numf_clear(exponential, 2);
            if (ok && working >= request->precision + 16) {
                status = request->policy->certify(request, point, target, value, residual, 0, result);
                if (status) {
                    numf_clear(value, 2);
                    numf_clear(residual, 2);
                    numf_clear(target, 2);
                    goto finish;
                }
                status = -1;
            }
            __int128 step_top = 0;
            ok = ok && update(point, residual, working, next, &step_top);
            if (ok && working >= request->precision + 16) {
                status = transported(request, point, next, target, value, result);
                if (status) {
                    numf_clear(value, 2);
                    numf_clear(residual, 2);
                    numf_clear(next, 2);
                    numf_clear(target, 2);
                    goto finish;
                }
                status = -1;
            }
            numf_clear(value, 2);
            numf_clear(residual, 2);
            if (!ok) {
                numf_clear(next, 2);
                numf_clear(target, 2);
                goto finish;
            }
            bool close = step_top < pair_top(point) - stage - 6 ||
                (numf_same_rounding(point[0], next[0]) && numf_same_rounding(point[1], next[1]));
            numf_clear(point, 2);
            point[0] = next[0];
            point[1] = next[1];
            if (close) {
                advanced = true;
                break;
            }
        }
        numf_clear(target, 2);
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
    numf_clear(point, 2);
    return status;
}

static const root_policy_t policies[] = {
    [0] = {-3, -2, seed_germ,   certify_germ},
    [1] = {INT64_MAX, INT64_MAX, seed_branch, certify_branch},
};

static void *evaluate(void *context)
{
    const request_t *request = context;
    for (size_t extra = 64; extra <= 16384; extra *= 2) {
        if (request->precision > SIZE_MAX - extra || !num_precision_valid(request->precision + extra)) {
            errno = ERANGE;
            return NULL;
        }
        numc_t *result = NULL;
        int status = solve(request, request->precision + extra, &result);
        if (status < 0)
            return NULL;
        if (status > 0)
            return result;
    }
    errno = ERANGE;
    return NULL;
}

/* Evaluate the bounded principal germ behind its source-preserving public owner. */
numc_t *numc_lambert_principal(const numr_t *real, const numr_t *imaginary, size_t precision)
{
    if (numr_kind(real) == NUMR_INVALID || numr_kind(imaginary) == NUMR_INVALID ||
        !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(real) || numr_is_zero(imaginary)) {
        errno = EDOM;
        return NULL;
    }
    request_t request = {.source = {real, imaginary}, .precision = precision, .policy = policies};
    return numf_workspace_run(evaluate, &request);
}

/* Enclose a selected non-real root; the owning frontend handles real and named axial identities. */
numc_t *numc_lambert_branch(const numr_t *real, const numr_t *imaginary, int branch, size_t precision)
{
    if (numr_kind(real) == NUMR_INVALID || numr_kind(imaginary) == NUMR_INVALID ||
        !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(real) && numr_is_zero(imaginary)) {
        errno = EDOM;
        return NULL;
    }
    request_t request = {.source = {real, imaginary}, .precision = precision, .branch = branch, .policy = policies + 1};
    return numf_workspace_run(evaluate, &request);
}
