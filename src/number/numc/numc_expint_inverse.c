/**
 * @file numc_expint_inverse.c
 * @brief Residual-enclosed inverse Ei/E1 germs, convex univalent extensions and inverse-Li composition.
 *
 * The independent real inverse supplies the branch centre a>0. On a disk of radius at most
 * min(a,1)/16, either derivative exp(+/-z)/z varies by less than one third of its central value.
 * A stricter target disk lies in that disk's image, so the straight target segment stays on the
 * selected real germ. Newton steps only propose points; explicit forward, capture and residual
 * radii prove a local root before component rounding. Inverse Li exponentiates the enclosed Ei
 * root inside the principal logarithm sheet. Numc retains two independently owned Numr components;
 * no external numerical engine, public temporary or source mutation supplies result digits.
 * Larger transverse targets may use a convex right-half-plane domain where the forward derivative
 * has a strictly signed real part. Integrating that derivative along any segment proves injectivity.
 * Independent residual balls must remain inside this domain before the extended root is published.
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
    unsigned family;
    size_t precision;
    numf_t *centre;
    int64_t radius;
    __int128 target_radius;
    __int128 transverse;
    __int128 displacement;
    bool extended_domain;
} inverse_request_t;

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static void clear_pairs(numf_t **values, size_t pairs)
{
    numf_clear(values, 2 * pairs);
}

static bool capture(const numc_t *source, size_t precision, numf_t **result)
{
    for (unsigned part = 0; part < 2; ++part) {
        result[part] = numr_float_copy(numc_component(source, part), precision);
        if (!result[part]) { numf_clear(result, 2); return false; }
    }
    return true;
}

/* Reduced exponential/circular work at >=96 bits has far less than half-relative error here.
 * The exponential's exponent alone therefore supplies a conservative derivative floor. */
static bool slope_parts(const numf_t *const point[2], bool complement, size_t precision,
                          numf_t **result, __int128 *floor)
{
    numf_t *opposite = complement ? numf_scaled(point[0], 0, true, precision) : NULL;
    numf_t *exponential = !complement || opposite ?
        numf_eval_work(NUMF_EXP, complement ? opposite : point[0], precision) : NULL;
    numf_t *circular[2] = {0}, *numerator[2] = {0};
    bool ok = exponential && numf_sincos_work(point[1], precision, circular + 1, circular);
    for (unsigned part = 0; ok && part < 2; ++part) {
        numerator[part] = numf_binary(exponential, circular[part], NUMF_MULTIPLY, precision);
        /* -exp(-x-i*y) has a negative cosine and positive sine coordinate. */
        if (numerator[part] && complement && !part)
            numerator[part] = numf_scaled_take(numerator[part], 0, true);
        ok = numerator[part] != NULL;
    }
    if (ok) ok = numc_quotient_work_parts((const numf_t *const *)numerator, point, precision, result);
    if (ok && floor)
        *floor = numf_top(exponential) - maximum(numf_top(point[0]), numf_top(point[1])) - 3;
    numf_free(opposite); numf_free(exponential);
    numf_clear(circular, 2); numf_clear(numerator, 2);
    return ok;
}

static bool exponential_parts(const numf_t *const point[2], size_t precision, numf_t **result)
{
    numf_t *exponential = numf_eval_work(NUMF_EXP, point[0], precision), *circular[2] = {0};
    bool ok = exponential && numf_sincos_work(point[1], precision, circular + 1, circular);
    for (unsigned part = 0; ok && part < 2; ++part) {
        result[part] = numf_binary(exponential, circular[part], NUMF_MULTIPLY, precision);
        ok = result[part] != NULL;
    }
    numf_free(exponential); numf_clear(circular, 2);
    if (!ok) numf_clear(result, 2);
    return ok;
}

/* A 64-bit certified seed differs from its true centre by less than2^-58 of the chosen radius.
 * The rounded comparison below has large mathematical slack: the admitted target displacement
 * is below5/16 of the central derivative times radius, whereas the image contains at least
 * half that product. Every point on the vertical target segment therefore has the same germ.
 * Return the positive initial guard budget on success, or zero when the seed cannot be established. */
static size_t branch_seed(inverse_request_t *request)
{
    numf_t *target[2] = {0}, *axis[2] = {0}, *derivative[2] = {0};
    numf_t *radius = NULL, *limit = NULL, *magnitude = NULL, *prediction = NULL;
    size_t initial = 0;
    if (!capture(request->source, 128, target)) goto finish;
    for (unsigned part = 0; part < 2; ++part)
        if (numf_classification(target[part]) != NUMF_CLASS_FINITE) { errno = EDOM; goto finish; }
    if (numf_is_zero(target[1])) { errno = EDOM; goto finish; }
    request->centre = numf_expint_inverse(numc_component(request->source, NUMC_REAL), request->family == 1, 64);
    if (!request->centre) goto finish;
    __int128 top = numf_top(request->centre), radius_top = top - 5;
    if (top > 8 || radius_top < INT64_MIN + 16) { errno = ERANGE; goto finish; }
    if (radius_top > -4) radius_top = -4;
    request->radius = (int64_t)radius_top;
    radius = numf_from_words((const uint64_t[]){1}, 1, request->radius, false, 128);
    axis[0] = numf_with_precision(request->centre, 128); axis[1] = numf_small(0, 128);
    __int128 floor;
    if (!radius || !axis[0] || !axis[1] ||
        !slope_parts((const numf_t *const *)axis, request->family == 1, 128, derivative, &floor)) goto finish;
    limit = numf_binary(derivative[0], radius, NUMF_MULTIPLY, 128);
    if (limit) limit = numf_scaled_take(limit, -2, numf_signbit(limit));
    magnitude = numf_scaled(target[1], 0, numf_signbit(target[1]), 128);
    if (!limit || !magnitude) goto finish;
    request->extended_domain = numf_order(magnitude, limit) > 0;
    prediction = numf_binary(target[1], derivative[0], NUMF_DIVIDE, 128);
    if (!prediction) goto finish;
    request->target_radius = floor + request->radius - 2;
    request->transverse = numf_top(target[1]);
    request->displacement = numf_top(prediction);
    __int128 transverse = numf_top(target[1]), real_top = numf_top(target[0]);
    size_t extra = 96;
    if (transverse < 0 && transverse > -32000) extra += (size_t)-transverse;
    if (real_top > 0 && real_top < 32) extra += (size_t)real_top;
    if (top >= 3) extra += (size_t)1 << ((unsigned)top + 2);
    initial = extra;
finish:
    clear_pairs(target, 1); clear_pairs(axis, 1); clear_pairs(derivative, 1);
    numf_free(radius); numf_free(limit); numf_free(magnitude); numf_free(prediction);
    return initial;
}

/* Ei has positive derivative real part on x>0, |y|<1. For E1, -E1' has positive real
 * part on the convex subdomain x*(1-y*y)>y*y: cos(y)>=1-y*y and |sin(y)|<=|y| prove it.
 * The positive-real inverse germ therefore has at most one root in either convex domain.
 * A conservative dyadic distance also certifies that the eventual residual ball stays inside. */
static int analytic_domain(const inverse_request_t *request, const numf_t *const point[2],
                            size_t precision, __int128 *distance)
{
    if (numf_classification(point[0]) != NUMF_CLASS_FINITE ||
        numf_classification(point[1]) != NUMF_CLASS_FINITE ||
        numf_signbit(point[0]) || numf_is_zero(point[0]))
        return 0;
    numf_t *one = numf_small(1, precision);
    numf_t *imaginary = numf_scaled(point[1], 0, numf_signbit(point[1]), precision);
    numf_t *gap = one && imaginary ? numf_binary(one, imaginary, NUMF_SUBTRACT, precision) : NULL;
    int status = -1;
    if (!one || !imaginary || !gap)
        goto finish;
    if (numf_order(imaginary, one) >= 0) {
        status = 0;
        goto finish;
    }
    __int128 margin = numf_top(point[0]) - 4, transverse = numf_top(gap) - 4;
    if (transverse < margin) margin = transverse;
    if (margin > -8) margin = -8;
    if (request->family == 1) {
        numf_t *square = numf_binary(imaginary, imaginary, NUMF_MULTIPLY, precision);
        numf_t *complement = square ? numf_binary(one, square, NUMF_SUBTRACT, precision) : NULL;
        numf_t *product = complement ? numf_binary(point[0], complement, NUMF_MULTIPLY, precision) : NULL;
        numf_t *interior = product ? numf_binary(product, square, NUMF_SUBTRACT, precision) : NULL;
        if (interior) {
            __int128 scale = maximum(numf_top(point[0]), numf_top(square));
            /* Four rounded operations err by less than16u*max(x,y*y). This large separation
             * proves positivity before a radius bound uses |grad h|<8*(1+x) on the ball. */
            status = !numf_signbit(interior) && !numf_is_zero(interior) &&
                     numf_top(interior) > scale - precision + 12;
            __int128 curved = numf_top(interior) - maximum(numf_top(point[0]), 0) - 10;
            if (curved < margin) margin = curved;
        }
        numf_free(square); numf_free(complement); numf_free(product); numf_free(interior);
        if (status <= 0) goto finish;
    }
    if (distance) *distance = margin;
    status = 1;
finish:
    numf_free(one); numf_free(imaginary); numf_free(gap);
    return status;
}

/* Keep trials in their established local germ or in a proved convex univalence domain. */
static int inside(const inverse_request_t *request, const numf_t *const point[2], size_t precision)
{
    if (request->extended_domain)
        return analytic_domain(request, point, precision, NULL);
    numf_t *difference = numf_binary(point[0], request->centre, NUMF_SUBTRACT, precision);
    numf_t *imaginary = numf_scaled(point[1], 0, numf_signbit(point[1]), precision);
    if (difference) difference = numf_scaled_take(difference, 0, numf_signbit(difference));
    numf_t *sum = difference && imaginary ? numf_binary(difference, imaginary, NUMF_ADD, precision) : NULL;
    numf_t *bound = numf_from_words((const uint64_t[]){3}, 1, request->radius - 2, false, precision);
    int status = sum && bound ? numf_order(sum, bound) < 0 : -1;
    numf_free(difference); numf_free(imaginary); numf_free(sum); numf_free(bound);
    return status;
}

/* A residual ball of radius8*residual/derivative is a contraction when its curvature product
 * is below1/8. The derivative floor is independent of the numerically computed Newton quotient. */
static int root_radius(const inverse_request_t *request, const numf_t *const point[2],
                         const numf_t *const target[2], const numf_t *const value[2],
                         const numf_t *const residual[2], const __int128 errors[2],
                         __int128 derivative_floor, size_t precision, __int128 *radius)
{
    int admitted = inside(request, point, precision);
    if (admitted <= 0) return admitted;
    __int128 error = INT64_MIN;
    for (unsigned part = 0; part < 2; ++part) {
        error = maximum(error, numf_top(residual[part]));
        error = maximum(error, errors[part]);
        error = maximum(error, numf_top(target[part]) - precision + 2);
        error = maximum(error, maximum(numf_top(value[part]), numf_top(target[part])) - precision + 3);
    }
    error += 3;
    __int128 root = error - derivative_floor + 3, real_top = numf_top(point[0]);
    __int128 curvature = maximum(4, 5 - real_top);
    if (root > request->radius - 5 || root > real_top - 5 || root + curvature > -3) return 0;
    if (request->extended_domain) {
        __int128 distance;
        int domain = analytic_domain(request, point, precision, &distance);
        if (domain <= 0 || root >= distance) return domain < 0 ? -1 : 0;
    }
    *radius = root;
    return 1;
}

static int rounded(const inverse_request_t *request, const numf_t *const point[2], const __int128 radius[2],
                      size_t precision, numc_t **result)
{
    numf_t *composed[2] = {0}, *final[2] = {0};
    const numf_t *const *values = point;
    __int128 error[2] = {radius[0], radius[1]};
    if (request->family == 2) {
        if (!exponential_parts(point, precision, composed)) return -1;
        values = (const numf_t *const *)composed;
        /* |Im(point)|<1 keeps |sin(y)|>=|y|/2 and cos(y)>1/2. Separate relative work radii avoid
         * replacing a tiny imaginary result with the real component's much larger ulp.
         * For |Re(point)|<257 the reduced kernels, source-exponent propagation and q-dependent
         * accumulation fit below2^48 work ulps; four more bits propagate the root ball. */
        __int128 phase = numf_top(point[1]);
        const __int128 propagated[] = {maximum(radius[0], radius[1] + phase),
                                       maximum(radius[1], radius[0] + phase)};
        for (unsigned part = 0; part < 2; ++part)
            error[part] = maximum(numf_top(composed[part]) - precision + 48,
                                   numf_top(composed[0]) + propagated[part] + 4);
    }
    int status = 1;
    for (unsigned part = 0; status > 0 && part < 2; ++part)
        status = numf_round_absolute(values[part], error[part], request->precision, final + part);
    if (status > 0) {
        *result = numc_capture_floats(final[0], final[1]);
        status = *result ? 1 : -1;
    }
    numf_clear(composed, 2); numf_clear(final, 2);
    return status;
}

/* Real Taylor coefficients give separate even/odd remainders on the vertical target line.
 * The inverse is analytic in |delta target|<B and stays within radius R of its real germ, so
 * Cauchy's estimate bounds the discarded even tail by2*R*(|b|/B)^4 and the odd tail by
 * 2*R*(|b|/B)^5. These explicit bounds decide admission; no small value is replaced by zero. */
static int transverse_taylor(const inverse_request_t *request, numc_t **result)
{
    __int128 ratio = request->transverse - request->target_radius;
    if (ratio > -8) return 0;
    const __int128 tails[] = {request->radius + 4 * ratio + 1, request->radius + 5 * ratio + 1};
    if (tails[0] >= numf_top(request->centre) - request->precision - 16 ||
        tails[1] >= request->displacement - request->precision - 16) return 0;
    enum {A, B, ARGUMENT, EXPONENTIAL, INVERSE_SLOPE, DELTA, INVERSE, SQUARE, CUBE,
          QUADRATIC, REAL_TERM, INVERSE_SQUARE, FOUR_INVERSE, CUBIC, IMAGINARY_TERM, REAL, IMAGINARY, ONE, COUNT};
    for (size_t extra = 96; extra <= 16384 && request->precision <= 65504 - extra; extra *= 2) {
        size_t precision = request->precision + extra + 32;
        numf_t *v[COUNT] = {0};
        int status = -1;
        bool complement = request->family == 1;
        v[A] = numf_expint_inverse(numc_component(request->source, NUMC_REAL), complement, precision);
        v[B] = v[A] ? numr_float_copy(numc_component(request->source, NUMC_IMAGINARY), precision) : NULL;
        v[ONE] = v[B] ? numf_small(1, precision) : NULL;
        v[ARGUMENT] = v[ONE] ? numf_scaled(v[A], 0, !complement, precision) : NULL;
        v[EXPONENTIAL] = v[ARGUMENT] ? numf_eval_work(NUMF_EXP, v[ARGUMENT], precision) : NULL;
        v[INVERSE_SLOPE] = v[EXPONENTIAL] ? numf_binary(v[A], v[EXPONENTIAL], NUMF_MULTIPLY, precision) : NULL;
        if (v[INVERSE_SLOPE] && complement)
            v[INVERSE_SLOPE] = numf_scaled_take(v[INVERSE_SLOPE], 0, true);
        v[DELTA] = v[INVERSE_SLOPE] ? numf_binary(v[B], v[INVERSE_SLOPE], NUMF_MULTIPLY, precision) : NULL;
        v[INVERSE] = v[DELTA] ? numf_binary(v[ONE], v[A], NUMF_DIVIDE, precision) : NULL;
        v[SQUARE] = v[INVERSE] ? numf_binary(v[DELTA], v[DELTA], NUMF_MULTIPLY, precision) : NULL;
        v[CUBE] = v[SQUARE] ? numf_binary(v[SQUARE], v[DELTA], NUMF_MULTIPLY, precision) : NULL;
        v[QUADRATIC] = v[CUBE] ? numf_binary(v[INVERSE], v[ONE],
                                                    complement ? NUMF_ADD : NUMF_SUBTRACT, precision) : NULL;
        v[REAL_TERM] = v[QUADRATIC] ? numf_binary(v[QUADRATIC], v[SQUARE], NUMF_MULTIPLY, precision) : NULL;
        if (v[REAL_TERM]) v[REAL_TERM] = numf_scaled_take(v[REAL_TERM], -1, false);
        v[INVERSE_SQUARE] = v[REAL_TERM] ? numf_binary(v[INVERSE], v[INVERSE], NUMF_MULTIPLY, precision) : NULL;
        v[FOUR_INVERSE] = v[INVERSE_SQUARE] ? numf_scaled(v[INVERSE], 2, false, precision) : NULL;
        v[CUBIC] = v[FOUR_INVERSE] ? numf_binary(v[INVERSE_SQUARE], v[FOUR_INVERSE],
                                                    complement ? NUMF_ADD : NUMF_SUBTRACT, precision) : NULL;
        if (v[CUBIC] && !numf_replace(v + CUBIC, numf_with_long(v[CUBIC], 2, NUMF_ADD, precision))) {
            numf_clear(v, COUNT);
            return -1;
        }
        v[IMAGINARY_TERM] = v[CUBIC] ? numf_binary(v[CUBIC], v[CUBE], NUMF_MULTIPLY, precision) : NULL;
        if (v[IMAGINARY_TERM] && !numf_replace(v + IMAGINARY_TERM,
            numf_with_long(v[IMAGINARY_TERM], 6, NUMF_DIVIDE, precision))) {
            numf_clear(v, COUNT);
            return -1;
        }
        v[REAL] = v[IMAGINARY_TERM] ? numf_binary(v[A], v[REAL_TERM], NUMF_SUBTRACT, precision) : NULL;
        v[IMAGINARY] = v[REAL] ? numf_binary(v[DELTA], v[IMAGINARY_TERM], NUMF_SUBTRACT, precision) : NULL;
        if (v[IMAGINARY]) {
            /* Normalising by delta avoids enormous exp(3*a) coefficients. Uncancelled polynomial
             * magnitudes bound coefficient cancellation; elementary work and fewer than32 rounded
             * operations, including the real-germ/source errors, fit below2^64 working ulps. */
            __int128 reciprocal = numf_top(v[INVERSE]);
            __int128 quadratic = numf_top(v[SQUARE]) + maximum(reciprocal, 0) + 2;
            __int128 cubic = numf_top(v[CUBE]) + maximum(maximum(2 * reciprocal, reciprocal), 0) + 6;
            __int128 error[] = {maximum(numf_top(v[A]), quadratic) - precision + 64,
                                 maximum(numf_top(v[DELTA]), cubic) - precision + 64};
            error[0] = maximum(error[0], tails[0]) + 2;
            error[1] = maximum(error[1], tails[1]) + 2;
            const numf_t *point[] = {v[REAL], v[IMAGINARY]};
            status = rounded(request, point, error, precision, result);
        }
        numf_clear(v, COUNT);
        if (status) return status;
    }
    errno = ERANGE;
    return -1;
}

static int solve(const inverse_request_t *request, size_t working, numc_t **result)
{
    size_t precision = working + 32;
    numf_t *target[2] = {0}, *point[2] = {0}, *axis_slope[2] = {0};
    int status = -1;
    if (!capture(request->source, precision, target)) goto finish;
    point[0] = numf_with_precision(request->centre, precision); point[1] = numf_small(0, precision);
    if (!point[0] || !point[1] ||
        !slope_parts((const numf_t *const *)point, request->family == 1, precision, axis_slope, NULL)) goto finish;
    numf_free(point[1]);
    point[1] = numf_binary(target[1], axis_slope[0], NUMF_DIVIDE, precision);
    if (!point[1]) goto finish;
    if (request->extended_domain) {
        bool admitted = false;
        for (unsigned damping = 0; damping < 64; ++damping) {
            int domain = inside(request, (const numf_t *const *)point, precision);
            if (domain < 0) goto finish;
            if (domain) { admitted = true; break; }
            point[1] = numf_scaled_take(point[1], -1, false);
            if (!point[1]) goto finish;
        }
        if (!admitted) { status = 0; goto finish; }
    }
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        numf_t *value[2] = {0}, *residual[2] = {0}, *derivative[2] = {0}, *correction[2] = {0}, *next[2] = {0};
        __int128 errors[2], floor;
        static int (*const forwards[])(const numf_t *, const numf_t *, size_t, numf_t **, __int128 *) = {
            numc_expint_work_parts, numc_expint_e1_work_parts
        };
        int evaluated = forwards[request->family == 1](point[0], point[1], working, value, errors);
        if (evaluated <= 0) { if (!evaluated) errno = ERANGE; clear_pairs(value, 1); goto finish; }
        for (unsigned part = 0; part < 2; ++part)
            residual[part] = numf_binary(value[part], target[part], NUMF_SUBTRACT, precision);
        bool ok = residual[0] && residual[1] &&
            slope_parts((const numf_t *const *)point, request->family == 1, precision, derivative, &floor);
        __int128 radius;
        int enclosed = ok ? root_radius(request, (const numf_t *const *)point, (const numf_t *const *)target,
            (const numf_t *const *)value, (const numf_t *const *)residual, errors, floor, precision, &radius) : -1;
        const __int128 radii[] = {enclosed > 0 ? radius : 0, enclosed > 0 ? radius : 0};
        int accepted = enclosed > 0 ? rounded(request, (const numf_t *const *)point, radii, precision, result) : enclosed;
        if (accepted) {
            clear_pairs(value, 1); clear_pairs(residual, 1); clear_pairs(derivative, 1);
            status = accepted;
            goto finish;
        }
        ok = numc_quotient_work_parts((const numf_t *const *)residual, (const numf_t *const *)derivative,
                                       precision, correction);
        bool moved = false, stable = false;
        for (unsigned damping = 0; ok && damping < 16; ++damping) {
            for (unsigned part = 0; part < 2; ++part)
                next[part] = numf_binary(point[part], correction[part], NUMF_SUBTRACT, precision);
            int within = next[0] && next[1] ? inside(request, (const numf_t *const *)next, precision) : -1;
            if (within < 0) { ok = false; break; }
            if (within) {
                stable = numf_same_rounding(point[0], next[0]) && numf_same_rounding(point[1], next[1]);
                numf_clear(point, 2); point[0] = next[0]; point[1] = next[1]; next[0] = next[1] = NULL;
                moved = true;
                break;
            }
            numf_clear(next, 2);
            for (unsigned part = 0; part < 2; ++part)
                correction[part] = numf_scaled_take(correction[part], -1, false);
            ok = correction[0] && correction[1];
        }
        clear_pairs(value, 1); clear_pairs(residual, 1); clear_pairs(derivative, 1);
        clear_pairs(correction, 1); clear_pairs(next, 1);
        if (!ok) goto finish;
        if (!moved || stable) { status = 0; goto finish; }
    }
    status = 0;
finish:
    numf_clear(target, 2); numf_clear(point, 2); numf_clear(axis_slope, 2);
    return status;
}

static void *evaluate(void *context)
{
    inverse_request_t *request = context;
    numc_t *result = NULL;
    size_t initial = branch_seed(request);
    if (!initial) goto finish;
    int transverse = request->extended_domain ? 0 : transverse_taylor(request, &result);
    if (transverse) goto finish;
    for (size_t extra = initial; extra <= 32768; extra *= 2) {
        if (request->precision > 65504 - extra) { errno = ERANGE; goto finish; }
        int status = solve(request, request->precision + extra, &result);
        if (status) goto finish;
    }
    errno = ERANGE;
finish:
    numf_free(request->centre);
    return result;
}

/* The ordinary facade handles exact real axes before selecting this non-real local continuation. */
numc_t *numc_expint_inverse(const numc_t *source, unsigned family, size_t precision)
{
    if (!source || family > 2 || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    if (numc_is_real(source)) { errno = EDOM; return NULL; }
    inverse_request_t request = {.source = source, .family = family, .precision = precision};
    return numf_workspace_run(evaluate, &request);
}
