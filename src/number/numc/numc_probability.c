/**
 * @file numc_probability.c
 * @brief Fused native Gaussian Cartesian work over independent original real components.
 *
 * Gaussian quadratics, logarithms and principal roots share ordinary finite and complex work kernels
 * without publishing intermediate Number handles. Exact and named inputs are recaptured for each
 * guarded pass; signed zero is retained on inverse branch cuts. Only the final two finite values are
 * captured into the ordinary numr-based complex owner. Quadratics, bounded densities and separated inverse
 * roots retain explicit error enclosures. Other compositions use successive rounded agreement,
 * an experimental accuracy policy rather than a universal correct-rounding certificate.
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
    const numr_t *real;
    const numr_t *imaginary;
    size_t precision;
    unsigned operation;
} normal_work_t;

/* The analytic quadratic avoids a general complex product and preserves the imaginary zero sign. */
static bool forward_parts(const numf_t *real, const numf_t *imaginary, unsigned operation,
                            size_t working, numf_t **r, numf_t **i)
{
    numf_t *values[5] = {numf_binary(imaginary, real, NUMF_ADD, working),
                         numf_binary(imaginary, real, NUMF_SUBTRACT, working)};
    const numf_t *constant = numf_constant_borrow(NUMF_CONST_LOG_SQRT_2PI, working);
    bool ok = false;
    if (!values[0] || !values[1] || !constant)
        goto finish;
    values[2] = numf_binary(values[1], values[0], NUMF_MULTIPLY, working);
    values[2] = numf_scaled_take(values[2], -1, false);
    values[3] = values[2] ? numf_binary(values[2], constant, NUMF_SUBTRACT, working) : NULL;
    values[4] = numf_binary(real, imaginary, NUMF_MULTIPLY, working);
    values[4] = numf_scaled_take(values[4], 0, true);
    if (!values[3] || !values[4])
        goto finish;
    if (!operation)
        ok = numc_elementary_work_parts(values[3], values[4], NUMF_EXP, working, r, i);
    else {
        *r = values[3];
        *i = values[4];
        values[3] = values[4] = NULL;
        ok = true;
    }
finish:
    numf_clear(values, 5);
    return ok;
}

/* Negating the logarithm's signed imaginary zero keeps the principal root on the same cut side. */
static bool inverse_parts(const numf_t *real, const numf_t *imaginary, unsigned operation,
                            size_t working, numf_t **r, numf_t **i, unsigned *root_radius)
{
    numf_t *values[4] = {0};
    const numf_t *constant = numf_constant_borrow(NUMF_CONST_LN_2PI, working);
    bool ok = false;
    if (!constant)
        return false;
    __int128 original_real = numf_top(real), original_imaginary = numf_top(imaginary);
    bool bounded_log = operation == 2 && original_real >= -5 && original_real <= 3 &&
                       original_imaginary >= -5 && original_imaginary <= 3;
    if (operation == 2) {
        if (!numc_elementary_work_parts(real, imaginary, NUMF_LOG, working, values, values + 1))
            goto finish;
        real = values[0];
        imaginary = values[1];
    }
    numf_view_t a, b, fixed;
    if (!numf_borrow(real, &a) || !numf_borrow(imaginary, &b) || !numf_borrow(constant, &fixed))
        goto finish;
    if (a.scale == INT64_MAX || b.scale == INT64_MAX) {
        errno = EOVERFLOW;
        goto finish;
    }
    ++a.scale;
    ++b.scale;
    a.negative = !a.negative;
    b.negative = !b.negative;
    values[2] = numf_binary_views(&a, &fixed, NUMF_SUBTRACT, working);
    values[3] = numf_from_words(b.words, b.count, b.scale, b.negative, working);
    if (values[2] && values[3]) {
        ok = numc_elementary_work_parts(values[2], values[3], NUMF_MATH_SQRT, working, r, i);
        /* With original coordinates below8, the affine capture error is below1024*u
         * absolutely. Requiring both radicand coordinates >=2^-9 converts it to below
         * 2^19*u relatively. The stable root's positive sum and division contribute <32*u;
         * 2^28*u therefore encloses both components without a cancellation or axis exception. */
        if (ok && ((operation == 3 && original_real <= 4 && original_imaginary <= 4) || bounded_log)) {
            __int128 a_top = numf_top(values[2]), b_top = numf_top(values[3]);
            if (a_top >= -8 && a_top <= 6 && b_top >= -8 && b_top <= 6) {
                /* For bounded_log, both source magnitudes are in [1/64,8), so its norm
                 * stays away from zero. Positive squared sums, log1p near the unit circle,
                 * and anchored atan2 bound log-coordinate error by 2^22*w*u absolutely.
                 * The affine radicand is within 2^24*w*u; its separated coordinates turn
                 * this into at most 2^34*w*u relative error. The root's positive sum and
                 * division are stable componentwise, fitting the conservative 2^44*w*u
                 * radius. Axes and unresolved radicand coordinates keep the wider fallback. */
                *root_radius = bounded_log ? 44 + 64u - (unsigned)__builtin_clzll(working) : 28;
            }
        }
    }
finish:
    numf_clear(values, 4);
    return ok;
}

/* Input capture, the factored square difference and normaliser subtraction fit inside1024 working ulps
 * measured before cancellation. The imaginary product has no cancellation and a smaller
 * relative radius. Structural zero factors remain exact, including their signed zero. */
static int round_log_parts(const numf_t *real, const numf_t *imaginary, numf_t *const values[2],
                            size_t precision, numf_t **rounded)
{
    __int128 a = numf_top(real), b = numf_top(imaginary), top = numf_top(values[0]);
    __int128 peak = 2 * (a > b ? a : b);
    if (peak < 0)
        peak = 0;
    __int128 radius = peak + 10 - top;
    if (top == INT64_MIN || radius < 0 || radius > UINT_MAX)
        return 0;
    int r = numf_round_relative(values[0], (unsigned)radius, precision, rounded), i = r;
    if (r > 0) {
        if (a == INT64_MIN || b == INT64_MIN) {
            rounded[1] = numf_with_precision(values[1], precision);
            i = rounded[1] ? 1 : -1;
        } else {
            i = numf_round_relative(values[1], 8, precision, rounded + 1);
        }
    }
    if (r > 0 && i > 0)
        return 1;
    numf_clear(rounded, 2);
    return r < 0 || i < 0 ? -1 : 0;
}

/* Both coordinates must independently prove their requested rounding; partial owners never escape. */
static int round_pair_relative(numf_t *const values[2], unsigned radius, size_t precision, numf_t **rounded)
{
    int real = numf_round_relative(values[0], radius, precision, rounded);
    int imaginary = real > 0 ? numf_round_relative(values[1], radius, precision, rounded + 1) : real;
    if (real > 0 && imaginary > 0)
        return 1;
    numf_clear(rounded, 2);
    return real < 0 || imaginary < 0 ? -1 : 0;
}

/* On |a|,|b|<8, source capture and the factored quadratic have absolute error below 2^(16-w).
 * The exponential has |Re argument|<33; its reduced 128*w-ulp seed, at most six squarings
 * or guarded binary reconstruction stay below 2^26*w relative ulps. For |Im argument|<64,
 * the circular seed and guarded doubling/reduction satisfy the same absolute budget. Thus the
 * Cartesian errors are below 2^28*w*u times exp(Re argument), including the final products.
 * If component tops differ by at most eight, both circular factors exceed 2^-10. Converting to
 * relative error and allowing source uncertainty therefore fits the conservative 2^44*w*u radius.
 * Axes, near-zero circular factors and wider sources decline. Equal rounding of exact error
 * endpoints remains mandatory; no small component is replaced by zero. */
static int round_density_parts(const numf_t *real, const numf_t *imaginary, numf_t *const values[2],
                                size_t working, size_t precision, numf_t **rounded)
{
    if (precision > 8100 || numf_top(real) > 3 || numf_top(imaginary) > 3)
        return 0;
    __int128 a = numf_top(values[0]), b = numf_top(values[1]);
    if (a == INT64_MIN || b == INT64_MIN || a - b > 8 || b - a > 8)
        return 0;
    unsigned radius = 44 + 64u - (unsigned)__builtin_clzll(working);
    return round_pair_relative(values, radius, precision, rounded);
}

static void *normal_workspace(void *context)
{
    const normal_work_t *request = context;
    size_t extra = 64;
    numf_t *previous[2] = {0};
    numc_t *result = NULL;
    if (request->operation == 1 && request->precision <= 106 &&
        numr_kind(request->real) == NUMR_FLOAT && numr_kind(request->imaginary) == NUMR_FLOAT &&
        !numr_is_named(request->real) && !numr_is_named(request->imaginary)) {
        numf_view_t real, imaginary;
        if (!numr_borrow_float(request->real, &real) || !numr_borrow_float(request->imaginary, &imaginary))
            return NULL;
        int status = numf_normal_logpdf_cartesian_short(&real, &imaginary, request->precision,
                                                       previous, previous + 1);
        if (status > 0)
            result = numc_capture_floats(previous[0], previous[1]);
        numf_clear(previous, 2);
        if (status)
            return result;
    }
    for (;;) {
        if (extra > SIZE_MAX - request->precision || !num_precision_valid(request->precision + extra)) {
            errno = EOVERFLOW;
            break;
        }
        size_t working = request->precision + extra;
        numf_t *owned[2] = {0}, *evaluated[2] = {0}, *rounded[2] = {0};
        const numf_t *real = numr_float_operand(request->real, working, owned);
        const numf_t *imaginary = numr_float_operand(request->imaginary, working, owned + 1);
        unsigned root_radius = 0;
        bool ok = real && imaginary && (request->operation < 2 ?
            forward_parts(real, imaginary, request->operation, working, evaluated, evaluated + 1) :
            inverse_parts(real, imaginary, request->operation, working, evaluated, evaluated + 1, &root_radius));
        int certified = ok && request->operation == 1 ?
            round_log_parts(real, imaginary, evaluated, request->precision, rounded) : 0;
        if (ok && !request->operation)
            certified = round_density_parts(real, imaginary, evaluated, working, request->precision, rounded);
        if (ok && root_radius)
            certified = round_pair_relative(evaluated, root_radius, request->precision, rounded);
        numf_clear(owned, 2);
        if (ok && !certified) {
            rounded[0] = numf_with_precision(evaluated[0], request->precision);
            rounded[1] = numf_with_precision(evaluated[1], request->precision);
        }
        numf_clear(evaluated, 2);
        if (certified < 0 || !rounded[0] || !rounded[1]) {
            numf_clear(rounded, 2);
            break;
        }
        bool accepted = certified > 0 || (numf_same_rounding(previous[0], rounded[0]) &&
                                           numf_same_rounding(previous[1], rounded[1]));
        numf_clear(previous, 2);
        if (accepted) {
            result = numc_capture_floats(rounded[0], rounded[1]);
            numf_clear(rounded, 2);
            break;
        }
        previous[0] = rounded[0];
        previous[1] = rounded[1];
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            break;
        }
        extra *= 2;
    }
    numf_clear(previous, 2);
    return result;
}

/* Only the complete final complex owner escapes the finite temporary workspace. */
numc_t *numc_normal(const numr_t *real, const numr_t *imaginary, unsigned operation, size_t precision)
{
    if (numr_kind(real) == NUMR_INVALID || numr_kind(imaginary) == NUMR_INVALID ||
        operation > 3 || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    normal_work_t request = {.real = real, .imaginary = imaginary, .precision = precision, .operation = operation};
    return numf_workspace_run(normal_workspace, &request);
}
