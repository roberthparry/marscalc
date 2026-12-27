/**
 * @file number_polylog.c
 * @brief Native order-one polylogarithm, its inverse and principal dilogarithm dispatch.
 *
 * Li1(z)=-log1p(-z) and its inverse -expm1(-z) share the established cancellation-safe kernels.
 * Named components regenerate before guarded evaluation; ordinary sources preserve all captured bits.
 * The inverse retains the open principal strip. No reference engine or host transcendental is used.
 * Dilogarithm real projections share original-source cut classification. A separately enclosed
 * pi*log(x) term completes the real cut, while explicit Cartesian zero signs choose its bank.
 * Bounded non-real continuation retains independent component enclosures and real-only storage.
 * The selected inverse preserves original real targets and real-axis Cartesian zero signs;
 * Numf encloses the finite real branch and Numc encloses a local non-real germ near zero.
 * Wider inverse continuation remains pending.
 */
#include <errno.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INVERSE_INTERNAL_ACCESS
#include "number_inverse.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS
#include "number_polylog.h"

typedef struct {
    number_t source;
    number_t (*operation)(number_t);
} polylog_request_t;

static number_t signed_composition(number_t source, number_t (*operation)(number_t))
{
    number_t negative = num_neg(source);
    number_t work = num_is_valid(negative) ? operation(negative) : (number_t){0};
    num_destroy(&negative);
    const number_backend_t *backend = num_backend_of(&work);
    if (backend && !num_is_immortal(work)) {
        if (backend->kind == NUMBER_FLOAT && !backend->inline_payload) {
            numf_scaled_take(num_payload(&work), 0, true);
            return work;
        }
        if (backend->kind == NUMBER_COMPLEX) {
            work = num_scope_detach(work);
            return num_complex_publish(numc_negate_owned(num_payload(&work)));
        }
    }
    number_t result = backend ? num_neg(work) : (number_t){0};
    num_destroy(&work);
    return result;
}

static number_t named_work(const void *context, size_t precision)
{
    const polylog_request_t *request = context;
    number_t source = num_const_prec(request->source, precision);
    number_t result = num_is_valid(source) ? signed_composition(source, request->operation) : (number_t){0};
    num_destroy(&source);
    return result;
}

static number_t polylog_composition(number_t source, number_t (*operation)(number_t))
{
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    bool named = backend->kind == NUMBER_FLOAT && numf_is_named(num_payload(&source));
    if (backend->kind == NUMBER_COMPLEX) {
        const numc_t *value = num_payload(&source);
        named = numr_is_named(numc_component(value, NUMC_REAL)) ||
                numr_is_named(numc_component(value, NUMC_IMAGINARY));
    }
    if (!named)
        return signed_composition(source, operation);
    polylog_request_t request = {source, operation};
    return num_refine_math(&request, num_get_effective_prec_bits(source), named_work);
}

/* Near pi, a conservative interval must separate the captured ordinate before choosing the strip. */
static bool inverse_strip(number_t source)
{
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend) {
        errno = EINVAL;
        return false;
    }
    if (backend->kind != NUMBER_COMPLEX)
        return true;
    const numr_t *coordinate = numc_component(num_payload(&source), NUMC_IMAGINARY);
    if (numr_is_zero(coordinate))
        return true;
    if (numr_kind(coordinate) == NUMR_FLOAT && !numr_is_named(coordinate)) {
        numf_t *owned = NULL;
        const numf_t *input = numr_float_operand(coordinate, 1, &owned);
        if (!input)
            return false;
        __int128 top = numf_top(input);
        bool below_three = top <= 1;
        if (top == 2) {
            numf_view_t view;
            if (!numf_borrow(input, &view)) {
                numf_free(owned);
                return false;
            }
            unsigned shift = (unsigned)__builtin_clzll(view.words[view.count - 1]);
            uint64_t leading = view.words[view.count - 1] << shift;
            if (shift && view.count > 1)
                leading |= view.words[view.count - 2] >> (64 - shift);
            below_three = leading < (UINT64_C(3) << 62);
        }
        numf_free(owned);
        if (below_three)
            return true;
        if (top > 2) {
            errno = EDOM;
            return false;
        }
    }
    if (numr_is_named(coordinate)) {
        number_t imaginary = num_imag_part(source);
        if (!num_is_valid(imaginary))
            return false;
        bool boundary = num_is_immortal(imaginary) && imaginary.storage[0] == NUM_PI.storage[0];
        num_destroy(&imaginary);
        if (boundary) {
            errno = EDOM;
            return false;
        }
    }
    size_t precision = num_get_effective_prec_bits(source);
    if (precision < 64)
        precision = 64;
    for (;;) {
        if (precision > SIZE_MAX - 64 || !num_precision_valid(precision + 64)) {
            errno = EOVERFLOW;
            break;
        }
        precision += 64;
        numf_t *owned = NULL;
        const numf_t *input = numr_float_operand(coordinate, precision, &owned);
        const numf_t *pi = input ? numf_constant_borrow(NUMF_CONST_PI, precision) : NULL;
        bool negative = numr_signbit(coordinate);
        numf_t *absolute = input && negative ? numf_scaled(input, 0, true, precision) : NULL;
        numf_t *difference = pi && (!negative || absolute) ?
            numf_binary(pi, absolute ? absolute : input, NUMF_SUBTRACT, precision) : NULL;
        numf_free(absolute);
        numf_free(owned);
        if (!difference)
            break;
        /* Both inputs are near pi if cancellation matters. Pi and source capture contribute fewer
         * than four working ulps, and final subtraction adds at most one. The 256-ulp margin is wider. */
        __int128 top = numf_top(difference);
        numf_view_t delta;
        bool captured = numf_borrow(difference, &delta);
        int sign = captured && delta.count ? delta.negative ? -1 : 1 : 0;
        numf_free(difference);
        if (!captured)
            break;
        if (sign && top > 10 - (__int128)precision) {
            if (sign < 0)
                errno = EDOM;
            return sign > 0;
        }
    }
    return false;
}

/* Reuse the cancellation-safe logarithm without rounding 1-z before its argument is captured. */
number_t num_polylog1(const number_t number)
{
    return polylog_composition(number, num_log1p);
}

/* The principal inverse is single-valued on the open imaginary strip, including every real input. */
number_t num_polylog1inv(const number_t number)
{
    return inverse_strip(number) ? polylog_composition(number, num_expm1) : (number_t){0};
}

static number_t dilog_real(const numr_t *source, const numr_t *imaginary, size_t precision)
{
    bool cut = false;
    numf_t *real = numf_dilog_real_with_cut(source, precision, &cut);
    if (!real)
        return (number_t){0};
    if (!cut && !imaginary)
        return num_float_publish(real);
    numc_t *result = NULL;
    if (cut)
        result = numc_dilog_cut(source, real, !imaginary || numr_signbit(imaginary), precision);
    else {
        numf_t *zero = numf_from_words(NULL, 0, 0, numr_signbit(imaginary), precision);
        result = zero ? numc_capture_floats(real, zero) : NULL;
        numf_free(zero);
    }
    numf_free(real);
    return num_complex_publish(result);
}

/* Keep original scalar/Cartesian coordinates until enclosed principal dilogarithm rounding. */
number_t num_dilog_precision(number_t source, size_t precision)
{
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend || !num_precision_valid(precision)) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (backend->kind == NUMBER_FLOAT && precision == numf_precision(num_payload(&source)) &&
        numf_dilog_preserves_source(num_payload(&source)))
        return num_clone(source);
    if (backend->kind == NUMBER_COMPLEX) {
        const numc_t *value = num_payload(&source);
        if (!numc_is_real(value))
            return num_complex_publish(numc_dilog(value, precision));
        return dilog_real(numc_component(value, NUMC_REAL), numc_component(value, NUMC_IMAGINARY), precision);
    }
    numr_t real = num_real_borrow(source);
    return dilog_real(&real, NULL, precision);
}

/* Preserve the established public result budget while sharing explicit-budget composition work. */
number_t num_dilog(const number_t source)
{
    return num_dilog_precision(source, num_get_effective_prec_bits(source));
}

/* Select the real branch or certified local complex germ while retaining original coordinates. */
number_t num_diloginv(const number_t source)
{
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t precision = num_get_effective_prec_bits(source);
    if (backend->kind != NUMBER_COMPLEX) {
        numr_t real = num_real_borrow(source);
        return num_float_publish(numf_dilog_inverse(&real, precision));
    }
    const numc_t *value = num_payload(&source);
    const numr_t *imaginary = numc_component(value, NUMC_IMAGINARY);
    if (!numr_is_zero(imaginary)) {
        numc_t *root = numc_dilog_inverse(value, precision);
        if (root || (errno != EDOM && errno != ERANGE)) return num_complex_publish(root);
        return number_inverse_continued(source, NUM_ONE, NUMBER_INVERSE_DILOG, precision);
    }
    numf_t *root = numf_dilog_inverse(numc_component(value, NUMC_REAL), precision);
    numf_t *zero = root ? numf_scaled_take(numf_small(0, precision), 0, numr_signbit(imaginary)) : NULL;
    numc_t *result = zero ? numc_capture_floats(root, zero) : NULL;
    numf_free(root);
    numf_free(zero);
    return num_complex_publish(result);
}
