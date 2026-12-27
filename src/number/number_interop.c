/**
 * @file number_interop.c
 * @brief Native representation queries, precision capture and optional computation checkpoints.
 *
 * Expression evaluation, matrix arithmetic and application sessions share these declaration-only interfaces.
 * Numerical storage remains inside the owning concrete modules. Inputs are borrowed and explicit conversions
 * create independent owners without changing process-wide precision or presentation defaults.
 */
#include <errno.h>

#include "number-t.h"
#define MARS_SHARED_COMPUTATION_INTERNAL_ACCESS
#include "computation_internal.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "number_format_internal.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"

#pragma weak computation_poll_current
#pragma weak computation_step_current

/* Numerical-only builds have no application computation scope to poll. */
bool number_work_poll(void)
{
    return !computation_poll_current || computation_poll_current();
}

/* Work is counted only when the optional computation module is linked. */
bool number_work_step(const char *stage)
{
    return !computation_step_current || computation_step_current(stage);
}

/* Supply the canonical invalid handle without allocating numerical storage. */
number_t number_invalid(void)
{
    return (number_t){0};
}

/* Query the native real storage category without materialising named constants. */
bool num_is_inexact_real_backend(number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    return backend && backend->kind == NUMBER_FLOAT;
}

/* Complex values always contain two independently classified real components. */
bool num_is_complex_backend(number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    return backend && backend->kind == NUMBER_COMPLEX;
}

/* Read small exact fractions transactionally, without interpreting rounded values as exact. */
bool num_get_small_rational(number_t number, long *numerator, long *denominator)
{
    NUM_SCOPE(scope);
    if (!numerator || !denominator || !num_is_exact(number) || !num_is_real(number))
        return false;
    number_t n = {0}, d = {0};
    long top, bottom;
    if (!number_real_fraction_parts(number, &n, &d) || !num_to_long(n, &top) || !num_to_long(d, &bottom))
        return false;
    *numerator = top;
    *denominator = bottom;
    return true;
}

/* Preserve both destinations unless the reduced denominator is a non-unit exact square. */
bool num_extract_square_denominator(number_t number, number_t *numerator, number_t *denominator_root)
{
    if (!numerator || !denominator_root || numerator == denominator_root ||
        !num_is_exact(number) || !num_is_real(number))
        return false;
    number_t n = {0}, d = {0};
    if (!number_real_fraction_parts(number, &n, &d) || num_is_one(d) || !num_is_square(d)) {
        num_destroy(&n);
        num_destroy(&d);
        return false;
    }
    number_t root = num_sqrt(d);
    num_destroy(&d);
    if (!num_is_valid(root)) {
        num_destroy(&n);
        return false;
    }
    num_destroy(numerator);
    num_destroy(denominator_root);
    *numerator = n;
    *denominator_root = root;
    return true;
}

/* Capture a real source at an explicit budget, retaining signed zero and original exact digits. */
number_t num_as_inexact_real_prec(number_t number, size_t precision_bits)
{
    if (!num_is_real(number)) {
        errno = EDOM;
        return (number_t){0};
    }
    size_t bits = precision_bits ? precision_bits : num_get_effective_prec_bits(number);
    if (!num_precision_valid(bits)) {
        errno = EINVAL;
        return (number_t){0};
    }
    number_t real = num_real_part(number);
    numr_t source = num_real_borrow(real);
    numf_t *owned = NULL;
    const numf_t *operand = numr_float_operand(&source, bits, &owned);
    numf_t *copy = operand ? numf_with_precision(operand, bits) : NULL;
    numf_free(owned);
    num_destroy(&real);
    return num_float_publish(copy);
}

/* Force both Cartesian coordinates to native floating storage at the requested precision. */
number_t num_as_complex_prec(number_t number, size_t precision_bits)
{
    size_t bits = precision_bits ? precision_bits : num_get_effective_prec_bits(number);
    if (!num_is_valid(number) || !num_precision_valid(bits)) {
        errno = EINVAL;
        return (number_t){0};
    }
    const number_backend_t *backend = num_backend_of(&number);
    if (backend->kind == NUMBER_COMPLEX)
        return num_complex_publish(numc_float_copy(num_payload(&number), bits));
    number_t real = num_as_inexact_real_prec(number, bits), imaginary = num_new_with_prec_bits(bits);
    number_t result = num_create_from_parts(real, imaginary);
    num_destroy(&real);
    num_destroy(&imaginary);
    return result;
}

/* Native operation tables carry presentation independently of numerical exactness. */
const num_display_t number_arithmetic_display[2][2] = {
    [NUM_DISPLAY_EXACT    - 1] = {NUM_DISPLAY_INHERIT, NUM_DISPLAY_FLOATING},
    [NUM_DISPLAY_FLOATING - 1] = {NUM_DISPLAY_FLOATING, NUM_DISPLAY_FLOATING},
};

/* Resolve the two scalar policies by direct indexing; non-real results retain component policies. */
num_display_t number_binary_display(number_t a, number_t b, const num_display_t matrix[2][2])
{
    if (!matrix || !num_is_real(a) || !num_is_real(b))
        return NUM_DISPLAY_INHERIT;
    unsigned left = (unsigned)num_component_display(a, false) - NUM_DISPLAY_EXACT;
    unsigned right = (unsigned)num_component_display(b, false) - NUM_DISPLAY_EXACT;
    return left < 2 && right < 2 ? matrix[left][right] : NUM_DISPLAY_INHERIT;
}

/* Borrow component aliases without changing precision or reducing exact rational storage. */
bool numi_format_borrow_parts(number_t value, number_t *real, number_t *imaginary)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend || !real || !imaginary || real == imaginary)
        return false;
    if (backend->kind == NUMBER_COMPLEX) {
        const numc_t *parts = num_payload(&value);
        *real = numr_borrow_number(numc_component(parts, NUMC_REAL));
        *imaginary = numr_borrow_number(numc_component(parts, NUMC_IMAGINARY));
    } else {
        *real = value;
        *imaginary = NUM_ZERO;
    }
    *real = number_with_display(*real, num_component_display(value, false));
    *imaginary = number_with_display(*imaginary, num_component_display(value, true));
    return true;
}
