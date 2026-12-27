/**
 * @file number_beta_density.c
 * @brief Public beta-density support rules and original-component real/complex dispatch.
 *
 * Positive real shape parameters use the native density family's single final rounding. Real support
 * decisions inspect the original values, before any finite capture. A genuinely non-real coordinate
 * selects principal logarithms in the complex family; a real-valued complex container retains its
 * Cartesian representation. All returned owners obey the ordinary temporary scope and no argument
 * is consumed or retained. Genuinely non-real shapes select the shared analytic Beta normalisation
 * and principal coordinate powers, retaining original-component proofs across every guard retry.
 */
#include <errno.h>
#include <stddef.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

static number_t exact_component(number_t source)
{
    if (num_is_exact(source))
        return num_clone(source);
    number_t numerator = {0}, denominator = {0}, result = {0};
    if (number_real_fraction_parts(source, &numerator, &denominator))
        result = num_div(numerator, denominator);
    num_destroy(&numerator);
    num_destroy(&denominator);
    return result;
}

static number_t floating_pair(const numr_t *real, const numr_t *imaginary, size_t precision)
{
    numf_t *parts[] = {numr_float_copy(real, precision), numr_float_copy(imaginary, precision)};
    numc_t *result = parts[0] && parts[1] ? numc_capture_floats(parts[0], parts[1]) : NULL;
    numf_clear(parts, 2);
    return num_complex_publish(result);
}

/* Unit shapes remove an endpoint singularity; positive real endpoint powers have a proved zero limit. */
static number_t nonreal_shapes(const number_t originals[3], const numr_t components[6],
                                 bool logarithmic, size_t precision)
{
    for (unsigned index = 0; index < 3; ++index)
        if (!num_is_finite(originals[index])) { errno = EDOM; return (number_t){0}; }
    number_t x = numr_borrow_number(components);
    bool endpoint_zero = numr_is_zero(components), endpoint_one = !numr_is_named(components) && num_eq(x, NUM_ONE);
    if (numr_is_zero(components + 1) && (endpoint_zero || endpoint_one)) {
        unsigned shape = endpoint_zero ? 1 : 2, coefficient = 2 * shape;
        number_t power = numr_borrow_number(components + coefficient);
        bool unit = !numr_is_named(components + coefficient) && num_eq(power, NUM_ONE) &&
                    numr_is_zero(components + coefficient + 1);
        if (unit) {
            unsigned other = shape == 1 ? 2 : 1;
            if (logarithmic)
                return num_complex_publish(numc_elementary(num_payload(originals + other), NUMF_LOG, precision));
            return floating_pair(components + 2 * other, components + 2 * other + 1, precision);
        }
        if (!logarithmic && !numr_is_named(components + coefficient) && num_gt(power, NUM_ONE)) {
            numr_t zero = num_real_borrow(NUM_ZERO);
            return floating_pair(&zero, &zero, precision);
        }
        errno = EDOM;
        return (number_t){0};
    }
    return num_complex_publish(numc_beta_density_general(components, originals + 1, logarithmic, precision));
}

/* An integer-shape density is a polynomial in z, so exact dyadics also settle vanishing components. */
static number_t complex_polynomial(const number_t originals[3], size_t precision, bool *handled)
{
    *handled = false;
    int first, second, saved_errno = errno;
    if (!num_int_argument(originals[1], &first) || !num_int_argument(originals[2], &second) ||
        first < 1 || first > 64 || second < 1 || second > 64) {
        errno = saved_errno;
        return (number_t){0};
    }
    const numc_t *source = num_payload(originals);
    if (numr_is_named(numc_component(source, NUMC_REAL)) || numr_is_named(numc_component(source, NUMC_IMAGINARY)))
        return (number_t){0};
    for (unsigned index = 0; index < 2; ++index) {
        const numf_t *ordinary = numr_ordinary_float_borrow(numc_component(source, index));
        numf_view_t view;
        if (ordinary && (!numf_borrow(ordinary, &view) || view.scale < -65536 || view.scale > 65536))
            return (number_t){0};
    }
    *handled = true;
    number_t v[15] = {num_real_part(originals[0]), num_imag_part(originals[0])}, result = {0};
    numf_t *rounded[2] = {0};
    if (!num_is_valid(v[0]) || !num_is_valid(v[1]))
        goto finish;
    v[2] = exact_component(v[0]);
    v[3] = exact_component(v[1]);
    if (!num_is_valid(v[2]) || !num_is_valid(v[3]))
        goto finish;
    v[4] = num_create_from_parts(v[2], v[3]);
    v[5] = num_sub(NUM_ONE, v[4]);
    v[6] = num_pow_int(v[4], first - 1);
    v[7] = num_pow_int(v[5], second - 1);
    v[8] = num_mul(v[6], v[7]);
    v[9] = num_create_from_long(first + second - 2);
    v[10] = num_create_from_long(first - 1);
    v[11] = num_binomial(v[9], v[10]);
    v[12] = num_create_from_long(first + second - 1);
    v[13] = num_mul(v[11], v[12]);
    v[14] = num_mul(v[8], v[13]);
    if (!num_is_valid(v[14]))
        goto finish;
    const number_backend_t *backend = num_backend_of(v + 14);
    numr_t real = backend->kind == NUMBER_COMPLEX ? (numr_t){0} : num_real_borrow(v[14]);
    numr_t zero = num_real_borrow(NUM_ZERO);
    const numr_t *parts[] = {backend->kind == NUMBER_COMPLEX ? numc_component(num_payload(v + 14), NUMC_REAL) : &real,
                            backend->kind == NUMBER_COMPLEX ? numc_component(num_payload(v + 14), NUMC_IMAGINARY) : &zero};
    rounded[0] = numr_float_copy(parts[0], precision);
    rounded[1] = rounded[0] ? numr_float_copy(parts[1], precision) : NULL;
    if (rounded[0] && rounded[1])
        result = num_complex_publish(numc_capture_floats(rounded[0], rounded[1]));
finish:
    numf_clear(rounded, 2);
    for (unsigned index = 0; index < sizeof(v) / sizeof(*v); ++index)
        num_destroy(v + index);
    return result;
}

static __attribute__((noinline)) number_t density_family_mixed(const number_t originals[3], bool logarithmic)
{
    numr_t sources[3], components[6];
    size_t precision = number_working_precision(originals, 3);
    bool cartesian = false, real_coordinate = true, complex_shapes = false;
    for (unsigned index = 0; index < 3; ++index) {
        const number_backend_t *backend = num_backend_of(originals + index);
        if (!backend) {
            errno = EINVAL;
            return (number_t){0};
        }
        bool complex_operand = backend->kind == NUMBER_COMPLEX;
        cartesian |= complex_operand;
        bool real = !complex_operand || numc_is_real(num_payload(originals + index));
        complex_shapes |= index && !real;
        if (!index)
            real_coordinate = real;
        sources[index] = complex_operand ? *numc_component(num_payload(originals + index), NUMC_REAL) :
                                   num_real_borrow(originals[index]);
        components[2 * index] = sources[index];
        components[2 * index + 1] = complex_operand ?
            *numc_component(num_payload(originals + index), NUMC_IMAGINARY) : num_real_borrow(NUM_ZERO);
    }
    if (complex_shapes) {
        numc_t *short_value = NULL;
        int status = numc_beta_density_near_linear(components, logarithmic, precision, &short_value);
        if (status) return num_complex_publish(short_value);
        return nonreal_shapes(originals, components, logarithmic, precision);
    }
    if (numr_sign(sources + 1) <= 0 || numr_sign(sources + 2) <= 0) {
        errno = EDOM;
        return (number_t){0};
    }
    if (!real_coordinate) {
        if (!numr_is_named(sources + 1) && !numr_is_named(sources + 2) &&
            num_eq(numr_borrow_number(sources + 1), NUM_ONE) &&
            num_eq(numr_borrow_number(sources + 2), NUM_ONE)) {
            const numf_literal_t literals[] = {{.magnitude = logarithmic ? 0 : 1}, {0}};
            return num_complex_publish(numc_literal_pair(literals, precision));
        }
        bool handled = false;
        number_t polynomial = logarithmic ? (number_t){0} : complex_polynomial(originals, precision, &handled);
        if (handled)
            return polynomial;
        return num_complex_publish(numc_beta_density(num_payload(originals), sources + 1,
                                                       logarithmic, precision));
    }
    numf_t *value = NULL;
    /* Match the established real density's open support, including positive zero at both endpoints. */
    if (numr_sign(sources) <= 0 || num_ge(originals[0], NUM_ONE)) {
        if (logarithmic) {
            errno = EDOM;
            return (number_t){0};
        }
        value = numf_small(0, precision);
    } else {
        value = numf_beta_density(sources, logarithmic, precision);
    }
    if (!value)
        return (number_t){0};
    if (!cartesian)
        return num_float_publish(value);
    numf_t *zero = numf_small(0, precision);
    numc_t *result = zero ? numc_capture_floats(value, zero) : NULL;
    numf_free(value);
    numf_free(zero);
    return num_complex_publish(result);
}

/* Homogeneous finite identities borrow each payload once; mixed ownership stays outside this hot frame. */
static number_t density_family(const number_t originals[3], bool logarithmic)
{
    const number_backend_t *backend = num_backend_of(originals);
    if (backend == &number_numf_backend && num_backend_of(originals + 1) == backend &&
        num_backend_of(originals + 2) == backend) {
        numf_t *result = NULL;
        int status = numf_beta_density_short(num_payload(originals), num_payload(originals + 1),
                                              num_payload(originals + 2), logarithmic, 0, &result);
        if (status)
            return num_float_publish(result);
    }
    return density_family_mixed(originals, logarithmic);
}

/* Apply the real support policy or principal complex-coordinate continuation without consuming inputs. */
number_t num_beta_pdf(const number_t x, const number_t a, const number_t b)
{
    const number_t originals[] = {x, a, b};
    return density_family(originals, false);
}

/* Combine logarithmic density terms before the sole final rounding, preserving original endpoint distances. */
number_t num_logbeta_pdf(const number_t x, const number_t a, const number_t b)
{
    const number_t originals[] = {x, a, b};
    return density_family(originals, true);
}
