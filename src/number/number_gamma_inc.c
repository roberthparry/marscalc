/**
 * @file number_gamma_inc.c
 * @brief Original-source public incomplete-Gamma dispatch, exact traits and principal continuation.
 *
 * Four direct output columns share validation, participating precision and independent real-only
 * component views. Original integral poles and zero-coordinate identities are decided before capture.
 * The unit-shape identity reuses the existing source-preserving elementary coordinator. Numf owns
 * real numerical work and Numc owns principal Cartesian work; neither receives a rounded public
 * intermediate or retains a caller address. The local experiment changes no production interface.
 */
#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

/* A failed exact-dyadic capture declines the trait; a rounded named/rational source never supplies one. */
static bool shape_trait(const numr_t *source, int *twice)
{
    *twice = INT_MIN;
    numf_t *exact = NULL;
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (!ordinary) {
        int captured = numr_capture_dyadic(source, 64, &exact);
        if (captured <= 0)
            return captured == 0;
    }
    numf_view_t view;
    bool ok = numf_borrow(ordinary ? ordinary : exact, &view);
    if (ok && !view.count)
        *twice = 0;
    if (ok && view.count == 1 && view.scale >= -1 && view.scale < 30 &&
        view.words[0] <= ((uint64_t)INT_MAX >> (view.scale + 1))) {
        int magnitude = (int)(view.words[0] << (view.scale + 1));
        *twice = view.negative ? -magnitude : magnitude;
    }
    numf_free(exact);
    return ok;
}

static number_t preserve_cartesian(number_t result, bool cartesian)
{
    if (!cartesian || !num_is_valid(result) || num_backend_of(&result)->kind == NUMBER_COMPLEX)
        return result;
    number_t pair = num_create_from_parts(result, NUM_ZERO);
    num_destroy(&result);
    return pair;
}

static number_t small_result(long value, size_t precision, bool cartesian)
{
    return preserve_cartesian(num_float_publish(numf_small(value, precision)), cartesian);
}

static number_t exact_coordinate(const numr_t *source)
{
    numr_t copied = numr_clone(source);
    number_t value = num_real_export(&copied), numerator = {0}, denominator = {0}, result = {0};
    if (num_is_valid(value) && number_real_fraction_parts(value, &numerator, &denominator))
        result = num_div(numerator, denominator);
    num_destroy(&value);
    num_destroy(&numerator);
    num_destroy(&denominator);
    numr_destroy(&copied);
    return result;
}

/* Resolve an apparent polynomial zero using original exact fractions, never rounded work digits. */
int num_gamma_inc_polynomial_zero(const numr_t coordinate[2], unsigned shape)
{
    if (!coordinate || shape < 1 || shape > 64) {
        errno = EINVAL;
        return -1;
    }
    for (unsigned part = 0; part < 2; ++part) {
        if (numr_is_named(coordinate + part))
            return 0;
        const numf_t *ordinary = numr_ordinary_float_borrow(coordinate + part);
        numf_view_t view;
        if (ordinary && (!numf_borrow(ordinary, &view) || view.scale < -65536 || view.scale > 65536))
            return 0;
    }
    number_t real = exact_coordinate(coordinate), imaginary = exact_coordinate(coordinate + 1);
    number_t z = num_is_valid(real) && num_is_valid(imaginary) ?
        num_create_from_parts(real, imaginary) : (number_t){0};
    num_destroy(&real);
    num_destroy(&imaginary);
    number_t coefficient = num_clone(NUM_ONE), value = num_clone(NUM_ONE);
    bool ok = num_is_valid(z) && num_is_valid(coefficient) && num_is_valid(value);
    for (unsigned index = shape - 1; index && ok; --index) {
        number_t next_coefficient = num_mul_long(coefficient, index);
        number_t product = num_mul(value, z);
        number_t next = num_is_valid(product) && num_is_valid(next_coefficient) ?
            num_add(product, next_coefficient) : (number_t){0};
        num_destroy(&product);
        num_destroy(&coefficient);
        num_destroy(&value);
        coefficient = next_coefficient;
        value = next;
        ok = num_is_valid(value) && num_is_valid(coefficient);
    }
    int result = ok ? (num_is_zero(value) ? 1 : 0) : -1;
    num_destroy(&coefficient);
    num_destroy(&value);
    num_destroy(&z);
    return result;
}

static number_t unit_shape(number_t coordinate, numf_gamma_inc_kind_t kind, size_t precision, bool cartesian)
{
    bool upper = (kind & 1) != 0;
    number_t negative = num_neg(coordinate);
    number_t result = num_is_valid(negative) ?
        num_unary_math_work(negative, upper ? NUMF_EXP : NUMF_EXPM1, precision) : (number_t){0};
    num_destroy(&negative);
    if (!upper && num_is_valid(result)) {
        number_t opposite = num_neg(result);
        num_destroy(&result);
        result = opposite;
    }
    return preserve_cartesian(result, cartesian);
}

static number_t incomplete_gamma(number_t shape, number_t coordinate, numf_gamma_inc_kind_t kind)
{
    const number_t originals[] = {shape, coordinate};
    numr_t sources[4], zero = num_real_borrow(NUM_ZERO);
    size_t precision = number_pair_precision(originals[0], originals[1]);
    bool cartesian = false, real_shape = true, real_coordinate = true;
    for (unsigned index = 0; index < 2; ++index) {
        const number_backend_t *backend = num_backend_of(originals + index);
        if (!backend) {
            errno = EINVAL;
            return (number_t){0};
        }
        bool complex_operand = backend->kind == NUMBER_COMPLEX;
        cartesian |= complex_operand;
        const numc_t *pair = complex_operand ? num_payload(originals + index) : NULL;
        sources[2 * index] = complex_operand ? *numc_component(pair, NUMC_REAL) :
                                              num_real_borrow(originals[index]);
        sources[2 * index + 1] = complex_operand ? *numc_component(pair, NUMC_IMAGINARY) : zero;
        if (!index)
            real_shape = numr_is_zero(sources + 1);
        else
            real_coordinate = numr_is_zero(sources + 3);
    }
    bool coordinate_zero = numr_is_zero(sources + 2) && real_coordinate;
    if (!num_is_finite(shape) || !num_is_finite(coordinate)) {
        if (num_is_finite(shape) && real_shape && numr_sign(sources) > 0 &&
            num_is_inf(coordinate) && real_coordinate && numr_sign(sources + 2) > 0) {
            if (kind == NUMF_GAMMA_INC_LOWER)
                return preserve_cartesian(num_gamma(num_const_prec(shape, precision)), cartesian);
            return small_result(kind == NUMF_GAMMA_INC_P ? 1 : 0, precision, cartesian);
        }
        errno = EDOM;
        return (number_t){0};
    }
    bool integral_shape = real_shape && numr_is_integer(sources);
    bool pole = integral_shape && numr_sign(sources) <= 0;
    if (pole && (kind == NUMF_GAMMA_INC_LOWER || coordinate_zero)) {
        errno = EDOM;
        return (number_t){0};
    }
    if (pole && kind >= NUMF_GAMMA_INC_P)
        return small_result(kind == NUMF_GAMMA_INC_P ? 1 : 0, precision, cartesian);
    if (coordinate_zero && kind != NUMF_GAMMA_INC_UPPER)
        return small_result(kind == NUMF_GAMMA_INC_Q ? 1 : 0, precision, cartesian);
    int twice_shape = INT_MIN;
    if (real_shape && !shape_trait(sources, &twice_shape))
        return (number_t){0};
    if (twice_shape == 2) {
        const numf_t *ordinary = real_coordinate ? numr_ordinary_float_borrow(sources + 2) : NULL;
        numf_view_t view;
        bool bounded = ordinary && precision <= 106 && numf_top(ordinary) >= -32 &&
            numf_top(ordinary) <= 1 && numf_borrow(ordinary, &view);
        double trial = bounded ? numf_trial_value(&view) : 0;
        bool unit_region = bounded && (precision <= 53 ? trial >= -1 && trial <= 1 :
            numf_top(ordinary) >= -16 && numf_top(ordinary) <= -1);
        if (bounded && unit_region) {
            numf_t *value = numf_gamma_inc(sources, sources + 2, twice_shape, kind, precision);
            return preserve_cartesian(num_float_publish(value), cartesian);
        }
        return unit_shape(coordinate, kind, precision, cartesian);
    }
    if (coordinate_zero && real_shape && twice_shape > 0 && !(twice_shape & 1) &&
        (unsigned)twice_shape / 2 <= 2 * precision + 16) {
        number_t factorial = num_factorial((unsigned)twice_shape / 2 - 1);
        numf_t *value = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, precision) : NULL;
        num_destroy(&factorial);
        return preserve_cartesian(num_float_publish(value), cartesian);
    }
    bool negative_cut = real_coordinate && numr_sign(sources + 2) < 0;
    if (!cartesian && negative_cut && !integral_shape) { errno = EDOM; return (number_t){0}; }
    bool real_continuation = real_shape && real_coordinate &&
        (!negative_cut || (integral_shape && numr_sign(sources) > 0));
    if (real_continuation) {
        numf_t *value = numf_gamma_inc(sources, sources + 2, twice_shape, kind, precision);
        return preserve_cartesian(num_float_publish(value), cartesian);
    }
    return num_complex_publish(numc_gamma_inc(sources, twice_shape, kind, precision));
}

/* Select lower incomplete Gamma without consuming either original operand. */
number_t num_gammainc_lower(const number_t a, const number_t z)
{
    return incomplete_gamma(a, z, NUMF_GAMMA_INC_LOWER);
}

/* Select the independently evaluated upper tail or its guarded complement. */
number_t num_gammainc_upper(const number_t a, const number_t z)
{
    return incomplete_gamma(a, z, NUMF_GAMMA_INC_UPPER);
}

/* Normalise the lower tail before publication at the participating precision. */
number_t num_gammainc_P(const number_t a, const number_t z)
{
    return incomplete_gamma(a, z, NUMF_GAMMA_INC_P);
}

/* Preserve small upper probabilities rather than subtracting rounded public values. */
number_t num_gammainc_Q(const number_t a, const number_t z)
{
    return incomplete_gamma(a, z, NUMF_GAMMA_INC_Q);
}
