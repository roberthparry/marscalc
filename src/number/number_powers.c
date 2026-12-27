/**
 * @file number_powers.c
 * @brief Exact powers, precision-preserving radix scaling and integer square roots.
 *
 * Repeated squaring borrows magnitudes into reusable scratch. Floor roots select
 * concrete native or arbitrary-width span kernels through the common operation
 * table. Negative powers and binary scaling preserve rational values; floor
 * square roots retain their integer-only domain.
 */
#include <errno.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_PRODUCTS_INTERNAL_ACCESS
#include "numz_products.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

/* Read an arbitrary-width non-negative exponent without narrowing it to a native index. */
static number_t power_value(number_t base, number_t exponent)
{
    if (!num_is_valid(base) || !num_is_valid(exponent)) {
        errno = EDOM;
        return (number_t){0};
    }
    if (num_backend_of(&base)->kind >= NUMBER_FLOAT || num_backend_of(&exponent)->kind == NUMBER_COMPLEX)
        return num_numeric_power(base, exponent);
    if (!num_integer_storage(exponent)) {
        if (!num_is_finite(exponent))
            return num_numeric_power(base, exponent);
        if (num_is_integer(exponent)) {
            int integral;
            if (num_int_argument(exponent, &integral))
                return num_pow_int(base, integral);
            return num_numeric_power(base, exponent);
        }
        unsigned roots = num_eq(exponent, NUM_HALF) ? 1 : num_eq(exponent, NUM_QUARTER) ? 2 :
                         num_eq(exponent, NUM_ONE_EIGHTH) ? 3 : 0;
        if (roots) {
            number_t result = num_clone(base);
            for (unsigned i = 0; i < roots && num_is_valid(result); ++i) {
                number_t root = num_sqrt(result);
                num_destroy(&result);
                result = root;
            }
            return result;
        }
        return num_numeric_power(base, exponent);
    }
    if (!num_integer_storage(base) || num_sign(exponent) < 0)
        return num_rational_power(base, exponent);
    return numz_power_owned(base, exponent);
}

/* Floating presentation follows either real operand even when an exact power shortcut succeeds. */
number_t num_pow(const number_t base, const number_t exponent)
{
    number_t result = power_value(base, exponent);
    const number_backend_t *backend = num_backend_of(&result);
    /* Ordinary floating results already have exactly the presentation propagated below. */
    if (backend && backend->kind == NUMBER_FLOAT && backend->clone != num_display_clone)
        return result;
    if (num_is_real(base) && num_is_real(exponent) &&
        (num_component_display(base, false) == NUM_DISPLAY_FLOATING ||
         num_component_display(exponent, false) == NUM_DISPLAY_FLOATING))
        result = number_with_display(result, NUM_DISPLAY_FLOATING);
    return result;
}

/* Native exponents retain exact fractions for negative powers. */
static number_t power_integer_value(number_t base, int exponent)
{
    if (num_is_valid(base) && num_backend_of(&base)->kind >= NUMBER_FLOAT) {
        number_t power = num_create_from_long(exponent), result = num_numeric_power(base, power);
        num_destroy(&power);
        return result;
    }
    if (exponent < 0) {
        bool unit = num_is_valid(base) && num_word_count(&base) == 1 && num_word(&base, 0) == 1;
        if (unit)
            return num_create_from_long(num_sign(base) < 0 && exponent % 2 ? -1 : 1);
    }
    if (!num_is_valid(base)) {
        errno = EDOM;
        return (number_t){0};
    }
    if (!num_integer_storage(base) || exponent < 0) {
        number_t e = num_create_from_long(exponent), result = num_rational_power(base, e);
        num_destroy(&e);
        return result;
    }
    return numz_power_unsigned_owned(base, (unsigned long)exponent);
}

/* A native exponent preserves the base's explicit display policy without changing its value. */
number_t num_pow_int(const number_t base, int exponent)
{
    number_t result = power_integer_value(base, exponent);
    const number_backend_t *backend = num_backend_of(&base);
    return backend && backend->clone == num_display_clone ?
        number_with_display(result, num_display_override(base)) : result;
}

/* Decimal scaling construction stays exact for either exponent sign. */
number_t num_pow10(int exponent10)
{
    number_t ten = num_create_from_long(10), result = num_pow_int(ten, exponent10);
    num_destroy(&ten);
    return result;
}

/* Keep exact power construction and its owning temporaries out of the floating dispatch frame. */
static __attribute__((noinline)) number_t exact_decimal_scale(number_t number, int exponent10)
{
    if (num_is_zero(number)) return num_clone(number);
    number_t scale = num_pow10(exponent10);
    number_t result = num_is_valid(scale) ? num_mul(number, scale) : (number_t){0};
    num_destroy(&scale);
    return result;
}

static __attribute__((noinline, cold)) number_t invalid_decimal_scale(void)
{
    errno = EINVAL;
    return (number_t){0};
}

/* Concrete finite/Cartesian rows avoid a rounded factor; exact rows retain the complete decimal power. */
#if defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
number_t num_mul_pow10_fallback(const number_t number, int exponent10)
#else
number_t num_mul_pow10(const number_t number, int exponent10)
#endif
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) return invalid_decimal_scale();
    if (!exponent10) return num_clone(number);
    return backend->exact ? exact_decimal_scale(number, exponent10) : backend->multiply_pow10(number, exponent10);
}

/* Binary scaling preserves every fractional bit through exact rational division. */
number_t num_ldexp(const number_t number, int exponent2)
{
    if (!num_is_valid(number))
        return (number_t){0};
    if (num_backend_of(&number)->kind == NUMBER_FLOAT)
        return num_float_publish(numf_scaled(num_payload(&number), exponent2, false, num_get_prec_bits(number)));
    if (num_backend_of(&number)->kind == NUMBER_COMPLEX) {
        number_t two = num_create_from_long(2), power = num_pow_int(two, exponent2);
        number_t result = num_mul(number, power);
        num_destroy(&two);
        num_destroy(&power);
        return result;
    }
    if (!num_integer_storage(number) || exponent2 < 0) {
        number_t n = {0}, d = {0}, shifted = {0}, result = {0};
        if (!number_real_fraction_parts(number, &n, &d))
            return result;
        unsigned long distance = exponent2 < 0 ? 0ul - (unsigned long)exponent2 : (unsigned long)exponent2;
        shifted = number_shl_floor(exponent2 < 0 ? d : n, (long)distance);
        if (num_is_valid(shifted))
            result = exponent2 < 0 ? num_div(n, shifted) : num_div(shifted, d);
        num_destroy(&n);
        num_destroy(&d);
        num_destroy(&shifted);
        return result;
    }
    return number_shl_floor(number, exponent2);
}

/* Select the concrete exact root method without constructing intermediate owning numbers. */
number_t num_isqrt(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (backend && backend->exact && backend->integer_root)
        return backend->integer_root(number);
    errno = EDOM;
    return (number_t){0};
}
