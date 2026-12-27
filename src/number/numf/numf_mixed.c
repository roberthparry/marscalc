/**
 * @file numf_mixed.c
 * @brief Single-rounding arithmetic between finite dyadics and canonical exact fractions.
 *
 * Exact dyadic ratios enter the ordinary finite kernels without a precision conversion. Other products
 * retain exact integer coefficients and a separate binary scale; sums align only when a rounding-boundary
 * proof requires it. Extreme exponent gaps use bounded infinitesimal tails, preserving the finite exponent
 * range without allocating integers proportional to an unbounded gap. No input owner is changed or retained.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"

static number_t shift(number_t value, uint64_t distance)
{
    if (distance > LONG_MAX) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    return number_shl_floor(value, (long)distance);
}

static numf_t *product(const numf_view_t *value, number_t numerator, number_t denominator,
                       numf_operation_t operation, bool reversed, size_t precision)
{
    number_t coefficient = num_integer_from_words(value->words, value->count, value->negative);
    number_t owned = {0};
    numf_t *result = NULL;
    if (!num_is_valid(coefficient))
        goto finish;
    if (operation == NUMF_MULTIPLY) {
        owned = num_mul(coefficient, numerator);
        if (num_is_valid(owned))
            result = numf_from_scaled_fraction(owned, denominator, value->scale, precision);
    } else if (!reversed) {
        owned = num_mul(coefficient, denominator);
        if (num_is_valid(owned))
            result = numf_from_scaled_fraction(owned, numerator, value->scale, precision);
    } else {
        owned = num_mul(coefficient, denominator);
        if (num_is_valid(owned))
            result = numf_from_scaled_fraction(numerator, owned, -(__int128)value->scale, precision);
    }
finish:
    num_destroy(&coefficient);
    num_destroy(&owned);
    return result;
}

static numf_t *sum(const numf_view_t *value, number_t numerator, number_t denominator,
                   numf_operation_t operation, bool reversed, size_t precision)
{
    bool subtract = operation == NUMF_SUBTRACT;
    bool a_negative = value->negative != (subtract && reversed);
    bool n_negative = (num_sign(numerator) < 0) != (subtract && !reversed);
    size_t a_bits = (value->count - 1) * 64 + 64 - (unsigned)__builtin_clzll(value->words[value->count - 1]);
    size_t n_bits = num_bit_length(numerator), d_bits = num_bit_length(denominator);
    __int128 gap = (__int128)value->scale + a_bits - 1 - ((__int128)n_bits - d_bits);
    __int128 bound = (__int128)a_bits + n_bits + d_bits + precision + 8;
    if (gap > bound)
        return numf_round_tail(value->words, value->count, value->scale, a_negative,
                               precision, a_negative == n_negative ? 1 : -1);
    number_t n = subtract && !reversed ? num_neg(numerator) : num_clone(numerator);
    number_t coefficient = {0}, product_value = {0}, aligned = {0}, total = {0};
    numf_t *result = NULL;
    if (!num_is_valid(n))
        goto finish;
    if (gap < -bound) {
        /* The canonical non-dyadic ratio cannot equal a binary midpoint. The bound includes its denominator
         * length, so this perturbation is smaller than its distance to every target rounding boundary. */
        result = numf_from_fraction(n, denominator, precision);
        goto finish;
    }
    coefficient = num_integer_from_words(value->words, value->count, a_negative);
    if (!num_is_valid(coefficient))
        goto finish;
    product_value = num_mul(coefficient, denominator);
    if (!num_is_valid(product_value))
        goto finish;
    if (value->scale >= 0) {
        aligned = shift(product_value, (uint64_t)value->scale);
        if (!num_is_valid(aligned))
            goto finish;
        total = num_add(aligned, n);
        if (num_is_valid(total))
            result = numf_from_fraction(total, denominator, precision);
    } else {
        uint64_t distance = (uint64_t)(-(value->scale + 1)) + 1;
        aligned = shift(n, distance);
        if (!num_is_valid(aligned))
            goto finish;
        total = num_add(product_value, aligned);
        if (num_is_valid(total))
            result = numf_from_scaled_fraction(total, denominator, value->scale, precision);
    }
finish:
    num_destroy(&n);
    num_destroy(&coefficient);
    num_destroy(&product_value);
    num_destroy(&aligned);
    num_destroy(&total);
    return result;
}

/* Canonical exact operands remain unrounded until the finite result is captured. */
numf_t *numf_binary_fraction(const numf_t *floating, number_t numerator, number_t denominator,
                            numf_operation_t operation, bool reversed, size_t precision)
{
    if (!floating || !num_integer_storage(numerator) || !num_integer_storage(denominator) ||
        !num_precision_valid(precision) || (unsigned)operation >= NUMF_OPERATION_COUNT) {
        errno = EINVAL;
        return NULL;
    }
    if (num_sign(denominator) <= 0) {
        errno = EDOM;
        return NULL;
    }
    if (numf_is_named(floating)) {
        numf_t *angle = NULL;
        int status = numf_pi_mixed(floating, numerator, denominator, operation, reversed, precision, &angle);
        if (status) return angle;
    }
    numf_view_t view;
    if (!numf_borrow_prec(floating, precision, &view)) {
        numf_class_t classification = numf_classification(floating);
        if (classification != NUMF_CLASS_INFINITY && classification != NUMF_CLASS_NAN) return NULL;
        /* For special arithmetic only the exact operand's sign and zero status participate. */
        errno = 0;
        int sign = num_sign(numerator);
        uint64_t magnitude = sign != 0;
        numf_t *representative = numf_from_words(&magnitude, magnitude != 0, 0, sign < 0, precision);
        numf_t *result = !representative ? NULL : reversed ?
            numf_binary(representative, floating, operation, precision) :
            numf_binary(floating, representative, operation, precision);
        numf_free(representative);
        return result;
    }
    bool dyadic = !num_sign(numerator) || num_popcount(denominator) == 1;
    if (dyadic || !view.count) {
        size_t bits = dyadic ? num_bit_length(numerator) : precision;
        numf_t *ratio = numf_from_fraction(numerator, denominator, bits ? bits : 1);
        if (!ratio)
            return NULL;
        numf_t *result = reversed ? numf_binary(ratio, floating, operation, precision) :
                                    numf_binary(floating, ratio, operation, precision);
        numf_free(ratio);
        return result;
    }
    typedef numf_t *(*mixed_t)(const numf_view_t *, number_t, number_t, numf_operation_t, bool, size_t);
    static const mixed_t operations[NUMF_OPERATION_COUNT] = {sum, sum, product, product};
    return operations[operation](&view, numerator, denominator, operation, reversed, precision);
}
