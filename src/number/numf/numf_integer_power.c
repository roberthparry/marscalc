/**
 * @file numf_integer_power.c
 * @brief Once-rounded bounded integer powers of ordinary finite binary values.
 *
 * Short captured dyadic significands are raised exactly through the integer module's shared power kernels.
 * Wider powers first certify an explicit accumulated rounding-error enclosure, retaining complete exact
 * powers for ambiguous endpoints. Binary scaling is restored at final rounding. Named identities, special
 * values and unbounded powers retain their general mathematical-family path. No input precision,
 * numerical default or hardware rounding mode is changed.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"

/* At most n source-rounding and n-1 weighted product errors contribute to x^n. With w>=32 work bits
 * and n<=64, their product differs from one by less than 4*n*2^-w in either direction. A radius
 * of 2^(top(result)-w+ceil(log2(n))+4) safely encloses that error, including the source capture.
 * Endpoint agreement, rather than the trial value itself, decides final nearest-even rounding. */
static int enclosed_power(const numf_t *source, unsigned long exponent, size_t precision, numf_t **result)
{
    unsigned order_bits = sizeof(exponent) * CHAR_BIT - (unsigned)__builtin_clzl(exponent - 1);
    size_t working = precision + 32 + order_bits;
    if (working < precision || !num_precision_valid(working))
        return 0;
    numf_t *trial = numf_integer_power_work(source, exponent, working);
    int status = trial ? numf_round_relative(trial, order_bits + 4, precision, result) : -1;
    numf_free(trial);
    return status;
}

/* Short complete significands and wider enclosing endpoints both settle a single final rounding. */
int numf_integer_power_bounded(const numf_t *source, unsigned long exponent, size_t precision, numf_t **result)
{
    if (exponent < 2 || exponent > 64 || numf_is_named(source) ||
        numf_classification(source) != NUMF_CLASS_FINITE)
        return 0;
    if (exponent == 2) {
        *result = numf_binary(source, source, NUMF_MULTIPLY, precision);
        return *result ? 1 : -1;
    }
    numf_view_t value;
    if (!numf_borrow(source, &value))
        return -1;
    bool negative = value.negative && (exponent & 1);
    if (!value.count) {
        *result = numf_from_words(NULL, 0, 0, negative, precision);
        return *result ? 1 : -1;
    }
    int64_t square_scale;
    if (exponent == 3 && value.count > 10 && value.count <= 15 &&
        !__builtin_mul_overflow(value.scale, INT64_C(2), &square_scale)) {
        /* The exact square needs at most 30 words. The shared finite multiplier then
         * certifies and rounds its product with the original source exactly once, avoiding
         * a rounded intermediate square, a copied seed and a second power enclosure.
         * At sixteen source words, the narrower enclosed products below are cheaper. */
        uint64_t square[30];
        size_t count = num_integer_product_span(square, value.words, value.count, value.words, value.count);
        if (count == SIZE_MAX) return -1;
        numf_view_t squared = {.words = square, .count = count, .scale = square_scale};
        *result = numf_binary_views(&value, &squared, NUMF_MULTIPLY, precision);
        return *result ? 1 : -1;
    }
    enum { maximum_words = 1024 };
    if (value.count > 32 / exponent) {
        int status = enclosed_power(source, exponent, precision, result);
        if (status)
            return status;
    }
    if (value.count > maximum_words / exponent)
        return 0;
    size_t capacity = value.count * exponent + 1;
    uint64_t words[capacity];
    size_t used = num_integer_power_span(words, value.words, value.count, exponent);
    if (used == SIZE_MAX)
        return -1;
    *result = numf_round_scaled_words(words, used, (__int128)value.scale * exponent, negative, precision, 0);
    return *result ? 1 : -1;
}
