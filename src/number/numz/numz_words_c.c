/**
 * @file numz_words_c.c
 * @brief Architecture-independent C fallback for integer word arithmetic and copying.
 *
 * Copies complete words and uses defined unsigned 64-bit arithmetic and comparisons, without assembly,
 * compiler arithmetic intrinsics or preprocessor macros. Make links either this
 * implementation or the architecture-specific implementation, never both.
 * Short-operand operations also propagate carries/borrows, preserve unchanged
 * high words and return the normalised length without owning or allocating storage.
 * Multiplication uses unsigned 128-bit intermediates, capturing loop bounds and
 * each row's multiplier before writing its result words.
 * Exact interpolation division uses a modular inverse with quotient thresholds
 * and an explicit subtraction borrow; a non-exact input is an internal error.
 */
#include <stdlib.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"

/* Preserve the shifted high bit separately from the incoming unsigned subtraction borrow. */
uint64_t numz_words_sub_twice(uint64_t *value, const uint64_t *right, size_t count)
{
    uint64_t carry = 0, borrow = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t word = right[i], scaled = (word << 1) | carry, old = value[i], difference = old - scaled;
        carry = word >> 63;
        value[i] = difference - borrow;
        borrow = (old < scaled) | (difference < borrow);
    }
    return carry + borrow;
}

/* Capture both original aliased inputs before publishing the doubled difference. */
int64_t numz_words_twice_sub(uint64_t *value, const uint64_t *right, size_t count)
{
    uint64_t carry = 0, borrow = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t word = value[i], scaled = (word << 1) | carry, rhs = right[i], difference = scaled - rhs;
        carry = word >> 63;
        value[i] = difference - borrow;
        borrow = (scaled < rhs) | (difference < borrow);
    }
    return (int64_t)carry - (int64_t)borrow;
}

/* Keep the complete unsigned addition carry before the alias-safe quotient shift. */
uint64_t numz_words_add_halve(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count)
{
    if (!count)
        return 0;
    uint64_t carry = numz_words_add(output, left, right, count), parity = output[0] & 1;
    numz_shift_right_words_discard(output, output, count, 1);
    output[count - 1] |= carry << 63;
    return parity;
}

/* The borrow distinguishes a wrapped unsigned difference from a non-negative exact half. */
uint64_t numz_words_sub_halve(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count)
{
    if (!count)
        return 0;
    uint64_t borrow = numz_words_sub(output, left, right, count), parity = output[0] & 1;
    numz_shift_right_words_discard(output, output, count, 1);
    return parity | (borrow << 1);
}

/* Capture each original pair once before publishing either exactly aliased result. */
uint64_t numz_words_butterfly(uint64_t *left, const uint64_t *right, uint64_t *difference, size_t count)
{
    uint64_t carry = 0, borrow = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t a = left[i], b = right[i], delta = a - b, next = delta - borrow;
        __uint128_t sum = (__uint128_t)a + b + carry;
        borrow = (a < b) | (delta < borrow);
        carry = (uint64_t)(sum >> 64);
        left[i] = (uint64_t)sum;
        difference[i] = next;
    }
    return carry | (borrow << 1);
}

/* Resolve the carry prefix once, then share the ordinary unchanged-tail copy. */
size_t numz_words_increment(uint64_t *output, const uint64_t *input, size_t count)
{
    size_t i = 0;
    uint64_t carry = 1;
    while (i < count && carry) {
        uint64_t word = input[i] + 1;
        output[i++] = word;
        carry = word == 0;
    }
    if (i < count && output != input)
        numz_words_copy(output + i, input + i, count - i);
    if (carry)
        output[count] = 1;
    return count + carry;
}

/* A normalised non-zero input can lose at most its single highest word. */
size_t numz_words_decrement(uint64_t *output, const uint64_t *input, size_t count)
{
    size_t i = 0;
    uint64_t borrow = 1;
    while (borrow) {
        uint64_t word = input[i];
        output[i++] = word - 1;
        borrow = word == 0;
    }
    if (i < count && output != input)
        numz_words_copy(output + i, input + i, count - i);
    return count - (output[count - 1] == 0);
}

/* Once a low non-zero word consumes the initial one, every remaining negated word is its complement. */
uint64_t numz_words_negate(uint64_t *output, const uint64_t *input, size_t count, uint64_t borrow)
{
    size_t i = 0;
    if (!borrow) {
        while (i < count) {
            uint64_t word = input[i];
            output[i++] = 0 - word;
            if (word) {
                borrow = 1;
                break;
            }
        }
    }
    for (; i < count; ++i)
        output[i] = ~input[i];
    return borrow;
}

/* Fixed quotient thresholds and the subtraction borrow replace a full product by three. */
size_t numz_multiply_divide_three_exact(uint64_t *words, size_t count)
{
    const uint64_t inverse = UINT64_C(0xaaaaaaaaaaaaaaab);
    uint64_t carry = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t word = words[i];
        uint64_t quotient = (word - carry) * inverse;
        carry = (uint64_t)(word < carry) + (quotient >= UINT64_C(0x5555555555555556)) + (quotient >= inverse);
        words[i] = quotient;
    }
    if (carry)
        abort();
    while (count && !words[count - 1])
        --count;
    return count;
}

/* Shift each borrowed word once, retaining only its outgoing high bit. */
uint64_t numz_words_double(uint64_t *output, const uint64_t *input, size_t count)
{
    uint64_t carry = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t word = input[i];
        output[i] = (word << 1) | carry;
        carry = word >> 63;
    }
    return carry;
}

/* Keep carry storage and length publication within the word backend. */
size_t numz_words_double_magnitude(uint64_t *output, const uint64_t *input, size_t count)
{
    uint64_t carry = numz_words_double(output, input, count);
    if (carry)
        output[count] = carry;
    return count + carry;
}

/* Build the off-diagonal triangle once, double it, then add the diagonal squares.
 * This independent C fallback uses separate shift and addition passes. */
uint64_t numz_words_square(uint64_t *output, const uint64_t *input, size_t count)
{
    if (!count)
        return 0;
    uint64_t cached[9];
    if (count <= 9) {
        memcpy(cached, input, count * sizeof(*input));
        input = cached;
    }
    if (count == 1) {
        __uint128_t square = (__uint128_t)input[0] * input[0];
        output[0] = (uint64_t)square;
        return output[1] = (uint64_t)(square >> 64);
    }
    output[0] = 0;
    uint64_t carry = 0;
    for (size_t j = 1; j < count; ++j) {
        __uint128_t product = (__uint128_t)input[0] * input[j] + carry;
        output[j] = (uint64_t)product;
        carry = (uint64_t)(product >> 64);
    }
    output[count] = carry;
    for (size_t i = 1; i + 1 < count; ++i) {
        carry = 0;
        for (size_t j = i + 1; j < count; ++j) {
            __uint128_t product = (__uint128_t)input[i] * input[j] + output[i + j] + carry;
            output[i + j] = (uint64_t)product;
            carry = (uint64_t)(product >> 64);
        }
        output[i + count] = carry;
    }
    output[2 * count - 1] = 0;
    carry = 0;
    for (size_t i = 0; i < 2 * count; ++i) {
        uint64_t word = output[i];
        output[i] = (word << 1) | carry;
        carry = word >> 63;
    }
    carry = 0;
    for (size_t i = 0; i < count; ++i) {
        __uint128_t product = (__uint128_t)input[i] * input[i] + carry;
        __uint128_t low = (__uint128_t)output[2 * i] + (uint64_t)product;
        output[2 * i] = (uint64_t)low;
        __uint128_t high = (__uint128_t)output[2 * i + 1] + (product >> 64) + (low >> 64);
        output[2 * i + 1] = (uint64_t)high;
        carry = (uint64_t)(high >> 64);
    }
    return output[2 * count - 1];
}

/* Share the portable triangle calculation for the fixed four-word contract. */
uint64_t numz_words_square_four(uint64_t *output, const uint64_t *input)
{
    return numz_words_square(output, input, 4);
}

/* Copy borrowed words after the owner has guaranteed sufficient destination storage. */
bool numz_words_copy(uint64_t *output, const uint64_t *input, size_t count)
{
    if (count && output != input)
        memcpy(output, input, count * sizeof(*output));
    return true;
}

/* Form the unsigned product with a one-word carry; exact aliases need no scratch. */
uint64_t numz_words_mul_word(uint64_t *output, const uint64_t *input, size_t count, uint64_t multiplier)
{
    if (!count)
        return 0;
    uint64_t carry = 0;
    for (size_t i = 0; i < count; ++i) {
        __uint128_t product = (__uint128_t)input[i] * multiplier + carry;
        output[i] = (uint64_t)product;
        carry = (uint64_t)(product >> 64);
    }
    output[count] = carry;
    return carry;
}

/* Capture both input pairs; add the cross-products without truncating their carry. */
uint64_t numz_words_mul_pair(uint64_t *output, const uint64_t *left, const uint64_t *right)
{
    uint64_t a0 = left[0], a1 = left[1], b0 = right[0], b1 = right[1];
    __uint128_t first = (__uint128_t)a0 * b0;
    __uint128_t p = (__uint128_t)a1 * b0 + (first >> 64);
    __uint128_t q = (__uint128_t)a0 * b1 + (uint64_t)p;
    __uint128_t carry = (p >> 64) + (q >> 64);
    __uint128_t last = (__uint128_t)a1 * b1 + carry;
    output[0] = (uint64_t)first;
    output[1] = (uint64_t)q;
    output[2] = (uint64_t)last;
    output[3] = (uint64_t)(last >> 64);
    return (uint64_t)(last >> 64);
}

/* Initialise the first product row, then accumulate later rows with captured bounds and multipliers. */
uint64_t numz_words_mul(uint64_t *output, const uint64_t *left, size_t left_count,
                        const uint64_t *right, size_t right_count)
{
    if (!left_count || !right_count)
        return 0;
    if (right_count == 1)
        return numz_words_mul_word(output, left, left_count, right[0]);
    if (right_count == 2) {
        size_t used_count;
        numz_words_mul_two(output, left, left_count, right, &used_count);
        return output[left_count + 1];
    }
    if (right_count == 3)
        return numz_words_mul_three(output, left, left_count, right);
    if (left_count == 4 && right_count == 4)
        return numz_words_mul_four(output, left, right);
    uint64_t multiplier = right[0];
    uint64_t carry = 0;
    for (size_t i = 0; i < left_count; ++i) {
        __uint128_t product = (__uint128_t)left[i] * multiplier + carry;
        output[i] = (uint64_t)product;
        carry = (uint64_t)(product >> 64);
    }
    output[left_count] = carry;
    for (size_t j = 1; j < right_count; ++j) {
        multiplier = right[j];
        carry = 0;
        for (size_t i = 0; i < left_count; ++i) {
            __uint128_t product = (__uint128_t)left[i] * multiplier + output[i + j] + carry;
            output[i + j] = (uint64_t)product;
            carry = (uint64_t)(product >> 64);
        }
        output[left_count + j] = carry;
    }
    return carry;
}

/* Retain one input word and the previous high-row product to support exact aliases. */
bool numz_words_mul_two(uint64_t *output, const uint64_t *left, size_t left_count,
                        const uint64_t *right, size_t *used_count)
{
    if (!left_count)
        return true;
    uint64_t b0 = right[0];
    uint64_t b1 = right[1];
    uint64_t a = left[0];
    __uint128_t first = (__uint128_t)a * b0;
    __uint128_t carry = first >> 64;
    __uint128_t previous = (__uint128_t)a * b1;
    output[0] = (uint64_t)first;
    for (size_t i = 1; i < left_count; ++i) {
        a = left[i];
        __uint128_t product = (__uint128_t)a * b0 + carry;
        __uint128_t sum = product + previous;
        carry = (sum >> 64) + ((__uint128_t)(sum < product) << 64);
        previous = (__uint128_t)a * b1;
        output[i] = (uint64_t)sum;
    }
    __uint128_t last = previous + carry;
    output[left_count] = (uint64_t)last;
    output[left_count + 1] = (uint64_t)(last >> 64);
    *used_count = left_count + 2 - ((last >> 64) == 0);
    return true;
}

/* Add one product to a three-word accumulator represented by a low word and 128-bit upper part. */
static __uint128_t accumulate_product(uint64_t *low, __uint128_t high, __uint128_t product)
{
    __uint128_t sum = (__uint128_t)*low + (uint64_t)product;
    *low = (uint64_t)sum;
    return high + (product >> 64) + (sum >> 64);
}

/* Cache the two preceding input words so every output column can be written in place. */
uint64_t numz_words_mul_three(uint64_t *output, const uint64_t *left, size_t left_count, const uint64_t *right)
{
    if (!left_count)
        return 0;
    uint64_t b0 = right[0];
    uint64_t b1 = right[1];
    uint64_t b2 = right[2];
    uint64_t previous = 0;
    uint64_t preceding = 0;
    uint64_t carry_low = 0;
    uint64_t carry_high = 0;
    for (size_t i = 0; i < left_count + 2; ++i) {
        uint64_t current = i < left_count ? left[i] : 0;
        uint64_t low = carry_low;
        __uint128_t high = carry_high;
        high = accumulate_product(&low, high, (__uint128_t)current * b0);
        high = accumulate_product(&low, high, (__uint128_t)previous * b1);
        high = accumulate_product(&low, high, (__uint128_t)preceding * b2);
        output[i] = low;
        carry_low = (uint64_t)high;
        carry_high = (uint64_t)(high >> 64);
        preceding = previous;
        previous = current;
    }
    output[left_count + 2] = carry_low;
    return carry_low;
}

/* Capture all eight input words before constructing seven convolution columns and the final carry. */
uint64_t numz_words_mul_four(uint64_t *output, const uint64_t *left, const uint64_t *right)
{
    uint64_t a[4], b[4];
    memcpy(a, left, sizeof(a));
    memcpy(b, right, sizeof(b));
    uint64_t carry_low = 0;
    uint64_t carry_high = 0;
    for (size_t column = 0; column < 7; ++column) {
        uint64_t low = carry_low;
        __uint128_t high = carry_high;
        size_t first = column > 3 ? column - 3 : 0;
        size_t last = column < 3 ? column : 3;
        for (size_t i = first; i <= last; ++i)
            high = accumulate_product(&low, high, (__uint128_t)a[i] * b[column - i]);
        output[column] = low;
        carry_low = (uint64_t)high;
        carry_high = (uint64_t)(high >> 64);
    }
    output[7] = carry_low;
    return carry_low;
}

/* Add complete magnitude words, reporting the carry beyond the supplied length. */
uint64_t numz_words_add(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count)
{
    uint64_t carry = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t a = left[i];
        uint64_t b = right[i];
        uint64_t sum = a + b;
        uint64_t next = sum + carry;
        carry = (sum < a) | (next < sum);
        output[i] = next;
    }
    return carry;
}

/* Subtract complete magnitude words, reporting the borrow beyond the supplied length. */
uint64_t numz_words_sub(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count)
{
    uint64_t borrow = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t a = left[i];
        uint64_t b = right[i];
        uint64_t difference = a - b;
        uint64_t next = difference - borrow;
        borrow = (a < b) | (difference < borrow);
        output[i] = next;
    }
    return borrow;
}

/* Add normalised magnitudes, then propagate and copy the unchanged high words. */
size_t numz_words_add_magnitude(uint64_t *output, const uint64_t *large, const uint64_t *small,
                               size_t large_count, size_t small_count)
{
    uint64_t carry = numz_words_add(output, large, small, small_count);
    size_t i = small_count;
    for (; carry && i < large_count; ++i) {
        uint64_t next = large[i] + 1;
        output[i] = next;
        carry = next == 0;
    }
    if (output != large && i < large_count)
        memcpy(output + i, large + i, (large_count - i) * sizeof(*output));
    if (carry)
        output[large_count++] = 1;
    return large_count;
}

/* In-place callers share the same exact fixed-width borrow policy. */
uint64_t numz_words_sub_inplace(uint64_t *value, const uint64_t *right, size_t count)
{
    return numz_words_sub(value, value, right, count);
}

/* Subtract normalised magnitudes, retaining a known length when the top remains unchanged. */
size_t numz_words_sub_magnitude(uint64_t *output, const uint64_t *large, const uint64_t *small,
                               size_t large_count, size_t small_count)
{
    uint64_t borrow = numz_words_sub(output, large, small, small_count);
    size_t i = small_count;
    for (; borrow && i < large_count; ++i) {
        uint64_t word = large[i];
        output[i] = word - 1;
        borrow = word == 0;
    }
    if (i < large_count) {
        if (output != large)
            memcpy(output + i, large + i, (large_count - i) * sizeof(*output));
        return large_count;
    }
    while (large_count && !output[large_count - 1])
        --large_count;
    return large_count;
}

/* Apply the general magnitude operation to the narrower short-input contract. */
size_t numz_words_add_short(uint64_t *output, const uint64_t *large, const uint64_t *small,
                           size_t large_count, size_t small_count)
{
    return numz_words_add_magnitude(output, large, small, large_count, small_count);
}

/* Apply the general magnitude operation to the narrower short-input contract. */
size_t numz_words_sub_short(uint64_t *output, const uint64_t *large, const uint64_t *small,
                           size_t large_count, size_t small_count)
{
    return numz_words_sub_magnitude(output, large, small, large_count, small_count);
}

/* Descending quotient writes consume each input word before an exact alias overwrites it. */
numz_word_division_t numz_words_div_word(uint64_t *output, const uint64_t *input, size_t count, uint64_t divisor)
{
    uint64_t rest = 0;
    for (size_t i = count; i; --i) {
        __uint128_t pair = ((__uint128_t)rest << 64) | input[i - 1];
        output[i - 1] = (uint64_t)(pair / divisor);
        rest = (uint64_t)(pair % divisor);
    }
    numz_word_division_t result = {count ? count - (output[count - 1] == 0) : 0, rest};
    return result;
}
