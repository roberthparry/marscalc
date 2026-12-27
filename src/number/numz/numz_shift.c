/**
 * @file numz_shift.c
 * @brief Portable bounded word shifts with exact and direction-preserving overlap support.
 *
 * Left shifts run from high words to low words; right shifts use the opposite
 * order. This preserves unread digits for in-place shifts and overlapping output
 * moved towards the shift's direction. Only
 * caller-owned spans are touched, with no allocation or retained state.
 * Disjoint finite spans also fuse bounded alignment with exact addition or subtraction, returning their
 * displaced top word separately so a numerical caller can preserve the complete result and sign.
 */
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"

/* Preserve the complete low span and return its displaced high bits separately. */
uint64_t numz_shift_left_words(uint64_t *output, const uint64_t *input, size_t count, unsigned bits)
{
    if (!count)
        return 0;
    uint64_t carry = input[count - 1] >> (64 - bits);
    for (size_t i = count - 1; i; --i)
        output[i] = (input[i] << bits) | (input[i - 1] >> (64 - bits));
    output[0] = input[0] << bits;
    return carry;
}

/* Return the low discarded bits in the same alignment as the bounded native kernel. */
uint64_t numz_shift_right_words(uint64_t *output, const uint64_t *input, size_t count, unsigned bits)
{
    if (!count)
        return 0;
    uint64_t carry = input[0] << (64 - bits);
    for (size_t i = 0; i + 1 < count; ++i)
        output[i] = (input[i] >> bits) | (input[i + 1] << (64 - bits));
    output[count - 1] = input[count - 1] >> bits;
    return carry;
}

/* Share the bounded portable loop when its displaced bits have no consumer. */
void numz_shift_right_words_discard(uint64_t *output, const uint64_t *input, size_t count, unsigned bits)
{
    (void)numz_shift_right_words(output, input, count, bits);
}

/* Alignment and addition share the same pass, preserving the complete high carry separately. */
uint64_t num_integer_add_shifted_words(uint64_t *output, const uint64_t *high, const uint64_t *low,
                                       size_t count, unsigned bits)
{
    uint64_t previous = 0, carry = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t current = high[i];
        uint64_t aligned = current << bits | previous >> (64 - bits);
        unsigned __int128 sum = (unsigned __int128)aligned + low[i] + carry;
        output[i] = (uint64_t)sum;
        carry = sum >> 64;
        previous = current;
    }
    return (previous >> (64 - bits)) + carry;
}

/* The chosen subtraction direction shares alignment and exact borrow propagation in one pass. */
uint64_t num_integer_subtract_shifted_words(uint64_t *output, const uint64_t *high, const uint64_t *low,
                                            size_t count, unsigned bits, bool reverse)
{
    uint64_t previous = 0, borrow = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t current = high[i];
        uint64_t aligned = current << bits | previous >> (64 - bits);
        uint64_t a = reverse ? low[i] : aligned, b = reverse ? aligned : low[i];
        uint64_t difference = a - b;
        output[i] = difference - borrow;
        borrow = (a < b) | (difference < borrow);
        previous = current;
    }
    uint64_t top = previous >> (64 - bits);
    return (reverse ? -top : top) - borrow;
}
