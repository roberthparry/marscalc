/**
 * @file numz_gcd.c
 * @brief Independent word and multiword greatest-common-divisor algorithms without numerical dependencies.
 *
 * Bounded two-word prefixes group Euclidean steps using exact quotient checks and
 * explicit error bounds. Signed coefficients apply each batch in one complete
 * operand pass. Ambiguous prefixes use exact division, recursively for long
 * quotient blocks. Binary GCD finishes word and two-word tails. Large inputs use
 * recursive high-part matrices. Common powers of two are removed once and restored
 * exactly. Every span belongs to the caller; no numerical approximation is used.
 */
#include <limits.h>
#include <stdbool.h>
#include <string.h>

#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"

/* Removing powers of two makes every radix power a unit for the two-word cancellation path. */
numz_gcd_pair_t numz_gcd_span_pair(const uint64_t *words, size_t count, uint64_t low, uint64_t high)
{
    unsigned __int128 divisor = ((unsigned __int128)high << 64) | low;
    unsigned common = 0;
    unsigned __int128 residue;
    if (count < NUMZ_GCD_PAIR_CANCELLATION_WORDS) {
        residue = numz_remainder_pair(words, count, divisor);
    } else {
        unsigned shift = low ? (unsigned)__builtin_ctzll(low) : 64 + (unsigned)__builtin_ctzll(high);
        common = shift;
        if (words[0]) {
            unsigned bits = (unsigned)__builtin_ctzll(words[0]);
            if (bits < common)
                common = bits;
        } else if (shift > 64 && words[1]) {
            unsigned bits = 64 + (unsigned)__builtin_ctzll(words[1]);
            if (bits < common)
                common = bits;
        }
        divisor >>= shift;
        low = (uint64_t)divisor;
        high = (uint64_t)(divisor >> 64);
        if (!high) {
            unsigned __int128 result = (unsigned __int128)numz_gcd_span_word(words, count, low) << common;
            return (numz_gcd_pair_t){(uint64_t)result, (uint64_t)(result >> 64)};
        }
        residue = numz_gcd_odd_pair_residue(words, count, divisor);
    }
    if (residue >> 64) {
        numz_gcd_pair_t gcd = numz_gcd_pair(low, high, (uint64_t)residue, (uint64_t)(residue >> 64));
        low = gcd.low;
        high = gcd.high;
    } else if (residue) {
        uint64_t pair[] = {low, high};
        low = numz_gcd_span_word(pair, 2, (uint64_t)residue);
        high = 0;
    }
    unsigned __int128 result = (((unsigned __int128)high << 64) | low) << common;
    return (numz_gcd_pair_t){(uint64_t)result, (uint64_t)(result >> 64)};
}

/* Only invert the odd divisor; the omitted radix powers cannot change its common factors. */
uint64_t numz_gcd_span_word(const uint64_t *words, size_t count, uint64_t divisor)
{
    if (count == 1)
        return numz_gcd_word(words[0], divisor);
    unsigned shift = (unsigned)__builtin_ctzll(divisor), common = shift;
    if (words[0]) {
        unsigned low_shift = (unsigned)__builtin_ctzll(words[0]);
        if (low_shift < common)
            common = low_shift;
    }
    divisor >>= shift;
    if (divisor == 1)
        return UINT64_C(1) << common;
    if (count <= 2) {
        uint64_t residue = words[count - 1];
        if (residue >= divisor)
            residue %= divisor;
        for (size_t i = count - 1; i-- > 0;)
            residue = numz_divide_digit(residue, words[i], divisor).remainder;
        return numz_gcd_finish_word(divisor, residue) << common;
    }
    uint64_t residue = count >= 12 ? numz_remainder_word(words, count, divisor) :
                                    numz_gcd_odd_residue(words, count, divisor);
    return numz_gcd_finish_word(divisor, residue) << common;
}

static size_t normalised_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

static size_t shift_common(uint64_t *words, size_t count, size_t skip, unsigned bits)
{
    count -= skip;
    if (bits) {
        if (count == 1) {
            words[0] = words[skip] >> bits;
        } else if (count == 2) {
            uint64_t high = words[skip + 1];
            words[0] = (words[skip] >> bits) | (high << (64 - bits));
            words[1] = high >> bits;
        } else {
            numz_shift_right_words_discard(words, words + skip, count, bits);
        }
        return normalised_count(words, count);
    }
    if (skip)
        memmove(words, words + skip, count * sizeof(*words));
    return count;
}

/* Both operands are scaled by the same exact factor, preserving every coefficient identity. */
size_t numz_gcd_strip_common(uint64_t *left, size_t *left_count, uint64_t *right, size_t *right_count,
                             unsigned *bits)
{
    *bits = 0;
    if (!*left_count || !*right_count)
        return 0;
    size_t zero = 0;
    while (!(left[zero] | right[zero]))
        ++zero;
    *bits = (unsigned)__builtin_ctzll(left[zero] | right[zero]);
    *left_count = shift_common(left, *left_count, zero, *bits);
    *right_count = shift_common(right, *right_count, zero, *bits);
    return zero;
}

/* Reattach the exact common factor only after all reductions have finished. */
size_t numz_gcd_restore_common(uint64_t *output, const uint64_t *value, size_t count,
                               size_t zero_words, unsigned bits)
{
    if (!count)
        return 0;
    if (!bits && output + zero_words != value)
        memmove(output + zero_words, value, count * sizeof(*output));
    uint64_t carry = 0;
    if (bits) {
        carry = numz_shift_left_words(output + zero_words, value, count, bits);
        if (carry)
            output[zero_words + count] = carry;
    }
    if (zero_words)
        memset(output, 0, zero_words * sizeof(*output));
    return zero_words + count + (carry != 0);
}

static int compare(const uint64_t *left, size_t left_count, const uint64_t *right, size_t right_count)
{
    if (left_count != right_count)
        return left_count > right_count ? 1 : -1;
    for (size_t i = left_count; i-- > 0;)
        if (left[i] != right[i])
            return left[i] > right[i] ? 1 : -1;
    return 0;
}

/* Retain 128 leading bits. Keeping both remainders and their gap above 2^65
 * bounds every coefficient below 2^63, including input-truncation error. */
numz_gcd_matrix_t numz_gcd_leading_matrix(const uint64_t *left, size_t left_count,
                                       const uint64_t *right, size_t right_count)
{
    numz_gcd_matrix_t matrix = {1, 0, 0, 1};
    if (left_count > right_count + 1)
        return matrix;
    unsigned shift = (unsigned)__builtin_clzll(left[left_count - 1]);
    __uint128_t first = ((__uint128_t)left[left_count - 1] << 64) | left[left_count - 2];
    __uint128_t second = right[right_count - 1];
    if (left_count == right_count)
        second = (second << 64) | right[right_count - 2];
    if (shift) {
        first <<= shift;
        second <<= shift;
        if (left_count > 2)
            first |= left[left_count - 3] >> (64 - shift);
        if (right_count + 1 == left_count && right_count >= 2)
            second |= right[right_count - 2] >> (64 - shift);
        else if (right_count == left_count && right_count > 2)
            second |= right[right_count - 3] >> (64 - shift);
    }
    return numz_gcd_prefix_matrix((uint64_t)first, (uint64_t)(first >> 64),
                                   (uint64_t)second, (uint64_t)(second >> 64));
}

/* Keep scalar storage unchanged and reserve recursive scratch only above its crossover. */
size_t numz_gcd_storage_words(size_t count)
{
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (count > (limit - 6) / 6)
        return SIZE_MAX;
    size_t words = 6 * (count + 1);
    if (count >= NUMZ_HGCD_DISPATCH_WORDS) {
        size_t extra = numz_hgcd_storage_words(count);
        size_t divide = numz_divide_recursive_storage_words(count);
        if (divide > extra)
            extra = divide;
        if (extra == SIZE_MAX || extra > limit - words)
            return SIZE_MAX;
        words += extra;
    }
    return words;
}

/* Consume both operands into disjoint scratch buffers before publishing an aliased result. */
size_t numz_gcd_magnitudes(uint64_t *output, const uint64_t *left, size_t left_count,
                           const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    size_t stride = (left_count > right_count ? left_count : right_count) + 1;
    uint64_t *a = workspace, *b = a + stride, *c = b + stride, *d = c + stride;
    uint64_t *division = d + stride;
    memcpy(a, left, left_count * sizeof(*a));
    memcpy(b, right, right_count * sizeof(*b));
    size_t na = left_count, nb = right_count;
    unsigned common_bits = 0;
    size_t common_words = 0;
    if (!((a[0] | b[0]) & 1))
        common_words = numz_gcd_strip_common(a, &na, b, &nb, &common_bits);
    if (compare(a, na, b, nb) < 0) {
        uint64_t *words = a;
        a = b;
        b = words;
        size_t count = na;
        na = nb;
        nb = count;
    }
    while (nb > 1) {
        if (na >= NUMZ_HGCD_DISPATCH_WORDS && nb > na / 2 + 1) {
            numz_hgcd_view_t reduced = numz_hgcd_step(c, d, a, na, b, nb, workspace + 6 * stride);
            if (reduced.count[1]) {
                uint64_t *old_a = a, *old_b = b;
                a = c; b = d; c = old_a; d = old_b;
                na = reduced.first_count;
                nb = reduced.second_count;
                continue;
            }
        }
        if (na == 2 && nb == 2) {
            numz_gcd_pair_t gcd = numz_gcd_pair(a[0], a[1], b[0], b[1]);
            output[0] = gcd.low;
            if (gcd.high)
                output[1] = gcd.high;
            return numz_gcd_restore_common(output, output, gcd.high ? 2 : 1, common_words, common_bits);
        }
        if (nb == 2 && na <= 4) {
            unsigned __int128 divisor = ((unsigned __int128)b[1] << 64) | b[0];
            unsigned __int128 residue = numz_remainder_pair(a, na, divisor);
            a[0] = (uint64_t)residue;
            a[1] = (uint64_t)(residue >> 64);
            uint64_t *swap = a;
            a = b;
            b = swap;
            na = 2;
            nb = b[1] ? 2 : b[0] != 0;
            continue;
        }
        if (nb == 2 && na <= NUMZ_GCD_PAIR_REMAINDER_WORDS) {
            numz_gcd_pair_t gcd = numz_gcd_span_pair(a, na, b[0], b[1]);
            output[0] = gcd.low;
            if (gcd.high)
                output[1] = gcd.high;
            return numz_gcd_restore_common(output, output, gcd.high ? 2 : 1, common_words, common_bits);
        }
        numz_gcd_matrix_t matrix = numz_gcd_leading_matrix(a, na, b, nb);
        if (matrix.b) {
            numz_gcd_apply_matrix(c, d, a, na, b, nb, matrix);
            size_t next_a = normalised_count(c, na), next_b = normalised_count(d, na);
            uint64_t *old_a = a, *old_b = b;
            a = c;
            b = d;
            c = old_a;
            d = old_b;
            na = next_a;
            nb = next_b;
        } else {
            size_t rest;
            if (na >= NUMZ_HGCD_DISPATCH_WORDS && nb >= 128 && na - nb >= 64)
                (void)numz_divide_recursive(d, c, a, na, b, nb, workspace + 6 * stride, &rest);
            else
                (void)numz_divide_magnitudes(d, c, a, na, b, nb, division, &rest);
            uint64_t *old_a = a;
            a = b;
            b = c;
            c = old_a;
            na = nb;
            nb = rest;
        }
    }
    if (nb) {
        output[0] = numz_gcd_span_word(a, na, b[0]);
        return numz_gcd_restore_common(output, output, 1, common_words, common_bits);
    }
    return numz_gcd_restore_common(output, a, na, common_words, common_bits);
}
