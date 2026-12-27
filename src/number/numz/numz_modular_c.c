/**
 * @file numz_modular_c.c
 * @brief Portable Montgomery powers, products, reduction and table selection.
 *
 * Word and two-word products retain complete carries. Multiword reduction
 * and selection retain their fixed-width scans. Only the portable backend
 * compiles this family; native equivalents keep their assembly boundaries.
 */
#include <stdint.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_MODULAR_INTERNAL_ACCESS
#include "numz_modular.h"

/*
 * Independent portable word-sized Montgomery powers with arbitrary-width exponents.
 *
 * Exact double-word products retain the possible carry beyond 128 bits during
 * cancellation. The exponent is read directly from borrowed words, keeping
 * every residue native and allocating no intermediate numerical objects.
 */
static uint64_t multiply(uint64_t left, uint64_t right, uint64_t modulus, uint64_t inverse)
{
    unsigned __int128 product = (unsigned __int128)left * right;
    uint64_t factor = (uint64_t)product * inverse;
    unsigned __int128 combined = product + (unsigned __int128)factor * modulus;
    uint64_t residue = (uint64_t)(combined >> 64);
    return combined < product || residue >= modulus ? residue - modulus : residue;
}

/* Perform the entire scalar reduction and exponent traversal without numerical ownership changes. */
uint64_t numz_powmod_word_odd(uint64_t base, const uint64_t *exponent, size_t exponent_count, uint64_t modulus)
{
    if (modulus == 1)
        return 0;
    if (!exponent_count)
        return 1;
    if (!base)
        return 0;
    uint64_t inverse = numz_odd_inverse_bytes[(modulus & 255) / 2];
    for (unsigned i = 0; i < 3; ++i)
        inverse *= 2 - modulus * inverse;
    inverse = 0 - inverse;
    base = numz_divide_digit(base, 0, modulus).remainder;
    uint64_t result = base;
    size_t word = exponent_count - 1;
    unsigned bit = 63 - (unsigned)__builtin_clzll(exponent[word]);
    while (bit || word) {
        if (bit)
            --bit;
        else {
            --word;
            bit = 63;
        }
        result = multiply(result, result, modulus, inverse);
        if ((exponent[word] >> bit) & 1)
            result = multiply(result, base, modulus, inverse);
    }
    return multiply(result, 1, modulus, inverse);
}

/*
 * Independent exact two-word Montgomery multiplication with explicit full-product carries.
 *
 * Two bounded schoolbook rows form the complete four-word product. Two low-word
 * cancellations retain the fifth carry word before one masked final subtraction.
 * Carry propagation visits its whole bounded span, including zero carries.
 * Output may alias either input because publication follows every borrowed read.
 */
/* Preserve the carry beyond 256 bits instead of truncating the intermediate modular sum. */
void numz_montgomery_pair(uint64_t *output, const uint64_t *left, const uint64_t *right,
                           const uint64_t *modulus, uint64_t inverse)
{
    uint64_t product[5] = {0};
    for (size_t i = 0; i < 2; ++i) {
        uint64_t carry = 0;
        for (size_t j = 0; j < 2; ++j) {
            unsigned __int128 next = (unsigned __int128)left[i] * right[j] + product[i + j] + carry;
            product[i + j] = (uint64_t)next;
            carry = (uint64_t)(next >> 64);
        }
        product[i + 2] = carry;
    }
    for (size_t i = 0; i < 2; ++i) {
        uint64_t coefficient = product[i] * inverse, carry = 0;
        for (size_t j = 0; j < 2; ++j) {
            unsigned __int128 next = (unsigned __int128)coefficient * modulus[j] + product[i + j] + carry;
            product[i + j] = (uint64_t)next;
            carry = (uint64_t)(next >> 64);
        }
        size_t position = i + 2;
        unsigned __int128 next = (unsigned __int128)product[position] + carry;
        product[position++] = (uint64_t)next;
        carry = (uint64_t)(next >> 64);
        while (position < 5) {
            uint64_t word = product[position];
            product[position++] = word + carry;
            carry &= word == UINT64_MAX;
        }
    }
    unsigned __int128 residue = ((unsigned __int128)product[3] << 64) | product[2];
    unsigned __int128 divisor = ((unsigned __int128)modulus[1] << 64) | modulus[0];
    unsigned __int128 mask = 0 - (unsigned __int128)((product[4] != 0) | (residue >= divisor));
    residue -= divisor & mask;
    output[0] = (uint64_t)residue;
    output[1] = (uint64_t)(residue >> 64);
}

/* The ordinary representation is the Montgomery product with the unscaled unit. */
void numz_montgomery_pair_exit(uint64_t *output, const uint64_t *residue,
                                const uint64_t *modulus, uint64_t inverse)
{
    static const uint64_t one[2] = {1, 0};
    numz_montgomery_pair(output, residue, one, modulus, inverse);
}

/*
 * Independent exact Montgomery cancellation over caller-owned product spans.
 *
 * Each low word is cancelled by an exact odd-modulus multiple. Completed row
 * carries occupy discarded low words until one final full-width addition.
 * Subtraction and masked selection visit the complete public modulus width.
 * No allocation, owning numerical handle or borrowed layout is involved.
 */
/* Retain the complete public scan and canonical fixed-width row, including zeroes. */
void numz_montgomery_select(uint64_t *output, const uint64_t *powers, size_t count,
                             unsigned entries, unsigned digit)
{
    memset(output, 0, count * sizeof(*output));
    for (unsigned entry = 0; entry < entries; ++entry) {
        uint64_t difference = entry ^ digit;
        uint64_t mask = 0 - ((difference - 1) >> 63);
        for (size_t i = 0; i < count; ++i)
            output[i] |= powers[(size_t)entry * count + i] & mask;
    }
}

/* Preserve the complete carry before normalising the final residue. */
void numz_montgomery_reduce(uint64_t *output, uint64_t *product, const uint64_t *modulus,
                             size_t count, uint64_t inverse)
{
    for (size_t i = 0; i < count; ++i) {
        uint64_t coefficient = product[i] * inverse, carry = 0;
        for (size_t j = 0; j < count; ++j) {
            unsigned __int128 next = (unsigned __int128)coefficient * modulus[j] + product[i + j] + carry;
            product[i + j] = (uint64_t)next;
            carry = (uint64_t)(next >> 64);
        }
        product[i] = carry;
    }
    uint64_t carry = 0;
    for (size_t i = 0; i < count; ++i) {
        unsigned __int128 sum = (unsigned __int128)product[i] + product[count + i] + carry;
        output[i] = (uint64_t)sum;
        carry = (uint64_t)(sum >> 64);
    }
    uint64_t borrow = 0;
    for (size_t i = 0; i < count; ++i) {
        unsigned __int128 subtract = (unsigned __int128)modulus[i] + borrow;
        product[i] = output[i] - (uint64_t)subtract;
        borrow = (unsigned __int128)output[i] < subtract;
    }
    uint64_t mask = 0 - (carry | (borrow ^ 1));
    for (size_t i = 0; i < count; ++i)
        output[i] ^= (output[i] ^ product[i]) & mask;
}

/* One subtraction also bounds a general product below the radix squared, without requiring a canonical residue. */
void numz_montgomery_reduce_relaxed(uint64_t *output, uint64_t *product, const uint64_t *modulus,
                                     size_t count, uint64_t inverse)
{
    numz_montgomery_reduce(output, product, modulus, count, inverse);
}
