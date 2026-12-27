/**
 * @file numz_modular_secure.c
 * @brief Fixed-width masked Montgomery exponentiation for positive secret exponents.
 *
 * Fixed windows share full-width Montgomery powers, selecting each power by a
 * complete masked scan with no exponent-dependent branch or indexed lookup.
 * Public input widths and initial base reduction may affect setup time. This experimental path
 * has no independent side-channel certification. No external engine is used.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_MODULAR_INTERNAL_ACCESS
#include "numz_modular.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"

static void multiply_mod_general(uint64_t *out, const uint64_t *a, const uint64_t *b,
                         const uint64_t *modulus, size_t count, uint64_t inverse, uint64_t *temporary)
{
    memset(temporary, 0, (count + 2) * sizeof(*temporary));
    for (size_t i = 0; i < count; ++i) {
        uint64_t carry = 0;
        for (size_t j = 0; j < count; ++j) {
            unsigned __int128 sum = (unsigned __int128)a[j] * b[i] + temporary[j] + carry;
            temporary[j] = (uint64_t)sum;
            carry = (uint64_t)(sum >> 64);
        }
        unsigned __int128 top = (unsigned __int128)temporary[count] + carry;
        temporary[count] = (uint64_t)top;
        temporary[count + 1] += (uint64_t)(top >> 64);
        uint64_t multiplier = temporary[0] * inverse;
        unsigned __int128 low = (unsigned __int128)multiplier * modulus[0] + temporary[0];
        carry = (uint64_t)(low >> 64);
        for (size_t j = 1; j < count; ++j) {
            unsigned __int128 sum = (unsigned __int128)multiplier * modulus[j] + temporary[j] + carry;
            temporary[j - 1] = (uint64_t)sum;
            carry = (uint64_t)(sum >> 64);
        }
        top = (unsigned __int128)temporary[count] + carry;
        temporary[count - 1] = (uint64_t)top;
        temporary[count] = temporary[count + 1] + (uint64_t)(top >> 64);
        temporary[count + 1] = 0;
    }
    uint64_t borrow = 0;
    for (size_t i = 0; i < count; ++i) {
        unsigned __int128 subtrahend = (unsigned __int128)modulus[i] + borrow;
        out[i] = temporary[i] - (uint64_t)subtrahend;
        borrow = (unsigned __int128)temporary[i] < subtrahend;
    }
    uint64_t mask = 0 - ((temporary[count] != 0) | (borrow ^ 1));
    for (size_t i = 0; i < count; ++i)
        out[i] = (out[i] & mask) | (temporary[i] & ~mask);
}

static void multiply_mod_word(uint64_t *out, const uint64_t *a, const uint64_t *b,
                              const uint64_t *modulus, size_t count, uint64_t inverse, uint64_t *temporary)
{
    (void)count;
    (void)temporary;
    unsigned __int128 product = (unsigned __int128)a[0] * b[0];
    unsigned __int128 correction = (unsigned __int128)((uint64_t)product * inverse) * modulus[0];
    unsigned __int128 sum = (product >> 64) + (correction >> 64) + ((uint64_t)product != 0);
    uint64_t residue = (uint64_t)sum, reduced = residue - modulus[0];
    uint64_t mask = 0 - (((sum >> 64) != 0) | (residue >= modulus[0]));
    out[0] = (reduced & mask) | (residue & ~mask);
}

static void multiply_mod_pair(uint64_t *out, const uint64_t *a, const uint64_t *b,
                              const uint64_t *modulus, size_t count, uint64_t inverse, uint64_t *temporary)
{
    (void)count;
    (void)temporary;
    numz_montgomery_pair(out, a, b, modulus, inverse);
}

static void multiply_mod_four(uint64_t *out, const uint64_t *a, const uint64_t *b,
                              const uint64_t *modulus, size_t count, uint64_t inverse, uint64_t *temporary)
{
    (void)count;
    multiply_mod_general(out, a, b, modulus, 4, inverse, temporary);
}

static void multiply_mod_eight(uint64_t *out, const uint64_t *a, const uint64_t *b,
                               const uint64_t *modulus, size_t count, uint64_t inverse, uint64_t *temporary)
{
    (void)count;
    multiply_mod_general(out, a, b, modulus, 8, inverse, temporary);
}

/* Fixed-width symmetric squares share the masked reducer, preserving every leading zero word. */
static void square_mod_full(uint64_t *out, const uint64_t *a, const uint64_t *b,
                            const uint64_t *modulus, size_t count, uint64_t inverse, uint64_t *temporary)
{
    (void)b;
    numz_words_square(temporary, a, count);
    temporary[2 * count] = 0;
    numz_montgomery_reduce(out, temporary, modulus, count, inverse);
}

static number_t scaled_residue(number_t value, long shift, number_t modulus)
{
    number_t shifted = number_shl_floor(value, shift), residue = num_mod(shifted, modulus);
    num_destroy(&shifted);
    return residue;
}

static unsigned window_digit(const uint64_t *exponent, size_t offset, unsigned width)
{
    uint64_t value = exponent[offset / 64] >> (offset % 64);
    if (offset % 64 > 64 - width)
        value |= exponent[offset / 64 + 1] << (64 - offset % 64);
    return (unsigned)value & ((1u << width) - 1);
}

/* Keep full public modulus width throughout the secret-bit schedule and wipe scratch after capture. */
number_t num_powmod_sec(number_t base, number_t exponent, number_t modulus)
{
    if (!num_integer_storage(base) || !num_integer_storage(exponent) || num_sign(exponent) <= 0 ||
        !num_integer_storage(modulus) || num_sign(modulus) <= 0 || !num_test_bit(modulus, 0)) {
        errno = EDOM;
        return (number_t){0};
    }
    if (num_is_one(modulus))
        return num_new();
    size_t bits = num_bit_length(exponent);
    size_t count = num_word_count(&modulus), en = num_word_count(&exponent), limit = SIZE_MAX / sizeof(uint64_t);
    unsigned width = bits >= 1024 || (bits >= 256 && count >= 4) ? 4 : bits >= 64 ? 3 : bits >= 8 ? 2 : 1;
    unsigned entries = 1u << width;
    size_t extra = count == 4 || count == 8 ? count : 0;
    if (count > LONG_MAX / 64 || en > limit - 2 || count > (limit - en - 2) / (6 + entries + (extra != 0))) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t words = (6 + entries) * count + 2 + en + extra;
    uint64_t *storage = calloc(words, sizeof(*storage));
    if (!storage)
        return (number_t){0};
    uint64_t *m = storage, *b = m + count, *result = b + count, *square = result + count;
    uint64_t *product = square + count, *temporary = product + count, *e = temporary + count + extra + 2;
    uint64_t *powers = e + en;
    number_t reduced = num_mod(base, modulus), one = num_create_from_long(1);
    number_t scaled = scaled_residue(reduced, (long)(count * 64), modulus);
    number_t identity = scaled_residue(one, (long)(count * 64), modulus);
    num_destroy(&reduced);
    num_destroy(&one);
    if (!num_is_valid(scaled) || !num_is_valid(identity)) {
        num_destroy(&scaled);
        num_destroy(&identity);
        free(storage);
        return (number_t){0};
    }
    for (size_t i = 0; i < count; ++i) {
        m[i] = num_word(&modulus, i);
        b[i] = num_word(&scaled, i);
        result[i] = num_word(&identity, i);
    }
    num_destroy(&scaled);
    num_destroy(&identity);
    for (size_t i = 0; i < en; ++i)
        e[i] = num_word(&exponent, i);
    uint64_t inverse = 1;
    for (unsigned i = 0; i < 6; ++i)
        inverse *= 2 - m[0] * inverse;
    inverse = 0 - inverse;
    static void (*const products[9])(uint64_t *, const uint64_t *, const uint64_t *, const uint64_t *,
                                     size_t, uint64_t, uint64_t *) = {
        [0] = multiply_mod_general,
        [1] = multiply_mod_word,
        [2] = multiply_mod_pair,
        [3] = multiply_mod_general,
        [4] = multiply_mod_four,
        [5] = multiply_mod_general,
        [6] = multiply_mod_general,
        [7] = multiply_mod_general,
        [8] = multiply_mod_eight
    };
    void (*multiply_mod)(uint64_t *, const uint64_t *, const uint64_t *, const uint64_t *, size_t,
                         uint64_t, uint64_t *) = products[count <= 8 ? count : 0];
    void (*square_mod)(uint64_t *, const uint64_t *, const uint64_t *, const uint64_t *, size_t,
                       uint64_t, uint64_t *) = extra ? square_mod_full : multiply_mod;
    memcpy(powers, result, count * sizeof(*powers));
    memcpy(powers + count, b, count * sizeof(*powers));
    for (unsigned entry = 2; entry < entries; entry += 2) {
        square_mod(powers + (size_t)entry * count, powers + (size_t)(entry / 2) * count,
                   powers + (size_t)(entry / 2) * count, m, count, inverse, temporary);
        multiply_mod(powers + (size_t)(entry + 1) * count, powers + (size_t)entry * count,
                     b, m, count, inverse, temporary);
    }
    unsigned take = (unsigned)((bits - 1) % width + 1);
    bits -= take;
    unsigned digit = window_digit(e, bits, take);
    numz_montgomery_select(result, powers, count, entries, digit);
    while (bits) {
        for (unsigned i = 0; i < width; ++i)
            square_mod(result, result, result, m, count, inverse, temporary);
        bits -= width;
        digit = window_digit(e, bits, width);
        numz_montgomery_select(product, powers, count, entries, digit);
        multiply_mod(result, result, product, m, count, inverse, temporary);
    }
    memset(b, 0, count * sizeof(*b));
    b[0] = 1;
    multiply_mod(square, result, b, m, count, inverse, temporary);
    number_t output = num_integer_from_words(square, count, false);
    volatile uint64_t *wipe = storage;
    for (size_t i = 0; i < words; ++i)
        wipe[i] = 0;
    free(storage);
    return output;
}
