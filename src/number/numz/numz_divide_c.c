/**
 * @file numz_divide_c.c
 * @brief Portable quotient, cancellation and remainder kernels.
 *
 * The C backend supplies the complete division kernel family in this unit.
 * Native builds select the corresponding assembly entries instead. All
 * inputs are borrowed spans; scratch and quotient contracts remain private.
 */
#include <stdbool.h>
#include <stdint.h>

#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"

/*
 * Independent C fallback for bounded two-word quotient estimates.
 *
 * Normalised multiword division proves that the numerator's upper word is
 * below the non-zero divisor. Unsigned 128-bit division therefore returns a
 * one-word quotient and its exact remainder.
 */
/* Return both scalar results without allocating or retaining any storage. */
numz_digit_division_t numz_divide_digit(uint64_t high, uint64_t low, uint64_t divisor)
{
    __uint128_t pair = ((__uint128_t)high << 64) | low;
    return (numz_digit_division_t){(uint64_t)(pair / divisor), (uint64_t)(pair % divisor)};
}

/* One loop retains the remainder and supports exact aliasing without any numerical owner. */
uint64_t num_integer_divide_word_span(uint64_t *quotient, const uint64_t *dividend, size_t count, uint64_t divisor)
{
    if (count >= 3 && divisor - 2 <= 65533)
        return numz_divide_small_span(quotient, dividend, count, divisor);
    uint64_t remainder = 0;
    if (count && dividend[count - 1] < divisor) {
        --count;
        remainder = dividend[count];
        quotient[count] = 0;
    }
    for (size_t i = count; i-- > 0;) {
        unsigned __int128 pair = ((unsigned __int128)remainder << 64) | dividend[i];
        quotient[i] = (uint64_t)(pair / divisor);
        remainder = (uint64_t)(pair % divisor);
    }
    return remainder;
}

/*
 * Portable exact preparation for the shared two-digit division loop.
 *
 * Consume any odd leading digit using the original divisor, before normalising
 * the remaining even span. Construct the exact three-digit reciprocal with
 * unsigned 128-bit arithmetic and exact near-word/repeated-digit shortcuts,
 * then lend its immutable parameters to the common reduction loop. No storage
 * is allocated or retained. The selected native backend implements this complete
 * preparation function separately in assembly.
 */
/* Prepare exact numerical parameters and consume the borrowed unread span. */
numz_word_division_t numz_divide_word_pairs(uint64_t *output, const uint64_t *input, size_t count,
                                           uint64_t divisor, size_t remaining_count, uint64_t prefix)
{
    if (remaining_count & 1) {
        --remaining_count;
        __uint128_t pair = ((__uint128_t)prefix << 64) | input[remaining_count];
        output[remaining_count] = (uint64_t)(pair / divisor);
        prefix = (uint64_t)(pair % divisor);
    }
    if (!remaining_count) {
        numz_word_division_t result = {count ? count - (output[count - 1] == 0) : 0, prefix};
        return result;
    }
    unsigned shift = (unsigned)__builtin_clzll(divisor);
    uint64_t d = divisor << shift;
    uint64_t distance = -d;
    uint64_t inverse_high, rest;
    if (distance <= UINT32_MAX) {
        /* (B^2-1)=(B-distance)(B+distance)+(distance^2-1), with remainder<D. */
        inverse_high = distance;
        rest = distance * distance - 1;
    } else {
        __uint128_t wide = ((__uint128_t)~d << 64) | UINT64_MAX;
        inverse_high = (uint64_t)(wide / d);
        rest = (uint64_t)(wide % d);
    }
    uint64_t inverse_low = inverse_high;
    /* remainder=B-D-1 gives v*D=(B-1)*(B-D), hence
     * (B^2+v*B+v)*D=B^3-(B-D), with the same valid remainder. */
    if (rest != ~d) {
        __uint128_t wide = ((__uint128_t)rest << 64) | UINT64_MAX;
        inverse_low = (uint64_t)(wide / d);
    }
    numz_word_reciprocal_t reciprocal = {d, inverse_high, inverse_low, shift};
    return numz_divide_prepared_pairs(output, input, count, remaining_count, prefix, &reciprocal);
}

/*
 * Independent C quotient correction and multiply/subtract loop for normalised integer division.
 *
 * This selected fallback consumes the owner's scratch dividend in place and
 * writes its quotient. Bounded scalar division supplies trial digits; exact
 * product comparisons and add-back establish each final digit. It owns no
 * numerical values and allocates no storage.
 */
/* Correct a two-word estimate, subtract its complete product, and add back
 * one divisor only if the subtraction proves that estimate was still too high. */
void numz_divide_normalised(uint64_t *quotient, uint64_t *u, size_t dividend_count,
                              const uint64_t *v, size_t divisor_count)
{
    size_t n = divisor_count;
    for (size_t offset = dividend_count - n + 1; offset; --offset) {
        size_t j = offset - 1;
        uint64_t guess;
        __uint128_t residual;
        if (u[j + n] == v[n - 1]) {
            guess = UINT64_MAX;
            residual = (__uint128_t)u[j + n - 1] + v[n - 1];
        } else {
            numz_digit_division_t trial = numz_divide_digit(u[j + n], u[j + n - 1], v[n - 1]);
            guess = trial.quotient;
            residual = trial.remainder;
        }
        while (residual <= UINT64_MAX &&
               (__uint128_t)guess * v[n - 2] > (residual << 64) + u[j + n - 2]) {
            --guess;
            residual += v[n - 1];
        }
        uint64_t borrow = 0;
        for (size_t i = 0; i < n; ++i) {
            __uint128_t product = (__uint128_t)guess * v[i] + borrow;
            uint64_t low = (uint64_t)product;
            uint64_t old = u[j + i];
            u[j + i] = old - low;
            borrow = (uint64_t)(product >> 64) + (old < low);
        }
        bool overestimated = u[j + n] < borrow;
        u[j + n] -= borrow;
        if (overestimated) {
            --guess;
            uint64_t carry = 0;
            for (size_t i = 0; i < n; ++i) {
                __uint128_t sum = (__uint128_t)u[j + i] + v[i] + carry;
                u[j + i] = (uint64_t)sum;
                carry = (uint64_t)(sum >> 64);
            }
            u[j + n] += carry;
        }
        quotient[j] = guess;
    }
}

/* Capture each unread lower digit before its quotient can overwrite it. */
size_t numz_divide_pair_words(uint64_t *quotient, uint64_t *remainder, const uint64_t *input,
                               size_t count, unsigned __int128 divisor)
{
    unsigned shift = (unsigned)__builtin_clzll((uint64_t)(divisor >> 64));
    unsigned __int128 d = divisor << shift;
    uint64_t high = (uint64_t)(d >> 64), low = (uint64_t)d;
    uint64_t top = input[count - 1];
    unsigned __int128 residue = (unsigned __int128)(shift ? top >> (64 - shift) : 0) << 64;
    residue |= (top << shift) | (shift ? input[count - 2] >> (64 - shift) : 0);
    for (size_t i = count - 1; i-- > 0;) {
        uint64_t digit = input[i] << shift;
        if (shift && i)
            digit |= input[i - 1] >> (64 - shift);
        uint64_t upper = (uint64_t)(residue >> 64), middle = (uint64_t)residue, q;
        unsigned __int128 rest;
        if (!upper) {
            residue = (residue << 64) | digit;
            q = residue >= d;
            if (q)
                residue -= d;
        } else {
            if (upper == high) {
                q = UINT64_MAX;
                rest = (unsigned __int128)middle + high;
            } else {
                numz_digit_division_t trial = numz_divide_digit(upper, middle, high);
                q = trial.quotient;
                rest = trial.remainder;
            }
            while (rest <= UINT64_MAX && (unsigned __int128)q * low > (rest << 64) + digit) {
                --q;
                rest += high;
            }
            residue = (rest << 64) + digit - (unsigned __int128)q * low;
        }
        quotient[i] = q;
    }
    residue >>= shift;
    remainder[0] = (uint64_t)residue;
    remainder[1] = (uint64_t)(residue >> 64);
    return count - 1 - (quotient[count - 2] == 0);
}

/*
 * Portable low-word cancellation with a complete exact-divisibility check.
 *
 * The inverse of the odd low divisor word supplies each quotient digit. The
 * caller lends mutable numerator scratch with a zero high word. Remaining
 * high digits certify exactness; no persistent owner or allocation is needed.
 * When every quotient digit precedes the first high carry, consumed words hold
 * those carries until one shared fixed-width subtraction completes the residue.
 */
/* Cancelled low words need no stores; their first product supplies only the next carry. */
void numz_divide_low_odd(uint64_t *quotient, uint64_t *dividend, size_t count,
                         const uint64_t *divisor, uint64_t inverse)
{
    for (size_t i = 0; i < count; ++i) {
        uint64_t digit = dividend[i] * inverse;
        quotient[i] = digit;
        if (i + 1 == count)
            break;
        uint64_t carry = (uint64_t)(((unsigned __int128)digit * divisor[0]) >> 64);
        for (size_t j = 1; j < count - i; ++j) {
            unsigned __int128 product = (unsigned __int128)digit * divisor[j] + carry;
            uint64_t before = dividend[i + j];
            dividend[i + j] = before - (uint64_t)product;
            carry = (uint64_t)(product >> 64) + (before < (uint64_t)product);
        }
    }
}

/* Consume mutable scratch and retain only the exact significant quotient length. */
size_t numz_divide_cancel(uint64_t *quotient, uint64_t *dividend, size_t dividend_count,
                          const uint64_t *divisor, size_t divisor_count, uint64_t inverse)
{
    size_t count = dividend_count - divisor_count + 1;
    quotient[count - 1] = 0;
    if (dividend[dividend_count - 1] < divisor[divisor_count - 1])
        --count;
    bool deferred = count <= divisor_count;
    for (size_t i = 0; i < count; ++i) {
        uint64_t digit = dividend[i] * inverse;
        uint64_t carry = (uint64_t)(((unsigned __int128)digit * divisor[0]) >> 64);
        quotient[i] = digit;
        for (size_t j = 1; j < divisor_count; ++j) {
            unsigned __int128 product = (unsigned __int128)digit * divisor[j] + carry;
            uint64_t before = dividend[i + j];
            dividend[i + j] = before - (uint64_t)product;
            carry = (uint64_t)(product >> 64) + (before < (uint64_t)product);
        }
        if (deferred) {
            dividend[i] = carry;
            continue;
        }
        size_t end = i + divisor_count;
        uint64_t before = dividend[end];
        dividend[end] = before - carry;
        bool borrow = before < carry;
        while (borrow && ++end <= dividend_count) {
            before = dividend[end];
            dividend[end] = before - 1;
            borrow = before == 0;
        }
    }
    if (deferred) {
        uint64_t borrow = numz_words_sub_inplace(dividend + divisor_count, dividend, count);
        size_t end = divisor_count + count;
        while (borrow && end <= dividend_count) {
            uint64_t before = dividend[end];
            dividend[end++] = before - 1;
            borrow = before == 0;
        }
        if (borrow)
            return 0;
    }
    uint64_t residue = 0;
    for (size_t i = count; i <= dividend_count; ++i)
        residue |= dividend[i];
    if (residue)
        return 0;
    while (count && !quotient[count - 1])
        --count;
    return count;
}

/*
 * Independent exact word remainder with four-word radix-power folding.
 *
 * Five residues of powers of the word radix replace serial long division in
 * each four-word block. A bounded third accumulator word is folded explicitly,
 * so full-width divisors are supported without an approximate quotient or loss
 * of carry bits. Fixed divisors supply those residues directly to the shared
 * block loop, avoiding setup even for short spans. No storage is owned.
 */
/* Retain the carry beyond the unsigned double word independently of its low part. */
static unsigned add_product(unsigned __int128 *sum, uint64_t left, uint64_t right)
{
    unsigned __int128 before = *sum;
    *sum += (unsigned __int128)left * right;
    return *sum < before;
}

static uint64_t short_remainder(const uint64_t *words, size_t count, uint64_t divisor)
{
    uint64_t remainder = 0;
    for (size_t i = count; i-- > 0;)
        remainder = (uint64_t)((((unsigned __int128)remainder << 64) | words[i]) % divisor);
    return remainder;
}

/* Fixed-divisor callers share the ordinary block loop without rebuilding radix residues. */
uint64_t numz_remainder_folded_words(const uint64_t *words, size_t count, uint64_t divisor,
                                    const uint64_t power[5])
{
    if (divisor == 1)
        return 0;
    if (count < 4)
        return short_remainder(words, count, divisor);
    size_t tail = count % 4;
    unsigned __int128 accumulator = 0;
    for (size_t i = count; i-- > count - tail;)
        accumulator = ((accumulator << 64) | words[i]) % divisor;
    count -= tail;
    while (count) {
        count -= 4;
        unsigned __int128 next = words[count];
        unsigned high = add_product(&next, words[count + 1], power[0]);
        high += add_product(&next, words[count + 2], power[1]);
        high += add_product(&next, words[count + 3], power[2]);
        high += add_product(&next, (uint64_t)accumulator, power[3]);
        high += add_product(&next, (uint64_t)(accumulator >> 64), power[4]);
        while (high) {
            unsigned __int128 before = next;
            next += (unsigned __int128)high * power[1];
            high = next < before;
        }
        accumulator = next;
    }
    return (uint64_t)(accumulator % divisor);
}

/* Replace radix powers by exact residues, then divide only the final double word. */
uint64_t numz_remainder_word(const uint64_t *words, size_t count, uint64_t divisor)
{
    if (divisor == 1)
        return 0;
    if (count < 12)
        return short_remainder(words, count, divisor);
    uint64_t power[5], residue = 1;
    for (size_t i = 0; i < 5; ++i) {
        residue = (uint64_t)(((unsigned __int128)residue << 64) % divisor);
        power[i] = residue;
    }
    return numz_remainder_folded_words(words, count, divisor, power);
}

/*
 * Independent streaming two-word remainders without quotient or dividend storage.
 *
 * Normalised three-word prefixes admit bounded trial-digit correction. Each
 * corrected subtraction retains its two-word remainder in native integers;
 * borrowed input words are read once and never modified. Zero and padded spans
 * need no allocation, workspace or special numerical ownership.
 */
/* A corrected trial digit is exact for a divisor of precisely two words. */
unsigned __int128 numz_remainder_pair(const uint64_t *words, size_t count, unsigned __int128 divisor)
{
    unsigned shift = (unsigned)__builtin_clzll((uint64_t)(divisor >> 64));
    unsigned __int128 normalised = divisor << shift;
    uint64_t high = (uint64_t)(normalised >> 64), low = (uint64_t)normalised;
    unsigned __int128 residue = count && shift ? words[count - 1] >> (64 - shift) : 0;
    for (size_t i = count; i-- > 0;) {
        uint64_t digit = words[i] << shift;
        if (shift && i)
            digit |= words[i - 1] >> (64 - shift);
        uint64_t upper = (uint64_t)(residue >> 64), middle = (uint64_t)residue, quotient;
        unsigned __int128 rest;
        if (upper == high) {
            quotient = UINT64_MAX;
            rest = (unsigned __int128)middle + high;
        } else if (!upper && middle < high) {
            residue = (residue << 64) | digit;
            continue;
        } else {
            numz_digit_division_t trial = numz_divide_digit(upper, middle, high);
            quotient = trial.quotient;
            rest = trial.remainder;
        }
        while (rest <= UINT64_MAX && (unsigned __int128)quotient * low > (rest << 64) + digit) {
            --quotient;
            rest += high;
        }
        residue = (rest << 64) + digit - (unsigned __int128)quotient * low;
    }
    return residue >> shift;
}
