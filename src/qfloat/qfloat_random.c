/**
 * @file qfloat_random.c
 * @brief Full-width uniform random construction of double-double real values.
 *
 * Converts two independent 53-bit binary fractions into an exact, normalised 106-bit sample in [0, 1).
 * The existing libsodium source supplies random bytes and automatic seeding; no mutable MARS generator state
 * or decimal parsing is involved. Configurable multiprecision sampling belongs to the number module.
 */

#include <stdint.h>
#include <sodium.h>

#include "qfloat-t.h"

/* Combine two exact binary fractions without losing their lower 53 random bits. */
qfloat_t qf_rand(void)
{
    if (sodium_init() < 0)
        return QF_NAN;
    uint64_t words[2];
    randombytes_buf(words, sizeof words);
    double high = (double)(words[0] >> 11) * 0x1p-53;
    double low = (double)(words[1] >> 11) * 0x1p-106;
    return qf_inline_renorm(high, low);
}
