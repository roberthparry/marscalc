/**
 * @file numf_convert.c
 * @brief Allocation-free exact dyadic residuals for native double-double interchange.
 *
 * A supplied nearest leading double partitions the original integer significand. Its exact lower
 * tail, or the corresponding two's complement after rounding upwards, stays borrowed. Only the
 * leading 64 residual bits and a proved sticky bit enter the shared binary64 encoder. Sparse tails
 * retain their actual scale rather than being rounded to a fixed 106-bit approximation first.
 */
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "qfloat-t.h"
#include "number-t.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"

typedef struct {
    const uint64_t *words;
    size_t count;
    size_t first;
    uint64_t mask;
    bool complement;
} residual_t;

static uint64_t residual_word(const residual_t *source, size_t index)
{
    uint64_t word = source->words[index];
    if (source->complement) word = index < source->first ? 0 : index == source->first ? -word : ~word;
    return index + 1 == source->count ? word & source->mask : word;
}

/* The caller has already rounded the complete input, so its low component is the exact subtraction residual. */
qfloat_t numf_view_to_qfloat(const numf_view_t *source, double high)
{
    qfloat_t result = {high, 0};
    if (!isfinite(high) || !source->count) return result;
    if (!high) { result.lo = high; return result; }
    int64_t high_scale;
    bool high_negative;
    uint64_t high_word = numf_double_parts(high, &high_scale, &high_negative);
    /* A non-zero finite leading result bounds this difference by the source significand length. */
    size_t dropped = (size_t)(high_scale - source->scale);
    if (!dropped) return result;
    size_t count = dropped / 64 + (dropped % 64 != 0);
    size_t prefix_index = dropped / 64;
    unsigned prefix_shift = dropped % 64;
    uint64_t prefix = prefix_index < source->count ? source->words[prefix_index] >> prefix_shift : 0;
    if (prefix_shift && prefix_index + 1 < source->count)
        prefix |= source->words[prefix_index + 1] << (64 - prefix_shift);
    residual_t tail = {.words = source->words, .count = count, .complement = prefix < high_word,
                        .mask = prefix_shift ? (UINT64_C(1) << prefix_shift) - 1 : UINT64_MAX};
    /* Establish the first retained bit once. Canonical finite inputs normally settle this at word zero. */
    while (tail.first < count && !source->words[tail.first]) ++tail.first;
    if (tail.first == count) return result;
    size_t low = tail.first * 64 + (unsigned)__builtin_ctzll(source->words[tail.first]);
    if (low >= dropped) return result;
    /* Finding the remaining leading word necessarily inspects a sparse cancelled prefix, bounded by count. */
    size_t significant = count;
    while (significant && !residual_word(&tail, significant - 1)) --significant;
    if (!significant) return result;
    uint64_t top = residual_word(&tail, significant - 1);
    size_t bits = (significant - 1) * 64 + 64 - (unsigned)__builtin_clzll(top);
    size_t removed = bits > 64 ? bits - 64 : 0;
    size_t index = removed / 64;
    unsigned shift = removed % 64;
    uint64_t magnitude = residual_word(&tail, index) >> shift;
    if (shift && index + 1 < significant)
        magnitude |= residual_word(&tail, index + 1) << (64 - shift);
    /* More than eleven discarded guard positions separate this jammed bit from binary64's decision. */
    if (low < removed) magnitude |= 1;
    unsigned trailing = (unsigned)__builtin_ctzll(magnitude);
    magnitude >>= trailing;
    int64_t scale = source->scale + (int64_t)removed + trailing;
    result.lo = numf_word_to_double(magnitude, scale, source->negative != tail.complement);
    return result;
}
