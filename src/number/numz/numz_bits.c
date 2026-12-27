/**
 * @file numz_bits.c
 * @brief Borrowed signed logical operations and dense two-complement helpers.
 *
 * Sign/magnitude and transient dense spans share exact normalisation
 * contracts. Selected native callbacks remain independent assembly
 * entries; portable fallbacks allocate no persistent numerical owners.
 */
#include <string.h>

#define MARS_NUMZ_BITS_INTERNAL_ACCESS
#include "numz_bits.h"

/**
 * @brief Form the xor negative logical magnitude for arbitrary input widths.
 * @param output Disjoint writable max(na,nb)-word result; never retained.
 * @param left Borrowed first magnitude, positive for mixed signs and negative otherwise; unchanged.
 * @param na Significant first magnitude words; may be zero only for a positive operand.
 * @param right Borrowed non-empty negative magnitude, unchanged and allowed to equal left.
 * @param nb Significant second magnitude words; inputs need only their significant readable words.
 * @return Normalised result length with its sign supplied by the owning plan; no allocation or failure.
 * Independent outputs are thread-safe. Applications use the public number logical API.
 */
static size_t numz_bitwise_signed_xor_negative(uint64_t *output, const uint64_t *left, size_t na,
                                     const uint64_t *right, size_t nb);

/**
 * @brief Form negative AND negative directly as a negative result magnitude.
 * @param output Disjoint writable count+1-word result, including a possible carry word.
 * @param left Borrowed normalised negative magnitude with a non-zero low word.
 * @param right Borrowed normalised negative magnitude with a non-zero low word; may equal left.
 * @param count Equal positive significant input lengths; neither input is changed or retained.
 * @param right_count Equal to count; supplied separately to share the signed span dispatch signature.
 * @return Significant words; no allocation or failure. Independent outputs are thread-safe.
 */
static size_t numz_bitwise_dense_and_negative(uint64_t *output, const uint64_t *left, size_t count,
                                    const uint64_t *right, size_t right_count);

/**
 * @brief Form negative OR negative directly as a negative result magnitude.
 * @param output Disjoint writable min(count,right_count)-word result.
 * @param left Borrowed negative magnitude prefix with a non-zero low word.
 * @param right Borrowed negative magnitude prefix with a non-zero low word; may equal left.
 * @param count Positive first-prefix length; neither input is changed or retained.
 * @param right_count Positive second-prefix length; digits above the shorter prefix cannot contribute.
 * @return Significant words; no allocation or failure. Independent outputs are thread-safe.
 */
static size_t numz_bitwise_dense_or_negative(uint64_t *output, const uint64_t *left, size_t count,
                                    const uint64_t *right, size_t right_count);

/**
 * @brief Form positive XOR negative directly as a negative result magnitude.
 * @param output Disjoint writable count+1-word result, including a possible carry word.
 * @param positive Borrowed normalised positive magnitude.
 * @param negative Borrowed normalised negative magnitude with a non-zero low word.
 * @param count Equal positive significant input lengths; inputs remain unchanged and may share storage.
 * @param right_count Equal to count; supplied separately to share the signed span dispatch signature.
 * @return Significant words; no allocation, failure or retained storage. Independent outputs are thread-safe.
 */
static size_t numz_bitwise_dense_xor_mixed(uint64_t *output, const uint64_t *positive, size_t count,
                                    const uint64_t *negative, size_t right_count);

/**
 * @brief Form negative XOR negative directly as a non-negative magnitude.
 * @param output Disjoint writable count-word result, permitted to become zero.
 * @param left Borrowed normalised negative magnitude with a non-zero low word.
 * @param right Borrowed normalised negative magnitude with a non-zero low word; may equal left.
 * @param count Equal positive significant input lengths; neither input is changed or retained.
 * @param right_count Equal to count; supplied separately to share the signed span dispatch signature.
 * @return Significant words; no allocation or failure. Independent outputs are thread-safe.
 */
static size_t numz_bitwise_dense_xor_negative(uint64_t *output, const uint64_t *left, size_t count,
                                    const uint64_t *right, size_t right_count);
/*
 * Direct-output logical kernels for positive and unbounded negative integer spans.
 *
 * Positive inputs use ordinary word operations and a single tail copy. Negative
 * inputs select a sign-specific identity and decrement only their low zero prefix.
 * Ordinary word loops handle the remaining spans without per-word sign extension
 * or bounds decisions. Every result span remains owned by its caller.
 */
static size_t normalised_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

/* Fill a non-negative conjunction without allocating or retaining any span. */
#if !defined(MARS_NUMZ_BITS_POSITIVE_NATIVE)
size_t numz_bitwise_positive_and(uint64_t *restrict output, const uint64_t *left, size_t na,
                                 const uint64_t *right, size_t nb)
{
    size_t count = na < nb ? na : nb;
    for (size_t i = 0; i < count; ++i)
        output[i] = left[i] & right[i];
    return normalised_count(output, count);
}
#endif

/* A normalised input's highest set bit survives OR, so the larger count is already exact. */
#if !defined(MARS_NUMZ_BITS_POSITIVE_NATIVE)
size_t numz_bitwise_positive_or(uint64_t *restrict output, const uint64_t *left, size_t na,
                                const uint64_t *right, size_t nb)
{
    size_t common = na < nb ? na : nb, count = na > nb ? na : nb;
    for (size_t i = 0; i < common; ++i)
        output[i] = left[i] | right[i];
    if (common < count) {
        const uint64_t *tail = na > nb ? left : right;
        memcpy(output + common, tail + common, (count - common) * sizeof(*output));
    }
    return count;
}
#endif

/* Fill a non-negative exclusive disjunction, trimming any cancelled leading words. */
#if !defined(MARS_NUMZ_BITS_POSITIVE_NATIVE)
size_t numz_bitwise_positive_xor(uint64_t *restrict output, const uint64_t *left, size_t na,
                                 const uint64_t *right, size_t nb)
{
    size_t common = na < nb ? na : nb, count = na > nb ? na : nb;
    for (size_t i = 0; i < common; ++i)
        output[i] = left[i] ^ right[i];
    if (common < count) {
        const uint64_t *tail = na > nb ? left : right;
        memcpy(output + common, tail + common, (count - common) * sizeof(*output));
    }
    return normalised_count(output, count);
}
#endif

#if defined(MARS_NUMZ_BITS_POSITIVE_NATIVE)
const numz_positive_bit_dispatch_t numz_positive_bit_methods[NUMBER_BITWISE_COUNT] = {
    [NUMBER_BITWISE_AND] = {numz_bitwise_positive_and, numz_bitwise_positive_and_known},
    [NUMBER_BITWISE_OR]  = {numz_bitwise_positive_or,  numz_bitwise_positive_or_known },
    [NUMBER_BITWISE_XOR] = {numz_bitwise_positive_xor, numz_bitwise_positive_xor_known},
};
_Static_assert(sizeof(numz_positive_bit_dispatch_t) == 16 &&
               offsetof(numz_positive_bit_dispatch_t, equal_known) == 8, "Native positive logical columns");
#else
const numz_positive_bit_dispatch_t numz_positive_bit_methods[NUMBER_BITWISE_COUNT] = {
    [NUMBER_BITWISE_AND] = {numz_bitwise_positive_and, numz_bitwise_positive_and},
    [NUMBER_BITWISE_OR]  = {numz_bitwise_positive_or,  numz_bitwise_positive_or },
    [NUMBER_BITWISE_XOR] = {numz_bitwise_positive_xor, numz_bitwise_positive_xor},
};
#endif

static size_t first_nonzero(const uint64_t *words)
{
    size_t first = 0;
    while (!words[first])
        ++first;
    return first;
}

#if !defined(MARS_NUMZ_BITS_SIGNED_NATIVE)
/* Above a positive input's end, complementing its zero extension supplies all-one words. */
static void mixed_prefix(uint64_t *output, const uint64_t *positive, size_t count, size_t prefix)
{
    size_t common = count < prefix ? count : prefix;
    for (size_t i = 0; i < common; ++i)
        output[i] = ~positive[i];
    if (common < prefix)
        memset(output + common, 255, (prefix - common) * sizeof(*output));
}
#endif

#if !defined(MARS_NUMZ_BITS_SIGNED_NATIVE)
static size_t increment_result(uint64_t *output, size_t count)
{
    size_t i = 0;
    while (i < count && ++output[i] == 0)
        ++i;
    if (i == count)
        output[count++] = 1;
    return normalised_count(output, count);
}

/* p & -n = p & ~(n-1); the negative operand supplies the only decrement. */
size_t numz_bitwise_signed_and_mixed(uint64_t *restrict output, const uint64_t *left, size_t na,
                                     const uint64_t *right, size_t nb)
{
    size_t common = na < nb ? na : nb, i = 0;
    while (i < na && !right[i])
        output[i++] = 0;
    if (i < na) {
        output[i] = left[i] & (0 - right[i]);
        for (++i; i < common; ++i)
            output[i] = left[i] & ~right[i];
        if (i < na)
            memcpy(output + i, left + i, (na - i) * sizeof(*output));
    }
    return normalised_count(output, na);
}

/* -a & -b = -(((a-1)|(b-1))+1), with one decrement copied and the other fused into OR. */
size_t numz_bitwise_signed_and_negative(uint64_t *restrict output, const uint64_t *left, size_t na,
                                        const uint64_t *right, size_t nb)
{
    size_t a = first_nonzero(left), b = first_nonzero(right), first = a > b ? a : b;
    size_t common = na < nb ? na : nb, count = na > nb ? na : nb;
    memset(output, 0, first * sizeof(*output));
    uint64_t low_a = first < na ? left[first] - (first == a) : 0;
    uint64_t low_b = first < nb ? right[first] - (first == b) : 0;
    output[first] = low_a | low_b;
    size_t i = first + 1;
    for (; i < common; ++i)
        output[i] = left[i] | right[i];
    if (i < count) {
        const uint64_t *tail = na > nb ? left : right;
        memcpy(output + i, tail + i, (count - i) * sizeof(*output));
    }
    return first + increment_result(output + first, count - first);
}

/* p | -n = -((~p & (n-1))+1), retaining the untouched high negative tail. */
size_t numz_bitwise_signed_or_mixed(uint64_t *restrict output, const uint64_t *left, size_t na,
                                    const uint64_t *right, size_t nb)
{
    size_t first = first_nonzero(right), common = na < nb ? na : nb;
    mixed_prefix(output, left, na, first);
    output[first] = (right[first] - 1) & (first < na ? ~left[first] : UINT64_MAX);
    size_t i = first + 1;
    for (; i < common; ++i)
        output[i] = ~left[i] & right[i];
    if (i < nb)
        memcpy(output + i, right + i, (nb - i) * sizeof(*output));
    return increment_result(output, nb);
}

/* -a | -b = -(((a-1)&(b-1))+1); no digits above the shorter input can contribute. */
size_t numz_bitwise_signed_or_negative(uint64_t *restrict output, const uint64_t *left, size_t na,
                                       const uint64_t *right, size_t nb)
{
    size_t a = first_nonzero(left), b = first_nonzero(right), count = na < nb ? na : nb;
    if (a > b) {
        const uint64_t *swap = left;
        left = right;
        right = swap;
        size_t first = a;
        a = b;
        b = first;
    }
    memset(output, 0, a * sizeof(*output));
    output[a] = a == b ? ((left[a] - 1) & (right[a] - 1)) + 1 : left[a];
    size_t i = a + 1, prefix = b < count ? b : count;
    if (i < prefix) {
        memcpy(output + i, left + i, (prefix - i) * sizeof(*output));
        i = prefix;
    }
    if (a != b && i < count) {
        output[i] = left[i] & (right[i] - 1);
        ++i;
    }
    for (; i < count; ++i)
        output[i] = left[i] & right[i];
    return normalised_count(output, count);
}

/* p ^ -n = -((p ^ (n-1))+1), extending the negative decrement before the positive XOR. */
size_t numz_bitwise_signed_xor_mixed(uint64_t *restrict output, const uint64_t *left, size_t na,
                                     const uint64_t *right, size_t nb)
{
    size_t count = na > nb ? na : nb, common = na < nb ? na : nb, first = first_nonzero(right);
    mixed_prefix(output, left, na, first);
    output[first] = (first < na ? left[first] : 0) ^ (right[first] - 1);
    size_t i = first + 1;
    for (; i < common; ++i)
        output[i] = left[i] ^ right[i];
    if (i < count) {
        const uint64_t *tail = na > nb ? left : right;
        memcpy(output + i, tail + i, (count - i) * sizeof(*output));
    }
    return increment_result(output, count);
}
#endif

/* -a ^ -b = (a-1) ^ (b-1), fusing the second decrement into the low-prefix XOR. */
static size_t numz_bitwise_signed_xor_negative(uint64_t *restrict output, const uint64_t *left, size_t na,
                                        const uint64_t *right, size_t nb)
{
    size_t a = first_nonzero(left), b = first_nonzero(right), count = na > nb ? na : nb;
    size_t common = na < nb ? na : nb;
    if (a > b) {
        const uint64_t *swap = left;
        left = right;
        right = swap;
        size_t size = na;
        na = nb;
        nb = size;
        size_t first = a;
        a = b;
        b = first;
    }
    memset(output, 0, a * sizeof(*output));
    output[a] = a == b ? (left[a] - 1) ^ (right[a] - 1) : 0 - left[a];
    size_t i = a + 1;
    if (a != b) {
        size_t prefix = b < na ? b : na;
        for (; i < prefix; ++i)
            output[i] = ~left[i];
        if (i < b) {
            memset(output + i, 255, (b - i) * sizeof(*output));
            i = b;
        }
        output[b] = (b < na ? left[b] : 0) ^ (right[b] - 1);
        i = b + 1;
    }
    for (; i < common; ++i)
        output[i] = left[i] ^ right[i];
    if (i < count) {
        const uint64_t *tail = na > nb ? left : right;
        memcpy(output + i, tail + i, (count - i) * sizeof(*output));
    }
    return normalised_count(output, count);
}

/* Six register arguments select a complete positive kernel without sign descriptors or a dispatch frame. */
size_t numz_bitwise_positive(uint64_t *output, const uint64_t *left, size_t na,
                              const uint64_t *right, size_t nb, number_bitwise_operation_t operation)
{
    return numz_positive_bit_methods[operation].general(output, left, na, right, nb);
}


/*
 * Sign-specific logical magnitude kernels with non-zero low negative words.
 *
 * Resolve each negative operand's decrement at its first word, then process the
 * remaining equal-length spans with ordinary logical operations. Negative
 * results add one with bounded carry propagation. These borrowed-span methods
 * allocate nothing; the integer owner handles sparse inputs and narrow results.
 */
const numz_dense_bit_plan_t numz_dense_bit_plans[NUMBER_BITWISE_COUNT][3] = {
    [NUMBER_BITWISE_AND] = {
        [0] = {numz_bitwise_dense_and_mixed,     1, false, true , NUMZ_BIT_WIDTH_LEFT,    numz_bitwise_signed_and_mixed},
        [1] = {numz_bitwise_dense_and_mixed,     1, false, false, NUMZ_BIT_WIDTH_LEFT,    numz_bitwise_signed_and_mixed},
        [2] = {numz_bitwise_dense_and_negative, -1, true,  false, NUMZ_BIT_WIDTH_MAXIMUM, numz_bitwise_signed_and_negative},
    },
    [NUMBER_BITWISE_OR] = {
        [0] = {numz_bitwise_dense_or_mixed,     -1, false, true , NUMZ_BIT_WIDTH_RIGHT,   numz_bitwise_signed_or_mixed},
        [1] = {numz_bitwise_dense_or_mixed,     -1, false, false, NUMZ_BIT_WIDTH_RIGHT,   numz_bitwise_signed_or_mixed},
        [2] = {numz_bitwise_dense_or_negative,  -1, false, false, NUMZ_BIT_WIDTH_MINIMUM, numz_bitwise_signed_or_negative},
    },
    [NUMBER_BITWISE_XOR] = {
        [0] = {numz_bitwise_dense_xor_mixed,    -1, true,  true , NUMZ_BIT_WIDTH_MAXIMUM, numz_bitwise_signed_xor_mixed},
        [1] = {numz_bitwise_dense_xor_mixed,    -1, true,  false, NUMZ_BIT_WIDTH_MAXIMUM, numz_bitwise_signed_xor_mixed},
        [2] = {numz_bitwise_dense_xor_negative,  1, false, false, NUMZ_BIT_WIDTH_MAXIMUM, numz_bitwise_signed_xor_negative},
    },
};

#if defined(__x86_64__)
_Static_assert(sizeof(numz_dense_bit_plan_t) == 24 && offsetof(numz_dense_bit_plan_t, sign) == 8 &&
               offsetof(numz_dense_bit_plan_t, extra) == 12 && offsetof(numz_dense_bit_plan_t, reverse) == 13 &&
               offsetof(numz_dense_bit_plan_t, width) == 14 && offsetof(numz_dense_bit_plan_t, general) == 16 &&
               NUMZ_BIT_WIDTH_MAXIMUM == 0 && NUMZ_BIT_WIDTH_LEFT == 1 && NUMZ_BIT_WIDTH_RIGHT == 2 &&
               NUMZ_BIT_WIDTH_MINIMUM == 3,
               "native logical owners share the portable plan layout");
#endif

static size_t dense_normalise(const uint64_t *output, size_t count)
{
    while (count && !output[count - 1])
        --count;
    return count;
}

static size_t dense_increment(uint64_t *output, size_t count)
{
    size_t i = 0;
    while (i < count && ++output[i] == 0)
        ++i;
    if (i == count)
        output[count++] = 1;
    return dense_normalise(output, count);
}

#if !defined(MARS_NUMZ_BITS_SIGNED_NATIVE)
/* p & -n = p & ~(n-1); the decrement terminates in the known non-zero low word. */
size_t numz_bitwise_dense_and_mixed(uint64_t *restrict output, const uint64_t *positive, size_t count,
                                    const uint64_t *negative, size_t right_count)
{
    (void)right_count;
    output[0] = positive[0] & (0 - negative[0]);
    for (size_t i = 1; i < count; ++i)
        output[i] = positive[i] & ~negative[i];
    return dense_normalise(output, count);
}
#endif

/* -a & -b = -(((a-1)|(b-1)) + 1), retaining a possible extra high carry word. */
static size_t numz_bitwise_dense_and_negative(uint64_t *restrict output, const uint64_t *left, size_t count,
                                    const uint64_t *right, size_t right_count)
{
    (void)right_count;
    output[0] = (left[0] - 1) | (right[0] - 1);
    for (size_t i = 1; i < count; ++i)
        output[i] = left[i] | right[i];
    return dense_increment(output, count);
}

/* p | -n = -((~p & (n-1)) + 1); its low increment cannot overflow here. */
#if !defined(MARS_NUMZ_BITS_SIGNED_NATIVE)
size_t numz_bitwise_dense_or_mixed(uint64_t *restrict output, const uint64_t *positive, size_t count,
                                    const uint64_t *negative, size_t right_count)
{
    count = right_count;
    output[0] = (~positive[0] & (negative[0] - 1)) + 1;
    for (size_t i = 1; i < count; ++i)
        output[i] = ~positive[i] & negative[i];
    return dense_normalise(output, count);
}
#endif

/* -a | -b = -(((a-1)&(b-1)) + 1), without materialising either decremented input. */
static size_t numz_bitwise_dense_or_negative(uint64_t *restrict output, const uint64_t *left, size_t count,
                                    const uint64_t *right, size_t right_count)
{
    if (right_count < count)
        count = right_count;
    output[0] = ((left[0] - 1) & (right[0] - 1)) + 1;
    for (size_t i = 1; i < count; ++i)
        output[i] = left[i] & right[i];
    /* Non-zero low input words make the incremented low result non-zero as well. */
    while (!output[count - 1])
        --count;
    return count;
}

/* p ^ -n = -((p ^ (n-1)) + 1), including carry into an additional high word. */
static size_t numz_bitwise_dense_xor_mixed(uint64_t *restrict output, const uint64_t *positive, size_t count,
                                    const uint64_t *negative, size_t right_count)
{
    (void)right_count;
    output[0] = positive[0] ^ (negative[0] - 1);
    for (size_t i = 1; i < count; ++i)
        output[i] = positive[i] ^ negative[i];
    return dense_increment(output, count);
}

/* -a ^ -b = (a-1) ^ (b-1), a non-negative magnitude with ordinary XOR tails. */
static size_t numz_bitwise_dense_xor_negative(uint64_t *restrict output, const uint64_t *left, size_t count,
                                    const uint64_t *right, size_t right_count)
{
    (void)right_count;
    output[0] = (left[0] - 1) ^ (right[0] - 1);
    for (size_t i = 1; i < count; ++i)
        output[i] = left[i] ^ right[i];
    return dense_normalise(output, count);
}
