/**
 * @file number_random_normal.c
 * @brief Precision-sized uniform draws and exact standard-normal sampling from native random streams.
 *
 * This independent implementation follows Algorithms H, N, B and T in Charles F. F. Karney,
 * "Sampling exactly from the normal distribution", arXiv:1303.6257, sections 2 and 3. Uniform
 * fractions reveal native 64-bit digits only when a comparison requires them. An unbiased bounded
 * integer selector implements T. Accepted digits extend directly to the requested precision; the
 * unobserved positive suffix resolves halfway prefixes without floating-point arithmetic. No
 * logarithm, square root, trigonometric evaluation or retained spare normal is required.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_RANDOM_INTERNAL_ACCESS
#include "number_random.h"

/* Keep distribution sampling separate from stream state, including deterministic reference-byte injection. */
number_t num_rand(void)
{
    size_t precision = num_get_default_prec_bits();
    if (!num_precision_valid(precision)) { errno = EINVAL; return (number_t){0}; }
    num_random_t *random = num_random_automatic_stream();
    if (!random) return (number_t){0};
    size_t count = (precision + 63) / 64;
    uint64_t local[4], *words = count <= 4 ? local : malloc(count * sizeof(*words));
    if (!words) return (number_t){0};
    for (size_t i = 0; i < count; ++i) words[i] = num_random_word(random);
    if (precision % 64) words[count - 1] &= (UINT64_C(1) << (precision % 64)) - 1;
    numf_t *value = numf_from_words(words, count, -(int64_t)precision, false, precision);
    if (words != local) free(words);
    return num_float_publish(value);
}

typedef struct {
    uint64_t local[2];
    uint64_t *extended;
    size_t count;
    size_t capacity;
} fraction_t;

static uint64_t *fraction_words(fraction_t *value)
{
    return value->extended ? value->extended : value->local;
}

/* Prefix equality is rare, but must extend rather than turn a finite-grid tie into a biased trial. */
static bool fraction_extend(fraction_t *value, size_t count, num_random_t *random)
{
    size_t capacity = value->extended ? value->capacity : 2;
    if (count > capacity) {
        if (count > SIZE_MAX / sizeof(uint64_t)) {
            errno = EOVERFLOW;
            return false;
        }
        size_t grown = capacity <= SIZE_MAX / 2 ? capacity * 2 : count;
        if (grown < count || grown > SIZE_MAX / sizeof(uint64_t))
            grown = count;
        bool first_allocation = value->extended == NULL;
        uint64_t *next = realloc(value->extended, grown * sizeof(*next));
        if (!next)
            return false;
        if (first_allocation)
            memcpy(next, value->local, value->count * sizeof(*next));
        value->extended = next;
        value->capacity = grown;
    }
    uint64_t *words = fraction_words(value);
    while (value->count < count)
        words[value->count++] = num_random_word(random);
    return true;
}

/* Both operands retain every revealed digit, including during later comparisons with the same source. */
static int fraction_less(fraction_t *left, fraction_t *right, num_random_t *random)
{
    for (size_t digit = 0;; ++digit) {
        if (digit == SIZE_MAX || !fraction_extend(left, digit + 1, random) ||
            !fraction_extend(right, digit + 1, random))
            return -1;
        uint64_t a = fraction_words(left)[digit], b = fraction_words(right)[digit];
        if (a != b)
            return a < b;
    }
}

/* A descending run below one half has even length with probability exp(-1/2). */
static int half_exponential(num_random_t *random, fraction_t scratch[2])
{
    fraction_t *previous = scratch, *next = scratch + 1;
    previous->count = 0;
    if (!fraction_extend(previous, 1, random))
        return -1;
    if (fraction_words(previous)[0] >= (UINT64_C(1) << 63))
        return 1;
    bool even = false;
    for (;;) {
        next->count = 0;
        int less = fraction_less(next, previous, random);
        if (less <= 0)
            return less < 0 ? -1 : even;
        even = !even;
        fraction_t *swap = previous;
        previous = next;
        next = swap;
    }
}

/* Multiplication-high rejection gives exact probabilities 1/m, 1/m and 1-2/m, without division
 * on the common path. The threshold is invariant throughout the k+1 Bernoulli trials. */
static unsigned selector(num_random_t *random, uint64_t modulus, uint64_t threshold)
{
    for (;;) {
        unsigned __int128 product = (unsigned __int128)num_random_word(random) * modulus;
        if ((uint64_t)product >= threshold) {
            uint64_t index = (uint64_t)(product >> 64);
            return index < 2 ? (unsigned)index : 2;
        }
    }
}

/* A run succeeds with probability exp(-x*(2k+x)/(2k+2)); k+1 successes give the required factor. */
static int fractional_trial(num_random_t *random, fraction_t *source, fraction_t scratch[3],
                            uint64_t modulus, uint64_t threshold)
{
    fraction_t *previous = source, *next = scratch, *other = scratch + 1;
    bool even = true;
    for (;;) {
        next->count = 0;
        int less = fraction_less(next, previous, random);
        if (less <= 0)
            return less < 0 ? -1 : even;
        unsigned choice = selector(random, modulus, threshold);
        if (!choice)
            return even;
        if (choice == 1) {
            scratch[2].count = 0;
            less = fraction_less(scratch + 2, source, random);
            if (less <= 0)
                return less < 0 ? -1 : even;
        }
        even = !even;
        previous = next;
        next = other;
        other = previous;
    }
}

/* Reveal a guard digit beyond the requested significand. Every remaining suffix is positive and
 * smaller than the prefix unit, so only an exact halfway prefix needs the positive-tail rule. */
static numf_t *capture(num_random_t *random, fraction_t *source, uint64_t integer,
                       bool negative, size_t precision)
{
    size_t leading = 0;
    unsigned top = integer ? 64 - (unsigned)__builtin_clzll(integer) : 0;
    if (!integer) {
        for (;;) {
            if (leading == SIZE_MAX || !fraction_extend(source, leading + 1, random))
                return NULL;
            uint64_t word = fraction_words(source)[leading];
            if (word) {
                top = 64 - (unsigned)__builtin_clzll(word);
                break;
            }
            ++leading;
        }
    }
    if (precision > SIZE_MAX - 64 || leading > (size_t)INT64_MAX / 64 - 2) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t remaining = precision >= top ? precision - top + 1 : 0;
    size_t required = integer ? (remaining + 63) / 64 : leading + 1 + (remaining + 63) / 64;
    if (!fraction_extend(source, required, random))
        return NULL;
    size_t count = source->count;
    if (count > (size_t)INT64_MAX / 64 || count > SIZE_MAX / sizeof(uint64_t) - 1) {
        errno = EOVERFLOW;
        return NULL;
    }
    uint64_t local[4], *words = count < 4 ? local : malloc((count + 1) * sizeof(*words));
    if (!words)
        return NULL;
    const uint64_t *digits = fraction_words(source);
    for (size_t i = 0; i < count; ++i)
        words[count - 1 - i] = digits[i];
    words[count] = integer;
    numf_t *result = numf_round_tail(words, count + 1, -(int64_t)(count * 64), negative, precision, 1);
    if (words != local)
        free(words);
    return result;
}

/* Keep all lazy prefixes within this call; only the rounded independent numerical owner escapes. */
numf_t *num_random_normal(num_random_t *random, size_t precision)
{
    if (!random || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    fraction_t fractions[4] = {0};
    numf_t *result = NULL;
    for (;;) {
        uint64_t integer = 0;
        int trial;
        while ((trial = half_exponential(random, fractions + 1)) > 0) {
            if (++integer > UINT32_MAX) {
                errno = EOVERFLOW;
                goto finish;
            }
        }
        if (trial < 0)
            break;
        uint64_t tests = integer * (integer ? integer - 1 : 0);
        while (tests && (trial = half_exponential(random, fractions + 1)) > 0)
            --tests;
        if (trial < 0)
            break;
        if (tests)
            continue;
        fractions[0].count = 0;
        uint64_t modulus = 2 * integer + 2, threshold = -modulus % modulus;
        tests = integer + 1;
        while (tests && (trial = fractional_trial(random, fractions, fractions + 1,
                                                  modulus, threshold)) > 0)
            --tests;
        if (trial < 0)
            break;
        if (tests)
            continue;
        bool negative = (num_random_word(random) >> 63) != 0;
        result = capture(random, fractions, integer, negative, precision);
        break;
    }
finish:
    for (unsigned i = 0; i < 4; ++i)
        free(fractions[i].extended);
    return result;
}

/* Snapshot precision once, then use the shared automatically seeded per-thread numerical stream. */
number_t num_rand_norm(void)
{
    size_t precision = num_get_default_prec_bits();
    num_random_t *random = num_random_automatic_stream();
    return random ? num_float_publish(num_random_normal(random, precision)) : (number_t){0};
}
