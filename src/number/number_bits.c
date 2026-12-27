/**
 * @file number_bits.c
 * @brief Exact integer bit inspection and fallbacks for concrete logical methods.
 *
 * Bit queries inspect each representation's infinite two's-complement sequence.
 * Representations without a dedicated method use exact complement and shift
 * fallbacks. The selected portable or native entry points dispatch the public
 * logical operations; owning integer kernels retain private sign-magnitude storage.
 * Inline primitive population queries read their registered extended bit patterns
 * directly instead of constructing temporary magnitude views.
 * The public compatibility entries retain significant-width NOT and truncating right division, while
 * controlled kernels retain infinite complement and arithmetic shifts for internal algorithms.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"

/* Preserve the public significant-width complement, including its zero-to-one convention. */
number_t num_bit_not(number_t number)
{
    if (!num_integer_storage(number)) {
        number_t integer = num_integer_capture(number);
        number_t result = num_is_valid(integer) ? num_bit_not(integer) : (number_t){0};
        num_destroy(&integer);
        return result;
    }
    number_integer_view_t view;
    if (!num_integer_borrow(&number, &view) || view.negative) { errno = EDOM; return (number_t){0}; }
    if (!view.count) return num_clone(NUM_ONE);
    uint64_t local[4], *words = view.count <= 4 ? local : malloc(view.count * sizeof(*words));
    if (!words) return (number_t){0};
    for (size_t i = 0; i < view.count; ++i) words[i] = ~view.words[i];
    words[view.count - 1] &= UINT64_MAX >> (unsigned)__builtin_clzll(view.words[view.count - 1]);
    number_t result = num_integer_from_words(words, view.count, false);
    if (words != local) free(words);
    return result;
}

/* Right division discards magnitude bits before restoring the input sign. */
#if defined(MARS_NUMBER_PUBLIC_SHIFT_NATIVE)
number_t num_shr_fallback(number_t number, long bits)
#else
number_t num_shr(number_t number, long bits)
#endif
{
    if (!num_integer_storage(number)) {
        number_t integer = num_integer_capture(number);
        number_t result = num_is_valid(integer) ? num_shr(integer, bits) : (number_t){0};
        num_destroy(&integer);
        return result;
    }
    if (bits <= 0 || num_sign(number) >= 0) return number_shr_floor(number, bits);
    number_t magnitude = num_abs(number), shifted = number_shr_floor(magnitude, bits);
    number_t result = num_neg(shifted);
    num_destroy(&magnitude); num_destroy(&shifted);
    return result;
}

/* Negative distances reverse direction without negating LONG_MIN. */
#if defined(MARS_NUMBER_PUBLIC_SHIFT_NATIVE)
number_t num_shl_fallback(number_t number, long bits)
#else
number_t num_shl(number_t number, long bits)
#endif
{
    if (!num_integer_storage(number)) {
        number_t integer = num_integer_capture(number);
        number_t result = num_is_valid(integer) ? num_shl(integer, bits) : (number_t){0};
        num_destroy(&integer);
        return result;
    }
    if (bits >= 0) return number_shl_floor(number, bits);
    if (bits != LONG_MIN) return num_shr(number, -bits);
    number_t shifted = num_shr(number, LONG_MAX), result = num_shr(shifted, 1);
    num_destroy(&shifted);
    return result;
}

static size_t first_nonzero(const number_integer_view_t *number)
{
    size_t index = 0;
    while (index < number->count && !number->words[index])
        ++index;
    return index;
}

static uint64_t twos_word(const number_integer_view_t *number, size_t index, size_t first)
{
    uint64_t word = index < number->count ? number->words[index] : 0;
    if (!number->negative)
        return word;
    return index < first ? 0 : index == first ? 0 - word : ~word;
}

/* Inspect one bit with the integer's unbounded sign extension. */
bool num_test_bit(const number_t number, size_t bit_index)
{
    number_integer_view_t view;
    if (!num_integer_borrow(&number, &view))
        return false;
    size_t word = bit_index / 64;
    if (word >= view.count)
        return view.negative;
    return (twos_word(&view, word, view.negative ? first_nonzero(&view) : 0) >> (bit_index % 64)) & 1;
}

/* Representations without a complement method retain the exact identity ~x = -(x+1). */
number_t num_complement_span(number_t number)
{
    number_t incremented = num_add_long(number, 1), result = num_neg(incremented);
    num_destroy(&incremented);
    return result;
}

static number_t left_shift(number_t number, unsigned long bits)
{
    return numz_shift_owned(number, bits, true);
}

static number_t right_shift(number_t number, unsigned long bits)
{
    return numz_shift_owned(number, bits, false);
}

/* Native shift tables retain the same unbounded span fallback for overflowing results. */
number_t num_shift_span(number_t number, unsigned long distance, bool left)
{
    return left ? left_shift(number, distance) : right_shift(number, distance);
}

static size_t population(const uint64_t *words, size_t count)
{
    size_t result = 0;
    for (size_t i = 0; i < count; ++i) {
        unsigned bits = (unsigned)__builtin_popcountll(words[i]);
        if (result > SIZE_MAX - bits)
            return SIZE_MAX;
        result += bits;
    }
    return result;
}

static size_t distance(const number_integer_view_t *left, const number_integer_view_t *right)
{
    size_t count = left->count > right->count ? left->count : right->count;
    size_t first_a = left->negative ? first_nonzero(left) : 0;
    size_t first_b = right->negative ? first_nonzero(right) : 0, result = 0;
    for (size_t i = 0; i < count; ++i) {
        unsigned bits = (unsigned)__builtin_popcountll(twos_word(left, i, first_a) ^ twos_word(right, i, first_b));
        if (result > SIZE_MAX - bits)
            return SIZE_MAX;
        result += bits;
    }
    return result;
}

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
static inline bool primitive_negative(const number_backend_t *backend, unsigned __int128 bits) {
    return backend->primitive_signed && (bits >> 127);
}

__attribute__((target("popcnt")))
static size_t population_pair_native(unsigned __int128 bits)
{
    return (size_t)__builtin_popcountll((uint64_t)bits) + __builtin_popcountll((uint64_t)(bits >> 64));
}

__attribute__((target("popcnt")))
static size_t population_native(const uint64_t *words, size_t count)
{
    size_t result = 0;
    for (size_t i = 0; i < count; ++i) {
        unsigned bits = (unsigned)__builtin_popcountll(words[i]);
        if (result > SIZE_MAX - bits)
            return SIZE_MAX;
        result += bits;
    }
    return result;
}

__attribute__((target("popcnt")))
static size_t distance_native(const number_integer_view_t *left, const number_integer_view_t *right)
{
    size_t count = left->count > right->count ? left->count : right->count;
    size_t first_a = left->negative ? first_nonzero(left) : 0;
    size_t first_b = right->negative ? first_nonzero(right) : 0, result = 0;
    for (size_t i = 0; i < count; ++i) {
        unsigned bits = (unsigned)__builtin_popcountll(twos_word(left, i, first_a) ^ twos_word(right, i, first_b));
        if (result > SIZE_MAX - bits)
            return SIZE_MAX;
        result += bits;
    }
    return result;
}
#endif

/* Borrow the magnitude once and select a population instruction only on supporting processors. */
size_t num_popcount(number_t number)
{
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    const number_backend_t *backend = num_backend_of(&number);
    if (backend && backend->primitive && __builtin_cpu_supports("popcnt")) {
        unsigned __int128 bits = backend->native_bits(&number);
        return primitive_negative(backend, bits) ? SIZE_MAX : population_pair_native(bits);
    }
#endif
    number_integer_view_t view;
    if (!num_integer_borrow(&number, &view) || view.negative)
        return SIZE_MAX;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (__builtin_cpu_supports("popcnt"))
        return population_native(view.words, view.count);
#endif
    return population(view.words, view.count);
}

/* Equal sign extensions cancel; different signs have infinitely many differing bits. */
size_t num_hamdist(number_t left, number_t right)
{
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    const number_backend_t *a_backend = num_backend_of(&left), *b_backend = num_backend_of(&right);
    if (a_backend && b_backend && a_backend->primitive && b_backend->primitive && __builtin_cpu_supports("popcnt")) {
        unsigned __int128 a_bits = a_backend->native_bits(&left), b_bits = b_backend->native_bits(&right);
        return primitive_negative(a_backend, a_bits) != primitive_negative(b_backend, b_bits)
                   ? SIZE_MAX : population_pair_native(a_bits ^ b_bits);
    }
#endif
    number_integer_view_t a, b;
    if (!num_integer_borrow(&left, &a) || !num_integer_borrow(&right, &b) || a.negative != b.negative)
        return SIZE_MAX;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
    if (__builtin_cpu_supports("popcnt"))
        return distance_native(&a, &b);
#endif
    return distance(&a, &b);
}

/* Inspect complete words, then use one trailing-bit instruction for the first matching span. */
size_t num_scan_bit(number_t number, size_t start, bool set)
{
    number_integer_view_t view;
    if (!num_integer_borrow(&number, &view))
        return SIZE_MAX;
    size_t count = view.count, first = view.negative ? first_nonzero(&view) : 0, index = start / 64;
    if (index >= count)
        return view.negative == set ? start : SIZE_MAX;
    uint64_t word = twos_word(&view, index, first) ^ (set ? 0 : UINT64_MAX);
    word &= UINT64_MAX << (start % 64);
    for (;;) {
        if (word)
            return index * 64 + (unsigned)__builtin_ctzll(word);
        if (++index >= count)
            return view.negative == set && index <= SIZE_MAX / 64 ? index * 64 : SIZE_MAX;
        word = twos_word(&view, index, first) ^ (set ? 0 : UINT64_MAX);
    }
}

/* Select the existing concrete set/clear route without introducing a second bit representation. */
number_t num_toggle_bit(number_t number, size_t bit_index)
{
    return numz_toggle_bit_owned(number, bit_index);
}
