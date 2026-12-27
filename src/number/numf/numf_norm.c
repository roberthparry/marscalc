/**
 * @file numf_norm.c
 * @brief Correctly rounded finite Euclidean norms with exponent-safe scaling and exact tie resolution.
 *
 * One to four captured dyadic coordinates share positive square accumulation. Ordinary cases certify
 * a short guarded approximation; midpoint cases retain exact integer squares until the final root.
 * Scaling before multiplication avoids rejecting a representable norm because its square overflows.
 * Named and exact non-dyadic sources are materialised by the owning public or complex family.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"

static size_t norm_bits(const numf_view_t *value)
{
    return (value->count - 1) * 64 + 64 - (unsigned)__builtin_clzll(value->words[value->count - 1]);
}

/* Squared contributions are positive: no cancellation or guessed zero is involved. If d is the
 * leading-bit gap, the other three coordinates perturb the dominant magnitude by less than
 * 6*2^(top-2d). The threshold places that below both its source grid and every target midpoint
 * distance. Only an exact midpoint needs the proved positive infinitesimal direction. */
static numf_t *dominant_norm(const numf_view_t *value, size_t precision)
{
    return numf_round_scaled_words(value->words, value->count, value->scale, false, precision, 1);
}

/* Exact common-scale squares settle true midpoint roots. The square's binary scale stays zero;
 * its original common scale is restored only after the root, never doubled in persistent storage. */
static numf_t *exact_norm(const numf_view_t *values, size_t count, size_t precision)
{
    int64_t common = values[0].scale;
    size_t width = 0;
    for (size_t i = 0; i < count; ++i) {
        if (values[i].scale < common)
            common = values[i].scale;
        if (values[i].count > width)
            width = values[i].count;
    }
    unsigned __int128 span = 0;
    for (size_t i = 0; i < count; ++i) {
        unsigned __int128 shifted = 2 * (unsigned __int128)((__int128)values[i].scale - common);
        if (shifted > SIZE_MAX) {
            errno = EOVERFLOW;
            return NULL;
        }
        unsigned __int128 words = 2 * (unsigned __int128)values[i].count + (shifted + 63) / 64;
        if (words > span)
            span = words;
    }
    ++span;
    unsigned __int128 needed = 2 * span + 2 * (unsigned __int128)width;
    if (needed > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t capacity = (size_t)span, words = (size_t)needed;
    uint64_t local[1024], *storage = words <= 1024 ? local : malloc(words * sizeof(*storage));
    if (!storage)
        return NULL;
    uint64_t *sum = storage, *term = sum + capacity, *square = term + capacity;
    memset(sum, 0, capacity * sizeof(*sum));
    bool valid = true;
    for (size_t i = 0; valid && i < count; ++i) {
        size_t used = num_integer_product_span(square, values[i].words, values[i].count,
                                                values[i].words, values[i].count);
        if (used == SIZE_MAX) {
            valid = false;
            break;
        }
        size_t shift = (size_t)(2 * (unsigned __int128)((__int128)values[i].scale - common));
        size_t length = num_integer_shift_left_span(term, square, used, shift);
        memset(term + length, 0, (capacity - length) * sizeof(*term));
        if (num_integer_accumulate_words(sum, term, capacity, false)) {
            errno = EOVERFLOW;
            valid = false;
        }
    }
    size_t used = capacity;
    while (used && !sum[used - 1])
        --used;
    numf_view_t radicand = {.words = sum, .count = used, .precision = precision};
    numf_t *result = valid ? numf_sqrt_view(&radicand, precision) : NULL;
    if (storage != local)
        free(storage);
    return numf_scaled_take(result, common, false);
}

/* Input rounding, positive products and at most three additions contribute less than sixteen
 * relative working ulps; the final root contributes another two. A radius of sixty-four units
 * covers them conservatively. Acceptance compares both exact dyadic interval endpoints. */
static int guarded_norm(const numf_view_t *values, size_t count, int64_t top,
                        size_t working, size_t precision, numf_t **result)
{
    numf_t *sum = NULL;
    for (size_t i = 0; i < count; ++i) {
        __int128 scale = (__int128)values[i].scale - top;
        if (scale < INT64_MIN || scale > INT64_MAX) {
            numf_free(sum);
            return 0;
        }
        numf_t *part = numf_from_words(values[i].words, values[i].count, (int64_t)scale, false, working);
        numf_t *square = part ? numf_binary(part, part, NUMF_MULTIPLY, working) : NULL;
        numf_free(part);
        if (!square) {
            numf_free(sum);
            return -1;
        }
        if (!sum)
            sum = square;
        else {
            numf_t *next = numf_binary(sum, square, NUMF_ADD, working);
            numf_free(sum);
            numf_free(square);
            sum = next;
            if (!sum)
                return -1;
        }
    }
    numf_t *root = numf_sqrt(sum, working);
    numf_free(sum);
    int status = root ? numf_round_relative(root, 6, precision, result) : -1;
    numf_free(root);
    if (status > 0) {
        *result = numf_scaled_take(*result, top, false);
        if (!*result)
            status = -1;
    }
    return status;
}

/* Owning and already inspected callers share one exact-view norm policy. */
numf_t *numf_norm_views(const numf_view_t components[], size_t count, size_t precision)
{
    if (!components || !count || count > 4 || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    numf_view_t values[4];
    size_t used = 0, dominant = 0;
    __int128 top = INT64_MIN, second = INT64_MIN;
    for (size_t i = 0; i < count; ++i) {
        numf_view_t current = components[i];
        if (current.count && !current.words) {
            errno = EINVAL;
            return NULL;
        }
        if (!current.count)
            continue;
        __int128 exponent = (__int128)current.scale + norm_bits(&current) - 1;
        if (!used || exponent > top) {
            second = top;
            top = exponent;
            dominant = used;
        } else if (used == 1 || exponent > second)
            second = exponent;
        values[used] = current;
        ++used;
    }
    if (!used)
        return numf_from_words(NULL, 0, 0, false, precision);
    if (used == 1)
        return numf_from_words(values[0].words, values[0].count, values[0].scale, false, precision);
    size_t bits = norm_bits(values + dominant), limit = bits > precision ? bits : precision;
    if (top - second > ((__int128)limit + 16) / 2)
        return dominant_norm(values + dominant, precision);
    numf_t *result = NULL;
    if (used == 2) {
        int status = numf_hypot_bounded_views(values, values + 1, precision, &result);
        if (status)
            return result;
    }
    for (size_t extra = 16; extra <= 64; extra *= 2) {
        if (precision > SIZE_MAX - extra || !num_precision_valid(precision + extra))
            break;
        int status = guarded_norm(values, used, (int64_t)top, precision + extra, precision, &result);
        if (status)
            return result;
    }
    return exact_norm(values, used, precision);
}

/* Materialise each component view once, then use the common finite norm implementation. */
numf_t *numf_norm(const numf_t *const components[], size_t count, size_t precision)
{
    if (!components || !count || count > 4 || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    numf_view_t views[4];
    for (size_t i = 0; i < count; ++i)
        if (!numf_borrow(components[i], views + i))
            return NULL;
    return numf_norm_views(views, count, precision);
}
