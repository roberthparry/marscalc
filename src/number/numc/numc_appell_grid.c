/**
 * @file numc_appell_grid.c
 * @brief Shared signed scratch arithmetic and exact source capture for native Appell recurrences.
 *
 * Caller-owned word grids use existing integer products, sums and shifts. The helpers expose no
 * concrete integer owner and construct no per-term numerical handles. Original dyadic capture
 * is shared across the Appell and Lauricella families rather than repeated in each recurrence.
 */
#include <errno.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMC_APPELL_GRID_INTERNAL_ACCESS
#include "numc_appell_grid.h"

/* Normalisation changes only the caller's significant length and zero sign. */
void numc_appell_grid_normalise(numc_appell_grid_t *value)
{
    while (value->count && !value->words[value->count - 1]) --value->count;
    if (!value->count) value->negative = false;
}

/* A one-word multiplier needs just one extra carry word. */
bool numc_appell_grid_product_word(const numc_appell_grid_t *source, __int128 factor, size_t capacity,
                                   numc_appell_grid_t *result)
{
    unsigned __int128 magnitude = factor < 0 ? -(unsigned __int128)factor : (unsigned __int128)factor;
    if (magnitude > UINT64_MAX || source->count >= capacity) return false;
    uint64_t word = (uint64_t)magnitude;
    if (!word || !source->count) { result->count = 0; result->negative = false; return true; }
    result->count = num_integer_product_span(result->words, source->words, source->count, &word, 1);
    result->negative = result->count && (source->negative != (factor < 0));
    return result->count != SIZE_MAX;
}

/* Cartesian products reuse the same signed word products and disjoint sums in every Appell family. */
bool numc_appell_grid_gaussian_product(const numc_appell_grid_t value[2], __int128 real_factor,
                                       __int128 imaginary_factor, size_t capacity,
                                       numc_appell_grid_t result[2], numc_appell_grid_t scratch[2])
{
    if (!imaginary_factor)
        return numc_appell_grid_product_word(value, real_factor, capacity, result) &&
            numc_appell_grid_product_word(value + 1, real_factor, capacity, result + 1);
    if (!value[1].count)
        return numc_appell_grid_product_word(value, real_factor, capacity, result) &&
            numc_appell_grid_product_word(value, imaginary_factor, capacity, result + 1);
    return numc_appell_grid_product_word(value, real_factor, capacity, scratch) &&
        numc_appell_grid_product_word(value + 1, imaginary_factor, capacity, scratch + 1) &&
        numc_appell_grid_sum(scratch, scratch + 1, true, capacity, result) &&
        numc_appell_grid_product_word(value, imaginary_factor, capacity, scratch) &&
        numc_appell_grid_product_word(value + 1, real_factor, capacity, scratch + 1) &&
        numc_appell_grid_sum(scratch, scratch + 1, false, capacity, result + 1);
}

/* Shared signed sums preserve the caller's disjoint input storage. */
bool numc_appell_grid_sum(const numc_appell_grid_t *a, const numc_appell_grid_t *b, bool subtract,
                          size_t capacity, numc_appell_grid_t *result)
{
    if (a->count >= capacity || b->count >= capacity) return false;
    number_integer_view_t first = numc_appell_grid_view(a), second = numc_appell_grid_view(b);
    result->count = num_integer_sum_words(result->words, &first, &second, subtract, &result->negative);
    return result->count != SIZE_MAX;
}

/* Wide coefficient products share exactly the same integer multiplication selection. */
bool numc_appell_grid_product(const numc_appell_grid_t *a, const numc_appell_grid_t *b, size_t capacity,
                              numc_appell_grid_t *result)
{
    if (a->count + b->count > capacity) return false;
    result->count = num_integer_product_span(result->words, a->words, a->count, b->words, b->count);
    result->negative = result->count && (a->negative != b->negative);
    return result->count != SIZE_MAX;
}

/* Capture performs one signed truncation; the enclosing recurrence retains its grid-unit error. */
bool numc_appell_grid_capture(const numf_t *value, size_t fractional, size_t capacity, numc_appell_grid_t *result)
{
    numf_view_t view;
    if (!numf_borrow(value, &view)) return false;
    number_integer_view_t source = {.words = view.words, .count = view.count};
    __int128 shift = (__int128)view.scale + fractional;
    if (shift >= 0) {
        if (shift > (__int128)capacity * 64 || view.count + ((size_t)shift + 63) / 64 > capacity) return false;
        result->count = num_integer_shift_left_words(result->words, &source, (size_t)shift);
    } else {
        result->count = -shift > (__int128)view.count * 64 ? 0 :
            num_integer_shift_right_words(result->words, &source, (size_t)-shift, NULL, NULL);
    }
    result->negative = result->count && view.negative;
    return result->count != SIZE_MAX;
}

/* Every original capture must qualify before the common exact denominator is applied. */
int numc_appell_grid_dyadics(const numr_t *const *sources, unsigned count, unsigned stride,
                             __int128 *integers, unsigned *bits)
{
    if (!sources || !integers || !bits || !count || count > 14 || (stride != 1 && stride != 2)) {
        errno = EINVAL; return -1;
    }
    numf_t *captured[14] = {0};
    numf_view_t views[14] = {0};
    int status = 1;
    *bits = 0;
    for (unsigned k = 0; status > 0 && k < count; ++k) {
        status = numr_capture_dyadic(sources[stride * k], 32, captured + k);
        if (status <= 0) break;
        if (!numf_borrow(captured[k], views + k)) { status = -1; break; }
        if (views[k].count > 1 || (views[k].count && (views[k].scale < -16 || views[k].scale > 8))) {
            status = 0; break;
        }
        if (views[k].count && views[k].scale < 0 && (unsigned)-views[k].scale > *bits)
            *bits = (unsigned)-views[k].scale;
    }
    for (unsigned k = 0; status > 0 && k < count; ++k) {
        unsigned shift = views[k].count ? (unsigned)(views[k].scale + *bits) : 0;
        __int128 magnitude = views[k].count ? (__int128)views[k].words[0] << shift : 0;
        integers[k] = views[k].negative ? -magnitude : magnitude;
    }
    numf_clear(captured, count);
    return status;
}
