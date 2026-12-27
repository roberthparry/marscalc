/**
 * @file numf_expint_grid.c
 * @brief Shared integer-grid products and exact dyadic reduction for short exponential integrals.
 *
 * Ei-derived Li and E1 share the same126-bit product, nearest dyadic anchor and signed residual.
 * The owning caller keeps its separate coefficient, tail and final-rounding proof. No numerical
 * owners, retained source addresses or host floating arithmetic are introduced by reduction.
 */
#include <errno.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_EXPINT_INTERNAL_ACCESS
#include "numf_expint.h"

static unsigned __int128 pair(const uint64_t *words)
{
    return (unsigned __int128)words[0] | (unsigned __int128)words[1] << 64;
}

bool numf_expint_grid_argument(const numf_view_t *source, uint64_t anchor_word, int64_t anchor_scale,
                        unsigned __int128 *argument, bool *negative)
{
    number_integer_view_t view = {.words = source->words, .count = source->count};
    __int128 shift = (__int128)source->scale - anchor_scale + 126;
    if (shift > SIZE_MAX || -shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    uint64_t scaled[4] = {0}, difference[4] = {0}, quotient[2] = {0};
    size_t count = shift < 0 ?
        num_integer_shift_right_words(scaled, &view, (size_t)-shift, NULL, NULL) :
        num_integer_shift_left_words(scaled, &view, (size_t)shift);
    if (count == SIZE_MAX || count > 3)
        return false;
    uint64_t anchor[3] = {0, anchor_word << 62, anchor_word >> 2};
    number_integer_view_t a = {.words = scaled, .count = count};
    number_integer_view_t b = {.words = anchor, .count = 3};
    count = num_integer_sum_words(difference, &a, &b, true, negative);
    if (count == SIZE_MAX || count > 2)
        return false;
    num_integer_divide_word_span(quotient, difference, count, anchor_word);
    *argument = pair(quotient);
    return true;
}

int numf_expint_grid_select(const numf_t *source, const numf_view_t *view, unsigned *row, uint64_t *word, int64_t *scale)
{
    if (!view->count)
        return 0;
    __int128 top = numf_top(source);
    if (top < -3 || top > 11)
        return 0;
    if (top == 11 && (view->count != 1 || view->words[0] != 1 || view->scale != 10))
        return 0;
    size_t bits = 64 * (view->count - 1) + 64 - __builtin_clzll(view->words[view->count - 1]);
    uint64_t prefix[2] = {0};
    bool guard = false;
    number_integer_view_t input = {.words = view->words, .count = view->count};
    size_t count = bits > 5 ?
        num_integer_shift_right_words(prefix, &input, bits - 5, &guard, NULL) :
        num_integer_shift_left_words(prefix, &input, 5 - bits);
    if (count == SIZE_MAX)
        return -1;
    unsigned index = (unsigned)prefix[0] + guard;
    int exponent = (int)top - 1;
    if (index == 32) {
        index = 16;
        ++exponent;
    }
    *row = (unsigned)(exponent + 4) * 16 + index - 16;
    if (*row >= 225)
        return 0;
    *word = index;
    *scale = exponent - 4;
    return 1;
}
