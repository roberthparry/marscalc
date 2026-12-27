/**
 * @file numf_log_short.c
 * @brief Shared native fixed-grid logarithm work for short integral and dilogarithm families.
 *
 * Centred dyadic anchors leave an atanh argument below1/95. Two- or three-word integer arithmetic
 * replaces per-term finite owners. The160-bit grid certifies128-bit logarithms; the126-bit grid
 * supplies unrounded work with an explicit absolute radius to an enclosing family.
 * Native precision-growing logarithm constants supply all anchor digits.
 * Normalised source capture and residual division contribute fewer than four grid units.
 * The derivative of twice atanh is below three; fixed products, quotients and the degree35 tail
 * fit another64 units. Each borrowed224-bit anchor contributes below two grid units. Scaling
 * ln(2) by an exponent E leaves fewer than |E|+128 grid units. For |E|<=2048 the wider
 * grid stays below2^-146 absolutely; the shorter grid reports its corresponding absolute exponent.
 * Scalar and enclosing elementary families share a final endpoint decision for work up to96 bits.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

static size_t significant(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

/* Both residual spans occupy at most three160-grid words; zero has every removable factor. */
static unsigned trailing(const uint64_t *words, size_t count)
{
    size_t first = 0;
    while (first < count && !words[first])
        ++first;
    return first == count ? 192 : (unsigned)(64 * first) + (unsigned)__builtin_ctzll(words[first]);
}

static bool import_grid(const numf_view_t *source, int64_t normalise, unsigned fractional, uint64_t output[3])
{
    number_integer_view_t input = {.words = source->words, .count = source->count};
    __int128 shift = (__int128)source->scale + normalise + fractional;
    if (shift > SIZE_MAX || -shift > SIZE_MAX)
        return false;
    uint64_t temporary[4] = {0};
    size_t count = shift < 0 ?
        num_integer_shift_right_words(temporary, &input, (size_t)-shift, NULL, NULL) :
        num_integer_shift_left_words(temporary, &input, (size_t)shift);
    if (count == SIZE_MAX || count > 3)
        return false;
    memcpy(output, temporary, 3 * sizeof(*output));
    return true;
}

typedef struct {
    unsigned fractional, words;
    bool (*product)(uint64_t *, const uint64_t *, const uint64_t *);
} grid_policy_t;

static const grid_policy_t grids[] = {
    [0] = {126, 2, NULL},
    [1] = {160, 3, numf_grid_product_160},
};

static size_t add(uint64_t output[4], const uint64_t *left, size_t left_count, bool left_negative,
                   const uint64_t *right, size_t right_count, bool right_negative, bool *negative)
{
    number_integer_view_t a = {.words = left, .count = left_count, .negative = left_negative};
    number_integer_view_t b = {.words = right, .count = right_count, .negative = right_negative};
    return num_integer_sum_words(output, &a, &b, false, negative);
}

/* Every power remains on one grid; final work carries an absolute radius to its owning caller. */
static int grid_value_capture(const numf_t *source, const grid_policy_t *policy, numf_log_grid_t *result)
{
    if (!source || !result) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t input, view;
    int status = -1;
    if (!source || !numf_borrow(source, &input))
        goto finish;
    __int128 top = numf_top(source);
    if (!input.count || input.negative || top < -2047 || top > 2048) {
        status = 0;
        goto finish;
    }
    size_t bits = 64 * (input.count - 1) + 64 - __builtin_clzll(input.words[input.count - 1]);
    bool upper = bits > 1 && ((input.words[(bits - 2) / 64] >> ((bits - 2) % 64)) & 1);
    int64_t exponent = (int64_t)top - 1 + upper;
    uint64_t m[3], anchor[3] = {0}, difference[4] = {0}, denominator[4] = {0};
    if (!import_grid(&input, -exponent, policy->fractional, m))
        goto finish;
    unsigned word = policy->fractional / 64, shift = policy->fractional % 64 - 5;
    unsigned index = (unsigned)((m[word] + (UINT64_C(1) << (shift - 1))) >> shift);
    anchor[word] = (uint64_t)index << shift;
    bool negative, ignored;
    uint64_t sum[4] = {0}, joined[4] = {0};
    size_t sum_count = 0;
    size_t dn = add(difference, m, policy->words, false, anchor, policy->words, true, &negative);
    /* A zero reduced argument contributes no atanh terms; reuse the same reconstruction and radius. */
    if (!dn) {
        negative = false;
        goto reconstruct;
    }
    size_t dd = add(denominator, m, policy->words, false, anchor, policy->words, false, &ignored);
    if (dn == SIZE_MAX || dd == SIZE_MAX)
        goto finish;
    uint64_t numerator[6] = {0}, remainder[4], quotient[4] = {0};
    /* Dyadic sources often leave more than a whole word of common trailing zeros. Cancel
     * those exact factors before division; a53-bit source can reduce the divisor to one word. */
    unsigned common = trailing(difference, dn), denominator_zeros = trailing(denominator, dd);
    if (common > denominator_zeros)
        common = denominator_zeros;
    if (common) {
        uint64_t reduced[4] = {0};
        number_integer_view_t a = {.words = difference, .count = dn};
        dn = num_integer_shift_right_words(reduced, &a, common, NULL, NULL);
        if (dn == SIZE_MAX)
            goto finish;
        memcpy(difference, reduced, sizeof(difference));
        number_integer_view_t b = {.words = denominator, .count = dd};
        dd = num_integer_shift_right_words(reduced, &b, common, NULL, NULL);
        if (dd == SIZE_MAX)
            goto finish;
        memcpy(denominator, reduced, sizeof(denominator));
    }
    number_integer_view_t diff = {.words = difference, .count = dn};
    size_t nn = num_integer_shift_left_words(numerator, &diff, policy->fractional);
    if (nn == SIZE_MAX)
        goto finish;
    number_integer_view_t n = {.words = numerator, .count = nn};
    number_integer_view_t d = {.words = denominator, .count = dd};
    size_t qn;
    if (dd == 1) {
        num_integer_divide_word_span(quotient, numerator, nn, denominator[0]);
        qn = significant(quotient, nn);
    } else
        qn = num_integer_divide_words(quotient, remainder, &n, &d);
    if (qn == SIZE_MAX)
        goto finish;
    if (qn > policy->words) {
        status = 0;
        goto finish;
    }
    if (policy->words == 2) {
        /* The centred argument is below1/95, so every positive term and the complete sum
         * fit in126 fractional bits. Keep this bounded recurrence in two machine words rather
         * than repeatedly constructing general spans and dispatching signed additions. */
        unsigned __int128 term = (unsigned __int128)quotient[1] << 64 | quotient[0];
        unsigned __int128 square = numf_grid_product_126(term, term), accumulated = term;
        for (unsigned degree = 3; degree <= 35; degree += 2) {
            term = numf_grid_product_126(term, square);
            if (!term) break;
            accumulated += term / degree;
        }
        accumulated <<= 1;
        sum[0] = accumulated;
        sum[1] = accumulated >> 64;
        sum_count = sum[1] ? 2 : sum[0] != 0;
        goto reconstruct;
    }
    uint64_t square[3], term[3], next[3], contribution[3];
    memcpy(term, quotient, sizeof(term));
    memcpy(sum, term, sizeof(term));
    if (!policy->product(square, term, term))
        goto finish;
    sum_count = significant(sum, 3);
    for (unsigned degree = 3; degree <= 35; degree += 2) {
        if (!policy->product(next, term, square))
            goto finish;
        memcpy(term, next, sizeof(term));
        size_t count = significant(term, 3);
        if (!count)
            break;
        memset(contribution, 0, sizeof(contribution));
        num_integer_divide_word_span(contribution, term, count, degree);
        sum_count = add(joined, sum, sum_count, false, contribution, significant(contribution, 3), false, &ignored);
        if (sum_count == SIZE_MAX)
            goto finish;
        memcpy(sum, joined, sizeof(sum));
    }
    number_integer_view_t sum_view = {.words = sum, .count = sum_count};
    sum_count = num_integer_shift_left_words(joined, &sum_view, 1);
    if (sum_count == SIZE_MAX)
        goto finish;
    memcpy(sum, joined, sizeof(sum));
reconstruct:
    if (index != 32) {
        const numf_t *point = numf_log_anchor_borrow(index, 224);
        if (!point || !numf_borrow(point, &view) || !import_grid(&view, 0, policy->fractional, anchor))
            goto finish;
        sum_count = add(joined, sum, sum_count, negative, anchor, significant(anchor, 3), view.negative, &negative);
        if (sum_count == SIZE_MAX)
            goto finish;
        memcpy(sum, joined, sizeof(sum));
    }
    if (exponent) {
        const numf_t *ln2 = numf_constant_borrow(NUMF_CONST_LN2, 224);
        if (!ln2 || !numf_borrow(ln2, &view) || !import_grid(&view, 0, policy->fractional, anchor))
            goto finish;
        uint64_t magnitude = exponent < 0 ? (uint64_t)-exponent : (uint64_t)exponent;
        unsigned __int128 carry = 0;
        for (unsigned word = 0; word < 3; ++word) {
            carry += (unsigned __int128)anchor[word] * magnitude;
            anchor[word] = carry;
            carry >>= 64;
        }
        sum_count = add(joined, sum, sum_count, negative, anchor, significant(anchor, 3), exponent < 0, &negative);
        if (sum_count == SIZE_MAX)
            goto finish;
        memcpy(sum, joined, sizeof(sum));
    }
    unsigned long magnitude = exponent < 0 ? (unsigned long)-exponent : (unsigned long)exponent;
    unsigned bound = 64u - (unsigned)__builtin_clzll(magnitude + 127);
    if (sum_count > 3) {
        status = 0;
        goto finish;
    }
    *result = (numf_log_grid_t){.words = {sum[0], sum[1], sum[2]}, .count = sum_count,
        .scale = -(int64_t)policy->fractional,
        .radius = policy->fractional == 160 ? -146 : (__int128)bound - 126, .negative = negative};
    status = 1;
finish:
    return status;
}

/* Original real identities are captured once before the same finite grid consumes their digits. */
static int grid_capture(const numr_t *original, const grid_policy_t *policy, numf_log_grid_t *result)
{
    if (!original || !result) {
        errno = EINVAL;
        return -1;
    }
    numf_t *owned = NULL;
    const numf_t *source = numr_float_operand(original, 192, &owned);
    int status = source ? grid_value_capture(source, policy, result) : -1;
    numf_free(owned);
    return status;
}

static int value_work(const numf_t *source, const grid_policy_t *policy, numf_t **result, __int128 *radius)
{
    if (!result || !radius) {
        errno = EINVAL;
        return -1;
    }
    numf_log_grid_t grid;
    int status = grid_value_capture(source, policy, &grid);
    if (status > 0) {
        numf_t *value = numf_from_words(grid.words, grid.count, grid.scale, grid.negative, 192);
        if (!value)
            return -1;
        *result = value;
        *radius = grid.radius;
    }
    return status;
}

/* Share the wider unrounded grid without cloning a finite source through an owning real handle. */
int numf_log_wide_value_work(const numf_t *source, numf_t **result, __int128 *radius)
{
    return value_work(source, grids + 1, result, radius);
}

/* Short compositions retain the same enclosure engine with two-word products. */
int numf_log_short_value_work(const numf_t *source, numf_t **result, __int128 *radius)
{
    return value_work(source, grids, result, radius);
}

/* Copy the complete enclosed grid result without publishing intermediate finite storage. */
int numf_log_short_grid(const numr_t *original, numf_log_grid_t *result)
{
    return grid_capture(original, grids, result);
}

/* Supply an unrounded two-word approximation and its absolute error to the owning composition. */
int numf_log_short_work(const numr_t *original, numf_t **result, __int128 *radius)
{
    if (!result || !radius) {
        errno = EINVAL;
        return -1;
    }
    numf_log_grid_t grid;
    int status = grid_capture(original, grids, &grid);
    if (status > 0) {
        numf_t *value = numf_from_words(grid.words, grid.count, grid.scale, grid.negative, 192);
        if (!value)
            return -1;
        *result = value;
        *radius = grid.radius;
    }
    return status;
}

/* Endpoint agreement turns the shared work radius into a rounded result without a second logarithm. */
int numf_log_short_enclosed(const numf_t *source, size_t precision, numf_t **result)
{
    if (!source || !result || !num_precision_valid(precision)) { errno = EINVAL; return -1; }
    if (precision > 96 || numf_is_named(source) || numf_endpoint_kind(source) == NUMF_ENDPOINT_ONE) return 0;
    numf_t *value = NULL;
    __int128 radius;
    int status = numf_log_short_value_work(source, &value, &radius);
    if (status > 0) status = numf_round_absolute(value, radius, precision, result);
    numf_free(value);
    return status;
}

/* Preserve the established correctly rounded128-bit interface over the shared wider grid. */
int numf_log_short_capture(const numr_t *original, numf_t **result)
{
    if (!result) {
        errno = EINVAL;
        return -1;
    }
    numf_t *answer = NULL, *rounded = NULL;
    numf_log_grid_t grid;
    int status = grid_capture(original, grids + 1, &grid);
    if (status > 0) {
        answer = numf_from_words(grid.words, grid.count, grid.scale, grid.negative, 192);
        if (!answer)
            return -1;
        __int128 top = numf_top(answer);
        __int128 allowance = grid.radius - top + numf_precision(answer);
        status = top < -16 ? 0 : numf_round_relative(answer, (unsigned)allowance, 128, &rounded);
        if (status > 0) {
            *result = rounded;
            rounded = NULL;
        }
    }
    numf_free(answer);
    numf_free(rounded);
    return status;
}
