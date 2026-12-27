/**
 * @file numf_error_inverse_pair.c
 * @brief Two-word inverse-error Taylor work retaining the complete106-bit target.
 *
 * Local coefficients use u=32*(y-centre), keeping every stored coefficient below two.
 * Exact signed grid products share the existing finite-series word extraction. One final
 * integer endpoint decision encloses coefficient, product and analytic-tail uncertainty.
 * The enclosing real inverse family owns range selection, retries and final public ownership.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMF_ERROR_INVERSE_INTERNAL_ACCESS
#include "numf_error_inverse.h"
#define MARS_ERROR_INVERSE_GRID_PAIR_ACCESS
#include "numf_error_inverse_pair_data.h"

static unsigned __int128 coefficient(unsigned index)
{
    return (unsigned __int128)inverse_grid_pair_coefficients[index][1] << 64 |
           inverse_grid_pair_coefficients[index][0];
}

static __int128 grid_product(__int128 left, __int128 right)
{
    bool negative = (left < 0) != (right < 0);
    unsigned __int128 a = left < 0 ? (unsigned __int128)-left : (unsigned __int128)left;
    unsigned __int128 b = right < 0 ? (unsigned __int128)-right : (unsigned __int128)right;
    uint64_t aw[2] = {(uint64_t)a, a >> 64}, bw[2] = {(uint64_t)b, b >> 64}, product[4];
    num_integer_multiply_pair_span(product, aw, bw);
    unsigned __int128 magnitude = numf_series_pair_floor(product, 124);
    return negative ? -(__int128)magnitude : (__int128)magnitude;
}

/* For |y|<=2^-60, inverse erf differs from sqrt(pi)/2*y by less than2*y^3.
 * The scaled first coefficient loses at most32 grid units. The larger128-unit
 * coefficient interval includes its generation uncertainty and this cubic remainder.
 * Exact products retain the original source exponent and every source word. */
static int tiny_inverse(const numf_view_t *source, size_t precision, numf_t **result)
{
    if (source->scale < INT64_MIN + 124)
        return 0;
    unsigned __int128 centre = coefficient(inverse_grid_pair_offsets[0] + 1) << 5;
    unsigned __int128 lower = centre - 128, upper = centre + 128;
    uint64_t input[2] = {source->words[0], source->count > 1 ? source->words[1] : 0};
    uint64_t low[2] = {(uint64_t)lower, lower >> 64}, high[2] = {(uint64_t)upper, upper >> 64};
    uint64_t lower_product[4], upper_product[4];
    num_integer_multiply_pair_span(lower_product, input, low);
    num_integer_multiply_pair_span(upper_product, input, high);
    return numf_round_interval_words(lower_product, upper_product, 4, source->scale - 124,
                                      source->negative, precision, result);
}

/* N coefficient prefixes and N truncating products lose less than3*N grid units;
 * the source affine difference is exact wherever all106 original bits fit this grid.
 * Analytic tails below2^-143 and320-bit generation uncertainty fit the remaining unit.
 * The larger512-unit radius encloses the complete Horner result, including signed work. */
int numf_error_inverse_pair(const numf_t *target, bool complement, size_t precision, numf_t **result)
{
    if (precision > 106)
        return 0;
    numf_view_t view;
    if (!numf_borrow(target, &view))
        return -1;
    if (!view.count || view.count > 2 ||
        (view.count - 1) * 64 + 64u - (unsigned)__builtin_clzll(view.words[view.count - 1]) > 106 ||
        (complement && view.negative))
        return 0;
    __int128 top = (__int128)view.scale + (view.count - 1) * 64 +
                   64u - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    if (!complement && top <= -60)
        return tiny_inverse(&view, precision, result);
    if ((__int128)view.scale + 124 < 0 || (__int128)view.scale + 124 > 124)
        return 0;
    uint64_t digits[4] = {0};
    number_integer_view_t input = {.words = view.words, .count = view.count};
    size_t count = num_integer_shift_left_words(digits, &input, (size_t)(view.scale + 124));
    if (count == SIZE_MAX)
        return -1;
    if (count > 2)
        return 0;
    unsigned __int128 magnitude = (unsigned __int128)digits[1] << 64 | digits[0];
    unsigned __int128 unit = (unsigned __int128)1 << 124;
    if (magnitude > (complement ? 2 * unit : unit))
        return 0;
    bool negative = view.negative;
    if (complement) {
        negative = magnitude > unit;
        magnitude = negative ? magnitude - unit : unit - magnitude;
    }
    if (!magnitude || magnitude > 29 * (unit >> 5))
        return 0;
    if (magnitude <= (unsigned __int128)1 << 64) {
        uint64_t tiny_words[2] = {(uint64_t)magnitude, magnitude >> 64};
        numf_view_t tiny = {.words = tiny_words, .count = tiny_words[1] ? 2 : 1,
                            .scale = -124, .precision = precision, .negative = negative};
        return tiny_inverse(&tiny, precision, result);
    }
    unsigned row = (unsigned)((magnitude + (unit >> 5)) >> 120);
    if (row > 14)
        row = 14;
    __int128 delta = (__int128)magnitude - ((__int128)row << 120);
    if (delta > (__int128)(unit >> 5) || delta < -(__int128)(unit >> 5))
        return 0;
    __int128 argument = delta * 32;
    if (!argument && precision == 106) {
        const inverse_grid_centre_t *centre = inverse_grid_pair_centres + row;
        unsigned __int128 value = (unsigned __int128)centre->words[1] << 64 | centre->words[0];
        *result = numf_capture_short_value(value, centre->bits, centre->scale, negative, precision);
        return *result ? 1 : -1;
    }
    unsigned start = inverse_grid_pair_offsets[row], end = inverse_grid_pair_offsets[row + 1];
    __int128 polynomial = (__int128)coefficient(end - 1);
    if (argument) {
        for (unsigned index = end - 1; index > start; --index)
            polynomial = (__int128)coefficient(index - 1) + grid_product(argument, polynomial);
    } else
        polynomial = (__int128)coefficient(start);
    unsigned radius = argument ? 512 : 4;
    if (polynomial <= radius)
        return 0;
    unsigned __int128 lower = (unsigned __int128)polynomial - radius;
    unsigned __int128 upper = (unsigned __int128)polynomial + radius;
    uint64_t low_words[2] = {(uint64_t)lower, lower >> 64}, high_words[2] = {(uint64_t)upper, upper >> 64};
    return numf_round_interval_words(low_words, high_words, 2, -124, negative, precision, result);
}
