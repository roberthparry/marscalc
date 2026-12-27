/**
 * @file numf_atan2_short.c
 * @brief Short real Cartesian arguments reduced directly from their original dyadic coordinates.
 *
 * An approximate binary64 quotient selects only a dyadic anchor. Exact linear combinations of
 * the original coordinates form the reduced numerator and denominator, followed by one rounded
 * quotient and the existing short inverse-tangent series. Quadrant reconstruction adds its residual
 * directly to a guarded immutable anchor containing the fixed offset. Unsupported spans retain the general
 * argument implementation. Final enclosure
 * and source-capture error remain the responsibility of numf_atan2_enclosed().
 */
#include <stdint.h>

#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

static __int128 short_view_top(const numf_view_t *value)
{
    return (__int128)value->scale + (__int128)(value->count - 1) * 64 +
           64 - (unsigned)__builtin_clzll(value->words[value->count - 1]);
}

static unsigned __int128 aligned_magnitude(const numf_view_t *value, int64_t scale)
{
    unsigned __int128 magnitude = value->words[0];
    if (value->count == 2) magnitude |= (unsigned __int128)value->words[1] << 64;
    return magnitude << (unsigned)((__int128)value->scale - scale);
}

static void short_ratio_view(unsigned __int128 magnitude, bool negative, size_t precision,
                               uint64_t words[2], numf_view_t *view)
{
    uint64_t low = (uint64_t)magnitude;
    unsigned shift = low ? (unsigned)__builtin_ctzll(low) :
        magnitude ? 64u + (unsigned)__builtin_ctzll((uint64_t)(magnitude >> 64)) : 0;
    magnitude >>= shift;
    words[0] = (uint64_t)magnitude; words[1] = (uint64_t)(magnitude >> 64);
    *view = (numf_view_t){.words = words, .count = words[1] ? 2 : words[0] != 0,
        .scale = shift, .negative = negative && magnitude != 0, .precision = precision};
}

/* Native rounding affects the anchor bucket alone. The shared-scale leading words give a residual
 * below1/16. Checked dyadic spans make both linear forms exact in128 bits. One quotient,
 * the existing short atan series and the guarded quadrant-anchor addition fit the enclosing caller's conservative
 * 2^14*working-ulp budget, including its original-source capture. */
int numf_atan2_short_views(const numf_view_t *y, const numf_view_t *x, size_t working, numf_t **result)
{
    if (working < 64 || working > 128) return 0;
    numf_view_t sources[2] = {*y, *x};
    if (!sources[0].count || !sources[1].count || sources[0].count > 2 || sources[1].count > 2) return 0;
    __int128 y_top = short_view_top(sources), x_top = short_view_top(sources + 1);
    if (y_top < -1021 || y_top > 1023 || x_top < -1021 || x_top > 1023 ||
        y_top - x_top < -4 || y_top - x_top > 4) return 0;
    int64_t low = sources[0].scale < sources[1].scale ? sources[0].scale : sources[1].scale;
    __int128 high = y_top > x_top ? y_top : x_top;
    if (high - low + 5 > 128) return 0;
    bool y_negative = sources[0].negative, x_negative = sources[1].negative;
    sources[0].negative = sources[1].negative = false;
    /* The same alignment needed by the exact linear forms also supplies a bounded seed.
     * Both leading magnitudes retain at least59 bits; conversion and division affect only
     * the anchor bucket. No source owner needs a second inspection or conversion. */
    unsigned __int128 av = aligned_magnitude(sources, low), bv = aligned_magnitude(sources + 1, low);
    bool inverse = av > bv;
    if (inverse) { unsigned __int128 swapped = av; av = bv; bv = swapped; }
    unsigned dropped = high - low > 64 ? (unsigned)(high - low - 64) : 0;
    double ratio = (double)(uint64_t)(av >> dropped) / (double)(uint64_t)(bv >> dropped);
    unsigned index = (unsigned)(16 * ratio + 0.5);
    if (index > 16) index = 16;
    /* The admitted span leaves five high bits free: both products and their sum fit128 bits exactly. */
    unsigned __int128 left = av << 4, right = bv * index;
    bool negative = left < right;
    unsigned __int128 numerator = negative ? right - left : left - right;
    unsigned __int128 denominator = (bv << 4) + av * index;
    uint64_t words[2][2];
    numf_view_t reduced[2];
    short_ratio_view(numerator, negative, working, words[0], reduced);
    short_ratio_view(denominator, false, working, words[1], reduced + 1);
    numf_t *values[2] = {numf_binary_views(reduced, reduced + 1, NUMF_DIVIDE, working)};
    if (values[0]) values[1] = numf_atan_series(values[0], working);
    const numf_t *angle = values[1] ? numf_atan_quadrant_borrow(index, inverse, x_negative, working) : NULL;
    numf_t *answer = angle ? numf_binary(angle, values[1], inverse != x_negative ? NUMF_SUBTRACT : NUMF_ADD,
                                         working) : NULL;
    if (answer && y_negative) answer = numf_scaled_take(answer, 0, true);
    numf_clear(values, 2);
    if (!answer) return -1;
    *result = answer;
    return 1;
}
