/**
 * @file numf_periodic.c
 * @brief Exact dyadic period reduction for shared pi-scaled sine and cosine work.
 *
 * Gamma, Beta and related finite compositions need both coordinates without first multiplying a
 * potentially large argument by pi. Integer parity comes directly from the original word view.
 * Fractional reduction retains all captured source bits, and a complementary reduction preserves
 * a tiny cosine near a half integer. This is guarded compositional work, not a public rounding certificate.
 */
#include <errno.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"

static bool literal_pair(long sine, long cosine, bool negative_zero, size_t precision,
                          numf_t **sine_result, numf_t **cosine_result)
{
    numf_t *s = sine ? numf_small(sine, precision) : numf_from_words(NULL, 0, 0, negative_zero, precision);
    numf_t *c = numf_small(cosine, precision);
    if (!s || !c) { numf_free(s); numf_free(c); return false; }
    *sine_result = s;
    *cosine_result = c;
    return true;
}

/* Reduce original captured digits before a composing family chooses a shorter work budget. */
numf_t *numf_periodic_two(const numf_t *source)
{
    numf_view_t view;
    if (!source || !numf_borrow(source, &view)) { errno = EINVAL; return NULL; }
    size_t precision = numf_precision(source);
    if (!view.count || view.scale > 0)
        return numf_from_words(NULL, 0, 0, view.negative, precision);
    if (!view.scale) {
        uint64_t one = view.words[0] & 1;
        return numf_from_words(&one, one != 0, 0, view.negative, precision);
    }
    if (numf_top(source) <= 1)
        return numf_from_words(view.words, view.count, view.scale, view.negative, precision);
    bool negative_gamma, upper_half;
    numf_t *distance = numf_reflection_distance(source, precision, &negative_gamma, &upper_half);
    if (!distance) return NULL;
    if (upper_half) {
        numf_t *difference = numf_with_long(distance, -1, NUMF_ADD, precision);
        numf_free(distance);
        distance = numf_scaled_take(difference, 0, true);
        if (!distance) return NULL;
    }
    if (!negative_gamma && !numf_replace(&distance, numf_with_long(distance, 1, NUMF_ADD, precision))) {
        numf_free(distance);
        return NULL;
    }
    return numf_scaled_take(distance, 0, view.negative);
}

/* Preserve exact period identities before any pi product or working-precision trigonometric call. */
bool numf_sincos_pi_work(const numf_t *source, size_t precision, numf_t **sine_result, numf_t **cosine_result)
{
    numf_view_t view;
    if (!source || !sine_result || !cosine_result || sine_result == cosine_result ||
        precision < 32 || precision > 65536 || !numf_borrow(source, &view)) {
        errno = EINVAL;
        return false;
    }
    if (!view.count || view.scale >= 0) {
        bool odd = view.count && view.scale == 0 && (view.words[0] & 1);
        return literal_pair(0, odd ? -1 : 1, view.negative, precision, sine_result, cosine_result);
    }
    if (view.scale == -1) {
        bool sine_negative = !!((view.words[0] >> 1) & 1) != view.negative;
        return literal_pair(sine_negative ? -1 : 1, 0, false, precision, sine_result, cosine_result);
    }
    bool negative_gamma, upper_half;
    numf_t *distance = numf_reflection_distance(source, precision, &negative_gamma, &upper_half);
    if (!distance) return false;
    bool sine_negative = (!negative_gamma) != view.negative;
    bool cosine_negative = (!negative_gamma) != upper_half;
    bool complementary = numf_top(distance) >= -1 && numf_significand_bits(distance) > 1;
    if (complementary) {
        uint64_t one = 1;
        size_t capture = numf_precision(distance);
        numf_t *half = numf_from_words(&one, 1, -1, false, capture);
        numf_t *reduced = half ? numf_binary(half, distance, NUMF_SUBTRACT, capture) : NULL;
        numf_free(half); numf_free(distance);
        distance = reduced;
        if (!distance) return false;
    }
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, precision);
    numf_t *angle = pi ? numf_binary(distance, pi, NUMF_MULTIPLY, precision) : NULL;
    numf_free(distance);
    numf_t *sine = NULL, *cosine = NULL;
    bool ok = angle && numf_sincos_work(angle, precision, &sine, &cosine);
    numf_free(angle);
    if (!ok) { numf_free(sine); numf_free(cosine); return false; }
    if (complementary) {
        numf_t *temporary = sine;
        sine = cosine;
        cosine = temporary;
    }
    if (sine_negative) sine = numf_scaled_take(sine, 0, true);
    if (cosine_negative) cosine = numf_scaled_take(cosine, 0, true);
    if (!sine || !cosine) { numf_free(sine); numf_free(cosine); return false; }
    *sine_result = sine;
    *cosine_result = cosine;
    return true;
}
