/**
 * @file numf_clausen_fourier.c
 * @brief Bounded real integer-order Clausen Fourier sums with native Chebyshev recurrences.
 *
 * High orders need few terms. Even orders factor the common sine out of all terms, so the
 * polynomial recurrence retains relative accuracy near zero. A positive integral majorant bounds
 * every omitted term, without treating an uncomputed Fourier correction as exactly zero.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS
#include "number_clausen.h"

static unsigned bit_length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static __int128 maximum(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

/* At N=K+1, the omitted normalised sine tail is below2*N^(2-n), also bounding cosine tails. */
int numf_clausen_fourier_work(unsigned long order, const numf_t *angle, size_t working,
                              numf_t **result, __int128 *error)
{
    if (!angle || !result || !error || order < 3 || working < 32 || !num_precision_valid(working)) {
        errno = EINVAL; return -1;
    }
    unsigned long denominator = order - 2;
    size_t degree = denominator > working + 32 ? 1 : (working + 32 + denominator - 1) / denominator;
    if (degree > 4) return 0;
    size_t count = ((size_t)1 << degree) - 1;
    if (count == 1) {
        bool short_angle = numf_top(angle) <= 0;
        size_t local = working - (short_angle ? 64 : 24);
        numf_t *value = short_angle ? numf_elementary(order & 1 ? NUMF_COS : NUMF_SIN, angle, local) :
                                    numf_eval_work(order & 1 ? NUMF_COS : NUMF_SIN, angle, local);
        if (!value) return -1;
        /* Short factors use the shared certified dispatcher; moderate factors retain its
         * wider absolute raw-work bound, avoiding an unnecessary second refinement layer. */
        __int128 radius = short_angle ? numf_top(value) - (__int128)local :
                                       64 + 2 * bit_length(local) - (__int128)local;
        if (!short_angle && local >= 128) {
            unsigned certificate = numf_pair_error_bits(numf_top(angle), numf_top(value), false, local);
            if (certificate) radius = numf_top(value) + certificate + 2 - (__int128)local;
        }
        __int128 tail = 3 - (__int128)order;
        if (!(order & 1)) {
            tail += numf_top(value) + 1;
        }
        *error = maximum(radius, tail); *result = value;
        return 1;
    }
    numf_t *v[8] = {0}, *sine = NULL, *cosine = NULL, *value = NULL;
    int status = -1;
    if (!numf_sincos_work(angle, working, &sine, &cosine)) goto done;
    bool odd = (order & 1) != 0;
    v[0] = numf_small(odd ? 1 : 0, working);
    v[1] = odd ? numf_with_precision(cosine, working) : numf_small(1, working);
    v[2] = v[1] ? numf_with_precision(v[1], working) : NULL;
    if (!v[0] || !v[2]) goto done;
    for (size_t k = 2; k <= count; ++k) {
        v[3] = numf_binary(v[1], cosine, NUMF_MULTIPLY, working);
        v[3] = numf_scaled_take(v[3], 1, false);
        if (!v[3] || !numf_replace(v + 3, numf_binary(v[3], v[0], NUMF_SUBTRACT, working))) goto done;
        numf_free(v[0]); v[0] = v[1]; v[1] = v[3]; v[3] = NULL;
        v[4] = numf_small((long)k, working);
        v[5] = v[4] ? numf_integer_power_work(v[4], order, working) : NULL;
        v[6] = v[5] ? numf_binary(v[1], v[5], NUMF_DIVIDE, working) : NULL;
        if (!v[6] || !numf_replace(v + 2, numf_binary(v[2], v[6], NUMF_ADD, working))) goto done;
        numf_clear(v + 4, 3);
    }
    if (!odd && !numf_replace(v + 2, numf_binary(v[2], sine, NUMF_MULTIPLY, working))) goto done;
    unsigned polynomial_bits = 4 * bit_length(count) + 8;
    __int128 radius = 64 + 2 * bit_length(working) + polynomial_bits - (__int128)working;
    unsigned cosine_error = numf_pair_error_bits(numf_top(angle), numf_top(cosine), false, working);
    if (!cosine_error && numf_top(angle) < -16) cosine_error = 32 + 2 * bit_length(working);
    if (!cosine_error) { status = 0; goto done; }
    radius = maximum(radius, numf_top(cosine) + cosine_error + polynomial_bits - (__int128)working);
    __int128 tail = 1 - (__int128)degree * denominator;
    if (!odd) {
        unsigned sine_error = numf_pair_error_bits(numf_top(angle), numf_top(sine), false, working);
        if (!sine_error && numf_top(angle) < -16) sine_error = 32 + 2 * bit_length(working);
        if (!sine_error) { status = 0; goto done; }
        radius += numf_top(sine);
        radius = maximum(radius, numf_top(sine) + sine_error + 4 - (__int128)working);
        tail += numf_top(sine) + 1;
    }
    *error = maximum(radius, tail);
    value = v[2]; v[2] = NULL;
    *result = value; status = 1;
 done:
    numf_clear(v, 8); numf_free(sine); numf_free(cosine);
    return status;
}
