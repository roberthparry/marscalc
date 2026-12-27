/**
 * @file number_waveform.c
 * @brief Exact real step, rectangular, triangular and aperture waveform profiles.
 *
 * All concrete real representations share exact support decisions. Floating bounds inspect canonical
 * dyadic exponents; rational bounds compare borrowed digits with a virtual one-bit shift. No large
 * integer or fraction is rounded merely to choose a side of a discontinuity. Complex values with zero
 * imaginary component use their real value; genuinely non-real arguments have no ordered support.
 */
#include <errno.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"

typedef struct {
    number_t real, owned;
    number_kind_t kind;
    int sign;
    bool infinite;
    union {
        numf_view_t floating;
        numq_view_t fraction;
    } view;
} waveform_argument_t;

/* Borrow ordinary real storage, cloning only a real component contained in a complex owner. */
static bool waveform_argument(number_t number, waveform_argument_t *argument)
{
    *argument = (waveform_argument_t){.real = number};
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) {
        errno = EINVAL;
        return false;
    }
    if (backend->kind == NUMBER_COMPLEX) {
        if (!num_is_real(number)) {
            errno = EDOM;
            return false;
        }
        argument->owned = num_real_part(number);
        argument->real = argument->owned;
        backend = num_backend_of(&argument->real);
        if (!backend)
            return false;
    }
    argument->kind = backend->kind;
    if (backend->kind == NUMBER_FLOAT) {
        numf_endpoint_t endpoint = numf_endpoint_kind(num_payload(&argument->real));
        if (endpoint == NUMF_ENDPOINT_INF || endpoint == NUMF_ENDPOINT_NEG_INF) {
            argument->infinite = true;
            argument->sign = endpoint == NUMF_ENDPOINT_INF ? 1 : -1;
            return true;
        }
        numf_view_t *view = &argument->view.floating;
        if (!numf_borrow(num_payload(&argument->real), view)) {
            num_destroy(&argument->owned);
            return false;
        }
        argument->sign = !view->count ? 0 : view->negative ? -1 : 1;
    } else if (backend->kind == NUMBER_RATIONAL) {
        numq_view_t *view = &argument->view.fraction;
        if (!numq_borrow(num_payload(&argument->real), view)) {
            num_destroy(&argument->owned);
            return false;
        }
        argument->sign = !view->numerator_count ? 0 : view->negative ? -1 : 1;
    } else
        argument->sign = num_sign_of(&argument->real);
    return true;
}

/* Compare 2*n against d for half-radius support, or n against d for unit-radius support.
 * Equal bit lengths require an exact high-to-low digit comparison; no product or shifted owner is made. */
static int rational_radius_order(const numq_view_t *value, bool half)
{
    if (!value->numerator_count)
        return -1;
    size_t n = value->numerator_count, d = value->denominator_count;
    __int128 numerator_bits = (__int128)n * 64 - __builtin_clzll(value->numerator[n - 1]) + half;
    __int128 denominator_bits = (__int128)d * 64 - __builtin_clzll(value->denominator[d - 1]);
    if (numerator_bits != denominator_bits)
        return numerator_bits < denominator_bits ? -1 : 1;
    for (size_t i = d; i--;) {
        uint64_t word = i < n ? value->numerator[i] << half : 0;
        if (half && i && i - 1 < n)
            word |= value->numerator[i - 1] >> 63;
        if (word != value->denominator[i])
            return word < value->denominator[i] ? -1 : 1;
    }
    return 0;
}

/* Canonical non-zero floating digits are odd. At a matching top exponent, only the one-word
 * significand one equals the support radius; every other significand is strictly larger. */
static int waveform_radius_order(const waveform_argument_t *argument, bool half)
{
    if (argument->infinite)
        return 1;
    if (!argument->sign)
        return -1;
    if (argument->kind == NUMBER_FLOAT) {
        const numf_view_t *value = &argument->view.floating;
        __int128 top = (__int128)value->scale + (__int128)value->count * 64 -
                       __builtin_clzll(value->words[value->count - 1]);
        int boundary = half ? 0 : 1;
        if (top != boundary)
            return top < boundary ? -1 : 1;
        return value->count == 1 && value->words[0] == 1 ? 0 : 1;
    }
    if (argument->kind == NUMBER_RATIONAL)
        return rational_radius_order(&argument->view.fraction, half);
    if (half)
        return 1;
    return num_word_count(&argument->real) == 1 && num_word(&argument->real, 0) == 1 ? 0 : 1;
}

/* Both discontinuous even profiles share their exact support and endpoint policy. */
static number_t rectangular_profile(number_t number, bool half)
{
    static const number_t *const levels[] = {&NUM_ONE, &NUM_HALF, &NUM_ZERO};
    waveform_argument_t argument;
    if (!waveform_argument(number, &argument))
        return (number_t){0};
    int order = waveform_radius_order(&argument, half);
    num_destroy(&argument.owned);
    return num_clone(*levels[order + 1]);
}

/* Unit step preserves exact half-height at either signed zero. */
number_t num_step(const number_t number)
{
    static const number_t *const levels[] = {&NUM_ZERO, &NUM_HALF, &NUM_ONE};
    waveform_argument_t argument;
    if (!waveform_argument(number, &argument))
        return (number_t){0};
    int sign = argument.sign;
    num_destroy(&argument.owned);
    return num_clone(*levels[sign + 1]);
}

/* Unit-width rectangular support uses exact endpoints at minus and plus one half. */
number_t num_rect(const number_t number)
{
    return rectangular_profile(number, true);
}

/* The triangular interior retains exact fractions or the original floating precision. */
number_t num_tri(const number_t number)
{
    waveform_argument_t argument;
    if (!waveform_argument(number, &argument))
        return (number_t){0};
    number_t result;
    if (waveform_radius_order(&argument, false) >= 0)
        result = num_clone(NUM_ZERO);
    else if (argument.kind == NUMBER_FLOAT) {
        const numf_t *source = num_payload(&argument.real);
        size_t precision = num_get_effective_prec_bits(argument.real);
        numf_t *value = numf_with_long(source, argument.sign < 0 ? 1 : -1, NUMF_ADD, precision);
        if (value && argument.sign >= 0)
            value = numf_scaled_take(value, 0, true);
        result = num_float_publish(value);
    } else {
        number_t magnitude = num_abs(argument.real);
        result = num_is_valid(magnitude) ? num_sub(NUM_ONE, magnitude) : (number_t){0};
        num_destroy(&magnitude);
    }
    num_destroy(&argument.owned);
    return result;
}

/* The unit-radius aperture shares rectangular endpoint handling without duplicating comparisons. */
number_t num_circ(const number_t number)
{
    return rectangular_profile(number, false);
}
