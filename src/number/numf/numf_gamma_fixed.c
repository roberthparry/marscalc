/**
 * @file numf_gamma_fixed.c
 * @brief Bounded native fixed-radix log-Gamma work for the ordinary Gamma family.
 *
 * A reproducible native384-bit construction generates a Chebyshev interpolant on[1,2]. Its immutable
 * coefficients are stored as signed126-bit and160-bit fractional grids, avoiding first-call construction.
 * Developer regeneration retains the original wider construction and coefficient-norm checks. Clenshaw recurrence
 * uses one bounded product per coefficient in the specialised two- and three-word representations.
 * Callers retain general arithmetic whenever final rounding is ambiguous.
 * Neither coefficient construction nor evaluation uses another numerical implementation.
 */
#include <errno.h>
#include <stdint.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMF_GAMMA_SEED_DATA_INTERNAL_ACCESS
#include "numf_gamma_seed_data.h"

enum { GAMMA_FIXED_TERMS = 64, GAMMA_WIDE_TERMS = 72 };

typedef struct {
    __int128 coefficient[GAMMA_FIXED_TERMS];
    unsigned count;
} gamma_fixed_coefficients_t;

typedef struct {
    uint64_t coefficient[GAMMA_WIDE_TERMS][3];
    unsigned count;
} gamma_wide_coefficients_t;

/* Bounded magnitudes have at most two rounded words and fit the fractional grid. */
static unsigned __int128 fixed_digits(const numf_view_t *view)
{
    if (!view->count)
        return 0;
    unsigned __int128 value = view->words[0];
    if (view->count == 2)
        value |= (unsigned __int128)view->words[1] << 64;
    __int128 shift = (__int128)view->scale + 126;
    return shift >= 0 ? value << (unsigned)shift : shift > -128 ? value >> (unsigned)-shift : 0;
}

/* Sign handling shares the finite family's exact fixed-grid product, including its native kernel. */
static __int128 fixed_product(__int128 left, __int128 right)
{
    bool negative = (left < 0) != (right < 0);
    unsigned __int128 a = left < 0 ? 0 - (unsigned __int128)left : (unsigned __int128)left;
    unsigned __int128 b = right < 0 ? 0 - (unsigned __int128)right : (unsigned __int128)right;
    unsigned __int128 magnitude = numf_grid_product_126(a, b);
    return negative ? -(__int128)magnitude : (__int128)magnitude;
}

/* The Bernstein ellipse rho=5 maps into Re(z)>=1/5, |z-1|<=2. The convergent
 * Weierstrass expression for log Gamma, splitting its first three terms, bounds |log Gamma|<64
 * there. The degree-63 interpolation tail is consequently below 64*5^-64 < 2^-142.
 * At 384 bits the explicit forward radii, node errors and the finite cosine recurrence contribute
 * below 2^-300 to each coefficient. Quantisation therefore adds less than one fixed grid unit.
 * Validate the weighted coefficient norm rather than assuming a bound from observed sample errors. */
static bool fixed_sample_sums(unsigned terms, numf_t **sums)
{
    const size_t precision = 384;
    numf_t *v[9] = {0};
    bool ok = false;
    for (unsigned k = 0; k < terms; ++k) {
        sums[k] = numf_small(0, precision);
        if (!sums[k])
            goto finish;
    }
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, precision);
    if (!pi)
        goto finish;
    for (unsigned node = 0; node < terms; ++node) {
        v[0] = numf_with_long(pi, 2 * node + 1, NUMF_MULTIPLY, precision);
        if (!v[0])
            goto finish;
        if (terms == GAMMA_FIXED_TERMS)
            v[0] = numf_scaled_take(v[0], -7, false);
        else if (!numf_replace(v, numf_with_long(v[0], 2 * terms, NUMF_DIVIDE, precision)))
            goto finish;
        if (!v[0] || !numf_sincos_work(v[0], precision, v + 1, v + 2))
            goto finish;
        v[3] = numf_with_long(v[2], 3, NUMF_ADD, precision);
        if (!v[3])
            goto finish;
        v[3] = numf_scaled_take(v[3], -1, false);
        bool negative = false;
        __int128 error = 0;
        v[4] = v[3] ? numf_lgamma_value_work(v[3], precision, &negative, &error) : NULL;
        if (!v[4])
            goto finish;
        if (negative || error >= -300) {
            errno = ERANGE;
            goto finish;
        }
        if (!numf_replace(sums, numf_binary(sums[0], v[4], NUMF_ADD, precision)))
            goto finish;
        v[5] = numf_small(1, precision);
        v[6] = v[5] ? numf_with_precision(v[2], precision) : NULL;
        if (!v[6])
            goto finish;
        for (unsigned k = 1; k < terms; ++k) {
            v[7] = numf_binary(v[4], v[6], NUMF_MULTIPLY, precision);
            if (!v[7] || !numf_replace(sums + k, numf_binary(sums[k], v[7], NUMF_ADD, precision)))
                goto finish;
            numf_free(v[7]);
            v[7] = NULL;
            if (k + 1 == terms)
                break;
            v[7] = numf_binary(v[2], v[6], NUMF_MULTIPLY, precision);
            if (!v[7])
                goto finish;
            v[7] = numf_scaled_take(v[7], 1, false);
            v[8] = v[7] ? numf_binary(v[7], v[5], NUMF_SUBTRACT, precision) : NULL;
            if (!v[8])
                goto finish;
            numf_free(v[5]);
            numf_free(v[7]);
            v[5] = v[6];
            v[6] = v[8];
            v[7] = v[8] = NULL;
        }
        numf_clear(v, 9);
    }
    ok = true;
finish:
    numf_clear(v, 9);
    return ok;
}

static gamma_fixed_coefficients_t *fixed_build(void)
{
    numf_t *sums[GAMMA_FIXED_TERMS] = {0}, *v[1] = {0};
    gamma_fixed_coefficients_t *result = NULL;
    if (!fixed_sample_sums(GAMMA_FIXED_TERMS, sums))
        goto finish;
    result = malloc(sizeof(*result));
    if (!result)
        goto finish;
    unsigned __int128 norm = 0, absolute = 0, unit = (unsigned __int128)1 << 126;
    for (unsigned k = 0; k < GAMMA_FIXED_TERMS; ++k) {
        v[0] = numf_scaled(sums[k], k ? -5 : -6, false, 128);
        numf_view_t view;
        if (!v[0] || !numf_borrow(v[0], &view)) {
            free(result);
            result = NULL;
            goto finish;
        }
        if (numf_top(v[0]) > 0) {
            errno = ERANGE;
            free(result);
            result = NULL;
            goto finish;
        }
        unsigned __int128 magnitude = fixed_digits(&view), weighted;
        if (magnitude >= unit || __builtin_mul_overflow(magnitude, k * k, &weighted) ||
            __builtin_add_overflow(norm, weighted, &norm) || norm >= unit ||
            __builtin_add_overflow(absolute, magnitude, &absolute) || absolute >= unit / 2) {
            errno = ERANGE;
            free(result);
            result = NULL;
            goto finish;
        }
        result->coefficient[k] = view.negative ? -(__int128)magnitude : (__int128)magnitude;
        numf_free(v[0]);
        v[0] = NULL;
    }
    result->count = GAMMA_FIXED_TERMS;
    while (result->count > 1 && !result->coefficient[result->count - 1])
        --result->count;
finish:
    numf_clear(sums, GAMMA_FIXED_TERMS);
    numf_clear(v, 1);
    return result;
}

static __int128 fixed_coefficient(const uint64_t words[2])
{
    return (__int128)((unsigned __int128)words[1] << 64 | words[0]);
}

/* Clenshaw residuals enter as coefficient perturbations, weighted by |T_k|<=1 on[-1,1].
 * Two units per coefficient and two per doubled product, argument capture and the interpolation
 * remainder fit fewer than512 fractional units overall. The absolute radius remains2^-117. */
static int fixed_narrow(const numf_t *x, numf_t **result, __int128 *error)
{
    if (!x || !result || !error) {
        errno = EINVAL;
        return -1;
    }
    numf_t *v[2] = {numf_scaled(x, 1, false, 128)};
    if (!v[0])
        return -1;
    v[1] = numf_with_long(v[0], -3, NUMF_ADD, 128);
    numf_view_t view;
    if (!v[1] || !numf_borrow(v[1], &view)) {
        numf_clear(v, 2);
        return -1;
    }
    if (numf_top(v[1]) > 1) {
        numf_clear(v, 2);
        return 0;
    }
    unsigned __int128 magnitude = fixed_digits(&view), unit = (unsigned __int128)1 << 126;
    if (magnitude > unit) {
        numf_clear(v, 2);
        return 0;
    }
    __int128 y = view.negative ? -(__int128)magnitude : (__int128)magnitude;
    numf_clear(v, 2);
    __int128 previous = 0, current = 0;
    for (unsigned k = gamma_seed_counts[0] - 1; k; --k) {
        __int128 next = (__int128)(2 * (unsigned __int128)fixed_product(y, current) -
                                   (unsigned __int128)previous +
                                   (unsigned __int128)fixed_coefficient(gamma_fixed_seed_words[k]));
        previous = current;
        current = next;
    }
    __int128 sum = fixed_coefficient(gamma_fixed_seed_words[0]) + fixed_product(y, current) - previous;
    magnitude = sum < 0 ? 0 - (unsigned __int128)sum : (unsigned __int128)sum;
    uint64_t words[2] = {(uint64_t)magnitude, (uint64_t)(magnitude >> 64)};
    numf_t *value = numf_from_words(words, 2, -126, sum < 0, 128);
    if (!value)
        return -1;
    *result = value;
    *error = -117;
    return 1;
}

/* Signed fixed-grid sums use bounded two's-complement words; every intermediate is below four. */
static void wide_add(uint64_t output[3], const uint64_t left[3], const uint64_t right[3], bool subtract)
{
    unsigned __int128 carry = subtract;
    for (unsigned word = 0; word < 3; ++word) {
        unsigned __int128 sum = (unsigned __int128)left[word] + (subtract ? ~right[word] : right[word]) + carry;
        output[word] = sum;
        carry = sum >> 64;
    }
}

static void wide_negate(uint64_t value[3])
{
    const uint64_t zero[3] = {0};
    wide_add(value, zero, value, true);
}

/* The coordinate magnitude is invariant across the recurrence and need not be recaptured. */
static bool wide_product(uint64_t output[3], const uint64_t coordinate[3], bool negative,
                         const uint64_t right[3])
{
    if (!(coordinate[0] || coordinate[1] || coordinate[2])) {
        output[0] = output[1] = output[2] = 0;
        return true;
    }
    uint64_t magnitude[3] = {right[0], right[1], right[2]};
    bool right_negative = right[2] >> 63;
    if (right_negative)
        wide_negate(magnitude);
    if (!(coordinate[0] || coordinate[1])) {
        uint64_t factor = coordinate[2];
        if (!(factor & (factor - 1))) {
            /* A power-of-two coordinate reuses the integer family's selected fixed-span shift.
             * It preserves the same exact floor as the product, including leading zero words. */
            unsigned shift = 32u - (unsigned)__builtin_ctzll(factor);
            if (shift)
                num_integer_shift_right_span(output, magnitude, 3, shift);
            else
                for (unsigned word = 0; word < 3; ++word)
                    output[word] = magnitude[word];
        } else {
            /* Other2^-32-aligned coordinates need only one exact word product. */
            uint64_t product[4] = {0};
            size_t count = magnitude[2] ? 3 : magnitude[1] ? 2 : magnitude[0] != 0;
            if (num_integer_product_span(product, magnitude, count, coordinate + 2, 1) == SIZE_MAX)
                return false;
            for (unsigned word = 0; word < 3; ++word)
                output[word] = product[word] >> 32 | product[word + 1] << 32;
        }
    } else if (!numf_grid_product_160(output, coordinate, magnitude))
        return false;
    if (negative != right_negative)
        wide_negate(output);
    return true;
}

/* The same native nodes and log-Gamma work serve both grids. At72 nodes the rho=5
 * interpolation remainder is below64*5^-72 < 2^-161, less than one160-grid unit.
 * Quantised coefficient norms bound both the derivative and Clenshaw accumulator magnitudes. */
static gamma_wide_coefficients_t *wide_build(void)
{
    numf_t *sums[GAMMA_WIDE_TERMS] = {0}, *v[1] = {0};
    gamma_wide_coefficients_t *result = NULL;
    if (!fixed_sample_sums(GAMMA_WIDE_TERMS, sums))
        goto finish;
    result = malloc(sizeof(*result));
    if (!result)
        goto finish;
    uint64_t norm[3] = {0}, absolute[3] = {0};
    for (unsigned k = 0; k < GAMMA_WIDE_TERMS; ++k) {
        v[0] = numf_with_long(sums[k], k ? GAMMA_WIDE_TERMS / 2 : GAMMA_WIDE_TERMS, NUMF_DIVIDE, 192);
        numf_view_t view;
        uint64_t magnitude[3], weighted[3];
        if (!v[0] || !numf_borrow(v[0], &view) || !numf_grid_magnitude_160(&view, magnitude))
            goto invalid;
        if (magnitude[2] >= (UINT64_C(1) << 32)) {
            errno = ERANGE;
            goto invalid;
        }
        unsigned __int128 carry = 0;
        for (unsigned word = 0; word < 3; ++word) {
            unsigned __int128 product = (unsigned __int128)magnitude[word] * (k * k) + carry;
            weighted[word] = product;
            carry = product >> 64;
            result->coefficient[k][word] = magnitude[word];
        }
        wide_add(norm, norm, weighted, false);
        wide_add(absolute, absolute, magnitude, false);
        if (norm[2] >= (UINT64_C(1) << 32) || absolute[2] >= (UINT64_C(1) << 31)) {
            errno = ERANGE;
            goto invalid;
        }
        if (view.negative)
            wide_negate(result->coefficient[k]);
        numf_free(v[0]);
        v[0] = NULL;
    }
    result->count = GAMMA_WIDE_TERMS;
    while (result->count > 1) {
        const uint64_t *last = result->coefficient[result->count - 1];
        if (last[0] || last[1] || last[2])
            break;
        --result->count;
    }
    goto finish;
invalid:
    free(result);
    result = NULL;
finish:
    numf_clear(sums, GAMMA_WIDE_TERMS);
    numf_clear(v, 1);
    return result;
}

/* Reproduce both grids without consulting a published coefficient generation. */
bool numf_gamma_fixed_generate(uint64_t narrow[64][2], uint64_t wide[72][3], unsigned counts[2])
{
    if (!narrow || !wide || !counts) {
        errno = EINVAL;
        return false;
    }
    gamma_fixed_coefficients_t *first = fixed_build();
    gamma_wide_coefficients_t *second = first ? wide_build() : NULL;
    if (!second) {
        free(first);
        return false;
    }
    for (unsigned k = 0; k < GAMMA_FIXED_TERMS; ++k) {
        unsigned __int128 coefficient = (unsigned __int128)first->coefficient[k];
        narrow[k][0] = (uint64_t)coefficient;
        narrow[k][1] = (uint64_t)(coefficient >> 64);
    }
    for (unsigned k = 0; k < GAMMA_WIDE_TERMS; ++k)
        for (unsigned word = 0; word < 3; ++word)
            wide[k][word] = second->coefficient[k][word];
    counts[0] = first->count;
    counts[1] = second->count;
    free(first); free(second);
    return true;
}

/* Each Clenshaw product has absolute error below one grid unit, doubled before exact sums.
 * The polynomial residual is the sum of these local errors times T_k, whose magnitude is at most
 * one on[-1,1]. Allowing two units per coefficient, two per recurrence, source capture and the
 * interpolation remainder leaves fewer than512 units overall: absolute radius2^-151. */
static int fixed_wide(const numf_t *x, numf_t **result, __int128 *error)
{
    numf_t *v[2] = {numf_scaled(x, 1, false, 192)};
    if (!v[0])
        return -1;
    v[1] = numf_with_long(v[0], -3, NUMF_ADD, 192);
    numf_view_t view;
    uint64_t coordinate[3];
    if (!v[1] || !numf_borrow(v[1], &view) || !numf_grid_magnitude_160(&view, coordinate)) {
        numf_clear(v, 2);
        return -1;
    }
    bool negative = view.negative;
    numf_clear(v, 2);
    if (coordinate[2] > (UINT64_C(1) << 32) ||
        (coordinate[2] == (UINT64_C(1) << 32) && (coordinate[0] || coordinate[1])))
        return 0;
    const uint64_t (*coefficients)[3] = gamma_wide_seed_words;
    uint64_t previous[3] = {0}, current[3] = {0}, next[3], sum[3];
    if (!(coordinate[0] || coordinate[1] || coordinate[2])) {
        /* T_(2j)(0)=(-1)^j and odd terms vanish, leaving exact fixed-grid additions. */
        for (unsigned word = 0; word < 3; ++word)
            sum[word] = coefficients[0][word];
        for (unsigned k = 2; k < gamma_seed_counts[1]; k += 2)
            wide_add(sum, sum, coefficients[k], (k & 2) != 0);
    } else {
        for (unsigned k = gamma_seed_counts[1] - 1; k; --k) {
            if (!wide_product(next, coordinate, negative, current))
                return -1;
            wide_add(next, next, next, false);
            wide_add(next, next, previous, true);
            wide_add(next, next, coefficients[k], false);
            for (unsigned word = 0; word < 3; ++word) {
                previous[word] = current[word];
                current[word] = next[word];
            }
        }
        if (!wide_product(sum, coordinate, negative, current))
            return -1;
        wide_add(sum, sum, previous, true);
        wide_add(sum, sum, coefficients[0], false);
    }
    negative = sum[2] >> 63;
    if (negative)
        wide_negate(sum);
    numf_t *value = numf_from_words(sum, 3, -160, negative, 192);
    if (!value)
        return -1;
    *result = value;
    *error = -151;
    return 1;
}

/* Select a bounded native grid; the caller retains wider general work for ambiguous rounding. */
int numf_lgamma_core_fixed(const numf_t *x, size_t precision, numf_t **result, __int128 *error)
{
    if (!x || !result || !error) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return -1;
    if (!view.negative && view.count == 1 && view.words[0] == 1 && (view.scale == 0 || view.scale == 1)) {
        numf_t *zero = numf_small(0, precision);
        if (!zero)
            return -1;
        *result = zero;
        *error = -(__int128)precision - 8;
        return 1;
    }
    return precision <= 192 ? fixed_narrow(x, result, error) : fixed_wide(x, result, error);
}
