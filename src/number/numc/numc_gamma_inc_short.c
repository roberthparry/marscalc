/**
 * @file numc_gamma_inc_short.c
 * @brief Bounded104-bit Cartesian incomplete-Gamma series without per-term numerical owners.
 *
 * Exact ordinary binary64 source components enter a signed128-bit grid. Native word products and
 * one reciprocal division per term supply the positive-shape Pochhammer recurrence. An integer
 * error counter propagates its norm uncertainty and a geometric omitted tail before the single
 * final shape division. The owning family combines this unrounded work with its prefactor radius.
 */
#include <errno.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    __int128 real, imaginary;
} gamma_grid_pair_t;

static unsigned __int128 magnitude(__int128 value)
{
    return value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
}

static unsigned __int128 norm(const gamma_grid_pair_t *value)
{
    unsigned __int128 real = magnitude(value->real), imaginary = magnitude(value->imaginary);
    return real > imaginary ? real : imaginary;
}

/* Every shifted product fits127 magnitude bits in the admitted rectangle. */
static __int128 multiply(__int128 a, __int128 b)
{
    unsigned __int128 left = magnitude(a), right = magnitude(b);
    uint64_t l[2] = {(uint64_t)left, (uint64_t)(left >> 64)};
    uint64_t r[2] = {(uint64_t)right, (uint64_t)(right >> 64)}, product[4];
    num_integer_multiply_pair_span(product, l, r);
    unsigned __int128 value = (product[1] >> 40) | (unsigned __int128)product[2] << 24 |
                             (unsigned __int128)product[3] << 88;
    return (a < 0) != (b < 0) ? -(__int128)value : (__int128)value;
}

static gamma_grid_pair_t product(gamma_grid_pair_t a, gamma_grid_pair_t b)
{
    return (gamma_grid_pair_t){multiply(a.real, b.real) - multiply(a.imaginary, b.imaginary),
                               multiply(a.real, b.imaginary) + multiply(a.imaginary, b.real)};
}

/* D>=n^2 ensures a positive two-word divisor and a reciprocal below one. */
static unsigned __int128 reciprocal(unsigned __int128 denominator)
{
    uint64_t numerator[4] = {0, 0, 0, UINT64_C(1) << 16}, quotient[3] = {0}, remainder[2];
    num_integer_divide_pair_words(quotient, remainder, numerator, 4, denominator);
    return (unsigned __int128)quotient[0] | (unsigned __int128)quotient[1] << 64;
}

static numf_t *capture(__int128 value)
{
    unsigned __int128 absolute = magnitude(value);
    uint64_t words[2] = {(uint64_t)absolute, (uint64_t)(absolute >> 64)};
    return numf_from_words(words, words[1] ? 2 : absolute ? 1 : 0, -104, value < 0, 128);
}

/* Scaling the borrowed view leaves room for the existing126-grid importer; all original
 * binary64 significant bits remain exact after conversion to104 fractional bits. */
static int import(const numr_t *source, unsigned part, __int128 *result)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    numf_view_t view;
    if (!ordinary)
        return 0;
    if (!numf_borrow(ordinary, &view))
        return -1;
    __int128 exponent = numf_top(ordinary);
    int limit = part < 2 ? 3 : 2;
    if (view.precision > 53 || view.count != 1 || (!(part & 1) && view.negative) || exponent < -2 ||
        exponent > limit + 1 || (exponent == limit + 1 && (view.words[0] != 1 || view.scale != limit)))
        return 0;
    bool negative = view.negative;
    view.scale -= 4;
    unsigned __int128 value;
    if (!numf_grid_magnitude_126(&view, &value))
        return -1;
    value >>= 18;
    *result = negative ? -(__int128)value : (__int128)value;
    return 1;
}

/* In104-grid units, numerator errors are at most4*(n+17). Reciprocal error is at most
 *5/n^4+1<=5 units. The remaining products add fewer than four units. R bounds |z|,
 * so E_n<=ceil(R*E_(n-1)/n)+10*(ceil(norm_inf(numerator)))+8*(n+17)+4.
 * All local errors are below2^26 units, E_n<2^38 and accumulated error<2^45;
 * signed intermediates fit127 bits because sum |z|^n/n!<e^8<2^12. */
int numc_gamma_inc_series_short(const numr_t *sources, numf_t **result, __int128 *error)
{
    if (!sources || !result || !error) {
        errno = EINVAL;
        return -1;
    }
    __int128 parts[4];
    for (unsigned part = 0; part < 4; ++part) {
        int status = import(sources + part, part, parts + part);
        if (status <= 0)
            return status;
    }
    const unsigned __int128 unit = (unsigned __int128)1 << 104;
    gamma_grid_pair_t a = {parts[0], parts[1]}, z = {parts[2], parts[3]};
    gamma_grid_pair_t term = {(__int128)unit, 0}, sum = term;
    uint64_t radius = (magnitude(z.real) + magnitude(z.imaginary) + unit - 1) >> 104;
    uint64_t term_error = 0, sum_error = 0, total_error = 0;
    for (unsigned index = 1; index <= 128; ++index) {
        gamma_grid_pair_t denominator = {a.real + ((__int128)index << 104), a.imaginary};
        gamma_grid_pair_t numerator = product(term, z);
        gamma_grid_pair_t conjugate = {denominator.real, -denominator.imaginary};
        numerator = product(numerator, conjugate);
        unsigned __int128 square = (unsigned __int128)multiply(denominator.real, denominator.real) +
                                   (unsigned __int128)multiply(denominator.imaginary, denominator.imaginary);
        __int128 inverse = (__int128)reciprocal(square);
        term = (gamma_grid_pair_t){multiply(numerator.real, inverse), multiply(numerator.imaginary, inverse)};
        uint64_t local = 10 * ((uint64_t)(norm(&numerator) >> 104) + 1) + 8 * (index + 17) + 4;
        term_error = (radius * term_error + index - 1) / index + local;
        sum_error += term_error;
        sum.real += term.real;
        sum.imaginary += term.imaginary;
        unsigned __int128 size = norm(&term);
        if (index >= 2 * radius && size <= ((unsigned __int128)1 << 20)) {
            uint64_t gap = index + 1 - radius;
            uint64_t tail = (((uint64_t)(2 * size) + term_error) * radius + gap - 1) / gap;
            total_error = sum_error + tail;
            break;
        }
    }
    if (!total_error)
        return 0;
    numf_t *numerator[2] = {capture(sum.real), capture(sum.imaginary)}, *quotient[2] = {0};
    const numf_t *denominator[2] = {numr_ordinary_float_borrow(sources),
                                   numr_ordinary_float_borrow(sources + 1)};
    const numf_t *values[2] = {numerator[0], numerator[1]};
    bool ok = numerator[0] && numerator[1] && numc_quotient_work_parts(values, denominator, 128, quotient);
    numf_clear(numerator, 2);
    if (!ok) {
        numf_clear(quotient, 2);
        return -1;
    }
    __int128 division_error = (numf_top(quotient[0]) > numf_top(quotient[1]) ?
        numf_top(quotient[0]) : numf_top(quotient[1])) - 128 + 5;
    __int128 recurrence_error = (64u - (unsigned)__builtin_clzll(total_error - 1)) - (__int128)104 + 3;
    *error = (division_error > recurrence_error ? division_error : recurrence_error) + 1;
    result[0] = quotient[0];
    result[1] = quotient[1];
    return 1;
}
