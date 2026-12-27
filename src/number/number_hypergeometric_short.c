/**
 * @file number_hypergeometric_short.c
 * @brief Bounded native hypergeometric recurrences retaining digits in registers between terms.
 *
 * Short original dyadics use exact160/192-bit fractional grids or independent qfloat arithmetic.
 * The bounded parameter region keeps divisions away from poles; a shared decreasing ratio bound
 * proves the start of each geometric tail. Exact coefficient products and integer error recurrences,
 * or qfloat operation-count allowances, precede the final finite endpoint test.
 * No reference engine, numerical result owner or public temporary is used inside the recurrence.
 */
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_HYPERGEOMETRIC_INTERNAL_ACCESS
#include "number_hypergeometric.h"

typedef struct { qfloat_t real, imaginary; } pair_t;

static unsigned length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

/* The normalised bound decreases with k for p<=q+1. This at-most seven-step search
 * proves a common three-quarter ratio for every later coefficient, including complex ones. */
static unsigned tail_start(size_t p, size_t q, double argument)
{
    for (unsigned k = 1; k <= 64; k *= 2) {
        double ratio = nextafter(argument, INFINITY);
        for (size_t i = p; i <= q; ++i) ratio = nextafter(ratio / k, INFINITY);
        for (size_t i = 0; i < p; ++i) ratio = nextafter(ratio * (1 + 6.000001 / k), INFINITY);
        for (size_t i = 0; i < q; ++i) ratio = nextafter(ratio / (1 - .750001 / k), INFINITY);
        if (ratio < .75) return k;
    }
    return 64;
}

static pair_t product(pair_t a, pair_t b, bool nonreal)
{
    if (!nonreal) return (pair_t){qf_mul(a.real, b.real), {0, 0}};
    return (pair_t){qf_sub(qf_mul(a.real, b.real), qf_mul(a.imaginary, b.imaginary)),
                    qf_add(qf_mul(a.real, b.imaginary), qf_mul(a.imaginary, b.real))};
}

static pair_t quotient(pair_t a, pair_t b, bool nonreal)
{
    if (!nonreal) return (pair_t){qf_div(a.real, b.real), {0, 0}};
    qfloat_t denominator = qf_add(qf_mul(b.real, b.real), qf_mul(b.imaginary, b.imaginary));
    qfloat_t inverse = qf_div(QF_ONE, denominator);
    b.imaginary.hi = -b.imaginary.hi; b.imaginary.lo = -b.imaginary.lo;
    pair_t numerator = product(a, b, true);
    return (pair_t){qf_mul(numerator.real, inverse), qf_mul(numerator.imaginary, inverse)};
}

static double norm(pair_t value)
{
    return fmax(fabs(value.real.hi), fabs(value.imaginary.hi));
}

/* Ordinary binary64 coordinates convert exactly. Wider originals or regenerated sources retain
 * up to106 captured bits in a qfloat pair; the shared allowance includes that capture uncertainty.
 * Literal zeros need no owner. Smaller non-zero components retain the arbitrary-scale path. */
static bool import(const numr_t *source, qfloat_t *value)
{
    if (numr_is_zero(source)) { *value = (qfloat_t){numr_signbit(source) ? -0.0 : 0.0, 0}; return true; }
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    numf_t *owned = NULL;
    if (!ordinary) ordinary = owned = numr_float_copy(source, 106);
    numf_view_t view;
    if (!ordinary || !numf_borrow(ordinary, &view) || view.precision > 106 || view.count > 2) {
        numf_free(owned); return false;
    }
    __int128 exponent = numf_top(ordinary);
    if (exponent < -128 || exponent > 3) { numf_free(owned); return false; }
    if (view.precision <= 53 && view.count == 1) {
        *value = (qfloat_t){numf_trial_value(&view), 0};
    } else {
        qfloat_t pair = {0, 0};
        for (unsigned chunk = 4; chunk;) {
            unsigned index = --chunk;
            uint32_t word = index / 2 < view.count ? (uint32_t)(view.words[index / 2] >> (32 * (index & 1))) : 0;
            pair = qf_add((qfloat_t){ldexp(pair.hi, 32), ldexp(pair.lo, 32)}, (qfloat_t){word, 0});
        }
        pair = (qfloat_t){ldexp(pair.hi, (int)view.scale), ldexp(pair.lo, (int)view.scale)};
        if (view.negative) { pair.hi = -pair.hi; pair.lo = -pair.lo; }
        *value = pair;
    }
    numf_free(owned);
    return true;
}

static bool small_integer(const numr_t *source, uint64_t *result)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (ordinary) {
        numf_view_t view;
        if (!numf_borrow(ordinary, &view) || view.negative || view.count != 1 ||
            view.scale < 0 || view.scale > 2 || view.words[0] > (4u >> view.scale)) return false;
        *result = view.words[0] << view.scale;
        return *result != 0;
    }
    if (numr_kind(source) != NUMR_INTEGER) return false;
    number_t exact = numr_exact_copy(source);
    long value = 0;
    bool ok = num_to_long(exact, &value) && value >= 1 && value <= 4;
    num_destroy(&exact);
    *result = (uint64_t)value;
    return ok;
}

/* Exact fractions are admitted only when the reduced denominator is a power of two and the
 * entire numerator fits106 significant bits. A short materialisation then loses no source digit. */
static const numf_t *dyadic_argument(const numr_t *source, numf_t **owned)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (ordinary || numr_is_named(source)) return ordinary;
    number_t exact = numr_exact_copy(source), n = {0}, d = {0};
    number_integer_view_t numerator, denominator;
    bool ok = num_is_valid(exact) && number_real_fraction_parts(exact, &n, &d) &&
              num_integer_borrow(&n, &numerator) && num_integer_borrow(&d, &denominator);
    if (ok) {
        size_t bits = numerator.count ? 64 * (numerator.count - 1) + 64 -
                                       (unsigned)__builtin_clzll(numerator.words[numerator.count - 1]) : 0;
        ok = bits <= 106 && denominator.count;
        for (size_t i = 0; ok && i + 1 < denominator.count; ++i) ok = denominator.words[i] == 0;
        if (ok) {
            uint64_t high = denominator.words[denominator.count - 1];
            ok = high && !(high & (high - 1));
        }
    }
    if (ok) *owned = numf_from_fraction(n, d, 128);
    num_destroy(&exact); num_destroy(&n); num_destroy(&d);
    return *owned;
}

/* Integer parameters between1 and4 and |z|<=1/2 bound the absolute series by
 * 2F1(4,4;1;1/2)=1008. Thus160 fractional bits and32 integer bits hold every partial sum.
 * Each step is an exact product followed by one floor, with E_next<=ceil(R*E)+1 using
 * R=upper_product/(2*lower_product). After n>=32 all future ratios are below3/4. */
static int integer_series(const numr_t *sources, size_t p, size_t q, bool nonreal,
                           size_t precision, numf_t **result)
{
    if (nonreal || precision > 106 || p + q > 4 || p > q + 1) return 0;
    uint64_t parameters[4];
    for (size_t i = 0; i < p + q; ++i)
        if (!small_integer(sources + 2 * i, parameters + i)) return 0;
    numf_t *owned = NULL;
    const numf_t *argument = dyadic_argument(sources + 2 * (p + q), &owned);
    numf_view_t view;
    int status = 0;
    if (!argument || !numf_borrow(argument, &view) || !view.count || view.count > 2) goto finish;
    __int128 exponent = numf_top(argument);
    size_t significant = 64 * (view.count - 1) + 64 - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    if (significant > 106 || exponent < -15 || exponent > 0 ||
        (exponent == 0 && !(view.count == 1 && view.words[0] == 1 && view.scale == -1))) goto finish;
    unsigned __int128 coordinate = view.words[0];
    if (view.count == 2) coordinate |= (unsigned __int128)view.words[1] << 64;
    uint64_t term[3] = {0, 0, UINT64_C(1) << 32};
    uint64_t positive[3] = {0, 0, UINT64_C(1) << 32}, negative[3] = {0};
    uint64_t term_error = 0, sum_error = 0;
    unsigned first_tail = tail_start(p, q, nextafter(fabs(numf_trial_value(&view)) * (1 + 0x1p-46), INFINITY));
    for (unsigned n = 0; n < 512; ++n) {
        uint64_t numerator = 1, denominator = n + 1;
        for (size_t i = 0; i < p; ++i) numerator *= parameters[i] + n;
        for (size_t i = 0; i < q; ++i) denominator *= parameters[p + i] + n;
        unsigned __int128 factor = coordinate * numerator;
        uint64_t multiplier[2] = {(uint64_t)factor, (uint64_t)(factor >> 64)};
        uint64_t product_words[5] = {0}, shifted[5] = {0}, quotient_words[5] = {0};
        size_t term_count = term[2] ? 3 : term[1] ? 2 : term[0] ? 1 : 0;
        size_t count = num_integer_product_span(product_words, term, term_count, multiplier, multiplier[1] ? 2 : 1);
        if (count == SIZE_MAX) { status = -1; goto finish; }
        number_integer_view_t product = {.words = product_words, .count = count};
        count = num_integer_shift_right_words(shifted, &product, (size_t)-view.scale, NULL, NULL);
        if (count == SIZE_MAX) { status = -1; goto finish; }
        num_integer_divide_word_span(quotient_words, shifted, count, denominator);
        if (quotient_words[3] || quotient_words[4]) goto finish;
        memcpy(term, quotient_words, sizeof(term));
        uint64_t *sum = view.negative && !(n & 1) ? negative : positive;
        if (num_integer_accumulate_words(sum, term, 3, false)) goto finish;
        unsigned __int128 propagated = (unsigned __int128)term_error * numerator;
        term_error = (uint64_t)((propagated + 2 * denominator - 1) / (2 * denominator)) + 1;
        sum_error += term_error;
        if (n >= first_tail && !term[2] && !term[1] && term[0] <= (UINT64_C(1) << 32)) {
            uint64_t radius = sum_error + 3 * (term[0] + term_error);
            int order = 0;
            for (unsigned i = 3; i && !order; --i)
                order = (positive[i - 1] > negative[i - 1]) - (positive[i - 1] < negative[i - 1]);
            uint64_t magnitude[3];
            memcpy(magnitude, order < 0 ? negative : positive, sizeof(magnitude));
            num_integer_accumulate_words(magnitude, order < 0 ? positive : negative, 3, true);
            numf_t *value = numf_from_words(magnitude, 3, -160, order < 0, 192);
            __int128 error = -(__int128)160 + length(radius);
            status = value ? numf_round_absolute(value, error, precision, result) : -1;
            numf_free(value);
            goto finish;
        }
    }
finish:
    numf_free(owned);
    return status;
}

/* With p+q<=4 and p<=q+1, real parts at least-.75 and parameter one-norms at most6.000001,
 * every future ratio after n>=32 is below .500001*(1+6.000001/n)^2/(1-.750001/n)<3/4.
 * The omitted norm is at most
 * three current term norms. Normal qfloat elementary operations have a generously rounded 2^-100
 * local relative allowance; Cartesian composition, up to512 steps and their absolute sum use
 * 2*bit_length(n+1)+bit_length(p+q+8)+10 additional bits. Near-zero components must still pass
 * both exact dyadic endpoint roundings; the wide original-source policy remains the fallback. */
static int qfloat_series(const numr_t *sources, size_t p, size_t q, bool nonreal, bool real_result,
                         size_t precision, numf_t **result)
{
    if (precision > 53 || p + q > 4 || p > q + 1 || FLT_EVAL_METHOD != 0 || fegetround() != FE_TONEAREST)
        return 0;
    pair_t parameters[5];
    for (size_t i = 0; i <= p + q; ++i) {
        qfloat_t real, imaginary;
        if (!import(sources + 2 * i, &real) || !import(sources + 2 * i + 1, &imaginary)) return 0;
        if (i < p + q && (real.hi < -.75 || real.hi > 5 || fabs(imaginary.hi) > 1 ||
                          fabs(real.hi) + fabs(imaginary.hi) < .0625)) return 0;
        if (i == p + q && fabs(real.hi) + fabs(imaginary.hi) > .500001) return 0;
        parameters[i] = (pair_t){real, imaginary};
    }
    pair_t term = {QF_ONE, QF_ZERO}, sum = term;
    double argument_bound = nextafter((fabs(parameters[p + q].real.hi) +
                                       fabs(parameters[p + q].imaginary.hi)) * (1 + 0x1p-46), INFINITY);
    unsigned first_tail = tail_start(p, q, argument_bound);
    double peak = 1, size = 0;
    unsigned terms = 0;
    for (unsigned n = 0; n < 512; ++n) {
        pair_t numerator = parameters[p + q], denominator = {{n + 1, 0}, {0, 0}};
        for (size_t i = 0; i < p + q; ++i) {
            pair_t shift = parameters[i];
            shift.real = qf_add(shift.real, (qfloat_t){n, 0});
            if (i < p) numerator = product(numerator, shift, nonreal);
            else denominator = product(denominator, shift, nonreal);
        }
        term = quotient(product(term, numerator, nonreal), denominator, nonreal);
        sum.real = qf_add(sum.real, term.real);
        if (nonreal) sum.imaginary = qf_add(sum.imaginary, term.imaginary);
        size = norm(term);
        peak = fmax(peak, fmax(size, norm(sum)));
        if (!isfinite(peak) || !isfinite(size)) return 0;
        if (n >= first_tail && size <= peak * 0x1p-90) { terms = n + 1; break; }
    }
    if (!terms) return 0;
    int exponent;
    frexp(peak, &exponent);
    __int128 error = (__int128)exponent + 2 * length(terms + 1) + length(p + q + 8) + 10 - 100;
    if (size) {
        int tail;
        frexp(size, &tail);
        if (error < tail + 4) error = tail + 4;
    }
    numf_t *work[2] = {numf_from_qfloat(sum.real, 128), NULL}, *rounded[2] = {0};
    if (nonreal) work[1] = numf_from_qfloat(sum.imaginary, 128);
    int status = work[0] && (!nonreal || work[1]) ? 1 : -1;
    for (unsigned i = 0; i < (nonreal ? 2u : 1u) && status > 0; ++i) {
        if (i && real_result) {
            rounded[i] = numf_small(0, precision);
            if (!rounded[i]) status = -1;
        } else status = numf_round_absolute(work[i], error + 1, precision, rounded + i);
    }
    numf_clear(work, 2);
    if (status > 0) { result[0] = rounded[0]; result[1] = rounded[1]; }
    else numf_clear(rounded, 2);
    return status;
}

typedef struct {
    __int128 real, imaginary;
    int64_t scale;
    unsigned span;
    double centre, height, uncertainty;
} grid_parameter_t;

/* All spans below have at most24 words; normalising them is a bounded local storage operation. */
static size_t significant(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1]) --count;
    return count;
}

static unsigned __int128 magnitude(__int128 value)
{
    return value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
}

static bool grid_component(const numr_t *source, __int128 *integer, int64_t *scale, bool argument)
{
    *integer = 0; *scale = 0;
    if (numr_is_zero(source)) return true;
    numf_t *owned = NULL;
    const numf_t *value = dyadic_argument(source, &owned);
    numf_view_t view;
    bool ok = value && numf_borrow(value, &view) && view.count && view.count <= 2 &&
              view.scale >= (argument ? -256 : -112) && view.scale <= 3;
    if (ok) {
        unsigned __int128 bits = view.words[0];
        if (view.count == 2) bits |= (unsigned __int128)view.words[1] << 64;
        ok = bits < ((unsigned __int128)1 << 106);
        if (ok) { *integer = view.negative ? -(__int128)bits : (__int128)bits; *scale = view.scale; }
    }
    numf_free(owned);
    return ok;
}

static bool grid_parameter(const numr_t *source, grid_parameter_t *value)
{
    int64_t scales[2];
    __int128 coordinates[2];
    if (!grid_component(source, coordinates, scales, false) ||
        !grid_component(source + 1, coordinates + 1, scales + 1, false)) return false;
    value->scale = scales[0] < scales[1] ? scales[0] : scales[1];
    if (value->scale > 0) value->scale = 0;
    for (unsigned i = 0; i < 2; ++i) {
        unsigned shift = (unsigned)(scales[i] - value->scale);
        if (shift >= 126 || magnitude(coordinates[i]) >= (((unsigned __int128)1 << 125) >> shift)) return false;
        unsigned __int128 aligned = magnitude(coordinates[i]) << shift;
        coordinates[i] = coordinates[i] < 0 ? -(__int128)aligned : (__int128)aligned;
    }
    value->real = coordinates[0]; value->imaginary = coordinates[1];
    value->centre = ldexp((double)value->real, (int)value->scale);
    value->height = fabs(ldexp((double)value->imaginary, (int)value->scale));
    value->uncertainty = (fabs(value->centre) + value->height + 1) * 0x1p-46;
    value->span = value->imaginary ? 2 : 1;
    return value->centre >= -.75 && value->centre <= 5 && value->height <= 1 &&
           fabs(value->centre) + value->height >= .0625;
}

/* Original dyadics give exact integer linear factors. Conjugate pairs give an exact squared
 * norm with twice their common scale. The host bounds are used solely to propagate an error
 * radius; one generous conversion/addition allowance and directed nextafter steps enclose them. */
static size_t grid_factor(const grid_parameter_t *parameter, unsigned n, bool bounds, uint64_t *words,
                           int64_t *scale, bool *negative, double *lower, double *upper)
{
    __int128 shifted = parameter->real + (__int128)((unsigned __int128)n << (unsigned)-parameter->scale);
    unsigned __int128 absolute = magnitude(shifted);
    words[0] = (uint64_t)absolute; words[1] = (uint64_t)(absolute >> 64);
    *negative = shifted < 0; *scale = parameter->scale;
    size_t count = significant(words, 2);
    if (parameter->span == 2) {
        uint64_t imaginary[2] = {(uint64_t)magnitude(parameter->imaginary),
                                  (uint64_t)(magnitude(parameter->imaginary) >> 64)}, square[4], other[4];
        num_integer_multiply_pair_span(square, words, words);
        num_integer_multiply_pair_span(other, imaginary, imaginary);
        num_integer_accumulate_words(square, other, 4, false);
        memcpy(words, square, sizeof(square));
        *negative = false; *scale *= 2;
        count = significant(words, 4);
    }
    if (!bounds) return count;
    double centre = fabs(parameter->centre + n), error = parameter->uncertainty + (n + 1) * 0x1p-46;
    *lower = fmax(0, nextafter(centre - error, -INFINITY));
    *upper = nextafter(centre + error, INFINITY);
    if (parameter->span == 1) return count;
    double low_imaginary = fmax(0, parameter->height - parameter->uncertainty);
    double high_imaginary = parameter->height + parameter->uncertainty;
    *lower = nextafter(nextafter(*lower * *lower, -INFINITY) +
                       nextafter(low_imaginary * low_imaginary, -INFINITY), -INFINITY);
    *upper = nextafter(nextafter(*upper * *upper, INFINITY) +
                       nextafter(high_imaginary * high_imaginary, INFINITY), INFINITY);
    return count;
}

/* Exact recurrence coefficients multiply four-word192-bit fractional terms. Every floor loses
 * less than one unit, hence E_next<=R_upper*E+1. Positive and negative sums retain their full
 * grid integers. Only the final owning result is constructed, after adding the uniform geometric
 * remainder. Unsupported captures and ambiguous endpoints return to original-source refinement. */
static int grid_series(const numr_t *sources, size_t p, size_t q, bool nonreal, bool real_result,
                        size_t precision, numf_t **result)
{
    if (precision > 106 || p + q > 4 || p > q + 1 || (nonreal && !real_result) ||
        !numr_is_zero(sources + 2 * (p + q) + 1)) return 0;
    grid_parameter_t parameters[4] = {{0}};
    for (size_t i = 0; i < p + q; ++i) {
        if (!grid_parameter(sources + 2 * i, parameters + i)) return 0;
        if (parameters[i].span == 2) {
            if (!real_result || i + 1 == p || i + 1 == p + q) return 0;
            ++i;
        }
    }
    __int128 coordinate;
    int64_t coordinate_scale;
    if (!grid_component(sources + 2 * (p + q), &coordinate, &coordinate_scale, true) || !coordinate) return 0;
    double argument = fabs(ldexp((double)coordinate, (int)coordinate_scale));
    if (argument > .500001) return 0;
    double argument_bound = nextafter(argument * (1 + 0x1p-46), INFINITY);
    uint64_t z[2] = {(uint64_t)magnitude(coordinate), (uint64_t)(magnitude(coordinate) >> 64)};
    uint64_t term[4] = {0, 0, 0, 1}, positive[4] = {0, 0, 0, 1}, negative[4] = {0};
    bool term_negative = false;
    unsigned first_tail = tail_start(p, q, argument_bound);
    uint64_t term_error = 0, sum_error = 0;
    for (unsigned n = 0; n < 512; ++n) {
        uint64_t numerator[24] = {z[0], z[1]}, denominator[24] = {n + 1}, scratch[24] = {0};
        size_t nc = z[1] ? 2 : 1, dc = 1;
        int64_t scale = coordinate_scale;
        bool step_negative = coordinate < 0;
        bool early = n < first_tail;
        double ratio = early ? nextafter(argument_bound / (n + 1), INFINITY) : .75;
        for (size_t i = 0; i < p + q; i += parameters[i].span) {
            uint64_t factor[4] = {0};
            int64_t factor_scale;
            bool factor_negative;
            double low = 0, high = 0;
            size_t fc = grid_factor(parameters + i, n, early, factor, &factor_scale, &factor_negative, &low, &high);
            if (!fc || (early && !(low > 0))) return 0;
            uint64_t *product = i < p ? numerator : denominator;
            size_t *count = i < p ? &nc : &dc;
            if (*count + fc > 24) return 0;
            size_t next = num_integer_product_span(scratch, product, *count, factor, fc);
            if (next == SIZE_MAX) return -1;
            memcpy(product, scratch, next * sizeof(*product)); *count = next;
            scale += i < p ? factor_scale : -factor_scale;
            if (early) ratio = nextafter(i < p ? ratio * high : ratio / low, INFINITY);
            step_negative ^= factor_negative;
        }
        size_t tc = significant(term, 4);
        size_t count = tc ? num_integer_product_span(scratch, term, tc, numerator, nc) : 0;
        if (count == SIZE_MAX) return -1;
        uint64_t shifted[24] = {0}, quotient[24] = {0}, remainder[24] = {0};
        if (scale >= 0) {
            if (count + ((size_t)scale + 63) / 64 > 24) return 0;
            count = num_integer_shift_left_span(shifted, scratch, count, (size_t)scale);
        } else {
            number_integer_view_t source = {.words = scratch, .count = count};
            count = num_integer_shift_right_words(shifted, &source, (size_t)-scale, NULL, NULL);
        }
        if (count == SIZE_MAX) return -1;
        number_integer_view_t dividend = {.words = shifted, .count = count};
        number_integer_view_t divisor = {.words = denominator, .count = dc};
        count = num_integer_divide_words(quotient, remainder, &dividend, &divisor);
        if (count == SIZE_MAX) return -1;
        if (count > 4) return 0;
        memcpy(term, quotient, sizeof(term));
        term_negative ^= step_negative;
        if (num_integer_accumulate_words(term_negative ? negative : positive, term, 4, false)) return 0;
        if (early) {
            double propagated = nextafter(term_error * ratio, INFINITY);
            if (!(propagated < 0x1p60)) return 0;
            term_error = (uint64_t)ceil(propagated) + 1;
        } else term_error = (3 * term_error + 3) / 4 + 1;
        if (__builtin_add_overflow(sum_error, term_error, &sum_error)) return 0;
        tc = significant(term, 4);
        unsigned term_bits = tc ? 64 * (unsigned)(tc - 1) + length(term[tc - 1]) : 0;
        if (n < first_tail || term_bits > 192 - precision - 16) continue;
        double term_bound = tc ? nextafter(ldexp((double)term[tc - 1] + 1, 64 * (int)(tc - 1)), INFINITY) : 0;
        double radius = nextafter(nextafter((double)sum_error, INFINITY) +
                                 nextafter(3 * nextafter(term_bound + term_error, INFINITY), INFINITY),
                                 INFINITY);
        if (!isfinite(radius)) return 0;
        int exponent;
        frexp(radius, &exponent);
        int order = 0;
        for (unsigned i = 4; i && !order; --i)
            order = (positive[i - 1] > negative[i - 1]) - (positive[i - 1] < negative[i - 1]);
        uint64_t words[4];
        memcpy(words, order < 0 ? negative : positive, sizeof(words));
        num_integer_accumulate_words(words, order < 0 ? positive : negative, 4, true);
        numf_t *value = numf_from_words(words, 4, -192, order < 0, 256), *rounded = NULL;
        int status = value ? numf_round_absolute(value, (__int128)exponent - 192, precision, &rounded) : -1;
        numf_free(value);
        if (status > 0) {
            result[0] = rounded;
            if (nonreal) {
                result[1] = numf_small(0, precision);
                if (!result[1]) { numf_free(result[0]); result[0] = NULL; return -1; }
            }
        } else numf_free(rounded);
        return status;
    }
    return 0;
}

/* Select bounded exact integer, qfloat or wider fixed-grid recurrence before arbitrary-precision work. */
int num_hypergeometric_short(const numr_t *sources, size_t p, size_t q, bool nonreal, bool real_result,
                              size_t precision, numf_t **result)
{
    int status = integer_series(sources, p, q, nonreal, precision, result);
    if (!status) status = qfloat_series(sources, p, q, nonreal, real_result, precision, result);
    if (!status) status = grid_series(sources, p, q, nonreal, real_result, precision, result);
    if (!status) status = num_hypergeometric_fixed(sources, p, q, nonreal, real_result, precision, result);
    return status;
}
