/**
 * @file number_hypergeometric_fixed.c
 * @brief Enclosed wide hypergeometric recurrence using exact Gaussian rational coefficients.
 *
 * Original finite dyadics or exact fractions become integer Cartesian coordinates, common binary scales
 * and constant odd denominator factors. Shared integer kernels evaluate exact coefficient products or
 * bounded high prefixes. Dense confluent coefficients advance through exact finite differences.
 * Coefficient/quotient truncation radii, a Euclidean error recurrence and a geometric remainder certify
 * the final independent coordinates without requiring an unnecessary exact low remainder.
 * All word storage is reserved once per call; the recurrence constructs no numerical owners. Named,
 * unsupported mixed-storage, extreme-scale or ambiguous inputs retain original-source refinement.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_HYPERGEOMETRIC_INTERNAL_ACCESS
#include "number_hypergeometric.h"

typedef struct { uint64_t *words; size_t count; bool negative; } span_t;
typedef struct { span_t part[2]; } gaussian_t;
typedef struct {
    numf_view_t view[2];
    numf_t *owned[2];
    number_t exact[3];
    number_integer_view_t exact_view[3];
    gaussian_t integer;
    span_t odd;
    int64_t scale;
    double real, imaginary, uncertainty;
    bool rational;
} source_t;

static unsigned bits(uint64_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static size_t span_bits(const span_t *value)
{
    return value->count ? 64 * (value->count - 1) + bits(value->words[value->count - 1]) : 0;
}

static number_integer_view_t view(const span_t *value)
{
    return (number_integer_view_t){.words = value->words, .count = value->count, .negative = value->negative};
}

static span_t slot(uint64_t *storage, size_t *used, size_t capacity)
{
    span_t result = {.words = storage + *used}; *used += capacity; return result;
}

static gaussian_t pair_slot(uint64_t *storage, size_t *used, size_t capacity)
{
    gaussian_t result; result.part[0] = slot(storage, used, capacity);
    result.part[1] = slot(storage, used, capacity); return result;
}

/* Borrow a common high-word prefix without changing either signed coordinate. */
static gaussian_t prefix(gaussian_t source, size_t keep, size_t *dropped)
{
    size_t count = source.part[0].count > source.part[1].count ? source.part[0].count : source.part[1].count;
    *dropped = count > keep ? count - keep : 0;
    for (unsigned j = 0; j < 2; ++j) {
        size_t skip = source.part[j].count > *dropped ? *dropped : source.part[j].count;
        if (skip) source.part[j].words += skip;
        source.part[j].count -= skip;
    }
    return source;
}

static bool product(span_t a, span_t b, span_t *result, size_t capacity)
{
    if (a.count + b.count > capacity) { errno = EOVERFLOW; return false; }
    result->count = num_integer_product_span(result->words, a.words, a.count, b.words, b.count);
    result->negative = result->count && (a.negative != b.negative);
    return result->count != SIZE_MAX;
}

static bool add(span_t a, span_t b, bool subtract, span_t *result, size_t capacity)
{
    if (a.count >= capacity || b.count >= capacity) { errno = EOVERFLOW; return false; }
    number_integer_view_t left = view(&a), right = view(&b);
    result->count = num_integer_sum_words(result->words, &left, &right, subtract, &result->negative);
    return result->count != SIZE_MAX;
}

static void copy(span_t *destination, span_t source)
{
    destination->count = source.count; destination->negative = source.negative;
    memcpy(destination->words, source.words, source.count * sizeof(uint64_t));
}

/* Finite differences advance exact coefficient polynomials, without repeated wide products. */
static bool difference(span_t *value, span_t other, bool subtract, span_t *temporary, size_t capacity)
{
    if (!add(*value, other, subtract, temporary, capacity)) return false;
    copy(value, *temporary);
    return true;
}

static bool advance(gaussian_t *numerator, span_t *denominator, span_t *temporary, size_t capacity)
{
    for (unsigned k = 0; k < 3; ++k) {
        for (unsigned j = 0; k < 2 && j < 2; ++j)
            if (!difference(numerator[k].part + j, numerator[k + 1].part[j], false, temporary, capacity))
                return false;
        if (!difference(denominator + k, denominator[k + 1], false, temporary, capacity)) return false;
    }
    return true;
}

static bool cancel_index(span_t *value, uint64_t index)
{
    if (num_integer_divide_word_span(value->words, value->words, value->count, index)) return false;
    while (value->count && !value->words[value->count - 1]) --value->count;
    if (!value->count) value->negative = false;
    return true;
}

/* Retain quotient digits, not an unnecessary exact remainder. Omitting the same low words
 * from numerator and denominator changes the real quotient by less than one unit when the
 * retained denominator has two more words than the allowed result. The shared bounded kernel
 * supplies its additional explicit integer radius; the recurrence accounts for both below. */
static int divide(span_t numerator, span_t denominator, size_t words, size_t capacity,
                   span_t *quotient, span_t *remainder, span_t *normalised, unsigned *units)
{
    if (numerator.count < denominator.count) { quotient->count = 0; return 1; }
    if (denominator.count == 1) {
        num_integer_divide_word_span(quotient->words, numerator.words, numerator.count, denominator.words[0]);
        quotient->count = numerator.count;
        while (quotient->count && !quotient->words[quotient->count - 1]) --quotient->count;
        return 1;
    }
    if (denominator.count == 2) {
        unsigned __int128 divisor = denominator.words[0] | (unsigned __int128)denominator.words[1] << 64;
        quotient->count = num_integer_divide_pair_words(quotient->words, remainder->words,
                                                         numerator.words, numerator.count, divisor);
        return 1;
    }
    size_t omitted = denominator.count > words + 2 ? denominator.count - words - 2 : 0;
    numerator.words += omitted; numerator.count -= omitted;
    denominator.words += omitted; denominator.count -= omitted;
    if (omitted && *units < 4) *units = 4;
    if (numerator.count < NUM_INTEGER_BOUNDED_DIVIDEND_WORDS &&
        denominator.count <= NUM_INTEGER_BOUNDED_DIVISOR_WORDS) {
        unsigned shift = (unsigned)__builtin_clzll(denominator.words[denominator.count - 1]);
        normalised[0].count = num_integer_shift_left_span(normalised[0].words, numerator.words,
                                                          numerator.count, shift);
        normalised[1].count = num_integer_shift_left_span(normalised[1].words, denominator.words,
                                                          denominator.count, shift);
        if (normalised[0].count < capacity) {
            normalised[0].words[normalised[0].count] = 0;
            quotient->count = num_integer_divide_bounded_words(quotient->words, normalised[0].words,
                normalised[0].count, normalised[1].words, normalised[1].count);
            unsigned radius = 2 * (unsigned)(normalised[0].count - normalised[1].count + 2) + 4;
            if (*units < 2 * (radius + 2)) *units = 2 * (radius + 2);
            return 1;
        }
    }
    number_integer_view_t dividend = view(&numerator), divisor = view(&denominator);
    quotient->count = num_integer_divide_words(quotient->words, remainder->words, &dividend, &divisor);
    return quotient->count == SIZE_MAX ? -1 : 1;
}

static bool pair_product(gaussian_t a, gaussian_t b, gaussian_t *result,
                          span_t *temporary, size_t capacity)
{
    if (!a.part[1].count || !b.part[1].count) {
        if (!a.part[1].count && !b.part[1].count) {
            result->part[1].count = 0; result->part[1].negative = false;
            return product(a.part[0], b.part[0], result->part, capacity);
        }
        gaussian_t cartesian = a.part[1].count ? a : b;
        span_t real = a.part[1].count ? b.part[0] : a.part[0];
        return product(cartesian.part[0], real, result->part, capacity) &&
               product(cartesian.part[1], real, result->part + 1, capacity);
    }
    if (a.part[0].count >= 16 && a.part[1].count >= 16 &&
        b.part[0].count >= 16 && b.part[1].count >= 16) {
        return product(a.part[0], b.part[0], temporary, capacity) &&
               product(a.part[1], b.part[1], temporary + 1, capacity) &&
               add(temporary[0], temporary[1], true, result->part, capacity) &&
               add(a.part[0], a.part[1], false, temporary + 2, capacity) &&
               add(b.part[0], b.part[1], false, temporary + 3, capacity) &&
               product(temporary[2], temporary[3], result->part + 1, capacity) &&
               add(result->part[1], temporary[0], true, temporary + 2, capacity) &&
               add(temporary[2], temporary[1], true, result->part + 1, capacity);
    }
    return product(a.part[0], b.part[0], temporary, capacity) &&
           product(a.part[1], b.part[1], temporary + 1, capacity) &&
           add(temporary[0], temporary[1], true, result->part, capacity) &&
           product(a.part[0], b.part[1], temporary, capacity) &&
           product(a.part[1], b.part[0], temporary + 1, capacity) &&
           add(temporary[0], temporary[1], false, result->part + 1, capacity);
}

/* Exact rationals enter only after proving a power-of-two denominator. No approximate capture
 * supplies recurrence digits. Constructed finite owners retain every numerator bit and expire here. */
static int capture(const numr_t *source, numf_view_t *result, numf_t **owned)
{
    if (numr_is_zero(source)) { *result = (numf_view_t){0}; return 1; }
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (!ordinary) {
        if (numr_is_named(source)) return 0;
        number_t exact = numr_exact_copy(source), n = {0}, d = {0};
        number_integer_view_t numerator, denominator;
        bool ready = num_is_valid(exact) && number_real_fraction_parts(exact, &n, &d) &&
                     num_integer_borrow(&n, &numerator) && num_integer_borrow(&d, &denominator);
        bool ok = ready && numerator.count <= 104 && denominator.count && denominator.count <= 129;
        for (size_t i = 0; ok && i + 1 < denominator.count; ++i) ok = !denominator.words[i];
        if (ok) {
            uint64_t high = denominator.words[denominator.count - 1];
            ok = high && !(high & (high - 1));
        }
        if (ok) *owned = numf_from_fraction(n, d, 6656);
        num_destroy(&exact); num_destroy(&n); num_destroy(&d);
        if (!ready || (ok && !*owned)) return -1;
        if (!ok) return 0;
        ordinary = *owned;
    }
    if (!ordinary || !numf_borrow(ordinary, result)) return -1;
    return result->count <= 104 && result->scale >= -8192 && result->scale <= 3;
}

/* General exact fractions share one denominator per Gaussian coordinate. Its odd part joins
 * the constant recurrence factors; its binary part remains a scale. No fraction is approximated. */
static int capture_rational(const numr_t *original, source_t *source)
{
    if (numr_kind(original) == NUMR_FLOAT || numr_kind(original + 1) == NUMR_FLOAT) return 0;
    number_t values[2] = {0}, numerator[2] = {0}, denominator[2] = {0}, factors[2] = {0};
    number_t coordinates[2] = {0}, common = {0}, odd = {0};
    int status = -1;
    for (unsigned j = 0; j < 2; ++j) {
        values[j] = numr_exact_copy(original + j);
        if (!num_is_valid(values[j]) || !number_real_fraction_parts(values[j], numerator + j, denominator + j))
            goto finish;
        number_integer_view_t n, d;
        if (!num_integer_borrow(numerator + j, &n) || !num_integer_borrow(denominator + j, &d)) goto finish;
        if (n.count > 104 || d.count > 129) { status = 0; goto finish; }
    }
    common = num_lcm(denominator[0], denominator[1]);
    if (!num_is_valid(common)) goto finish;
    size_t shift = num_scan_bit(common, 0, true);
    if (shift > 8192) { status = 0; goto finish; }
    odd = number_shr_floor(common, (long)shift);
    if (!num_is_valid(odd)) goto finish;
    for (unsigned j = 0; j < 2; ++j) {
        factors[j] = num_divexact(common, denominator[j]);
        if (!num_is_valid(factors[j])) goto finish;
        coordinates[j] = num_mul(numerator[j], factors[j]);
        if (!num_is_valid(coordinates[j])) goto finish;
    }
    source->exact[0] = coordinates[0]; coordinates[0] = (number_t){0};
    source->exact[1] = coordinates[1]; coordinates[1] = (number_t){0};
    source->exact[2] = odd; odd = (number_t){0};
    for (unsigned j = 0; j < 3; ++j) {
        if (!num_integer_borrow(source->exact + j, source->exact_view + j)) goto finish;
        if (source->exact_view[j].count > 104) { status = 0; goto finish; }
    }
    for (unsigned j = 0; j < 2; ++j) {
        number_integer_view_t *input = source->exact_view + j;
        source->view[j] = (numf_view_t){.words = input->words, .count = input->count,
                                       .scale = -(int64_t)shift, .negative = input->negative};
        numf_t *bounded = numr_float_copy(original + j, 64);
        numf_view_t bounded_view;
        if (!bounded || !numf_borrow(bounded, &bounded_view)) { numf_free(bounded); goto finish; }
        double approximate = numf_trial_value(&bounded_view);
        if (j) source->imaginary = approximate;
        else source->real = approximate;
        numf_free(bounded);
    }
    source->rational = true;
    status = 1;
finish:
    for (unsigned j = 0; j < 2; ++j) {
        num_destroy(values + j); num_destroy(numerator + j); num_destroy(denominator + j);
        num_destroy(factors + j); num_destroy(coordinates + j);
    }
    num_destroy(&common); num_destroy(&odd);
    return status;
}

static int load_source(const numr_t *original, source_t *source, bool argument,
                       double argument_limit, size_t *width)
{
    int status = capture(original, source->view, source->owned);
    if (status > 0) status = capture(original + 1, source->view + 1, source->owned + 1);
    if (status < 0) return status;
    if (!status) {
        numf_clear(source->owned, 2);
        status = capture_rational(original, source);
        if (status <= 0) return status;
    }
    source->scale = source->view[0].scale < source->view[1].scale ?
                    source->view[0].scale : source->view[1].scale;
    if (source->scale > 0) source->scale = 0;
    if (!source->rational) {
        source->real = source->view[0].count ? numf_trial_value(source->view) : 0;
        source->imaginary = source->view[1].count ? numf_trial_value(source->view + 1) : 0;
    }
    source->uncertainty = (fabs(source->real) + fabs(source->imaginary) + 1) * 0x1p-46;
    if (argument) {
        if (!(fabs(source->real) + fabs(source->imaginary) <= argument_limit)) return 0;
    } else if (source->real < -.75 || source->real > 5 || fabs(source->imaginary) > 1 ||
               fabs(source->real) + fabs(source->imaginary) < .0625) return 0;
    for (unsigned i = 0; i < 2; ++i) {
        size_t count = source->view[i].count;
        size_t shifted = count ? count + (size_t)(source->view[i].scale - source->scale + 63) / 64 : 0;
        if (*width < shifted) *width = shifted;
    }
    size_t increment = (size_t)(-source->scale + 64 + 13) / 64;
    if (source->rational) increment += source->exact_view[2].count;
    if (*width < increment) *width = increment;
    return 1;
}

static double early_ratio(const source_t *sources, size_t p, size_t q, unsigned n, double argument)
{
    double ratio = nextafter(argument / (n + 1), INFINITY);
    for (size_t i = 0; i < p + q; ++i) {
        double error = sources[i].uncertainty + (n + 1) * 0x1p-46;
        double real = fabs(sources[i].real + n), imaginary = fabs(sources[i].imaginary);
        if (i < p)
            ratio = nextafter(ratio * nextafter(real + imaginary + 2 * error, INFINITY), INFINITY);
        else {
            double lower = fmax(real - error, imaginary - error);
            if (!(lower > 0)) return INFINITY;
            ratio = nextafter(ratio / nextafter(lower, -INFINITY), INFINITY);
        }
    }
    return ratio;
}

/* The Euclidean term error grows by rho*E plus the complete local truncation radius.
 * For n>=32 the supported rectangle proves rho<3/4 uniformly. The 0F1 lane also admits
 * argument one-norm through1.000001: its later ratio is at most
 * 1.000002/((n+1)*(n-.750002)) <1/500. Every coordinate remains below six, preserving
 * the shared prefix sensitivity bound. Early ratios still propagate their actual upper bounds. */
int num_hypergeometric_fixed(const numr_t *original, size_t p, size_t q, bool nonreal, bool real_result,
                              size_t precision, numf_t **result)
{
    if (!precision || precision > 6656 || p + q > 4 || p > q + 1) return 0;
    source_t sources[5] = {0};
    uint64_t *storage = NULL;
    int status = 0;
    size_t width = 1, count = p + q + 1;
    bool dyadic = true;
    double argument_limit = p == 0 && q == 1 ? 1.000001 : .500001;
    for (size_t i = 0; i < count; ++i) {
        int loaded = load_source(original + 2 * i, sources + i, i + 1 == count, argument_limit, &width);
        if (loaded <= 0) { status = loaded; goto finish; }
        dyadic = dyadic && !sources[i].rational;
    }
    bool polynomial = dyadic && p == 1 && q == 1 && precision >= 384 && width > 4 &&
                      sources[1].view[1].count;
    size_t fraction_words = (precision + 128 + 63) / 64, fw = fraction_words + 1;
    size_t capacity = fw + 16 * (width + 1) + 32, used = 0;
    storage = calloc((44 + (polynomial ? 12 : 0)) * capacity + 8 * fw, sizeof(*storage));
    if (!storage) { status = -1; goto finish; }
    int64_t scale = sources[count - 1].scale;
    for (size_t i = 0; i < count; ++i) {
        sources[i].integer = pair_slot(storage, &used, capacity);
        sources[i].odd = slot(storage, &used, capacity);
        sources[i].odd.count = 1; sources[i].odd.words[0] = 1;
        if (sources[i].rational) {
            sources[i].odd.count = sources[i].exact_view[2].count;
            memcpy(sources[i].odd.words, sources[i].exact_view[2].words,
                    sources[i].odd.count * sizeof(uint64_t));
        }
        for (unsigned j = 0; j < 2; ++j) {
            span_t *value = sources[i].integer.part + j;
            numf_view_t *input = sources[i].view + j;
            size_t shift = (size_t)(input->scale - sources[i].scale);
            value->count = num_integer_shift_left_span(value->words, input->words, input->count, shift);
            value->negative = value->count && input->negative;
        }
        if (i < p + q) scale += i < p ? sources[i].scale : -sources[i].scale;
    }
    gaussian_t numerators[2], denominators[2], coefficient, factor;
    for (unsigned i = 0; i < 2; ++i) {
        numerators[i] = pair_slot(storage, &used, capacity);
        denominators[i] = pair_slot(storage, &used, capacity);
    }
    coefficient = pair_slot(storage, &used, capacity);
    factor = pair_slot(storage, &used, capacity);
    span_t temporary[4];
    for (unsigned i = 0; i < 4; ++i) temporary[i] = slot(storage, &used, capacity);
    gaussian_t multiplied = pair_slot(storage, &used, capacity);
    span_t increment = slot(storage, &used, capacity), norm = slot(storage, &used, capacity);
    span_t combined = slot(storage, &used, capacity), shifted = slot(storage, &used, capacity);
    span_t quotient = slot(storage, &used, capacity), remainder = slot(storage, &used, capacity);
    gaussian_t initial = pair_slot(storage, &used, capacity);
    span_t denominator_constant = slot(storage, &used, capacity);
    span_t normalised[2] = {slot(storage, &used, capacity), slot(storage, &used, capacity)};
    gaussian_t polynomial_numerator[4];
    span_t polynomial_denominator[4];
    if (polynomial) {
        for (unsigned i = 0; i < 4; ++i) {
            polynomial_numerator[i] = pair_slot(storage, &used, capacity);
            polynomial_denominator[i] = slot(storage, &used, capacity);
        }
    }
    gaussian_t term = pair_slot(storage, &used, fw), next = pair_slot(storage, &used, fw);
    gaussian_t positive = pair_slot(storage, &used, fw), negative = pair_slot(storage, &used, fw);
    gaussian_t constant_numerator = sources[count - 1].integer;
    unsigned position = 0;
    for (size_t i = p; i < p + q; ++i) {
        gaussian_t multiplier = {.part = {sources[i].odd, {0}}};
        if (!pair_product(constant_numerator, multiplier, numerators + position, temporary, capacity)) goto failed;
        constant_numerator = numerators[position]; position ^= 1;
    }
    for (unsigned j = 0; j < 2; ++j) {
        initial.part[j].count = constant_numerator.part[j].count;
        initial.part[j].negative = constant_numerator.part[j].negative;
        memcpy(initial.part[j].words, constant_numerator.part[j].words,
                initial.part[j].count * sizeof(uint64_t));
    }
    span_t constant_denominator = sources[count - 1].odd, *destination = &denominator_constant;
    for (size_t i = 0; i < p; ++i) {
        if (!product(constant_denominator, sources[i].odd, destination, capacity)) goto failed;
        constant_denominator = *destination;
        destination = destination == &denominator_constant ? &norm : &denominator_constant;
    }
    if (constant_denominator.words != denominator_constant.words) {
        denominator_constant.count = constant_denominator.count;
        memcpy(denominator_constant.words, constant_denominator.words,
                constant_denominator.count * sizeof(uint64_t));
    }
    term.part[0].words[fraction_words] = positive.part[0].words[fraction_words] = 1;
    term.part[0].count = positive.part[0].count = fw;
    size_t fractional = 64 * fraction_words;
    uint64_t term_error = 0, sum_error = 0;
    double argument = nextafter((fabs(sources[count - 1].real) + fabs(sources[count - 1].imaginary)) *
                                (1 + 0x1p-46), INFINITY);
    unsigned coordinates = nonreal && !real_result ? 2 : 1;
    for (unsigned n = 0; n < 8192; ++n) {
        uint64_t integer = n, index = n + 1;
        gaussian_t numerator = initial;
        size_t leading = span_bits(term.part), other = span_bits(term.part + 1);
        if (leading < other) leading = other;
        size_t keep = (leading + 192 + 63) / 64, dropped = 0;
        int64_t step_scale = scale;
        bool shortened = false;
        if (dyadic && !polynomial) {
            numerator = prefix(numerator, keep, &dropped);
            step_scale += 64 * (int64_t)dropped;
            shortened = dropped != 0;
        }
        gaussian_t ratio;
        span_t divisor;
        if (polynomial && n >= 4) {
            ratio = polynomial_numerator[0]; divisor = polynomial_denominator[0];
        } else {
            gaussian_t denominator = {.part = {{.words = &index, .count = 1}, {0}}};
            unsigned positions[2] = {0};
            if (denominator_constant.count != 1 || denominator_constant.words[0] != 1) {
                if (!product(denominator.part[0], denominator_constant, denominators[0].part, capacity)) goto failed;
                denominator = denominators[0]; denominator.part[1].count = 0;
                positions[1] = 1;
            }
            for (size_t i = 0; i < p + q; ++i) {
                unsigned side = i < p ? 0 : 1;
                gaussian_t source = sources[i].integer;
                int64_t source_scale = sources[i].scale;
                if (dyadic && !polynomial) {
                    source = prefix(source, keep, &dropped);
                    source_scale += 64 * (int64_t)dropped;
                    step_scale += (side ? -64 : 64) * (int64_t)dropped;
                    shortened = shortened || dropped != 0;
                }
                span_t multiple = {.words = &integer, .count = n ? 1 : 0};
                if (sources[i].odd.count != 1 || sources[i].odd.words[0] != 1) {
                    if (!product(multiple, sources[i].odd, temporary, capacity)) goto failed;
                    multiple = temporary[0];
                }
                increment.count = num_integer_shift_left_span(increment.words, multiple.words, multiple.count,
                                                               (size_t)-source_scale);
                increment.negative = false;
                if (!add(source.part[0], increment, false, factor.part, capacity)) goto failed;
                factor.part[1] = source.part[1];
                gaussian_t *destination = side ? denominators + positions[side] : numerators + positions[side];
                if (!pair_product(side ? denominator : numerator, factor, destination, temporary, capacity)) goto failed;
                if (side) denominator = *destination;
                else numerator = *destination;
                positions[side] ^= 1;
            }
            ratio = numerator;
            divisor = denominator.part[0];
            if (!denominator.part[1].count) {
                if (divisor.negative) {
                    ratio.part[0].negative = !ratio.part[0].negative;
                    ratio.part[1].negative = !ratio.part[1].negative;
                }
                divisor.negative = false;
            } else {
                gaussian_t conjugate = denominator;
                conjugate.part[1].negative = !conjugate.part[1].negative;
                if (!pair_product(numerator, conjugate, &coefficient, temporary, capacity) ||
                    !product(denominator.part[0], denominator.part[0], temporary, capacity) ||
                    !product(denominator.part[1], denominator.part[1], temporary + 1, capacity) ||
                    !add(temporary[0], temporary[1], false, &norm, capacity)) goto failed;
                ratio = coefficient; divisor = norm;
            }
        }
        if (polynomial) {
            if (n < 4) {
                /* Cancel the factorial index before taking differences: the numerator is
                 * quadratic and the positive denominator cubic, instead of cubic/quartic. */
                if (!cancel_index(ratio.part, index) || !cancel_index(ratio.part + 1, index) ||
                    !cancel_index(&divisor, index)) goto finish;
                for (unsigned j = 0; j < 2; ++j) copy(polynomial_numerator[n].part + j, ratio.part[j]);
                copy(polynomial_denominator + n, divisor);
                if (n == 3) {
                    for (unsigned order = 1; order < 4; ++order)
                        for (unsigned k = 4; k-- > order;) {
                            for (unsigned j = 0; j < 2; ++j)
                                if (!difference(polynomial_numerator[k].part + j,
                                    polynomial_numerator[k - 1].part[j], true, &combined, capacity)) goto failed;
                            if (!difference(polynomial_denominator + k, polynomial_denominator[k - 1],
                                             true, &combined, capacity)) goto failed;
                        }
                    for (unsigned k = 0; k < 3; ++k)
                        if (!advance(polynomial_numerator, polynomial_denominator, &combined, capacity)) goto failed;
                }
            }
            ratio = prefix(ratio, keep, &dropped);
            step_scale += 64 * (int64_t)dropped;
            shortened = dropped != 0;
            gaussian_t real = {.part = {divisor, {0}}};
            real = prefix(real, keep, &dropped); divisor = real.part[0];
            step_scale -= 64 * (int64_t)dropped;
            shortened = shortened || dropped != 0;
        }
        if (!divisor.count) goto finish;
        /* Each original coordinate is below six. Keeping ceil((L+192)/64) high words loses
         * less than 2^(-L-124) in each source coordinate. Throughout this rectangle, n<8192,
         * |n+a|<2^14 and every original/shortened lower factor has norm above 2^-6. With at
         * most four parameter factors, a 2^96 Lipschitz bound covers the complete coefficient.
         * Multiplication by the stored term (<2^(L+1) grid units) therefore adds less than
         * one grid unit of error. The reduced 1F1 coefficient polynomials are below 2^41,
         * with their positive denominator above 2^-10. A 2^52 sensitivity bound therefore
         * leaves their prefix error below one unit too. Two extra Euclidean units cover that loss. */
        unsigned units = shortened ? 4 : 2;
        if (coordinates == 2 && !pair_product(term, ratio, &multiplied, temporary, capacity)) goto failed;
        for (unsigned j = 0; j < coordinates; ++j) {
            span_t component = multiplied.part[j];
            if (coordinates == 1) {
                if (!product(term.part[0], ratio.part[j], temporary, capacity) ||
                    !product(term.part[1], ratio.part[1 - j], temporary + 1, capacity) ||
                    !add(temporary[0], temporary[1], !j, &combined, capacity)) goto failed;
                component = combined;
            }
            if (step_scale >= 0) {
                if (component.count + ((size_t)step_scale + 63) / 64 > capacity) goto finish;
                shifted.count = num_integer_shift_left_span(shifted.words, component.words, component.count,
                                                             (size_t)step_scale);
            } else {
                number_integer_view_t input = view(&component);
                shifted.count = num_integer_shift_right_words(shifted.words, &input, (size_t)-step_scale, NULL, NULL);
            }
            if (shifted.count == SIZE_MAX) goto failed;
            if (divide(shifted, divisor, fw, capacity, &quotient, &remainder, normalised, &units) < 0) goto failed;
            if (quotient.count > fw) goto finish;
            next.part[j].count = quotient.count;
            next.part[j].negative = quotient.count && component.negative;
            memcpy(next.part[j].words, quotient.words, quotient.count * sizeof(uint64_t));
            memset(next.part[j].words + quotient.count, 0, (fw - quotient.count) * sizeof(uint64_t));
            span_t *sum = next.part[j].negative ? negative.part + j : positive.part + j;
            if (num_integer_accumulate_words(sum->words, next.part[j].words, fw, false)) goto finish;
        }
        gaussian_t swap = term; term = next; next = swap;
        if (polynomial && n >= 3 &&
            !advance(polynomial_numerator, polynomial_denominator, &combined, capacity)) goto failed;
        if (n < 32) {
            double propagated = nextafter(term_error * early_ratio(sources, p, q, n, argument), INFINITY);
            if (!(propagated < 0x1p60)) goto finish;
            term_error = (uint64_t)ceil(propagated) + units;
        } else term_error = (3 * term_error + 3) / 4 + units;
        if (__builtin_add_overflow(sum_error, term_error, &sum_error)) goto finish;
        size_t largest = span_bits(term.part), imaginary = span_bits(term.part + 1);
        if (largest < imaginary) largest = imaginary;
        if (n < 32 || largest > fractional - precision - 24) continue;
        size_t error_bits = largest + 4;
        if (error_bits < bits(sum_error) + 1u) error_bits = bits(sum_error) + 1u;
        if (error_bits < bits(term_error) + 4u) error_bits = bits(term_error) + 4u;
        numf_t *rounded[2] = {0};
        status = 1;
        for (unsigned j = 0; j < coordinates && status > 0; ++j) {
            positive.part[j].count = negative.part[j].count = fw;
            while (positive.part[j].count && !positive.part[j].words[positive.part[j].count - 1])
                --positive.part[j].count;
            while (negative.part[j].count && !negative.part[j].words[negative.part[j].count - 1])
                --negative.part[j].count;
            if (!add(positive.part[j], negative.part[j], true, &combined, capacity)) { status = -1; break; }
            numf_t *value = numf_from_words(combined.words, combined.count, -(int64_t)fractional,
                                            combined.negative, 64 * fw);
            status = value ? numf_round_absolute(value, (__int128)error_bits + 1 - fractional,
                                                  precision, rounded + j) : -1;
            numf_free(value);
        }
        if (status > 0 && nonreal && real_result) {
            rounded[1] = numf_small(0, precision);
            if (!rounded[1]) status = -1;
        }
        if (status > 0) { result[0] = rounded[0]; result[1] = rounded[1]; }
        else numf_clear(rounded, 2);
        goto finish;
    }
    goto finish;
failed:
    status = errno == EOVERFLOW ? 0 : -1;
finish:
    free(storage);
    for (size_t i = 0; i < count; ++i) {
        numf_clear(sources[i].owned, 2);
        for (unsigned j = 0; j < 3; ++j) num_destroy(sources[i].exact + j);
    }
    return status;
}
