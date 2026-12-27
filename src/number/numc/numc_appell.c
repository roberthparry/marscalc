/**
 * @file numc_appell.c
 * @brief Native Lauricella and Appell total-degree work with propagated absolute error bounds.
 *
 * The defining generating function supplies a bounded coefficient recurrence. Positive scaled
 * bounds track source capture, recurrence arithmetic, common weights and the omitted defining-series
 * tail separately. Binary64 bound mantissas never supply result digits; numerical work stays in numf.
 * Selected accuracy, admitted-domain and owning-timing qualification is recorded separately.
 */
#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_APPELL_INTERNAL_ACCESS
#include "number_appell.h"
#define MARS_NUMC_ZETA_INTERNAL_ACCESS
#include "numc_zeta.h"
#define MARS_NUMC_DIRICHLET_INTERNAL_ACCESS
#include "numc_dirichlet.h"
#define MARS_NUMC_APPELL_GRID_INTERNAL_ACCESS
#include "numc_appell_grid.h"

typedef struct {
    double fraction;
    __int128 exponent;
} positive_bound_t;

/* One positive binary64 successor covers a basic operation's rounding in every host mode. */
static double upward(double value)
{
    uint64_t bits;
    memcpy(&bits, &value, sizeof(bits));
    ++bits;
    memcpy(&value, &bits, sizeof(value));
    return value;
}

static positive_bound_t normalise_bound(double value, __int128 exponent)
{
    if (!value) return (positive_bound_t){0};
    int shift;
    double fraction = frexp(value, &shift);
    return (positive_bound_t){fraction, exponent + shift};
}

static positive_bound_t bound_power(__int128 exponent)
{
    return (positive_bound_t){0.5, exponent + 1};
}

static positive_bound_t bound_add(positive_bound_t a, positive_bound_t b)
{
    if (!a.fraction) return b;
    if (!b.fraction) return a;
    if (a.exponent < b.exponent) { positive_bound_t temporary = a; a = b; b = temporary; }
    __int128 distance = a.exponent - b.exponent;
    double smaller = distance > 1074 ? 0 : ldexp(b.fraction, -(int)distance);
    return normalise_bound(upward(a.fraction + smaller), a.exponent);
}

static positive_bound_t bound_product(positive_bound_t a, positive_bound_t b)
{
    if (!a.fraction || !b.fraction) return (positive_bound_t){0};
    return normalise_bound(upward(a.fraction * b.fraction), a.exponent + b.exponent);
}

static positive_bound_t bound_scale(positive_bound_t value, double upper_factor)
{
    return bound_product(value, normalise_bound(upper_factor, 0));
}

static positive_bound_t bound_shift(positive_bound_t value, __int128 shift)
{
    value.exponent += shift;
    return value;
}

/* Read at most two high words, rounding the magnitude upwards without converting its exponent. */
static positive_bound_t bound_coordinate(const numf_t *source)
{
    if (!source) return (positive_bound_t){0};
    numf_view_t view;
    if (!numf_borrow(source, &view)) return (positive_bound_t){INFINITY, 0};
    if (!view.count) return (positive_bound_t){0};
    size_t last = view.count - 1;
    uint64_t high = view.words[last];
    unsigned bits = 64u - (unsigned)__builtin_clzll(high);
    uint64_t leading = high << (64 - bits);
    if (last && bits < 64) leading |= view.words[last - 1] >> bits;
    uint64_t rounded = (leading >> 11) + 1;
    __int128 exponent = (__int128)view.scale + (__int128)last * 64 + bits;
    return normalise_bound((double)rounded * 0x1p-53, exponent);
}

static positive_bound_t bound_pair(const numc_zeta_pair_t *source)
{
    return bound_add(bound_coordinate(source->part[0]), bound_coordinate(source->part[1]));
}

static double bound_double(positive_bound_t value)
{
    if (!value.fraction) return 0;
    if (!isfinite(value.fraction) || value.exponent > 1023) return INFINITY;
    if (value.exponent < -1073) return DBL_TRUE_MIN;
    return upward(ldexp(value.fraction, (int)value.exponent));
}

static positive_bound_t rounded_pair_error(const numc_zeta_pair_t *value, size_t working)
{
    return bound_shift(bound_pair(value), 8 - (__int128)working);
}

/* Product errors include the cross term rather than assuming that earlier errors are negligible. */
static positive_bound_t propagated_product_error(const numc_zeta_pair_t *a, positive_bound_t a_error,
                                                 const numc_zeta_pair_t *b, positive_bound_t b_error,
                                                 const numc_zeta_pair_t *result, size_t working)
{
    positive_bound_t first = bound_product(bound_add(bound_pair(a), a_error), b_error);
    positive_bound_t second = bound_product(bound_pair(b), a_error);
    return bound_add(bound_add(first, second), rounded_pair_error(result, working));
}

static bool complete(const numc_zeta_pair_t *value)
{
    return value->part[0] != NULL;
}

static bool replace_pair(numc_zeta_pair_t *value, numc_zeta_pair_t replacement)
{
    if (!complete(&replacement)) { numc_zeta_pair_clear(&replacement); return false; }
    numc_zeta_pair_clear(value);
    *value = replacement;
    return true;
}

static numc_zeta_pair_t clone_pair(const numc_zeta_pair_t *value, size_t working)
{
    return numc_zeta_pair_with_long(value, 1, NUMF_MULTIPLY, working);
}

static numc_zeta_pair_t add_integer(const numc_zeta_pair_t *value, long integer, size_t working)
{
    numc_zeta_pair_t offset = numc_zeta_pair_small(integer, working);
    numc_zeta_pair_t result = complete(&offset) ? numc_zeta_pair_binary(value, &offset, NUMF_ADD, working) :
                                               (numc_zeta_pair_t){0};
    numc_zeta_pair_clear(&offset);
    return result;
}

/* Original ordinary coordinates retain all stored digits; exact and named values recapture at work+32. */
static numc_zeta_pair_t capture_pair(const numr_t *const *sources, size_t working)
{
    return numc_zeta_pair_capture(sources, working);
}

/* Build A(t)=product(1-x_j*t) and B(t)=sum(b_j*x_j*product_{k!=j}(1-x_k*t)).
 * Descending updates preserve every old coefficient until its final use. */
static bool fd_polynomials(const numc_zeta_pair_t *parameters, const numc_zeta_pair_t *arguments,
                           size_t variables, size_t working, numc_zeta_pair_t *a, numc_zeta_pair_t *b)
{
    a[0] = numc_zeta_pair_small(1, working);
    if (!complete(a)) return false;
    for (size_t j = 0; j < variables; ++j) {
        numc_zeta_pair_t bx = numc_zeta_pair_product(parameters + j, arguments + j, working);
        if (!complete(&bx)) return false;
        bool ok = true;
        for (size_t remaining = j + 1; ok && remaining; --remaining) {
            size_t k = remaining - 1;
            numc_zeta_pair_t term = numc_zeta_pair_product(&bx, a + k, working), next = {0};
            if (k && complete(&term)) {
                numc_zeta_pair_t product = numc_zeta_pair_product(arguments + j, b + k - 1, working);
                if (complete(&product)) next = numc_zeta_pair_binary(&term, &product, NUMF_SUBTRACT, working);
                numc_zeta_pair_clear(&product);
            } else if (complete(&term)) next = clone_pair(&term, working);
            numc_zeta_pair_clear(&term);
            if (k < j && complete(&next)) {
                numc_zeta_pair_t sum = numc_zeta_pair_binary(&next, b + k, NUMF_ADD, working);
                numc_zeta_pair_clear(&next); next = sum;
            }
            ok = replace_pair(b + k, next);
        }
        numc_zeta_pair_clear(&bx);
        for (size_t remaining = j + 1; ok && remaining; --remaining) {
            size_t k = remaining;
            numc_zeta_pair_t product = numc_zeta_pair_product(arguments + j, a + k - 1, working), next = {0};
            if (complete(&product))
                next = k <= j ? numc_zeta_pair_binary(a + k, &product, NUMF_SUBTRACT, working) :
                    numc_zeta_pair_with_long(&product, -1, NUMF_MULTIPLY, working);
            numc_zeta_pair_clear(&product);
            ok = replace_pair(a + k, next);
        }
        if (!ok) return false;
    }
    return true;
}

/* The future majorant ratio decreases for every later integer once n+1 is positive. */
static double future_ratio(double radius, double upper, double total_parameters, size_t n, bool bounded_weight)
{
    double denominator = (double)n + 0.5;
    double first = bounded_weight ? 1 : upward(1 + upward(upward(upper + 0.5) / denominator));
    double excess = total_parameters > 1 ? upward(total_parameters - 1) : 0;
    double second = upward(1 + upward(excess / ((double)n + 1)));
    return upward(upward(radius * first) * second);
}

/* This independent majorant concerns the defining series, not the computed recurrence coefficients. */
static positive_bound_t next_majorant(positive_bound_t previous, double radius, double upper,
                                      double total_parameters, size_t n, bool bounded_weight)
{
    double first = bounded_weight ? 1 : upward(upward((double)n + upper) / ((double)n + 0.5));
    double second = upward(upward((double)n + total_parameters) / ((double)n + 1));
    return bound_scale(previous, upward(upward(radius * first) * second));
}

/* One recurrence update keeps its input coefficients live until every factor has been consumed. */
static bool fd_coefficient(const numc_zeta_pair_t *a, const numc_zeta_pair_t *b,
                           const numc_zeta_pair_t *coefficients, const positive_bound_t *errors,
                           size_t variables, size_t n, size_t working, positive_bound_t construction_error,
                           numc_zeta_pair_t *result, positive_bound_t *result_error)
{
    numc_zeta_pair_t sum = {0};
    positive_bound_t error = {0};
    bool ok = true;
    size_t used = n < variables ? n + 1 : variables;
    for (size_t k = 0; ok && k < used; ++k) {
        size_t index = (n - k) % variables;
        numc_zeta_pair_t product = {0}, factor = {0};
        if (n == k) factor = clone_pair(b + k, working);
        else {
            product = numc_zeta_pair_with_long(a + k + 1, (long)(n - k), NUMF_MULTIPLY, working);
            if (complete(&product)) factor = numc_zeta_pair_binary(b + k, &product, NUMF_SUBTRACT, working);
        }
        numc_zeta_pair_clear(&product);
        numc_zeta_pair_t term = complete(&factor) ? numc_zeta_pair_product(&factor, coefficients + index, working) :
                                                   (numc_zeta_pair_t){0};
        numc_zeta_pair_t next = {0};
        if (complete(&term)) {
            if (k) next = numc_zeta_pair_binary(&sum, &term, NUMF_ADD, working);
            else { next = term; term = (numc_zeta_pair_t){0}; }
        }
        ok = complete(&next);
        if (ok) {
            positive_bound_t factor_error = bound_add(bound_scale(construction_error, (double)n + 2),
                                                       rounded_pair_error(&factor, working));
            positive_bound_t term_error = propagated_product_error(&factor, factor_error, coefficients + index,
                                                                    errors[index], k ? &term : &next, working);
            error = bound_add(bound_add(error, term_error), rounded_pair_error(&next, working));
            ok = replace_pair(&sum, next);
        } else numc_zeta_pair_clear(&next);
        numc_zeta_pair_clear(&term); numc_zeta_pair_clear(&factor);
    }
    numc_zeta_pair_t value = ok ? numc_zeta_pair_with_long(&sum, (long)n + 1, NUMF_DIVIDE, working) :
                                 (numc_zeta_pair_t){0};
    numc_zeta_pair_clear(&sum);
    if (!complete(&value)) { numc_zeta_pair_clear(&value); return false; }
    error = bound_add(bound_scale(error, upward(1.0 / ((double)n + 1))), rounded_pair_error(&value, working));
    *result = value; *result_error = error;
    return true;
}

/* Rebuild a+n and c+n from their captures rather than drifting the shifted source through repeated additions. */
static bool fd_weight(const numc_zeta_pair_t *a, const numc_zeta_pair_t *c, size_t n, size_t working,
                      numc_zeta_pair_t *weight, positive_bound_t *error)
{
    numc_zeta_pair_t upper = add_integer(a, (long)n, working), lower = add_integer(c, (long)n, working);
    numc_zeta_pair_t ratio = complete(&upper) && complete(&lower) ?
        numc_zeta_pair_quotient(&upper, &lower, working) : (numc_zeta_pair_t){0};
    numc_zeta_pair_t next = complete(&ratio) ? numc_zeta_pair_product(weight, &ratio, working) :
                                             (numc_zeta_pair_t){0};
    bool ok = complete(&next);
    if (ok) {
        /* Re(c)>1/4 bounds reciprocal sensitivity independently of numerator cancellation;
         * the deliberately wider32-bit allowance covers both finite and disk-series admission. */
        positive_bound_t ratio_error = bound_scale(bound_power(32 - (__int128)working), (double)n + 1);
        positive_bound_t next_error = propagated_product_error(weight, *error, &ratio, ratio_error, &next, working);
        ok = replace_pair(weight, next);
        if (ok) *error = next_error;
    } else numc_zeta_pair_clear(&next);
    numc_zeta_pair_clear(&ratio); numc_zeta_pair_clear(&lower); numc_zeta_pair_clear(&upper);
    return ok;
}

/* A separate positive majorant permits termination even when computed terms cancel or vanish. */
static bool fd_series(const numc_zeta_pair_t *common, const numc_zeta_pair_t *lower,
                      const numc_zeta_pair_t *a, const numc_zeta_pair_t *b, size_t variables,
                      double radius, double upper_bound, double parameter_bound, bool bounded_weight, size_t working,
                      size_t degree, positive_bound_t construction_error,
                      numc_zeta_pair_t *result, __int128 *absolute_error)
{
    numc_zeta_pair_t coefficients[16] = {0}, sum = numc_zeta_pair_small(1, working);
    numc_zeta_pair_t weight = numc_zeta_pair_small(1, working);
    coefficients[0] = numc_zeta_pair_small(1, working);
    positive_bound_t errors[16] = {0}, sum_error = {0}, weight_error = {0};
    positive_bound_t majorant = bound_power(0), tail = {0};
    bool ok = complete(&sum) && complete(&weight) && complete(coefficients), converged = false;
    for (size_t n = 0; ok && n < 65536; ++n) {
        numc_zeta_pair_t coefficient = {0};
        positive_bound_t coefficient_error;
        ok = fd_coefficient(a, b, coefficients, errors, variables, n, working, construction_error,
                             &coefficient, &coefficient_error) &&
             fd_weight(common, lower, n, working, &weight, &weight_error);
        numc_zeta_pair_t term = ok ? numc_zeta_pair_product(&weight, &coefficient, working) :
                                    (numc_zeta_pair_t){0};
        numc_zeta_pair_t next = complete(&term) ? numc_zeta_pair_binary(&sum, &term, NUMF_ADD, working) :
                                                 (numc_zeta_pair_t){0};
        ok = ok && complete(&next);
        if (ok) {
            positive_bound_t term_error = propagated_product_error(&weight, weight_error, &coefficient,
                                                                    coefficient_error, &term, working);
            sum_error = bound_add(bound_add(sum_error, term_error), rounded_pair_error(&next, working));
            ok = replace_pair(&sum, next);
        } else numc_zeta_pair_clear(&next);
        numc_zeta_pair_clear(&term);
        if (ok) {
            size_t index = (n + 1) % variables;
            ok = replace_pair(coefficients + index, coefficient);
            errors[index] = coefficient_error;
        } else numc_zeta_pair_clear(&coefficient);
        if (!ok) break;
        if (n + 1 == degree) { converged = true; break; }
        if (degree != SIZE_MAX) continue;
        majorant = next_majorant(majorant, radius, upper_bound, parameter_bound, n, bounded_weight);
        double ratio = future_ratio(radius, upper_bound, parameter_bound, n + 1, bounded_weight);
        if (ratio < 1) {
            double distance = nextafter(1 - ratio, -INFINITY);
            tail = bound_scale(majorant, upward(ratio / distance));
            positive_bound_t magnitude = bound_pair(&sum);
            if (tail.exponent < magnitude.exponent - (__int128)working + 32) {
                converged = true; break;
            }
        }
    }
    for (size_t k = 0; k < variables; ++k) numc_zeta_pair_clear(coefficients + k);
    numc_zeta_pair_clear(&weight);
    if (!ok || !converged) {
        numc_zeta_pair_clear(&sum);
        if (ok) errno = ERANGE;
        return false;
    }
    positive_bound_t total_error = bound_add(sum_error, tail);
    *result = sum;
    *absolute_error = total_error.fraction ? total_error.exponent : INT64_MIN;
    return true;
}

typedef numc_appell_grid_t fixed_span_t;

static number_integer_view_t fixed_view(const fixed_span_t *value)
{
    return numc_appell_grid_view(value);
}

static void fixed_normalise(fixed_span_t *value)
{
    numc_appell_grid_normalise(value);
}

static bool fixed_product(const fixed_span_t *source, __int128 factor, size_t capacity, fixed_span_t *result)
{
    return numc_appell_grid_product_word(source, factor, capacity, result);
}

static bool fixed_sum(const fixed_span_t *a, const fixed_span_t *b, bool subtract,
                       size_t capacity, fixed_span_t *result)
{
    return numc_appell_grid_sum(a, b, subtract, capacity, result);
}

static positive_bound_t fixed_factor_bound(__int128 factor, unsigned bits)
{
    if (!factor) return (positive_bound_t){0};
    unsigned __int128 magnitude = factor < 0 ? -(unsigned __int128)factor : (unsigned __int128)factor;
    return normalise_bound(upward((double)(uint64_t)magnitude), -(__int128)bits);
}

/* Every source is captured exactly before choosing a common binary denominator. */
static int fixed_components(const numr_t *const *sources, unsigned count, unsigned stride,
                             __int128 *integers, unsigned *bits)
{
    return numc_appell_grid_dyadics(sources, count, stride, integers, bits);
}

static int fixed_sources(const numr_t *const *sources, __int128 integers[6], unsigned *bits)
{
    for (unsigned k = 0; k < 6; ++k) if (!numr_is_zero(sources[2 * k + 1])) return 0;
    return fixed_components(sources, 6, 2, integers, bits);
}

static unsigned __int128 fixed_magnitude(__int128 value)
{
    return value < 0 ? -(unsigned __int128)value : (unsigned __int128)value;
}

/* The common weight is exactly a/(a+n); every quotient truncates by less than one grid unit. */
static int fixed_real_small(const numr_t *const *sources, size_t precision, numf_t **result)
{
    if (!sources || !result || !precision) { errno = EINVAL; return -1; }
    if (precision > 8192) return 0;
    for (unsigned k = 0; k < 12; ++k) if (!sources[k]) { errno = EINVAL; return -1; }
    __int128 values[6];
    unsigned bits;
    int status = fixed_sources(sources, values, &bits);
    if (status <= 0) return status;
    uint64_t denominator = (uint64_t)1 << bits;
    __int128 d = denominator, d2 = d * d;
    if (values[0] <= 0 || values[0] > 128 * d || values[1] - values[0] != d ||
        fixed_magnitude(values[2]) > (unsigned __int128)(128 * d) ||
        fixed_magnitude(values[4]) > (unsigned __int128)(128 * d) ||
        2 * fixed_magnitude(values[3]) >= denominator || 2 * fixed_magnitude(values[5]) >= denominator) return 0;
    __int128 xy = values[3] * values[5];
    unsigned __int128 contraction = fixed_magnitude(values[3] + values[5]) * denominator + fixed_magnitude(xy);
    if (8 * contraction > (unsigned __int128)(7 * d2)) return 0;
    __int128 forward = (values[2] * values[3] + values[4] * values[5]) * d;
    __int128 forward_step = (values[3] + values[5]) * d2;
    __int128 backward = (values[2] + values[4] - d) * xy, backward_step = xy * d;
    double radius = (double)(fixed_magnitude(values[3]) > fixed_magnitude(values[5]) ?
                              fixed_magnitude(values[3]) : fixed_magnitude(values[5])) / denominator;
    double upper_sum = (double)(fixed_magnitude(values[2]) + fixed_magnitude(values[4])) / denominator;
    if (!radius) { *result = numf_small(1, precision); return *result ? 1 : -1; }
    size_t fractional = precision + 128, capacity = (fractional + 512 + 63) / 64 + 3;
    uint64_t *storage = malloc(9 * capacity * sizeof(*storage));
    if (!storage) return -1;
    fixed_span_t spans[9] = {0};
    for (unsigned k = 0; k < 9; ++k) spans[k].words = storage + k * capacity;
    fixed_span_t previous = spans[0], current = spans[1], next = spans[2];
    fixed_span_t left = spans[3], right = spans[4], numerator = spans[5], term = spans[6];
    fixed_span_t sum = spans[7], next_sum = spans[8];
    memset(current.words, 0, capacity * sizeof(*current.words));
    current.count = fractional / 64 + 1; current.words[fractional / 64] = (uint64_t)1 << (fractional % 64);
    memcpy(sum.words, current.words, current.count * sizeof(*sum.words)); sum.count = current.count;
    positive_bound_t previous_error = {0}, current_error = {0}, sum_error = {0}, majorant = bound_power(0);
    positive_bound_t one = bound_power(0);
    status = 0;
    for (size_t n = 0; n < 65536; ++n) {
        if (!fixed_product(&current, forward, capacity, &left) ||
            !fixed_product(&previous, backward, capacity, &right) ||
            !fixed_sum(&left, &right, true, capacity, &numerator)) break;
        number_integer_view_t source = fixed_view(&numerator);
        next.count = num_integer_shift_right_words(next.words, &source, 3 * bits, NULL, NULL);
        if (next.count == SIZE_MAX) { status = -1; break; }
        if (n) num_integer_divide_word_span(next.words, next.words, next.count, n + 1);
        next.negative = numerator.negative; fixed_normalise(&next);
        if (!fixed_product(&next, values[0], capacity, &left)) break;
        uint64_t weight_denominator = (uint64_t)values[0] + (n + 1) * denominator;
        num_integer_divide_word_span(term.words, left.words, left.count, weight_denominator);
        term.count = left.count; term.negative = left.negative; fixed_normalise(&term);
        if (!fixed_sum(&sum, &term, false, capacity, &next_sum)) break;
        fixed_span_t temporary = sum; sum = next_sum; next_sum = temporary;
        positive_bound_t first_error = bound_product(fixed_factor_bound(forward, 3 * bits), current_error);
        positive_bound_t second_error = bound_product(fixed_factor_bound(backward, 3 * bits), previous_error);
        positive_bound_t next_error = bound_add(bound_scale(bound_add(first_error, second_error),
                                                             upward(1.0 / ((double)n + 1))), one);
        sum_error = bound_add(sum_error, bound_add(next_error, one));
        previous_error = current_error; current_error = next_error;
        temporary = previous; previous = current; current = next; next = temporary;
        majorant = next_majorant(majorant, radius, 0, upper_sum, n, true);
        double ratio = future_ratio(radius, 0, upper_sum, n + 1, true);
        if (ratio < 1) {
            positive_bound_t tail = bound_scale(majorant, upward(ratio / nextafter(1 - ratio, -INFINITY)));
            __int128 magnitude = sum.count ? (__int128)(sum.count - 1) * 64 +
                64 - __builtin_clzll(sum.words[sum.count - 1]) - fractional : 0;
            if (tail.exponent < magnitude - precision - 48) {
                positive_bound_t arithmetic = bound_shift(sum_error, -(__int128)fractional);
                positive_bound_t total_error = bound_add(arithmetic, tail);
                numf_t *captured = numf_from_words(sum.words, sum.count, -(int64_t)fractional, sum.negative,
                                                   sum.count ? 64 * sum.count : 64);
                numf_t *rounded = NULL;
                int accepted = captured ? numf_round_absolute(captured, total_error.exponent + 2,
                                                              precision, &rounded) : -1;
                numf_free(captured);
                if (accepted > 0) { *result = rounded; status = 1; break; }
                numf_free(rounded);
                if (accepted < 0) { status = -1; break; }
                if (tail.exponent + 16 < arithmetic.exponent || arithmetic.exponent > magnitude - precision - 16)
                    break;
            }
        }
        forward += forward_step; backward += backward_step;
    }
    free(storage);
    return status;
}

static positive_bound_t fixed_bound(const fixed_span_t *value, size_t fractional)
{
    if (!value->count) return (positive_bound_t){0};
    size_t last = value->count - 1;
    uint64_t high = value->words[last];
    unsigned bits = 64u - (unsigned)__builtin_clzll(high);
    uint64_t leading = high << (64 - bits);
    if (last && bits < 64) leading |= value->words[last - 1] >> bits;
    return normalise_bound((double)((leading >> 11) + 1) * 0x1p-53,
                            (__int128)last * 64 + bits - fractional);
}

static bool fixed_capture(const numf_t *value, size_t fractional, size_t capacity, fixed_span_t *result)
{
    return numc_appell_grid_capture(value, fractional, capacity, result);
}

static bool fixed_span_product(const fixed_span_t *a, const fixed_span_t *b, size_t capacity, fixed_span_t *result)
{
    return numc_appell_grid_product(a, b, capacity, result);
}

/* Full ordinary coordinates and regenerating named parameters share one bounded word grid.
 * Only the small exact rising difference is specialised; no argument digits are discarded. */
static int fixed_real_wide(const numr_t *const *sources, size_t precision, numf_t **result)
{
    for (unsigned k = 0; k < 6; ++k) if (!numr_is_zero(sources[2 * k + 1])) return 0;
    __int128 common[2];
    unsigned bits;
    int status = fixed_components(sources, 2, 2, common, &bits);
    if (status <= 0) return status;
    uint64_t d = (uint64_t)1 << bits;
    __int128 difference = common[1] - common[0];
    if (common[0] <= 0 || common[0] > 128 * (__int128)d || difference <= 0 ||
        difference > 3 * (__int128)d || difference % d) return 0;
    unsigned rising = (unsigned)(difference / d);
    uint64_t weight_numerator = 1;
    for (unsigned j = 0; j < rising; ++j) {
        unsigned __int128 product = (unsigned __int128)weight_numerator * (common[0] + j * d);
        if (product > UINT64_MAX) return 0;
        weight_numerator = (uint64_t)product;
    }
    size_t fractional = precision + 128, capacity = (2 * fractional + 1024 + 63) / 64 + 3;
    numc_zeta_pair_t captured[4] = {0};
    bool ok = true;
    for (unsigned k = 0; ok && k < 4; ++k) {
        captured[k] = capture_pair(sources + 4 + 2 * k, fractional);
        ok = complete(captured + k) && !captured[k].part[1];
    }
    double radius = 0, parameters = 0;
    if (ok) {
        double x = bound_double(bound_pair(captured + 1)), y = bound_double(bound_pair(captured + 3));
        radius = x > y ? x : y;
        parameters = bound_double(bound_add(bound_pair(captured), bound_pair(captured + 2)));
        ok = radius > 0 && radius < 0.5 && parameters < 256;
    }
    numf_t *factors[4] = {0}, *temporary[5] = {0};
    if (ok) {
        temporary[0] = numf_binary(captured[0].part[0], captured[1].part[0], NUMF_MULTIPLY, fractional);
        temporary[1] = numf_binary(captured[2].part[0], captured[3].part[0], NUMF_MULTIPLY, fractional);
        factors[0] = temporary[0] && temporary[1] ?
            numf_binary(temporary[0], temporary[1], NUMF_ADD, fractional) : NULL;
        factors[1] = numf_binary(captured[1].part[0], captured[3].part[0], NUMF_ADD, fractional);
        factors[3] = numf_binary(captured[1].part[0], captured[3].part[0], NUMF_MULTIPLY, fractional);
        temporary[2] = numf_binary(captured[0].part[0], captured[2].part[0], NUMF_ADD, fractional);
        temporary[3] = temporary[2] ? numf_with_long(temporary[2], -1, NUMF_ADD, fractional) : NULL;
        factors[2] = temporary[3] && factors[3] ?
            numf_binary(temporary[3], factors[3], NUMF_MULTIPLY, fractional) : NULL;
        for (unsigned k = 0; k < 4; ++k) ok = ok && factors[k];
        if (ok) ok = bound_double(bound_add(bound_coordinate(factors[1]), bound_coordinate(factors[3]))) < 0.875;
    }
    uint64_t *storage = ok ? malloc(14 * capacity * sizeof(*storage)) : NULL;
    if (ok && !storage) status = -1;
    else status = 0;
    fixed_span_t spans[14] = {0};
    for (unsigned k = 0; storage && k < 14; ++k) spans[k].words = storage + k * capacity;
    for (unsigned k = 0; storage && ok && k < 4; ++k)
        ok = fixed_capture(factors[k], fractional, capacity, spans + 9 + k);
    numf_clear(factors, 4); numf_clear(temporary, 5);
    for (unsigned k = 0; k < 4; ++k) numc_zeta_pair_clear(captured + k);
    if (!storage || !ok) { free(storage); return status; }
    fixed_span_t previous = spans[0], current = spans[1], next = spans[2], left = spans[3], right = spans[4];
    fixed_span_t numerator = spans[5], term = spans[6], sum = spans[7], next_sum = spans[8];
    fixed_span_t forward = spans[9], forward_step = spans[10], backward = spans[11], backward_step = spans[12];
    fixed_span_t factor_scratch = spans[13];
    memset(current.words, 0, capacity * sizeof(*current.words));
    current.count = fractional / 64 + 1; current.words[fractional / 64] = (uint64_t)1 << (fractional % 64);
    memcpy(sum.words, current.words, current.count * sizeof(*sum.words)); sum.count = current.count;
    positive_bound_t current_error = {0}, previous_error = {0}, sum_error = {0}, majorant = bound_power(0);
    positive_bound_t previous_majorant = {0};
    positive_bound_t unit = bound_power(-(__int128)fractional), formation = bound_power(32 - (__int128)fractional);
    for (size_t n = 0; n < 65536; ++n) {
        if (!fixed_span_product(&current, &forward, capacity, &left) ||
            !fixed_span_product(&previous, &backward, capacity, &right) ||
            !fixed_sum(&left, &right, true, capacity, &numerator)) break;
        number_integer_view_t source = fixed_view(&numerator);
        next.count = num_integer_shift_right_words(next.words, &source, fractional, NULL, NULL);
        if (next.count == SIZE_MAX) { status = -1; break; }
        if (n) num_integer_divide_word_span(next.words, next.words, next.count, n + 1);
        next.negative = numerator.negative; fixed_normalise(&next);
        uint64_t weight_denominator = 1;
        bool fits = true;
        for (unsigned j = 0; j < rising; ++j) {
            unsigned __int128 product = (unsigned __int128)weight_denominator * (common[0] + (n + 1 + j) * d);
            if (product > UINT64_MAX) { fits = false; break; }
            weight_denominator = (uint64_t)product;
        }
        if (!fits || !fixed_product(&next, weight_numerator, capacity, &left)) break;
        num_integer_divide_word_span(term.words, left.words, left.count, weight_denominator);
        term.count = left.count; term.negative = left.negative; fixed_normalise(&term);
        if (!fixed_sum(&sum, &term, false, capacity, &next_sum)) break;
        positive_bound_t factor_error = bound_scale(formation, (double)n + 2);
        positive_bound_t error = bound_add(bound_product(fixed_bound(&forward, fractional), current_error),
                                            bound_product(fixed_bound(&backward, fractional), previous_error));
        /* The independent binomial majorant bounds the true coefficients themselves, so
         * factor uncertainty needs neither a second work norm nor a cross-error estimate. */
        positive_bound_t operands = bound_add(majorant, previous_majorant);
        error = bound_add(error, bound_product(factor_error, operands));
        positive_bound_t next_error = bound_add(bound_scale(error, upward(1.0 / ((double)n + 1))), unit);
        sum_error = bound_add(sum_error, bound_add(next_error, unit));
        previous_error = current_error; current_error = next_error;
        fixed_span_t swap = previous; previous = current; current = next; next = swap;
        swap = sum; sum = next_sum; next_sum = swap;
        previous_majorant = majorant;
        majorant = next_majorant(majorant, radius, 0, parameters, n, true);
        __int128 leading = sum.count ? (__int128)(sum.count - 1) * 64 +
            64 - __builtin_clzll(sum.words[sum.count - 1]) - fractional : 0;
        double ratio = majorant.exponent < leading - precision - 32 ?
            future_ratio(radius, 0, parameters, n + 1, true) : 2;
        if (ratio < 1) {
            positive_bound_t tail = bound_scale(majorant, upward(ratio / nextafter(1 - ratio, -INFINITY)));
            positive_bound_t magnitude = fixed_bound(&sum, fractional);
            if (tail.exponent < magnitude.exponent - precision - 64) {
                positive_bound_t error = bound_add(sum_error, tail);
                numf_t *value = numf_from_words(sum.words, sum.count, -(int64_t)fractional, sum.negative,
                                                sum.count ? 64 * sum.count : 64), *rounded = NULL;
                int accepted = value ? numf_round_absolute(value, error.exponent + 2, precision, &rounded) : -1;
                numf_free(value);
                if (accepted > 0) { *result = rounded; status = 1; break; }
                numf_free(rounded);
                if (accepted < 0) { status = -1; break; }
                if (tail.exponent + 16 < sum_error.exponent) break;
            }
        }
        if (!fixed_sum(&forward, &forward_step, false, capacity, &factor_scratch)) break;
        swap = forward; forward = factor_scratch; factor_scratch = swap;
        if (!fixed_sum(&backward, &backward_step, false, capacity, &factor_scratch)) break;
        swap = backward; backward = factor_scratch; factor_scratch = swap;
    }
    free(storage);
    return status;
}

/* Try exact scalar factors first, retaining complete word factors for wider or named coordinates. */
int numc_appell_fd_fixed_real(const numr_t *const *sources, size_t precision, numf_t **result)
{
    int status = fixed_real_small(sources, precision, result);
    return status ? status : fixed_real_wide(sources, precision, result);
}

typedef struct { __int128 real, imaginary; } fixed_gaussian_t;

static unsigned __int128 fixed_norm(fixed_gaussian_t value)
{
    return fixed_magnitude(value.real) + fixed_magnitude(value.imaginary);
}

static bool fixed_gaussian_product(const fixed_span_t value[2], fixed_gaussian_t factor, size_t capacity,
                                    fixed_span_t result[2], fixed_span_t scratch[2])
{
    return numc_appell_grid_gaussian_product(value, factor.real, factor.imaginary, capacity, result, scratch);
}

static positive_bound_t fixed_gaussian_bound(fixed_gaussian_t value, unsigned bits)
{
    unsigned __int128 norm = fixed_norm(value);
    return norm ? normalise_bound(upward((double)norm), -(__int128)bits) : (positive_bound_t){0};
}

/* Complex dyadics retain exact Gaussian factors and one scalar denominator for each weight. */
int numc_appell_fd_fixed_complex(const numr_t *const *sources, size_t precision, bool real_result, numf_t *result[2])
{
    if (!sources || !result || !precision) { errno = EINVAL; return -1; }
    if (precision > 8192) return 0;
    for (unsigned k = 0; k < 12; ++k) if (!sources[k]) { errno = EINVAL; return -1; }
    __int128 integers[12];
    unsigned bits;
    int status = fixed_components(sources, 12, 1, integers, &bits);
    if (status <= 0) return status;
    fixed_gaussian_t values[6];
    for (unsigned k = 0; k < 6; ++k) values[k] = (fixed_gaussian_t){integers[2 * k], integers[2 * k + 1]};
    uint64_t denominator = (uint64_t)1 << bits;
    __int128 d = denominator, d2 = d * d;
    if (values[0].real < 0 || !fixed_norm(values[0]) || fixed_norm(values[0]) > (unsigned __int128)(128 * d) ||
        values[1].real - values[0].real != d || values[1].imaginary != values[0].imaginary ||
        fixed_norm(values[0]) > (unsigned __int128)values[1].real ||
        fixed_norm(values[2]) > (unsigned __int128)(128 * d) ||
        fixed_norm(values[4]) > (unsigned __int128)(128 * d) ||
        2 * fixed_norm(values[3]) >= denominator || 2 * fixed_norm(values[5]) >= denominator) return 0;
    fixed_gaussian_t xy, bx, by, backward;
    if (!num_gaussian128_product(values[3].real, values[3].imaginary, values[5].real, values[5].imaginary,
                                  &xy.real, &xy.imaginary) ||
        !num_gaussian128_product(values[2].real, values[2].imaginary, values[3].real, values[3].imaginary,
                                  &bx.real, &bx.imaginary) ||
        !num_gaussian128_product(values[4].real, values[4].imaginary, values[5].real, values[5].imaginary,
                                  &by.real, &by.imaginary)) return 0;
    fixed_gaussian_t combined = {values[3].real + values[5].real, values[3].imaginary + values[5].imaginary};
    if (8 * (fixed_norm(combined) * denominator + fixed_norm(xy)) > (unsigned __int128)(7 * d2)) return 0;
    fixed_gaussian_t beta = {values[2].real + values[4].real - d, values[2].imaginary + values[4].imaginary};
    if (!num_gaussian128_product(beta.real, beta.imaginary, xy.real, xy.imaginary,
                                  &backward.real, &backward.imaginary)) return 0;
    fixed_gaussian_t forward = {(bx.real + by.real) * d, (bx.imaginary + by.imaginary) * d};
    fixed_gaussian_t forward_step = {combined.real * d2, combined.imaginary * d2};
    fixed_gaussian_t backward_step = {xy.real * d, xy.imaginary * d};
    double radius = (double)(fixed_norm(values[3]) > fixed_norm(values[5]) ?
                              fixed_norm(values[3]) : fixed_norm(values[5])) / denominator;
    double upper_sum = (double)(fixed_norm(values[2]) + fixed_norm(values[4])) / denominator;
    if (!radius) {
        numf_t *one = numf_small(1, precision), *zero = one ? numf_small(0, precision) : NULL;
        if (!zero) { numf_free(one); return -1; }
        result[0] = one; result[1] = zero; return 1;
    }
    size_t fractional = precision + 160, capacity = (fractional + 512 + 63) / 64 + 3;
    uint64_t *storage = malloc(18 * capacity * sizeof(*storage));
    if (!storage) return -1;
    fixed_span_t spans[18] = {0};
    for (unsigned k = 0; k < 18; ++k) spans[k].words = storage + k * capacity;
    fixed_span_t previous[2] = {spans[0], spans[1]}, current[2] = {spans[2], spans[3]};
    fixed_span_t next[2] = {spans[4], spans[5]}, left[2] = {spans[6], spans[7]}, right[2] = {spans[8], spans[9]};
    fixed_span_t scratch[2] = {spans[10], spans[11]}, term[2] = {spans[12], spans[13]};
    fixed_span_t sum[2] = {spans[14], spans[15]}, next_sum[2] = {spans[16], spans[17]};
    memset(current[0].words, 0, capacity * sizeof(*current[0].words));
    current[0].count = fractional / 64 + 1;
    current[0].words[fractional / 64] = (uint64_t)1 << (fractional % 64);
    memcpy(sum[0].words, current[0].words, current[0].count * sizeof(*sum[0].words));
    sum[0].count = current[0].count;
    positive_bound_t previous_error = {0}, current_error = {0}, sum_error = {0}, majorant = bound_power(0);
    positive_bound_t two = bound_power(1);
    status = 0;
    for (size_t n = 0; n < 65536; ++n) {
        if (!fixed_gaussian_product(current, forward, capacity, left, scratch) ||
            !fixed_gaussian_product(previous, backward, capacity, right, scratch)) break;
        bool ok = true;
        for (unsigned c = 0; ok && c < 2; ++c) {
            ok = fixed_sum(left + c, right + c, true, capacity, next + c);
            if (!ok) break;
            number_integer_view_t source = fixed_view(next + c);
            next[c].count = num_integer_shift_right_words(next[c].words, &source, 3 * bits, NULL, NULL);
            if (next[c].count == SIZE_MAX) { status = -1; ok = false; break; }
            if (n) num_integer_divide_word_span(next[c].words, next[c].words, next[c].count, n + 1);
            fixed_normalise(next + c);
        }
        if (!ok) break;
        __int128 real_denominator = values[0].real + (__int128)(n + 1) * d;
        __int128 imaginary = values[0].imaginary;
        unsigned __int128 norm = real_denominator * real_denominator + imaginary * imaginary;
        if (!norm || norm > UINT64_MAX) break;
        fixed_gaussian_t weight = {values[0].real * real_denominator + imaginary * imaginary,
                                    imaginary * (__int128)(n + 1) * d};
        if (!fixed_gaussian_product(next, weight, capacity, left, scratch)) break;
        for (unsigned c = 0; ok && c < 2; ++c) {
            num_integer_divide_word_span(term[c].words, left[c].words, left[c].count, (uint64_t)norm);
            term[c].count = left[c].count; term[c].negative = left[c].negative; fixed_normalise(term + c);
            ok = fixed_sum(sum + c, term + c, false, capacity, next_sum + c);
        }
        if (!ok) break;
        positive_bound_t first_error = bound_product(fixed_gaussian_bound(forward, 3 * bits), current_error);
        positive_bound_t second_error = bound_product(fixed_gaussian_bound(backward, 3 * bits), previous_error);
        positive_bound_t next_error = bound_add(bound_scale(bound_add(first_error, second_error),
                                                             upward(1.0 / ((double)n + 1))), two);
        sum_error = bound_add(sum_error, bound_add(bound_scale(next_error, 2), two));
        previous_error = current_error; current_error = next_error;
        for (unsigned c = 0; c < 2; ++c) {
            fixed_span_t temporary = previous[c]; previous[c] = current[c]; current[c] = next[c]; next[c] = temporary;
            temporary = sum[c]; sum[c] = next_sum[c]; next_sum[c] = temporary;
        }
        majorant = next_majorant(majorant, radius, 0, upper_sum, n, true);
        double ratio = future_ratio(radius, 0, upper_sum, n + 1, true);
        if (ratio < 1) {
            positive_bound_t tail = bound_scale(majorant, upward(ratio / nextafter(1 - ratio, -INFINITY)));
            __int128 magnitude = INT64_MIN;
            for (unsigned c = 0; c < 2; ++c) {
                if (!sum[c].count) continue;
                __int128 top = (__int128)(sum[c].count - 1) * 64 +
                    64 - __builtin_clzll(sum[c].words[sum[c].count - 1]) - fractional;
                if (top > magnitude) magnitude = top;
            }
            if (magnitude == INT64_MIN) magnitude = 0;
            if (tail.exponent < magnitude - precision - 64) {
                positive_bound_t arithmetic = bound_shift(sum_error, -(__int128)fractional);
                positive_bound_t total_error = bound_add(arithmetic, tail);
                numf_t *captured[2] = {0}, *rounded[2] = {0};
                int accepted = 1;
                for (unsigned c = 0; accepted > 0 && c < (real_result ? 1u : 2u); ++c) {
                    captured[c] = numf_from_words(sum[c].words, sum[c].count, -(int64_t)fractional,
                                                   sum[c].negative, sum[c].count ? 64 * sum[c].count : 64);
                    accepted = captured[c] ? numf_round_absolute(captured[c], total_error.exponent + 2,
                                                                  precision, rounded + c) : -1;
                }
                if (accepted > 0 && real_result) {
                    rounded[1] = numf_small(0, precision);
                    if (!rounded[1]) accepted = -1;
                }
                numf_clear(captured, 2);
                if (accepted > 0) { result[0] = rounded[0]; result[1] = rounded[1]; status = 1; break; }
                numf_clear(rounded, 2);
                if (accepted < 0) { status = -1; break; }
                if (tail.exponent + 16 < arithmetic.exponent || arithmetic.exponent > magnitude - precision - 16)
                    break;
            }
        }
        forward.real += forward_step.real; forward.imaginary += forward_step.imaginary;
        backward.real += backward_step.real; backward.imaginary += backward_step.imaginary;
    }
    free(storage);
    return status;
}

/* The exact identity removes the common parameters; the right half-plane fixes each principal power. */
static bool fd_product(const numc_zeta_pair_t *parameters, const numc_zeta_pair_t *arguments,
                        size_t variables, size_t working, numc_zeta_pair_t *result, __int128 *error)
{
    numc_zeta_pair_t value = numc_zeta_pair_small(1, working), one = numc_zeta_pair_small(1, working);
    bool ok = complete(&value) && complete(&one);
    for (size_t k = 0; ok && k < variables; ++k) {
        numc_zeta_pair_t base = numc_zeta_pair_binary(&one, arguments + k, NUMF_SUBTRACT, working);
        numc_zeta_pair_t power = complete(&base) ?
            numc_dirichlet_power(parameters + k, &base, NULL, working) : (numc_zeta_pair_t){0};
        numc_zeta_pair_t next = complete(&power) ? numc_zeta_pair_product(&value, &power, working) :
                                                  (numc_zeta_pair_t){0};
        ok = replace_pair(&value, next);
        numc_zeta_pair_clear(&power); numc_zeta_pair_clear(&base);
    }
    numc_zeta_pair_clear(&one);
    if (!ok) { numc_zeta_pair_clear(&value); return false; }
    positive_bound_t radius = bound_shift(bound_pair(&value), (__int128)8 * variables + 48 - working);
    *result = value; *error = radius.fraction ? radius.exponent : INT64_MIN;
    return true;
}

/* Keep all original-source captures and polynomial scratch private to this finite work call. */
bool numc_appell_fd_work_parts(const numr_t *const *sources, size_t variables, bool product_identity, size_t working,
                               numf_t *result[2], __int128 *error)
{
    if (!sources || !result || !error || !variables || variables > 16 || working < 64 || working > 15936) {
        errno = EINVAL; return false;
    }
    for (size_t k = 0; k < 4 + 4 * variables; ++k) {
        if (!sources[k]) { errno = EINVAL; return false; }
    }
    numc_zeta_pair_t common = product_identity ? (numc_zeta_pair_t){0} : capture_pair(sources, working);
    numc_zeta_pair_t lower = product_identity ? (numc_zeta_pair_t){0} : capture_pair(sources + 2, working);
    numc_zeta_pair_t parameters[16] = {0}, arguments[16] = {0};
    numc_zeta_pair_t a[17] = {0}, b[16] = {0}, sum = {0};
    bool ok = product_identity || (complete(&common) && complete(&lower));
    positive_bound_t total_parameters = {0};
    double radius = 0, upper = product_identity ? 0 : ok ? bound_double(bound_pair(&common)) : INFINITY;
    double lower_bound = product_identity ? 0 : ok ? bound_double(bound_pair(&lower)) : INFINITY;
    for (size_t k = 0; ok && k < variables; ++k) {
        parameters[k] = capture_pair(sources + 4 + 4 * k, working);
        arguments[k] = capture_pair(sources + 6 + 4 * k, working);
        ok = complete(parameters + k) && complete(arguments + k);
        if (ok) {
            double next = bound_double(bound_pair(arguments + k));
            if (next > radius) radius = next;
            total_parameters = bound_add(total_parameters, bound_pair(parameters + k));
        }
    }
    double parameter_bound = bound_double(total_parameters);
    if (ok && (!(radius > 0 && radius < 1) ||
               upper >= 256 || lower_bound >= 256 || parameter_bound >= 256)) {
        errno = ERANGE; ok = false;
    }
    __int128 absolute_error = 0;
    if (ok) {
        if (product_identity) ok = fd_product(parameters, arguments, variables, working, &sum, &absolute_error);
        else {
            /* If |a|<=Re(c), every original common-weight ratio has modulus at most one.
             * Opposite coarse endpoints leave room for finite source-capture rounding. */
            double real_lower = nextafter(numf_to_double(lower.part[0]), -INFINITY);
            bool bounded_weight = upper <= real_lower;
            ok = fd_polynomials(parameters, arguments, variables, working, a, b) &&
                fd_series(&common, &lower, a, b, variables, radius, upper, parameter_bound,
                           bounded_weight, working, SIZE_MAX,
                           bound_power((__int128)4 * variables + 32 - working), &sum, &absolute_error);
        }
    }
    numf_t *answer[2] = {0};
    if (ok) {
        answer[0] = numf_clone(sum.part[0]);
        answer[1] = sum.part[1] ? numf_clone(sum.part[1]) : numf_small(0, working);
        ok = answer[0] && answer[1];
    }
    numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&common); numc_zeta_pair_clear(&lower);
    for (size_t k = 0; k < variables; ++k) {
        numc_zeta_pair_clear(parameters + k); numc_zeta_pair_clear(arguments + k);
        numc_zeta_pair_clear(b + k);
    }
    for (size_t k = 0; k <= variables; ++k) numc_zeta_pair_clear(a + k);
    if (!ok) { numf_clear(answer, 2); return false; }
    result[0] = answer[0]; result[1] = answer[1]; *error = absolute_error;
    return true;
}

/* Finite work carries the same coefficient and common-weight bounds without an infinite-series tail. */
int numc_appell_fd_finite(const numr_t *const *sources, size_t degree, size_t precision,
                          bool real_result, numf_t *result[2])
{
    if (!sources || !result || !degree || degree > 64 || !precision || precision > 8192) {
        errno = EINVAL; return -1;
    }
    for (unsigned k = 0; k < 12; ++k) if (!sources[k]) { errno = EINVAL; return -1; }
    size_t first_guard = 128;
    for (unsigned k = 0; k < 4; ++k) {
        unsigned index = k < 2 ? 6 + k : 8 + k;
        numf_t *owned = NULL;
        const numf_t *value = numr_float_operand(sources[index], 64, &owned);
        if (!value) { numf_free(owned); return -1; }
        __int128 top = numf_top(value);
        if (top > 32 && top < 128 && 128 + 2 * top > (__int128)first_guard)
            first_guard = (size_t)(128 + 2 * top);
        numf_free(owned);
    }
    for (size_t extra = first_guard; extra <= 1024; extra *= 2) {
        size_t working = precision + extra;
        numc_zeta_pair_t common = capture_pair(sources, working), lower = capture_pair(sources + 2, working);
        numc_zeta_pair_t parameters[2] = {0}, arguments[2] = {0}, a[3] = {0}, b[2] = {0}, sum = {0};
        bool ok = complete(&common) && complete(&lower);
        for (unsigned k = 0; ok && k < 2; ++k) {
            parameters[k] = capture_pair(sources + 4 + 4 * k, working);
            arguments[k] = capture_pair(sources + 6 + 4 * k, working);
            ok = complete(parameters + k) && complete(arguments + k);
        }
        double radius = 0, parameter_bound = 0;
        bool admitted = false;
        if (ok) {
            double x = bound_double(bound_pair(arguments)), y = bound_double(bound_pair(arguments + 1));
            radius = x > y ? x : y;
            parameter_bound = bound_double(bound_add(bound_pair(parameters), bound_pair(parameters + 1)));
            admitted = nextafter(numf_to_double(lower.part[0]), -INFINITY) > 0.25 &&
                bound_double(bound_pair(&common)) < 256 && bound_double(bound_pair(&lower)) < 256 &&
                parameter_bound < 256 && radius < 0x1p128;
        }
        __int128 absolute_error = 0;
        if (ok && admitted) {
            positive_bound_t formation = bound_power(48 - (__int128)working);
            double base = upward(1 + radius);
            formation = bound_scale(formation, upward(upward(base * base) * upward(1 + parameter_bound)));
            ok = fd_polynomials(parameters, arguments, 2, working, a, b) &&
                fd_series(&common, &lower, a, b, 2, 0, 0, 0, false, working, degree, formation,
                            &sum, &absolute_error);
        }
        numf_t *rounded[2] = {0};
        int status = ok && admitted ? 1 : ok ? 0 : -1;
        for (unsigned c = 0; status > 0 && c < (real_result ? 1u : 2u); ++c) {
            numf_t *zero = !sum.part[c] ? numf_small(0, working) : NULL;
            const numf_t *value = sum.part[c] ? sum.part[c] : zero;
            status = value ? numf_round_absolute(value, absolute_error + 2, precision, rounded + c) : -1;
            numf_free(zero);
        }
        if (status > 0 && real_result) {
            rounded[1] = numf_small(0, precision);
            if (!rounded[1]) status = -1;
        }
        numc_zeta_pair_clear(&common); numc_zeta_pair_clear(&lower); numc_zeta_pair_clear(&sum);
        for (unsigned k = 0; k < 2; ++k) {
            numc_zeta_pair_clear(parameters + k); numc_zeta_pair_clear(arguments + k);
            numc_zeta_pair_clear(b + k);
        }
        for (unsigned k = 0; k < 3; ++k) numc_zeta_pair_clear(a + k);
        if (status > 0) { result[0] = rounded[0]; result[1] = rounded[1]; return 1; }
        numf_clear(rounded, 2);
        if (status < 0 || !admitted) return status;
    }
    return 0;
}
