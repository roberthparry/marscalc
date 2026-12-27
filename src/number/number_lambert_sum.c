/**
 * @file number_lambert_sum.c
 * @brief Original-source Lambert-sum dispatch, exact moments and private rational polylogarithms.
 *
 * Long finite constant-base sections use integer power sums and a shifted Horner polynomial; short
 * sections select direct exact powers before the larger coefficient construction. Non-positive orders reuse
 * the existing exact Lerch generating function before the source multiplication and final numerical
 * capture. Exact bounded sections retain rational algebra. General finite and contracting infinite
 * sections use native Cartesian work and independently widened final agreement. No reference
 * numerical engine, process-default mutation or public negative-order polylogarithm extension is used.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS
#include "number_polylog.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_LERCH_INTERNAL_ACCESS
#include "number_lerch.h"
#define MARS_NUMBER_LAMBERT_SUM_INTERNAL_ACCESS
#include "number_lambert_sum.h"

typedef struct {
    unsigned error_bits, guard_bits;
} enclosure_budget_t;

/* Every row retains sixteen final guard bits beyond its proved arithmetic allowance. */
static const enclosure_budget_t enclosure_budgets[] = {
    [0] = { 0,   0},
    [1] = {40,  56},
    [2] = {48,  64},
    [3] = {96, 112},
    [4] = {16,  32},
    [5] = {48,  64},
    [6] = {96, 112},
    [7] = {96, 112},
    [8] = {32,  64},
};

/* Ordinary floating sources already expose exact dyadic digits. Compare those digits
 * directly with a small dyadic bound, rather than constructing an owning mixed-type
 * comparison operand. Exact and named sources retain the complete numerical comparison. */
static bool bounded_dyadic(const numr_t *source, uint64_t magnitude, int scale, bool positive)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (ordinary) {
        numf_view_t value, bound = {.words = &magnitude, .count = 1, .scale = scale};
        if (!numf_borrow(ordinary, &value) || !value.count || (positive && value.negative)) return false;
        value.negative = false;
        return numf_order_views(&value, &bound) <= 0;
    }
    number_t original = numr_borrow_number(source);
    if (positive && !num_gt(original, NUM_ZERO)) return false;
    number_t absolute = positive ? (number_t){0} : num_abs(original);
    number_t coefficient = num_create_from_long((long)magnitude);
    number_t bound = num_is_valid(coefficient) ? num_ldexp(coefficient, scale) : (number_t){0};
    bool ok = num_is_valid(bound) && num_le(positive ? original : absolute, bound);
    num_destroy(&coefficient); num_destroy(&bound); num_destroy(&absolute);
    return ok;
}

static bool real_unit(const numr_t *source)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (!ordinary) return num_is_one(numr_borrow_number(source));
    numf_view_t view;
    return numf_borrow(ordinary, &view) && !view.negative && !view.scale &&
        view.count == 1 && view.words[0] == 1;
}

static unsigned __int128 eulerian_rows[33][32] = {
    [0] = {1},
    [1] = {1},
};
static unsigned eulerian_degree = 1;
static pthread_mutex_t eulerian_lock = PTHREAD_MUTEX_INITIALIZER;

static void grow_eulerian_rows(unsigned degree)
{
    pthread_mutex_lock(&eulerian_lock);
    unsigned previous = __atomic_load_n(&eulerian_degree, __ATOMIC_RELAXED);
    for (unsigned p = previous + 1; p <= degree; ++p) {
        eulerian_rows[p][0] = 1;
        for (unsigned j = 1; j < p; ++j)
            eulerian_rows[p][j] = (j + 1) * eulerian_rows[p - 1][j] + (p - j) * eulerian_rows[p - 1][j - 1];
    }
    if (degree > previous) __atomic_store_n(&eulerian_degree, degree, __ATOMIC_RELEASE);
    pthread_mutex_unlock(&eulerian_lock);
}

/* Exact coefficient data is shared permanently; no source or computed sum is cached. */
void num_lambert_coefficients(unsigned degree, unsigned __int128 row[32])
{
    if (degree > __atomic_load_n(&eulerian_degree, __ATOMIC_ACQUIRE)) grow_eulerian_rows(degree);
    memcpy(row, eulerian_rows[degree], 32 * sizeof(*row));
}

/* This positive bound is shared by real and Cartesian short work; it never supplies result digits. */
bool num_lambert_short_tail(double w, double q, double z, unsigned weight, unsigned degree, size_t n,
                            double accumulated, double factorial_log)
{
    if (!n || n < 2 * weight || !(w < .5) || !(q < 1) || !(accumulated > 0)) return false;
    if (!weight && q <= .625 && w <= 1.0 / (4 * (degree + 1))) {
        /* (1-w)^(-degree-1)<2 here and q/(1-q)<2. Binary exponents
         * therefore suffice for the positive4*degree!*w tail bound. */
        int source, total;
        frexp(w, &source); frexp(accumulated, &total);
        return source + (int)ceil(factorial_log + 0x1p-40) + 94 < total;
    }
    double ratio = q * (1 + 2.0 * weight / n);
    if (!(ratio < .95)) return false;
    double bound = log2(w) + factorial_log - (degree + 1) * log2(1 - w) +
        weight * log2((double)n + z + 1) + log2(q / (1 - ratio)) + 8;
    return bound < log2(accumulated) - 90;
}

static number_t moment_short_section(number_t shift, unsigned weight, size_t count)
{
    NUM_SCOPE(scope);
    if (!scope)
        return (number_t){0};
    number_t result = num_clone(NUM_ZERO);
    for (size_t n = 0; n < count; ++n) {
        number_t coordinate = num_add_long(shift, (long)n);
        number_t term = num_is_valid(coordinate) ? num_pow_int(coordinate, (int)weight) : (number_t){0};
        number_t next = num_is_valid(term) ? num_add(result, term) : (number_t){0};
        num_destroy(&coordinate); num_destroy(&term); num_destroy(&result);
        result = next;
        if (!num_is_valid(result))
            break;
    }
    return number_scope_result(&scope, result);
}

static number_t moment_power_sums(number_t shift, unsigned weight, size_t count)
{
    NUM_SCOPE(scope);
    if (!scope)
        return (number_t){0};
    number_t sums[65] = {0}, power = num_clone(NUM_ONE), result = {0};
    for (unsigned degree = 0; degree <= weight; ++degree) {
        number_t next = num_mul_long(power, (long)count);
        num_destroy(&power);
        power = next;
        if (!num_is_valid(power))
            goto done;
        number_t numerator = num_clone(power);
        if (!num_is_valid(numerator))
            goto done;
        uint64_t coefficient = 1;
        for (unsigned j = 0; j < degree; ++j) {
            number_t term = num_mul_long(sums[j], (long)coefficient);
            number_t difference = num_is_valid(term) && num_is_valid(numerator) ?
                num_sub(numerator, term) : (number_t){0};
            num_destroy(&term);
            num_destroy(&numerator);
            numerator = difference;
            if (!num_is_valid(numerator))
                goto done;
            /* Every binomial coefficient through row65 fits signed64 bits; the product uses128 bits. */
            coefficient = (uint64_t)((unsigned __int128)coefficient * (degree + 1 - j) / (j + 1));
        }
        number_t divisor = num_create_from_long((long)degree + 1);
        sums[degree] = num_is_valid(numerator) ? num_div(numerator, divisor) : (number_t){0};
        num_destroy(&numerator);
        num_destroy(&divisor);
        if (!num_is_valid(sums[degree]))
            goto done;
    }
    result = num_clone(sums[0]);
    if (!num_is_valid(result))
        goto done;
    uint64_t coefficient = 1;
    for (unsigned j = 1; j <= weight; ++j) {
        coefficient = (uint64_t)((unsigned __int128)coefficient * (weight - j + 1) / j);
        number_t product = num_mul(result, shift);
        number_t term = num_is_valid(product) ? num_mul_long(sums[j], (long)coefficient) : (number_t){0};
        number_t next = num_is_valid(product) && num_is_valid(term) ?
            num_add(product, term) : (number_t){0};
        num_destroy(&product);
        num_destroy(&term);
        num_destroy(&result);
        result = next;
        if (!num_is_valid(result))
            goto done;
    }
done:
    return number_scope_result(&scope, result);
}

/* Exact cost dispatch keeps short sections from paying for a complete high-degree power-sum table. */
number_t num_lambert_moment_exact(number_t shift, unsigned weight, size_t count)
{
    if (!count)
        return num_clone(NUM_ZERO);
    if (!weight)
        return num_create_from_long((long)count);
    if (count == 1)
        return num_pow_int(shift, (int)weight);
    if (weight == 1) {
        number_t linear = num_mul_long(shift, (long)count);
        number_t result = num_is_valid(linear) ?
            num_add_long(linear, (long)(count * (count - 1) / 2)) : (number_t){0};
        num_destroy(&linear);
        return result;
    }
    if (weight == 2) {
        /* N*z*(z+N-1)+N*(N-1)*(2*N-1)/6 avoids per-term Cartesian owners.
         * The complete integer constant fits signed64 bits through the100000-term limit. */
        long squares = (long)(count * (count - 1) * (2 * count - 1) / 6);
        if (num_is_zero(shift)) return num_create_from_long(squares);
        number_t shifted = num_add_long(shift, (long)count - 1);
        number_t product = num_is_valid(shifted) ? num_mul(shift, shifted) : (number_t){0};
        number_t scaled = num_is_valid(product) ? num_mul_long(product, (long)count) : (number_t){0};
        number_t result = num_is_valid(scaled) ? num_add_long(scaled, squares) : (number_t){0};
        num_destroy(&shifted); num_destroy(&product); num_destroy(&scaled);
        return result;
    }
    static number_t (*const evaluate[])(number_t, unsigned, size_t) = {moment_short_section, moment_power_sums};
    unsigned exponent_bits = 64u - (unsigned)__builtin_clzll(weight);
    size_t direct_cost = count * (2 * exponent_bits + 2);
    size_t coefficient_cost = (size_t)(weight + 1) * (weight + 2) + 4 * weight;
    return evaluate[direct_cost > coefficient_cost](shift, weight, count);
}

/* The private negative-order kernel forms its exact generating polynomial and source product together. */
number_t num_lambert_polylog_exact(number_t source, unsigned degree)
{
    if (num_is_zero(source))
        return num_clone(source);
    if (degree <= 1) {
        number_t denominator = num_sub(NUM_ONE, source);
        if (degree && num_is_valid(denominator)) {
            number_t squared = num_mul(denominator, denominator);
            num_destroy(&denominator);
            denominator = squared;
        }
        number_t result = num_is_valid(denominator) ? num_div(source, denominator) : (number_t){0};
        num_destroy(&denominator);
        return result;
    }
    number_t polynomial = num_lerch_generating_polynomial(source, NUM_ONE, degree);
    number_t result = num_is_valid(polynomial) ? num_mul(source, polynomial) : (number_t){0};
    num_destroy(&polynomial);
    return result;
}

typedef struct {
    number_t inputs[3];
    numr_t scalars[3], zero;
    const numr_t *parts[3][2];
    unsigned weight;
    int order;
    size_t count, precision, working, source_guard;
    number_t coordinate_offset;
    int twice_anchor;
    bool exact, stationary, cartesian, result_complex, real_algebra;
    unsigned enclosure;
    int envelope_bits;
    int enclosure_status;
} lambert_request_t;

/* Ordinary stored digits become exact dyadics; named sources regenerate before losing their identity. */
static number_t exact_coordinate(number_t source, size_t working)
{
    if (num_is_exact(source)) return num_clone(source);
    number_t snapshot = {0};
    numr_t original = num_real_borrow(source);
    if (numr_is_named(&original)) {
        numf_t *capture = numr_float_copy(&original, working + 64);
        numf_view_t view;
        numf_t *anonymous = capture && numf_borrow(capture, &view) ?
            numf_from_words(view.words, view.count, view.scale, view.negative, working + 64) : NULL;
        numf_free(capture);
        snapshot = num_float_publish(anonymous);
        if (!num_is_valid(snapshot)) return (number_t){0};
        source = snapshot;
    }
    number_t numerator = {0}, denominator = {0};
    number_t result = number_real_fraction_parts(source, &numerator, &denominator) ?
        num_div(numerator, denominator) : (number_t){0};
    num_destroy(&snapshot); num_destroy(&numerator); num_destroy(&denominator);
    return result;
}

static number_t exact_snapshot(number_t source, size_t working)
{
    number_t component = num_real_part(source);
    number_t real = num_is_valid(component) ? exact_coordinate(component, working) : (number_t){0};
    num_destroy(&component);
    if (!num_is_valid(real) || num_backend_of(&source)->kind != NUMBER_COMPLEX) return real;
    component = num_imag_part(source);
    number_t imaginary = num_is_valid(component) ? exact_coordinate(component, working) : (number_t){0};
    number_t result = num_is_valid(imaginary) ? num_create_from_parts(real, imaginary) : (number_t){0};
    num_destroy(&component); num_destroy(&real); num_destroy(&imaginary);
    return result;
}

/* Short exact finite sections preserve every pole and cancellation before any numerical rounding. */
static number_t exact_section(const lambert_request_t *request, int initial_coordinate)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    number_t power = num_pow_int(request->inputs[1], initial_coordinate);
    number_t w = num_is_valid(power) ? num_mul(request->inputs[0], power) : (number_t){0};
    number_t sum = num_clone(NUM_ZERO);
    for (size_t n = 0; num_is_valid(w) && num_is_valid(sum) && n < request->count; ++n) {
        number_t coordinate = num_add_long(request->inputs[2], (long)n);
        number_t polynomial = num_is_valid(coordinate) ? num_pow_int(coordinate, (int)request->weight) :
                                                        (number_t){0};
        number_t li = num_is_valid(polynomial) ? num_lambert_polylog_exact(w, (unsigned)-request->order) :
                                                 (number_t){0};
        number_t term = num_is_valid(li) ? num_mul(polynomial, li) : (number_t){0};
        number_t next = num_is_valid(term) ? num_add(sum, term) : (number_t){0};
        num_destroy(&coordinate); num_destroy(&polynomial); num_destroy(&li); num_destroy(&term);
        num_destroy(&sum); sum = next;
        if (n + 1 < request->count && num_is_valid(sum)) {
            next = num_mul(w, request->inputs[1]);
            num_destroy(&w); w = next;
        }
    }
    if (!num_is_valid(w)) { num_destroy(&sum); sum = (number_t){0}; }
    return number_scope_result(&scope, sum);
}

/* Retain exact algebra for exact callers; an ordinary floating source requests one final capture. */
static number_t capture_algebraic(const lambert_request_t *request, number_t value, size_t precision)
{
    if (!num_is_valid(value) || request->exact) return value;
    number_t result;
    if (num_backend_of(&value)->kind == NUMBER_COMPLEX)
        result = num_complex_publish(numc_float_copy(num_payload(&value), precision));
    else {
        numr_t original = num_real_borrow(value);
        result = num_float_publish(numr_float_copy(&original, precision));
    }
    num_destroy(&value);
    return result;
}

/* A short rational section of stored dyadics is cheaper than two Cartesian guarded recurrences.
 * Limit this dispatch to low degrees, small integral coordinates and physically short sources;
 * larger denominator growth remains with native bounded work. Named values must regenerate there. */
static bool short_exact_section(const lambert_request_t *request, int *coordinate)
{
    if (request->cartesian || request->stationary || request->order > 0 || request->order < -2 || request->count > 4 ||
        request->weight > 2 || request->precision > 53 || num_gt(request->inputs[1], NUM_ZERO) ||
        !num_int_argument(request->inputs[2], coordinate) || *coordinate < -4 || *coordinate > 4) return false;
    for (unsigned k = 0; k < 3; ++k)
        for (unsigned c = 0; c < 2; ++c) if (numr_is_named(request->parts[k][c])) return false;
    return true;
}

static number_t dyadic_section(const lambert_request_t *request, int coordinate)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    lambert_request_t exact = *request;
    bool ok = true;
    for (unsigned k = 0; ok && k < 3; ++k) {
        exact.inputs[k] = exact_snapshot(request->inputs[k], request->precision);
        ok = num_is_valid(exact.inputs[k]);
    }
    number_t result = ok ? exact_section(&exact, coordinate) : (number_t){0};
    result = capture_algebraic(request, result, request->precision);
    return number_scope_result(&scope, result);
}

/* A complete root-of-unity cycle obeys sum Li_s(a*w^j)=m^(1-s)*Li_s(a^m).
 * Only rational orders are combined here, so no logarithmic cut-bank identity is presumed. */
static unsigned complete_period(const lambert_request_t *request)
{
    if (request->stationary || request->order > 0 || request->weight || request->count == SIZE_MAX ||
        request->count < 2 || numr_is_named(request->parts[0][0]) || numr_is_named(request->parts[0][1])) return 0;
    unsigned period = 0;
    if (numr_is_zero(request->parts[1][1])) {
        if (numr_sign(request->parts[1][0]) < 0 &&
            num_eq(numr_borrow_number(request->parts[1][0]), NUM_NEG_ONE)) period = 2;
    } else if (numr_is_zero(request->parts[1][0])) {
        number_t imaginary = numr_borrow_number(request->parts[1][1]);
        if (num_eq(imaginary, NUM_ONE) || num_eq(imaginary, NUM_NEG_ONE)) period = 4;
    }
    int coordinate;
    return period && !(request->count % period) && num_int_argument(request->inputs[2], &coordinate) ? period : 0;
}

static number_t periodic_section(const lambert_request_t *request, unsigned period)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    number_t amplitude = exact_snapshot(request->inputs[0], request->precision);
    number_t power = num_is_valid(amplitude) ? num_pow_int(amplitude, (int)period) : (number_t){0};
    number_t li = num_is_valid(power) ? num_lambert_polylog_exact(power, (unsigned)-request->order) :
                                        (number_t){0};
    number_t scaled = num_is_valid(li) ? num_mul_long(li, (long)request->count) : (number_t){0};
    number_t result = scaled;
    if (request->order < 0 && num_is_valid(scaled)) {
        number_t base = num_create_from_long(period);
        number_t factor = num_is_valid(base) ? num_pow_int(base, -request->order) : (number_t){0};
        result = num_is_valid(factor) ? num_mul(scaled, factor) : (number_t){0};
    }
    result = capture_algebraic(request, result, request->precision);
    return number_scope_result(&scope, result);
}

static void *native_work(void *context)
{
    lambert_request_t *request = context;
    numf_t *owned[3][2] = {{0}}, *value[2] = {0}, *offset_owner = NULL;
    const numf_t *sources[3][2] = {{0}};
    const numf_t *offset[2] = {0};
    bool ok = true;
    for (unsigned k = 0; ok && k < 3; ++k) {
        for (unsigned c = 0; ok && c < 2; ++c) {
            sources[k][c] = numr_float_operand(request->parts[k][c], request->working + 32, owned[k] + c);
            ok = sources[k][c] != NULL;
        }
    }
    bool split = num_is_valid(request->coordinate_offset);
    if (ok && split) {
        numr_t original = num_real_borrow(request->coordinate_offset);
        offset[0] = numr_float_operand(&original, request->working + 32, &offset_owner);
        offset[1] = sources[2][1];
        ok = offset[0] != NULL;
    }
    if (ok) {
        int status = numc_lambert_sum_work(sources, split ? offset : NULL, request->twice_anchor,
            request->weight, request->order, request->count,
            request->cartesian, request->enclosure, request->working, value);
        if (!status) request->enclosure_status = 0;
        ok = status > 0;
    }
    void *result = NULL;
    if (ok) {
        request->result_complex = request->cartesian || numf_top(value[1]) != INT64_MIN;
        if (request->enclosure) {
            numf_t *rounded[2] = {0};
            bool relative = request->enclosure == 1 || request->enclosure == 5;
            __int128 error = (relative ? numf_top(value[0]) : request->envelope_bits) +
                enclosure_budgets[request->enclosure].error_bits - (__int128)request->working;
            int status = 1;
            for (unsigned c = 0; status > 0 && c < (request->result_complex ? 2u : 1u); ++c) {
                bool known_zero = numf_top(value[c]) == INT64_MIN &&
                    (relative || (c && request->real_algebra));
                if (known_zero) {
                    rounded[c] = numf_small(0, request->precision);
                    status = rounded[c] ? 1 : -1;
                    if (status > 0 && !request->result_complex && !numf_escape(rounded + c)) status = -1;
                } else status = request->result_complex ?
                    numf_round_absolute(value[c], error, request->precision, rounded + c) :
                    numf_round_absolute_persistent(value[c], error, request->precision, rounded + c);
            }
            if (status > 0) {
                if (request->result_complex) {
                    result = numc_capture_floats(rounded[0], rounded[1]);
                    if (!result) status = -1;
                } else { result = rounded[0]; rounded[0] = NULL; }
            }
            request->enclosure_status = status;
            numf_clear(rounded, 2);
        } else if (request->result_complex) result = numc_capture_floats(value[0], value[1]);
        else if (numf_escape(value)) { result = value[0]; value[0] = NULL; }
    }
    for (unsigned k = 0; k < 3; ++k) numf_clear(owned[k], 2);
    numf_free(offset_owner);
    numf_clear(value, 2);
    return result;
}

/* Small work should not probe128 stack pages. A precision-scaled region retains ample live
 * coefficients and ordinary heap fallback, while wide work keeps the established512 KiB cap. */
static size_t workspace_capacity(size_t working)
{
    size_t capacity = working * 64;
    if (capacity < 16384) capacity = 16384;
    if (capacity > 512u * 1024u) capacity = 512u * 1024u;
    capacity = (capacity + 4095) & ~(size_t)4095;
    return capacity;
}

static void *native_workspace(lambert_request_t *request)
{
    return numf_workspace_run_sized(native_work, request, workspace_capacity(request->working));
}

typedef struct {
    const lambert_request_t *request;
    number_t result;
} polylog_section_t;

static void *polylog_section_work(void *context)
{
    polylog_section_t *section = context;
    const lambert_request_t *request = section->request;
    section->result = num_polylog_precision((unsigned)request->order, request->inputs[0], request->precision);
    return section;
}

/* Existing public polylogarithm publication persists its answer; nested work can share
 * a precision-sized temporary region without probing the full default region first. */
static number_t one_term_polylog(const lambert_request_t *request)
{
    polylog_section_t section = {.request = request};
    numf_workspace_run_sized(polylog_section_work, &section, workspace_capacity(request->precision + 256));
    return section.result;
}

/* An ordinary bounded dyadic has an exact1-a denominator with at most p+33 bits.
 * Form that complete denominator before the sole p-bit division; no rational
 * normalisation or intermediate denominator rounding is necessary. */
static int one_term_rational(const lambert_request_t *request, number_t *result)
{
    if (request->cartesian || request->order) return 0;
    const numf_t *source = numr_ordinary_float_borrow(request->parts[0][0]);
    numf_view_t view;
    if (!source) return 0;
    if (!numf_borrow(source, &view)) return -1;
    if (!view.count || numf_top(source) < -31 || view.scale < -16383 ||
        !bounded_dyadic(request->parts[0][0], 1, -1, false)) return 0;
    size_t exact_bits = view.scale < 0 ? (size_t)(1 - view.scale) : 2;
    numf_t *one = numf_small(1, exact_bits);
    numf_t *denominator = one ? numf_binary(one, source, NUMF_SUBTRACT, exact_bits) : NULL;
    numf_t *quotient = denominator ? numf_binary(source, denominator, NUMF_DIVIDE, request->precision) : NULL;
    numf_free(one); numf_free(denominator);
    *result = num_float_publish(quotient);
    return num_is_valid(*result) ? 1 : -1;
}

static number_t stationary_work(const lambert_request_t *request, size_t precision)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    number_t shift = exact_snapshot(request->inputs[2], precision);
    number_t moment = num_is_valid(shift) ? num_lambert_moment_exact(shift, request->weight, request->count) :
                                            (number_t){0};
    number_t li = {0};
    if (num_is_valid(moment)) {
        if (request->order > 0) li = num_polylog_precision((unsigned)request->order, request->inputs[0], precision);
        else {
            number_t argument = exact_snapshot(request->inputs[0], precision);
            if (num_is_valid(argument)) li = num_lambert_polylog_exact(argument, (unsigned)-request->order);
        }
    }
    number_t result = num_is_valid(li) ? num_mul(moment, li) : (number_t){0};
    if (num_is_valid(result) && num_is_exact(result)) result = capture_algebraic(request, result, precision);
    return number_scope_result(&scope, result);
}

static number_t evaluate(const void *context, size_t precision)
{
    const lambert_request_t *original = context;
    if (precision > 15936 || original->source_guard > 15936 - precision) {
        errno = ERANGE; return (number_t){0};
    }
    precision += original->source_guard;
    if (original->stationary) return stationary_work(original, precision);
    lambert_request_t request = *original;
    request.working = precision < 128 ? 128 : precision;
    void *value = native_workspace(&request);
    return request.result_complex ? num_complex_publish(value) : num_float_publish(value);
}

/* Original z is a half-integer in[0,32], or lies in the bounded binary-base power region;
 * 0<a<=1/2 and0<q<=1/2. Initial powers use square roots or the enclosed ln(2)/paired recurrence.
 * That recurrence contributes fewer than2^12 initial relative working ulps. Every summand is positive;
 * 1-w and1-q^k are at least1/2. For degree d<=32, the rational polylogarithm's relative argument
 * condition is at most2*d+1<=65. Powers through64, at most100000 original updates and4096 transposed
 * updates contribute fewer than2^32 relative working ulps, including source capture and coefficient
 * propagation. In finite transposed sections N>32, the removed positive moment is less than half its
 * infinite counterpart, so subtraction adds at most two conditioning bits. A2^40 relative-ulp radius
 * encloses these allowances and the separately bounded omitted tail. Equal endpoint
 * roundings accept one persistent final value; ambiguous endpoints widen work from original sources. */
static bool positive_algebraic(const lambert_request_t *request)
{
    if (request->cartesian || request->stationary || request->order > 0) return false;
    for (unsigned k = 0; k < 3; ++k) if (numr_is_named(request->parts[k][0])) return false;
    int saved = errno, coordinate;
    bool half_integer = num_int_argument(request->inputs[2], &coordinate);
    if (half_integer) half_integer = coordinate >= 0 && coordinate <= 32;
    else {
        number_t doubled = num_mul_long(request->inputs[2], 2);
        half_integer = num_is_valid(doubled) && num_int_argument(doubled, &coordinate) &&
            coordinate >= 0 && coordinate <= 64;
        num_destroy(&doubled);
    }
    if (!half_integer) {
        numf_t *owned = NULL;
        const numf_t *base = numr_float_operand(request->parts[1][0], 96, &owned);
        numf_view_t view;
        if (base && numf_borrow(base, &view) && !view.negative && view.count == 1 && view.words[0] == 1 &&
            view.scale >= -9 && view.scale <= -1) {
            number_t exact_base = num_ldexp(NUM_ONE, (int)view.scale);
            double point = num_to_double(request->inputs[2]);
            half_integer = num_is_valid(exact_base) && num_eq(request->inputs[1], exact_base) &&
                point >= .03125 && point <= 16;
            num_destroy(&exact_base);
        }
        numf_free(owned);
    }
    bool ok = half_integer && bounded_dyadic(request->parts[0][0], 1, -1, true) &&
        bounded_dyadic(request->parts[1][0], 1, -1, true);
    errno = saved;
    return ok;
}

/* A wider positive region retains relative conditioning without a cancellation allowance.
 * Original dyadic z in[0,32] with denominator at most16 needs four correctly rounded roots.
 * For 0<a<=3/4 and0<q<=5/8,1-w>=1/4 and1-q^k>=3/8. Through degree32,
 * relative rational argument conditioning stays below2^9. At most100000 source updates,
 * powers through64, coefficient construction and finite-tail subtraction fit2^40 relative
 * working ulps. A2^48 radius leaves eight further bits; this does not widen the tighter
 * half-disk policy. For positive orders>=2 and weights<=2, the fixed-word disk and
 * certified real dilogarithm reflection supply an absolute radius. Their extra64 work
 * bits, an envelope2^(7*r+6) and the existing2^96 allowance cover the same source
 * conditioning. This wider disk path is restricted to its2048-bit kernel budget.
 * Original membership is exact, never inferred from a rounded capture. */
static bool positive_dyadic_enclosure(lambert_request_t *request)
{
    if (request->cartesian || request->stationary || request->order == 1 ||
        (request->order > 0 && (request->weight > 2 ||
         request->precision + 7 * request->weight + 118 > 1984))) return false;
    for (unsigned k = 0; k < 3; ++k) if (numr_is_named(request->parts[k][0])) return false;
    double amplitude = num_to_double(request->inputs[0]), base = num_to_double(request->inputs[1]);
    /* Exact comparison against outward boundary pilots admits equality without treating
     * a rounded double as proof of membership. Both bounds are exactly representable. */
    if (!(amplitude > 0 && amplitude <= .75 && base > 0 && base <= .625)) return false;
    bool bounded = bounded_dyadic(request->parts[0][0], 3, -2, true) &&
        bounded_dyadic(request->parts[1][0], 5, -3, true);
    if (!bounded) return false;
    number_t scaled = num_mul_long(request->inputs[2], 16);
    int coordinate;
    bool ok = num_is_valid(scaled) && num_int_argument(scaled, &coordinate) &&
        coordinate >= 0 && coordinate <= 512;
    num_destroy(&scaled);
    if (ok) {
        request->enclosure = request->order > 0 ? 6 : 5;
        if (request->order > 0) {
            request->envelope_bits = 7 * request->weight + 6;
            request->real_algebra = true;
        }
    }
    return ok;
}

/* Ordinary stored operands are complete exact dyadics. Their constant-base rational expression
 * can be formed exactly and rounded once; only regenerating named sources require wider retries. */
static bool exact_stationary(const lambert_request_t *request)
{
    if (!request->stationary || request->order > 0) return false;
    static const unsigned relevant[] = {0, 2};
    for (unsigned k = 0; k < 2; ++k)
        for (unsigned c = 0; c < 2; ++c) if (numr_is_named(request->parts[relevant[k]][c])) return false;
    return true;
}

/* With |a|,|q|<=1/2 and integral z in[0,32], every power is algebraic and every
 * polylogarithm denominator has modulus at least1/2. A positive absolute envelope is
 * d!*|a|/(1-|a|)^(d+1) * r!*max(1,z)^r/(1-|q|)^(r+1), at most2^(6*d+7*r+1)
 * for d<=32,r<=2. The same counted arithmetic allowances as the positive path fit
 * 2^32 envelope-weighted working ulps. A2^48 allowance encloses coordinate cancellation;
 * no relative error is inferred from the possibly small computed complex sum. */
static double original_radius_upper(const numr_t *const original[2])
{
    numf_t *owned[2] = {0};
    bool real = numr_is_zero(original[1]);
    const numf_t *parts[2] = {numr_float_operand(original[0], 96, owned), NULL};
    if (!real) parts[1] = numr_float_operand(original[1], 96, owned + 1);
    numf_t *norm = !real && parts[0] && parts[1] ? numf_norm(parts, 2, 64) : NULL;
    const numf_t *magnitude = real ? parts[0] : norm;
    double upper = magnitude ? fabs(numf_to_double(magnitude)) : NAN;
    if (magnitude && numf_top(magnitude) != INT64_MIN)
        for (unsigned j = 0; j < 4; ++j) upper = nextafter(upper, INFINITY);
    numf_free(norm); numf_clear(owned, 2);
    return upper;
}

static bool complex_algebraic(lambert_request_t *request)
{
    if (request->stationary || request->order > 0 || request->weight > 2) return false;
    for (unsigned k = 0; k < 3; ++k)
        for (unsigned c = 0; c < 2; ++c) if (numr_is_named(request->parts[k][c])) return false;
    int saved = errno, coordinate;
    if (!num_int_argument(request->inputs[2], &coordinate) || coordinate < 0 || coordinate > 32) {
        errno = saved; return false;
    }
    bool ok = true;
    for (unsigned k = 0; ok && k < 2; ++k) {
        if (numr_is_zero(request->parts[k][1])) {
            ok = !numr_is_zero(request->parts[k][0]) && bounded_dyadic(request->parts[k][0], 1, -1, false);
            continue;
        }
        double upper = original_radius_upper(request->parts[k]);
        ok = upper > 0 && upper <= .5;
    }
    if (ok) {
        request->enclosure = 2;
        request->envelope_bits = 6 * (unsigned)-request->order + 7 * request->weight + 1;
        request->real_algebra = num_is_real(request->inputs[0]) && num_is_real(request->inputs[1]);
    }
    errno = saved; return ok;
}

/* Finite real rational sections also admit non-contracting bases when every denominator
 * stays separated. A binary64 pilot is used only with a factor-two safety margin: |w|<=8
 * and |1-w|>=1/4 prove |w|<=16 and |1-w|>=1/8 for the originals. At most96 bounded power
 * updates, |a|,|q| in[2^-9,16] and[2^-9,2] respectively, keep pilot error below2^-32.
 * Eulerian positivity bounds Li_(-d) by2^(13*d+7);64 terms and weights through two give
 * the absolute envelope2^(13*d+7*r+14). At most64 updates give absolute argument error below
 * 2^(11-working); the separated Li_0 derivative adds six bits and summation another six.
 * Allowing13*d+7*r extra bits covers the remaining rational powers and weights. The2^16
 * envelope-weighted allowance exceeds this2^(23+13*d+7*r-working) bound by seven bits.
 * No pilot digits enter output. */
static bool finite_separated_algebraic(lambert_request_t *request)
{
    if (request->cartesian || request->stationary || request->order > 0 || request->order < -2 ||
        request->weight > 2 || request->count > 64) return false;
    for (unsigned k = 0; k < 3; ++k) if (numr_is_named(request->parts[k][0])) return false;
    int saved = errno, coordinate;
    if (!num_int_argument(request->inputs[2], &coordinate) || coordinate < -32 || coordinate > 32) {
        errno = saved;
        return false;
    }
    numf_t *owned[2] = {0};
    const numf_t *a = numr_float_operand(request->parts[0][0], 96, owned);
    const numf_t *q = a ? numr_float_operand(request->parts[1][0], 96, owned + 1) : NULL;
    double amplitude = a ? numf_to_double(a) : NAN, base = q ? numf_to_double(q) : NAN;
    bool ok = fabs(amplitude) >= 1.0 / 512 && fabs(amplitude) <= 16 &&
        fabs(base) >= 1.0 / 512 && fabs(base) <= 2;
    double w = ok ? amplitude * pow(base, coordinate) : NAN;
    for (size_t n = 0; ok && n < request->count; ++n) {
        ok = isfinite(w) && fabs(w) <= 8 && fabs(1 - w) >= .25;
        w *= base;
    }
    numf_clear(owned, 2);
    if (ok) {
        request->enclosure = 4;
        request->envelope_bits = 13 * (unsigned)-request->order + 7 * request->weight + 14;
        request->real_algebra = true;
    }
    errno = saved;
    return ok;
}

/* Bounded alternating real sections need an absolute arithmetic majorant rather
 * than the positive path's relative estimate. Evaluate the positive Eulerian
 * polynomial at |w| and multiply by the exact integral coordinate's positive
 * power. Original |a|<=1/8,2^-9<=|q|<=1/2,z in[0,4],N<=64 keep every pilot normal
 * and below2^1020. Source conversion and all pilot powers/Horner operations fit
 * a2^-30 relative allowance; eight extra exponent bits make a positive envelope.
 * Native argument propagation through64 updates, degree32 rational Horner/powers
 * and weight64 powers contributes fewer than2^24 envelope-weighted work ulps.
 * A2^32 allowance covers cancellation without assuming any relative result size.
 * An insufficient final interval returns to independently widened original work. */
static bool alternating_real_enclosure(lambert_request_t *request)
{
    if (request->cartesian || request->stationary || request->order > 0 || request->weight < 3 ||
        request->count > 64 || numr_sign(request->parts[1][0]) >= 0) return false;
    for (unsigned k = 0; k < 3; ++k) if (numr_is_named(request->parts[k][0])) return false;
    int coordinate;
    if (!num_int_argument(request->inputs[2], &coordinate) || coordinate < 0 || coordinate > 4 ||
        !bounded_dyadic(request->parts[0][0], 1, -3, false) ||
        !bounded_dyadic(request->parts[1][0], 1, -1, false)) return false;
    double amplitude = fabs(num_to_double(request->inputs[0])), base = fabs(num_to_double(request->inputs[1]));
    if (!(amplitude >= .00390625 && base >= .00390625)) return false;
    amplitude *= 1 + 0x1p-40; base *= 1 + 0x1p-40;
    unsigned degree = (unsigned)-request->order;
    unsigned __int128 row[32];
    num_lambert_coefficients(degree, row);
    double coefficients[32];
    for (unsigned j = 0; j < (degree ? degree : 1); ++j) coefficients[j] = (double)row[j];
    double argument = amplitude * pow(base, coordinate), bound = 0;
    for (size_t n = 0; n < request->count; ++n) {
        double polynomial = degree ? coefficients[degree - 1] : 1;
        for (unsigned j = degree ? degree - 1 : 0; j; --j)
            polynomial = polynomial * argument + coefficients[j - 1];
        bound += pow((double)n + coordinate, request->weight) * argument * polynomial /
            pow(1 - argument, degree + 1);
        argument *= base;
    }
    if (!(bound > 0 && isfinite(bound))) return false;
    int exponent;
    frexp(bound, &exponent);
    request->enclosure = 8;
    request->envelope_bits = exponent + 8;
    request->real_algebra = true;
    return true;
}

/* Positive-order disk work exposes an explicit arithmetic/tail radius. Original real half-integer
 * z in[0,32],0<q<=1/2 and |a|<=1/2 keep every argument inside the separated disk. For z>=1/2,
 * |a|<1 also proves |a*q^z|<1/sqrt(2); denominators remain larger than1/4. Initial powers
 * need only correctly rounded square roots and integer products. For weight r<=2 the positive
 * norm envelope is below2^(7*r+4). Disk work retains64 more coefficient bits: its own radius is
 * at most2^60 working ulps through8192 bits. Source propagation, at most100000 additions and
 * the bounded rational transposed tail fit2^96 envelope-weighted ulps, including cancellation. */
static bool contracting_disk_enclosure(lambert_request_t *request)
{
    if (request->stationary || request->order < 2 || request->weight > 2 ||
        !numr_is_zero(request->parts[2][1]) || !numr_is_zero(request->parts[1][1])) return false;
    for (unsigned k = 0; k < 3; ++k)
        for (unsigned c = 0; c < 2; ++c) if (numr_is_named(request->parts[k][c])) return false;
    number_t doubled = num_mul_long(request->inputs[2], 2);
    int coordinate;
    bool ok = num_is_valid(doubled) && num_int_argument(doubled, &coordinate) && coordinate >= 0 &&
        coordinate <= 64 && bounded_dyadic(request->parts[1][0], 1, -1, true);
    num_destroy(&doubled);
    if (!ok) return false;
    double upper = original_radius_upper(request->parts[0]);
    if (!(upper > 0 && (upper <= .5 || (coordinate >= 1 && upper < 1)))) return false;
    request->enclosure = 3;
    request->envelope_bits = 7 * request->weight + 4;
    request->real_algebra = num_is_real(request->inputs[0]);
    return true;
}

/* A bounded non-real base avoids the logarithm's pole and its cut: every non-zero
 * Cartesian base coordinate exceeds2^-9 in magnitude,1/8<|q|<=1/2,|a|<=1/2,
 * and each original coordinate of z lies in[-1/2,1/2]. Logarithm/exponential
 * arguments then stay bounded; their existing series/reduction errors and source
 * conditioning fit2^40 norm-weighted work ulps. Native work must additionally prove
 * |a*q^z|<=1/2 with a128-bit-or-wider pilot. Allowing its2^(40-working) uncertainty
 * gives an original radius below5/8, inside the disk kernel's admitted region.
 * Degrees<=2 have envelope below2^(7*r+8); the disk's64 extra bits and the2^96
 * arithmetic allowance contain source propagation, summation and omitted tails.
 * Failed initial admission returns to the original independently widened path. */
static bool bounded_cartesian_disk(lambert_request_t *request)
{
    if (request->stationary || request->order < 2 || request->weight > 2 ||
        numr_is_zero(request->parts[1][1])) return false;
    for (unsigned k = 0; k < 3; ++k)
        for (unsigned c = 0; c < 2; ++c) if (numr_is_named(request->parts[k][c])) return false;
    for (unsigned c = 0; c < 2; ++c) {
        if (!numr_is_zero(request->parts[1][c]) &&
            fabs(num_to_double(numr_borrow_number(request->parts[1][c]))) < .00390625) return false;
        number_t coordinate = numr_borrow_number(request->parts[2][c]), absolute = num_abs(coordinate);
        bool bounded = num_is_valid(absolute) && num_le(absolute, NUM_HALF);
        num_destroy(&absolute);
        if (!bounded) return false;
    }
    double amplitude = original_radius_upper(request->parts[0]), base = original_radius_upper(request->parts[1]);
    if (!(amplitude > 0 && amplitude <= .5 && base > .25 && base <= .5)) return false;
    request->enclosure = 7;
    request->envelope_bits = 7 * request->weight + 8;
    return true;
}

static number_t enclosed(const lambert_request_t *original)
{
    lambert_request_t request = *original;
    if (!request.enclosure) request.enclosure = 1;
    size_t working = request.precision + enclosure_budgets[request.enclosure].guard_bits;
    if (request.enclosure != 8) working += request.envelope_bits;
    if (working < 128) working = 128;
    while (working <= 15936) {
        request.working = working; request.enclosure_status = -1;
        void *value = native_workspace(&request);
        if (value) return request.result_complex ? num_complex_publish(value) : num_float_publish(value);
        if (request.enclosure_status < 0) return (number_t){0};
        if (request.enclosure >= 2 && request.enclosure != 5) {
            /* A common absolute radius can be deliberately pessimistic for a tiny component.
             * Retain the former original-source agreement path instead of rejecting that domain. */
            lambert_request_t fallback = *original;
            fallback.enclosure = 0; fallback.envelope_bits = 0;
            return num_refine_math_guarded(&fallback, fallback.precision, 64, evaluate);
        }
        int coordinate;
        if (request.count <= 64 && num_int_argument(request.inputs[2], &coordinate)) {
            NUM_SCOPE(scope);
            if (!scope) return (number_t){0};
            lambert_request_t exact = request;
            bool ok = true;
            for (unsigned k = 0; ok && k < 3; ++k) {
                exact.inputs[k] = exact_snapshot(request.inputs[k], working);
                ok = num_is_valid(exact.inputs[k]);
            }
            number_t rational = ok ? exact_section(&exact, coordinate) : (number_t){0};
            number_t result = {0};
            if (num_is_valid(rational)) {
                if (num_backend_of(&rational)->kind == NUMBER_COMPLEX)
                    result = num_complex_publish(numc_with_precision(num_payload(&rational), request.precision));
                else {
                    numr_t source = num_real_borrow(rational);
                    result = num_float_publish(numr_float_copy(&source, request.precision));
                }
            }
            return number_scope_result(&scope, result);
        }
        working += working < 512 ? 64 : working / 2;
    }
    errno = ERANGE; return (number_t){0};
}

/* Logarithms of the four unit axes are exact rational multiples of i*pi. Original signed
 * zeros choose the negative-axis bank; implicit scalar polylogarithms retain their lower bank. */
static int logarithm_axis(const lambert_request_t *request)
{
    if (!request->stationary || request->order != 1) return 0;
    for (unsigned k = 0; k < 3; ++k)
        for (unsigned c = 0; c < 2; ++c) if (numr_is_named(request->parts[k][c])) return 0;
    number_t real = numr_borrow_number(request->parts[0][0]);
    number_t imaginary = numr_borrow_number(request->parts[0][1]);
    if (numr_is_zero(request->parts[0][1]) && num_eq(real, NUM_TWO)) {
        bool explicit_bank = num_backend_of(request->inputs)->kind == NUMBER_COMPLEX;
        return explicit_bank && !numr_signbit(request->parts[0][1]) ? 2 : -2;
    }
    int axis = num_eq(real, NUM_ONE) ? num_eq(imaginary, NUM_ONE) ? 1 :
        num_eq(imaginary, NUM_NEG_ONE) ? -1 : 0 : 0;
    return axis;
}

/* An exact coefficient and pi are captured32 bits wider; sixteen working ulps enclose their product. */
static int rounded_pi_product(const numr_t *coefficient, const numf_t *constant, size_t working,
                                size_t precision, numf_t **result)
{
    if (numr_is_zero(coefficient)) {
        numf_t *zero = numf_small(0, precision);
        if (!zero) return -1;
        *result = zero;
        return 1;
    }
    numf_t *captured = numr_float_copy(coefficient, working + 32);
    numf_t *product = captured ? numf_binary(captured, constant, NUMF_MULTIPLY, working) : NULL;
    __int128 error = captured ? numf_top(captured) + numf_top(constant) + 4 - (__int128)working : 0;
    int status = product ? numf_round_absolute_persistent(product, error, precision, result) : -1;
    numf_free(captured); numf_free(product);
    return status;
}

/* On a2^-36-or-coarser dyadic grid, |Re(z)|,|Im(z)|<=32,N<=1024 and degree<=2
 * make each moment shorter than104 bits: qfloat moment arithmetic is exact.
 * Other bounded coordinates retain separate positive component majorants;
 * source capture, at most twenty normal operations and the pi product fit2^-85
 * of64 times the corresponding unsigned moment polynomial. In particular,
 * the imaginary majorant retains |Im(z)| instead of an unrelated real scale.
 * Tiny or cancelled components decline
 * rather than inheriting relative precision. Only original exact membership or
 * structural real algebra can prove a zero. No original source is modified. */
static int short_axis_section(const lambert_request_t *request, int axis, numc_t **result)
{
    if (request->precision > 53 || request->weight > 2 || request->count > 1024 ||
        fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 0;
    numf_t *captured[2] = {0}, *rounded[2] = {0};
    qfloat_t coordinate[2];
    bool exact_moment = true, real_grid = false;
    int status = 0;
    for (unsigned c = 0; c < 2; ++c) {
        if (!request->weight) { coordinate[c] = QF_ZERO; continue; }
        status = numr_capture_dyadic(request->parts[2][c], 32, captured + c);
        if (status < 0) goto finish;
        bool original_grid = status > 0;
        if (!status) {
            exact_moment = false;
            captured[c] = numr_float_copy(request->parts[2][c], 192);
            if (!captured[c]) { status = -1; goto finish; }
        }
        numf_view_t view;
        if (!numf_borrow(captured[c], &view)) { status = -1; goto finish; }
        coordinate[c] = numf_to_qfloat(captured[c]);
        if (!c) real_grid = original_grid && view.scale >= -36;
        if (view.scale < -36) exact_moment = false;
        if (fabs(coordinate[c].hi) > 32) { status = 0; goto finish; }
    }
    qfloat_t moment[2] = {{(double)request->count, 0}, {0, 0}};
    qfloat_t length = moment[0], shift = {(double)request->count - 1, 0};
    if (request->weight == 1) {
        moment[0] = qf_add(qf_mul(length, coordinate[0]),
            (qfloat_t){(double)(request->count * (request->count - 1) / 2), 0});
        moment[1] = qf_mul(length, coordinate[1]);
    } else if (request->weight == 2) {
        qfloat_t real = qf_sub(qf_mul(coordinate[0], qf_add(coordinate[0], shift)),
            qf_mul(coordinate[1], coordinate[1]));
        moment[0] = qf_add(qf_mul(length, real),
            (qfloat_t){(double)(request->count * (request->count - 1) * (2 * request->count - 1) / 6), 0});
        qfloat_t factor = qf_add(qf_mul(coordinate[0], (qfloat_t){2, 0}), shift);
        moment[1] = qf_mul(length, qf_mul(coordinate[1], factor));
    }
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, 128);
    if (!pi) { status = -1; goto finish; }
    qfloat_t constant = qf_mul(numf_to_qfloat(pi), (qfloat_t){.5 * axis, 0});
    qfloat_t negative = {-moment[1].hi, -moment[1].lo};
    qfloat_t values[2] = {qf_mul(negative, constant), qf_mul(moment[0], constant)};
    double bounds[2] = {0};
    if (!exact_moment) {
        double x = fabs(coordinate[0].hi), y = fabs(coordinate[1].hi), n = request->count;
        if (request->weight == 1) {
            bounds[0] = 64 * n * y;
            bounds[1] = 64 * (n * x + n * (n - 1) / 2);
        } else {
            bounds[0] = 64 * n * y * (2 * x + n + 1);
            bounds[1] = 64 * (n * (x * (x + n) + y * y) + n * (n - 1) * (2 * n - 1) / 6);
        }
    }
    for (unsigned c = 0; c < 2; ++c) {
        if (!values[c].hi && !values[c].lo) {
            bool structural = !c && (!request->weight || numr_is_zero(request->parts[2][1]) ||
                (request->weight == 2 && real_grid && !coordinate[0].lo &&
                 coordinate[0].hi == .5 * (1.0 - (double)request->count)));
            if (!exact_moment && !structural) { status = 0; goto finish; }
            rounded[c] = numf_small(0, request->precision);
            status = rounded[c] ? 1 : -1;
        } else {
            int accuracy = 90;
            if (!exact_moment) {
                int leading, envelope;
                if (!(bounds[c] > 0)) { status = 0; goto finish; }
                frexp(fabs(values[c].hi), &leading); frexp(bounds[c], &envelope);
                accuracy = leading - envelope + 82;
                if (accuracy < 2) { status = 0; goto finish; }
            }
            status = numf_round_qfloat_interval(values[c], accuracy > 100 ? 100 : (unsigned)accuracy,
                request->precision, rounded + c);
        }
        if (status <= 0) goto finish;
    }
    *result = numc_capture_floats(rounded[0], rounded[1]);
    status = *result ? 1 : -1;
finish:
    numf_clear(captured, 2); numf_clear(rounded, 2);
    return status;
}

static number_t axis_section(const lambert_request_t *request, int axis)
{
    numc_t *short_result = NULL;
    int short_status = short_axis_section(request, axis, &short_result);
    if (short_status) return short_status > 0 ? num_complex_publish(short_result) : (number_t){0};
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    number_t shift = exact_snapshot(request->inputs[2], request->precision);
    number_t moment = num_is_valid(shift) ? num_lambert_moment_exact(shift, request->weight, request->count) :
                                            (number_t){0};
    number_t factor = axis == 2 || axis == -2 ? NUM_ONE : NUM_HALF;
    if (axis < 0) factor = num_neg(factor);
    number_t components[2] = {num_imag_part(moment), num_real_part(moment)};
    for (unsigned c = 0; c < 2; ++c) {
        number_t next = num_is_valid(components[c]) ? num_mul(components[c], factor) : (number_t){0};
        num_destroy(components + c); components[c] = next;
    }
    if (num_is_valid(components[0])) {
        number_t next = num_neg(components[0]);
        num_destroy(components); components[0] = next;
    }
    if (!num_is_valid(components[0]) || !num_is_valid(components[1])) return (number_t){0};
    numr_t originals[2] = {num_real_borrow(components[0]), num_real_borrow(components[1])};
    numr_t pi = num_real_borrow(NUM_PI);
    size_t working = request->precision + 48;
    while (working <= 15936) {
        numf_t *constant = numr_float_copy(&pi, working + 32), *rounded[2] = {0};
        int status = constant ? 1 : -1;
        for (unsigned c = 0; status > 0 && c < 2; ++c)
            status = rounded_pi_product(originals + c, constant, working, request->precision, rounded + c);
        number_t result = status > 0 ? num_complex_publish(numc_capture_floats(rounded[0], rounded[1])) :
                                       (number_t){0};
        numf_free(constant); numf_clear(rounded, 2);
        if (status || num_is_valid(result)) return number_scope_result(&scope, result);
        working += working < 512 ? 64 : working / 2;
    }
    errno = ERANGE; return (number_t){0};
}

/* For real arguments Li_1(w)=-log|1-w|-i*pi*[w>1] on the implicit lower bank.
 * Form the complete positive rational product first, then one enclosed logarithm; individual
 * cut contributions are counted exactly. No principal-log identity is applied to a complex product. */
static number_t finite_log_section(const lambert_request_t *request, bool *handled)
{
    *handled = false;
    if (request->cartesian || request->order != 1 || request->weight || request->precision > 53 ||
        request->count > 16 || request->stationary ||
        (!num_gt(request->inputs[0], NUM_ONE) && !num_gt(request->inputs[1], NUM_ONE))) return (number_t){0};
    for (unsigned k = 0; k < 3; ++k) if (numr_is_named(request->parts[k][0])) return (number_t){0};
    int coordinate;
    if (!num_int_argument(request->inputs[2], &coordinate) || coordinate < 0 || coordinate > 4 ||
        num_lt(request->inputs[0], NUM_ONE_TENTH) || num_gt(request->inputs[0], NUM_TEN) ||
        num_lt(request->inputs[1], NUM_HALF) || num_gt(request->inputs[1], NUM_TWO))
        return (number_t){0};
    NUM_SCOPE(scope);
    if (!scope) { *handled = true; return (number_t){0}; }
    number_t a = exact_snapshot(request->inputs[0], request->precision);
    number_t q = exact_snapshot(request->inputs[1], request->precision);
    number_t initial = num_is_valid(q) ? num_pow_int(q, coordinate) : (number_t){0};
    number_t w = num_is_valid(initial) ? num_mul(a, initial) : (number_t){0};
    number_t product = num_clone(NUM_ONE);
    unsigned cuts = 0;
    for (size_t n = 0; n < request->count; ++n) {
        if (!num_is_valid(w) || !num_is_valid(product)) { *handled = true; return (number_t){0}; }
        number_t difference = num_sub(NUM_ONE, w);
        if (num_is_zero(difference)) { *handled = true; errno = EDOM; return (number_t){0}; }
        cuts += num_lt(difference, NUM_ZERO);
        number_t next = num_is_valid(difference) ? num_mul(product, difference) : (number_t){0};
        num_destroy(&product); num_destroy(&difference); product = next;
        if (n + 1 < request->count) {
            next = num_mul(w, q); num_destroy(&w); w = next;
        }
    }
    if (!cuts) return (number_t){0};
    if (!num_is_valid(product)) { *handled = true; return (number_t){0}; }
    number_t magnitude = num_abs(product);
    if (!num_is_valid(magnitude)) { *handled = true; return (number_t){0}; }
    numr_t original = num_real_borrow(magnitude);
    numf_t *logarithm = NULL, *rounded[2] = {0};
    __int128 radius;
    int status;
    if (num_eq(magnitude, NUM_ONE)) {
        rounded[0] = numf_small(0, request->precision);
        status = rounded[0] ? 1 : -1;
    } else {
        status = numf_log_short_work(&original, &logarithm, &radius);
    }
    if (status > 0 && logarithm) {
        logarithm = numf_scaled_take(logarithm, 0, true);
        status = logarithm ? numf_round_absolute_persistent(logarithm, radius, request->precision, rounded) : -1;
    }
    if (status > 0) {
        number_t coefficient = num_create_from_long(-(long)cuts);
        if (!num_is_valid(coefficient)) status = -1;
        else {
            numr_t factor = num_real_borrow(coefficient), pi = num_real_borrow(NUM_PI);
            numf_t *constant = numr_float_copy(&pi, 160);
            status = constant ? rounded_pi_product(&factor, constant, 128, request->precision, rounded + 1) : -1;
            numf_free(constant);
        }
    }
    number_t result = status > 0 ? num_complex_publish(numc_capture_floats(rounded[0], rounded[1])) :
                                   (number_t){0};
    *handled = status != 0;
    numf_free(logarithm); numf_clear(rounded, 2);
    return number_scope_result(&scope, result);
}

/* Exact fractions have no stored floating precision. If a narrow capture erases a non-zero
 * distance from an integer/half-integer, two otherwise independent passes could both select
 * the same exact axis and agree spuriously. Retain that distance plus the ordinary result
 * guards in every work pass. Wider retries still increase independently. Ordinary floating
 * operands already carry their stored budget and never need this extra capture allowance. */
static bool prepare_source_guard(lambert_request_t *request)
{
    int saved = errno;
    bool split_power = !request->weight && !request->order && request->count == 1 &&
        numr_is_zero(request->parts[0][1]) && numr_is_zero(request->parts[1][1]) &&
        numr_is_zero(request->parts[2][1]) && numr_sign(request->parts[1][0]) < 0;
    for (unsigned k = 0; k < 3; ++k) {
        for (unsigned c = 0; c < 2; ++c) {
            bool split = split_power && k == 2 && !c;
            numr_kind_t kind = numr_kind(request->parts[k][c]);
            if (kind != NUMR_RATIONAL && !(split && kind == NUMR_FLOAT &&
                !numr_is_named(request->parts[k][c]))) continue;
            number_t original = numr_borrow_number(request->parts[k][c]);
            double point = num_to_double(original), twice = 2 * point;
            if (!point || !isfinite(point) || fabs(twice) > 200000 || trunc(twice) != twice) continue;
            number_t integer = num_create_from_long((long)twice);
            number_t centre = num_is_valid(integer) ? num_div(integer, NUM_TWO) : (number_t){0};
            number_t offset = num_is_valid(centre) ? num_sub(original, centre) : (number_t){0};
            num_destroy(&integer); num_destroy(&centre);
            if (!num_is_valid(offset)) return false;
            if (!num_is_zero(offset)) {
                if (split) {
                    /* A one-term Li_0 is a separated Mobius map. Retain the original phase
                     * distance directly, avoiding wide pi cancellation in q^z. */
                    request->coordinate_offset = offset;
                    request->twice_anchor = (int)twice;
                    offset = (number_t){0};
                } else if (kind == NUMR_RATIONAL) {
                    long exponent = num_get_exponent2(offset);
                    size_t guard = exponent < -15936 ? 15937 : exponent < 0 ? (size_t)-exponent + 4 : 0;
                    if (guard > request->source_guard) request->source_guard = guard;
                }
            }
            num_destroy(&offset);
        }
    }
    errno = saved;
    return true;
}

static number_t numerical_section(lambert_request_t *request)
{
    int coordinate;
    int axis = logarithm_axis(request);
    if (axis) return axis_section(request, axis);
    bool handled;
    number_t logarithmic = finite_log_section(request, &handled);
    if (handled) return logarithmic;
    if (!request->cartesian && !request->stationary && request->precision <= 53) {
        if (!num_int_argument(request->inputs[2], &coordinate)) coordinate = INT_MIN;
        const numr_t *sources[3] = {request->parts[0][0], request->parts[1][0], request->parts[2][0]};
        numf_t *short_result = NULL;
        int status = numf_lambert_sum_short(sources, request->weight, request->order, request->count,
            coordinate, request->precision, &short_result);
        if (status) return status > 0 ? num_float_publish(short_result) : (number_t){0};
    }
    unsigned period = complete_period(request);
    if (period) {
        if (!request->exact && request->precision <= 53) {
            numc_t *short_result = NULL;
            int status = numc_lambert_periodic_short(request->parts[0], period, (unsigned)-request->order,
                request->count, request->precision, &short_result);
            if (status) return status > 0 ? num_complex_publish(short_result) : (number_t){0};
        }
        return periodic_section(request, period);
    }
    if (!request->stationary && request->precision <= 53) {
        numc_t *short_result = NULL;
        int status = numc_lambert_sum_short(request->parts, request->weight, request->order, request->count,
            request->precision, &short_result);
        if (status) return status > 0 ? num_complex_publish(short_result) : (number_t){0};
    }
    if (short_exact_section(request, &coordinate)) return dyadic_section(request, coordinate);
    if (!prepare_source_guard(request)) return (number_t){0};
    if (request->source_guard) return num_refine_math_guarded(request, request->precision, 64, evaluate);
    if (positive_algebraic(request) || positive_dyadic_enclosure(request) || complex_algebraic(request) ||
        finite_separated_algebraic(request) || alternating_real_enclosure(request) ||
        contracting_disk_enclosure(request) || bounded_cartesian_disk(request))
        return enclosed(request);
    /* This remains the documented independent wider-agreement path: start with64 extra bits
     * and double them after each evaluation until final result coordinates agree. */
    return num_refine_math_guarded(request, request->precision, 64, evaluate);
}

/* Select exact finite algebra or native original-source work without changing global precision. */
number_t num_lambert_S(number_t a, number_t q, number_t z,
                        number_t weight, number_t order, number_t count)
{
    if (!number_work_poll()) return (number_t){0};
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    lambert_request_t request = {.inputs = {a, q, z}, .zero = num_real_borrow(NUM_ZERO), .exact = true};
    int r, s, n = 0;
    bool infinite = num_eq(count, NUM_INF);
    if (!num_int_argument(weight, &r) || !num_int_argument(order, &s) ||
        r < 0 || r > 64 || s < -32 || s > 32 ||
        (!infinite && (!num_int_argument(count, &n) || n < 0 || n > 100000))) {
        errno = EDOM; return (number_t){0};
    }
    request.weight = (unsigned)r; request.order = s; request.count = infinite ? SIZE_MAX : (size_t)n;
    for (unsigned k = 0; k < 3; ++k) {
        const number_backend_t *backend = num_backend_of(request.inputs + k);
        if (!backend) { errno = EINVAL; return (number_t){0}; }
        if (!num_is_finite(request.inputs[k])) { errno = EDOM; return (number_t){0}; }
        size_t bits = num_get_prec_bits(request.inputs[k]);
        if (bits > request.precision) request.precision = bits;
        request.exact = request.exact && num_is_exact(request.inputs[k]);
        if (backend->kind == NUMBER_COMPLEX) {
            request.cartesian = true;
            for (unsigned c = 0; c < 2; ++c)
                request.parts[k][c] = numc_component(num_payload(request.inputs + k), c ? NUMC_IMAGINARY : NUMC_REAL);
        } else {
            request.scalars[k] = num_real_borrow(request.inputs[k]);
            request.parts[k][0] = request.scalars + k; request.parts[k][1] = &request.zero;
        }
    }
    number_t result = {0};
    if (!request.count || num_is_zero(a)) result = num_clone(NUM_ZERO);
    else if (num_is_zero(q)) errno = EDOM;
    else {
        request.stationary = !infinite && numr_is_zero(request.parts[1][1]) && real_unit(request.parts[1][0]);
        if (!request.precision) request.precision = num_get_default_prec_bits();
        int coordinate;
        if (request.count == 1 && r && num_is_zero(z)) {
            if (s <= 1 && numr_is_zero(request.parts[0][1]) && real_unit(request.parts[0][0])) errno = EDOM;
            else result = request.exact ? num_clone(NUM_ZERO) : num_float_publish(numf_small(0, request.precision));
        }
        else if (exact_stationary(&request)) result = stationary_work(&request, request.precision);
        else if (request.exact && s <= 0 && request.count <= 64 && num_int_argument(z, &coordinate) &&
                 coordinate >= -100000 && coordinate <= 100000) result = exact_section(&request, coordinate);
        else if (request.precision > 8192) errno = ERANGE;
        else if (request.count == 1 && !r && num_is_zero(z) &&
                 (s > 0 || (!numr_is_named(request.parts[0][0]) && !numr_is_named(request.parts[0][1])))) {
            if (s > 0) result = one_term_polylog(&request);
            else {
                int status = one_term_rational(&request, &result);
                if (!status) {
                    number_t argument = exact_snapshot(a, request.precision);
                    result = num_is_valid(argument) ? num_lambert_polylog_exact(argument, (unsigned)-s) :
                                                      (number_t){0};
                    result = capture_algebraic(&request, result, request.precision);
                }
            }
        }
        else result = numerical_section(&request);
    }
    if (num_is_valid(result) && request.cartesian && num_backend_of(&result)->kind != NUMBER_COMPLEX) {
        number_t zero = num_get_prec_bits(result) ? num_float_publish(numf_small(0, num_get_prec_bits(result))) : NUM_ZERO;
        result = num_is_valid(zero) ? num_create_from_parts(result, zero) : (number_t){0};
    }
    if (!number_work_poll()) num_destroy(&result);
    return number_scope_result(&scope, result);
}
