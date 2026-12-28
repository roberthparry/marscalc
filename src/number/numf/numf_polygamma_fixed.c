/**
 * @file numf_polygamma_fixed.c
 * @brief Bounded Q128 Gamma derivatives with shared coefficients and absolute rounding enclosures.
 *
 * The low-order and general-order real kernels share fixed-point multiplication, division and immutable
 * coefficient grids. Normalised powers and signed recurrence retain significant bits without per-term
 * numerical owners. Explicit tails and absolute radii survive cancellation before publication; wider
 * sources or ambiguous endpoints return to the ordinary finite kernels.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef unsigned __int128 pair_t;

/* The complete four-word product is retained until the Q128 grid truncation. */
static pair_t pair_multiply(pair_t left, pair_t right)
{
    pair_t low = (pair_t)(uint64_t)left * (uint64_t)right;
    pair_t first = (pair_t)(left >> 64) * (uint64_t)right;
    pair_t second = (pair_t)(uint64_t)left * (right >> 64);
    pair_t high = (left >> 64) * (right >> 64);
    pair_t middle = (pair_t)(uint64_t)first + (uint64_t)second + (uint64_t)(low >> 64);
    high += (first >> 64) + (second >> 64) + (middle >> 64);
    return high;
}

static unsigned pair_bits(pair_t value)
{
    uint64_t high = value >> 64;
    return high ? 128 - (unsigned)__builtin_clzll(high) : 64 - (unsigned)__builtin_clzll((uint64_t)value);
}

static pair_t pair_digits(const numf_view_t *source, int64_t fractional)
{
    pair_t result = 0;
    __int128 shift = (__int128)source->scale + fractional;
    for (unsigned i = 0; i < 2; ++i) {
        __int128 position = 64 * (__int128)i - shift;
        uint64_t digit = 0;
        if (position > -64 && position < (__int128)source->count * 64) {
            if (position < 0)
                digit = source->words[0] << (unsigned)-position;
            else {
                size_t whole = (size_t)position / 64;
                unsigned part = (unsigned)position % 64;
                digit = source->words[whole] >> part;
                if (part && whole + 1 < source->count)
                    digit |= source->words[whole + 1] << (64 - part);
            }
        }
        result |= (pair_t)digit << (64 * i);
    }
    return result;
}

typedef struct {
    pair_t coefficient[3][40];
} pair_coefficients_t;

static pair_coefficients_t *pair_coefficients;

static const pair_coefficients_t *pair_coefficients_borrow(void)
{
    pair_coefficients_t *cached = __atomic_load_n(&pair_coefficients, __ATOMIC_ACQUIRE);
    if (cached)
        return cached;
    pair_coefficients_t *created = malloc(sizeof(*created));
    if (!created)
        return NULL;
    for (unsigned order = 0; order <= 2; ++order) {
        for (size_t n = 1; n <= 40; ++n) {
            const numf_t *value = numf_polygamma_coefficient_borrow(n, order, 256);
            numf_view_t view;
            if (!value || !numf_borrow(value, &view)) {
                free(created);
                return NULL;
            }
            created->coefficient[order][n - 1] = pair_digits(&view, 127 - (int64_t)(6 * n));
        }
    }
    cached = NULL;
    if (!__atomic_compare_exchange_n(&pair_coefficients, &cached, created, false,
                                    __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) {
        free(created);
        return cached;
    }
    return created;
}

/* A direct bounded quotient retains every source bit; no Newton seed or per-shift owner is needed. */
static pair_t pair_reciprocal(pair_t magnitude)
{
    unsigned bits = pair_bits(magnitude);
    pair_t denominator = magnitude << (128 - bits);
    uint64_t remainder[2];
    return numf_divide_fraction_full((pair_t)1 << 126, denominator, remainder);
}

typedef struct {
    pair_t digits;
    int64_t scale;
} normal_pair_t;

/* Normalising after every product retains 126 or more significant bits, independently of order. */
static normal_pair_t normal_product(normal_pair_t left, normal_pair_t right)
{
    pair_t product = pair_multiply(left.digits, right.digits);
    unsigned shift = 128 - pair_bits(product);
    return (normal_pair_t){product << shift, left.scale + right.scale - shift};
}

/* Align only the smaller term; carry normalisation retains the leading128 significant bits. */
static normal_pair_t normal_sum(normal_pair_t left, normal_pair_t right)
{
    if (!left.digits)
        return right;
    if (right.scale > left.scale) {
        normal_pair_t swap = left;
        left = right;
        right = swap;
    }
    int64_t dropped = left.scale - right.scale;
    pair_t aligned = dropped < 128 ? right.digits >> dropped : 0;
    pair_t sum = left.digits + aligned;
    if (sum < left.digits)
        return (normal_pair_t){(sum >> 1) | ((pair_t)1 << 127), left.scale + 1};
    return (normal_pair_t){sum, left.scale};
}

static normal_pair_t normal_power(normal_pair_t value, unsigned power)
{
    normal_pair_t result = {(pair_t)1 << 127, 1};
    while (power) {
        if (power & 1)
            result = normal_product(result, value);
        power >>= 1;
        if (power)
            value = normal_product(value, value);
    }
    return result;
}

static normal_pair_t normal_inverse(pair_t magnitude, int64_t exponent)
{
    pair_t reciprocal = pair_reciprocal(magnitude);
    unsigned shift = 128 - pair_bits(reciprocal);
    return (normal_pair_t){reciprocal << shift, 2 - exponent - shift};
}

typedef struct {
    pair_t coefficient[40];
    normal_pair_t factorial;
    unsigned reduction;
} general_pair_coefficients_t;

static general_pair_coefficients_t *general_pair_coefficients[17];

/* Cache only the bounded kernel's finite order grid. Every coefficient is derived from Gamma's
 * native exact source; none is a fixed decimal approximation or a reference-library import. */
static const general_pair_coefficients_t *general_pair_borrow(unsigned order)
{
    general_pair_coefficients_t *cached = __atomic_load_n(general_pair_coefficients + order, __ATOMIC_ACQUIRE);
    if (cached)
        return cached;
    general_pair_coefficients_t *created = malloc(sizeof(*created));
    if (!created)
        return NULL;
    uint64_t small_factorial = 1;
    for (unsigned k = 2; k < order; ++k)
        small_factorial *= k;
    unsigned bits = 64u - (unsigned)__builtin_clzll(small_factorial);
    created->factorial = (normal_pair_t){(pair_t)small_factorial << (128 - bits), bits};
    created->reduction = order <= 8 ? 24 : 32;
    number_t base = num_create_from_long(created->reduction);
    number_t power = num_is_valid(base) ? num_pow_int(base, 82) : (number_t){0};
    size_t denominator_bits = num_is_valid(power) ? num_bit_length(power) : 0;
    num_destroy(&base);
    num_destroy(&power);
    if (!denominator_bits) {
        free(created);
        return NULL;
    }
    bool valid = true;
    for (size_t n = 1; valid && n <= 41; ++n) {
        const numf_t *coefficient = numf_polygamma_coefficient_borrow(n, order, 256);
        valid = coefficient != NULL;
        numf_view_t view;
        if (valid && n <= 40) {
            valid = numf_top(coefficient) < (int64_t)(8 * n + 1) && numf_borrow(coefficient, &view);
            if (valid)
                created->coefficient[n - 1] = pair_digits(&view, 127 - (int64_t)(8 * n));
        } else if (valid) {
            /* At the chosen reduction the omitted normalised term is below 2^-132 of z^-order.
             * The positive differentiated Stirling remainder is bounded by that omitted term. */
            valid = numf_top(coefficient) - (__int128)denominator_bits + 2 < -132;
        }
    }
    if (!valid) {
        free(created);
        return NULL;
    }
    cached = NULL;
    if (!__atomic_compare_exchange_n(general_pair_coefficients + order, &cached, created, false,
                                    __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) {
        free(created);
        return cached;
    }
    return created;
}

/* At most64 reciprocal powers retain128 significant bits through normalised accumulation. Powers
 * lose fewer than8*order local units; alignment, addition, coefficients, Horner and factorial scaling
 * remain below8192 normalised result units for orders<=16. The omitted tail is smaller than that
 * allowance. Keep the absolute result-grid bound when reflected leading digits later cancel. */
static int general_pair_recurrence(const numf_t *source, unsigned order, size_t working,
                                     numf_t **result, __int128 *error)
{
    numf_view_t view;
    if (!numf_borrow(source, &view) || !view.count || view.count > 2 ||
        numf_top(source) < -3 || numf_top(source) > 8 || view.scale < -120)
        return 0;
    const general_pair_coefficients_t *coefficients = general_pair_borrow(order);
    if (!coefficients)
        return -1;
    pair_t x = view.words[0];
    if (view.count == 2)
        x |= (pair_t)view.words[1] << 64;
    int64_t scale = view.scale;
    if (scale > 0) {
        x <<= scale;
        scale = 0;
    }
    if (pair_bits(x) >= 127 || (view.negative && numf_top(source) > 5))
        return 0;
    __int128 coordinate = view.negative ? -(__int128)x : (__int128)x;
    pair_t unit = (pair_t)1 << -scale;
    normal_pair_t recurrence = {0}, negative = {0};
    unsigned bits = 32u - (unsigned)__builtin_clz(order);
    normal_pair_t multiplier = {(pair_t)order << (128 - bits), bits};
    unsigned shifts = 0;
    pair_t limit = (pair_t)coefficients->reduction << -scale;
    int64_t smallest = scale + pair_bits(x);
    while (coordinate < (__int128)limit) {
        pair_t magnitude = coordinate < 0 ? (pair_t)-coordinate : (pair_t)coordinate;
        if (!magnitude)
            return 0;
        int64_t exponent = scale + pair_bits(magnitude);
        if (exponent < smallest)
            smallest = exponent;
        normal_pair_t inverse = normal_inverse(magnitude, exponent);
        normal_pair_t term = normal_product(normal_power(inverse, order + 1), multiplier);
        if (coordinate < 0 && !(order & 1))
            negative = normal_sum(negative, term);
        else
            recurrence = normal_sum(recurrence, term);
        coordinate += (__int128)unit;
        ++shifts;
    }
    x = (pair_t)coordinate;
    int64_t exponent = scale + pair_bits(x);
    pair_t reciprocal = pair_reciprocal(x);
    pair_t inverse = reciprocal >> (exponent - 2);
    pair_t scaled = exponent < 6 ? reciprocal << (6 - exponent) : reciprocal >> (exponent - 6);
    pair_t step = pair_multiply(scaled, scaled);
    pair_t sum = coefficients->coefficient[39];
    for (size_t n = 39; n; --n)
        sum = coefficients->coefficient[n - 1] - pair_multiply(sum, step);
    sum = pair_multiply(sum, step) + ((pair_t)1 << 127) + ((inverse * order) >> 2);
    normal_pair_t approximation = normal_product((normal_pair_t){sum, 1},
        normal_power(normal_inverse(x, exponent), order));
    if (shifts)
        approximation = normal_sum(recurrence, approximation);
    approximation = normal_product(approximation, coefficients->factorial);
    uint64_t words[2] = {(uint64_t)approximation.digits, approximation.digits >> 64};
    numf_t *value = numf_from_words(words, 2, approximation.scale - 128, false, 128);
    if (!value)
        return -1;
    *error = approximation.scale - 115;
    __int128 peak = approximation.scale;
    if (negative.digits) {
        negative = normal_product(negative, coefficients->factorial);
        words[0] = (uint64_t)negative.digits;
        words[1] = negative.digits >> 64;
        numf_t *subtrahend = numf_from_words(words, 2, negative.scale - 128, false, 128);
        if (!subtrahend || !numf_replace(&value, numf_binary(value, subtrahend, NUMF_SUBTRACT, working))) {
            numf_free(subtrahend);
            numf_free(value);
            return -1;
        }
        numf_free(subtrahend);
        if (negative.scale > peak)
            peak = negative.scale;
        *error = peak - 113;
    }
    __int128 loss = numf_top(source) - smallest;
    if (loss < 0)
        loss = 0;
    __int128 captured = peak - working + loss + 8 + bits;
    if (captured > *error)
        *error = captured;
    *result = value;
    return 1;
}

/* The ordinary and general kernels share fixed-point primitives and native coefficient sources. */
int numf_polygamma_order_fixed(const numf_t *x, unsigned order, size_t working,
                                 size_t precision, numf_t **result)
{
    if (order < 3 || order > 16 || precision > 106)
        return 0;
    numf_view_t source;
    if (!numf_borrow(x, &source))
        return -1;
    numf_t *v[7] = {0};
    __int128 error = 0;
    int status;
    if (!source.negative || numf_top(x) <= 5) {
        status = general_pair_recurrence(x, order, working, v + 6, &error);
        if (status != 1)
            return status;
        if (!(order & 1))
            v[6] = numf_scaled_take(v[6], 0, true);
    } else {
        bool negative_gamma, upper_half;
        v[0] = numf_reflection_distance(x, working, &negative_gamma, &upper_half);
        v[1] = numf_scaled(x, 0, true, working);
        status = -1;
        if (!v[0] || !v[1] || !numf_replace(v + 1, numf_with_long(v[1], 1, NUMF_ADD, working)))
            goto finish;
        __int128 errors[3];
        status = general_pair_recurrence(v[1], order, working, v + 2, errors);
        if (status != 1)
            goto finish;
        status = general_pair_recurrence(v[0], order, working, v + 3, errors + 1);
        if (status != 1)
            goto finish;
        v[4] = numf_scaled(v[0], 0, true, working);
        status = -1;
        if (!v[4] || !numf_replace(v + 4, numf_with_long(v[4], 1, NUMF_ADD, working)))
            goto finish;
        status = general_pair_recurrence(v[4], order, working, v + 5, errors + 2);
        if (status != 1)
            goto finish;
        v[6] = numf_binary(upper_half ? v[5] : v[3], upper_half ? v[3] : v[5],
                          order & 1 ? NUMF_ADD : NUMF_SUBTRACT, working);
        status = -1;
        if (!v[6] || !numf_replace(v + 6, numf_binary(v[6], v[2], NUMF_SUBTRACT, working)))
            goto finish;
        error = errors[0];
        for (unsigned i = 1; i < 3; ++i)
            if (errors[i] > error)
                error = errors[i];
        error += 3;
        __int128 peak = numf_top(v[3]) > numf_top(v[5]) ? numf_top(v[3]) : numf_top(v[5]);
        __int128 loss = numf_top(x) - numf_top(v[0]);
        if (loss < 0)
            loss = 0;
        if (peak - working + loss + 8 > error)
            error = peak - working + loss + 8;
    }
    __int128 radius = error - numf_top(v[6]) + numf_precision(v[6]);
    status = v[6] && radius >= 0 && radius <= UINT_MAX ?
        numf_round_relative(v[6], (unsigned)radius, precision, result) : 0;
finish:
    numf_clear(v, 7);
    return status;
}

/* Digamma adds a guarded logarithm to the bounded recurrence; the absolute radius survives
 * subtraction near its real zero. No finite approximation is accepted from agreement alone. */
static int pair_logarithmic(pair_t x, int64_t scale, pair_t recurrence, int64_t anchor,
                              pair_t correction, size_t working, size_t precision, numf_t **result)
{
    uint64_t source[2] = {(uint64_t)x, x >> 64};
    uint64_t fraction[2] = {(uint64_t)correction, correction >> 64};
    uint64_t sum[2] = {(uint64_t)recurrence, recurrence >> 64};
    numf_t *v[5] = {numf_from_words(source, 2, scale, false, working)};
    v[1] = v[0] ? numf_eval_work(NUMF_LOG, v[0], working) : NULL;
    v[2] = v[1] ? numf_from_words(fraction, 2, -128, false, 128) : NULL;
    v[3] = v[2] ? numf_from_words(sum, 2, anchor - 128, false, 128) : NULL;
    int status = -1;
    if (!v[3])
        goto finish;
    __int128 peak = numf_top(v[1]);
    if (numf_top(v[3]) > peak)
        peak = numf_top(v[3]);
    v[4] = numf_binary(v[1], v[2], NUMF_SUBTRACT, working);
    if (!v[4] || !numf_replace(v + 4, numf_binary(v[4], v[3], NUMF_SUBTRACT, working)))
        goto finish;
    unsigned accumulated = 64u - (unsigned)__builtin_clzll(working);
    __int128 error = peak - working + 22 + accumulated;
    if (anchor - 120 > error)
        error = anchor - 120;
    __int128 radius = error - numf_top(v[4]) + working;
    status = radius >= 0 && radius <= UINT_MAX ?
        numf_round_relative(v[4], (unsigned)radius, precision, result) : 0;
finish:
    numf_clear(v, 5);
    return status;
}

/* The normalised reciprocal is in (1/4,1/2]. Its square/cube errors are below2u/3u. At most
 * sixteen aligned recurrence terms therefore contribute fewer than64u. Horner contraction by at
 * most1/4 bounds all coefficient/product errors by4u; its argument derivative contributes less
 * than one further unit. Final products, alignment and the tail retain a total below256u.
 * Q128 errors in the scaled positive recurrence are thus below2^8 units on x>=1/16. The forty-term
 * Bernoulli remainder at z>=16 is below2^-131, by pi>3 and zeta(82)<2. With no recurrence,
 * a normalised reciprocal keeps that budget relative even at the largest accepted x. */
static int pair_polygamma(const numf_t *source, unsigned order, size_t working,
                           size_t precision, numf_t **result, __int128 *error_output)
{
    numf_view_t view;
    if (precision > 106 || !numf_borrow(source, &view) || view.negative || !view.count ||
        view.count > 2 || numf_top(source) < -3 || numf_top(source) > 8 || view.scale < -120)
        return 0;
    const pair_coefficients_t *coefficients = pair_coefficients_borrow();
    if (!coefficients)
        return -1;
    pair_t x = view.words[0];
    if (view.count == 2)
        x |= (pair_t)view.words[1] << 64;
    int64_t scale = view.scale;
    if (scale > 0) {
        x <<= scale;
        scale = 0;
    }
    pair_t unit = (pair_t)1 << -scale, recurrence = 0;
    int64_t first_exponent = scale + pair_bits(x);
    int64_t anchor = first_exponent < 2 ? (int64_t)(order + 1) * (2 - first_exponent) : 0;
    if (!order)
        anchor += 4;
    unsigned shifts = 0;
    while (scale + (int64_t)pair_bits(x) <= 4) {
        int64_t exponent = scale + pair_bits(x);
        pair_t inverse = pair_reciprocal(x), term = order ? pair_multiply(inverse, inverse) : inverse;
        if (order == 2)
            term = pair_multiply(term, inverse);
        int64_t dropped = anchor - (int64_t)(order + 1) * (2 - exponent);
        recurrence += dropped < 128 ? term >> dropped : 0;
        x += unit;
        ++shifts;
    }
    pair_t normal = pair_reciprocal(x);
    int64_t exponent = scale + pair_bits(x), output_scale = 3 - exponent;
    pair_t inverse = normal >> (exponent - 2), scaled = normal >> (exponent - 5);
    pair_t step = pair_multiply(scaled, scaled);
    pair_t sum = coefficients->coefficient[order][39];
    for (size_t n = 39; n; --n)
        sum = coefficients->coefficient[order][n - 1] - pair_multiply(sum, step);
    sum = pair_multiply(sum, step);
    if (!order)
        return pair_logarithmic(x, scale, recurrence, anchor, 2 * sum + (inverse >> 1),
                                  working, precision, result);
    sum += (pair_t)1 << 127;
    if (order == 1) {
        sum += inverse >> 2;
        sum = pair_multiply(sum, normal);
    } else {
        sum += inverse >> 1;
        sum = pair_multiply(pair_multiply(sum, normal), normal);
        output_scale = 5 - 2 * exponent;
    }
    if (shifts) {
        int64_t dropped = anchor - output_scale + (order == 2);
        sum = (dropped < 128 ? sum >> dropped : 0) + recurrence;
        output_scale = anchor + (order == 2);
    }
    uint64_t words[2] = {(uint64_t)sum, sum >> 64};
    numf_t *value = numf_from_words(words, 2, output_scale - 128, order == 2, 128);
    if (!value)
        return -1;
    __int128 error = output_scale - 120;
    __int128 captured = numf_top(value) - working + 5;
    if (captured > error)
        error = captured;
    if (error_output) {
        *error_output = error;
        *result = value;
        return 1;
    }
    __int128 radius = error - numf_top(value) + 128;
    int status = radius >= 0 && radius <= UINT_MAX ?
        numf_round_relative(value, (unsigned)radius, precision, result) : 0;
    numf_free(value);
    return status;
}

typedef struct {
    pair_t fraction;
    uint64_t integral;
} periodic_fixed_t;

typedef struct {
    periodic_fixed_t coefficient[2][80];
} periodic_coefficients_t;

/* Multiplication by a fractional Q128 argument retains the small integer part separately.
 * The coefficient grid keeps all 128 fractional bits, including after the final derivative factor. */
static periodic_fixed_t periodic_multiply(periodic_fixed_t left, pair_t right)
{
    pair_t lower = pair_multiply(left.fraction, right);
    pair_t first = (pair_t)left.integral * (uint64_t)right;
    pair_t second = (pair_t)left.integral * (right >> 64) + (first >> 64);
    pair_t shifted = (pair_t)(uint64_t)first | (second << 64);
    pair_t sum = lower + shifted;
    return (periodic_fixed_t){sum, (uint64_t)(second >> 64) + (sum < lower)};
}

static periodic_fixed_t periodic_add(periodic_fixed_t left, periodic_fixed_t right)
{
    pair_t sum = left.fraction + right.fraction;
    return (periodic_fixed_t){sum, left.integral + right.integral + (sum < left.fraction)};
}

static periodic_coefficients_t *periodic_coefficients;

/* Fixed-radix tables own only their published storage; their source coefficients have separate lifetimes. */
static void __attribute__((destructor(101))) shutdown_coefficients(void)
{
    free(pair_coefficients);
    pair_coefficients = NULL;
    for (size_t i = 0; i < sizeof general_pair_coefficients / sizeof *general_pair_coefficients; ++i) {
        free(general_pair_coefficients[i]);
        general_pair_coefficients[i] = NULL;
    }
    free(periodic_coefficients);
    periodic_coefficients = NULL;
}

/* Differentiate the convergent cotangent expansion. Bernoulli values and pi come from the
 * existing native caches. Guarded factorial-scaled powers avoid growing exact factorial owners. */
static const periodic_coefficients_t *periodic_coefficients_borrow(void)
{
    periodic_coefficients_t *cached = __atomic_load_n(&periodic_coefficients, __ATOMIC_ACQUIRE);
    if (cached)
        return cached;
    periodic_coefficients_t *created = malloc(sizeof(*created));
    const size_t precision = 320;
    const numf_t *pi = created ? numf_constant_borrow(NUMF_CONST_PI, precision) : NULL;
    numf_t *v[3] = {pi ? numf_binary(pi, pi, NUMF_MULTIPLY, precision) : NULL};
    if (v[0])
        v[0] = numf_scaled_take(v[0], 2, false);
    v[1] = v[0] ? numf_small(1, precision) : NULL;
    bool valid = v[1] != NULL;
    for (size_t n = 1; valid && n <= 81; ++n) {
        const numf_t *bernoulli = numf_polygamma_coefficient_borrow(n, 1, precision);
        valid = bernoulli && numf_replace(v + 1, numf_binary(v[1], v[0], NUMF_MULTIPLY, precision)) &&
            numf_replace(v + 1, numf_with_long(v[1], (long)((2 * n - 1) * (2 * n)), NUMF_DIVIDE, precision));
        if (!valid)
            break;
        numf_free(v[2]);
        v[2] = numf_binary(bernoulli, v[1], NUMF_MULTIPLY, precision);
        if (v[2] && !(n & 1))
            v[2] = numf_scaled_take(v[2], 0, true);
        valid = v[2] && numf_replace(v + 2, numf_with_long(v[2], (long)(2 * n - 1), NUMF_MULTIPLY, precision));
        numf_view_t view;
        if (valid && n <= 80) {
            valid = numf_borrow(v[2], &view);
            if (valid)
                created->coefficient[0][n - 1] = (periodic_fixed_t){
                    pair_digits(&view, 128), (uint64_t)pair_digits(&view, 0)};
        }
        if (valid && n >= 2) {
            valid = numf_replace(v + 2, numf_with_long(v[2], (long)(2 * (n - 1)), NUMF_MULTIPLY, precision)) &&
                numf_borrow(v[2], &view);
            if (valid)
                created->coefficient[1][n - 2] = (periodic_fixed_t){
                    pair_digits(&view, 128), (uint64_t)pair_digits(&view, 0)};
        }
    }
    numf_clear(v, 3);
    if (!valid) {
        free(created);
        return NULL;
    }
    cached = NULL;
    if (!__atomic_compare_exchange_n(&periodic_coefficients, &cached, created, false,
                                    __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) {
        free(created);
        return cached;
    }
    return created;
}

/* For d<2^e<=1/2, choose N so 2*e*N<=-160. The first omitted derivative coefficient is
 * below 2^17 and subsequent term ratios are below1/2; the tail is below 2^-139. At most eighty
 * coefficients are required. Coefficient rounding, truncated products and argument sensitivity fit
 * within 256 unscaled Q128 units; sixteen units enclose the reciprocal pole. Indeed zeta(2n)<2
 * bounds the first polynomial's slope by32 and half the second polynomial's slope by133 on
 * squared arguments at most1/4. Fewer than eight further units cover coefficient/product errors.
 * The separately captured input and arithmetic errors belong to the enclosing reflection. */
static int pair_periodic(const numf_t *distance, unsigned order, size_t working,
                            numf_t **result, __int128 *error)
{
    numf_view_t view;
    if (!numf_borrow(distance, &view) || !view.count || view.count > 2 || view.scale < -120 ||
        numf_top(distance) < -3)
        return 0;
    if (order == 2 && view.count == 1 && view.words[0] == 1 && view.scale == -1) {
        *result = numf_small(0, working);
        *error = INT64_MIN / 4;
        return *result ? 1 : -1;
    }
    const periodic_coefficients_t *coefficients = periodic_coefficients_borrow();
    if (!coefficients)
        return -1;
    pair_t magnitude = view.words[0];
    if (view.count == 2)
        magnitude |= (pair_t)view.words[1] << 64;
    pair_t fraction = magnitude << (view.scale + 128), square = pair_multiply(fraction, fraction);
    __int128 top = numf_top(distance);
    unsigned contraction = top < 0 ? (unsigned)(-2 * top) : 2;
    size_t count = (160 + contraction - 1) / contraction;
    periodic_fixed_t sum = coefficients->coefficient[order - 1][count - 1];
    for (size_t n = count - 1; n; --n)
        sum = periodic_add(coefficients->coefficient[order - 1][n - 1], periodic_multiply(sum, square));
    if (order == 2)
        sum = periodic_multiply(sum, fraction);
    uint64_t digits[3] = {(uint64_t)sum.fraction, sum.fraction >> 64, sum.integral};
    numf_t *correction = numf_from_words(digits, 3, -128, false, 160);
    pair_t inverse = pair_reciprocal(magnitude), pole = pair_multiply(inverse, inverse);
    if (order == 2)
        pole = pair_multiply(pole, inverse);
    int64_t exponent = view.scale + pair_bits(magnitude);
    int64_t pole_scale = (int64_t)(order + 1) * (2 - exponent) + (order == 2);
    digits[0] = (uint64_t)pole;
    digits[1] = pole >> 64;
    numf_t *singular = correction ? numf_from_words(digits, 2, pole_scale - 128, order == 2, 128) : NULL;
    numf_t *value = singular ? numf_binary(singular, correction, NUMF_ADD, working) : NULL;
    numf_free(correction);
    numf_free(singular);
    if (!value)
        return -1;
    *error = -120;
    if (pole_scale - 124 > *error)
        *error = pole_scale - 124;
    *result = value;
    return 1;
}

static int pair_reflection(const numf_t *x, unsigned order, size_t working,
                             size_t precision, numf_t **result)
{
    if (!order || precision > 106 || numf_top(x) > 8)
        return 0;
    bool gamma_negative, upper_half;
    numf_t *v[5] = {numf_reflection_distance(x, working, &gamma_negative, &upper_half)};
    int status = -1;
    if (!v[0])
        goto finish;
    v[1] = numf_scaled(x, 0, true, working);
    if (!v[1] || !numf_replace(v + 1, numf_with_long(v[1], 1, NUMF_ADD, working)))
        goto finish;
    __int128 periodic_error = 0, base_error = 0;
    status = pair_periodic(v[0], order, working, v + 2, &periodic_error);
    if (status != 1)
        goto finish;
    status = pair_polygamma(v[1], order, 160, precision, v + 3, &base_error);
    if (status != 1)
        goto finish;
    __int128 peak = numf_top(v[2]);
    if (numf_top(v[3]) > peak)
        peak = numf_top(v[3]);
    if (order == 2 && !upper_half)
        v[2] = numf_scaled_take(v[2], 0, true);
    v[4] = order == 1 ? numf_binary(v[2], v[3], NUMF_SUBTRACT, working) :
                       numf_binary(v[2], v[3], NUMF_ADD, working);
    if (!v[4]) {
        status = -1;
        goto finish;
    }
    __int128 loss = numf_top(x) - numf_top(v[0]);
    if (loss < 0)
        loss = 0;
    __int128 error = periodic_error > base_error ? periodic_error + 2 : base_error + 2;
    if (peak - working + 12 + loss > error)
        error = peak - working + 12 + loss;
    __int128 radius = error - numf_top(v[4]) + working;
    status = radius >= 0 && radius <= UINT_MAX ?
        numf_round_relative(v[4], (unsigned)radius, precision, result) : 0;
finish:
    numf_clear(v, 5);
    return status;
}

/* Share the bounded dispatcher without recapturing or reinterpreting the original argument. */
int numf_polygamma_fixed(const numf_t *x, bool negative, unsigned order, size_t working,
                            size_t precision, numf_t **result)
{
    return negative ? pair_reflection(x, order, working, precision, result) :
                      pair_polygamma(x, order, working, precision, result, NULL);
}
