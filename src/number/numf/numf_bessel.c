/**
 * @file numf_bessel.c
 * @brief Original-source real cylinder recurrences and asymptotics with bounded final rounding.
 *
 * Low-order bounded dyadics use directed integer terms on a fixed grid without per-term owners.
 * Other inputs use a Frobenius recurrence carrying its leading power and factorial factor throughout.
 * Integer Struve coefficients use exact double factorials and pi, sharing the same product/quotient,
 * signed summation, tail and endpoint work. Near-pole order derivatives use harmonic-weighted terms.
 * Small positive arguments at order three halves share a stable power-leading recurrence. A bound
 * on the largest intermediate magnitude covers capture, coefficient, recurrence and summation
 * errors. A decreasing-ratio geometric majorant bounds the omitted tail. Exact dyadic enclosure
 * endpoints must round identically before an independently owned answer escapes the workspace.
 * Integer Y/K share harmonic-weighted work; large positive coordinates use a bounded asymptotic
 * remainder and the same directed grid primitives, avoiding numerical owners inside short-source loops.
 * Lommel shares the exact product/quotient operation, original-source leading powers and endpoint
 * enclosures. Its positive shifted coefficients use automatic word spans, and the half-order identity
 * uses a cancellation-free sine square with a separate original-source error allowance.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct {
    const numr_t *source;
    unsigned long order;
    size_t precision;
    bool modified;
    bool struve;
    bool negative_order;
} bessel_request_t;

static unsigned bits(uint64_t value)
{
    return 64u - (unsigned)__builtin_clzll(value);
}

static numf_t *integer(uint64_t word, size_t precision)
{
    return numf_from_words(&word, word != 0, 0, false, precision);
}

/* Exact binary powers keep their scale separate; other bounded integer powers share square-and-multiply. */
static numf_t *integer_power(const numf_t *source, unsigned long order, size_t precision)
{
    if (!order) return integer(1, precision);
    if (order == 1) return numf_with_precision(source, precision);
    if (order == 2) return numf_binary(source, source, NUMF_MULTIPLY, precision);
    numf_view_t view;
    if (!numf_borrow(source, &view)) return NULL;
    numf_t *power = NULL;
    if (view.count == 1 && view.words[0] == 1) {
        __int128 scale = (__int128)view.scale * order;
        if (scale < INT64_MIN || scale > INT64_MAX) { errno = EOVERFLOW; return NULL; }
        uint64_t one = 1;
        power = numf_from_words(&one, 1, (int64_t)scale, view.negative && (order & 1), precision);
    } else {
        power = integer(1, precision);
        numf_t *factor = numf_with_precision(source, precision);
        unsigned long remaining = order;
        while (power && factor && remaining) {
            if (remaining & 1) {
                numf_t *next = numf_binary(power, factor, NUMF_MULTIPLY, precision);
                numf_free(power);
                power = next;
            }
            remaining >>= 1;
            if (remaining) {
                numf_t *next = numf_binary(factor, factor, NUMF_MULTIPLY, precision);
                numf_free(factor);
                factor = next;
            }
        }
        if (!factor) { numf_free(power); power = NULL; }
        numf_free(factor);
    }
    return power;
}

static numf_t *leading_term(const numf_t *half, const numf_t *square, unsigned long order,
                            bool modified, size_t precision)
{
    if (!order) return integer(1, precision);
    if (order == 1) return numf_with_precision(half, precision);
    if (order == 2) return numf_scaled(square, -1, !modified, precision);
    numf_t *power = integer_power(half, order, precision);
    if (!power) return NULL;
    number_t factorial = num_factorial(order);
    numf_t *denominator = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, precision + 32) : NULL;
    numf_t *answer = denominator ? numf_binary(power, denominator, NUMF_DIVIDE, precision) : NULL;
    num_destroy(&factorial);
    numf_free(denominator);
    numf_free(power);
    return answer;
}

/* The half-integer Gamma factors reduce to exact double factorials times pi. Negative integer
 * orders have a reciprocal integer power and a finite sign, avoiding reflection near Gamma poles. */
static numf_t *struve_leading(const bessel_request_t *request, const numf_t *source, size_t precision)
{
    unsigned long order = request->order;
    long exponent = request->negative_order ? 1 - (long)order : 1 + (long)order;
    unsigned long magnitude = exponent < 0 ? (unsigned long)-exponent : (unsigned long)exponent;
    numf_t *power = integer_power(source, magnitude, precision + 32);
    numf_t *one = NULL, *factor = NULL, *denominator = NULL, *answer = NULL;
    number_t factorial = {0};
    if (!power) goto finish;
    if (exponent < 0) {
        one = integer(1, precision + 32);
        if (!one || !numf_replace(&power, numf_binary(one, power, NUMF_DIVIDE, precision + 32))) goto finish;
    }
    unsigned long degree = request->negative_order ? order > 1 ? 2 * order - 3 : 0 : 2 * order + 1;
    factorial = degree ? num_multifactorial(degree, 2) : num_clone(NUM_ONE);
    factor = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, precision + 32) : NULL;
    const numf_t *pi = factor ? numf_constant_borrow(NUMF_CONST_PI, precision + 32) : NULL;
    if (!pi) goto finish;
    if (request->negative_order) {
        if (!numf_replace(&power, numf_binary(power, factor, NUMF_MULTIPLY, precision + 32))) goto finish;
        answer = numf_binary(power, pi, NUMF_DIVIDE, precision);
    } else {
        denominator = numf_binary(pi, factor, NUMF_MULTIPLY, precision + 32);
        answer = denominator ? numf_binary(power, denominator, NUMF_DIVIDE, precision) : NULL;
    }
    if (answer) answer = numf_scaled_take(answer, 1, request->negative_order && ((order - 1) & 1));
finish:
    num_destroy(&factorial);
    numf_free(power); numf_free(one); numf_free(factor); numf_free(denominator);
    return answer;
}

static size_t span_length(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1]) --count;
    return count;
}

static void increment(uint64_t *words, size_t count)
{
    for (size_t i = 0; i < count && !++words[i]; ++i) {}
}

typedef struct {
    const uint64_t *words;
    size_t word_count;
    size_t capacity;
    __int128 scale;
    uint64_t *product;
    uint64_t *shifted;
} grid_factor_t;

/* Directed integer recurrence on a fixed binary grid. Product and quotient scratch are disjoint;
 * a discarded shift bit or a non-zero division remainder raises only the upper endpoint. */
static bool grid_step(uint64_t *value, const grid_factor_t *factor, uint64_t divisor, bool upper)
{
    size_t count = factor->capacity;
    const uint64_t *words = factor->words;
    uint64_t *product = factor->product, *shifted = factor->shifted;
    __int128 shift = factor->scale;
    size_t length = span_length(value, count);
    if (!length) return true;
    size_t previous = length;
    if (factor->word_count == 1 && words[0] == 1 && shift <= 0 && shift > -64 &&
        divisor <= (UINT64_MAX >> (unsigned)-shift)) {
        uint64_t remainder = num_integer_divide_word_span(value, value, length, divisor << (unsigned)-shift);
        if (upper && remainder) increment(value, count);
        return true;
    }
    length = num_integer_product_span(product, value, length, words, factor->word_count);
    if (length == SIZE_MAX) return false;
    bool lost = false;
    if (shift >= 0) {
        length = num_integer_shift_left_span(shifted, product, length, (size_t)shift);
    } else if (-shift > (__int128)length * 64) {
        length = 0;
        lost = true;
    } else {
        number_integer_view_t source = {.words = product, .count = length};
        bool guard = false, sticky = false;
        length = num_integer_shift_right_words(shifted, &source, (size_t)-shift, &guard, &sticky);
        lost = guard || sticky;
    }
    if (length < previous) memset(value + length, 0, (previous - length) * sizeof(*value));
    uint64_t remainder = length ? num_integer_divide_word_span(value, shifted, length, divisor) : 0;
    if (upper && (lost || remainder)) increment(value, count);
    return true;
}

static bool signed_magnitude(uint64_t *output, const uint64_t *input, size_t count)
{
    bool negative = (input[count - 1] >> 63) != 0;
    if (negative) {
        memset(output, 0, count * sizeof(*output));
        num_integer_accumulate_words(output, input, count, true);
    } else {
        memcpy(output, input, count * sizeof(*output));
    }
    return negative;
}

/* Small integral orders start from an exact dyadic coefficient. Every subsequent lower/upper
 * term is rounded outwards on one fixed grid; summation is exact two's-complement word work.
 * A term stores its lower endpoint and its usually much shorter interval width. If t=L+e,
 * 0<=e<=W, the next lower bound is floor(L*q/d), and ceil(W*q/d)+1 bounds its width.
 * For |x|<=64 the absolute series grows by less than exp(64). The extra128 bits cover this
 * growth, the bounded term count and directed-rounding units without signed span overflow.
 * A dense exact squared factor can retain only count*64 leading bits. Its discarded part is
 * below one unit of the adjusted factor scale. Since each non-negative term interval fits count
 * words, multiplying its upper endpoint by that missing factor contributes less than
 * 2^(count*64+factor_scale) grid units before division. Adding that outward bound at every step
 * encloses the original exact factor without a twice-as-wide product in each recurrence.
 * Once future ratios are below1/2, the current upper term also bounds the entire omitted tail.
 * No per-term numerical owner or empirical floating-error estimate is required. */
static int grid_attempt(const bessel_request_t *request, size_t working, size_t *suggested, numf_t **answer)
{
    if (request->struve || request->order > 2 || request->precision > 4096 || working > 4352 ||
        numr_is_named(request->source) || numr_kind(request->source) == NUMR_RATIONAL)
        return 2;
    numf_t *owned = NULL;
    const numf_t *source = numr_float_operand(request->source, working + 64, &owned);
    numf_view_t view;
    if (!source || !numf_borrow(source, &view)) { numf_free(owned); return -1; }
    if (!view.count || view.count > 132 || numf_top(source) > 7 ||
        (numf_top(source) == 7 && !(view.count == 1 && view.words[0] == 1 && view.scale == 6))) {
        numf_free(owned);
        return 2;
    }
    uint64_t factor[2 * view.count];
    size_t factor_count = num_integer_product_span(factor, view.words, view.count, view.words, view.count);
    if (factor_count == SIZE_MAX) { numf_free(owned); return -1; }
    __int128 factor_scale = 2 * ((__int128)view.scale - 1);
    __int128 factor_top = factor_scale + 64 * (factor_count - 1) + bits(factor[factor_count - 1]);
    uint64_t one = 1;
    const uint64_t *initial_words = !request->order ? &one : request->order == 1 ? view.words : factor;
    size_t initial_count = !request->order ? 1 : request->order == 1 ? view.count : factor_count;
    __int128 initial_scale = !request->order ? 0 : request->order == 1 ?
                             (__int128)view.scale - 1 : factor_scale - 1;
    __int128 initial_top = initial_scale + 64 * (initial_count - 1) + bits(initial_words[initial_count - 1]);
    __int128 scale = initial_top - working;
    if (scale < INT64_MIN || scale > INT64_MAX) { numf_free(owned); return 2; }
    size_t count = (working + 128 + 63) / 64;
    uint64_t low[count], high[count], width[count], sum_low[count], sum_width[count];
    uint64_t left[count], right[count], magnitude_low[count], magnitude_high[count];
    uint64_t product[count + factor_count + 2], shifted[count + factor_count + 2];
    memset(low, 0, sizeof(low));
    number_integer_view_t start = {.words = initial_words, .count = initial_count};
    __int128 shift = initial_scale - scale;
    bool guard = false, sticky = false;
    if (shift >= 0) num_integer_shift_left_span(low, initial_words, initial_count, (size_t)shift);
    else num_integer_shift_right_words(low, &start, (size_t)-shift, &guard, &sticky);
    memset(width, 0, sizeof(width));
    if (guard || sticky) width[0] = 1;
    memcpy(sum_low, low, sizeof(low)); memcpy(sum_width, width, sizeof(width));
    bool negative = view.negative && (request->order & 1);
    uint64_t factor_radius = 0;
    size_t factor_bits = 64 * (factor_count - 1) + bits(factor[factor_count - 1]);
    if (factor_bits > count * 64) {
        size_t dropped = factor_bits - count * 64;
        number_integer_view_t exact_factor = {.words = factor, .count = factor_count};
        factor_count = num_integer_shift_right_words(factor, &exact_factor, dropped, NULL, NULL);
        if (factor_count == SIZE_MAX) { numf_free(owned); return -1; }
        factor_scale += dropped;
        __int128 radius_exponent = (__int128)count * 64 + factor_scale;
        /* |x|<=64 gives factor_top<=11; retain an explicit bound if admission changes later. */
        if (radius_exponent > 63) { numf_free(owned); return 2; }
        factor_radius = radius_exponent <= 0 ? 1 : UINT64_C(1) << (unsigned)radius_exponent;
    }
    grid_factor_t recurrence = {factor, factor_count, count, factor_scale, product, shifted};
    numf_free(owned);
    for (uint64_t k = 1; k <= 200000; ++k) {
        uint64_t denominator = k * (k + request->order);
        if (!grid_step(low, &recurrence, denominator, false) ||
            !grid_step(width, &recurrence, denominator, true)) return -1;
        increment(width, count);
        uint64_t old = width[0];
        width[0] += factor_radius;
        if (width[0] < old) increment(width + 1, count - 1);
        bool subtract = !request->modified && (k & 1);
        num_integer_accumulate_words(sum_low, low, count, subtract);
        if (subtract) num_integer_accumulate_words(sum_low, width, count, true);
        num_integer_accumulate_words(sum_width, width, count, false);
        uint64_t next = (k + 1) * (k + 1 + request->order);
        if ((__int128)bits(next) - 1 < factor_top + 1) continue;
        memcpy(high, low, sizeof(high));
        num_integer_accumulate_words(high, width, count, false);
        size_t term_length = span_length(high, count);
        size_t term_bits = term_length ? (term_length - 1) * 64 + bits(high[term_length - 1]) : 0;
        signed_magnitude(left, sum_low, count);
        size_t sum_length = span_length(left, count);
        size_t sum_bits = sum_length ? (sum_length - 1) * 64 + bits(left[sum_length - 1]) : 0;
        if (term_bits > 2 && term_bits + request->precision + 4 > sum_bits) continue;
        memcpy(left, sum_low, sizeof(left)); memcpy(right, sum_low, sizeof(right));
        num_integer_accumulate_words(right, sum_width, count, false);
        num_integer_accumulate_words(left, high, count, true);
        num_integer_accumulate_words(right, high, count, false);
        bool low_negative = (left[count - 1] >> 63) != 0;
        bool high_negative = (right[count - 1] >> 63) != 0;
        int status = 0;
        if (low_negative == high_negative) {
            if (low_negative) {
                signed_magnitude(magnitude_low, right, count);
                signed_magnitude(magnitude_high, left, count);
            } else {
                memcpy(magnitude_low, left, sizeof(left)); memcpy(magnitude_high, right, sizeof(right));
            }
            status = numf_round_interval_words(magnitude_low, magnitude_high, count, (int64_t)scale,
                                                negative ^ low_negative, request->precision, answer);
            if (!status) {
                num_integer_accumulate_words(magnitude_high, magnitude_low, count, true);
                size_t width_length = span_length(magnitude_high, count);
                size_t width_bits = width_length ? (width_length - 1) * 64 + bits(magnitude_high[width_length - 1]) : 0;
                if (working > sum_bits) *suggested = working - sum_bits + width_bits + 8;
                if (term_bits > 2) continue;
            }
            /* A resolvable series tail gets more terms before a wider original-source retry. */
            return status;
        }
        if (term_bits <= 2) return 0;
    }
    errno = ERANGE;
    return -1;
}

/* A recurrence quotient borrows its exact divisor and non-zero multiplier, rounding the entire product once.
 * Binary-power factors need only an exponent/sign change; other products share unsigned word kernels. */
static __attribute__((noinline)) numf_t *product_quotient_view(const numf_t *term, const numf_t *factor,
                                                             const numf_view_t *denominator,
                                                             long multiplier, size_t precision)
{
    numf_view_t left, right;
    if (!numf_borrow(term, &left) || !numf_borrow(factor, &right)) return NULL;
    __int128 scale = (__int128)left.scale + right.scale;
    if (scale < INT64_MIN || scale > INT64_MAX) { errno = EOVERFLOW; return NULL; }
    uint64_t magnitude = multiplier < 0 ? 0ul - (unsigned long)multiplier : (unsigned long)multiplier;
    unsigned multiplier_shift = (unsigned)__builtin_ctzll(magnitude);
    magnitude >>= multiplier_shift;
    scale += multiplier_shift;
    if (scale < INT64_MIN || scale > INT64_MAX) { errno = EOVERFLOW; return NULL; }
    left.scale = (int64_t)scale;
    left.negative ^= right.negative ^ (multiplier < 0);
    left.qfloat = false;
    if (magnitude == 1 && right.count == 1 && right.words[0] == 1)
        return numf_binary_views(&left, denominator, NUMF_DIVIDE, precision);
    uint64_t product[left.count + right.count];
    if (right.count != 1 || right.words[0] != 1) {
        size_t count = num_integer_product_span(product, left.words, left.count, right.words, right.count);
        if (count == SIZE_MAX) return NULL;
        left.words = product;
        left.count = count;
    }
    uint64_t weighted[left.count + 1];
    if (magnitude != 1) {
        size_t count = num_integer_product_span(weighted, left.words, left.count, &magnitude, 1);
        if (count == SIZE_MAX) return NULL;
        left.words = weighted;
        left.count = count;
    }
    return numf_binary_views(&left, denominator, NUMF_DIVIDE, precision);
}

/* Word and finite divisors share one exact product and one final quotient rounding. */
static numf_t *product_quotient(const numf_t *term, const numf_t *factor,
                                uint64_t divisor, long multiplier, size_t precision)
{
    unsigned shift = (unsigned)__builtin_ctzll(divisor);
    uint64_t word = divisor >> shift;
    numf_view_t denominator = {.words = &word, .count = 1, .scale = shift};
    return product_quotient_view(term, factor, &denominator, multiplier, precision);
}

/* Positive exact divisors never amplify relative term error. At K terms, the combined allowance
 * is below 32*(K+n+2)^2 working ulps of the largest recorded magnitude: source capture uses 32
 * additional bits, coefficient preparation uses 2*n rounded operations, and each recurrence has
 * one square multiplication, one division and one sum. For K<=200000, n<=1000 and work>=65,
 * their relative-error products stay below twice their first-order sums. Bounding true term
 * magnitudes by twice their computed magnitudes gives at most
 * ((8*K+4*n+8)*(K+1)+2*K*(K+1)) working ulps. The geometric tail contributes below half another
 * such ulp, fitting the stated quadratic allowance. It is stopped two working bits below peak. */
static int attempt(const bessel_request_t *request, size_t working, size_t *suggested, numf_t **answer)
{
    int grid_status = grid_attempt(request, working, suggested, answer);
    if (grid_status != 2) return grid_status;
    numf_t *owned = NULL, *half = NULL, *square = NULL, *term = NULL, *sum = NULL;
    const numf_t *source = numr_float_operand(request->source, working + 32, &owned);
    int status = -1;
    if (!source) return -1;
    half = numf_scaled(source, request->struve ? 0 : -1, false, working + 32);
    square = half ? numf_binary(half, half, NUMF_MULTIPLY, working) : NULL;
    if (square && !request->modified) square = numf_scaled_take(square, 0, true);
    term = square ? request->struve ? struve_leading(request, source, working) :
                                      leading_term(half, square, request->order, request->modified, working) : NULL;
    sum = term ? numf_with_precision(term, working) : NULL;
    if (!sum) goto finish;
    __int128 peak = numf_top(term), square_top = numf_top(square);
    for (uint64_t k = 1; k <= 200000; ++k) {
        long index = request->negative_order ? -(long)request->order : (long)request->order;
        int64_t factor = 2 * (int64_t)k + 1 + 2 * index;
        uint64_t denominator = request->struve ? (2 * k + 1) * (uint64_t)(factor < 0 ? -factor : factor) :
                                                k * (k + request->order);
        numf_t *next = product_quotient(term, square, denominator, 1, working);
        if (next && request->struve && factor < 0) next = numf_scaled_take(next, 0, true);
        numf_free(term);
        term = next;
        if (!term) goto finish;
        next = numf_binary(sum, term, NUMF_ADD, working);
        numf_free(sum);
        sum = next;
        if (!sum) goto finish;
        __int128 term_top = numf_top(term), sum_top = numf_top(sum);
        if (term_top > peak) peak = term_top;
        if (sum_top > peak) peak = sum_top;
        int64_t next_factor = factor + 2;
        uint64_t next_denominator = request->struve ?
            (2 * (k + 1) + 1) * (uint64_t)(next_factor < 0 ? -next_factor : next_factor) :
            (k + 1) * (k + 1 + request->order);
        bool geometric = (!request->struve || next_factor > 0) &&
                         (__int128)bits(next_denominator) - 1 >= square_top + 2;
        if (geometric && term_top < peak - (__int128)working - 2) {
            unsigned allowance = 5 + 2 * bits(k + request->order + 2);
            status = numf_round_absolute(sum, peak - (__int128)working + allowance,
                                          request->precision, answer);
            if (!status && sum_top != INT64_MIN && peak > sum_top && peak - sum_top < 63808)
                *suggested = (size_t)(peak - sum_top) + allowance + 8;
            goto finish;
        }
    }
    errno = ERANGE;
finish:
    numf_free(owned); numf_free(half); numf_free(square); numf_free(term); numf_free(sum);
    return status;
}

static void *evaluate(void *context)
{
    const bessel_request_t *request = context;
    size_t extra = 5 + 2 * bits(request->precision + request->order + 1);
    if (request->order > 2) extra += bits(request->order);
    if (!request->modified) {
        double magnitude = num_to_double(numr_borrow_number(request->source));
        double order = (double)request->order;
        /* This upper-biased trial estimates cancellation only; the endpoint proof still decides acceptance. */
        double cancellation = ceil(1.5 * (hypot(order, magnitude) - order));
        if (cancellation > 0) extra += (size_t)cancellation;
    }
    if (request->precision < 65 && extra < 65 - request->precision) extra = 65 - request->precision;
    for (;;) {
        if (request->precision > 63808 || extra > 63808 - request->precision) {
            errno = EOVERFLOW;
            return NULL;
        }
        numf_t *answer = NULL;
        size_t suggested = 0;
        int status = attempt(request, request->precision + extra, &suggested, &answer);
        if (status < 0) return NULL;
        if (status) {
            if (!numf_escape(&answer)) { numf_free(answer); return NULL; }
            return answer;
        }
        extra *= 2;
        if (suggested > extra) extra = suggested;
    }
}

/* Read the original real source on every bounded retry and publish only an escaped final enclosure. */
numf_t *numf_bessel_integer(const numr_t *source, unsigned long order, bool modified, size_t precision)
{
    if (!source || numr_kind(source) == NUMR_INVALID || numr_is_zero(source) || order > 1000 ||
        !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    bessel_request_t request = {source, order, precision, modified, false, false};
    return numf_workspace_run(evaluate, &request);
}

/* Share the bounded real recurrence while retaining the signed integer Struve coefficient. */
numf_t *numf_struve_integer(const numr_t *source, long order, bool modified, size_t precision)
{
    if (!source || numr_kind(source) == NUMR_INVALID || numr_is_zero(source) || order < -1000 ||
        order > 1000 || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    bessel_request_t request = {source, order < 0 ? (unsigned long)-order : (unsigned long)order,
                                precision, modified, true, order < 0};
    return numf_workspace_run(evaluate, &request);
}

/* Both the bounded half-order recurrence and its order derivative share the same coefficient. */
static numf_t *three_halves_leading(const numf_t *source, size_t precision)
{
    const numf_t *normaliser = numf_constant_borrow(NUMF_CONST_INV_SQRT_2PI, precision + 32);
    numf_t *root = normaliser ? numf_sqrt(source, precision + 32) : NULL;
    numf_t *power = root ? numf_binary(source, root, NUMF_MULTIPLY, precision + 32) : NULL;
    numf_t *term = power ? numf_binary(power, normaliser, NUMF_MULTIPLY, precision + 32) : NULL;
    if (term && (!numf_replace(&term, numf_scaled(term, 1, false, precision + 32)) ||
        !numf_replace(&term, numf_with_long(term, 3, NUMF_DIVIDE, precision)))) {
        numf_free(term);
        term = NULL;
    }
    numf_free(root); numf_free(power);
    return term;
}

/* The leading coefficient is positive and every later magnitude decreases by more than a factor
 * two on 0<x<=2: the first ratio is at most4/10 and every later denominator grows. Original
 * capture, square root, cached constant, leading multiplication and
 * division contribute fewer than 32 working ulps. As for integral orders, propagation through K
 * products, scalar quotients and additions fits 256*(K+2)^2 ulps of the largest term. The current
 * omitted term bounds the later geometric tail; both endpoints must establish final rounding. */
static int three_halves_attempt(const bessel_request_t *request, size_t working, numf_t **answer)
{
    numf_t *owned = NULL, *term = NULL, *sum = NULL, *square = NULL;
    const numf_t *source = numr_float_operand(request->source, working + 32, &owned);
    int status = -1;
    term = source ? three_halves_leading(source, working) : NULL;
    if (!term) goto finish;
    square = numf_binary(source, source, NUMF_MULTIPLY, working + 32);
    if (square && !request->modified) square = numf_scaled_take(square, 0, true);
    sum = square ? numf_with_precision(term, working) : NULL;
    if (!sum) goto finish;
    __int128 peak = numf_top(term);
    for (uint64_t k = 1; k <= 200000; ++k) {
        if (!numf_replace(&term, product_quotient(term, square, 2 * k * (2 * k + 3), 1, working)) ||
            !numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, working))) goto finish;
        if (numf_top(sum) > peak) peak = numf_top(sum);
        if (numf_top(term) < peak - (__int128)working - 2) {
            status = numf_round_absolute(sum, peak - (__int128)working + 8 + 2 * bits(k + 2),
                                          request->precision, answer);
            goto finish;
        }
    }
    errno = ERANGE;
finish:
    numf_free(owned); numf_free(term); numf_free(sum); numf_free(square);
    return status;
}

static void *three_halves_work(void *context)
{
    const bessel_request_t *request = context;
    size_t extra = request->precision < 33 ? 65 - request->precision : 32;
    for (;;) {
        if (request->precision > 63808 || extra > 63808 - request->precision) {
            errno = EOVERFLOW;
            return NULL;
        }
        numf_t *answer = NULL;
        int status = three_halves_attempt(request, request->precision + extra, &answer);
        if (status < 0) return NULL;
        if (status) {
            if (!numf_escape(&answer)) { numf_free(answer); return NULL; }
            return answer;
        }
        extra *= 2;
    }
}

/* Use a principal positive-real series instead of subtracting almost equal circular factors. */
numf_t *numf_bessel_three_halves(const numr_t *source, bool modified, size_t precision)
{
    if (!source || numr_kind(source) == NUMR_INVALID || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    bessel_request_t request = {source, 0, precision, modified, false, false};
    return numf_workspace_run(three_halves_work, &request);
}

typedef struct {
    const numr_t *source;
    unsigned order;
    bool modified;
    bool struve;
    size_t working;
    __int128 error;
} derivative_request_t;

/* Anchor the Bessel defining series at k=m before differentiating order at-m. The forward derivative
 * carries harmonic H_k, and the m preceding coefficients give a finite backward polynomial.
 * No division by a near-zero order or subtraction of Gamma poles occurs. Shared component
 * arithmetic and the geometric tail retain a cubic operation-count allowance. On the compact
 * argument box, a1/8 complex neighbourhood and the shifted-Gamma Cauchy estimate bound source
 * sensitivity below2^64. Capturing coordinates32 bits wider is covered by the minimum16-bit peak
 * and the16+3*bits(K+m+2) allowance. At work>=65 the bounded error products remain below twice
 * their first-order sums, including harmonic accumulation and the final logarithmic composition.
 * Struve at-3/2 anchors at k=1: its forward ratio is q/[j*(j+3/2)], the same H_j weights arise,
 * and its single backward derivative is(3/2)*C_0/q. The shifted-Gamma Cauchy bound remains smaller
 * than the integer-centre bound, so the same capture and cubic work allowance applies. */
static void *derivative_work(void *context)
{
    derivative_request_t *request = context;
    size_t working = request->working;
    unsigned order = request->order;
    numf_t *owned = NULL, *half = NULL, *square = NULL, *coefficient = NULL, *centre = NULL;
    numf_t *term = NULL, *harmonic = NULL, *weighted = NULL, *back = NULL, *back_sum = NULL;
    numf_t *one = NULL, *contribution = NULL, *logarithm = NULL, *factor = NULL, *answer = NULL, *twice_square = NULL;
    bool complete = false;
    const numf_t *source = numr_float_operand(request->source, working + 32, &owned);
    if (!source) goto finish;
    half = numf_scaled(source, -1, false, working + 32);
    square = half ? numf_binary(half, half, NUMF_MULTIPLY, working + 32) : NULL;
    if (square && !request->modified) square = numf_scaled_take(square, 0, true);
    if (square) coefficient = request->struve ? three_halves_leading(source, working + 32) :
                                              leading_term(half, square, order, request->modified, working + 32);
    if (coefficient) centre = request->struve ? numf_bessel_three_halves(request->source, request->modified, working + 32) :
                                              numf_bessel_integer(request->source, order, request->modified, working + 32);
    if (!centre) goto finish;
    if (!request->modified && (order & 1)) {
        coefficient = numf_scaled_take(coefficient, 0, true);
        centre = numf_scaled_take(centre, 0, true);
    }
    term = coefficient ? numf_with_precision(coefficient, working) : NULL;
    harmonic = integer(0, working + 32); weighted = integer(0, working);
    one = integer(1, working + 32);
    if (!term || !harmonic || !weighted || !one) goto finish;
    if (request->struve) {
        twice_square = numf_scaled(square, 1, false, working + 32);
        if (!twice_square) goto finish;
    }
    __int128 peak = 16;
    uint64_t k;
    for (k = 1; k <= 200000; ++k) {
        uint64_t denominator = request->struve ? k * (2 * k + 3) : k * (k + order);
        if (!numf_replace(&term, product_quotient(term, twice_square ? twice_square : square,
                                                 denominator, 1, working))) goto finish;
        contribution = numf_with_long(one, (long)k, NUMF_DIVIDE, working + 32);
        if (!contribution || !numf_replace(&harmonic,
                numf_binary(harmonic, contribution, NUMF_ADD, working + 32))) goto finish;
        numf_free(contribution);
        contribution = numf_binary(term, harmonic, NUMF_MULTIPLY, working);
        if (!contribution || !numf_replace(&weighted,
                numf_binary(weighted, contribution, NUMF_ADD, working))) goto finish;
        __int128 top = numf_top(contribution), sum_top = numf_top(weighted);
        if (top > peak) peak = top;
        if (sum_top > peak) peak = sum_top;
        numf_free(contribution); contribution = NULL;
        /* |q|<=1 and k>=4 make all later harmonic-weighted ratios less than1/2. */
        if (k >= 4 && top < peak - (__int128)working - 8) break;
    }
    if (k > 200000) { errno = ERANGE; goto finish; }
    back = numf_with_precision(coefficient, working);
    back_sum = integer(0, working);
    if (!back || !back_sum) goto finish;
    for (unsigned r = 1; r <= order; ++r) {
        long multiplier = r == 1 ? (long)order : -(long)(r - 1) * (long)(order - r + 1);
        if (request->struve) multiplier = 3;
        if (!numf_replace(&back, numf_with_long(back, multiplier, NUMF_MULTIPLY, working))) goto finish;
        if (request->struve) back = numf_scaled_take(back, -1, false);
        if (!back || !numf_replace(&back, numf_binary(back, square, NUMF_DIVIDE, working)) ||
            !numf_replace(&back_sum, numf_binary(back_sum, back, NUMF_ADD, working))) goto finish;
        __int128 top = numf_top(back), sum_top = numf_top(back_sum);
        if (top > peak) peak = top;
        if (sum_top > peak) peak = sum_top;
    }
    logarithm = numf_elementary(NUMF_LOG, half, working + 32);
    const numf_t *gamma = logarithm ? numf_constant_borrow(NUMF_CONST_EULER_MASCHERONI, working + 32) : NULL;
    factor = gamma ? numf_binary(logarithm, gamma, NUMF_ADD, working + 32) : NULL;
    answer = factor ? numf_binary(factor, centre, NUMF_MULTIPLY, working) : NULL;
    if (!answer || !numf_replace(&answer, numf_binary(answer, weighted, NUMF_SUBTRACT, working)) ||
        !numf_replace(&answer, numf_binary(answer, back_sum, NUMF_ADD, working))) goto finish;
    if (numf_top(answer) > peak) peak = numf_top(answer);
    request->error = peak - (__int128)working + 16 + 3 * bits(k + order + 2);
    if (!numf_escape(&answer)) { numf_free(answer); answer = NULL; }
    complete = answer != NULL;
finish:
    if (!complete) { numf_free(answer); answer = NULL; }
    numf_free(owned); numf_free(half); numf_free(square); numf_free(coefficient); numf_free(centre);
    numf_free(term); numf_free(harmonic); numf_free(weighted); numf_free(back); numf_free(back_sum);
    numf_free(one); numf_free(contribution); numf_free(logarithm); numf_free(factor); numf_free(twice_square);
    return answer;
}

/* Supply bounded derivative work and its radius without exposing recurrence or workspace storage. */
numf_t *numf_bessel_order_derivative(const numr_t *source, unsigned magnitude, bool modified,
                                    size_t working, __int128 *error)
{
    if (!source || !error || magnitude > 4 || working < 65 || working > 63712) {
        errno = EINVAL;
        return NULL;
    }
    derivative_request_t request = {source, magnitude, modified, false, working, 0};
    numf_t *answer = numf_workspace_run(derivative_work, &request);
    if (answer) *error = request.error;
    return answer;
}

/* At order-3/2, one backward reciprocal-Gamma derivative joins the harmonic-weighted half series. */
numf_t *numf_struve_order_derivative(const numr_t *source, bool modified, size_t working, __int128 *error)
{
    if (!source || !error || working < 65 || working > 63712) { errno = EINVAL; return NULL; }
    derivative_request_t request = {source, 1, modified, true, working, 0};
    numf_t *answer = numf_workspace_run(derivative_work, &request);
    if (answer) *error = request.error;
    return answer;
}

/* A shared eligibility rule keeps planning and acceptance consistent. It only chooses a trial;
 * every resulting value must still pass the independent analytic endpoint certificate below. */
static bool second_kind_tiny_region(unsigned long order, __int128 top, size_t precision)
{
    if (order > 1 || top >= 0) return false;
    __int128 logarithm = order ? bits((uint64_t)(4 - top)) : 0;
    return 2 * top + logarithm < -(__int128)precision - (order ? 8 : 0);
}

/* For0<x<=1, |J1|<2*x/3 and sum(|t_k|*(H_k+H_(k+1)))<x, giving
 * |Y1+2/(pi*x)|<x*(log(2/x)+2). Splitting K1's positive integral at t=x*x/4
 * gives0<1/x-K1<(x/2)*(1+log(2/x)). With binary top e, log(2/x)<2-e, so both
 * remainders have inexpensive power-of-two bounds without evaluating a logarithm.
 * At order zero, q=x*x/4<=1/4 and q*exp(q)<x*x/3 bound both the ordinary/modified
 * series difference from one and the harmonic tail. Their combined remainder is
 * below x*x*(|log(x/2)+gamma|+1)/2. If necessary, adding q*(1-L), with
 * L=log(x/2)+gamma and the Y normaliser2/pi, leaves a tail below
 * q*q*(|L|+2)/3. Work rounding accompanies these analytic radii; an ambiguous
 * enclosure declines to the complete defining series. */
static int second_kind_tiny_compute(const bessel_request_t *request, const numf_t *source,
                                    __int128 source_top, size_t working, numf_t **answer)
{
    unsigned long order = request->order;
    numf_t *one = NULL, *half = NULL, *logarithm = NULL, *value = NULL;
    numf_t *square = NULL, *correction = NULL;
    const numf_t *normaliser = NULL;
    int status = -1;
    __int128 tail;
    if (order) {
        if (request->modified) { one = integer(1, working + 32); normaliser = one; }
        else normaliser = numf_constant_borrow(NUMF_CONST_2_PI, working + 32);
        value = normaliser ? numf_binary(normaliser, source, NUMF_DIVIDE, working) : NULL;
        if (value && !request->modified) value = numf_scaled_take(value, 0, true);
        tail = source_top + bits((uint64_t)((request->modified ? 3 : 4) - source_top)) - request->modified;
    } else {
        half = numf_scaled(source, -1, false, working + 32);
        logarithm = half ? numf_elementary(NUMF_LOG, half, working + 32) : NULL;
        const numf_t *gamma = logarithm ? numf_constant_borrow(NUMF_CONST_EULER_MASCHERONI, working + 32) : NULL;
        if (!gamma || !numf_replace(&logarithm, numf_binary(logarithm, gamma, NUMF_ADD, working + 32))) goto finish;
        __int128 logarithm_top = numf_top(logarithm);
        tail = 2 * source_top + (logarithm_top > 1 ? logarithm_top : 1);
        if (request->modified) value = numf_scaled(logarithm, 0, true, working);
        else {
            normaliser = numf_constant_borrow(NUMF_CONST_2_PI, working + 32);
            value = normaliser ? numf_binary(normaliser, logarithm, NUMF_MULTIPLY, working) : NULL;
        }
    }
    if (value) {
        /* The strict tiny region keeps log(x/2)+gamma away from cancellation. Its correctly rounded
         * log and constants have32 extra bits; the final quotient/product contributes one work ulp.
         * Eight relative work units conservatively cover both capture and reconstruction. */
        __int128 error = numf_top(value) - working + 3;
        if (tail > error) error = tail;
        status = numf_round_absolute_persistent(value, error + 1, request->precision, answer);
        if (!status && !order && tail > numf_top(value) - working + 3) {
            /* For q<=1/4, the tails beyond k=1 satisfy sum(q^k/(k!)^2)<q^2/3 and
             * sum(H_k*q^k/(k!)^2)<2*q^2/3. Both signs therefore share this radius.
             * The correction has the opposite sign to L and is less than one quarter
             * of its magnitude here;32 work ulps also cover its rounded construction. */
            square = numf_binary(half, half, NUMF_MULTIPLY, working + 32);
            one = integer(1, working + 32);
            correction = one ? numf_binary(one, logarithm, NUMF_SUBTRACT, working + 32) : NULL;
            if (!square || !correction || !numf_replace(&correction,
                    numf_binary(correction, square, NUMF_MULTIPLY, working + 32))) { status = -1; goto finish; }
            if (!request->modified && !numf_replace(&correction,
                    numf_binary(correction, normaliser, NUMF_MULTIPLY, working + 32))) { status = -1; goto finish; }
            if (!numf_replace(&value, numf_binary(value, correction, NUMF_ADD, working))) { status = -1; goto finish; }
            __int128 logarithm_top = numf_top(logarithm);
            tail = 4 * source_top + (logarithm_top > 2 ? logarithm_top : 2) - 4;
            error = numf_top(value) - working + 5;
            if (tail > error) error = tail;
            status = numf_round_absolute_persistent(value, error + 1, request->precision, answer);
        }
    }
finish:
    numf_free(one); numf_free(half); numf_free(logarithm); numf_free(value);
    numf_free(square); numf_free(correction);
    return status;
}

typedef struct {
    const bessel_request_t *request;
    const numf_t *source;
    __int128 source_top;
    int status;
} tiny_request_t;

/* The quotient stays temporary while the certificate creates its single persistent returned owner. */
static void *second_kind_tiny_real(void *context)
{
    tiny_request_t *request = context;
    numf_t *answer = NULL;
    request->status = second_kind_tiny_compute(request->request, request->source, request->source_top,
                                              request->request->precision + 12, &answer);
    return request->status > 0 ? answer : NULL;
}

/* General original-source work owns classification; prepared dispatchers reuse only its computation. */
static int second_kind_tiny(const bessel_request_t *request, const numf_t *source,
                            size_t working, numf_t **answer)
{
    __int128 top = numf_top(source);
    return second_kind_tiny_region(request->order, top, request->precision) ?
           second_kind_tiny_compute(request, source, top, working, answer) : 0;
}

/* The shared combination is2*(log(x/2)+gamma)*sum(t_k)-sum((H_k+H_(n+k))*t_k)+back.
 * For Y use alternating t_k, a negative finite backward polynomial and division by pi.
 * For K use positive t_k and multiply the combination by(-1)^(n+1)/2.
 * With d=k*(n+k), propagate the weighted term as w'=(q*w+(n+2k)*t')/d.
 * Its two numerator contributions share a sign. One final quotient avoids dividing both
 * contributions separately, while its four rounded operations retain the following allowance.
 * This avoids repeatedly materialising a dense harmonic number and multiplying it by t'. After
 * removing the common alternating term sign, every coefficient path is non-negative and contains
 * fewer than8*(n+k+4) rounded factors. The sum of path magnitudes is the true weighted term,
 * so per-term relative error remains linear, even though its recurrence has two contributions.
 * Summing and reconstructing costs fewer than4096*(n+k+4)^2 peak rounding units at work>=65.
 * Once |q/d|<=1/8 and k>=4, both terms contract: the weighted coupling is
 * (n+2k)/d=1/k+1/(n+k)<=1/2. Later work retains work-loss+32 bits, where loss
 * is the smaller gap from the recorded peak to either preceding term. After division,
 * each new rounding error is below one peak unit; the two contracting error recurrences
 * and their accumulated sums contribute fewer than16*(n+k+4)^2 such units. This stays
 * inside the existing4096 allowance; neither the tail nor endpoint test is relaxed.
 * The tail uses a later term ratio below1/4 and harmonic growth below two.
 * The logarithm's magnitude explicitly scales the propagated sum error before endpoint rounding. */
static int second_kind_attempt(const bessel_request_t *request, size_t working,
                                 size_t *suggested, numf_t **result)
{
    numf_t *owned = NULL, *half = NULL, *square = NULL, *coefficient = NULL, *term = NULL, *sum = NULL;
    numf_t *harmonic = NULL, *weighted = NULL, *increment_value = NULL, *contribution = NULL, *one = NULL;
    numf_t *back = NULL, *back_sum = NULL, *logarithm = NULL, *answer = NULL;
    const numf_t *source = numr_float_operand(request->source, working + 32, &owned);
    int status = -1;
    if (!source) return -1;
    status = second_kind_tiny(request, source, working, result);
    if (status || working < 65) goto finish;
    status = -1;
    half = numf_scaled(source, -1, false, working + 32);
    square = half ? numf_binary(half, half, NUMF_MULTIPLY, working + 32) : NULL;
    if (square && !request->modified) square = numf_scaled_take(square, 0, true);
    coefficient = square ? leading_term(half, square, request->order, request->modified, working + 32) : NULL;
    term = coefficient ? numf_with_precision(coefficient, working) : NULL;
    sum = term ? numf_with_precision(term, working) : NULL;
    harmonic = integer(0, working + 32);
    if (!sum || !harmonic) goto finish;
    for (unsigned long j = 1; j <= request->order; ++j) {
        increment_value = numf_word_quotient(1, j, working + 32);
        if (!increment_value || !numf_replace(&harmonic,
                numf_binary(harmonic, increment_value, NUMF_ADD, working + 32))) goto finish;
        numf_free(increment_value); increment_value = NULL;
    }
    weighted = numf_binary(coefficient, harmonic, NUMF_MULTIPLY, working);
    contribution = weighted ? numf_with_precision(weighted, working) : NULL;
    one = contribution ? integer(1, working + 32) : NULL;
    if (!one) goto finish;
    __int128 peak = 1, square_top = numf_top(square);
    if (numf_top(coefficient) > peak) peak = numf_top(coefficient);
    if (numf_top(weighted) > peak) peak = numf_top(weighted);
    uint64_t k;
    for (k = 1; k <= 200000; ++k) {
        uint64_t denominator = k * (k + request->order);
        size_t term_precision = working;
        if (k >= 4 && (__int128)bits(denominator) - 1 >= square_top + 3) {
            __int128 top = numf_top(term), weighted_top = numf_top(contribution);
            if (weighted_top > top) top = weighted_top;
            __int128 loss = peak - top;
            if (loss > 32) {
                __int128 retained = (__int128)working - loss + 32;
                term_precision = retained < 65 ? 65 : (size_t)retained;
            }
        }
        if (!numf_replace(&term, product_quotient(term, square, denominator, 1, term_precision)) ||
            !numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, working))) goto finish;
        increment_value = numf_with_long(term, (long)(request->order + 2 * k), NUMF_MULTIPLY, term_precision);
        if (!increment_value || !numf_replace(&contribution,
                numf_binary(contribution, square, NUMF_MULTIPLY, term_precision)) ||
            !numf_replace(&contribution, numf_binary(contribution, increment_value, NUMF_ADD, term_precision)) ||
            !numf_replace(&contribution, product_quotient(contribution, one, denominator, 1, term_precision)) ||
            !numf_replace(&weighted,
                numf_binary(weighted, contribution, NUMF_ADD, working))) goto finish;
        numf_free(increment_value); increment_value = NULL;
        __int128 term_top = numf_top(contribution);
        if (term_top > peak) peak = term_top;
        if (numf_top(term) > peak) peak = numf_top(term);
        if (numf_top(sum) > peak) peak = numf_top(sum);
        if (numf_top(weighted) > peak) peak = numf_top(weighted);
        uint64_t next = (k + 1) * (k + 1 + request->order);
        if (k >= 4 && (__int128)bits(next) - 1 >= square_top + 3 &&
            term_top < peak - (__int128)working - 8) break;
    }
    if (k > 200000) { errno = ERANGE; goto finish; }
    back = numf_with_precision(coefficient, working);
    back_sum = integer(0, working);
    if (!back || !back_sum) goto finish;
    for (unsigned long r = 1; r <= request->order; ++r) {
        long multiplier = r == 1 ? (long)request->order : -(long)(r - 1) * (long)(request->order - r + 1);
        if (!numf_replace(&back, numf_with_long(back, multiplier, NUMF_MULTIPLY, working)) ||
            !numf_replace(&back, numf_binary(back, square, NUMF_DIVIDE, working)) ||
            !numf_replace(&back_sum, numf_binary(back_sum, back, NUMF_ADD, working))) goto finish;
        if (numf_top(back) > peak) peak = numf_top(back);
        if (numf_top(back_sum) > peak) peak = numf_top(back_sum);
    }
    logarithm = numf_elementary(NUMF_LOG, half, working);
    const numf_t *gamma = logarithm ? numf_constant_borrow(NUMF_CONST_EULER_MASCHERONI, working) : NULL;
    if (!gamma || !numf_replace(&logarithm, numf_binary(logarithm, gamma, NUMF_ADD, working))) goto finish;
    __int128 logarithm_top = numf_top(logarithm);
    answer = numf_binary(logarithm, sum, NUMF_MULTIPLY, working);
    if (answer) answer = numf_scaled_take(answer, 1, false);
    if (!answer) goto finish;
    if (numf_top(answer) > peak) peak = numf_top(answer);
    if (!numf_replace(&answer, numf_binary(answer, weighted, NUMF_SUBTRACT, working)) ||
        !numf_replace(&answer, numf_binary(answer, back_sum, NUMF_ADD, working))) goto finish;
    if (numf_top(answer) > peak) peak = numf_top(answer);
    if (request->modified) answer = numf_scaled_take(answer, -1, !(request->order & 1));
    else {
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
        if (!pi || !numf_replace(&answer, numf_binary(answer, pi, NUMF_DIVIDE, working))) goto finish;
    }
    if (!answer) goto finish;
    unsigned allowance = 12 + 2 * bits(k + request->order + 4);
    __int128 amplification = logarithm_top > 0 ? logarithm_top : 0;
    status = numf_round_absolute(answer, peak + amplification - working + allowance, request->precision, result);
    if (!status && numf_top(answer) != INT64_MIN && peak > numf_top(answer) &&
        peak - numf_top(answer) + amplification + allowance + 8 < 63808)
        *suggested = (size_t)(peak - numf_top(answer) + amplification) + allowance + 8;
finish:
    numf_free(owned); numf_free(half); numf_free(square); numf_free(coefficient); numf_free(term); numf_free(sum);
    numf_free(harmonic); numf_free(weighted); numf_free(increment_value); numf_free(contribution); numf_free(one);
    numf_free(back); numf_free(back_sum); numf_free(logarithm); numf_free(answer);
    return status;
}

/* Short dyadics turn each asymptotic coefficient into one exact word quotient on the shared grid.
 * Lower terms and interval widths propagate outwards; signed summation itself is exact. The omitted
 * upper term supplies the analytic remainder, and a conservative original-source/width allowance is
 * retained by the enclosing endpoint proof. No numerical owner is constructed inside this loop. */
static int asymptotic_grid(const bessel_request_t *request, const numf_view_t *source, size_t working,
                            numf_t *sums[2], numf_t **omitted, uint64_t *terms)
{
    size_t fractional = working + 32, count = (fractional + 127) / 64;
    uint64_t low[count], width[count], total[2][count], high[count], magnitude[count];
    uint64_t product[count + 6], shifted[count + 6], coefficient;
    memset(low, 0, sizeof(low)); memset(width, 0, sizeof(width));
    memset(total, 0, sizeof(total));
    low[fractional / 64] = UINT64_C(1) << (fractional % 64);
    memcpy(total[0], low, sizeof(low));
    grid_factor_t recurrence = {&coefficient, 1, count, -(__int128)source->scale - 3, product, shifted};
    bool negative = false;
    __int128 previous = 1;
    for (uint64_t k = 1; k <= 200000; ++k) {
        if (source->words[0] > UINT64_MAX / k) return 0;
        uint64_t divisor = source->words[0] * k;
        long signed_coefficient = 4 * (long)request->order * (long)request->order -
                                  (long)(2 * k - 1) * (long)(2 * k - 1);
        coefficient = signed_coefficient < 0 ? (uint64_t)-signed_coefficient : (uint64_t)signed_coefficient;
        negative ^= signed_coefficient < 0;
        if (!grid_step(low, &recurrence, divisor, false) || !grid_step(width, &recurrence, divisor, true)) return -1;
        increment(width, count);
        memcpy(high, low, sizeof(low));
        num_integer_accumulate_words(high, width, count, false);
        size_t length = span_length(high, count);
        __int128 top = length ? (__int128)(length - 1) * 64 + bits(high[length - 1]) - fractional : INT64_MIN;
        if (top < -(__int128)request->precision - 15) {
            numf_t *values[3] = {0};
            for (unsigned slot = 0; slot < 2; ++slot) {
                bool sign = signed_magnitude(magnitude, total[slot], count);
                values[slot] = numf_from_words(magnitude, count, -(int64_t)fractional, sign, working + 32);
            }
            values[2] = numf_from_words(high, count, -(int64_t)fractional, false, working + 32);
            if (!values[0] || !values[1] || !values[2]) { numf_clear(values, 3); return -1; }
            sums[0] = values[0]; sums[1] = values[1]; *omitted = values[2]; *terms = k;
            return 1;
        }
        if (k > request->order + 2 && top > previous) return 0;
        previous = top;
        unsigned slot = request->modified ? 0 : k & 1;
        bool subtract = negative ^ (!request->modified && (k & 2));
        num_integer_accumulate_words(total[slot], low, count, subtract);
        if (subtract) num_integer_accumulate_words(total[slot], width, count, true);
    }
    return 0;
}

/* Write K's integral as its leading factor times the Gamma-weighted mean of
 * (1+t/(2*z))^(n-1/2). After N>n-1/2 Taylor terms, the derivative's remaining
 * power is negative. For z=x>0 or z=-i*x, |1+theta*t/(2*z)|>=1; integration
 * therefore bounds the normalised remainder by the first omitted |A_N/x^N|,
 * A_N/A_(N-1)=(4*n*n-(2*N-1)^2)/(8*N). Analytic continuation to -i*x gives
 * Y's even/odd Hankel sums. For1<=N<n, a=n-1/2-N>0 and the same derivative is
 * bounded by exp(a*t/(2*x)). The extra integral factor is
 * (1-a/(2*x))^(-n-N-1/2). Our selection requires n*n<2*x: its logarithm is
 * below2, hence the remainder is below eight times the first omitted term
 * even before N reaches n. No convergence claim is made after the smallest term.
 * Each term accumulates fewer than4*k relative rounding units; summing those
 * contributions costs fewer than16*(k+2)^2 peak units. The conservative
 * 256*(k+2)^3 allowance also covers coefficient capture and reconstruction.
 * Circular work captures an extra32 bits; bounded pi reduction and its fixed-grid
 * series contribute fewer than2^(24+2*bit_length(work)) such working ulps for x<=1000.
 * The combined radius is checked against both exact final rounding endpoints. */
static int second_kind_asymptotic(const bessel_request_t *request, size_t working, numf_t **result)
{
    numf_t *owned = NULL, *one = NULL, *reciprocal = NULL, *term = NULL, *sum[2] = {0};
    numf_t *sine = NULL, *cosine = NULL, *factors[2] = {0}, *root = NULL, *scale = NULL;
    numf_t *part = NULL, *answer = NULL, *exponential = NULL;
    const numf_t *pi = NULL;
    const numf_t *source = numr_float_operand(request->source, working + 32, &owned);
    int status = -1;
    if (!source) return -1;
    numf_view_t source_view;
    if (!numf_borrow(source, &source_view)) goto finish;
    bool short_source = source_view.count == 1, grid = false;
    uint64_t k = 0;
    __int128 peak = 1;
    one = integer(1, working + 32);
    if (!one) goto finish;
    if (short_source) {
        int captured = asymptotic_grid(request, &source_view, working, sum, &term, &k);
        if (captured <= 0) { status = captured; goto finish; }
        grid = true;
        for (unsigned slot = 0; slot < 2; ++slot) if (numf_top(sum[slot]) > peak) peak = numf_top(sum[slot]);
        goto series_complete;
    }
    reciprocal = one ? short_source ? numf_scaled(one, -source_view.scale - 3, false, working + 32) :
                                      numf_binary(one, source, NUMF_DIVIDE, working + 32) : NULL;
    if (reciprocal && !short_source) reciprocal = numf_scaled_take(reciprocal, -3, false);
    term = integer(1, working);
    sum[0] = integer(1, working); sum[1] = integer(0, working);
    if (!reciprocal || !term || !sum[0] || !sum[1]) goto finish;
    __int128 previous = numf_top(term);
    for (k = 1; k <= 200000; ++k) {
        long coefficient = 4 * (long)request->order * (long)request->order - (long)(2 * k - 1) * (long)(2 * k - 1);
        if (short_source && source_view.words[0] > UINT64_MAX / k) { status = 0; goto finish; }
        uint64_t divisor = short_source ? source_view.words[0] * k : k;
        if (!numf_replace(&term, product_quotient(term, reciprocal, divisor, coefficient, working))) goto finish;
        __int128 top = numf_top(term);
        if (top < -(__int128)request->precision - 15) break;
        if (k > request->order + 2 && top > previous) { status = 0; goto finish; }
        previous = top;
        unsigned slot = request->modified ? 0 : k & 1;
        numf_operation_t operation = !request->modified && (k & 2) ? NUMF_SUBTRACT : NUMF_ADD;
        if (!numf_replace(sum + slot, numf_binary(sum[slot], term, operation, working))) goto finish;
        if (numf_top(sum[slot]) > peak) peak = numf_top(sum[slot]);
    }
    if (k > 200000) { status = 0; goto finish; }
series_complete:
    pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
    if (!pi) goto finish;
    if (request->modified) {
        root = numf_binary(pi, source, NUMF_DIVIDE, working + 32);
        if (root) root = numf_scaled_take(root, -1, false);
        if (!root || !numf_replace(&root, numf_sqrt(root, working + 32))) goto finish;
        part = numf_scaled(source, 0, true, working + 32);
        exponential = part ? numf_elementary(NUMF_EXP, part, working + 32) : NULL;
        scale = exponential ? numf_binary(root, exponential, NUMF_MULTIPLY, working + 32) : NULL;
        answer = scale ? numf_binary(scale, sum[0], NUMF_MULTIPLY, working) : NULL;
    } else {
        if (!numf_sincos_work(source, working + 32, &sine, &cosine)) goto finish;
        factors[0] = numf_binary(sine, cosine, NUMF_SUBTRACT, working + 32);
        factors[1] = numf_binary(sine, cosine, NUMF_ADD, working + 32);
        if (!factors[0] || !factors[1]) goto finish;
        unsigned quadrant = request->order & 3;
        if (quadrant & 1) {
            numf_t *swap = factors[0]; factors[0] = factors[1]; factors[1] = swap;
        }
        if (quadrant == 1 || quadrant == 2) factors[0] = numf_scaled_take(factors[0], 0, true);
        if (quadrant >= 2) factors[1] = numf_scaled_take(factors[1], 0, true);
        root = numf_binary(pi, source, NUMF_MULTIPLY, working + 32);
        if (!root || !numf_replace(&root, numf_sqrt(root, working + 32))) goto finish;
        scale = numf_binary(one, root, NUMF_DIVIDE, working + 32);
        part = numf_binary(factors[0], sum[0], NUMF_MULTIPLY, working);
        answer = numf_binary(factors[1], sum[1], NUMF_MULTIPLY, working);
        if (!scale || !part || !answer || !numf_replace(&answer, numf_binary(part, answer, NUMF_ADD, working)) ||
            !numf_replace(&answer, numf_binary(scale, answer, NUMF_MULTIPLY, working))) goto finish;
    }
    if (answer) {
        __int128 tail = numf_top(scale) + numf_top(term) + 6;
        __int128 accumulation = (__int128)8 + 3 * bits(k + 2) - (grid ? 32 : 0);
        if (accumulation < 8) accumulation = 8;
        __int128 rounding = numf_top(scale) + peak - working + accumulation;
        if (!request->modified) {
            __int128 circular = numf_top(scale) + peak - working - 32 + 26 + 2 * bits(working);
            if (circular > rounding) rounding = circular;
        }
        __int128 radius = (tail > rounding ? tail : rounding) + 1;
        status = numf_round_absolute(answer, radius, request->precision, result);
    }
finish:
    numf_free(owned); numf_free(one); numf_free(reciprocal); numf_free(term); numf_clear(sum, 2);
    numf_free(sine); numf_free(cosine); numf_clear(factors, 2); numf_free(root); numf_free(scale);
    numf_free(part); numf_free(answer); numf_free(exponential);
    return status;
}

static void *second_kind_real(void *context)
{
    const bessel_request_t *request = context;
    size_t extra = request->order <= 2 ? 32 : 32 + bits(request->order + 1);
    if (request->precision >= 512) extra += 2 * bits(request->precision + 1) - 12;
    if (request->precision + extra < 65) extra = 65 - request->precision;
    if (request->order <= 1) {
        long exponent = num_get_exponent2(numr_borrow_number(request->source));
        if (second_kind_tiny_region(request->order, (__int128)exponent + 1, request->precision))
            extra = 12;
    }
    double magnitude = num_to_double(numr_borrow_number(request->source));
    if (isfinite(magnitude) && magnitude > (double)request->precision / 2 + 3 &&
        (double)request->order * request->order < 2 * magnitude) {
        size_t initial = request->precision < 33 ? 65 - request->precision : 32;
        for (size_t guard = initial; guard <= 256 && request->precision + guard <= 63808; guard *= 2) {
            numf_t *answer = NULL;
            int status = second_kind_asymptotic(request, request->precision + guard, &answer);
            if (status < 0) return NULL;
            if (status) {
                if (!numf_escape(&answer)) { numf_free(answer); return NULL; }
                return answer;
            }
        }
    }
    if (isfinite(magnitude) && magnitude > 4) extra += (size_t)ceil((request->modified ? 3 : 2) * (magnitude - 4));
    for (;;) {
        if (request->precision > 63808 || extra > 63808 - request->precision) { errno = EOVERFLOW; return NULL; }
        numf_t *answer = NULL;
        size_t suggested = 0;
        int status = second_kind_attempt(request, request->precision + extra, &suggested, &answer);
        if (status < 0) return NULL;
        if (status) {
            if (!numf_escape(&answer)) { numf_free(answer); return NULL; }
            return answer;
        }
        extra *= 2;
        if (suggested > extra) extra = suggested;
    }
}

/* Prepared positive ordinary inputs need neither Numr conversion nor repeated public classification. */
int numf_bessel_second_tiny_one(const numf_t *source, bool modified, size_t precision, numf_t **result)
{
    __int128 top = numf_top(source);
    if (!second_kind_tiny_region(1, top, precision)) return 0;
    bessel_request_t request = {.order = 1, .precision = precision, .modified = modified};
    tiny_request_t tiny = {&request, source, top, 0};
    numf_t *answer = numf_workspace_run(second_kind_tiny_real, &tiny);
    if (tiny.status > 0) *result = answer;
    return tiny.status;
}

/* Enclose a positive-real integer-order Y or K value without removable connection-formula poles. */
numf_t *numf_bessel_second_integer(const numr_t *source, unsigned long order, bool modified, size_t precision)
{
    if (!source || numr_kind(source) == NUMR_INVALID || numr_is_zero(source) || numr_signbit(source) ||
        order > 1000 || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    bessel_request_t request = {source, order, precision, modified, false, false};
    /* A tiny reciprocal keeps only its final rounded owner on the heap. An ambiguous certificate
     * retains the complete method; the same temporary-region policy applies inside nested work. */
    const numf_t *ordinary = order == 1 && precision <= 63796 ? numr_ordinary_float_borrow(source) : NULL;
    if (ordinary) {
        numf_t *answer = NULL;
        int status = numf_bessel_second_tiny_one(ordinary, modified, precision, &answer);
        if (status) return answer;
    }
    return numf_workspace_run(second_kind_real, &request);
}

typedef struct {
    const numr_t *source;
    long mu;
    long nu;
    size_t precision;
    const numr_t *parameters;
    const numr_t *offsets;
    size_t conditioning;
    bool general;
    bool regenerate;
    bool integral_power;
    bool short_rectangle;
    bool equal_offsets;
    bool unit_power;
    bool half_order;
    unsigned algorithm;
} lommel_real_request_t;

typedef struct {
    const lommel_real_request_t *request;
    const numf_t *source;
    const numf_t *square;
    numf_t *offsets[3];
    numf_t *power;
    numf_t *final_answer;
    numf_view_t offset_views[2];
    size_t working;
    __int128 power_relative_error;
    __int128 denominator_top;
    bool positive_factors;
    bool ambiguous;
    bool complete;
    int final_status;
} lommel_term_state_t;

typedef struct {
    numf_t *(*leading)(lommel_term_state_t *state);
    numf_t *(*step)(lommel_term_state_t *state, const numf_t *term, const numf_t *square, uint64_t index);
    bool (*tail)(const lommel_term_state_t *state, uint64_t index, __int128 square_top);
} lommel_term_ops_t;

static numf_t *lommel_integer_leading(lommel_term_state_t *state);
static numf_t *lommel_integer_step(lommel_term_state_t *state, const numf_t *term, const numf_t *square, uint64_t index);
static bool lommel_integer_tail(const lommel_term_state_t *state, uint64_t index, __int128 square_top);
static numf_t *lommel_general_leading(lommel_term_state_t *state);
static numf_t *lommel_general_step(lommel_term_state_t *state, const numf_t *term, const numf_t *square, uint64_t index);
static bool lommel_general_tail(const lommel_term_state_t *state, uint64_t index, __int128 square_top);
static numf_t *lommel_positive_step(lommel_term_state_t *state, const numf_t *term,
                                    const numf_t *square, uint64_t index);
static int lommel_short_series(lommel_term_state_t *state, const numf_t *square,
                                numf_t **result);

static const lommel_term_ops_t lommel_terms[] = {
    [0] = {lommel_integer_leading, lommel_integer_step, lommel_integer_tail},
    [1] = {lommel_general_leading, lommel_general_step, lommel_general_tail},
    [2] = {lommel_general_leading, lommel_positive_step, lommel_general_tail},
};

/* Small dyadic exponents need at most four square-root reductions and31 power factors. Two
 * Newton corrections per root bound the normal qfloat work below2^-90 relative error; input
 * capture has its separate wider allowance. No rounded exponent is treated as an exact identity. */
static int lommel_dyadic_power(lommel_term_state_t *state, numf_t **result)
{
    if (!state->request->short_rectangle || state->request->precision > 53 ||
        state->working > state->request->precision + 64 ||
        fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 0;
    numf_view_t exponent;
    if (!numf_borrow(state->offsets[0], &exponent)) return -1;
    if (exponent.negative || exponent.count != 1 || exponent.words[0] > 31 ||
        exponent.scale >= 0 || exponent.scale < -4) return 0;
    qfloat_t source = numf_to_qfloat(state->source);
    if (!(source.hi >= 0x1p-32 && source.hi <= 1)) return 0;
    for (int64_t i = 0; i < -exponent.scale; ++i) {
        qfloat_t root = {sqrt(source.hi), 0};
        for (unsigned iteration = 0; iteration < 2; ++iteration)
            root = qf_mul(qf_add(root, qf_div(source, root)), QF_HALF);
        source = root;
    }
    qfloat_t power = QF_ONE;
    uint64_t remaining = exponent.words[0];
    while (remaining) {
        if (remaining & 1) power = qf_mul(power, source);
        remaining >>= 1;
        if (remaining) source = qf_mul(source, source);
    }
    numf_t *value = numf_from_qfloat(power, 106);
    if (!value) return -1;
    __int128 capture = -(__int128)state->working - 12;
    state->power_relative_error = capture > -89 ? capture : -89;
    *result = value;
    return 1;
}

/* Existing fixed-grid work supplies independent log/exp radii, avoiding a nested final-rounding
 * decision for a prefactor whose error is propagated separately by the complete cylinder result. */
static int lommel_short_power(lommel_term_state_t *state, numf_t **result)
{
    if (!state->request->short_rectangle || state->request->precision > 53 ||
        state->working > state->request->precision + 64 ||
        fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 0;
    numf_t *logarithm = NULL, *product = NULL, *power = NULL;
    __int128 logarithm_error = 0;
    int status = numf_log_wide_value_work(state->source, &logarithm, &logarithm_error);
    if (status <= 0) return status;
    product = numf_binary(state->offsets[0], logarithm, NUMF_MULTIPLY, 192);
    if (!product) { status = -1; goto finish; }
    __int128 exponent_top = numf_top(state->offsets[0]), logarithm_top = numf_top(logarithm);
    __int128 error = logarithm_error + exponent_top + 3;
    __int128 capture = (logarithm_top > 0 ? logarithm_top : 0) + 10 - state->working - 28;
    if (capture > error) error = capture;
    capture = exponent_top - state->working - 28;
    if (capture > error) error = capture;
    __int128 rounding = numf_top(product) - 192 + 2;
    if (rounding > error) error = rounding;
    if (error >= -3) { status = 0; goto finish; }
    uint64_t digits[2];
    int64_t scale;
    status = numf_exponential_pair_value_work(product, false, digits, &scale);
    if (status <= 0) goto finish;
    power = numf_from_words(digits, 2, scale, false, 128);
    if (!power) { status = -1; goto finish; }
    state->power_relative_error = error + 3 > -119 ? error + 3 : -119;
    *result = power;
finish:
    numf_free(logarithm); numf_free(product);
    return status;
}

/* Both coefficient families share the same leading power; integer exponents avoid logarithmic phases. */
static numf_t *lommel_leading_power(lommel_term_state_t *state)
{
    const lommel_real_request_t *request = state->request;
    size_t working = state->working;
    if (request->unit_power) {
        state->power_relative_error = INT64_MIN;
        return integer(1, working);
    }
    if (!request->general || request->integral_power) {
        long exponent = request->mu + 1;
        unsigned long magnitude = exponent < 0 ? 0ul - (unsigned long)exponent : (unsigned long)exponent;
        state->power_relative_error = -(__int128)working - 32 + bits(magnitude + 1) + 4;
        numf_t *power = integer_power(state->source, magnitude, working + 32);
        if (power && exponent < 0) {
            numf_t *one = integer(1, working + 32);
            bool ok = one && numf_replace(&power, numf_binary(one, power, NUMF_DIVIDE, working + 32));
            numf_free(one);
            if (!ok) { numf_free(power); return NULL; }
        }
        return power;
    }
    size_t budget = working - request->conditioning - 16;
    if (budget < request->precision + 16) budget = request->precision + 16;
    size_t evaluation = budget + 16;
    state->power_relative_error = -(__int128)budget + 4;
    numf_view_t source;
    if (!numf_borrow(state->source, &source)) return NULL;
    if (source.count == 1 && source.words[0] == 1 && !source.scale)
        return integer(1, budget);
    numf_t *short_power = NULL;
    int short_status = lommel_dyadic_power(state, &short_power);
    if (short_status) return short_power;
    short_status = lommel_short_power(state, &short_power);
    if (short_status) return short_power;
    numf_t *logarithm = numf_elementary(NUMF_LOG, state->source, evaluation);
    numf_t *product = logarithm ? numf_binary(state->offsets[0], logarithm, NUMF_MULTIPLY, evaluation) : NULL;
    if (logarithm && numf_top(logarithm) != INT64_MIN) {
        __int128 error = numf_top(logarithm) + numf_top(state->offsets[0]) - evaluation + 5;
        __int128 capture = numf_top(logarithm) - working - 18;
        if (capture > error) error = capture;
        if (error >= -2) state->ambiguous = true;
        if (error + 2 > state->power_relative_error) state->power_relative_error = error + 2;
    }
    numf_t *power = product && !state->ambiguous ? numf_elementary(NUMF_EXP, product, budget) : NULL;
    numf_free(logarithm); numf_free(product);
    return power;
}

static numf_t *lommel_integer_leading(lommel_term_state_t *state)
{
    long exponent = state->request->mu + 1, order = state->request->nu;
    numf_t *power = lommel_leading_power(state);
    numf_t *term = power ? numf_with_long(power, exponent * exponent - order * order,
                                         NUMF_DIVIDE, state->working) : NULL;
    numf_free(power);
    return term;
}

static numf_t *lommel_integer_step(lommel_term_state_t *state, const numf_t *term,
                                   const numf_t *square, uint64_t index)
{
    int64_t shifted = state->request->mu + 1 + 2 * (int64_t)index, order = state->request->nu;
    int64_t denominator = shifted * shifted - order * order;
    uint64_t magnitude = denominator < 0 ? 0 - (uint64_t)denominator : (uint64_t)denominator;
    if (!magnitude) { errno = EDOM; return NULL; }
    return product_quotient(term, square, magnitude, denominator < 0 ? -1 : 1, state->working);
}

static bool lommel_integer_tail(const lommel_term_state_t *state, uint64_t index, __int128 square_top)
{
    int64_t next = state->request->mu + 3 + 2 * (int64_t)index;
    int64_t order = state->request->nu < 0 ? -state->request->nu : state->request->nu;
    uint64_t divisor = (uint64_t)(next * next - order * order);
    return next > order && (__int128)bits(divisor) - 1 >= square_top + 3;
}

/* s_(1/2,1/2)(x)=2*sin(x/2)^2/sqrt(x). The sine form avoids subtracting nearly equal
 * constants. Original capture contributes an absolute sine error, including near its zeros;
 * root, product and quotient errors are enclosed independently before final endpoint rounding. */
static int lommel_half_order(lommel_term_state_t *state, numf_t **result)
{
    size_t evaluation = state->working + 32;
    numf_t *half = numf_scaled(state->source, -1, false, evaluation);
    numf_t *sine = half ? numf_elementary(NUMF_SIN, half, evaluation) : NULL;
    numf_t *root = sine ? numf_sqrt(state->source, evaluation) : NULL;
    numf_t *answer = root ? numf_binary(sine, sine, NUMF_MULTIPLY, evaluation) : NULL;
    int status = -1;
    if (!answer || !numf_replace(&answer, numf_binary(answer, root, NUMF_DIVIDE, state->working))) goto finish;
    answer = numf_scaled_take(answer, 1, false);
    __int128 source_top = numf_top(state->source), sine_top = numf_top(sine), root_top = numf_top(root);
    __int128 sine_error = (source_top > sine_top ? source_top : sine_top) - evaluation + 4;
    __int128 error = sine_top + sine_error + 3;
    if (2 * sine_error + 2 > error) error = 2 * sine_error + 2;
    error += 2 - root_top;
    __int128 rounding = numf_top(answer) - state->working + 4;
    if (rounding > error) error = rounding;
    status = numf_round_absolute_persistent(answer, error + 1, state->request->precision, result);
finish:
    numf_free(half); numf_free(sine); numf_free(root); numf_free(answer);
    return status;
}

/* Exact offsets enter directly; named parameters regenerate before their sums are formed. */
static numf_t *lommel_general_leading(lommel_term_state_t *state)
{
    const lommel_real_request_t *request = state->request;
    size_t budget = state->working + 32;
    if (request->half_order) {
        state->complete = true;
        state->final_status = lommel_half_order(state, &state->final_answer);
        return NULL;
    }
    if (request->regenerate) {
        numf_t *mu = numr_float_copy(request->parameters, budget);
        numf_t *nu = mu ? numr_float_copy(request->parameters + 1, budget) : NULL;
        state->offsets[0] = nu ? numf_with_long(mu, 1, NUMF_ADD, budget) : NULL;
        state->offsets[1] = state->offsets[0] ? numf_binary(state->offsets[0], nu, NUMF_SUBTRACT, budget) : NULL;
        state->offsets[2] = state->offsets[0] ? numf_binary(state->offsets[0], nu, NUMF_ADD, budget) : NULL;
        numf_free(mu); numf_free(nu);
    } else {
        for (unsigned i = 0; i < 3; ++i) state->offsets[i] = numr_float_copy(request->offsets + i, budget);
    }
    if (!state->offsets[0] || !state->offsets[1] || !state->offsets[2]) return NULL;
    if (request->algorithm == 2) {
        if (!numf_borrow(state->offsets[1], state->offset_views)) return NULL;
        if (request->equal_offsets) state->offset_views[1] = state->offset_views[0];
        else if (!numf_borrow(state->offsets[2], state->offset_views + 1)) return NULL;
    }
    state->power = lommel_leading_power(state);
    if (!state->power) return NULL;
    if (request->short_rectangle) {
        int status = lommel_short_series(state, state->square, &state->final_answer);
        if (status < 0 || status == 1) {
            state->complete = true;
            state->final_status = status;
            return NULL;
        }
    }
    numf_t *denominator = numf_binary(state->offsets[1], state->offsets[2], NUMF_MULTIPLY,
                                     request->short_rectangle ? state->working : budget);
    if (denominator && numf_top(denominator) == INT64_MIN) state->ambiguous = true;
    numf_t *one = denominator && !state->ambiguous ? integer(1, budget) : NULL;
    numf_t *term = one ? numf_binary(one, denominator, NUMF_DIVIDE, state->working) : NULL;
    numf_free(denominator); numf_free(one);
    return term;
}

/* Adding the bounded index to an already captured positive dyadic is exact word work.
 * The caller supplies one extra word; parameter magnitudes and index limits prove that it suffices. */
static bool shifted_positive_view(const numf_view_t *source, uint64_t integer,
                                   uint64_t *words, size_t capacity, numf_view_t *result)
{
    if (!source->count || source->negative || capacity <= source->count) { errno = EINVAL; return false; }
    memset(words, 0, capacity * sizeof(*words));
    *result = *source;
    result->words = words;
    result->qfloat = false;
    if (source->scale >= 0) {
        if (source->count != 1 || source->scale > 10) { errno = EOVERFLOW; return false; }
        uint64_t value = (source->words[0] << source->scale) + integer;
        unsigned shift = (unsigned)__builtin_ctzll(value);
        words[0] = value >> shift;
        result->count = 1;
        result->scale = shift;
        return true;
    }
    memcpy(words, source->words, source->count * sizeof(*words));
    uint64_t shift = 0 - (uint64_t)source->scale;
    size_t index = (size_t)(shift / 64);
    if (index >= capacity) { errno = EOVERFLOW; return false; }
    unsigned __int128 addition = (unsigned __int128)integer << (shift % 64);
    unsigned __int128 total = (unsigned __int128)words[index] + (uint64_t)addition;
    words[index] = (uint64_t)total;
    uint64_t carry = (uint64_t)(addition >> 64) + (uint64_t)(total >> 64);
    for (++index; carry && index < capacity; ++index) {
        total = (unsigned __int128)words[index] + carry;
        words[index] = (uint64_t)total;
        carry = (uint64_t)(total >> 64);
    }
    if (carry) { errno = EOVERFLOW; return false; }
    result->count = capacity;
    while (result->count && !words[result->count - 1]) --result->count;
    return true;
}

static numf_t *lommel_positive_step(lommel_term_state_t *state, const numf_t *term,
                                    const numf_t *square, uint64_t index)
{
    const numf_view_t *original = state->offset_views;
    numf_view_t left, right;
    size_t count = (original[0].count > original[1].count ? original[0].count : original[1].count) + 1;
    uint64_t first[count], second[count];
    if (!shifted_positive_view(original, 2 * index, first, count, &left)) return NULL;
    if (!state->request->equal_offsets &&
        !shifted_positive_view(original + 1, 2 * index, second, count, &right)) return NULL;
    const numf_view_t *other = state->request->equal_offsets ? &left : &right;
    uint64_t product[left.count + other->count];
    size_t length = num_integer_product_span(product, left.words, left.count, other->words, other->count);
    if (length == SIZE_MAX) return NULL;
    __int128 scale = (__int128)left.scale + other->scale;
    if (scale < INT64_MIN || scale > INT64_MAX) { errno = EOVERFLOW; return NULL; }
    numf_view_t divisor = {.words = product, .count = length, .scale = (int64_t)scale};
    state->denominator_top = scale + 64 * (__int128)(length - 1) + bits(product[length - 1]);
    state->positive_factors = true;
    return product_quotient_view(term, square, &divisor, 1, state->working);
}

static numf_t *lommel_general_step(lommel_term_state_t *state, const numf_t *term,
                                   const numf_t *square, uint64_t index)
{
    size_t budget = state->working + 32;
    numf_t *a = numf_with_long(state->offsets[1], (long)(2 * index), NUMF_ADD, budget);
    numf_t *b = state->request->equal_offsets ? a :
        a ? numf_with_long(state->offsets[2], (long)(2 * index), NUMF_ADD, budget) : NULL;
    numf_t *denominator = b ? numf_binary(a, b, NUMF_MULTIPLY, budget) : NULL;
    if (denominator) {
        state->denominator_top = numf_top(denominator);
        state->ambiguous = state->denominator_top == INT64_MIN;
        numf_view_t left, right;
        state->positive_factors = numf_borrow(a, &left) && numf_borrow(b, &right) &&
                                  left.count && right.count && !left.negative && !right.negative;
    }
    numf_view_t divisor;
    numf_t *next = denominator && !state->ambiguous && numf_borrow(denominator, &divisor) ?
        product_quotient_view(term, square, &divisor, 1, state->working) : NULL;
    if (b != a) numf_free(b);
    numf_free(a); numf_free(denominator);
    return next;
}

/* Captured positive factors stay within half their true values. They grow with k; allowing
 * another binary unit for square capture leaves a strict decreasing ratio below1/8. */
static bool lommel_general_tail(const lommel_term_state_t *state, uint64_t index, __int128 square_top)
{
    return index >= 2 && state->positive_factors && state->denominator_top - 2 >= square_top + 4;
}

/* In the positive parameter rectangle with0<x<=1, successive magnitudes decrease and the
 * normalised sum exceeds1/2. At most64 qfloat steps cost less than2^-80 relative error, including
 * parameter conversion and geometric truncation. Shorter source captures retain an additional
 * conservative16-bit allowance. The independently bounded leading power limits final accuracy. */
static int lommel_short_series(lommel_term_state_t *state, const numf_t *square,
                                numf_t **result)
{
    if (state->request->precision > 53 || state->working > state->request->precision + 64 ||
        fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 2;
    qfloat_t a = numf_to_qfloat(state->offsets[1]), b = numf_to_qfloat(state->offsets[2]);
    qfloat_t factor = numf_to_qfloat(square), power = numf_to_qfloat(state->power);
    if (!(a.hi >= .25 && b.hi >= .25 && factor.hi >= -1 && factor.hi <= -0x1p-64 &&
          power.hi >= 0x1p-300 && power.hi <= 0x1p300)) return 2;
    bool exact_divisors = !a.lo && !b.lo && a.hi <= 1024 && b.hi <= 1024 &&
        a.hi * 32768 == floor(a.hi * 32768) && b.hi * 32768 == floor(b.hi * 32768);
    qfloat_t initial = exact_divisors ? (qfloat_t){a.hi * b.hi, 0} : qf_mul(a, b);
    qfloat_t term = qf_div(QF_ONE, initial), sum = term;
    unsigned index;
    for (index = 1; index <= 64; ++index) {
        qfloat_t shift = {2 * index, 0};
        /* Grid numerators below2^26 have products below2^52, so these binary64 divisors are exact. */
        qfloat_t denominator = exact_divisors ? (qfloat_t){(a.hi + shift.hi) * (b.hi + shift.hi), 0} :
                                               qf_mul(qf_add(a, shift), qf_add(b, shift));
        term = qf_div(qf_mul(term, factor), denominator);
        sum = qf_add(sum, term);
        if (index >= 2 && fabs(term.hi) < fabs(sum.hi) * 0x1p-96) break;
    }
    if (index > 64 || !isfinite(sum.hi)) return 2;
    qfloat_t value = qf_mul(sum, power);
    unsigned accuracy = state->working + 16 < 80 ? (unsigned)state->working + 16 : 80;
    __int128 power_accuracy = -state->power_relative_error - 4;
    if (power_accuracy < 2) return 0;
    if (power_accuracy < accuracy) accuracy = (unsigned)power_accuracy;
    return numf_round_qfloat_interval(value, accuracy, state->request->precision, result);
}

/* With integer parameters, every coefficient divisor is exact. The shared fused term operation
 * rounds once after its product and division. Capturing x and its square32 bits wider bounds their
 * propagated relative errors; repeated powering and k recurrence steps have linear path length.
 * Summation and path errors fit4096*(k+abs(mu+1)+8)^2 peak work units. Once the exact next divisor
 * exceeds8*abs(x*x), all later ratios decrease and the current term also bounds the omitted tail. */
static int lommel_real_attempt(const lommel_real_request_t *request, size_t working, numf_t **result)
{
    numf_t *owned = NULL, *square = NULL, *term = NULL, *sum = NULL;
    const numf_t *source = numr_float_operand(request->source, working + 32, &owned);
    long exponent = request->mu + 1;
    unsigned long magnitude = exponent < 0 ? 0ul - (unsigned long)exponent : (unsigned long)exponent;
    const lommel_term_ops_t *ops = lommel_terms + request->algorithm;
    lommel_term_state_t state = {.request = request, .source = source, .working = working};
    int status = -1;
    if (!source) goto finish;
    square = numf_binary(source, source, NUMF_MULTIPLY, working + 32);
    if (square) square = numf_scaled_take(square, 0, true);
    state.square = square;
    term = square ? ops->leading(&state) : NULL;
    if (state.complete) {
        status = state.final_status;
        if (status > 0) *result = state.final_answer;
        goto finish;
    }
    sum = term ? numf_with_precision(term, working) : NULL;
    if (!sum) goto finish;
    __int128 peak = numf_top(term), square_top = numf_top(square);
    bool decreasing = request->short_rectangle && square_top <= 1;
    uint64_t k;
    for (k = 1; k <= 200000; ++k) {
        if (!numf_replace(&term, ops->step(&state, term, square, k)) ||
            !numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, working))) goto finish;
        __int128 term_top = numf_top(term);
        if (!decreasing) {
            __int128 sum_top = numf_top(sum);
            if (term_top > peak) peak = term_top;
            if (sum_top > peak) peak = sum_top;
        }
        unsigned tail_allowance = decreasing ? 4 + bits(k + 8) : 0;
        __int128 threshold = peak - working + (decreasing ? (__int128)tail_allowance - 4 : -8);
        if (term_top < threshold && ops->tail(&state, k, square_top)) break;
    }
    if (k > 200000) { errno = ERANGE; goto finish; }
    /* In this rectangle, term ratios stay below1/3 and the alternating sum exceeds half its
     * leading term. Weighted term errors have a bounded geometric sum; N additions contribute
     * only N peak ulps.16*(N+8) covers capture, division and summation before the tail allowance. */
    unsigned allowance = decreasing ? 4 + bits(k + 8) : 12 + 2 * bits(k + magnitude + 8);
    __int128 error = peak - working + allowance + request->conditioning;
    if (request->general && request->unit_power) error += 1;
    else if (request->general) {
        error += numf_top(state.power);
        if (!numf_replace(&sum, numf_binary(sum, state.power, NUMF_MULTIPLY, working))) goto finish;
        __int128 power_error = numf_top(sum) + state.power_relative_error + 2;
        if (power_error > error) error = power_error;
        __int128 rounding = numf_top(sum) - working + 2;
        if (rounding > error) error = rounding;
        error += 3;
    }
    status = numf_round_absolute_persistent(sum, error, request->precision, result);
finish:
    numf_free(owned); numf_free(square); numf_free(term); numf_free(sum); numf_clear(state.offsets, 3);
    numf_free(state.power);
    if (status < 0 && state.ambiguous) status = 0;
    return status;
}

static void *lommel_real_evaluate(void *context)
{
    const lommel_real_request_t *request = context;
    if (request->precision > 63768) { errno = EOVERFLOW; return NULL; }
    number_t source = numr_borrow_number(request->source);
    double magnitude = fabs(num_to_double(source));
    size_t guard = request->short_rectangle ? 24 : 32;
    if (request->short_rectangle && request->unit_power) {
        guard = 8 + bits(request->precision + 16);
        if (guard < 16) guard = 16;
    }
    size_t extra = guard +
        (magnitude > 4 && !request->half_order ? (size_t)(2 * (magnitude - 4)) : 0) + request->conditioning;
    for (;;) {
        if (extra > 63768 - request->precision) { errno = EOVERFLOW; return NULL; }
        numf_t *answer = NULL;
        int status = lommel_real_attempt(request, request->precision + extra, &answer);
        if (status > 0) return answer;
        if (status < 0) return NULL;
        extra *= 2;
    }
}

/* Integer Lommel parameters share signed powers and fused cylinder terms without public-call refinement. */
numf_t *numf_lommel_integer(const numr_t *source, long mu, long nu, size_t precision)
{
    long exponent = mu + 1, order = nu < 0 ? -nu : nu;
    if (exponent - order <= 0 && !((exponent - order) % 2)) { errno = EDOM; return NULL; }
    if (numr_is_zero(source)) {
        if (exponent > 0) return integer(0, precision);
        if (exponent < 0) { errno = EDOM; return NULL; }
        numf_t *answer = numf_word_quotient(1, (uint64_t)(nu * nu), precision);
        return answer ? numf_scaled_take(answer, 0, true) : NULL;
    }
    lommel_real_request_t request = {.source = source, .mu = mu, .nu = nu, .precision = precision};
    return numf_workspace_run(lommel_real_evaluate, &request);
}

/* General real parameters use the same term loop and certificate, with a native leading exponential. */
numf_t *numf_lommel_real(const numr_t *sources, const numr_t *offsets, size_t conditioning, size_t precision)
{
    number_t mu = numr_borrow_number(sources);
    double coordinate = num_to_double(mu);
    if (!isfinite(coordinate)) return NULL;
    bool integral = numr_is_integer(sources);
    number_t argument = numr_borrow_number(sources + 2);
    bool unit_power = (integral && coordinate == -1) ||
        (!numr_is_named(sources + 2) && num_is_one(argument));
    bool half_order = coordinate == .5 && num_eq(mu, NUM_HALF) &&
        num_eq(numr_borrow_number(sources + 1), NUM_HALF);
    lommel_real_request_t request = {.source = sources + 2, .mu = (long)coordinate, .precision = precision,
        .parameters = sources, .offsets = offsets, .conditioning = conditioning, .general = true,
        .regenerate = !offsets || numr_is_named(sources) || numr_is_named(sources + 1), .integral_power = integral,
        .short_rectangle = !offsets && num_to_double(numr_borrow_number(sources + 2)) <= 1,
        .equal_offsets = numr_is_zero(sources + 1), .unit_power = unit_power, .half_order = half_order,
        .algorithm = offsets ? 1 : 2};
    return numf_workspace_run(lommel_real_evaluate, &request);
}
