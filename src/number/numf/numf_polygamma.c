/**
 * @file numf_polygamma.c
 * @brief Native differentiated Gamma expansions, monotone positive inverses and real reflection.
 *
 * Digamma, trigamma and tetragamma share the native Bernoulli cache and positive-real recurrence.
 * Their differentiated coefficient generations also serve the general-order and bounded kernels.
 * Wider arguments retain an absolute radius before cancellation. Positive inverse branches share the
 * same forward work and certify their result with monotone residual bounds after progressive Newton steps.
 * Gamma's fractional-distance reduction is shared for negative arguments, without external backends.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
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

typedef struct _weighted_generation_t {
    numf_t *value;
    size_t precision;
    struct _weighted_generation_t *previous;
} weighted_generation_t;

typedef struct {
    weighted_generation_t *derivative[17];
} weighted_entry_t;

static pthread_mutex_t weighted_lock = PTHREAD_MUTEX_INITIALIZER;
static weighted_entry_t *weighted_entries;
static size_t weighted_capacity;

/* Shared derivative coefficients outlive every ordinary borrower and are reclaimed during module teardown. */
static void __attribute__((destructor(101))) shutdown_coefficients(void)
{
    for (size_t i = 0; i < weighted_capacity; ++i) {
        for (unsigned order = 0; order < 17; ++order) {
            weighted_generation_t *generation = weighted_entries[i].derivative[order];
            while (generation) {
                weighted_generation_t *previous = generation->previous;
                numf_free(generation->value);
                free(generation);
                generation = previous;
            }
        }
    }
    free(weighted_entries);
    weighted_entries = NULL;
    weighted_capacity = 0;
}

/* Every generation reborrows the original Bernoulli coefficient. A rounded previous generation
 * never becomes the source of a wider one. The extra work bits enclose all small integer factors. */
static numf_t *weighted_construct(size_t index, unsigned order, size_t precision)
{
    if (precision > SIZE_MAX - 32 || !num_precision_valid(precision + 32)) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t work = precision + 32;
    const numf_t *coefficient = numf_stirling_borrow(index, work);
    numf_t *value = coefficient ? numf_with_precision(coefficient, work) : NULL;
    for (unsigned p = 0; value && p <= order; ++p) {
        if (!numf_replace(&value, numf_with_long(value, (long)(2 * index - 1 + p), NUMF_MULTIPLY, work))) {
            numf_free(value);
            return NULL;
        }
    }
    unsigned long divisor = 1;
    for (unsigned k = 2; k < order; ++k)
        divisor *= k;
    if (value && divisor > 1 &&
        !numf_replace(&value, numf_with_long(value, (long)divisor, NUMF_DIVIDE, work))) {
        numf_free(value);
        return NULL;
    }
    if (!value)
        return NULL;
    numf_t *rounded = NULL;
    int status = numf_round_relative(value, 4, precision, &rounded);
    numf_free(value);
    if (status < 0)
        return NULL;
    if (!status) {
        /* A dyadic coefficient can be exactly halfway. Its complete rational settles the tie;
         * increasing an inexact enclosure forever cannot do so. This also resolves close neighbours. */
        number_t exact = numf_stirling_coefficient(index);
        for (unsigned p = 0; num_is_valid(exact) && p <= order; ++p) {
            number_t next = num_mul_long(exact, (long)(2 * index - 1 + p));
            num_destroy(&exact);
            exact = next;
        }
        if (num_is_valid(exact) && divisor > 1) {
            number_t denominator = num_create_from_long((long)divisor);
            number_t divided = num_is_valid(denominator) ? num_div(exact, denominator) : (number_t){0};
            num_destroy(&denominator);
            num_destroy(&exact);
            exact = divided;
        }
        if (num_is_valid(exact)) {
            numr_t real = num_real_borrow(exact);
            rounded = numr_float_copy(&real, precision);
        }
        num_destroy(&exact);
    }
    if (rounded && !numf_escape(&rounded)) {
        numf_free(rounded);
        return NULL;
    }
    return rounded;
}

/* Direct order/index access retains immutable geometrically growing generations. Cache locks
 * are acquired only in this direction: differentiated family, then Bernoulli source. */
const numf_t *numf_polygamma_coefficient_borrow(size_t index, unsigned order, size_t precision)
{
    pthread_mutex_lock(&weighted_lock);
    const numf_t *result = NULL;
    if (index > weighted_capacity) {
        size_t capacity = weighted_capacity ? weighted_capacity : 16;
        while (capacity < index && capacity <= SIZE_MAX / 2)
            capacity *= 2;
        if (capacity < index || capacity > SIZE_MAX / sizeof(*weighted_entries)) {
            errno = EOVERFLOW;
            goto finish;
        }
        weighted_entry_t *next = realloc(weighted_entries, capacity * sizeof(*next));
        if (!next)
            goto finish;
        memset(next + weighted_capacity, 0, (capacity - weighted_capacity) * sizeof(*next));
        weighted_entries = next;
        weighted_capacity = capacity;
    }
    weighted_generation_t *old = weighted_entries[index - 1].derivative[order];
    if (old && old->precision >= precision) {
        result = old->value;
        goto finish;
    }
    size_t working = precision;
    if (old && old->precision <= SIZE_MAX / 2 && old->precision * 2 > working &&
        num_precision_valid(old->precision * 2))
        working = old->precision * 2;
    numf_t *value = weighted_construct(index, order, working);
    weighted_generation_t *generation = value ? malloc(sizeof(*generation)) : NULL;
    if (!generation) {
        numf_free(value);
        goto finish;
    }
    *generation = (weighted_generation_t){value, working, old};
    weighted_entries[index - 1].derivative[order] = generation;
    result = value;
finish:
    pthread_mutex_unlock(&weighted_lock);
    return result;
}

static unsigned ceil_log2(size_t value)
{
    return value > 1 ? 64u - (unsigned)__builtin_clzll(value - 1) : 0;
}

static uint64_t small_integral_part(const numf_view_t *x)
{
    if (x->scale >= 0)
        return x->words[0] << (unsigned)x->scale;
    uint64_t drop = 0u - (uint64_t)x->scale, whole = drop / 64;
    unsigned part = drop % 64;
    if (whole >= x->count)
        return 0;
    return x->words[whole] >> part |
           (part && whole + 1 < x->count ? x->words[whole + 1] << (64 - part) : 0);
}

typedef struct {
    uint64_t mantissa;
    __int128 scale;
} tail_bound_t;

/* A 64-bit upward grid plus one further unit contains both source rounding and discarded words.
 * It is used only to prove a tail bound, never to approximate the returned numerical value. */
static tail_bound_t tail_upper(const numf_t *value)
{
    numf_view_t view;
    if (!numf_borrow(value, &view) || !view.count)
        return (tail_bound_t){0, 0};
    unsigned zeros = (unsigned)__builtin_clzll(view.words[view.count - 1]);
    uint64_t leading = view.words[view.count - 1] << zeros;
    if (zeros && view.count > 1)
        leading |= view.words[view.count - 2] >> (64 - zeros);
    __int128 scale = (__int128)view.scale + view.count * 64 - zeros - 64;
    if (leading >= UINT64_MAX - 1)
        return (tail_bound_t){UINT64_C(1) << 63, scale + 1};
    return (tail_bound_t){leading + 2, scale};
}

static tail_bound_t tail_product(tail_bound_t left, tail_bound_t right)
{
    unsigned __int128 product = (unsigned __int128)left.mantissa * right.mantissa;
    unsigned shift = product >> 127 ? 64 : 63;
    uint64_t leading = product >> shift;
    unsigned __int128 mask = ((unsigned __int128)1 << shift) - 1;
    bool increment = (product & mask) != 0;
    __int128 scale = left.scale + right.scale + shift;
    if (increment && leading == UINT64_MAX)
        return (tail_bound_t){UINT64_C(1) << 63, scale + 1};
    return (tail_bound_t){leading + increment, scale};
}

/* The scalar majorant chooses the first omitted term with upward-only integer operations.
 * Horner then keeps every numerical operation at the guarded budget. Its alternating polynomial
 * retains the same positive-real first-omitted-term remainder. A quadratic work-ulp allowance covers
 * the accumulated recurrence and polynomial arithmetic, including the shorter bounded reduction. */
numf_t *numf_polygamma_tail(const numf_t *square, const numf_t *power, unsigned order,
                             size_t precision, __int128 threshold)
{
    tail_bound_t bound = tail_upper(power), step = tail_upper(square);
    size_t omitted = 1;
    for (; omitted <= precision / 2; ++omitted) {
        const numf_t *coefficient = numf_polygamma_coefficient_borrow(omitted, order, 64);
        if (!coefficient)
            return NULL;
        if (numf_top(coefficient) + bound.scale + 64 + 1 < threshold)
            break;
        bound = tail_product(bound, step);
    }
    if (omitted > precision / 2) {
        errno = ERANGE;
        return NULL;
    }
    if (omitted == 1)
        return numf_small(0, precision);
    size_t count = omitted - 1;
    const numf_t *coefficient = numf_polygamma_coefficient_borrow(count, order, precision);
    numf_t *sum = coefficient ? numf_with_precision(coefficient, precision) : NULL;
    for (size_t n = count - 1; sum && n; --n) {
        coefficient = numf_polygamma_coefficient_borrow(n, order, precision);
        if (!coefficient || !numf_replace(&sum, numf_binary(sum, square, NUMF_MULTIPLY, precision)) ||
            !numf_replace(&sum, numf_binary(sum, coefficient, NUMF_ADD, precision))) {
            numf_free(sum);
            return NULL;
        }
    }
    if (sum && !numf_replace(&sum, numf_binary(sum, power, NUMF_MULTIPLY, precision))) {
        numf_free(sum);
        return NULL;
    }
    return sum;
}

static numf_t *positive_work(const numf_t *x, unsigned order, size_t precision, __int128 *error)
{
    numf_view_t input;
    if (!numf_borrow(x, &input) || !input.count || input.negative) {
        errno = EDOM;
        return NULL;
    }
    if (precision > (size_t)LONG_MAX / 4 || precision > SIZE_MAX - 64) {
        errno = EOVERFLOW;
        return NULL;
    }
    /* Keep compact huge exponents out of inverse-power tails which cannot affect rounding.
     * The next positive-real term bounds the omitted remainder without constructing it. */
    __int128 input_top = numf_top(x);
    if (input_top > (__int128)precision + 32) {
        numf_t *leading = NULL;
        if (!order)
            leading = numf_eval_work(NUMF_LOG, x, precision);
        else {
            numf_t *one = numf_small(1, precision);
            leading = one ? numf_binary(one, x, NUMF_DIVIDE, precision) : NULL;
            numf_free(one);
            if (order == 2 && leading &&
                !numf_replace(&leading, numf_binary(leading, leading, NUMF_MULTIPLY, precision))) {
                numf_free(leading);
                return NULL;
            }
            if (order == 2 && leading)
                leading = numf_scaled_take(leading, 0, true);
        }
        if (leading) {
            __int128 tail = !order ? 1 - input_top : order == 1 ?
                2 * (1 - input_top) : 1 + 3 * (1 - input_top);
            *error = numf_top(leading) - precision + 21 + ceil_log2(precision);
            if (tail + 2 > *error)
                *error = tail + 2;
        }
        return leading;
    }
    bool compact = precision <= 192;
    static const struct { unsigned divisor, offset; } reductions[3] = {
        [0] = { 8,  2},
        [1] = {12, 14},
        [2] = { 6,  8},
    };
    unsigned reduction = (precision > 192) + (precision >= 512);
    size_t target = precision / reductions[reduction].divisor + reductions[reduction].offset + order;
    size_t shift = 0;
    if (target < 8)
        target = 8;
    if (numf_top(x) <= ceil_log2(target) + 1) {
        uint64_t integer = small_integral_part(&input);
        shift = integer < target ? target - integer : 0;
    }
    numf_t *v[10] = {numf_with_long(x, (long)shift, NUMF_ADD, precision)};
    numf_t *result = NULL;
    v[1] = v[0] ? numf_small(1, precision) : NULL;
    v[2] = v[1] ? numf_binary(v[1], v[0], NUMF_DIVIDE, precision) : NULL;
    v[3] = v[2] ? numf_binary(v[2], v[2], NUMF_MULTIPLY, precision) : NULL;
    if (!v[3])
        goto finish;
    if (!order) {
        v[4] = numf_eval_work(NUMF_LOG, v[0], precision);
        v[5] = v[4] ? numf_scaled(v[2], -1, false, precision) : NULL;
        if (!v[5] || !numf_replace(v + 4, numf_binary(v[4], v[5], NUMF_SUBTRACT, precision)))
            goto finish;
    } else {
        v[4] = numf_with_precision(order == 1 ? v[2] : v[3], precision);
        v[5] = v[4] ? numf_binary(v[4], v[2], NUMF_MULTIPLY, precision) : NULL;
        if (v[5] && order == 1)
            v[5] = numf_scaled_take(v[5], -1, false);
        if (!v[5] || !numf_replace(v + 4, numf_binary(v[4], v[5], NUMF_ADD, precision)))
            goto finish;
    }
    v[6] = numf_with_precision(v[3], precision);
    for (unsigned p = 0; v[6] && p < order; ++p)
        if (!numf_replace(v + 6, numf_binary(v[6], v[2], NUMF_MULTIPLY, precision)))
            goto finish;
    if (!v[6])
        goto finish;
    /* The omitted term uses at most one quarter of the complete radius. The logarithm's
     * 2^18*q work-ulp bound and the positive recurrence/tree errors leave more than that margin.
     * Compact reductions additionally use the quadratic accumulation allowance below. */
    __int128 peak = numf_top(v[4]), tail_top = peak - precision + 28, previous = INT64_MAX;
    if (!compact) {
        v[7] = numf_polygamma_tail(v[3], v[6], order, precision, tail_top);
        if (!v[7] || !numf_replace(v + 4,
            numf_binary(v[4], v[7], order ? NUMF_ADD : NUMF_SUBTRACT, precision)))
            goto finish;
    } else {
        unsigned __int128 factorial_bound = 0;
        for (size_t p = 2; p <= order + 1; ++p)
            factorial_bound += ceil_log2(p);
        for (size_t n = 1;; ++n) {
            if (n > precision / 2) {
                errno = ERANGE;
                goto finish;
            }
            if (n > 1)
                factorial_bound += ceil_log2(2 * n + order - 2) + ceil_log2(2 * n + order - 1);
            __int128 budget = (__int128)precision + (__int128)factorial_bound + 2 - 5 * (__int128)n +
                              numf_top(v[6]) - peak + 32;
            size_t bits = budget < 64 ? 64 : budget > precision ? precision : (size_t)budget;
            if (bits > precision)
                bits = precision;
            numf_free(v[7]);
            v[7] = NULL;
            const numf_t *coefficient = numf_polygamma_coefficient_borrow(n, order, bits);
            v[7] = coefficient ? numf_binary(coefficient, v[6], NUMF_MULTIPLY, precision) : NULL;
            if (!v[7])
                goto finish;
            __int128 top = numf_top(v[7]);
            if (top >= previous) {
                errno = ERANGE;
                goto finish;
            }
            if (top < tail_top)
                break;
            previous = top;
            if (!numf_replace(v + 4, numf_binary(v[4], v[7], order ? NUMF_ADD : NUMF_SUBTRACT, precision)) ||
                !numf_replace(v + 6, numf_binary(v[6], v[3], NUMF_MULTIPLY, precision)))
                goto finish;
        }
    }
    if (shift) {
        numf_free(v[5]);
        v[5] = NULL;
        v[5] = numf_polygamma_reciprocals(x, shift, order + 1, precision, NULL);
        if (order == 2 && v[5])
            v[5] = numf_scaled_take(v[5], 1, false);
        if (!v[5])
            goto finish;
        if (numf_top(v[5]) > peak)
            peak = numf_top(v[5]);
        if (!numf_replace(v + 4, numf_binary(v[4], v[5], order ? NUMF_ADD : NUMF_SUBTRACT, precision)))
            goto finish;
    }
    /* Without relying on a geometric ratio, at most q/2 decreasing terms each carry O(q*u)
     * error. A quadratic accumulation bound covers the shorter reduction conservatively. */
    *error = peak - precision + 22 + 2 * ceil_log2(precision + shift + 1);
    result = v[4];
    v[4] = NULL;
    if (order == 2)
        result = numf_scaled_take(result, 0, true);
finish:
    numf_clear(v, 10);
    return result;
}

/* Exact fractional reduction keeps both sides of every negative pole distinct. Half-integers
 * have cot(pi*x)=0 exactly; they must not inherit a rounded cosine residual. */
static numf_t *negative_work(const numf_t *x, unsigned order, size_t precision, __int128 *error)
{
    bool gamma_negative, upper_half;
    numf_t *v[10] = {numf_reflection_distance(x, precision, &gamma_negative, &upper_half)};
    numf_t *result = NULL;
    if (!v[0])
        goto finish;
    v[1] = numf_scaled(x, 0, true, precision);
    if (!v[1] || !numf_replace(v + 1, numf_with_long(v[1], 1, NUMF_ADD, precision)))
        goto finish;
    __int128 base_error = 0;
    v[2] = positive_work(v[1], order, precision, &base_error);
    if (!v[2])
        goto finish;
    numf_view_t distance;
    if (!numf_borrow(v[0], &distance))
        goto finish;
    bool half = distance.count == 1 && distance.words[0] == 1 && distance.scale == -1;
    if (half && order != 1) {
        *error = base_error;
        result = v[2];
        v[2] = NULL;
        goto finish;
    }
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, precision);
    if (!pi)
        goto finish;
    if (half) {
        v[3] = numf_small(1, precision);
        v[4] = v[3] ? numf_small(0, precision) : NULL;
    } else {
        v[5] = numf_binary(v[0], pi, NUMF_MULTIPLY, precision);
        if (!v[5] || !numf_sincos_work(v[5], precision, v + 3, v + 4))
            goto finish;
    }
    v[6] = v[4] ? numf_binary(pi, v[3], NUMF_DIVIDE, precision) : NULL;
    if (!v[6])
        goto finish;
    __int128 peak = numf_top(v[2]);
    if (!order) {
        v[7] = numf_binary(v[6], v[4], NUMF_MULTIPLY, precision);
        if (peak < 2)
            peak = 2;
    } else {
        v[7] = numf_binary(v[6], v[6], NUMF_MULTIPLY, precision);
        if (v[7] && numf_top(v[7]) > peak)
            peak = numf_top(v[7]);
        if (order == 2) {
            v[8] = v[7] ? numf_binary(v[6], v[4], NUMF_MULTIPLY, precision) : NULL;
            if (!v[8] || !numf_replace(v + 7, numf_binary(v[7], v[8], NUMF_MULTIPLY, precision)))
                goto finish;
            v[7] = numf_scaled_take(v[7], 1, false);
        }
    }
    if (!v[7])
        goto finish;
    if (order != 1 && !upper_half)
        v[7] = numf_scaled_take(v[7], 0, true);
    if (!v[7])
        goto finish;
    if (numf_top(v[7]) > peak)
        peak = numf_top(v[7]);
    __int128 loss = numf_top(x) - numf_top(v[0]);
    if (loss < 0)
        loss = 0;
    *error = peak - precision + 25 + ceil_log2(precision) + loss;
    if (base_error + 2 > *error)
        *error = base_error + 2;
    result = order == 1 ? numf_binary(v[7], v[2], NUMF_SUBTRACT, precision) :
                          numf_binary(v[2], v[7], NUMF_SUBTRACT, precision);
finish:
    numf_clear(v, 10);
    return result;
}

/* Other Gamma-family kernels borrow the same positive derivative work and its absolute radius. */
numf_t *numf_polygamma_positive_work(const numf_t *x, unsigned order, size_t precision, __int128 *error)
{
    numf_view_t input;
    if (!x || !error || order > 2 || precision < 32 || !num_precision_valid(precision) ||
        !numf_borrow(x, &input)) {
        errno = EINVAL;
        return NULL;
    }
    if (!input.count || input.negative) {
        errno = EDOM;
        return NULL;
    }
    return positive_work(x, order, precision, error);
}

/* Publish only a common rounding of explicit endpoints; original-source recapture belongs to Number. */
int numf_polygamma_enclosed(const numf_t *x, unsigned order, size_t working,
                              size_t precision, numf_t **result)
{
    if (!x || !result || order > 2 || working < 32 || working <= precision ||
        !num_precision_valid(working) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t source;
    if (!numf_borrow(x, &source))
        return -1;
    if (!source.count || (source.negative && source.scale >= 0))
        return 0;
    int compact = numf_polygamma_fixed(x, source.negative, order, working, precision, result);
    if (compact)
        return compact;
    __int128 error = 0;
    numf_t *value = source.negative ? negative_work(x, order, working, &error) :
                                     positive_work(x, order, working, &error);
    if (!value)
        return -1;
    __int128 radius = error - numf_top(value) + working;
    int status = radius >= 0 && radius <= UINT_MAX ?
        numf_round_relative(value, (unsigned)radius, precision, result) : 0;
    numf_free(value);
    return status;
}

/* These seeds only choose a positive starting point; none is accepted as an answer. */
static numf_t *inverse_seed(const numf_t *target, unsigned order)
{
    const size_t precision = 64;
    numf_t *v[4] = {numf_with_precision(target, precision)};
    numf_t *result = NULL;
    if (!v[0])
        goto finish;
    if (!order) {
        v[1] = numf_small(-2, precision);
        if (!v[1])
            goto finish;
        if (numf_order(v[0], v[1]) < 0) {
            v[2] = numf_small(-1, precision);
            result = v[2] ? numf_binary(v[2], v[0], NUMF_DIVIDE, precision) : NULL;
        } else {
            v[2] = numf_eval_work(NUMF_EXP, v[0], precision);
            v[3] = v[2] ? numf_from_words((const uint64_t[]){1}, 1, -1, false, precision) : NULL;
            result = v[3] ? numf_binary(v[2], v[3], NUMF_ADD, precision) : NULL;
        }
    } else if (order == 1) {
        v[1] = numf_small(1, precision);
        v[2] = v[1] ? numf_binary(v[1], v[0], NUMF_DIVIDE, precision) : NULL;
        if (!v[2])
            goto finish;
        if (numf_order(v[0], v[1]) > 0)
            result = numf_eval_work(NUMF_MATH_SQRT, v[2], precision);
        else {
            v[3] = numf_from_words((const uint64_t[]){1}, 1, -1, false, precision);
            result = v[3] ? numf_binary(v[2], v[3], NUMF_ADD, precision) : NULL;
        }
    } else {
        v[1] = numf_scaled(v[0], 0, true, precision);
        v[2] = v[1] ? numf_small(1, precision) : NULL;
        v[3] = v[2] ? numf_binary(v[2], v[1], NUMF_DIVIDE, precision) : NULL;
        if (!v[3])
            goto finish;
        if (numf_top(v[1]) > 1) {
            if (!numf_replace(v + 3, numf_scaled(v[3], 1, false, precision)))
                goto finish;
            result = numf_eval_work(NUMF_CUBRT, v[3], precision);
        } else {
            if (!numf_replace(v + 3, numf_eval_work(NUMF_MATH_SQRT, v[3], precision)))
                goto finish;
            v[2] = numf_scaled_take(v[2], -1, false);
            result = v[2] ? numf_binary(v[3], v[2], NUMF_ADD, precision) : NULL;
        }
    }
finish:
    numf_clear(v, 4);
    return result;
}

/* The next ordinary derivative locates a Newton step. Higher-order work already belongs to
 * the Gamma family; its enclosure is refined independently of the inverse's final residual proof. */
static numf_t *inverse_slope(const numf_t *x, unsigned order, size_t precision)
{
    if (order < 2) {
        __int128 error = 0;
        return positive_work(x, order + 1, precision, &error);
    }
    size_t relative = precision > 96 ? precision / 2 - 16 : 32;
    if (relative <= 96) {
        numf_t *capture = numf_with_precision(x, 112), *result = NULL;
        int compact = capture ? numf_polygamma_order_fixed(capture, order + 1, 112, relative, &result) : -1;
        numf_free(capture);
        if (compact)
            return compact > 0 ? result : NULL;
    }
    size_t extra = 64;
    for (;;) {
        if (extra > SIZE_MAX - relative || !num_precision_valid(relative + extra)) {
            errno = EOVERFLOW;
            return NULL;
        }
        numf_t *result = NULL;
        int status = numf_polygamma_order_enclosed(x, order + 1, relative + extra, relative, &result);
        if (status)
            return status > 0 ? result : NULL;
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            return NULL;
        }
        extra *= 2;
    }
}

/* On [x/2,2x], |psi^(m+1)(t)|>m!/(2x)^(m+1), for m=0,1,2. Dropping m! only
 * widens the radius. A forward residual therefore bounds the root without trusting the Newton slope.
 * If that radius is below x/2, the intermediate value theorem also proves the root lies inside it. */
static int inverse_round(const numf_t *x, const numf_t *target, const numf_t *value,
                            const numf_t *residual, __int128 error, unsigned order,
                            size_t capture, size_t precision, numf_t **result)
{
    __int128 radius = numf_top(residual);
    if (error > radius)
        radius = error;
    __int128 target_error = numf_top(target) - capture + 2;
    if (target_error > radius)
        radius = target_error;
    __int128 arithmetic = numf_top(value) - numf_precision(value) + 2;
    if (arithmetic > radius)
        radius = arithmetic;
    radius += 2;
    __int128 top = numf_top(x);
    radius += (order + 1) * (top + 1);
    if (radius >= top - 2)
        return 0;
    __int128 allowance = radius - top + numf_precision(x);
    if (allowance < 0)
        allowance = 0;
    return allowance <= UINT_MAX ? numf_round_relative(x, (unsigned)allowance, precision, result) : 0;
}

/* Progressive Newton work shares the ordinary forward coefficients and captures the target anew
 * at each stage. Clipped steps keep every iterate positive. Only the monotone residual enclosure,
 * rather than Newton convergence or successive agreement, can publish the final result. */
int numf_polygamma_inverse_enclosed(const numf_t *target, unsigned order, size_t working,
                                      size_t precision, numf_t **result)
{
    numf_view_t input;
    if (!target || !result || order > 2 || working < 32 || working <= precision ||
        working > SIZE_MAX - 64 || !num_precision_valid(working + 64) ||
        !num_precision_valid(precision) || !numf_borrow(target, &input)) {
        errno = EINVAL;
        return -1;
    }
    if (order && (!input.count || (order == 1 ? input.negative : !input.negative))) {
        errno = EDOM;
        return -1;
    }
    numf_t *x = inverse_seed(target, order);
    if (!x)
        return -1;
    int status = -1;
    size_t stage = working < 32 ? working : 32;
    for (;;) {
        size_t bits = stage + 64;
        if (!numf_replace(&x, numf_with_precision(x, bits)))
            break;
        bool advanced = false;
        for (unsigned iteration = 0; iteration < 64; ++iteration) {
            __int128 error = 0;
            numf_t *v[6] = {numf_with_precision(target, bits)};
            v[1] = v[0] ? positive_work(x, order, bits, &error) : NULL;
            v[2] = v[1] ? numf_binary(v[1], v[0], NUMF_SUBTRACT, bits) : NULL;
            if (!v[2]) {
                numf_clear(v, 6);
                goto finish;
            }
            if (stage == working) {
                status = inverse_round(x, target, v[1], v[2], error, order, working, precision, result);
                if (status) {
                    numf_clear(v, 6);
                    goto finish;
                }
                status = -1;
            }
            v[3] = inverse_slope(x, order, bits);
            v[4] = v[3] ? numf_binary(v[2], v[3], NUMF_DIVIDE, bits) : NULL;
            if (!v[4]) {
                numf_clear(v, 6);
                goto finish;
            }
            bool close = numf_top(v[4]) <= numf_top(x) - stage - 4;
            numf_view_t correction;
            if (!numf_borrow(v[4], &correction)) {
                numf_clear(v, 6);
                goto finish;
            }
            if (numf_top(v[4]) >= numf_top(x) - 1 &&
                !numf_replace(v + 4, numf_scaled(x, -1, correction.negative, bits))) {
                numf_clear(v, 6);
                goto finish;
            }
            v[5] = numf_binary(x, v[4], NUMF_SUBTRACT, bits);
            if (!v[5]) {
                numf_clear(v, 6);
                goto finish;
            }
            close |= numf_same_rounding(x, v[5]);
            numf_free(x);
            x = v[5];
            v[5] = NULL;
            numf_clear(v, 6);
            if (close) {
                advanced = true;
                break;
            }
        }
        if (!advanced) {
            errno = ERANGE;
            break;
        }
        if (stage == working) {
            status = 0;
            break;
        }
        stage = stage > working / 2 ? working : 2 * stage;
    }
finish:
    numf_free(x);
    return status;
}
