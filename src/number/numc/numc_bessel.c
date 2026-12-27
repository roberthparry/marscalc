/**
 * @file numc_bessel.c
 * @brief Native Cartesian integer-order Bessel Y/K harmonic series and finite backward polynomial.
 *
 * Original Numr coordinates are captured together at each enclosing work budget. Native component
 * products and quotients avoid public numerical owners inside the recurrence. A principal logarithm
 * supplies signed cut banks; integer-order identities avoid removable connection-formula poles.
 * The caller retains independently widened final agreement, which is not a universal rounding certificate.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    numf_t *part[2];
} pair_t;

typedef struct {
    const numr_t *source;
    unsigned long order;
    bool modified;
    size_t working;
} request_t;

static bool valid(const pair_t *value)
{
    return value->part[0] && value->part[1];
}

static void clear(pair_t *value)
{
    numf_clear(value->part, 2);
}

static bool replace(pair_t *destination, pair_t value)
{
    if (!valid(&value)) { clear(&value); return false; }
    clear(destination);
    *destination = value;
    return true;
}

static pair_t small(long value, size_t precision)
{
    return (pair_t){{numf_small(value, precision), numf_small(0, precision)}};
}

static pair_t clone(const pair_t *value, size_t precision)
{
    return (pair_t){{numf_with_precision(value->part[0], precision),
                    numf_with_precision(value->part[1], precision)}};
}

static pair_t binary(const pair_t *left, const pair_t *right, numf_operation_t operation, size_t precision)
{
    pair_t result = {0};
    const numf_t *a[2] = {left->part[0], left->part[1]}, *b[2] = {right->part[0], right->part[1]};
    if (operation == NUMF_MULTIPLY) numc_product_work_parts(a, b, precision, result.part);
    else if (operation == NUMF_DIVIDE) numc_quotient_work_parts(a, b, precision, result.part);
    else for (unsigned i = 0; i < 2; ++i)
        result.part[i] = numf_binary(a[i], b[i], operation, precision);
    return result;
}

static pair_t scalar(const pair_t *value, const numf_t *factor, numf_operation_t operation, size_t precision)
{
    return (pair_t){{numf_binary(value->part[0], factor, operation, precision),
                    numf_binary(value->part[1], factor, operation, precision)}};
}

static pair_t with_long(const pair_t *value, long factor, numf_operation_t operation, size_t precision)
{
    return (pair_t){{numf_with_long(value->part[0], factor, operation, precision),
                    numf_with_long(value->part[1], factor, operation, precision)}};
}

static __int128 top(const pair_t *value)
{
    __int128 a = numf_top(value->part[0]), b = numf_top(value->part[1]);
    return a > b ? a : b;
}

static pair_t power(const pair_t *value, unsigned long exponent, size_t precision)
{
    if (!exponent) return small(1, precision);
    pair_t result = small(1, precision), factor = clone(value, precision);
    bool ok = valid(&result) && valid(&factor);
    while (ok && exponent) {
        if ((exponent & 1) && !replace(&result, binary(&result, &factor, NUMF_MULTIPLY, precision))) { ok = false; break; }
        exponent >>= 1;
        if (exponent && !replace(&factor, binary(&factor, &factor, NUMF_MULTIPLY, precision))) { ok = false; break; }
    }
    if (!ok) clear(&result);
    clear(&factor);
    return result;
}

/* The same harmonic combination as the real kernel is accumulated in independent coordinates.
 * A later decreasing-ratio bound stops both series well below the enclosing work budget. The
 * caller plans cancellation guards and independently widens original sources before final agreement. */
static void *evaluate(void *context)
{
    const request_t *request = context;
    size_t working = request->working;
    pair_t half = {0}, square = {0}, coefficient = {0}, term = {0}, sum = {0};
    pair_t weighted = {0}, contribution = {0}, back = {0}, back_sum = {0}, logarithm = {0}, answer = {0};
    numf_t *harmonic = NULL, *increment_value = NULL, *factorial_value = NULL;
    number_t factorial = {0};
    numc_t *result = NULL;
    for (unsigned i = 0; i < 2; ++i) {
        half.part[i] = numr_float_copy(request->source + i, working + 32);
        if (half.part[i]) half.part[i] = numf_scaled_take(half.part[i], -1, false);
    }
    if (!valid(&half)) goto finish;
    square = binary(&half, &half, NUMF_MULTIPLY, working + 32);
    if (!request->modified)
        for (unsigned i = 0; i < 2; ++i)
            if (square.part[i]) square.part[i] = numf_scaled_take(square.part[i], 0, true);
    if (!valid(&square)) goto finish;
    coefficient = power(&half, request->order, working + 32);
    factorial = valid(&coefficient) ? num_factorial(request->order) : (number_t){0};
    factorial_value = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, working + 32) : NULL;
    if (!valid(&square) || !factorial_value ||
        !replace(&coefficient, scalar(&coefficient, factorial_value, NUMF_DIVIDE, working + 32))) goto finish;
    term = clone(&coefficient, working);
    sum = clone(&coefficient, working);
    harmonic = numf_small(0, working + 32);
    if (!valid(&term) || !valid(&sum) || !harmonic) goto finish;
    for (unsigned long j = 1; j <= request->order; ++j) {
        increment_value = numf_word_quotient(1, j, working + 32);
        if (!increment_value || !numf_replace(&harmonic,
                numf_binary(harmonic, increment_value, NUMF_ADD, working + 32))) goto finish;
        numf_free(increment_value); increment_value = NULL;
    }
    weighted = scalar(&coefficient, harmonic, NUMF_MULTIPLY, working);
    if (!valid(&weighted)) goto finish;
    __int128 peak = 16, square_top = top(&square);
    if (top(&coefficient) > peak) peak = top(&coefficient);
    if (top(&weighted) > peak) peak = top(&weighted);
    uint64_t k;
    for (k = 1; k <= 200000; ++k) {
        uint64_t denominator = k * (k + request->order);
        if (!replace(&term, binary(&term, &square, NUMF_MULTIPLY, working + 32)) ||
            !replace(&term, with_long(&term, (long)denominator, NUMF_DIVIDE, working)) ||
            !replace(&sum, binary(&sum, &term, NUMF_ADD, working))) goto finish;
        increment_value = numf_word_quotient(request->order + 2 * k, denominator, working + 32);
        if (!increment_value || !numf_replace(&harmonic,
                numf_binary(harmonic, increment_value, NUMF_ADD, working + 32))) goto finish;
        numf_free(increment_value); increment_value = NULL;
        contribution = scalar(&term, harmonic, NUMF_MULTIPLY, working);
        if (!valid(&contribution) || !replace(&weighted, binary(&weighted, &contribution, NUMF_ADD, working))) goto finish;
        __int128 term_top = top(&contribution);
        if (top(&term) > peak) peak = top(&term);
        if (top(&sum) > peak) peak = top(&sum);
        if (top(&weighted) > peak) peak = top(&weighted);
        if (term_top > peak) peak = term_top;
        clear(&contribution);
        uint64_t next = (k + 1) * (k + 1 + request->order);
        unsigned next_bits = 64u - (unsigned)__builtin_clzll(next);
        if (k >= 4 && (__int128)next_bits - 1 >= square_top + 4 &&
            term_top < peak - (__int128)working - 32) break;
    }
    if (k > 200000) { errno = ERANGE; goto finish; }
    back = clone(&coefficient, working);
    back_sum = small(0, working);
    if (!valid(&back) || !valid(&back_sum)) goto finish;
    for (unsigned long r = 1; r <= request->order; ++r) {
        long multiplier = r == 1 ? (long)request->order : -(long)(r - 1) * (long)(request->order - r + 1);
        if (!replace(&back, with_long(&back, multiplier, NUMF_MULTIPLY, working + 32)) ||
            !replace(&back, binary(&back, &square, NUMF_DIVIDE, working)) ||
            !replace(&back_sum, binary(&back_sum, &back, NUMF_ADD, working))) goto finish;
    }
    if (!numc_elementary_work_parts(half.part[0], half.part[1], NUMF_LOG, working + 32,
                                     logarithm.part, logarithm.part + 1)) goto finish;
    const numf_t *gamma = numf_constant_borrow(NUMF_CONST_EULER_MASCHERONI, working + 32);
    if (!gamma || !numf_replace(logarithm.part,
            numf_binary(logarithm.part[0], gamma, NUMF_ADD, working + 32))) goto finish;
    answer = binary(&logarithm, &sum, NUMF_MULTIPLY, working);
    if (!valid(&answer) || !replace(&answer, with_long(&answer, 2, NUMF_MULTIPLY, working)) ||
        !replace(&answer, binary(&answer, &weighted, NUMF_SUBTRACT, working)) ||
        !replace(&answer, binary(&answer, &back_sum, NUMF_ADD, working))) goto finish;
    if (request->modified) {
        for (unsigned i = 0; i < 2; ++i)
            answer.part[i] = numf_scaled_take(answer.part[i], -1, !(request->order & 1));
    } else {
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
        if (!pi || !replace(&answer, scalar(&answer, pi, NUMF_DIVIDE, working))) goto finish;
    }
    if (valid(&answer)) result = numc_capture_floats(answer.part[0], answer.part[1]);
finish:
    num_destroy(&factorial);
    numf_free(harmonic); numf_free(increment_value); numf_free(factorial_value);
    clear(&half); clear(&square); clear(&coefficient); clear(&term); clear(&sum);
    clear(&weighted); clear(&contribution); clear(&back); clear(&back_sum); clear(&logarithm); clear(&answer);
    return result;
}

/* Materialise both original coordinates inside the caller's synchronous guarded work region. */
numc_t *numc_bessel_second_integer_work(const numr_t source[2], unsigned long order, bool modified, size_t working)
{
    if (!source || order > 1000 || working < 65 || working > 63808 ||
        numr_kind(source) == NUMR_INVALID || numr_kind(source + 1) == NUMR_INVALID) { errno = EINVAL; return NULL; }
    if (numr_is_zero(source) && numr_is_zero(source + 1)) { errno = EDOM; return NULL; }
    request_t request = {source, order, modified, working};
    return numf_workspace_run(evaluate, &request);
}
