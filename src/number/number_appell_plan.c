/**
 * @file number_appell_plan.c
 * @brief Exact majorants for commuting-matrix Appell series.
 *
 * Original real and imaginary coordinates become exact rationals before bounds are formed. Integer square
 * roots give outward dyadic modulus bounds. Rising-factorial majorants and a decreasing-ratio tail select
 * truncation and arithmetic guard bits without an external numerical library or a floating logarithm.
 */
#include <limits.h>
#include <stddef.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

enum { APPELL_PLAN_MAX_DEGREE = 20000, APPELL_PLAN_MAX_BITS = 32768 };

static number_t exact_real(number_t value)
{
    number_t n = {0}, d = {0};
    if (!number_real_fraction_parts(value, &n, &d))
        return (number_t){0};
    number_t result = num_div(n, d);
    num_destroy(&n);
    num_destroy(&d);
    return result;
}

/* Integer rounding proves each dyadic endpoint; no approximate square-root digits enter the bound. */
static number_t root_bound(number_t value, bool upper)
{
    NUM_SCOPE(scope);
    if (!num_is_valid(value) || num_sign(value) < 0)
        return (number_t){0};
    if (num_is_zero(value))
        return num_clone(NUM_ZERO);
    long exponent = num_get_exponent2(value);
    long half = exponent / 2 - (exponent < 0 && exponent % 2 != 0);
    if (half < -INT_MAX / 4 || half > INT_MAX / 4)
        return (number_t){0};
    int shift = 80 - (int)half;
    number_t scaled = num_ldexp(value, 2 * shift), integral = num_floor(scaled);
    number_t root = num_isqrt(integral);
    if (!num_is_valid(root))
        return (number_t){0};
    if (upper && !num_eq(num_sqr(root), scaled))
        root = num_add(root, NUM_ONE);
    return number_scope_result(&scope, num_ldexp(root, -shift));
}

static long termination(number_t value)
{
    if (!num_is_real(value) || !num_is_integer(value) || num_sign(value) > 0)
        return LONG_MAX;
    number_t exact = exact_real(value);
    long integer;
    bool ok = num_to_long(exact, &integer);
    num_destroy(&exact);
    return ok && integer > LONG_MIN ? -integer : LONG_MAX;
}

/* |(a)_n/n!| <= (n+1)^ceil(|a-1|_1); the reciprocal adds a finite bounded prefix. */
static bool parameter_bound(number_t value, bool inverse, number_t *constant, unsigned *degree)
{
    NUM_SCOPE(scope);
    number_t re = exact_real(num_real_part(value)), im = exact_real(num_imag_part(value));
    number_t distance = num_add(num_abs(num_sub(re, NUM_ONE)), num_abs(im));
    if (inverse)
        distance = num_mul_long(distance, 2);
    number_t rounded = num_ceil(distance);
    unsigned long exponent;
    if (!num_to_ulong(rounded, &exponent) || exponent > 1024 || *degree > UINT_MAX - exponent)
        return false;
    number_t product = num_clone(*constant);
    if (inverse) {
        for (unsigned j = 0; j <= exponent; ++j) {
            NUM_SCOPE(term_scope);
            number_t real = num_add_long(re, j);
            number_t square = num_add(num_sqr(real), num_sqr(im));
            number_t modulus = root_bound(square, false);
            if (!num_is_valid(modulus) || num_is_zero(modulus))
                return false;
            number_t ratio = num_div(num_create_from_long((long)j + 1), modulus);
            if (!num_is_valid(ratio))
                return false;
            if (num_gt(ratio, NUM_ONE)) {
                number_t next = number_scope_result(&term_scope, num_mul(product, ratio));
                num_destroy(&product);
                product = next;
            }
        }
    }
    if (!num_is_valid(product))
        return false;
    num_destroy(constant);
    *constant = number_scope_result(&scope, product);
    *degree += (unsigned)exponent;
    return true;
}

static unsigned integer_log2_ceiling(unsigned long value)
{
    return value <= 1 ? 0 : (unsigned)(sizeof(value) * CHAR_BIT - __builtin_clzl(value - 1));
}

static long positive_log2_upper(number_t value)
{
    return num_get_exponent2(value) + 1;
}

/* Once N+2 >= 2*d/g, successive omitted diagonals have ratio at most 1-g/2, where g=1-r. */
static bool tail_small(number_t gap, unsigned degree, unsigned limit, long constant_bits, size_t target)
{
    NUM_SCOPE(scope);
    number_t decay = num_mul_long(gap, (long)limit + 1);
    long gap_bits = positive_log2_upper(num_div(NUM_TWO, gap));
    unsigned long needed = target + 48 + (unsigned long)(constant_bits > 0 ? constant_bits : 0) +
        (unsigned long)(gap_bits > 0 ? gap_bits : 0) +
        (unsigned long)degree * integer_log2_ceiling((unsigned long)limit + 2);
    return needed <= LONG_MAX && num_is_valid(decay) &&
           num_gt(decay, num_create_from_long((long)needed));
}

/* Supply a conservative, independently bounded total-degree plan without exposing scalar recurrence storage. */
bool number_appell_series_plan(unsigned family, const number_t *parameters, number_t x_radius,
                                number_t y_radius, size_t precision, number_appell_plan_t *plan)
{
    NUM_SCOPE(scope);
    if (family < 1 || family > 4 || !parameters || !plan || !precision ||
        precision > APPELL_PLAN_MAX_BITS - 256 || !num_is_finite(x_radius) || !num_is_real(x_radius) ||
        !num_is_finite(y_radius) || !num_is_real(y_radius) || num_sign(x_radius) < 0 || num_sign(y_radius) < 0)
        return false;
    number_t x = exact_real(x_radius), y = exact_real(y_radius), constant = num_clone(NUM_ONE);
    number_t radius = {0};
    if (!num_is_valid(x) || !num_is_valid(y))
        return false;
    long last = LONG_MAX, m_last = num_is_zero(x) ? 0 : LONG_MAX, n_last = num_is_zero(y) ? 0 : LONG_MAX;
    unsigned degree = family == 1 || family == 3 ? 1 : 0;
    unsigned lower = family == 1 || family == 2 ? 3 : family == 3 ? 4 : 2;
    unsigned lower_count = family == 1 || family == 3 ? 1 : 2;
    for (unsigned j = 0; j < lower; ++j) {
        if (!num_is_finite(parameters[j]))
            return false;
        long end = termination(parameters[j]);
        if (family == 4 || ((family == 1 || family == 2) && j == 0)) {
            if (end < last) last = end;
        } else {
            bool first = family == 1 || family == 2 ? j == 1 : j == 0 || j == 2;
            long *axis = first ? &m_last : &n_last;
            if (end < *axis) *axis = end;
        }
        if (!parameter_bound(parameters[j], false, &constant, &degree))
            return false;
    }
    for (unsigned j = lower; j < lower + lower_count; ++j)
        if (!num_is_finite(parameters[j]) || termination(parameters[j]) != LONG_MAX ||
            !parameter_bound(parameters[j], true, &constant, &degree))
            return false;
    if (m_last != LONG_MAX && n_last != LONG_MAX && m_last <= LONG_MAX - n_last && m_last + n_last < last)
        last = m_last + n_last;
    if (family == 2)
        radius = num_add(x, y);
    else if (family == 1 || family == 3)
        radius = num_clone(num_ge(x, y) ? x : y);
    else
        radius = num_add(num_add(x, y), num_mul_long(root_bound(num_mul(x, y), true), 2));
    if (!num_is_valid(radius) || (last == LONG_MAX && !num_lt(radius, NUM_ONE))) {
        num_destroy(&constant);
        return false;
    }
    long constant_bits = positive_log2_upper(constant);
    num_destroy(&constant);
    unsigned limit;
    size_t guard = 128;
    if (last != LONG_MAX) {
        if (last > APPELL_PLAN_MAX_DEGREE)
            return false;
        limit = (unsigned)last;
        long growth = positive_log2_upper(num_add(radius, NUM_ONE));
        guard += (size_t)(constant_bits > 0 ? constant_bits : 0) +
            (size_t)limit * (size_t)(growth > 0 ? growth : 0) +
            (size_t)degree * integer_log2_ceiling((unsigned long)limit + 1);
    } else if (num_is_zero(radius)) {
        limit = 0;
    } else {
        number_t gap = num_sub(NUM_ONE, radius);
        number_t start = num_ceil(num_div(num_create_from_long(2L * degree), gap));
        unsigned long lower_limit;
        if (!num_to_ulong(start, &lower_limit) || lower_limit > APPELL_PLAN_MAX_DEGREE)
            return false;
        unsigned lo = (unsigned)lower_limit, hi = lo < 16 ? 16 : lo;
        while (hi < APPELL_PLAN_MAX_DEGREE && !tail_small(gap, degree, hi, constant_bits, precision))
            hi = hi > APPELL_PLAN_MAX_DEGREE / 2 ? APPELL_PLAN_MAX_DEGREE : 2 * hi;
        if (!tail_small(gap, degree, hi, constant_bits, precision))
            return false;
        while (lo < hi) {
            unsigned middle = lo + (hi - lo) / 2;
            if (tail_small(gap, degree, middle, constant_bits, precision)) hi = middle; else lo = middle + 1;
        }
        limit = lo;
        long gap_bits = positive_log2_upper(num_inv(gap));
        guard += (size_t)(constant_bits > 0 ? constant_bits : 0) +
            (size_t)(degree + 1) * (size_t)(gap_bits > 0 ? gap_bits : 0) +
            (size_t)degree * integer_log2_ceiling(degree);
    }
    if (guard > APPELL_PLAN_MAX_BITS - precision)
        return false;
    *plan = (number_appell_plan_t){limit, precision + guard, m_last, n_last};
    return true;
}
