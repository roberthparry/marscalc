/**
 * @file calc_math.c
 * @brief Compose calculator operations and adapt scalar arguments for native numerical APIs.
 *
 * Factorial preserves exact integer results and uses Gamma continuation elsewhere. Exact integer/range checks
 * precede every narrowing conversion. Array-valued special-function parameters
 * use bounded scalar sequences so both entry modes share native functions without a symbolic or matrix engine.
 * The forward Lambert map and normal quantile compose native numerical operations at the selected precision.
 */
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "internal/number_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_math_internal.h"

/* Compose the forward Lambert map without converting through text or a machine floating-point type. */
number_t calc_xexp(number_t x)
{
    number_t exponential = num_exp(x), result = num_mul(x, exponential);
    num_destroy(&exponential);
    return result;
}

/* Invert the smaller standard-normal tail without subtracting its probability from one unnecessarily. */
number_t calc_normal_inv(number_t p)
{
    NUM_SCOPE(scope);
    if (!num_is_real(p) || !num_is_finite(p) || num_lt(p, NUM_ZERO) || num_gt(p, NUM_ONE))
        return NUM_NAN;
    if (num_is_zero(p))
        return NUM_NINF;
    if (num_eq(p, NUM_ONE))
        return NUM_INF;
    number_t half = num_create_from_frac(1, 2);
    bool upper = num_ge(p, half);
    number_t tail = upper ? num_sub(NUM_ONE, p) : num_clone(p);
    number_t inverse = num_erfcinv(num_mul(num_create_from_long(2), tail));
    size_t bits = num_get_effective_prec_bits(p), selected = num_get_default_prec_bits();
    number_t root = num_const_prec(NUM_SQRT2, bits > selected ? bits : selected);
    number_t magnitude = num_mul(root, inverse);
    return number_scope_result(&scope, upper ? num_clone(magnitude) : num_neg(magnitude));
}

/* Every caller supplies limits within the exactly representable integer range of double. */
static bool calc_integer(number_t value, long minimum, long maximum, long *out)
{
    if (!num_is_real(value) || !num_is_integer(value))
        return false;
    number_t low = num_create_from_long(minimum), high = num_create_from_long(maximum);
    bool ok = num_ge(value, low) && num_le(value, high);
    if (ok)
        *out = (long)num_to_double(value);
    num_destroy(&high);
    num_destroy(&low);
    return ok;
}

/* Percentages preserve the native numeric backend. */
number_t calc_percent(number_t x)
{
    number_t hundred = num_create_from_long(100), result = num_div(x, hundred);
    num_destroy(&hundred);
    return result;
}

/* Retain exact bounded integer factorials and use the Gamma continuation for other finite arguments. */
number_t calc_factorial(number_t x)
{
    if (!num_is_finite(x))
        return NUM_NAN;
    if (num_is_real(x) && num_is_integer(x)) {
        long n;
        return calc_integer(x, 0, 1000000, &n) ? num_factorial((unsigned long)n) : NUM_NAN;
    }
    number_t shifted = num_add(x, NUM_ONE), result = num_gamma(shifted);
    num_destroy(&shifted);
    return result;
}

/* Reject fractional, complex, negative or excessive Fibonacci indices. */
number_t calc_fibonacci(number_t x)
{
    long n;
    return calc_integer(x, 0, 1000000, &n) ? num_fibonacci((unsigned long)n) : NUM_NAN;
}

/* Primality is a numeric predicate and does not narrow the operand. */
number_t calc_is_prime(number_t x)
{
    return num_is_real(x) && num_is_integer(x) ? num_create_from_long(num_is_prime(x)) : NUM_NAN;
}

/* Preserve the integer domain rather than converting the operand to floating point. */
number_t calc_bit_length(number_t x)
{
    return num_is_real(x) && num_is_integer(x) ? num_create_from_long((long)num_bit_length(x)) : NUM_NAN;
}

/* Validate the integer parameter before calling the native set_bit operation. */
number_t calc_set_bit(number_t x, number_t y)
{
    long n;
    return num_is_real(x) && num_is_integer(x) && calc_integer(y, 0, 262144, &n) ? num_set_bit(x, (size_t)n) : NUM_NAN;
}

/* Validate the integer parameter before calling the native clear_bit operation. */
number_t calc_clear_bit(number_t x, number_t y)
{
    long n;
    return num_is_real(x) && num_is_integer(x) && calc_integer(y, 0, 262144, &n) ? num_clear_bit(x, (size_t)n) : NUM_NAN;
}

/* Validate the integer parameter before calling the native test_bit operation. */
number_t calc_test_bit(number_t x, number_t y)
{
    long n;
    return num_is_real(x) && num_is_integer(x) && calc_integer(y, 0, 262144, &n) ?
           num_create_from_long(num_test_bit(x, (size_t)n)) : NUM_NAN;
}

/* Validate the integer parameter before calling the native shl operation. */
number_t calc_shl(number_t x, number_t y)
{
    long n;
    return num_is_real(x) && num_is_integer(x) && calc_integer(y, -262144, 262144, &n) ? num_shl(x, n) : NUM_NAN;
}

/* Validate the integer parameter before calling the native shr operation. */
number_t calc_shr(number_t x, number_t y)
{
    long n;
    return num_is_real(x) && num_is_integer(x) && calc_integer(y, -262144, 262144, &n) ? num_shr(x, n) : NUM_NAN;
}

/* Validate the integer parameter before calling the native roundn operation. */
number_t calc_roundn(number_t x, number_t y)
{
    long n;
    return calc_integer(y, -262144, 262144, &n) ? num_roundn(x, (int)n) : NUM_NAN;
}

/* Validate the integer parameter before calling the native rounds operation. */
number_t calc_rounds(number_t x, number_t y)
{
    long n;
    return calc_integer(y, 1, 78913, &n) ? num_rounds(x, (unsigned)n) : NUM_NAN;
}

/* Validate the integer parameter before calling the native ldexp operation. */
number_t calc_ldexp(number_t x, number_t y)
{
    long n;
    return calc_integer(y, -1000000, 1000000, &n) ? num_ldexp(x, (int)n) : NUM_NAN;
}

/* Validate the integer parameter before calling the native mul_pow10 operation. */
number_t calc_mul_pow10(number_t x, number_t y)
{
    long n;
    return calc_integer(y, -1000000, 1000000, &n) ? num_mul_pow10(x, (int)n) : NUM_NAN;
}

/* Retain decimal integer scaling and use the native general power for real or complex exponents. */
number_t calc_pow10(number_t x)
{
    long n;
    if (calc_integer(x, -1000000, 1000000, &n))
        return num_pow10((int)n);
    number_t magnitude = num_abs(x), limit = num_create_from_long(1000000);
    bool valid = num_is_finite(magnitude) && num_le(magnitude, limit);
    num_destroy(&limit);
    num_destroy(&magnitude);
    if (!valid)
        return NUM_NAN;
    number_t ten = num_create_from_long(10), result = num_pow(ten, x);
    num_destroy(&ten);
    return result;
}

/* The derivative order precedes the numerical argument, matching the number API. */
number_t calc_polygamma(number_t x, number_t y)
{
    long order;
    return calc_integer(x, 0, 65536, &order) ? num_polygamma((unsigned)order, y) : NUM_NAN;
}

/* Select the general Clausen family with an explicit positive order. */
number_t calc_clausen(number_t x, number_t y)
{
    long order;
    return calc_integer(x, 1, 65536, &order) ? num_clausen((unsigned long)order, y) : NUM_NAN;
}

/* The sequence is p, q, z, followed by p upper and q lower parameters. */
number_t calc_hypergeometric(const number_t *arguments, unsigned count)
{
    long p, q;
    if (!arguments || count < 3 || !calc_integer(arguments[0], 0, 61, &p) ||
        !calc_integer(arguments[1], 0, 61, &q) || count != 3 + (unsigned)p + (unsigned)q)
        return NUM_NAN;
    return num_hypergeometric_pFq(arguments + 3, (size_t)p, arguments + 3 + p, (size_t)q, arguments[2]);
}

/* The sequence is a, c, followed by paired b and x values; an empty variable list is valid. */
number_t calc_lauricella(const number_t *arguments, unsigned count)
{
    if (!arguments || count < 2 || count > 64 || (count & 1u))
        return NUM_NAN;
    number_t upper[31], coordinates[31];
    unsigned variables = (count - 2) / 2;
    for (unsigned i = 0; i < variables; ++i) {
        upper[i] = arguments[2 + 2 * i];
        coordinates[i] = arguments[3 + 2 * i];
    }
    return num_lauricella_F(arguments[0], upper, arguments[1], coordinates, variables);
}
