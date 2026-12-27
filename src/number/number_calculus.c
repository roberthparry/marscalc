/**
 * @file number_calculus.c
 * @brief Controlled native scalar kernels for formal special-function calculus.
 *
 * Symbolic consumers share the public Lambert convention, a guarded second zeta derivative and the analytic
 * argument derivative of the lower Lommel function. Original operands are retained for precision refinement;
 * no external numerical engine or mutation of process-wide precision is involved.
 */
#include <errno.h>
#include <limits.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMBER_LAMBERT_SUM_INTERNAL_ACCESS
#include "number_lambert_sum.h"

/* Adapt bounded native index parameters to the same defining Lambert sum used by public callers. */
number_t number_lambert_series(number_t a, number_t q, number_t z, unsigned weight, long order, size_t count)
{
    NUM_SCOPE(scope);
    if (weight > 64 || order < -32 || order > 32 || (count != SIZE_MAX && count > 100000)) {
        errno = EDOM;
        return (number_t){0};
    }
    number_t r = num_create_from_long(weight), s = num_create_from_long(order);
    number_t n = count == SIZE_MAX ? NUM_INF : num_create_from_long((long)count);
    return number_scope_result(&scope, num_lambert_S(a, q, z, r, s, n));
}

/* Evaluate a symmetric slope at a doubled budget; acceptance retains the caller's selected precision. */
number_t number_zeta_second_derivative(number_t x)
{
    NUM_SCOPE(scope);
    size_t target = num_get_effective_prec_bits(x);
    if (target < 53)
        target = 53;
    if (target > 32768 || !num_is_finite(x)) {
        errno = EDOM;
        return (number_t){0};
    }
    size_t work = 2 * target + 160;
    number_t argument = num_is_real(x) ? num_as_inexact_real_prec(x, work) : num_as_complex_prec(x, work);
    number_t scale = num_abs(num_sub(argument, NUM_ONE));
    if (!num_is_finite(scale) || num_is_zero(scale))
        return (number_t){0};
    if (num_gt(scale, NUM_ONE))
        scale = NUM_ONE;
    number_t h = num_ldexp(scale, -(int)(work / 3));
    number_t difference = num_sub(num_zetap(num_add(argument, h)), num_zetap(num_sub(argument, h)));
    number_t result = num_div(difference, num_mul_long(h, 2));
    if (!num_is_finite(result) || num_set_prec_bits(&result, target))
        return (number_t){0};
    return number_scope_result(&scope, result);
}

typedef struct {
    number_t mu;
    number_t nu;
    number_t argument;
} lommel_derivative_t;

static number_t lommel_derivative_work(const void *context, size_t precision)
{
    const lommel_derivative_t *source = context;
    NUM_SCOPE(scope);
    number_t mu = num_const_prec(source->mu, precision), nu = num_const_prec(source->nu, precision);
    number_t z = num_const_prec(source->argument, precision);
    number_t exponent = num_add(mu, NUM_ONE);
    number_t denominator = num_mul(num_sub(exponent, nu), num_add(exponent, nu));
    if (!num_is_finite(denominator) || num_is_zero(denominator))
        return (number_t){0};
    if (num_is_zero(z)) {
        number_t real = num_real_part(mu);
        if (num_sign(real) > 0 || num_eq(mu, NUM_NEG_ONE))
            return number_scope_result(&scope, num_clone(NUM_ZERO));
        if (num_is_zero(mu))
            return number_scope_result(&scope, num_inv(denominator));
        return (number_t){0};
    }
    number_t lower[2] = {
        num_ldexp(num_add_long(num_sub(mu, nu), 3), -1),
        num_ldexp(num_add_long(num_add(mu, nu), 3), -1)
    };
    number_t coordinate = num_neg(num_ldexp(num_sqr(z), -2));
    number_t first = num_hypergeometric_pFq(&NUM_ONE, 1, lower, 2, coordinate);
    number_t shifted[2] = {num_add(lower[0], NUM_ONE), num_add(lower[1], NUM_ONE)};
    number_t second = num_hypergeometric_pFq(&NUM_TWO, 1, shifted, 2, coordinate);
    number_t multiplier = num_div(num_sqr(z), num_mul_long(num_mul(lower[0], lower[1]), 2));
    number_t series = num_sub(num_mul(exponent, first), num_mul(multiplier, second));
    number_t result = num_mul(num_div(num_pow(z, mu), denominator), series);
    return number_scope_result(&scope, result);
}

/* Differentiate the defining entire normalised series analytically, then refine its original operands. */
number_t num_lommel_S_derivative_internal(number_t mu, number_t nu, number_t argument)
{
    if (!num_is_finite(mu) || !num_is_finite(nu) || !num_is_finite(argument)) {
        errno = EDOM;
        return (number_t){0};
    }
    const number_t originals[] = {mu, nu, argument};
    size_t bits = number_working_precision(originals, 3);
    lommel_derivative_t request = {mu, nu, argument};
    return num_refine_math_guarded(&request, bits, 128, lommel_derivative_work);
}
