/**
 * @file number_hurwitz_inverse.c
 * @brief Original-source dispatch for monotone Hurwitz inverses and inverse Riemann-zeta derivative.
 *
 * Borrowed original real components remain live throughout native inverse work. The greater stored input
 * budget governs the answer; the native finite engine escapes its accepted owner before publication.
 * Real-valued Cartesian arguments preserve their container without exposing component representations.
 */
#include <errno.h>
#include <stdbool.h>
#include <stddef.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_INVERSE_INTERNAL_ACCESS
#include "number_inverse.h"
#define MARS_NUMBER_HURWITZ_INVERSE_INTERNAL_ACCESS
#include "number_hurwitz_inverse.h"

typedef struct {
    int target_sign;
    bool strict_parameter, target_above_one_at_one;
} domain_t;

static const domain_t domains[NUMBER_INVERSE_ZETA_COUNT] = {
    [NUMBER_INVERSE_HURWITZ_SHIFT]    = { 1, true,  false},
    [NUMBER_INVERSE_HURWITZ_EXPONENT] = { 1, false, true },
    [NUMBER_INVERSE_ZETA_DERIVATIVE]  = {-1, false, false},
};

static number_t inverse(number_t target, number_t parameter, number_zeta_inverse_kind_t kind)
{
    if (!num_is_valid(target) || !num_is_valid(parameter)) { errno = EINVAL; return (number_t){0}; }
    if (num_is_finite(target) && num_is_finite(parameter) &&
        (!num_is_real(target) || !num_is_real(parameter))) {
        static const number_inverse_kind_t continuations[NUMBER_INVERSE_ZETA_COUNT] = {
            [NUMBER_INVERSE_HURWITZ_SHIFT] = NUMBER_INVERSE_HURWITZ_A,
            [NUMBER_INVERSE_HURWITZ_EXPONENT] = NUMBER_INVERSE_HURWITZ_S,
            [NUMBER_INVERSE_ZETA_DERIVATIVE] = NUMBER_INVERSE_ZETA_SLOPE
        };
        size_t bits = num_get_prec_bits(target), other = num_get_prec_bits(parameter);
        if (other > bits) bits = other;
        if (!bits) bits = num_get_default_prec_bits();
        return number_inverse_continued(target, parameter, continuations[kind], bits);
    }
    const domain_t *domain = domains + kind;
    if (!num_is_finite(target) || !num_is_finite(parameter) || !num_is_real(target) || !num_is_real(parameter) ||
        num_sign(target) != domain->target_sign ||
        (domain->strict_parameter ? !num_gt(parameter, NUM_ONE) : !num_ge(parameter, NUM_ONE)) ||
        (domain->target_above_one_at_one && num_eq(parameter, NUM_ONE) && !num_gt(target, NUM_ONE))) {
        errno = EDOM; return (number_t){0};
    }
    size_t precision = num_get_prec_bits(target), other = num_get_prec_bits(parameter);
    if (other > precision) precision = other;
    if (!precision) precision = num_get_default_prec_bits();
    if (precision > 8192) { errno = ERANGE; return (number_t){0}; }
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    number_t y = num_real_part(target), fixed = num_real_part(parameter);
    if (!num_is_valid(y) || !num_is_valid(fixed)) return (number_t){0};
    numr_t original_y = num_real_borrow(y), original_fixed = num_real_borrow(fixed);
    numf_t *root = numf_hurwitz_inverse(&original_y, &original_fixed, kind, precision);
    number_t result = num_float_publish(root);
    bool cartesian = num_backend_of(&target)->kind == NUMBER_COMPLEX ||
                     num_backend_of(&parameter)->kind == NUMBER_COMPLEX;
    if (num_is_valid(result) && cartesian) {
        number_t imaginary = num_float_publish(numf_small(0, precision));
        result = num_is_valid(imaginary) ? num_create_from_parts(result, imaginary) : (number_t){0};
    }
    return number_scope_result(&scope, result);
}

/* Recover the unique positive shift while borrowing both original real inputs unchanged. */
number_t num_invzetah_a(number_t target, number_t exponent)
{
    return inverse(target, exponent, NUMBER_INVERSE_HURWITZ_SHIFT);
}

/* Recover the unique exponent above one on the fixed-shift positive monotone branch. */
number_t num_invzetah_s(number_t target, number_t shift)
{
    return inverse(target, shift, NUMBER_INVERSE_HURWITZ_EXPONENT);
}

/* Recover the positive real inverse derivative without exposing the private fixed shift. */
number_t num_zetapinv(const number_t target)
{
    return inverse(target, NUM_ONE, NUMBER_INVERSE_ZETA_DERIVATIVE);
}
