/**
 * @file numf_hyperbolic.c
 * @brief Native hyperbolic functions and their inverses.
 *
 * Near-zero formulas share expm1/log1p rather than subtracting independently rounded unit values.
 * Endpoint-sensitive roots use factored products. Forward/inverse functions occupy the same family
 * dispatch and retain the independent finite arithmetic and guarded working-precision policy.
 */
#include <errno.h>

#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

/* Positive exact inputs already within the working budget can be borrowed. Only changed signs or
 * reduced budgets create an owner; callers keep that owner separate from the read-only operand. */
static const numf_t *magnitude_operand(const numf_t *x, bool negative, size_t p, numf_t **owned)
{
    if (!negative && numf_precision(x) <= p)
        return x;
    *owned = numf_scaled(x, 0, negative, p);
    return *owned;
}

/* Shared expm1 keeps the small sine accurate while avoiding a second exponential for cosine. */
bool numf_sinhcosh_work(const numf_t *x, size_t p, numf_t **sine, numf_t **cosine)
{
    __int128 top = numf_top(x);
    if (top >= -16 && top <= 0)
        return numf_series_pair(x, p, true, sine, cosine);
    if (top > 0) {
        /* Keep the exact captured operand on the bounded grid through all doublings. The caller
         * owns any uncertainty in an earlier original-source capture; an ambiguous grid declines. */
        if (p >= 32 && p <= 256 && top <= 3) {
            int bounded = numf_moderate_pair_work(x, true, p, sine, cosine);
            if (bounded)
                return bounded > 0;
        }
        int scaled = numf_series_binary_pair(x, p, true, sine, cosine);
        if (scaled)
            return scaled > 0;
    }
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return false;
    numf_t *v[7] = {0};
    const numf_t *magnitude = magnitude_operand(x, view.negative, p, v);
    numf_t *s = NULL, *c = NULL;
    if (magnitude && numf_replace(&v[1], numf_explog_work(NUMF_EXPM1, magnitude, p)) &&
        numf_replace(&v[2], numf_with_long(v[1], 1, NUMF_ADD, p)) &&
        numf_replace(&v[3], numf_binary(v[1], v[2], NUMF_DIVIDE, p)) &&
        numf_replace(&v[4], numf_binary(v[1], v[3], NUMF_ADD, p)) &&
        numf_replace(&v[5], numf_binary(v[1], v[3], NUMF_SUBTRACT, p)) &&
        numf_replace(&v[6], numf_with_long(v[5], 2, NUMF_ADD, p))) {
        s = numf_take_scaled(v + 4, -1, view.negative);
        c = numf_take_scaled(v + 6, -1, false);
    }
    numf_clear(v, 7);
    if (!s || !c) {
        numf_free(s);
        numf_free(c);
        return false;
    }
    *sine = s;
    *cosine = c;
    return true;
}

static numf_t *hyperbolic_sine(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    /* On a large negative source, expm1 rounds to -1 and destroys the later denominator.
     * Evaluate the positive magnitude and apply odd symmetry only to the final finite owner. */
    numf_t *owned = NULL;
    const numf_t *magnitude = magnitude_operand(x, view.negative, p, &owned);
    numf_t *v[4] = {magnitude ? numf_explog_work(NUMF_EXPM1, magnitude, p) : NULL};
    numf_t *result = NULL;
    if (v[0] && numf_replace(&v[1], numf_with_long(v[0], 1, NUMF_ADD, p)) &&
        numf_replace(&v[2], numf_binary(v[0], v[1], NUMF_DIVIDE, p)) &&
        numf_replace(&v[3], numf_binary(v[0], v[2], NUMF_ADD, p)))
        result = numf_take_scaled(v + 3, -1, view.negative);
    numf_clear(v, 4);
    numf_free(owned);
    return result;
}

static numf_t *hyperbolic_cosine(const numf_t *x, size_t p)
{
    numf_t *v[4] = {numf_explog_work(NUMF_EXP, x, p), numf_small(1, p)};
    numf_t *result = NULL;
    if (v[0] && v[1] && numf_replace(&v[2], numf_binary(v[1], v[0], NUMF_DIVIDE, p)) &&
        numf_replace(&v[3], numf_binary(v[0], v[2], NUMF_ADD, p)))
        result = numf_take_scaled(v + 3, -1, false);
    numf_clear(v, 4);
    return result;
}

static numf_t *hyperbolic_tangent(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    numf_t *v[5] = {NULL, numf_small((long)p + 2, p)};
    const numf_t *magnitude = magnitude_operand(x, view.negative, p, v);
    numf_t *result = NULL;
    if (!magnitude || !v[1])
        goto finish;
    /* For x > p+2, 1-tanh(x) < 2*exp(-2x) is below half an ulp at one. */
    if (numf_order(magnitude, v[1]) > 0) {
        result = numf_small(view.negative ? -1 : 1, p);
        goto finish;
    }
    if (numf_replace(&v[2], numf_scaled(magnitude, 1, false, p)) &&
        numf_replace(&v[2], numf_explog_work(NUMF_EXPM1, v[2], p)) &&
        numf_replace(&v[3], numf_with_long(v[2], 2, NUMF_ADD, p)) &&
        numf_replace(&v[4], numf_binary(v[2], v[3], NUMF_DIVIDE, p)))
        result = numf_take_scaled(v + 4, 0, view.negative);
finish:
    numf_clear(v, 5);
    return result;
}

static numf_t *inverse_hyperbolic_sine(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    numf_t *v[6] = {0};
    const numf_t *magnitude = magnitude_operand(x, view.negative, p, v);
    numf_t *result = NULL;
    if (!magnitude) goto finish;
    numf_view_t coordinate;
    uint64_t word = 1;
    numf_view_t unit = {.words = &word, .count = 1};
    if (!numf_borrow(magnitude, &coordinate)) goto finish;
    int exact_norm = numf_hypot_bounded_views(&coordinate, &unit, p, &v[2]);
    if (exact_norm < 0) goto finish;
    if (!exact_norm &&
        (!numf_replace(&v[1], numf_binary(magnitude, magnitude, NUMF_MULTIPLY, p)) ||
         !numf_replace(&v[2], numf_with_long(v[1], 1, NUMF_ADD, p)) ||
         !numf_replace(&v[2], numf_sqrt(v[2], p))))
        goto finish;
    /* For |x| >= 1/4, log(|x|+sqrt(1+x*x)) has a result bounded away from zero.
     * Its positive sum avoids the additional quotient and log1p reconstruction. */
    if (numf_top(magnitude) >= -1) {
        if (numf_replace(&v[3], numf_binary(magnitude, v[2], NUMF_ADD, p)))
            v[5] = numf_explog_work(NUMF_LOG, v[3], p);
    } else if ((v[1] || numf_replace(&v[1], numf_binary(magnitude, magnitude, NUMF_MULTIPLY, p))) &&
               numf_replace(&v[2], numf_with_long(v[2], 1, NUMF_ADD, p)) &&
               numf_replace(&v[3], numf_binary(v[1], v[2], NUMF_DIVIDE, p)) &&
               numf_replace(&v[4], numf_binary(magnitude, v[3], NUMF_ADD, p)))
        v[5] = numf_explog_work(NUMF_LOG1P, v[4], p);
    if (v[5])
        result = numf_take_scaled(v + 5, 0, view.negative);
finish:
    numf_clear(v, 6);
    return result;
}

static numf_t *inverse_hyperbolic_cosine(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    /* At x>=9/8, x*x-1 retains a relative condition below5 and the logarithm's argument
     * exceeds3/2. One square and offset replace the two endpoint offsets and their product.
     * The top-word comparison is exact even when source precision exceeds the working budget. */
    bool direct = false;
    if (view.count && !view.negative) {
        unsigned shift = (unsigned)__builtin_clzll(view.words[view.count - 1]);
        __int128 top = (__int128)view.scale + view.count * 64 - shift;
        uint64_t leading = view.words[view.count - 1] << shift;
        if (shift && view.count > 1)
            leading |= view.words[view.count - 2] >> (64 - shift);
        direct = top > 1 || (top == 1 && leading >= UINT64_C(0x9000000000000000));
    }
    if (direct) {
        numf_t *v[4] = {numf_binary(x, x, NUMF_MULTIPLY, p)}, *result = NULL;
        if (v[0] && numf_replace(v + 1, numf_with_long(v[0], -1, NUMF_ADD, p)) &&
            numf_replace(v + 2, numf_sqrt(v[1], p)) &&
            numf_replace(v + 3, numf_binary(x, v[2], NUMF_ADD, p)))
            result = numf_explog_work(NUMF_LOG, v[3], p);
        numf_clear(v, 4);
        return result;
    }
    numf_t *v[6] = {numf_with_long(x, -1, NUMF_ADD, p), numf_with_long(x, 1, NUMF_ADD, p)};
    numf_t *result = NULL;
    if (v[0] && v[1] && numf_replace(&v[2], numf_binary(v[0], v[1], NUMF_MULTIPLY, p)) &&
        numf_replace(&v[3], numf_sqrt(v[2], p))) {
        if (numf_replace(&v[4], numf_binary(v[0], v[3], NUMF_ADD, p)))
            result = numf_explog_work(NUMF_LOG1P, v[4], p);
    }
    numf_clear(v, 6);
    return result;
}

static numf_t *inverse_hyperbolic_tangent(const numf_t *x, size_t p)
{
    __int128 top = numf_top(x);
    if (top < -16) {
        numf_t *twice = numf_log_series(x, p);
        numf_t *result = numf_scaled_take(twice, -1, false);
        return result;
    }
    if (top <= -2)
        return numf_series_work(NUMF_SERIES_ATANH, x, p);
    numf_t *v[4] = {numf_with_long(x, 1, NUMF_ADD, p),
                    numf_scaled(x, 0, true, numf_precision(x))};
    numf_t *result = NULL;
    /* One logarithm of a positive ratio avoids evaluating log1p twice at either endpoint. */
    if (v[0] && v[1] && numf_replace(&v[1], numf_with_long(v[1], 1, NUMF_ADD, p)) &&
        numf_replace(&v[2], numf_binary(v[0], v[1], NUMF_DIVIDE, p)) &&
        numf_replace(&v[3], numf_explog_work(NUMF_LOG, v[2], p)))
        result = numf_take_scaled(v + 3, -1, false);
    numf_clear(v, 4);
    return result;
}

/* On 1/4 <= |x| < 1, |log((1+x)/(1-x))| >= log(5/3) > 1/2, so division/logarithm errors cannot
 * be amplified by a near-zero output. Exact dyadic endpoint subtraction is rounded only once.
 * In log's centred mantissa, |(m-1)/(m+1)| <= 1/5. Its guarded fixed-point series has error
 * below one working ulp when |z| >= 2^-16; its grouped wide evaluator retains the same seed
 * bound. The smaller-z recurrence has fewer than p/16+4 terms and relative error below 32*p*u.
 * Wide AGM reconstruction has its own internal guard budget before returning here. The guarded ln(2)
 * cache, exponent product and final addition contribute less than 16*p*u, including cancellation with the
 * reduced mantissa. Allowing the larger conversion from absolute logarithm error gives a complete
 * formula bound below 512*p*u; 1024*p working ulps cover it. */
int numf_atanh_enclosed(const numf_t *x, size_t precision, numf_t **result)
{
    __int128 top = numf_top(x);
    if (top < -1 || top > 0)
        return 0;
    unsigned extra = 64u - (unsigned)__builtin_clzll(precision);
    size_t working = precision + extra + 32;
    if (!num_precision_valid(working)) {
        errno = EOVERFLOW;
        return -1;
    }
    unsigned radius = 64u - (unsigned)__builtin_clzll(working) + 10;
    numf_t *approximation = inverse_hyperbolic_tangent(x, working);
    if (!approximation)
        return -1;
    int status = numf_round_relative(approximation, radius, precision, result);
    numf_free(approximation);
    return status;
}

static numf_t *reciprocal(const numf_t *x, size_t p, numf_math_t op)
{
    numf_t *denominator = numf_hyperbolic_work(op, x, p), *one = numf_small(1, p);
    numf_t *result = denominator && one ? numf_binary(one, denominator, NUMF_DIVIDE, p) : NULL;
    numf_free(denominator);
    numf_free(one);
    return result;
}

static numf_t *hyperbolic_secant(const numf_t *x, size_t p) { return reciprocal(x, p, NUMF_COSH); }
static numf_t *hyperbolic_cosecant(const numf_t *x, size_t p) { return reciprocal(x, p, NUMF_SINH); }
static numf_t *hyperbolic_cotangent(const numf_t *x, size_t p) { return reciprocal(x, p, NUMF_TANH); }

/* Inverses share their forward family's numerical workspace and dispatch convention. */
static numf_t *inverse_reciprocal(const numf_t *x, size_t p, numf_math_t operation)
{
    numf_t *one = numf_small(1, p);
    numf_t *argument = one ? numf_binary(one, x, NUMF_DIVIDE, p) : NULL;
    numf_t *result = argument ? numf_hyperbolic_work(operation, argument, p) : NULL;
    numf_free(argument);
    numf_free(one);
    return result;
}

/* asech(x)=log((1+sqrt(1-x*x))/x). Factoring the root retains the original distance
 * from one; near that endpoint, log1p((sqrt((1-x)*(1+x))+(1-x))/x) also retains the
 * small answer. Both positive forms require one root, without rebuilding a second root inside asinh.
 * For x<1/2, the ordinary logarithm has an argument above 2+sqrt(3), avoiding log1p's extra offset.
 * Both endpoint offsets share the original decoded view and a borrowed exact unit. */
static numf_t *inverse_secant(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow_prec(x, p, &view))
        return NULL;
    if (!view.count || view.negative) {
        errno = EDOM;
        return NULL;
    }
    uint64_t word = 1;
    numf_view_t unit = {.words = &word, .count = 1};
    numf_t *v[6] = {numf_binary_views(&unit, &view, NUMF_SUBTRACT, p),
                    numf_binary_views(&view, &unit, NUMF_ADD, p)};
    numf_t *result = NULL;
    if (v[0] && v[1] && numf_replace(v + 2, numf_binary(v[0], v[1], NUMF_MULTIPLY, p)) &&
        numf_replace(v + 3, numf_sqrt(v[2], p))) {
        bool separated = numf_top(x) <= -1;
        numf_t *numerator = separated ? numf_with_long(v[3], 1, NUMF_ADD, p) :
                                       numf_binary(v[3], v[0], NUMF_ADD, p);
        if (numf_replace(v + 4, numerator) &&
            numf_replace(v + 5, numf_binary(v[4], x, NUMF_DIVIDE, p)))
            result = numf_explog_work(separated ? NUMF_LOG : NUMF_LOG1P, v[5], p);
    }
    numf_clear(v, 6);
    return result;
}

static numf_t *inverse_cosecant(const numf_t *x, size_t p) { return inverse_reciprocal(x, p, NUMF_ASINH); }

/* log1p(2/(|x|-1))/2 preserves both a small answer and a small endpoint distance. */
static numf_t *inverse_cotangent(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    numf_t *v[5] = {view.negative ? numf_scaled(x, 0, true, numf_precision(x)) : NULL};
    const numf_t *magnitude = view.negative ? v[0] : x;
    numf_t *result = NULL;
    if (!magnitude || !numf_replace(v + 1, numf_with_long(magnitude, -1, NUMF_ADD, p)))
        goto finish;
    numf_view_t distance;
    if (!numf_borrow(v[1], &distance))
        goto finish;
    if (!distance.count || distance.negative) {
        errno = EDOM;
        goto finish;
    }
    if (numf_replace(v + 2, numf_small(2, p)) &&
        numf_replace(v + 3, numf_binary(v[2], v[1], NUMF_DIVIDE, p)) &&
        numf_replace(v + 4, numf_explog_work(NUMF_LOG1P, v[3], p)))
        result = numf_take_scaled(v + 4, -1, view.negative);
finish:
    numf_clear(v, 5);
    return result;
}

/* Reciprocal and inverse functions share the ordinary hyperbolic-family dispatch. */
numf_t *numf_hyperbolic_work(numf_math_t op, const numf_t *x, size_t p)
{
    static numf_t *(*const functions[NUMF_MATH_COUNT])(const numf_t *, size_t) = {
        [NUMF_SINH]    = hyperbolic_sine,
        [NUMF_COSH]    = hyperbolic_cosine,
        [NUMF_TANH]    = hyperbolic_tangent,
        [NUMF_ASINH]   = inverse_hyperbolic_sine,
        [NUMF_ACOSH]   = inverse_hyperbolic_cosine,
        [NUMF_ATANH]   = inverse_hyperbolic_tangent,
        [NUMF_SECH]    = hyperbolic_secant,
        [NUMF_COSECH]  = hyperbolic_cosecant,
        [NUMF_COTH]    = hyperbolic_cotangent,
        [NUMF_ASECH]   = inverse_secant,
        [NUMF_ACOSECH] = inverse_cosecant,
        [NUMF_ACOTH]   = inverse_cotangent,
    };
    return functions[op](x, p);
}
