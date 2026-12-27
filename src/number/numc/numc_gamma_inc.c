/**
 * @file numc_gamma_inc.c
 * @brief Native principal incomplete-Gamma continuation with independent real-only components.
 *
 * Defining series are selected by the coordinate half-plane, avoiding unnecessary exponential
 * cancellation. Upper tails also have a direct continued fraction. Positive integer shapes use a
 * finite polynomial; non-positive integers use principal E1 and downward recurrence. Exact original
 * polynomial zeros and half-integral cut phases are resolved structurally. A bounded positive-shape
 * rectangle uses component error endpoints and a short integer-grid series; other Cartesian answers
 * retain experimental widened rounded agreement, with source-scale and cancellation guards. Only
 * the completed Numr pair escapes the workspace; no reference library supplies numerical digits.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    numf_t *part[2];
} gamma_inc_pair_t;

typedef struct {
    const numr_t *sources;
    int twice_shape;
    numf_gamma_inc_kind_t kind;
    size_t precision;
    bool real_shape;
    bool real_coordinate;
    bool enclosed;
} gamma_inc_request_t;

typedef struct {
    gamma_inc_pair_t value;
    __int128 peak;
    __int128 allowance;
    unsigned zero_mask;
    bool final;
} gamma_inc_work_t;

static unsigned length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static __int128 larger(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

/* The shared Gamma proof has P=bits+bit_length(bits+8)+6 and allowance40+3*bits,
 * bits=bit_length(q+1024). Sixteen further bits cover exponentiation, Cartesian products,
 * the logarithmic prefactor and addition of complete/incomplete tails in this rectangle. */
static unsigned gamma_allowance(size_t working)
{
    unsigned bits = length(working + 1024);
    return 4 * bits + length(bits + 8) + 62;
}

static void clear(gamma_inc_pair_t *value)
{
    numf_clear(value->part, 2);
}

static bool valid(const gamma_inc_pair_t *value)
{
    return value->part[0] && value->part[1];
}

static bool replace(gamma_inc_pair_t *value, gamma_inc_pair_t next)
{
    if (!valid(&next)) {
        clear(&next);
        return false;
    }
    clear(value);
    *value = next;
    return true;
}

static __int128 top(const gamma_inc_pair_t *value)
{
    return larger(numf_top(value->part[0]), numf_top(value->part[1]));
}

static gamma_inc_pair_t small(long real, size_t working)
{
    return (gamma_inc_pair_t){{numf_small(real, working), numf_small(0, working)}};
}

static gamma_inc_pair_t shifted(const gamma_inc_pair_t *source, long real, size_t working)
{
    return (gamma_inc_pair_t){{numf_with_long(source->part[0], real, NUMF_ADD, working),
                               numf_with_precision(source->part[1], working)}};
}

static gamma_inc_pair_t scaled(const gamma_inc_pair_t *source, bool negative, size_t working)
{
    return (gamma_inc_pair_t){{numf_scaled(source->part[0], 0, negative, working),
                               numf_scaled(source->part[1], 0, negative, working)}};
}

static gamma_inc_pair_t binary(const gamma_inc_pair_t *left, const gamma_inc_pair_t *right,
                                numf_operation_t operation, size_t working)
{
    return (gamma_inc_pair_t){{numf_binary(left->part[0], right->part[0], operation, working),
                               numf_binary(left->part[1], right->part[1], operation, working)}};
}

static gamma_inc_pair_t product(const gamma_inc_pair_t *left, const gamma_inc_pair_t *right, size_t working)
{
    gamma_inc_pair_t result = {0};
    const numf_t *a[] = {left->part[0], left->part[1]}, *b[] = {right->part[0], right->part[1]};
    numc_product_work_parts(a, b, working, result.part);
    return result;
}

static gamma_inc_pair_t quotient(const gamma_inc_pair_t *left, const gamma_inc_pair_t *right, size_t working)
{
    gamma_inc_pair_t result = {0};
    const numf_t *a[] = {left->part[0], left->part[1]}, *b[] = {right->part[0], right->part[1]};
    numc_quotient_work_parts(a, b, working, result.part);
    return result;
}

static gamma_inc_pair_t with_long(const gamma_inc_pair_t *source, long value,
                                   numf_operation_t operation, size_t working)
{
    return (gamma_inc_pair_t){{numf_with_long(source->part[0], value, operation, working),
                               numf_with_long(source->part[1], value, operation, working)}};
}

static gamma_inc_pair_t elementary(const gamma_inc_pair_t *source, numf_math_t operation, size_t working)
{
    gamma_inc_pair_t result = {0};
    numc_elementary_work_parts(source->part[0], source->part[1], operation, working,
                                result.part, result.part + 1);
    return result;
}

static bool positive_real(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && view.count && !view.negative;
}

static bool real(const gamma_inc_pair_t *value)
{
    return numf_top(value->part[1]) == INT64_MIN;
}

/* Real Gamma signs are applied exactly; introducing an artificial pi phase would spoil real cut identities. */
static bool logarithmic_gamma(const gamma_inc_pair_t *a, size_t working,
                               gamma_inc_pair_t *result, bool *negative)
{
    *negative = false;
    if (real(a)) {
        __int128 error;
        result->part[0] = numf_lgamma_value_work(a->part[0], working, negative, &error);
        result->part[1] = result->part[0] ? numf_small(0, working) : NULL;
        return valid(result);
    }
    return numc_lgamma_work_parts(a->part[0], a->part[1], working, result->part);
}

static gamma_inc_pair_t complete_gamma(const gamma_inc_pair_t *a, size_t working)
{
    gamma_inc_pair_t result = {0}, logarithm = {0};
    if (real(a)) {
        __int128 error;
        result.part[0] = numf_gamma_value_work(a->part[0], working, &error);
        result.part[1] = result.part[0] ? numf_small(0, working) : NULL;
    } else {
        bool negative = false;
        if (logarithmic_gamma(a, working, &logarithm, &negative))
            result = elementary(&logarithm, NUMF_EXP, working);
        clear(&logarithm);
    }
    return result;
}

/* A half-integral original shape gives an exact quadrant on a real negative coordinate. */
static bool prefactor(const gamma_inc_pair_t *a, const gamma_inc_pair_t *z, int twice_shape,
                        bool omit_exponential, bool normalised, size_t working,
                        gamma_inc_pair_t *result, __int128 *allowance)
{
    gamma_inc_pair_t logarithm = {0}, exponent = {0}, normalisation = {0};
    numf_view_t coordinate, side;
    bool axis = real(a) && real(z) && twice_shape != INT_MIN &&
        numf_borrow(z->part[0], &coordinate) && coordinate.count && coordinate.negative;
    bool negative_gamma = false, ok = false;
    if (axis) {
        numf_t *magnitude = numf_scaled(z->part[0], 0, true, working + 32);
        logarithm.part[0] = magnitude ? numf_eval_work(NUMF_LOG, magnitude, working) : NULL;
        logarithm.part[1] = logarithm.part[0] ? numf_small(0, working) : NULL;
        numf_free(magnitude);
    } else
        logarithm = elementary(z, NUMF_LOG, working);
    if (!valid(&logarithm))
        goto finish;
    exponent = product(a, &logarithm, working);
    if (!valid(&exponent))
        goto finish;
    *allowance = larger(0, larger(top(a), top(&exponent))) + 40 + 2 * length(working);
    if (!omit_exponential && !replace(&exponent, binary(&exponent, z, NUMF_SUBTRACT, working)))
        goto finish;
    if (normalised) {
        if (!logarithmic_gamma(a, working, &normalisation, &negative_gamma) ||
            !replace(&exponent, binary(&exponent, &normalisation, NUMF_SUBTRACT, working)))
            goto finish;
        *allowance = larger(*allowance, larger(0, top(&normalisation)) + 48 + 3 * length(working));
    }
    if (axis) {
        numf_t *magnitude = numf_eval_work(NUMF_EXP, exponent.part[0], working);
        if (!magnitude || !numf_borrow(z->part[1], &side)) {
            numf_free(magnitude);
            goto finish;
        }
        unsigned quadrant = (unsigned)((twice_shape % 4 + 4) % 4);
        if (side.negative && (quadrant & 1))
            quadrant = 4 - quadrant;
        unsigned component = quadrant & 1;
        bool negative = quadrant >= 2;
        result->part[component] = numf_scaled_take(magnitude, 0, negative != negative_gamma);
        result->part[component ^ 1] = numf_small(0, working);
    } else {
        *result = elementary(&exponent, NUMF_EXP, working);
        if (negative_gamma && valid(result) && !replace(result, scaled(result, true, working)))
            goto finish;
    }
    ok = valid(result);
finish:
    clear(&logarithm);
    clear(&exponent);
    clear(&normalisation);
    if (!ok)
        clear(result);
    return ok;
}

/* Re(a+n)>0 supplies monotone lower bounds for all later Pochhammer denominators. The alternate
 * series has a separate factorial ratio and is selected in the negative coordinate half-plane. */
static int series(const gamma_inc_pair_t *a, const gamma_inc_pair_t *z, bool alternate,
                    size_t working, gamma_inc_pair_t *result, __int128 *allowance)
{
    gamma_inc_pair_t one = small(1, working), term = {0}, sum = {0}, power = {0}, denominator = {0};
    gamma_inc_pair_t negative = {0}, next = {0};
    numf_t *radius = NULL, *gap = NULL;
    int status = -1;
    if (!valid(&one))
        goto finish;
    term = quotient(&one, a, working);
    if (!valid(&term))
        goto finish;
    sum = shifted(&term, 0, working);
    power = alternate ? small(1, working) : (gamma_inc_pair_t){0};
    negative = alternate ? scaled(z, true, working) : (gamma_inc_pair_t){0};
    uint64_t unit = 1;
    __int128 radius_scale = top(z) + 2;
    if (radius_scale < INT64_MIN || radius_scale > INT64_MAX) {
        errno = ERANGE;
        goto finish;
    }
    radius = numf_from_words(&unit, 1, (int64_t)radius_scale, false, working + 32);
    if (!valid(&sum) || !radius || (alternate && (!valid(&power) || !valid(&negative))))
        goto finish;
    __int128 peak = top(&term), minimum = top(a);
    for (size_t index = 1; index <= 200000; ++index) {
        denominator = shifted(a, (long)index, working + 32);
        if (!valid(&denominator))
            goto finish;
        __int128 denominator_top = top(&denominator);
        if (denominator_top == INT64_MIN || (__int128)working <= top(a) - denominator_top + 8) {
            status = 0;
            goto finish;
        }
        if (denominator_top < minimum)
            minimum = denominator_top;
        if (alternate) {
            if (!replace(&power, product(&power, &negative, working)) ||
                !replace(&power, with_long(&power, (long)index, NUMF_DIVIDE, working)))
                goto finish;
            next = quotient(&power, &denominator, working);
        } else {
            next = product(&term, z, working);
            if (valid(&next) && !replace(&next, quotient(&next, &denominator, working)))
                goto finish;
        }
        if (!replace(&term, next))
            goto finish;
        next = (gamma_inc_pair_t){0};
        peak = larger(peak, top(&term));
        if (!replace(&sum, binary(&sum, &term, NUMF_ADD, working)))
            goto finish;
        __int128 sum_top = top(&sum), term_top = top(&term);
        if (sum_top != INT64_MIN && term_top + 16 < sum_top - (__int128)working + 64 &&
            positive_real(denominator.part[0])) {
            if (alternate) {
                gap = numf_with_long(radius, -2, NUMF_MULTIPLY, working + 32);
                if (gap && !numf_replace(&gap,
                        numf_with_long(gap, (long)index + 1, NUMF_ADD, working + 32)))
                    goto finish;
            } else {
                gap = numf_with_long(denominator.part[0], 1, NUMF_ADD, working + 32);
                if (gap && !numf_replace(&gap, numf_binary(gap, radius, NUMF_SUBTRACT, working + 32)))
                    goto finish;
            }
            if (!gap)
                goto finish;
            __int128 gap_top = numf_top(gap);
            bool separated = positive_real(gap) && (__int128)working >
                larger(top(a), top(z)) - gap_top + 8;
            __int128 tail = term_top + numf_top(radius) - gap_top + 6;
            numf_free(gap);
            gap = NULL;
            if (separated && tail < sum_top - (__int128)working - 8) {
                *allowance = larger(0, peak - sum_top) + larger(0, top(a) - minimum) +
                             40 + 3 * length(index + 1);
                *result = sum;
                sum = (gamma_inc_pair_t){0};
                status = 1;
                goto finish;
            }
        }
        clear(&denominator);
    }
    errno = ERANGE;
finish:
    clear(&one);
    clear(&term);
    clear(&sum);
    clear(&power);
    clear(&denominator);
    clear(&negative);
    clear(&next);
    numf_free(radius);
    numf_free(gap);
    return status;
}

static bool fraction(const gamma_inc_pair_t *a, const gamma_inc_pair_t *z, size_t working,
                       gamma_inc_pair_t *result)
{
    gamma_inc_pair_t v[13] = {0};
    enum { BASE, A0, A1, B0, B1, DET, COEFFICIENT, DENOMINATOR, LEFT, RIGHT, NEXT_A, NEXT_B, ANSWER };
    bool ok = false;
    v[BASE] = binary(z, a, NUMF_SUBTRACT, working + 32);
    if (!valid(v + BASE) || !replace(v + BASE, shifted(v + BASE, 1, working + 32)))
        goto finish;
    v[A0] = small(1, working);
    v[A1] = shifted(v + BASE, 0, working);
    v[B0] = small(0, working);
    v[B1] = small(1, working);
    v[DET] = small(1, working);
    if (!valid(v + A0) || !valid(v + A1) || !valid(v + B0) || !valid(v + B1) || !valid(v + DET))
        goto finish;
    for (size_t index = 1; index <= 200000; ++index) {
        v[COEFFICIENT] = shifted(a, -(long)index, working + 32);
        if (!valid(v + COEFFICIENT) ||
            !replace(v + COEFFICIENT, with_long(v + COEFFICIENT, (long)index, NUMF_MULTIPLY, working)))
            goto finish;
        v[DENOMINATOR] = shifted(v + BASE, 2 * (long)index, working);
        if (!valid(v + DENOMINATOR) || !replace(v + DET, product(v + DET, v + COEFFICIENT, working)))
            goto finish;
        v[LEFT] = product(v + DENOMINATOR, v + A1, working);
        v[RIGHT] = product(v + COEFFICIENT, v + A0, working);
        if (valid(v + LEFT) && valid(v + RIGHT))
            v[NEXT_A] = binary(v + LEFT, v + RIGHT, NUMF_ADD, working);
        clear(v + LEFT);
        clear(v + RIGHT);
        v[LEFT] = product(v + DENOMINATOR, v + B1, working);
        v[RIGHT] = product(v + COEFFICIENT, v + B0, working);
        if (valid(v + LEFT) && valid(v + RIGHT))
            v[NEXT_B] = binary(v + LEFT, v + RIGHT, NUMF_ADD, working);
        clear(v + LEFT);
        clear(v + RIGHT);
        if (!valid(v + NEXT_A) || !valid(v + NEXT_B))
            goto finish;
        __int128 delta = top(v + DET) - top(v + A1) - top(v + NEXT_B) + 8;
        if (top(v + NEXT_A) != INT64_MIN && top(v + NEXT_B) != INT64_MIN &&
            (top(v + DET) == INT64_MIN || (index >= 4 && delta < -(__int128)working - 16))) {
            v[ANSWER] = quotient(v + NEXT_B, v + NEXT_A, working);
            if (!valid(v + ANSWER))
                goto finish;
            *result = v[ANSWER];
            v[ANSWER] = (gamma_inc_pair_t){0};
            ok = true;
            goto finish;
        }
        clear(v + A0);
        v[A0] = v[A1];
        v[A1] = v[NEXT_A];
        v[NEXT_A] = (gamma_inc_pair_t){0};
        clear(v + B0);
        v[B0] = v[B1];
        v[B1] = v[NEXT_B];
        v[NEXT_B] = (gamma_inc_pair_t){0};
        clear(v + COEFFICIENT);
        clear(v + DENOMINATOR);
    }
    errno = ERANGE;
finish:
    for (unsigned index = 0; index < sizeof(v) / sizeof(*v); ++index)
        clear(v + index);
    return ok;
}

/* All factorials through63! fit512 significant bits. Retain every bit before a complement. */
static numf_t *integer_gamma(unsigned shape, bool regularised)
{
    if (regularised)
        return numf_small(1, 512);
    number_t factorial = num_factorial(shape - 1);
    numf_t *value = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, 512) : NULL;
    num_destroy(&factorial);
    return value;
}

/* A tiny real tail can decide a factorial midpoint even when its imaginary component is much larger.
 * Compare both one-sided roundings of the exact constant; an unresolved tail sign forces refinement.
 * This never accepts a rounded working zero as an exact mathematical zero. */
static int integer_complement(const gamma_inc_request_t *request, unsigned shape, size_t working,
                                 gamma_inc_work_t *value)
{
    numf_t *constant = integer_gamma(shape, request->kind >= NUMF_GAMMA_INC_P);
    numf_t *real_result = NULL, *above = NULL, *below = NULL, *imaginary = NULL;
    numf_view_t exact, tail;
    int status = -1;
    if (!constant || !numf_borrow(constant, &exact) || !numf_borrow(value->value.part[0], &tail))
        goto finish;
    __int128 radius = value->peak - (__int128)working + value->allowance;
    __int128 real_top = numf_top(value->value.part[0]);
    __int128 threshold = numf_top(constant) - (__int128)request->precision - 2;
    if (exact.scale < threshold)
        threshold = exact.scale;
    bool infinitesimal = larger(real_top + 2, radius + 2) < threshold - 4;
    if (infinitesimal) {
        above = numf_round_tail(exact.words, exact.count, exact.scale, false, request->precision, 1);
        below = numf_round_tail(exact.words, exact.count, exact.scale, false, request->precision, -1);
        if (!above || !below)
            goto finish;
        bool same = numf_same_rounding(above, below);
        if (!same && (!tail.count || real_top <= radius + 4)) {
            status = 0;
            goto finish;
        }
        if (same || tail.negative) {
            real_result = above;
            above = NULL;
        } else {
            real_result = below;
            below = NULL;
        }
    } else
        real_result = numf_binary(constant, value->value.part[0], NUMF_SUBTRACT, working);
    imaginary = numf_scaled(value->value.part[1], 0, true, working);
    if (!real_result || !imaginary)
        goto finish;
    clear(&value->value);
    value->value = (gamma_inc_pair_t){{real_result, imaginary}};
    real_result = NULL;
    imaginary = NULL;
    value->peak = larger(value->peak, numf_top(constant));
    status = 1;
finish:
    numf_free(constant);
    numf_free(real_result);
    numf_free(above);
    numf_free(below);
    numf_free(imaginary);
    return status;
}

static int polynomial(const gamma_inc_request_t *request, const gamma_inc_pair_t *z,
                        unsigned shape, size_t working, gamma_inc_work_t *result)
{
    gamma_inc_pair_t term = small(1, working), sum = small(1, working), negative = {0};
    gamma_inc_pair_t exponential = {0}, value = {0};
    int status = -1;
    if (!valid(&term) || !valid(&sum))
        goto finish;
    __int128 peak = 0;
    for (unsigned index = 1; index < shape; ++index) {
        if (!replace(&term, product(&term, z, working)) ||
            !replace(&term, with_long(&term, index, NUMF_DIVIDE, working)) ||
            !replace(&sum, binary(&sum, &term, NUMF_ADD, working)))
            goto finish;
        peak = larger(peak, top(&term));
    }
    if (top(&sum) == INT64_MIN) {
        int exact = num_gamma_inc_polynomial_zero(request->sources + 2, shape);
        if (exact <= 0) {
            status = exact;
            goto finish;
        }
        if (request->kind == NUMF_GAMMA_INC_LOWER) {
            number_t factorial = num_factorial(shape - 1);
            value.part[0] = num_is_valid(factorial) ?
                numf_from_fraction(factorial, NUM_ONE, request->precision) : NULL;
            value.part[1] = value.part[0] ? numf_small(0, request->precision) : NULL;
            num_destroy(&factorial);
        } else
            value = small(request->kind == NUMF_GAMMA_INC_P ? 1 : 0, request->precision);
        if (!valid(&value))
            goto finish;
        *result = (gamma_inc_work_t){value, top(&value), 0, 3, true};
        value = (gamma_inc_pair_t){0};
        status = 1;
        goto finish;
    }
    __int128 condition = larger(0, peak - top(&sum));
    negative = scaled(z, true, working + 32);
    if (valid(&negative))
        exponential = elementary(&negative, NUMF_EXP, working);
    if (valid(&exponential))
        value = product(&sum, &exponential, working);
    if (!valid(&value))
        goto finish;
    if (request->kind < NUMF_GAMMA_INC_P) {
        numf_t *coefficient = integer_gamma(shape, false);
        if (!coefficient)
            goto finish;
        for (unsigned part = 0; part < 2; ++part) {
            if (!numf_replace(value.part + part,
                    numf_binary(value.part[part], coefficient, NUMF_MULTIPLY, working))) {
                numf_free(coefficient);
                goto finish;
            }
        }
        numf_free(coefficient);
    }
    *result = (gamma_inc_work_t){value, top(&value),
        40 + 3 * length(shape + 1) + larger(0, top(z)) + condition, 0, false};
    value = (gamma_inc_pair_t){0};
    status = request->kind & 1 ? 1 : integer_complement(request, shape, working, result);
finish:
    clear(&term);
    clear(&sum);
    clear(&negative);
    clear(&exponential);
    clear(&value);
    return status;
}

static int negative_integer(const gamma_inc_request_t *request, const gamma_inc_pair_t *z,
                              unsigned count, size_t working, gamma_inc_work_t *result)
{
    gamma_inc_pair_t value = {0}, logarithm = {0}, factor = {0}, exponent = {0};
    __int128 errors[2] = {0};
    int status = -1;
    if (real(z)) {
        numf_t *opposite = numf_scaled(z->part[0], 0, true, working + 32);
        status = opposite ? numf_expint_work(opposite, working, value.part, errors) : -1;
        numf_free(opposite);
        if (status > 0) {
            value.part[0] = numf_scaled_take(value.part[0], 0, true);
            const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working);
            numf_view_t side;
            if (!pi || !numf_borrow(z->part[1], &side))
                goto finish;
            value.part[1] = numf_scaled(pi, 0, !side.negative, working);
            errors[1] = 16 - (__int128)working;
        }
    } else
        status = numc_expint_e1_work_parts(z->part[0], z->part[1], working, value.part, errors);
    if (status <= 0)
        goto finish;
    if (!valid(&value)) {
        status = -1;
        goto finish;
    }
    __int128 allowance = larger(errors[0] - numf_top(value.part[0]),
                                 errors[1] - numf_top(value.part[1])) + working + 8;
    allowance = larger(allowance, 40 + 2 * length(working));
    logarithm = elementary(z, NUMF_LOG, working);
    if (!valid(&logarithm)) {
        status = -1;
        goto finish;
    }
    __int128 peak = top(&value);
    for (unsigned index = 1; index <= count; ++index) {
        gamma_inc_pair_t shape = small(-(long)index, working);
        __int128 power_allowance = 0;
        bool ok = valid(&shape) && prefactor(&shape, z, -2 * (int)index, false, false,
                                             working, &factor, &power_allowance);
        clear(&shape);
        if (!ok || !replace(&value, binary(&value, &factor, NUMF_SUBTRACT, working)) ||
            !replace(&value, with_long(&value, -(long)index, NUMF_DIVIDE, working))) {
            status = -1;
            goto finish;
        }
        allowance = larger(allowance, power_allowance) + 2;
        peak = larger(peak, top(&factor));
        clear(&factor);
    }
    *result = (gamma_inc_work_t){value, larger(peak, top(&value)), allowance, 0, false};
    value = (gamma_inc_pair_t){0};
    status = 1;
finish:
    clear(&value);
    clear(&logarithm);
    clear(&factor);
    clear(&exponent);
    (void)request;
    return status;
}

static int general(const gamma_inc_request_t *request, const gamma_inc_pair_t *a,
                     const gamma_inc_pair_t *z, bool upper_fraction, size_t working,
                     gamma_inc_work_t *result)
{
    gamma_inc_pair_t sum = {0}, factor = {0}, value = {0}, complete = {0};
    numf_view_t coordinate;
    if (!numf_borrow(z->part[0], &coordinate))
        return -1;
    bool alternate = coordinate.negative && coordinate.count && !upper_fraction;
    __int128 sum_allowance = 40 + 4 * length(working), power_allowance = 0;
    int status = -1;
    if (upper_fraction) {
        if (!fraction(a, z, working, &sum))
            goto finish;
    } else {
        __int128 short_error = 0;
        status = !alternate && request->enclosed && request->precision <= 53 && working <= 256 ?
            numc_gamma_inc_series_short(request->sources, sum.part, &short_error) : 0;
        if (status > 0)
            sum_allowance = short_error + (__int128)working - top(&sum) + 4;
        else if (!status)
            status = series(a, z, alternate, working, &sum, &sum_allowance);
        if (status <= 0)
            goto finish;
    }
    status = -1;
    if (!prefactor(a, z, request->twice_shape, alternate, request->kind >= NUMF_GAMMA_INC_P,
                    working, &factor, &power_allowance))
        goto finish;
    value = product(&sum, &factor, working);
    if (!valid(&value))
        goto finish;
    __int128 peak = top(&value);
    unsigned zero_mask = 0;
    if (request->real_shape && request->real_coordinate && alternate &&
        request->twice_shape != INT_MIN && (request->twice_shape & 1))
        zero_mask = 1;
    if (((request->kind & 1) != 0) != upper_fraction) {
        complete = request->kind >= NUMF_GAMMA_INC_P ? small(1, working) : complete_gamma(a, working);
        if (!valid(&complete) || !replace(&value, binary(&complete, &value, NUMF_SUBTRACT, working)))
            goto finish;
        peak = larger(peak, top(&complete));
        zero_mask = 0;
    }
    *result = (gamma_inc_work_t){value, peak, larger(sum_allowance, power_allowance), zero_mask, false};
    value = (gamma_inc_pair_t){0};
    status = 1;
finish:
    clear(&sum);
    clear(&factor);
    clear(&value);
    clear(&complete);
    return status;
}

static int evaluate(const gamma_inc_request_t *request, const gamma_inc_pair_t *a,
                      const gamma_inc_pair_t *z, size_t working, gamma_inc_work_t *result)
{
    if (request->twice_shape > 0 && !(request->twice_shape & 1) && request->twice_shape <= 128) {
        numf_t *absolute_real = NULL;
        numf_view_t view;
        if (numf_borrow(z->part[0], &view))
            absolute_real = numf_scaled(z->part[0], 0, view.negative, 64);
        double trial = absolute_real && numf_borrow(absolute_real, &view) ? numf_trial_value(&view) : 0;
        numf_free(absolute_real);
        bool small_coordinate = trial < .25 && top(z) < -2;
        if (!small_coordinate)
            return polynomial(request, z, (unsigned)request->twice_shape / 2, working, result);
        gamma_inc_request_t lower = *request;
        lower.kind = request->kind >= NUMF_GAMMA_INC_P ? NUMF_GAMMA_INC_P : NUMF_GAMMA_INC_LOWER;
        int status = general(&lower, a, z, false, working, result);
        if (status > 0 && (request->kind & 1))
            status = integer_complement(request, (unsigned)request->twice_shape / 2, working, result);
        return status;
    }
    bool pole = request->real_shape && numr_is_integer(request->sources) && numr_sign(request->sources) <= 0;
    if (pole && request->twice_shape != INT_MIN && request->twice_shape >= -128) {
        int status = negative_integer(request, z, (unsigned)(-request->twice_shape / 2), working, result);
        if (status)
            return status;
    }
    numf_view_t shape_view, coordinate_view;
    if (!numf_borrow(a->part[0], &shape_view) || !numf_borrow(z->part[0], &coordinate_view))
        return -1;
    double shape_real = numf_trial_value(&shape_view), coordinate_real = numf_trial_value(&coordinate_view);
    bool upper = pole || (coordinate_real > fmax(64, .5 * working) + fabs(shape_real) && top(z) > 0);
    return general(request, a, z, upper, working, result);
}

static void *gamma_inc_workspace(void *context)
{
    const gamma_inc_request_t *request = context;
    gamma_inc_pair_t previous = {0};
    numc_t *answer = NULL;
    size_t initial = request->enclosed && request->kind == NUMF_GAMMA_INC_LOWER ?
        64 + length(request->precision + 1) : 96 + 2 * length(request->precision + 1);
    if (request->enclosed && request->kind != NUMF_GAMMA_INC_LOWER)
        initial = gamma_allowance(request->precision + 512) + 32;
    for (unsigned index = 1; index < 4; index += 2) {
        if (numr_is_zero(request->sources + index))
            continue;
        numf_t *probe = numr_float_copy(request->sources + index, 64);
        if (!probe)
            return NULL;
        __int128 exponent = numf_top(probe);
        numf_free(probe);
        if (exponent < -16) {
            __int128 required = 64 - 2 * exponent;
            if (required > 32768) {
                errno = ERANGE;
                return NULL;
            }
            if ((size_t)required > initial)
                initial = (size_t)required;
        }
    }
    for (size_t extra = initial; extra <= 32768 && request->precision <= 63840 - extra; extra *= 2) {
        size_t working = request->precision + extra;
        gamma_inc_pair_t a = {0}, z = {0}, rounded = {0};
        gamma_inc_work_t value = {0};
        for (unsigned index = 0; index < 2; ++index) {
            a.part[index] = numr_float_copy(request->sources + index, working + 32);
            z.part[index] = numr_float_copy(request->sources + 2 + index, working + 32);
        }
        int status = valid(&a) && valid(&z) ? evaluate(request, &a, &z, working, &value) : -1;
        clear(&a);
        clear(&z);
        if (status < 0) {
            clear(&value.value);
            break;
        }
        if (status > 0 && value.final) {
            answer = numc_capture_floats(value.value.part[0], value.value.part[1]);
            clear(&value.value);
            break;
        }
        if (status > 0 && request->enclosed) {
            /* In this positive-shape rectangle the shared Stirling/recurrence envelope and its
             * composing Gamma allowance include exponential reconstruction and complete tails.
             * The defining-series and prefactor radii already include their observed conditioning.
             * Only raw lower work omits complete Gamma. Common absolute endpoints also retain
             * arbitrarily small Cartesian components instead of treating a working zero as exact. */
            __int128 allowance = value.allowance;
            if (request->kind != NUMF_GAMMA_INC_LOWER)
                allowance = larger(allowance, gamma_allowance(working));
            __int128 error = value.peak - (__int128)working + allowance;
            int accepted = 1;
            for (unsigned part = 0; part < 2 && accepted > 0; ++part)
                accepted = numf_round_absolute(value.value.part[part], error,
                                                request->precision, rounded.part + part);
            clear(&value.value);
            if (accepted > 0)
                answer = numc_capture_floats(rounded.part[0], rounded.part[1]);
            clear(&rounded);
            if (accepted)
                break;
            errno = ERANGE;
            continue;
        }
        bool separated = status > 0 && value.allowance + 16 < (__int128)extra;
        for (unsigned part = 0; part < 2 && separated; ++part) {
            __int128 component_top = numf_top(value.value.part[part]);
            if (component_top == INT64_MIN)
                separated = (value.zero_mask & (1u << part)) != 0;
            else
                separated = value.peak - component_top + value.allowance + 16 < (__int128)extra;
        }
        if (separated) {
            for (unsigned part = 0; part < 2; ++part)
                rounded.part[part] = numf_with_precision(value.value.part[part], request->precision);
        }
        clear(&value.value);
        if (separated && !valid(&rounded))
            break;
        bool accepted = separated && numf_same_rounding(previous.part[0], rounded.part[0]) &&
                                     numf_same_rounding(previous.part[1], rounded.part[1]);
        clear(&previous);
        if (accepted) {
            answer = numc_capture_floats(rounded.part[0], rounded.part[1]);
            clear(&rounded);
            break;
        }
        previous = rounded;
        errno = ERANGE;
    }
    clear(&previous);
    if (!answer && !errno)
        errno = ERANGE;
    return answer;
}

/* Coarse admission has a full bit of slack: the proof rectangle has positive real coordinates
 * above1/16, shape coordinates below32 and input coordinates below16. It excludes poles,
 * branch cuts and near-axis phase amplification; other original sources retain agreement work. */
static int enclosed_domain(const numr_t sources[4], size_t precision)
{
    if (precision < 53)
        return 0;
    for (unsigned part = 0; part < 4; ++part) {
        const numf_t *ordinary = numr_ordinary_float_borrow(sources + part);
        numf_t *probe = ordinary ? NULL : numr_float_copy(sources + part, 64);
        numf_view_t view;
        bool ok = (ordinary || probe) && numf_borrow(ordinary ? ordinary : probe, &view);
        __int128 exponent = ok ? numf_top(ordinary ? ordinary : probe) : 0;
        numf_free(probe);
        if (!ok)
            return -1;
        if (!view.count || (!(part & 1) && view.negative) || exponent < -2 ||
            exponent > (part < 2 ? 4 : 3))
            return 0;
    }
    return 1;
}

/* Keep every source component as its independent real-only type until the final Cartesian publication. */
numc_t *numc_gamma_inc(const numr_t sources[4], int twice_shape,
                        numf_gamma_inc_kind_t kind, size_t precision)
{
    if (!sources || (unsigned)kind >= NUMF_GAMMA_INC_COUNT || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(sources + 2) && numr_is_zero(sources + 3)) {
        numc_t *shape = numc_create(sources, sources + 1);
        numc_t *result = shape ? numc_gamma(shape, false, precision) : NULL;
        numc_free(shape);
        return result;
    }
    int enclosed = enclosed_domain(sources, precision);
    if (enclosed < 0)
        return NULL;
    gamma_inc_request_t request = {sources, twice_shape, kind, precision,
        numr_is_zero(sources + 1), numr_is_zero(sources + 3), enclosed > 0};
    return numf_workspace_run(gamma_inc_workspace, &request);
}
