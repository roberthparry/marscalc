/**
 * @file number_angles.c
 * @brief Intrinsic rational multiples of π and exact special-angle values.
 *
 * Arithmetic retains the rational coefficient of named π values independently of their rounded MPFR cache.
 * Direct phase indexing implements ordinary trigonometric special cases. Neither calculation history nor
 * tolerance comparisons are used: an untagged decimal approximation remains an ordinary floating-point input.
 */
#include <math.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

/* A zero denominator marks a constant unrelated to a rational multiple of π. */
static const struct {
    signed char numerator;
    unsigned char denominator;
} pi_constants[NUMBER_CONST_COUNT] = {
    [NUMBER_CONST_PI]       = { 1, 1},
    [NUMBER_CONST_2PI]      = { 2, 1},
    [NUMBER_CONST_PI_2]     = { 1, 2},
    [NUMBER_CONST_NEG_PI_2] = {-1, 2},
    [NUMBER_CONST_PI_3]     = { 1, 3},
    [NUMBER_CONST_PI_4]     = { 1, 4},
    [NUMBER_CONST_PI_6]     = { 1, 6},
    [NUMBER_CONST_3PI_4]    = { 3, 4},
};

static bool has_pi_coefficient(const number_t *number)
{
    if (!number || number_kind_value(number) != NUMBER_MPFR)
        return false;
    const number_mpfr_t *value = number_impl_const(number)->value.mpfr;
    return value && (value->pi_multiple || ((unsigned)value->constant_id < NUMBER_CONST_COUNT &&
                                           pi_constants[value->constant_id].denominator));
}

/* Copy intrinsic identity only; never reconstruct it by comparing rounded values. */
bool number_pi_coefficient(const number_t *number, mpq_ptr coefficient)
{
    if (!has_pi_coefficient(number))
        return false;
    const number_mpfr_t *value = number_impl_const(number)->value.mpfr;
    if (value->pi_multiple)
        mpq_set(coefficient, value->pi_multiple);
    else
        mpq_set_si(coefficient, pi_constants[value->constant_id].numerator,
                   pi_constants[value->constant_id].denominator);
    return true;
}

/* Return existing constants unchanged when the exact rational coefficient names one. */
number_t number_from_pi_coefficient(mpq_srcptr coefficient, size_t bits)
{
    static const number_t *const named[7][4] = {
        [1] = {NULL, &NUM_PI, &NUM_2PI, NULL},
        [2] = {NULL, &NUM_PI_2, NULL, NULL},
        [3] = {NULL, &NUM_PI_3, NULL, NULL},
        [4] = {NULL, &NUM_PI_4, NULL, &NUM_3PI_4},
        [6] = {NULL, &NUM_PI_6, NULL, NULL},
    };
    if (!mpq_sgn(coefficient))
        return NUM_ZERO;
    if (mpq_cmp_si(coefficient, -1, 2) == 0)
        return NUM_NEG_PI_2;
    if (mpz_fits_ulong_p(mpq_numref(coefficient)) && mpz_fits_ulong_p(mpq_denref(coefficient))) {
        unsigned long n = mpz_get_ui(mpq_numref(coefficient)), d = mpz_get_ui(mpq_denref(coefficient));
        if (n < 4 && d < 7 && named[d][n])
            return *named[d][n];
    }
    number_mpfr_t *out = number_mpfr_new_prec(bits);
    if (!out)
        return NUM_NAN;
    out->pi_multiple = malloc(sizeof *out->pi_multiple);
    if (!out->pi_multiple) {
        number_mpfr_free(out);
        return NUM_NAN;
    }
    mpq_init(out->pi_multiple);
    mpq_set(out->pi_multiple, coefficient);
    number_mpfr_ensure(out, 0);
    return number_take_mpfr(out);
}

static bool rational_coefficient(const number_t *number, mpq_ptr out)
{
    number_kind_t kind = number_kind_value(number);
    if (kind == NUMBER_MPZ) {
        mpz_srcptr value = number_mpz_value(number_impl_const(number)->value.mpz);
        if (!value)
            return false;
        mpq_set_z(out, value);
        return true;
    }
    if (kind == NUMBER_MPQ) {
        mpq_srcptr value = number_mpq_value(number_impl_const(number)->value.mpq);
        if (!value)
            return false;
        mpq_set(out, value);
        return true;
    }
    if (kind == NUMBER_QFLOAT) {
        qfloat_t value = number_impl_const(number)->value.qf;
        if (!isfinite(value.hi) || !isfinite(value.lo))
            return false;
        mpq_t low;
        mpq_init(low);
        mpq_set_d(out, value.hi);
        mpq_set_d(low, value.lo);
        mpq_add(out, out, low);
        mpq_clear(low);
        return true;
    }
    /* Binary-exact small floats such as 2.0 and 0.5 are useful scalar coefficients too. */
    if (kind == NUMBER_DOUBLE) {
        double value = number_impl_const(number)->value.d;
        if (!isfinite(value))
            return false;
        mpq_set_d(out, value);
        return true;
    }
    if (kind == NUMBER_MPFR) {
        const number_mpfr_t *value = number_impl_const(number)->value.mpfr;
        mpfr_srcptr real = number_mpfr_value(value);
        if (!real || !mpfr_number_p(real) || value->pi_multiple ||
            value->constant_id != NUMBER_CONST_COUNT || mpfr_min_prec(real) > 64 ||
            (!mpfr_zero_p(real) && (mpfr_get_exp(real) > 4096 || mpfr_get_exp(real) < -4096)))
            return false;
        mpfr_get_q(out, real);
        return true;
    }
    return false;
}

/* Handle only arithmetic that mathematically remains a rational multiple of π or cancels π. */
bool number_pi_binary(const number_t *a, const number_t *b, number_binary_op_t op, number_t *out)
{
    bool left = has_pi_coefficient(a), right = has_pi_coefficient(b), handled = false;
    if (!left && !right)
        return false;
    mpq_t x, y;
    mpq_inits(x, y, NULL);
    if (left)
        number_pi_coefficient(a, x);
    if (right)
        number_pi_coefficient(b, y);
    if (left && right) {
        if (op == NUMBER_OP_ADD) {
            mpq_add(x, x, y);
            handled = true;
        } else if (op == NUMBER_OP_SUB) {
            mpq_sub(x, x, y);
            handled = true;
        } else if (op == NUMBER_OP_DIV && mpq_sgn(y)) {
            mpq_div(x, x, y);
            *out = number_take_mpq(number_mpq_from_mpq(x));
            mpq_clears(x, y, NULL);
            return true;
        }
    } else if (left && rational_coefficient(b, y)) {
        if (op == NUMBER_OP_MUL) {
            mpq_mul(x, x, y);
            handled = true;
        } else if (op == NUMBER_OP_DIV && mpq_sgn(y)) {
            mpq_div(x, x, y);
            handled = true;
        } else if ((op == NUMBER_OP_ADD || op == NUMBER_OP_SUB) && !mpq_sgn(y)) {
            handled = true;
        }
    } else if (right && rational_coefficient(a, x)) {
        if (op == NUMBER_OP_MUL) {
            mpq_mul(x, x, y);
            handled = true;
        } else if (!mpq_sgn(x) && (op == NUMBER_OP_ADD || op == NUMBER_OP_SUB)) {
            if (op == NUMBER_OP_ADD)
                mpq_set(x, y);
            else
                mpq_neg(x, y);
            handled = true;
        }
    }
    if (handled) {
        size_t bits = num_get_prec_bits(*a), other = num_get_prec_bits(*b);
        if (other > bits)
            bits = other;
        if (!bits)
            bits = number_default_precision_bits;
        *out = number_from_pi_coefficient(x, bits);
        bool materialised = (left && !num_is_immortal(*a)) || (right && !num_is_immortal(*b));
        if (materialised && num_is_immortal(*out) && !num_is_exact(*out))
            *out = num_const_prec(*out, bits);
    }
    mpq_clears(x, y, NULL);
    return handled;
}

static number_t signed_constant(int index)
{
    static const number_t *const values[] = {&NUM_ZERO, &NUM_HALF, &NUM_SQRT2_OVER_TWO,
                                             &NUM_SQRT3_OVER_TWO, &NUM_ONE};
    if (index == -4)
        return number_with_display(NUM_NEG_ONE, NUM_DISPLAY_FLOATING);
    number_t value = index < 0 ? num_neg(*values[-index]) : *values[index];
    return number_with_display(value, NUM_DISPLAY_FLOATING);
}

/* Phase is measured in π/12, reduced exactly modulo 2π before direct indexing. */
bool number_pi_sincos(const number_t *number, number_t *sine, number_t *cosine)
{
    static const struct {
        signed char sine, cosine;
    } phases[24] = {
        [ 0] = { 0,  4},
        [ 2] = { 1,  3},
        [ 3] = { 2,  2},
        [ 4] = { 3,  1},
        [ 6] = { 4,  0},
        [ 8] = { 3, -1},
        [ 9] = { 2, -2},
        [10] = { 1, -3},
        [12] = { 0, -4},
        [14] = {-1, -3},
        [15] = {-2, -2},
        [16] = {-3, -1},
        [18] = {-4,  0},
        [20] = {-3,  1},
        [21] = {-2,  2},
        [22] = {-1,  3},
    };
    if (!has_pi_coefficient(number))
        return false;
    const number_mpfr_t *value = number_impl_const(number)->value.mpfr;
    unsigned long denominator, numerator;
    if (value->pi_multiple) {
        denominator = mpz_fits_ulong_p(mpq_denref(value->pi_multiple)) ?
                      mpz_get_ui(mpq_denref(value->pi_multiple)) : 0;
        numerator = mpz_fdiv_ui(mpq_numref(value->pi_multiple), 24);
    } else {
        denominator = pi_constants[value->constant_id].denominator;
        numerator = (pi_constants[value->constant_id].numerator + 24) % 24;
    }
    bool known = denominator && denominator <= 12 && 12 % denominator == 0;
    unsigned phase = known ? (numerator * (12 / denominator)) % 24 : 0;
    if (!known || (!phases[phase].sine && !phases[phase].cosine))
        return false;
    if (sine)
        *sine = signed_constant(phases[phase].sine);
    if (cosine)
        *cosine = signed_constant(phases[phase].cosine);
    return true;
}

/* Share exact identities with symbolic consumers without exposing the numeric representation. */
bool number_sincos_identity(number_t angle, number_t *sine, number_t *cosine)
{
    if (num_is_zero(angle)) {
        if (sine)
            *sine = number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);
        if (cosine)
            *cosine = number_with_display(NUM_ONE, NUM_DISPLAY_FLOATING);
        return true;
    }
    return number_pi_sincos(&angle, sine, cosine);
}
