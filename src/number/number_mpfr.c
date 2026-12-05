/**
 * @file number_mpfr.c
 * @brief Multiprecision real arithmetic backend.
 *
 * Adapts MPFR-backed real values to generic numeric lifecycle, arithmetic and constants. Precision is carried by
 * the backend rather than inferred from formatted decimal output. Named identities and exact rational π
 * coefficients survive explicit clones and precision changes; mutable arithmetic scratch drops those identities.
 *
 * This belongs to number_t's shared scalar layer. Preserve exactness, precision policy and the distinction between
 * borrowed aliases and independently owned numeric values.
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>

#include "number-t.h"
#include "string-t.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

bool number_eq_same_tol_mpfr(const number_t *a, const number_t *b);


number_mpfr_t *number_mpfr_new_prec(size_t precision_bits)
{
    number_mpfr_t *out;

    out = calloc(1u, sizeof(*out));
    if (!out)
        return NULL;
    out->constant_id = NUMBER_CONST_COUNT;
    mpfr_init2(out->value, (mpfr_prec_t)(precision_bits ? precision_bits : number_default_precision_bits));
    out->initialised = true;
    mpfr_set_zero(out->value, 0);
    return out;
}

/* Evaluate the intrinsic π coefficient with guard bits, then round its cache once. */
static void number_mpfr_set_pi_multiple(number_mpfr_t *value)
{
    mpfr_t angle;
    mpfr_init2(angle, mpfr_get_prec(value->value) + 64);
    mpfr_const_pi(angle, MPFR_RNDN);
    mpfr_mul_q(angle, angle, value->pi_multiple, MPFR_RNDN);
    mpfr_set(value->value, angle, MPFR_RNDN);
    mpfr_clear(angle);
    value->pi_cache_valid = true;
}

static bool number_mpfr_copy_pi_multiple(number_mpfr_t *out, mpq_srcptr coefficient)
{
    out->pi_multiple = malloc(sizeof *out->pi_multiple);
    if (!out->pi_multiple)
        return false;
    mpq_init(out->pi_multiple);
    mpq_set(out->pi_multiple, coefficient);
    number_mpfr_set_pi_multiple(out);
    return true;
}

int number_mpfr_ensure(const number_mpfr_t *value, size_t precision_bits)
{
    number_mpfr_t *mutable_value = (number_mpfr_t *)value;
    mpfr_prec_t precision;

    if (!mutable_value)
        return -1;
    precision = (mpfr_prec_t)(precision_bits ? precision_bits : number_default_precision_bits);
    if (!mutable_value->initialised) {
        mpfr_init2(mutable_value->value, precision);
        mutable_value->initialised = true;
        mutable_value->constant_cache_valid = false;
    }
    /* Borrowed shared constants must track increases in working precision, even without an explicit request. */
    if ((precision_bits != 0u || mutable_value->immortal) && mpfr_get_prec(mutable_value->value) < precision) {
        mpfr_prec_round(mutable_value->value, precision, MPFR_RNDN);
        mutable_value->pi_cache_valid = false;
        mutable_value->constant_cache_valid = false;
    }
    if (mutable_value->constant_id != NUMBER_CONST_COUNT) {
        if (!mutable_value->constant_cache_valid) {
            if (number_mpfr_set_const_id(mutable_value->value, mutable_value->constant_id))
                return -1;
            mutable_value->constant_cache_valid = true;
        }
        return 0;
    }
    if (mutable_value->pi_multiple && !mutable_value->pi_cache_valid)
        number_mpfr_set_pi_multiple(mutable_value);
    return 0;
}

mpfr_srcptr number_mpfr_value(const number_mpfr_t *value)
{
    if (number_mpfr_ensure(value, 0u) != 0)
        return NULL;
    return value->value;
}

number_mpfr_t *number_mpfr_from_mpfr(mpfr_srcptr value, size_t precision_bits)
{
    number_mpfr_t *out;

    if (!value)
        return NULL;
    out = number_mpfr_new_prec(precision_bits ? precision_bits : (size_t)mpfr_get_prec(value));
    if (!out)
        return NULL;
    mpfr_set(out->value, value, MPFR_RNDN);
    return out;
}

number_mpfr_t *number_mpfr_from_double(double value, size_t precision_bits)
{
    number_mpfr_t *out;

    out = number_mpfr_new_prec(precision_bits);
    if (!out)
        return NULL;
    mpfr_set_d(out->value, value, MPFR_RNDN);
    return out;
}

number_mpfr_t *number_mpfr_from_qfloat(qfloat_t value, size_t precision_bits)
{
    number_mpfr_t *out;

    out = number_mpfr_new_prec(precision_bits);
    if (!out)
        return NULL;
    mpfr_set_d(out->value, value.hi, MPFR_RNDN);
    if (value.lo != 0.0)
        mpfr_add_d(out->value, out->value, value.lo, MPFR_RNDN);
    return out;
}

number_mpfr_t *number_mpfr_from_text(const string_t *text, size_t precision_bits)
{
    number_mpfr_t *out;

    if (!text)
        return NULL;
    out = number_mpfr_new_prec(precision_bits);
    if (!out)
        return NULL;
    if (mpfr_set_str(out->value, string_c_str(text), 0, MPFR_RNDN) != 0) {
        number_mpfr_free(out);
        return NULL;
    }
    return out;
}

number_mpfr_t *number_mpfr_from_const_id(number_const_id_t id, size_t precision_bits)
{
    number_mpfr_t *out;

    out = number_mpfr_new_prec(precision_bits ? precision_bits : number_default_precision_bits);
    if (!out)
        return NULL;
    out->constant_id = id;
    if (number_mpfr_set_const_id(out->value, id) != 0) {
        number_mpfr_free(out);
        return NULL;
    }
    out->constant_cache_valid = true;
    return out;
}

number_mpfr_t *number_mpfr_clone(const number_mpfr_t *value)
{
    size_t precision_bits;

    if (!value || number_mpfr_ensure(value, 0u) != 0)
        return NULL;
    precision_bits = value->immortal ? number_default_precision_bits : (size_t)mpfr_get_prec(value->value);
    if (value->constant_id != NUMBER_CONST_COUNT && value->immortal &&
        (size_t)mpfr_get_prec(value->value) != precision_bits) {
        number_mpfr_t *out = number_mpfr_from_const_id(value->constant_id, precision_bits);
        if (out)
            out->constant_id = NUMBER_CONST_COUNT;
        return out;
    }
    return number_mpfr_from_mpfr(value->value, precision_bits);
}

void number_mpfr_free(number_mpfr_t *value)
{
    if (!value || value->immortal)
        return;
    if (value->initialised)
        mpfr_clear(value->value);
    if (value->pi_multiple) {
        mpq_clear(value->pi_multiple);
        free(value->pi_multiple);
    }
    free(value);
}

void number_destroy_mpfr(number_t *number)
{
    if (!number || !number_impl(number)->value.mpfr)
        return;
    number_mpfr_free(number_impl(number)->value.mpfr);
}

void *number_scope_payload_mpfr(const number_t *number)
{
    return number ? number_impl_const(number)->value.mpfr : NULL;
}

void number_destroy_scope_mpfr(void *payload)
{
    number_mpfr_free((number_mpfr_t *)payload);
}

bool number_is_zero_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;

    return value && mpfr_zero_p(value) != 0;
}

bool number_is_one_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;

    return value && mpfr_cmp_ui(value, 1u) == 0;
}

bool number_eq_same_mpfr(const number_t *a, const number_t *b)
{
    return number_eq_same_tol_mpfr(a, b);
}

bool number_eq_same_tol_mpfr(const number_t *a, const number_t *b)
{
    const number_vtable_t *vt = a ? number_vt(a) : NULL;

    return number_eq_same_tol_with_precision(a, b, (a && vt && vt->get_precision) ? vt->get_precision(a) : 0u);
}

bool number_is_finite_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;

    return value && mpfr_number_p(value) != 0;
}

bool number_is_nan_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;

    return !value || mpfr_nan_p(value) != 0;
}

bool number_is_inf_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;

    return value && mpfr_inf_p(value) != 0;
}

int number_cmp_same_mpfr(const number_t *a, const number_t *b)
{
    mpfr_srcptr av = a ? number_mpfr_value(number_impl_const(a)->value.mpfr) : NULL;
    mpfr_srcptr bv = b ? number_mpfr_value(number_impl_const(b)->value.mpfr) : NULL;

    if (!av || !bv || mpfr_nan_p(av) || mpfr_nan_p(bv))
        return 0;
    return mpfr_cmp(av, bv);
}

int number_set_precision_mpfr(number_t *number, size_t precision_bits)
{
    number_mpfr_t *value = number ? number_impl(number)->value.mpfr : NULL;

    if (!value || precision_bits == 0u || value->immortal)
        return -1;
    if (number_mpfr_ensure(value, precision_bits) != 0)
        return -1;
    mpfr_prec_round(value->value, (mpfr_prec_t)precision_bits, MPFR_RNDN);
    value->pi_cache_valid = false;
    value->constant_cache_valid = false;
    return number_mpfr_ensure(value, 0u);
}

size_t number_get_precision_mpfr(const number_t *number)
{
    number_mpfr_t *value = number ? number_impl_const(number)->value.mpfr : NULL;

    if (!value || number_mpfr_ensure(value, 0u) != 0)
        return 0u;
    /* A larger cached constant must not promote later calculations after the working precision decreases. */
    return value->immortal ? number_default_precision_bits : (size_t)mpfr_get_prec(value->value);
}

long number_get_exponent2_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;

    if (!value || !mpfr_regular_p(value))
        return 0l;
    return (long)mpfr_get_exp(value) - 1l;
}

double number_to_double_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;

    return value ? mpfr_get_d(value, MPFR_RNDN) : NAN;
}

qfloat_t number_to_qfloat_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;
    mpfr_t residual;
    qfloat_t out;

    if (!value)
        return QF_NAN;
    if (mpfr_nan_p(value))
        return QF_NAN;
    if (mpfr_inf_p(value))
        return mpfr_sgn(value) < 0 ? QF_NINF : QF_INF;
    out.hi = mpfr_get_d(value, MPFR_RNDN);
    if (!isfinite(out.hi))
        return out.hi < 0 ? QF_NINF : QF_INF;
    mpfr_init2(residual, mpfr_get_prec(value));
    mpfr_set(residual, value, MPFR_RNDN);
    mpfr_sub_d(residual, residual, out.hi, MPFR_RNDN);
    out.lo = mpfr_get_d(residual, MPFR_RNDN);
    mpfr_clear(residual);
    return out;
}

bool number_is_integer_mpfr(const number_t *number)
{
    NUM_SCOPE(scope);
    number_t copy;
    number_t floored;
    bool rc;

    if (!number)
        return false;
    copy = num_clone(*number);
    floored = num_floor(copy);
    rc = num_eq(copy, floored);
    return rc;
}

size_t number_get_mantissa_bits_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;
    mpz_t z;
    size_t out;

    if (!value || !mpfr_number_p(value) || mpfr_zero_p(value))
        return 0u;
    mpz_init(z);
    (void)mpfr_get_z_2exp(z, value);
    if (mpz_sgn(z) < 0)
        mpz_neg(z, z);
    {
        mp_bitcnt_t trailing_zero_bits = mpz_scan1(z, 0);

        if (trailing_zero_bits != (mp_bitcnt_t)-1)
            mpz_tdiv_q_2exp(z, z, trailing_zero_bits);
    }
    out = (size_t)mpz_sizeinbase(z, 2);
    mpz_clear(z);
    return out;
}

bool number_get_mantissa_u64_mpfr(const number_t *number, uint64_t *out)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;
    mpz_t z;

    if (!value || !out || !mpfr_number_p(value) || mpfr_zero_p(value))
        return false;
    mpz_init(z);
    (void)mpfr_get_z_2exp(z, value);
    if (mpz_sgn(z) < 0)
        mpz_neg(z, z);
    {
        mp_bitcnt_t trailing_zero_bits = mpz_scan1(z, 0);

        if (trailing_zero_bits != (mp_bitcnt_t)-1)
            mpz_tdiv_q_2exp(z, z, trailing_zero_bits);
    }
    if (mpz_sizeinbase(z, 2) > 64u) {
        mpz_clear(z);
        return false;
    }
    *out = (uint64_t)mpz_get_ui(z);
    mpz_clear(z);
    return true;
}

int number_sign_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;

    if (!value || mpfr_zero_p(value))
        return 0;
    return mpfr_sgn(value) < 0 ? -1 : 1;
}

string_t *number_to_text_mpfr(const number_t *number)
{
    mpfr_srcptr value = number ? number_mpfr_value(number_impl_const(number)->value.mpfr) : NULL;
    if (!value)
        return NULL;
    if (mpfr_nan_p(value))
        return string_new_with("NAN");
    if (mpfr_inf_p(value))
        return string_new_with(mpfr_sgn(value) < 0 ? "-inf" : "inf");
    return number_format_mpfr_text(number, false, -1);
}

number_t *number_clone_mpfr(const number_t *number)
{
    if (!number || !number_impl_const(number)->value.mpfr)
        return NULL;
    const number_mpfr_t *value = number_impl_const(number)->value.mpfr;
    number_mpfr_t *copy = number_mpfr_clone(value);
    if (copy && value->constant_id != NUMBER_CONST_COUNT) {
        copy->constant_id = value->constant_id;
        copy->constant_cache_valid = true;
    }
    if (copy && value->pi_multiple && !number_mpfr_copy_pi_multiple(copy, value->pi_multiple)) {
        number_mpfr_free(copy);
        return NULL;
    }
    return number_wrap_mpfr(copy);
}

number_t *number_neg_mpfr(const number_t *number)
{
    number_mpfr_t *copy;

    if (!number || !number_impl_const(number)->value.mpfr)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy) {
        return NULL;
    }
    mpfr_neg(copy->value, copy->value, MPFR_RNDN);
    mpq_t coefficient;
    mpq_init(coefficient);
    if (number_pi_coefficient(number, coefficient)) {
        mpq_neg(coefficient, coefficient);
        if (!number_mpfr_copy_pi_multiple(copy, coefficient)) {
            mpq_clear(coefficient);
            number_mpfr_free(copy);
            return NULL;
        }
    }
    mpq_clear(coefficient);

    return number_wrap_mpfr(copy);
}

number_t *number_inv_mpfr(const number_t *number)
{
    number_mpfr_t *copy;

    if (!number || !number_impl_const(number)->value.mpfr)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy) {
        return NULL;
    }
    mpfr_ui_div(copy->value, 1u, copy->value, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_abs_mpfr(const number_t *number)
{
    number_mpfr_t *copy;

    if (!number)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy) {
        return NULL;
    }
    mpfr_abs(copy->value, copy->value, MPFR_RNDN);
    mpq_t coefficient;
    mpq_init(coefficient);
    if (number_pi_coefficient(number, coefficient)) {
        mpq_abs(coefficient, coefficient);
        if (!number_mpfr_copy_pi_multiple(copy, coefficient)) {
            mpq_clear(coefficient);
            number_mpfr_free(copy);
            return NULL;
        }
    }
    mpq_clear(coefficient);

    return number_wrap_mpfr(copy);
}

number_t *number_imag_mpfr_zero(const number_t *number)
{
    number_mpfr_t *copy;

    if (!number)
        return NULL;
    copy = number_mpfr_new_prec(number_get_precision_mpfr(number));
    if (!copy)
        return NULL;
    mpfr_set_zero(copy->value, 0);
    return number_wrap_mpfr(copy);
}

number_t *number_floor_mpfr(const number_t *number)
{
    number_mpfr_t *copy;

    if (!number)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy) {
        return NULL;
    }
    mpfr_floor(copy->value, copy->value);
    return number_wrap_mpfr(copy);
}

number_t *number_pow_int_mpfr(const number_t *number, int exponent)
{
    number_mpfr_t *copy;

    if (!number)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy)
        return NULL;
    mpfr_pow_si(copy->value, copy->value, exponent, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_ldexp_mpfr(const number_t *number, int exponent2)
{
    number_mpfr_t *copy;

    if (!number)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy)
        return NULL;
    mpfr_mul_2si(copy->value, copy->value, exponent2, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

int number_sincos_mpfr(const number_t *number, number_t *sin_out, number_t *cos_out)
{
    number_mpfr_t *s = NULL;
    number_mpfr_t *c = NULL;

    if (!number || !sin_out || !cos_out)
        return -1;
    s = number_mpfr_new_prec(number_get_precision_mpfr(number));
    c = number_mpfr_new_prec(number_get_precision_mpfr(number));
    if (!s || !c || number_mpfr_ensure(number_impl_const(number)->value.mpfr, 0u) != 0) {
        number_mpfr_free(s);
        number_mpfr_free(c);
        return -1;
    }
    mpfr_sin_cos(s->value, c->value, number_impl_const(number)->value.mpfr->value, MPFR_RNDN);
    *sin_out = number_take(number_wrap_mpfr(s));
    *cos_out = number_take(number_wrap_mpfr(c));
    return 0;
}

int number_sinhcosh_mpfr(const number_t *number, number_t *sinh_out, number_t *cosh_out)
{
    number_mpfr_t *s = NULL;
    number_mpfr_t *c = NULL;

    if (!number || !sinh_out || !cosh_out)
        return -1;
    s = number_mpfr_new_prec(number_get_precision_mpfr(number));
    c = number_mpfr_new_prec(number_get_precision_mpfr(number));
    if (!s || !c || number_mpfr_ensure(number_impl_const(number)->value.mpfr, 0u) != 0) {
        number_mpfr_free(s);
        number_mpfr_free(c);
        return -1;
    }
    mpfr_sinh_cosh(s->value, c->value, number_impl_const(number)->value.mpfr->value, MPFR_RNDN);
    *sinh_out = number_take(number_wrap_mpfr(s));
    *cosh_out = number_take(number_wrap_mpfr(c));
    return 0;
}

int number_sincos_real_mpfr(const number_t *number, number_t *sin_out, number_t *cos_out)
{
    number_t real;
    int rc;

    if (!number)
        return -1;
    if (number_kind_value(number) == NUMBER_MPFR)
        return number_sincos_mpfr(number, sin_out, cos_out);
    real = num_as_inexact_real_prec(*number, num_get_prec_bits(*number));
    rc = number_sincos_mpfr(&real, sin_out, cos_out);
    num_destroy(&real);
    return rc;
}

int number_sinhcosh_real_mpfr(const number_t *number, number_t *sinh_out, number_t *cosh_out)
{
    number_t real;
    int rc;

    if (!number)
        return -1;
    if (number_kind_value(number) == NUMBER_MPFR)
        return number_sinhcosh_mpfr(number, sinh_out, cosh_out);
    real = num_as_inexact_real_prec(*number, num_get_prec_bits(*number));
    rc = number_sinhcosh_mpfr(&real, sinh_out, cosh_out);
    num_destroy(&real);
    return rc;
}

number_t *number_mul_pow10_mpfr(const number_t *number, int exponent10)
{
    number_mpfr_t *copy;
    mpfr_t scale;
    unsigned int exponent;

    if (!number)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy)
        return NULL;
    exponent = exponent10 < 0 ? (unsigned int)-exponent10 : (unsigned int)exponent10;
    mpfr_init2(scale, mpfr_get_prec(copy->value));
    mpfr_ui_pow_ui(scale, 10u, exponent, MPFR_RNDN);
    if (exponent10 < 0)
        mpfr_div(copy->value, copy->value, scale, MPFR_RNDN);
    else
        mpfr_mul(copy->value, copy->value, scale, MPFR_RNDN);
    mpfr_clear(scale);
    return number_wrap_mpfr(copy);
}

number_t *number_add_same_mpfr(const number_t *a, const number_t *b)
{
    number_mpfr_t *copy;

    if (!a || !b)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(a)->value.mpfr);
    if (!copy || number_mpfr_ensure(number_impl_const(b)->value.mpfr, number_get_precision_mpfr(a)) != 0) {
        number_mpfr_free(copy);
        return NULL;
    }
    mpfr_add(copy->value, copy->value, number_impl_const(b)->value.mpfr->value, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_sub_same_mpfr(const number_t *a, const number_t *b)
{
    number_mpfr_t *copy;

    if (!a || !b)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(a)->value.mpfr);
    if (!copy || number_mpfr_ensure(number_impl_const(b)->value.mpfr, number_get_precision_mpfr(a)) != 0) {
        number_mpfr_free(copy);
        return NULL;
    }
    mpfr_sub(copy->value, copy->value, number_impl_const(b)->value.mpfr->value, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_mul_same_mpfr(const number_t *a, const number_t *b)
{
    number_mpfr_t *copy;

    if (!a || !b)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(a)->value.mpfr);
    if (!copy || number_mpfr_ensure(number_impl_const(b)->value.mpfr, number_get_precision_mpfr(a)) != 0) {
        number_mpfr_free(copy);
        return NULL;
    }
    mpfr_mul(copy->value, copy->value, number_impl_const(b)->value.mpfr->value, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_div_same_mpfr(const number_t *a, const number_t *b)
{
    number_mpfr_t *copy;

    if (!a || !b)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(a)->value.mpfr);
    if (!copy || number_mpfr_ensure(number_impl_const(b)->value.mpfr, number_get_precision_mpfr(a)) != 0) {
        number_mpfr_free(copy);
        return NULL;
    }
    mpfr_div(copy->value, copy->value, number_impl_const(b)->value.mpfr->value, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_exp_same_mpfr(const number_t *number)
{
    number_mpfr_t *copy;

    if (!number || !number_impl_const(number)->value.mpfr)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy)
        return NULL;
    mpfr_exp(copy->value, copy->value, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_log_same_mpfr(const number_t *number)
{
    number_mpfr_t *copy;

    if (!number || !number_impl_const(number)->value.mpfr)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy)
        return NULL;
    mpfr_log(copy->value, copy->value, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_sqrt_same_mpfr(const number_t *number)
{
    number_mpfr_t *copy;

    if (!number || !number_impl_const(number)->value.mpfr)
        return NULL;
    copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
    if (!copy)
        return NULL;
    mpfr_sqrt(copy->value, copy->value, MPFR_RNDN);
    return number_wrap_mpfr(copy);
}

number_t *number_const_prec_mpfr(const number_t *number, size_t precision_bits)
{
    number_mpfr_t *value = number ? number_impl_const(number)->value.mpfr : NULL;
    number_mpfr_t *out;

    if (!value)
        return NULL;
    if (value->constant_id != NUMBER_CONST_COUNT) {
        out = number_mpfr_new_prec(precision_bits);
        if (!out)
            return NULL;
        out->constant_id = value->constant_id;
        if (number_mpfr_set_const_id(out->value, value->constant_id) != 0) {
            number_mpfr_free(out);
            return NULL;
        }
        out->constant_cache_valid = true;
        return number_wrap_mpfr(out);
    }
    if (number_mpfr_ensure(value, 0u) != 0)
        return NULL;
    out = number_mpfr_from_mpfr(value->value, precision_bits);
    if (out && value->pi_multiple && !number_mpfr_copy_pi_multiple(out, value->pi_multiple)) {
        number_mpfr_free(out);
        return NULL;
    }
    return number_wrap_mpfr(out);
}
