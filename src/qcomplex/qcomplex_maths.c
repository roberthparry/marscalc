/**
 * @file qcomplex_maths.c
 * @brief Double-double complex special-function algorithms.
 *
 * Implements supported complex mathematical functions and series, including hypergeometric families.
 * Appell entry points live in qcomplex_appell.c. Selected inverses sit alongside their forward functions and refine
 * through shared number kernels before rounding back to fixed double-double complex values.
 *
 * This implements fixed double-double complex arithmetic for qcomplex_t. It is distinct from configurable
 * multiprecision complex arithmetic in the number module.
 */

#include <limits.h>
#include <math.h>
#include <stdlib.h>

#include "number-t.h"
#include "qcomplex-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "internal/number_internal.h"
#define MARS_SHARED_QFLOAT_INTERNAL_ACCESS
#include "internal/qfloat_internal.h"
#define MARS_QCOMPLEX_INTERNAL_ACCESS
#include "qcomplex_internal.h"

enum {
    QC_LAMBERT_WM1_HALLEY_MAX_STEPS = 60,
    QC_PRODUCTLOG_HALLEY_MAX_STEPS = 40,
    QC_GAMMAINC_SERIES_MAX_TERMS = 10000,
    QC_EI_SERIES_MAX_TERMS = 10000,
    QC_POLYLOG_SERIES_MAX_TERMS = 10000,
    QC_QDIGAMMA_SERIES_MAX_TERMS = 100000,
    QC_LAURICELLA_INITIAL_CAPACITY = 16,
    QC_LAURICELLA_MAX_COEFFICIENTS = 16384,
    QC_LAURICELLA_SMALL_TERM_RUN = 8,
    QC_HYPERGEOMETRIC_SERIES_MAX_TERMS = 10000
};

static qfloat_t qc_abs2_local(qcomplex_t z)
{
    return qf_add(qf_sqr(qc_real(z)), qf_sqr(qc_imag(z)));
}


/* Evaluate complex gamma at fixed double-double precision through the guarded native family kernel. */
qcomplex_t qc_gamma(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), QF_ZERO))
        return qc_make(qf_gamma(qc_real(z)), QF_ZERO);
    NUM_SCOPE(scope);
    number_t value = num_gamma(num_as_complex_prec(num_create_from_qcomplex(z), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_factorialinv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_factorialinv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate complex log gamma with the same precision policy as the family's inverse functions. */
qcomplex_t qc_lgamma(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), QF_ZERO))
        return qc_make(qf_lgamma(qc_real(z)), QF_ZERO);
    NUM_SCOPE(scope);
    number_t value = num_lgamma(num_as_complex_prec(num_create_from_qcomplex(z), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_lgammainv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_lgammainv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the decreasing positive log-gamma inverse through the native scalar solver. */
qcomplex_t qc_lgammainv_m1(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_lgammainv_m1(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

qcomplex_t qc_digamma(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)))
        return qc_make(qf_digamma(qc_real(z)), QF_ZERO);

    if (qf_lt(qc_real(z), qf_from_double(0.5))) {
        /* Reflection: ψ(z) = ψ(1-z) - π cot(πz) */
        qcomplex_t pi_z = qci_mul_real(z, QF_PI);
        qcomplex_t cotpz = qc_cot(pi_z);
        return qc_sub(qc_digamma(qc_sub(QC_ONE, z)), qci_mul_real(cotpz, QF_PI));
    }

    /* Shift upward until |z| >= 10 */
    qcomplex_t psi = QC_ZERO;
    qcomplex_t zz = z;
    while (qci_abs_lt(zz, qf_from_double(10.0))) {
        psi = qc_sub(psi, qci_inv(zz));
        zz = qc_add(zz, QC_ONE);
    }

    /* Asymptotic: ψ(z) ≈ log(z) - 1/(2z) - Σ B_{2k}/(2k z^{2k}) */
    qcomplex_t invz = qci_inv(zz);
    qcomplex_t result = qc_sub(qc_log(zz), qci_mul_double(invz, 0.5));

    qcomplex_t z2 = qci_sqr(invz);
    qcomplex_t z4 = qci_sqr(z2);
    qcomplex_t z6 = qc_mul(z4, z2);
    qcomplex_t z8 = qc_mul(z6, z2);
    qcomplex_t z10 = qc_mul(z8, z2);

    result = qc_sub(result, qci_mul_real(qci_mul_double(z2, 0.5), QFI_BERNOULLI_B2));
    result = qc_sub(result, qci_mul_real(qci_mul_double(z4, 0.25), QFI_BERNOULLI_B4));
    result = qc_sub(result, qci_mul_real(qci_mul_real(z6, QF_ONE_SIXTH), QFI_BERNOULLI_B6));
    result = qc_sub(result, qci_mul_real(qci_mul_double(z8, 0.125), QFI_BERNOULLI_B8));
    result = qc_sub(result, qci_mul_real(qci_mul_real(z10, QF_ONE_TENTH), QFI_BERNOULLI_B10));

    return qc_add(result, psi);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_digammainv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_digammainv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the q-digamma function on the complex principal branch. */
qcomplex_t qc_qdigamma(qcomplex_t q, qcomplex_t z)
{
    const qfloat_t tolerance = qf_from_double(1e-34);
    qfloat_t magnitude;
    qcomplex_t log_q;
    qcomplex_t power;
    qcomplex_t sum;

    if (qc_isnan(q) || qc_isnan(z) || qc_eq(q, QC_ZERO))
        return QC_NAN;
    if (qc_eq(q, QC_ONE))
        return qc_digamma(z);
    if (qf_eq(qc_imag(q), QF_ZERO) && qf_eq(qc_imag(z), QF_ZERO) && qf_gt(qc_real(q), QF_ZERO))
        return qc_make(qf_qdigamma(qc_real(q), qc_real(z)), QF_ZERO);

    magnitude = qc_abs(q);
    if (qf_le(qf_abs(qf_sub(magnitude, QF_ONE)), qf_from_double(1e-28)))
        return QC_NAN;
    if (qf_gt(magnitude, QF_ONE)) {
        qcomplex_t reciprocal = qci_inv(q);
        qcomplex_t shifted = qc_sub(z, qc_make(qf_from_double(1.5), QF_ZERO));

        return qc_add(qc_qdigamma(reciprocal, z), qc_mul(shifted, qc_log(q)));
    }
    if (qf_ge(magnitude, QF_ONE))
        return QC_NAN;

    log_q = qc_log(q);
    power = qc_pow(q, z);
    sum = qc_neg(qc_log(qc_sub(QC_ONE, q)));
    for (long k = 0L; k < QC_QDIGAMMA_SERIES_MAX_TERMS; ++k) {
        qcomplex_t denominator = qc_sub(QC_ONE, power);
        qcomplex_t term;

        if (qc_eq(denominator, QC_ZERO))
            return QC_NAN;
        term = qc_mul(log_q, qc_div(power, denominator));
        sum = qc_add(sum, term);
        if (k > 8L && qci_abs_le(term, qf_mul(tolerance, qf_add(QF_ONE, qc_abs(sum)))))
            return sum;
        power = qc_mul(power, q);
    }
    return QC_NAN;
}

qcomplex_t qc_trigamma(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)))
        return qc_make(qf_trigamma(qc_real(z)), QF_ZERO);

    if (qf_lt(qc_real(z), qf_from_double(0.5))) {
        /* Reflection: ψ₁(z) = π² csc²(πz) - ψ₁(1-z) */
        qcomplex_t pi_z = qci_mul_real(z, QF_PI);
        qcomplex_t csc = qci_inv(qc_sin(pi_z));
        qcomplex_t term = qci_mul_real(qci_sqr(csc), QF_PI_SQUARED);
        return qc_sub(term, qc_trigamma(qc_sub(QC_ONE, z)));
    }

    /* Recurrence upward until |z| >= 10 */
    qcomplex_t accum = QC_ZERO;
    qcomplex_t zz = z;
    while (qf_lt(qc_abs2_local(zz), qf_from_double(100.0))) {
        qcomplex_t invz = qci_inv(zz);
        accum = qc_add(accum, qci_sqr(invz));
        zz = qc_add(zz, QC_ONE);
    }

    /* Asymptotic: ψ₁(z) ≈ 1/z + 1/(2z²) + Σ B_{2k}/z^{2k+1} */
    qcomplex_t invz = qci_inv(zz);
    qcomplex_t invz2 = qci_sqr(invz);
    qcomplex_t result = qc_add(invz, qci_mul_double(invz2, 0.5));

    qcomplex_t z3 = qc_mul(invz2, invz);
    qcomplex_t z5 = qc_mul(z3, invz2);
    qcomplex_t z7 = qc_mul(z5, invz2);
    qcomplex_t z9 = qc_mul(z7, invz2);

    result = qc_add(result, qci_mul_real(z3, QFI_BERNOULLI_B2));
    result = qc_add(result, qci_mul_real(z5, QFI_BERNOULLI_B4));
    result = qc_add(result, qci_mul_real(z7, QFI_BERNOULLI_B6));
    result = qc_add(result, qci_mul_real(z9, QFI_BERNOULLI_B8));

    return qc_add(result, accum);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_trigammainv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_trigammainv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

static qcomplex_t qc_polygamma_asymp(unsigned int order, qcomplex_t z);

/* Use the ordinary second digamma derivative consistently for real and non-real arguments. */
qcomplex_t qc_tetragamma(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)))
        return qc_make(qf_tetragamma(qc_real(z)), QF_ZERO);

    if (qf_lt(qc_real(z), qf_from_double(0.5))) {
        /* Reflection: ψ''(z) = ψ''(1-z) - 2π³ csc²(πz) cot(πz). */
        qcomplex_t pi_z = qci_mul_real(z, QF_PI);
        qcomplex_t sin_pz, cos_pz;
        qci_sin_cos(pi_z, &sin_pz, &cos_pz);
        qcomplex_t csc = qci_inv(sin_pz);
        qcomplex_t csc2 = qci_sqr(csc);
        qcomplex_t cot_pz = qc_div(cos_pz, sin_pz);
        qcomplex_t term = qci_mul_real(qc_mul(csc2, cot_pz), QF_2PI_CUBED);
        return qc_sub(qc_tetragamma(qc_sub(QC_ONE, z)), term);
    }

    /* Share the full Bernoulli expansion with higher polygamma orders after shifting to |z| >= 20. */
    qcomplex_t accum = QC_ZERO;
    qcomplex_t zz = z;
    while (qf_lt(qc_abs2_local(zz), qf_from_double(400.0))) {
        qcomplex_t invz = qci_inv(zz);
        qcomplex_t invz3 = qc_mul(invz, qci_sqr(invz));
        accum = qc_sub(accum, qci_mul_double(invz3, 2.0));
        zz = qc_add(zz, QC_ONE);
    }

    return qc_add(qc_polygamma_asymp(2, zz), accum);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_tetragammainv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_tetragammainv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

static qfloat_t qc_factorial_uint(unsigned int n)
{
    qfloat_t out = QF_ONE;

    for (unsigned int k = 2u; k <= n; ++k)
        out = qf_mul_double(out, (double)k);
    return out;
}

static qfloat_t qc_bernoulli_even_term(size_t index)
{
    qfloat_t coeff;

    coeff = qf_div(qf_from_double(QFI_BERNOULLI_EVEN_TERMS[index].num),
                   qf_from_double(QFI_BERNOULLI_EVEN_TERMS[index].den));
    return QFI_BERNOULLI_EVEN_TERMS[index].sign < 0 ? qf_neg(coeff) : coeff;
}

static qcomplex_t qc_polygamma_asymp(unsigned int order, qcomplex_t z)
{
    qcomplex_t inv = qci_inv(z);
    qcomplex_t inv2 = qci_sqr(inv);
    qcomplex_t sum = qci_mul_real(qci_pow_uint(inv, order), qc_factorial_uint(order - 1u));
    qcomplex_t power = qci_pow_uint(inv, order + 1u);
    qfloat_t order_fact = qc_factorial_uint(order);

    sum = qc_add(sum, qci_mul_real(power, qf_mul(order_fact, QF_HALF)));
    power = qc_mul(power, inv);

    for (size_t k = 0u; k < QFI_BERNOULLI_EVEN_TERM_COUNT; ++k) {
        unsigned int two_k = (unsigned int)(2u * (k + 1u));
        qfloat_t coeff = qc_bernoulli_even_term(k);

        for (unsigned int j = 1u; j < order; ++j)
            coeff = qf_mul_double(coeff, (double)(two_k + j));
        sum = qc_add(sum, qci_mul_real(power, coeff));
        power = qc_mul(power, inv2);
    }

    return (order % 2u) == 0u ? qc_neg(sum) : sum;
}

qcomplex_t qc_polygamma(unsigned int order, qcomplex_t z)
{
    qcomplex_t zz;
    qcomplex_t accum;
    qfloat_t fact;
    int recurrence_sign;

    if (order == 0u)
        return qc_digamma(z);
    if (order == 1u)
        return qc_trigamma(z);
    if (order == 2u)
        return qc_tetragamma(z);
    if (qf_eq(qc_imag(z), QF_ZERO))
        return qc_make(qf_polygamma(order, qc_real(z)), QF_ZERO);

    zz = z;
    accum = QC_ZERO;
    fact = qc_factorial_uint(order);
    recurrence_sign = (order % 2u) == 0u ? 1 : -1;

    while (qf_lt(qc_abs2_local(zz), qf_from_double(400.0))) {
        qcomplex_t term = qci_mul_real(qci_inv(qci_pow_uint(zz, order + 1u)), fact);

        accum = recurrence_sign > 0 ? qc_sub(accum, term) : qc_add(accum, term);
        zz = qc_add(zz, QC_ONE);
    }

    return qc_add(qc_polygamma_asymp(order, zz), accum);
}

static bool qc_zeta_integer_order(qcomplex_t s)
{
    return qf_eq(s.im, QF_ZERO) && s.re.lo == 0 && isfinite(s.re.hi) && fabs(s.re.hi) <= 128 &&
           trunc(s.re.hi) == s.re.hi;
}

static void qc_zeta_euler_maclaurin(qcomplex_t s, qcomplex_t *value_out, qcomplex_t *derivative_out)
{
    const unsigned int endpoint = 64u;
    qcomplex_t endpoint_value = qc_make(qf_from_double((double)endpoint), QF_ZERO);
    bool integer_order = qc_zeta_integer_order(s);
    qcomplex_t negative_order = qc_neg(s);
    qcomplex_t sum = QC_ZERO;
    qcomplex_t derivative = QC_ZERO;
    qfloat_t log_endpoint = !integer_order || derivative_out ? qf_log(endpoint_value.re) : QF_ZERO;
    qfloat_t factorial = QF_ONE;
    qcomplex_t rising = QC_ONE;
    qcomplex_t rising_derivative = QC_ZERO;
    qcomplex_t power = QC_ONE;
    qfloat_t power_step = qf_div(QF_ONE, qf_from_double((double)endpoint * endpoint));

    for (unsigned int n = 1u; n < endpoint; ++n) {
        qcomplex_t base = qc_make(qf_from_double((double)n), QF_ZERO);
        qfloat_t log_n = !integer_order || derivative_out ? qf_log(base.re) : QF_ZERO;
        qcomplex_t term = integer_order ? qc_pow(base, negative_order) :
                                            qc_exp(qci_mul_real(negative_order, log_n));

        sum = qc_add(sum, term);
        if (derivative_out)
            derivative = qc_sub(derivative, qci_mul_real(term, log_n));
    }

    {
        qcomplex_t s_minus_one = qc_sub(s, QC_ONE);
        qcomplex_t endpoint_power = integer_order ? qc_pow(endpoint_value, qc_add(negative_order, QC_ONE)) :
            qc_exp(qci_mul_real(qc_sub(QC_ONE, s), log_endpoint));
        qcomplex_t tail = qc_div(endpoint_power, s_minus_one);
        qcomplex_t half_power = qci_mul_double(integer_order ? qc_pow(endpoint_value, negative_order) :
            qc_exp(qci_mul_real(negative_order, log_endpoint)), 0.5);

        sum = qc_add(sum, tail);
        if (derivative_out) {
            qcomplex_t tail_derivative = qc_mul(
                endpoint_power,
                qc_sub(qc_neg(qc_div(qc_make(log_endpoint, QF_ZERO), s_minus_one)),
                       qci_inv(qci_sqr(s_minus_one))));

            derivative = qc_add(derivative, tail_derivative);
        }
        sum = qc_add(sum, half_power);
        if (derivative_out)
            derivative = qc_sub(derivative, qci_mul_real(half_power, log_endpoint));
    }

    for (size_t k = 0u; k < QFI_BERNOULLI_EVEN_TERM_COUNT; ++k) {
        unsigned int rising_count = (unsigned int)(2u * (k + 1u) - 1u);
        qfloat_t bernoulli = qc_bernoulli_even_term(k);
        qfloat_t coefficient;

        factorial = qf_mul_double(factorial, (double)(2u * k + 1u));
        factorial = qf_mul_double(factorial, (double)(2u * k + 2u));
        /* Extend the previous rising factorial by two factors, without division. */
        for (unsigned int j = k == 0u ? 0u : rising_count - 2u; j < rising_count; ++j) {
            qcomplex_t factor = qc_add(s, qc_make(qf_from_double((double)j), QF_ZERO));

            if (derivative_out)
                rising_derivative = qc_add(qc_mul(rising_derivative, factor), rising);
            rising = qc_mul(rising, factor);
        }
        if (k == 0u)
            power = integer_order ? qc_pow(endpoint_value, qc_sub(negative_order, QC_ONE)) :
                qc_exp(qci_mul_real(qc_neg(qc_add(s, qc_make(qf_from_double((double)rising_count), QF_ZERO))), log_endpoint));
        else
            power = qci_mul_real(power, power_step);
        coefficient = qf_div(bernoulli, factorial);
        sum = qc_add(sum, qci_mul_real(qc_mul(rising, power), coefficient));
        if (derivative_out)
            derivative = qc_add(
                derivative,
                qci_mul_real(qc_mul(qc_sub(rising_derivative, qci_mul_real(rising, log_endpoint)), power), coefficient));
    }

    if (value_out)
        *value_out = sum;
    if (derivative_out)
        *derivative_out = derivative;
}

static void qc_zetah_euler_maclaurin(qcomplex_t s, qcomplex_t a, qcomplex_t *value_out,
                                     qcomplex_t *derivative_out)
{
    const unsigned int term_count = 64u;
    bool integer_order = qc_zeta_integer_order(s);
    qcomplex_t negative_order = qc_neg(s);
    qcomplex_t sum = QC_ZERO;
    qcomplex_t derivative = QC_ZERO;
    qcomplex_t endpoint = qc_add(a, qc_make(qf_from_double((double)term_count), QF_ZERO));
    qcomplex_t log_endpoint = !integer_order || derivative_out ? qc_log(endpoint) : QC_ZERO;
    qfloat_t factorial = QF_ONE;
    qcomplex_t rising = QC_ONE;
    qcomplex_t rising_derivative = QC_ZERO;
    qcomplex_t power = QC_ONE;
    qcomplex_t power_step = qci_inv(qci_sqr(endpoint));

    for (unsigned int n = 0u; n < term_count; ++n) {
        qcomplex_t base = qc_add(a, qc_make(qf_from_double((double)n), QF_ZERO));
        qcomplex_t log_base = !integer_order || derivative_out ? qc_log(base) : QC_ZERO;
        qcomplex_t term = integer_order ? qc_pow(base, negative_order) : qc_exp(qc_mul(negative_order, log_base));

        sum = qc_add(sum, term);
        if (derivative_out)
            derivative = qc_sub(derivative, qc_mul(log_base, term));
    }

    {
        qcomplex_t s_minus_one = qc_sub(s, QC_ONE);
        qcomplex_t endpoint_power = integer_order ? qc_pow(endpoint, qc_add(negative_order, QC_ONE)) :
                                                     qc_exp(qc_mul(qc_sub(QC_ONE, s), log_endpoint));
        qcomplex_t tail = qc_div(endpoint_power, s_minus_one);
        qcomplex_t half_power = qci_mul_double(integer_order ? qc_pow(endpoint, negative_order) :
                                                                 qc_exp(qc_mul(negative_order, log_endpoint)), 0.5);

        sum = qc_add(sum, tail);
        if (derivative_out) {
            qcomplex_t tail_derivative = qc_mul(
                endpoint_power,
                qc_sub(qc_neg(qc_div(log_endpoint, s_minus_one)), qci_inv(qci_sqr(s_minus_one))));

            derivative = qc_add(derivative, tail_derivative);
        }
        sum = qc_add(sum, half_power);
        if (derivative_out)
            derivative = qc_sub(derivative, qc_mul(log_endpoint, half_power));
    }

    for (size_t k = 0u; k < QFI_BERNOULLI_EVEN_TERM_COUNT; ++k) {
        unsigned int rising_count = (unsigned int)(2u * (k + 1u) - 1u);
        qfloat_t bernoulli = qc_bernoulli_even_term(k);
        qfloat_t coefficient;

        factorial = qf_mul_double(factorial, (double)(2u * k + 1u));
        factorial = qf_mul_double(factorial, (double)(2u * k + 2u));
        /* Extend the previous rising factorial by two factors, without division. */
        for (unsigned int j = k == 0u ? 0u : rising_count - 2u; j < rising_count; ++j) {
            qcomplex_t factor = qc_add(s, qc_make(qf_from_double((double)j), QF_ZERO));

            if (derivative_out)
                rising_derivative = qc_add(qc_mul(rising_derivative, factor), rising);
            rising = qc_mul(rising, factor);
        }
        if (k == 0u)
            power = integer_order ? qc_pow(endpoint, qc_sub(negative_order, QC_ONE)) :
                qc_exp(qc_mul(qc_neg(qc_add(s, qc_make(qf_from_double((double)rising_count), QF_ZERO))),
                               log_endpoint));
        else
            power = qc_mul(power, power_step);
        coefficient = qf_div(bernoulli, factorial);
        sum = qc_add(sum, qci_mul_real(qc_mul(rising, power), coefficient));
        if (derivative_out)
            derivative = qc_add(
                derivative,
                qci_mul_real(qc_mul(qc_sub(rising_derivative, qc_mul(rising, log_endpoint)), power), coefficient));
    }

    if (value_out)
        *value_out = sum;
    if (derivative_out)
        *derivative_out = derivative;
}

/* Evaluate the Riemann zeta function across the complex analytic continuation. */
qcomplex_t qc_zeta(qcomplex_t s)
{
    qcomplex_t value;

    if (qf_eq(qc_imag(s), QF_ZERO))
        return qc_make(qf_zeta(qc_real(s)), QF_ZERO);
    if (qc_isnan(s) || qc_isinf(s))
        return QC_NAN;
    if (qf_lt(qc_real(s), QF_ZERO)) {
        qcomplex_t one_minus_s = qc_sub(QC_ONE, s);
        qcomplex_t two_power = qc_exp(qci_mul_real(s, qf_log(QF_TWO)));
        qcomplex_t pi_power = qc_exp(qci_mul_real(qc_sub(s, QC_ONE), qf_log(QF_PI)));
        qcomplex_t sine = qc_sin(qci_mul_real(s, qf_mul(QF_HALF, QF_PI)));

        return qc_mul(qc_mul(qc_mul(qc_mul(two_power, pi_power), sine), qc_gamma(one_minus_s)), qc_zeta(one_minus_s));
    }

    qc_zeta_euler_maclaurin(s, &value, NULL);
    return value;
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_zetainv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_zetainv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Refine the height-selected preimage before rounding its Cartesian components once. */
qcomplex_t qc_zetainvn(qcomplex_t y, qcomplex_t n)
{
    NUM_SCOPE(scope);
    number_t target = num_as_complex_prec(num_create_from_qcomplex(y), 106);
    number_t value = num_zetainvn(target, num_create_from_qcomplex(n));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the Hurwitz zeta function on its principal branch. */
qcomplex_t qc_zetah(qcomplex_t s, qcomplex_t a)
{
    qcomplex_t value;

    if (qf_eq(qc_imag(s), QF_ZERO) && qf_eq(qc_imag(a), QF_ZERO) && qf_gt(qc_real(a), QF_ZERO))
        return qc_make(qf_zetah(qc_real(s), qc_real(a)), QF_ZERO);
    if (qc_isnan(s) || qc_isnan(a) || qc_isinf(s) || qc_isinf(a))
        return QC_NAN;
    if (qf_eq(qc_real(s), QF_ONE) && qf_eq(qc_imag(s), QF_ZERO))
        return QC_INF;
    if (qf_eq(qc_imag(a), QF_ZERO) && qf_le(qc_real(a), QF_ZERO) &&
        qf_eq(qc_real(a), qf_floor(qc_real(a))))
        return QC_NAN;
    qc_zetah_euler_maclaurin(s, a, &value, NULL);
    return value;
}

/* Invert the named Hurwitz argument without changing either operand. */
qcomplex_t qc_invzetah_s(qcomplex_t y, qcomplex_t parameter)
{
    NUM_SCOPE(scope);
    number_t value = num_invzetah_s(num_as_complex_prec(num_create_from_qcomplex(y), 106),
                                    num_as_complex_prec(num_create_from_qcomplex(parameter), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Invert the named Hurwitz argument without changing either operand. */
qcomplex_t qc_invzetah_a(qcomplex_t y, qcomplex_t parameter)
{
    NUM_SCOPE(scope);
    number_t value = num_invzetah_a(num_as_complex_prec(num_create_from_qcomplex(y), 106),
                                    num_as_complex_prec(num_create_from_qcomplex(parameter), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the first Hurwitz zeta derivative with respect to its exponent. */
qcomplex_t qc_zatahp(qcomplex_t s, qcomplex_t a)
{
    qcomplex_t derivative;

    if (qf_eq(qc_imag(s), QF_ZERO) && qf_eq(qc_imag(a), QF_ZERO) && qf_gt(qc_real(a), QF_ZERO))
        return qc_make(qf_zatahp(qc_real(s), qc_real(a)), QF_ZERO);
    if (qc_isnan(s) || qc_isnan(a) || qc_isinf(s) || qc_isinf(a))
        return QC_NAN;
    if (qf_eq(qc_real(s), QF_ONE) && qf_eq(qc_imag(s), QF_ZERO))
        return qc_neg(QC_INF);
    if (qf_eq(qc_imag(a), QF_ZERO) && qf_le(qc_real(a), QF_ZERO) &&
        qf_eq(qc_real(a), qf_floor(qc_real(a))))
        return QC_NAN;
    qc_zetah_euler_maclaurin(s, a, NULL, &derivative);
    return derivative;
}

/* Evaluate the first derivative of the Riemann zeta function. */
qcomplex_t qc_zetap(qcomplex_t s)
{
    qcomplex_t derivative;

    if (qf_eq(qc_imag(s), QF_ZERO))
        return qc_make(qf_zetap(qc_real(s)), QF_ZERO);
    if (qc_isnan(s) || qc_isinf(s))
        return QC_NAN;
    if (qf_lt(qc_real(s), QF_ZERO)) {
        qcomplex_t one_minus_s = qc_sub(QC_ONE, s);
        qcomplex_t reflected = qc_zeta(one_minus_s);
        qcomplex_t logarithmic_derivative = qc_make(qf_add(qf_log(QF_TWO), qf_log(QF_PI)), QF_ZERO);
        qcomplex_t cotangent = qc_cot(qci_mul_real(s, qf_mul(QF_HALF, QF_PI)));

        logarithmic_derivative = qc_add(
            logarithmic_derivative, qci_mul_real(cotangent, qf_mul(QF_HALF, QF_PI)));
        logarithmic_derivative = qc_sub(logarithmic_derivative, qc_digamma(one_minus_s));
        logarithmic_derivative = qc_sub(logarithmic_derivative, qc_div(qc_zetap(one_minus_s), reflected));
        return qc_mul(qc_zeta(s), logarithmic_derivative);
    }

    qc_zeta_euler_maclaurin(s, NULL, &derivative);
    return derivative;
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_zetapinv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_zetapinv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Refine the principal complex gamma inverse with the guarded native family kernel. */
qcomplex_t qc_gammainv(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), QF_ZERO))
        return qc_make(qf_gammainv(qc_real(z)), QF_ZERO);
    NUM_SCOPE(scope);
    number_t value = num_gammainv(num_as_complex_prec(num_create_from_qcomplex(z), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the decreasing positive gamma inverse through the native scalar solver. */
qcomplex_t qc_gammainv_m1(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_gammainv_m1(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

qcomplex_t qc_beta(qcomplex_t a, qcomplex_t b)
{
    if (qf_eq(qc_imag(a), qf_from_double(0.0)) && qf_eq(qc_imag(b), qf_from_double(0.0)))
        return qc_make(qf_beta(qc_real(a), qc_real(b)), QF_ZERO);

    return qc_exp(qc_logbeta(a, b));
}

qcomplex_t qc_logbeta(qcomplex_t a, qcomplex_t b)
{
    if (qf_eq(qc_imag(a), qf_from_double(0.0)) && qf_eq(qc_imag(b), qf_from_double(0.0)))
        return qc_make(qf_logbeta(qc_real(a), qc_real(b)), QF_ZERO);

    return qc_sub(qc_add(qc_lgamma(a), qc_lgamma(b)), qc_lgamma(qc_add(a, b)));
}

/* Use the falling product for integer orders, including complex upper arguments. */
qcomplex_t qc_binomial(qcomplex_t a, qcomplex_t b)
{
    if (qf_eq(qc_imag(a), QF_ZERO) && qf_eq(qc_imag(b), QF_ZERO))
        return qc_make(qf_binomial(qc_real(a), qc_real(b)), QF_ZERO);

    qfloat_t order = qc_real(b);
    if (!qc_isnan(a) && !qc_isinf(a) && qf_eq(qc_imag(b), QF_ZERO) &&
        !qf_isnan(order) && !qf_isinf(order) && qf_eq(order, qf_floor(order))) {
        if (qf_lt(order, QF_ZERO))
            return QC_ZERO;
        if (qf_le(order, qf_from_double(4096.0))) {
            unsigned count = (unsigned)qf_to_double(order);
            qcomplex_t result = QC_ONE;
            for (unsigned j = 0; j < count; ++j) {
                qcomplex_t factor = qc_sub(a, qc_make(qf_from_double(j), QF_ZERO));
                result = qc_div(qc_mul(result, factor), qc_make(qf_from_double(j + 1u), QF_ZERO));
            }
            return result;
        }
    }

    /* C(a,b) = Γ(a+1) / (Γ(b+1) Γ(a-b+1)) */
    qcomplex_t a1 = qc_add(a, QC_ONE);
    qcomplex_t b1 = qc_add(b, QC_ONE);
    qcomplex_t amb1 = qc_add(qc_sub(a, b), QC_ONE);
    return qc_div(qc_gamma(a1), qc_mul(qc_gamma(b1), qc_gamma(amb1)));
}

qcomplex_t qc_beta_pdf(qcomplex_t x, qcomplex_t a, qcomplex_t b)
{
    if (qf_eq(qc_imag(x), qf_from_double(0.0)) && qf_eq(qc_imag(a), qf_from_double(0.0)) &&
        qf_eq(qc_imag(b), qf_from_double(0.0)))
        return qc_make(qf_beta_pdf(qc_real(x), qc_real(a), qc_real(b)), QF_ZERO);

    /* f(x; a, b) = x^(a-1) * (1-x)^(b-1) / B(a,b) */
    qcomplex_t one_minus_x = qc_sub(QC_ONE, x);
    qcomplex_t num = qc_mul(qc_pow(x, qc_sub(a, QC_ONE)), qc_pow(one_minus_x, qc_sub(b, QC_ONE)));
    return qc_div(num, qc_beta(a, b));
}

qcomplex_t qc_logbeta_pdf(qcomplex_t x, qcomplex_t a, qcomplex_t b)
{
    if (qf_eq(qc_imag(x), qf_from_double(0.0)) && qf_eq(qc_imag(a), qf_from_double(0.0)) &&
        qf_eq(qc_imag(b), qf_from_double(0.0)))
        return qc_make(qf_logbeta_pdf(qc_real(x), qc_real(a), qc_real(b)), QF_ZERO);

    /* log f(x; a,b) = (a-1)log(x) + (b-1)log(1-x) - log B(a,b) */
    return qc_sub(qc_add(qc_mul(qc_sub(a, QC_ONE), qc_log(x)), qc_mul(qc_sub(b, QC_ONE), qc_log(qc_sub(QC_ONE, x)))),
                  qc_logbeta(a, b));
}

qcomplex_t qc_normal_pdf(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)))
        return qc_make(qf_normal_pdf(qc_real(z)), QF_ZERO);

    /* φ(z) = exp(-z²/2) / sqrt(2π) */
    return qci_mul_real(qc_exp(qci_mul_double(qci_sqr(z), -0.5)), QF_INV_SQRT_2PI);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_normal_pdfinv(qcomplex_t y)
{
    qcomplex_t peak = qc_normal_pdf(QC_ZERO);
    if (qf_eq(qc_real(y), qc_real(peak)) && qf_eq(qc_imag(y), qc_imag(peak))) return QC_ZERO;
    NUM_SCOPE(scope);
    number_t value = num_normal_pdfinv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Preserve the Gaussian negative tail through the complementary error function. */
qcomplex_t qc_normal_cdf(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)))
        return qc_make(qf_normal_cdf(qc_real(z)), QF_ZERO);

    /* Φ(z) = erfc(-z / sqrt(2)) / 2 preserves the negative tail. */
    return qci_mul_double(qc_erfc(qci_div_real(qc_neg(z), QF_SQRT2)), 0.5);
}

qcomplex_t qc_normal_logpdf(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)))
        return qc_make(qf_normal_logpdf(qc_real(z)), QF_ZERO);

    /* log φ(z) = -z²/2 - log(2π)/2 */
    return qc_sub(qci_mul_double(qci_sqr(z), -0.5), QC_LOG_SQRT_2PI);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_normal_logpdfinv(qcomplex_t y)
{
    qcomplex_t peak = qc_normal_logpdf(QC_ZERO);
    if (qf_eq(qc_real(y), qc_real(peak)) && qf_eq(qc_imag(y), qc_imag(peak))) return QC_ZERO;
    NUM_SCOPE(scope);
    number_t value = num_normal_logpdfinv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

static qcomplex_t qc_lambert_w_series_guess(qcomplex_t z, int branch)
{
    qcomplex_t ez = qci_mul_real(z, QF_E);
    qcomplex_t p = qc_sqrt(qci_mul_double(qc_add(QC_ONE, ez), 2.0));
    qcomplex_t p2 = qci_sqr(p);
    qcomplex_t p3 = qc_mul(p2, p);
    qcomplex_t sign_p = (branch == -1) ? qc_neg(p) : p;
    qcomplex_t sign_p3 = (branch == -1) ? qc_neg(p3) : p3;
    qcomplex_t w = QC_NEG_ONE;

    w = qc_add(w, sign_p);
    w = qc_sub(w, qci_mul_real(p2, QF_ONE_THIRD));
    w = qc_add(w, qci_mul_real(sign_p3, QFI_ELEVEN_OVER_SEVENTY_TWO));
    return w;
}

static qcomplex_t qc_lambert_w_asymptotic_guess(qcomplex_t z, int branch)
{
    qfloat_t two_pi = qf_mul_double(QF_PI, 2.0);
    qcomplex_t L1 = qc_log(z);
    L1 = qc_make(qc_real(L1), qf_add(qc_imag(L1), qf_mul_double(two_pi, (double)branch)));

    if (qf_eq(qc_abs2_local(L1), QF_ZERO))
        return L1;

    qcomplex_t L2 = qc_log(L1);
    return qc_add(qc_sub(L1, L2), qc_div(L2, L1));
}

static qcomplex_t qc_lambert_Wm1_complex(qcomplex_t z)
{
    qfloat_t zero_tol = qf_from_double(1e-30);

    if (qc_isnan(z))
        return qc_make(QF_NAN, QF_NAN);

    if (qf_eq(qc_imag(z), qf_from_double(0.0)) && qf_ge(qc_real(z), QF_NEG_INV_E) && qf_lt(qc_real(z), QF_ZERO))
        return qc_make(qf_lambert_Wm1(qc_real(z)), QF_ZERO);

    if (qf_eq(qc_real(z), QF_ZERO) && qf_eq(qc_imag(z), QF_ZERO))
        return qc_make(QF_NINF, QF_NAN);

    qcomplex_t branch_probe = qc_add(qci_mul_real(z, QF_E), QC_ONE);
    qcomplex_t w = qf_lt(qc_abs2_local(branch_probe), qf_from_double(0.0625)) ? qc_lambert_w_series_guess(z, -1)
                                                                              : qc_lambert_w_asymptotic_guess(z, -1);

    for (int i = 0; i < QC_LAMBERT_WM1_HALLEY_MAX_STEPS; i++) {
        qcomplex_t ew = qc_exp(w);
        qcomplex_t wew = qc_mul(w, ew);
        qcomplex_t f = qc_sub(wew, z);
        qcomplex_t wp1 = qc_add(w, QC_ONE);
        qcomplex_t denom;

        if (qci_abs_lt(wp1, zero_tol)) {
            denom = ew;
        } else {
            qcomplex_t halley_corr = qc_div(qc_mul(qc_add(w, QC_TWO), f), qci_mul_double(wp1, 2.0));
            denom = qc_sub(qc_mul(ew, wp1), halley_corr);
        }

        qcomplex_t delta = qc_div(f, denom);
        w = qc_sub(w, delta);

        if (qf_lt(qc_abs2_local(delta), qf_mul(zero_tol, zero_tol)))
            break;
    }

    return w;
}

qcomplex_t qc_lambert_Wm1(qcomplex_t z)
{
    return qc_lambert_Wm1_complex(z);
}

qcomplex_t qc_lambert_Wn(int branch, qcomplex_t z)
{
    qfloat_t zero_tol = qf_from_double(1e-30);
    qcomplex_t w;

    if (branch == 0)
        return qc_productlog(z);
    if (branch == -1)
        return qc_lambert_Wm1_complex(z);
    if (qc_isnan(z))
        return QC_NAN;
    if (qf_eq(qc_real(z), QF_ZERO) && qf_eq(qc_imag(z), QF_ZERO))
        return QC_NAN;

    w = qc_lambert_w_asymptotic_guess(z, branch);

    for (int i = 0; i < QC_LAMBERT_WM1_HALLEY_MAX_STEPS; i++) {
        qcomplex_t ew = qc_exp(w);
        qcomplex_t wew = qc_mul(w, ew);
        qcomplex_t f = qc_sub(wew, z);
        qcomplex_t wp1 = qc_add(w, QC_ONE);
        qcomplex_t denom;

        if (qci_abs_lt(wp1, zero_tol)) {
            denom = ew;
        } else {
            qcomplex_t halley_corr = qc_div(qc_mul(qc_add(w, QC_TWO), f), qci_mul_double(wp1, 2.0));
            denom = qc_sub(qc_mul(ew, wp1), halley_corr);
        }

        qcomplex_t delta = qc_div(f, denom);
        w = qc_sub(w, delta);

        if (qf_lt(qc_abs2_local(delta), qf_mul(zero_tol, zero_tol)))
            break;
    }

    return w;
}

qcomplex_t qc_productlog(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)) && qf_ge(qc_real(z), QF_NEG_INV_E))
        return qc_make(qf_productlog(qc_real(z)), QF_ZERO);

    /* Halley iteration on the principal branch: w e^w = z.
     * Near zero the principal solution is near z itself; starting at log(z)
     * can converge to a non-principal branch. */
    qcomplex_t w = qf_lt(qc_abs2_local(z), qf_from_double(0.25)) ? z : qc_log(z);
    for (int i = 0; i < QC_PRODUCTLOG_HALLEY_MAX_STEPS; i++) {
        qcomplex_t ew = qc_exp(w);
        qcomplex_t wew = qc_mul(w, ew);
        qcomplex_t f = qc_sub(wew, z);
        qcomplex_t wp1 = qc_add(w, QC_ONE);
        qcomplex_t f1 = qc_mul(ew, wp1);
        qcomplex_t f2 = qc_mul(ew, qc_add(w, QC_TWO));
        qcomplex_t corr2 = qci_mul_double(qc_mul(qc_div(f, f1), f2), 0.5);
        qcomplex_t delta = qc_div(f, qc_sub(f1, corr2));
        w = qc_sub(w, delta);
        if (qci_abs_lt(delta, qf_from_double(1e-30)))
            break;
    }
    return w;
}

static qcomplex_t qc_gammainc_lower_series(qcomplex_t s, qcomplex_t x)
{
    qfloat_t tol = qf_from_double(1e-30);

    qcomplex_t term = qci_inv(s);
    qcomplex_t sum = term;

    for (int i = 1; i < QC_GAMMAINC_SERIES_MAX_TERMS; i++) {
        term = qc_mul(term, qc_div(x, qc_add(s, qc_make(qf_from_double((double)i), QF_ZERO))));
        sum = qc_add(sum, term);
        if (qci_abs_lt(term, qf_mul(tol, qc_abs(sum))))
            break;
    }

    return qc_mul(qc_mul(qc_pow(x, s), qc_exp(qc_neg(x))), sum);
}

qcomplex_t qc_gammainc_lower(qcomplex_t s, qcomplex_t x)
{
    if (qf_eq(qc_imag(s), qf_from_double(0.0)) && qf_eq(qc_imag(x), qf_from_double(0.0)))
        return qc_make(qf_gammainc_lower(qc_real(s), qc_real(x)), QF_ZERO);

    return qc_gammainc_lower_series(s, x);
}

qcomplex_t qc_gammainc_upper(qcomplex_t s, qcomplex_t x)
{
    if (qf_eq(qc_imag(s), qf_from_double(0.0)) && qf_eq(qc_imag(x), qf_from_double(0.0)))
        return qc_make(qf_gammainc_upper(qc_real(s), qc_real(x)), QF_ZERO);

    return qc_sub(qc_gamma(s), qc_gammainc_lower_series(s, x));
}

qcomplex_t qc_gammainc_P(qcomplex_t s, qcomplex_t x)
{
    if (qf_eq(qc_imag(s), qf_from_double(0.0)) && qf_eq(qc_imag(x), qf_from_double(0.0)))
        return qc_make(qf_gammainc_P(qc_real(s), qc_real(x)), QF_ZERO);

    return qc_div(qc_gammainc_lower_series(s, x), qc_gamma(s));
}

qcomplex_t qc_gammainc_Q(qcomplex_t s, qcomplex_t x)
{
    if (qf_eq(qc_imag(s), qf_from_double(0.0)) && qf_eq(qc_imag(x), qf_from_double(0.0)))
        return qc_make(qf_gammainc_Q(qc_real(s), qc_real(x)), QF_ZERO);

    return qc_sub(QC_ONE, qc_gammainc_P(s, x));
}

qcomplex_t qc_Ei(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)))
        return qc_make(qf_Ei(qc_real(z)), QF_ZERO);

    /* Ei(z) = γ + log(z) + Σ_{k=1}^∞ z^k / (k × k!) */
    qfloat_t tol = qf_from_double(1e-30);
    qcomplex_t sum = qc_add(QC_EULER_MASCHERONI, qc_log(z));

    qfloat_t one = qf_from_double(1.0);
    qfloat_t kf = one;   /* k */
    qfloat_t fact = one; /* k! */
    qcomplex_t term = z; /* z^k */

    for (int k = 1; k < QC_EI_SERIES_MAX_TERMS; k++) {
        qcomplex_t add = qci_div_real(term, qf_mul(kf, fact));
        sum = qc_add(sum, add);
        if (qci_abs_lt(add, qf_mul(tol, qc_abs(sum))))
            break;
        kf = qf_add(kf, one);
        fact = qf_mul(fact, kf);
        term = qc_mul(term, z);
    }
    return sum;
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_invEi(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_invEi(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the principal logarithmic integral. */
qcomplex_t qc_Li(qcomplex_t z)
{
    return qc_Ei(qc_log(z));
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_invLi(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_invLi(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the principal E1 branch, including its off-axis logarithmic correction. */
qcomplex_t qc_E1(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), qf_from_double(0.0)))
        return qc_make(qf_E1(qc_real(z)), QF_ZERO);

    qcomplex_t result = qc_neg(qc_Ei(qc_neg(z)));
    qfloat_t correction = qf_gt(qc_imag(z), QF_ZERO) ? QF_PI : qf_neg(QF_PI);
    return qc_sub(result, qc_make(QF_ZERO, correction));
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_invE1(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_invE1(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

static int qc_to_integer_order(qcomplex_t value, int *order)
{
    double raw;
    double rounded;

    if (!order || !qf_eq(qc_imag(value), QF_ZERO) || qf_isnan(qc_real(value)) || qf_isinf(qc_real(value)))
        return 0;

    raw = qf_to_double(qc_real(value));
    rounded = nearbyint(raw);
    if (fabs(raw - rounded) > 1e-28 || rounded < (double)INT_MIN || rounded > (double)INT_MAX)
        return 0;

    *order = (int)rounded;
    return 1;
}

static qcomplex_t qc_polylog_series_int(int order, qcomplex_t z)
{
    qcomplex_t sum = QC_ZERO;
    qcomplex_t term = z;
    qfloat_t tol = qf_from_double(1e-34);

    for (int k = 1; k < QC_POLYLOG_SERIES_MAX_TERMS; ++k) {
        qfloat_t denom = qf_pow_int(qf_from_double((double)k), order);
        qcomplex_t add = qci_div_real(term, denom);

        sum = qc_add(sum, add);
        if (qci_abs_le(add, qf_mul(tol, qf_add(QF_ONE, qc_abs(sum)))))
            break;
        term = qc_mul(term, z);
    }

    return sum;
}

qcomplex_t qc_dilog(qcomplex_t z)
{
    qcomplex_t pi2_over_6;
    qcomplex_t log_term;
    qcomplex_t inner;

    if (qc_isnan(z) || qc_isinf(z))
        return QC_NAN;
    if (qc_eq(z, QC_ZERO))
        return QC_ZERO;
    if (qc_eq(z, QC_ONE))
        return qc_make(qf_div(qf_mul(QF_PI, QF_PI), qf_from_double(6.0)), QF_ZERO);
    if (qf_eq(qc_imag(z), QF_ZERO) && qf_le(qc_real(z), QF_ONE))
        return qc_make(qf_dilog(qc_real(z)), QF_ZERO);

    if (qci_abs_gt(z, QF_ONE)) {
        qcomplex_t inv_z = qci_inv(z);
        qcomplex_t log_neg_z = qc_log(qc_neg(z));
        qcomplex_t half_log_sq = qci_mul_double(qci_sqr(log_neg_z), 0.5);

        inner = qc_dilog(inv_z);
        pi2_over_6 = qc_make(qf_div(qf_mul(QF_PI, QF_PI), qf_from_double(6.0)), QF_ZERO);
        return qc_neg(qc_add(qc_add(inner, pi2_over_6), half_log_sq));
    }

    if (qci_abs_lt(qc_sub(QC_ONE, z), qf_from_double(0.5))) {
        qcomplex_t one_minus_z = qc_sub(QC_ONE, z);

        pi2_over_6 = qc_make(qf_div(qf_mul(QF_PI, QF_PI), qf_from_double(6.0)), QF_ZERO);
        log_term = qc_mul(qc_log(z), qc_log(one_minus_z));
        inner = qc_dilog(one_minus_z);
        return qc_sub(qc_sub(pi2_over_6, log_term), inner);
    }

    return qc_polylog_series_int(2, z);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_diloginv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_diloginv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

qcomplex_t qc_polylog(qcomplex_t s, qcomplex_t z)
{
    int order;

    if (!qc_to_integer_order(s, &order))
        return QC_NAN;
    if (order < 0)
        return QC_NAN;
    if (order == 0)
        return qc_div(z, qc_sub(QC_ONE, z));
    if (order == 1)
        return qc_polylog1(z);
    if (order == 2)
        return qc_dilog(z);
    if (qci_abs_ge(z, qf_from_double(0.95)))
        return QC_NAN;

    return qc_polylog_series_int(order, z);
}

/* Evaluate the order-one polylogarithm on the complex principal branch. */
qcomplex_t qc_polylog1(qcomplex_t z)
{
    return qc_neg(qc_log(qc_sub(QC_ONE, z)));
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_polylog1inv(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_polylog1inv(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Evaluate the Lerch transcendent in the defining complex convergence domain. */
qcomplex_t qc_lerch_phi(qcomplex_t z, qcomplex_t s, qcomplex_t a)
{
    qcomplex_t sum = QC_ZERO;
    qcomplex_t power = QC_ONE;
    const qfloat_t tolerance = qf_from_double(1e-34);

    if (qc_isnan(z) || qc_isnan(s) || qc_isnan(a))
        return QC_NAN;
    if (qc_eq(z, QC_ZERO))
        return qc_pow(a, qc_neg(s));
    if (qc_eq(s, QC_ZERO))
        return qci_inv(qc_sub(QC_ONE, z));
    if (qc_eq(z, QC_ONE))
        return qc_zetah(s, a);
    if (qci_abs_ge(z, QF_ONE))
        return QC_NAN;
    for (long k = 0L; k < QC_POLYLOG_SERIES_MAX_TERMS; ++k) {
        qcomplex_t shift = qc_add(a, qc_make(qf_from_double((double)k), QF_ZERO));
        qcomplex_t term = qc_div(power, qc_pow(shift, s));

        sum = qc_add(sum, term);
        if (k > 8L && qci_abs_le(term, qf_mul(tolerance, qf_add(QF_ONE, qc_abs(sum)))))
            return sum;
        power = qc_mul(power, z);
    }
    return QC_NAN;
}

/* Evaluate the finite logarithmic sum directly because its degree is finite. */
qcomplex_t qc_harmonic_poly(unsigned long degree, qcomplex_t argument)
{
    qcomplex_t sum = QC_ZERO;
    qcomplex_t power = argument;

    for (unsigned long k = 1ul; k <= degree; ++k) {
        sum = qc_add(sum, qci_div_real(power, qf_from_double((double)k)));
        if (k == degree)
            break;
        power = qc_mul(power, argument);
    }
    return sum;
}

static int qc_lauricella_append(qcomplex_t **values, size_t *count, size_t *capacity, qcomplex_t value)
{
    qcomplex_t *grown;
    size_t next_capacity;

    if (!values || !count || !capacity || *count >= QC_LAURICELLA_MAX_COEFFICIENTS)
        return 0;
    if (*count < *capacity) {
        (*values)[(*count)++] = value;
        return 1;
    }

    next_capacity = *capacity == 0u ? QC_LAURICELLA_INITIAL_CAPACITY : *capacity * 2u;
    if (next_capacity > QC_LAURICELLA_MAX_COEFFICIENTS)
        next_capacity = QC_LAURICELLA_MAX_COEFFICIENTS;
    grown = realloc(*values, next_capacity * sizeof(*grown));
    if (!grown)
        return 0;
    *values = grown;
    *capacity = next_capacity;
    (*values)[(*count)++] = value;
    return 1;
}

static int qc_lauricella_factor(qcomplex_t parameter, qcomplex_t variable, qfloat_t tolerance, qcomplex_t **values_out,
                                size_t *count_out)
{
    qcomplex_t *values = NULL;
    qcomplex_t term = QC_ONE;
    qfloat_t magnitude_sum = QF_ZERO;
    qfloat_t previous_magnitude = QF_INF;
    size_t count = 0u;
    size_t capacity = 0u;
    unsigned int small_terms = 0u;

    if (!values_out || !count_out)
        return 0;

    for (size_t k = 0u; k < QC_LAURICELLA_MAX_COEFFICIENTS; ++k) {
        qfloat_t magnitude = qc_abs(term);
        qfloat_t scale;

        if (k > 0u && qc_eq(term, QC_ZERO)) {
            *values_out = values;
            *count_out = count;
            return 1;
        }
        if (!qc_lauricella_append(&values, &count, &capacity, term)) {
            free(values);
            return 0;
        }
        magnitude_sum = qf_add(magnitude_sum, magnitude);
        scale = qf_mul(tolerance, qf_add(QF_ONE, magnitude_sum));

        if (k >= 8u && qf_le(magnitude, scale) && qf_le(magnitude, previous_magnitude)) {
            ++small_terms;
            if (small_terms >= QC_LAURICELLA_SMALL_TERM_RUN) {
                *values_out = values;
                *count_out = count;
                return 1;
            }
        } else {
            small_terms = 0u;
        }
        previous_magnitude = magnitude;
        qcomplex_t index = qc_make(qf_from_double((double)k), QF_ZERO);
        qfloat_t next_index = qf_from_double((double)(k + 1u));
        term = qc_mul(term, qc_mul(qci_div_real(qc_add(parameter, index), next_index), variable));
        if (qc_isnan(term) || qc_isinf(term)) {
            free(values);
            return 0;
        }
    }

    free(values);
    return 0;
}

qcomplex_t qc_lauricella_F(qcomplex_t a, const qcomplex_t *b, qcomplex_t c, const qcomplex_t *x, size_t variable_count)
{
    qcomplex_t *coefficients = NULL;
    qcomplex_t sum = QC_ONE;
    qcomplex_t ratio = QC_ONE;
    qfloat_t tol = qf_from_double(1e-34);
    size_t coefficient_count = 1u;
    int small_terms = 0;

    if ((variable_count > 0u && (!b || !x)) || qc_isnan(a) || qc_isnan(c) || qc_isinf(a) || qc_isinf(c))
        return QC_NAN;
    if (variable_count == 0u)
        return QC_ONE;
    for (size_t i = 0u; i < variable_count; ++i) {
        if (qc_isnan(b[i]) || qc_isinf(b[i]) || qc_isnan(x[i]) || qc_isinf(x[i]) || qci_abs_ge(x[i], QF_ONE))
            return QC_NAN;
    }

    coefficients = malloc(sizeof(*coefficients));
    if (!coefficients)
        return QC_NAN;
    coefficients[0] = QC_ONE;

    for (size_t i = 0u; i < variable_count; ++i) {
        qcomplex_t *factor = NULL;
        qcomplex_t *next;
        size_t factor_count = 0u;
        size_t next_count;

        if (!qc_lauricella_factor(b[i], x[i], tol, &factor, &factor_count) || factor_count == 0u ||
            factor_count > QC_LAURICELLA_MAX_COEFFICIENTS - coefficient_count + 1u) {
            free(factor);
            free(coefficients);
            return QC_NAN;
        }
        next_count = coefficient_count + factor_count - 1u;
        next = calloc(next_count, sizeof(*next));
        if (!next) {
            free(factor);
            free(coefficients);
            return QC_NAN;
        }
        for (size_t m = 0u; m < coefficient_count; ++m) {
            for (size_t k = 0u; k < factor_count; ++k) {
                next[m + k] = qc_add(next[m + k], qc_mul(coefficients[m], factor[k]));
            }
        }
        free(factor);
        free(coefficients);
        coefficients = next;
        coefficient_count = next_count;
    }

    for (size_t total = 1u; total < coefficient_count; ++total) {
        qcomplex_t index = qc_make(qf_from_double((double)(total - 1u)), QF_ZERO);
        qcomplex_t denominator = qc_add(c, index);
        qcomplex_t contribution;
        qfloat_t scale;

        if (qc_eq(denominator, QC_ZERO)) {
            free(coefficients);
            return QC_NAN;
        }
        ratio = qc_mul(ratio, qc_div(qc_add(a, index), denominator));
        contribution = qc_mul(ratio, coefficients[total]);
        sum = qc_add(sum, contribution);
        scale = qf_mul(tol, qf_add(QF_ONE, qc_abs(sum)));
        small_terms = qci_abs_le(contribution, scale) ? small_terms + 1 : 0;
        if (small_terms >= 8)
            break;
    }

    free(coefficients);
    return sum;
}

qcomplex_t qc_hypergeometric_pFq(const qcomplex_t *upper, size_t upper_count, const qcomplex_t *lower,
                                 size_t lower_count, qcomplex_t argument)
{
    qcomplex_t sum = QC_ONE;
    qcomplex_t term = QC_ONE;
    qfloat_t tolerance = qf_from_double(1e-34);
    bool terminating = false;

    if ((upper_count > 0u && !upper) || (lower_count > 0u && !lower) || qc_isnan(argument) || qc_isinf(argument))
        return QC_NAN;

    for (size_t i = 0u; i < upper_count; ++i) {
        qfloat_t real = qc_real(upper[i]);

        if (qc_isnan(upper[i]) || qc_isinf(upper[i]))
            return QC_NAN;
        if (qf_eq(qc_imag(upper[i]), QF_ZERO) && qf_le(real, QF_ZERO) && qf_eq(real, qf_floor(real)))
            terminating = true;
    }
    for (size_t i = 0u; i < lower_count; ++i) {
        if (qc_isnan(lower[i]) || qc_isinf(lower[i]))
            return QC_NAN;
    }

    if (!terminating) {
        if (upper_count > lower_count + 1u)
            return QC_NAN;
        if (upper_count == lower_count + 1u && qci_abs_ge(argument, QF_ONE))
            return QC_NAN;
    }

    for (int k = 0; k < QC_HYPERGEOMETRIC_SERIES_MAX_TERMS; ++k) {
        qcomplex_t index = qc_make(qf_from_double((double)k), QF_ZERO);
        qcomplex_t next_index = qc_make(qf_from_double((double)(k + 1)), QF_ZERO);
        qcomplex_t numerator = QC_ONE;
        qcomplex_t denominator = next_index;
        qcomplex_t next_sum;
        qfloat_t scale;

        for (size_t i = 0u; i < upper_count; ++i)
            numerator = qc_mul(numerator, qc_add(upper[i], index));
        for (size_t i = 0u; i < lower_count; ++i)
            denominator = qc_mul(denominator, qc_add(lower[i], index));
        if (qc_eq(denominator, QC_ZERO))
            return QC_NAN;
        term = qc_mul(term, qc_mul(argument, qc_div(numerator, denominator)));
        if (qc_eq(term, QC_ZERO))
            return sum;
        next_sum = qc_add(sum, term);
        scale = qf_mul(tolerance, qf_add(QF_ONE, qc_abs(next_sum)));
        sum = next_sum;
        if (qci_abs_le(term, scale))
            return sum;
    }

    return QC_NAN;
}

qcomplex_t qc_legendre_chi(qcomplex_t s, qcomplex_t z)
{
    int order;
    qcomplex_t z_sq;
    qcomplex_t pos;
    qcomplex_t neg;

    if (!qc_to_integer_order(s, &order))
        return QC_NAN;
    if (order < 0)
        return QC_NAN;
    if (order == 0) {
        z_sq = qci_sqr(z);
        return qc_div(z, qc_sub(QC_ONE, z_sq));
    }
    if (order == 1)
        return qc_atanh(z);

    pos = qc_polylog(s, z);
    neg = qc_polylog(s, qc_neg(z));
    return qci_mul_double(qc_sub(pos, neg), 0.5);
}
