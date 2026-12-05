/**
 * @file qcomplex_special.c
 * @brief Orthogonal polynomial recurrences and scalar signal functions.
 *
 * Groups the small algebraic function families implemented directly with qcomplex arithmetic: Chebyshev and
 * Hermite recurrences, sign and step conventions, pulse profiles, normalised sinc and its selected inverse. They retain
 * their existing domain and endpoint behaviour and remain separate from the guarded cylindrical-function adapters.
 */

#include "number-t.h"
#include "qcomplex-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "internal/number_internal.h"
#define MARS_QCOMPLEX_INTERNAL_ACCESS
#include "qcomplex_internal.h"

static qcomplex_t polynomial(unsigned long degree, qcomplex_t x, unsigned family)
{
    if (degree == 0ul)
        return QC_ONE;
    qcomplex_t previous = QC_ONE;
    qcomplex_t twice_x = qc_add(x, x);
    qcomplex_t current = family == 0u ? x : twice_x;
    for (unsigned long k = 1ul; k < degree; ++k) {
        qcomplex_t weighted = previous;
        if (family == 2u) {
            double factor = 2 * (double)k;
            weighted = qci_mul_double(previous, factor);
        }
        qcomplex_t next = qc_sub(qc_mul(twice_x, current), weighted);
        previous = current;
        current = next;
    }
    return current;
}

/* Evaluate the first-kind Chebyshev polynomial by its three-term recurrence. */
qcomplex_t qc_chebyshev_Tn(unsigned long degree, qcomplex_t x) { return polynomial(degree, x, 0u); }

/* Evaluate the second-kind Chebyshev polynomial by its three-term recurrence. */
qcomplex_t qc_chebyshev_Un(unsigned long degree, qcomplex_t x) { return polynomial(degree, x, 1u); }

/* Evaluate the physicists' Hermite polynomial by its three-term recurrence. */
qcomplex_t qc_hermite_Hn(unsigned long degree, qcomplex_t x) { return polynomial(degree, x, 2u); }

/* Real support functions have no ordered complex continuation. */
static qcomplex_t signal_real(qcomplex_t z, qfloat_t (*function)(qfloat_t))
{
    return qf_eq(qc_imag(z), QF_ZERO) ? qc_make(function(qc_real(z)), QF_ZERO) : qc_make(QF_NAN, QF_NAN);
}

/* Normalise finite complex directions after scaling, retaining the exact real-axis convention. */
qcomplex_t qc_sgn(qcomplex_t z)
{
    if (qf_eq(z.im, QF_ZERO))
        return qc_make(qf_sgn(z.re), QF_ZERO);
    if (qc_isnan(z) || qc_isinf(z))
        return QC_NAN;
    if (qf_eq(z.re, QF_ZERO))
        return qc_make(QF_ZERO, qf_sgn(z.im));
    qfloat_t real = qf_abs(z.re), imaginary = qf_abs(z.im);
    qfloat_t scale = qf_gt(real, imaginary) ? real : imaginary;
    qcomplex_t scaled = qc_make(qf_div(z.re, scale), qf_div(z.im, scale));
    qfloat_t magnitude = qc_abs(scaled);
    return qc_make(qf_div(scaled.re, magnitude), qf_div(scaled.im, magnitude));
}
/* Restrict the unit step to real arguments. */
qcomplex_t qc_step(qcomplex_t z) { return signal_real(z, qf_step); }
/* Restrict the rectangular pulse to real arguments. */
qcomplex_t qc_rect(qcomplex_t z) { return signal_real(z, qf_rect); }
/* Restrict the triangular pulse to real arguments. */
qcomplex_t qc_tri(qcomplex_t z) { return signal_real(z, qf_tri); }
/* Restrict the radial aperture profile to real arguments. */
qcomplex_t qc_circ(qcomplex_t z) { return signal_real(z, qf_circ); }

/* Evaluate the entire normalised sinc function. */
qcomplex_t qc_sinc(qcomplex_t z)
{
    if (qf_eq(qc_real(z), QF_ZERO) && qf_eq(qc_imag(z), QF_ZERO))
        return qc_make(QF_ONE, QF_ZERO);
    qcomplex_t angle = qci_mul_real(z, QF_PI);
    return qc_div(qc_sin(angle), angle);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qcomplex_t qc_invsinc(qcomplex_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_invsinc(num_as_complex_prec(num_create_from_qcomplex(y), 106));
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}
