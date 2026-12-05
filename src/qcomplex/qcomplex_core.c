/**
 * @file qcomplex_core.c
 * @brief Complex-double-double value construction and predicates.
 *
 * Constructs by-value complex objects and classifies finite, infinite and NaN components. Arithmetic and
 * special-function units share these checks and guarded magnitude comparisons for convergence and domain bounds.
 *
 * This implements fixed double-double complex arithmetic for qcomplex_t. It is distinct from configurable
 * multiprecision complex arithmetic in the number module.
 */

#include <math.h>

#include "qcomplex-t.h"
#define MARS_SHARED_QFLOAT_INTERNAL_ACCESS
#include "internal/qfloat_internal.h"
#define MARS_QCOMPLEX_INTERNAL_ACCESS
#include "qcomplex_internal.h"

/* Draw real and imaginary coordinates independently on the fixed double-double grid. */
qcomplex_t qc_rand(void)
{
    qfloat_t real = qf_rand();
    if (qf_isnan(real))
        return QC_NAN;
    qfloat_t imaginary = qf_rand();
    return qf_isnan(imaginary) ? QC_NAN : qc_make(real, imaginary);
}

/* Return the actual modulus through the scaled real hypotenuse kernel. */
qfloat_t qc_abs(qcomplex_t z)
{
    return qf_hypot(qc_real(z), qc_imag(z));
}

/* Return -1, 0 or 1 for an ordered magnitude comparison, or 2 for an unordered NaN operand. */
static int magnitude_compare(qcomplex_t z, qfloat_t bound)
{
    if (isnan(z.re.hi) || isnan(z.re.lo) || isnan(z.im.hi) || isnan(z.im.lo) ||
        isnan(bound.hi) || isnan(bound.lo))
        return 2;
    if (isinf(z.re.hi) || isinf(z.im.hi))
        return isinf(bound.hi) && !signbit(bound.hi) ? 0 : 1;
    if (isinf(bound.hi))
        return signbit(bound.hi) ? 1 : -1;
    if (qf_le(bound, QF_ZERO))
        return qc_eq(z, QC_ZERO) && qf_eq(bound, QF_ZERO) ? 0 : 1;

    qfloat_t real = qf_abs(z.re), imaginary = qf_abs(z.im);
    if (qf_gt(real, bound) || qf_gt(imaginary, bound))
        return 1;
    if (bound.hi < 0x1p-450 || bound.hi > 0x1p450) {
        int exponent;
        frexp(bound.hi, &exponent);
        real = (qfloat_t){ldexp(real.hi, -exponent), ldexp(real.lo, -exponent)};
        imaginary = (qfloat_t){ldexp(imaginary.hi, -exponent), ldexp(imaginary.lo, -exponent)};
        bound = (qfloat_t){ldexp(bound.hi, -exponent), ldexp(bound.lo, -exponent)};
    }
    if (qf_lt(qf_add(real, imaginary), bound))
        return -1;

    qfloat_t square = qf_add(qf_sqr(real), qf_sqr(imaginary));
    qfloat_t bound_square = qf_sqr(bound);
    qfloat_t difference = qf_sub(square, bound_square);
    /* Retain native magnitude rounding near the boundary, rather than changing iteration cut-offs. */
    if (fabs(difference.hi) <= bound_square.hi * 0x1p-96)
        return qf_cmp(qf_hypot(real, imaginary), bound);
    return difference.hi < 0 ? -1 : 1;
}

/* Compare a magnitude strictly with a real upper bound without constructing it unnecessarily. */
bool qci_abs_lt(qcomplex_t z, qfloat_t bound)
{
    return magnitude_compare(z, bound) == -1;
}

/* Preserve inclusive magnitude bounds, including equality on either coordinate axis. */
bool qci_abs_le(qcomplex_t z, qfloat_t bound)
{
    return magnitude_compare(z, bound) <= 0;
}

/* Compare a magnitude strictly with a real lower bound. */
bool qci_abs_gt(qcomplex_t z, qfloat_t bound)
{
    return magnitude_compare(z, bound) == 1;
}

/* Exclude unordered operands from inclusive lower-bound comparisons. */
bool qci_abs_ge(qcomplex_t z, qfloat_t bound)
{
    int comparison = magnitude_compare(z, bound);
    return comparison == 0 || comparison == 1;
}

qfloat_t qc_arg(qcomplex_t z)
{
    return qf_atan2(qc_imag(z), qc_real(z));
}

/* Construct both polar coordinates with shared trigonometric reduction. */
qcomplex_t qc_from_polar(qfloat_t r, qfloat_t theta)
{
    if (theta.hi == 0 && theta.lo == 0)
        return qf_isnan(r) ? QC_NAN : qc_make(r, QF_ZERO);
    qfloat_t sine, cosine;
    qfi_sin_cos(theta, &sine, &cosine);
    return qc_make(qf_mul(r, cosine), qf_mul(r, sine));
}
void qc_to_polar(qcomplex_t z, qfloat_t *r, qfloat_t *theta)
{
    *r = qc_abs(z);
    *theta = qc_arg(z);
}

/* Elementary functions */
qcomplex_t qc_ldexp(qcomplex_t z, int k)
{
    return qc_make(qf_ldexp(qc_real(z), k), qf_ldexp(qc_imag(z), k));
}
/* Round the real and imaginary coordinates independently. */
qcomplex_t qc_round(qcomplex_t z)
{
    return qc_make(qf_round(qc_real(z)), qf_round(qc_imag(z)));
}

/* Round each coordinate at the requested decimal position. */
qcomplex_t qc_roundn(qcomplex_t z, int n)
{
    return qc_make(qf_roundn(qc_real(z), n), qf_roundn(qc_imag(z), n));
}

/* Significant digits are counted independently in each coordinate. */
qcomplex_t qc_rounds(qcomplex_t z, unsigned int n)
{
    return qc_make(qf_rounds(qc_real(z), n), qf_rounds(qc_imag(z), n));
}

qcomplex_t qc_floor(qcomplex_t z)
{
    return qc_make(qf_floor(qc_real(z)), qf_floor(qc_imag(z)));
}
qcomplex_t qc_hypot(qcomplex_t x, qcomplex_t y)
{
    /* Not standard for complex; defined as sqrt(|x|^2 + |y|^2) */
    return qc_make(qf_hypot(qc_abs(x), qc_abs(y)), QF_ZERO);
}

/* Comparison */
bool qc_eq(qcomplex_t a, qcomplex_t b)
{
    return qf_eq(qc_real(a), qc_real(b)) && qf_eq(qc_imag(a), qc_imag(b));
}
bool qc_isnan(qcomplex_t z)
{
    return qf_isnan(qc_real(z)) || qf_isnan(qc_imag(z));
}
bool qc_isinf(qcomplex_t z)
{
    return qf_isinf(qc_real(z)) || qf_isinf(qc_imag(z));
}
bool qc_isposinf(qcomplex_t z)
{
    return qf_isposinf(qc_real(z)) || qf_isposinf(qc_imag(z));
}
bool qc_isneginf(qcomplex_t z)
{
    return qf_isneginf(qc_real(z)) || qf_isneginf(qc_imag(z));
}
