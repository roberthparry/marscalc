/**
 * @file qfloat_basic.c
 * @brief Standalone double-double construction, error-free transforms and four basic arithmetic operations.
 *
 * These non-owning primitives depend only on binary64 arithmetic, libm and the module's immutable constants.
 * Keeping them together lets numerical consumers reuse qfloat without pulling in formatting or algorithms
 * that use the general number layer. Powers, roots, decimal rounding and special functions remain with
 * their respective families. Public signatures, component invariants and arithmetic policies are unchanged.
 */
#include <math.h>

#define MARS_QFLOAT_INTERNAL_ACCESS
#include "qfloat_internal.h"

/* Split addition into its rounded sum and rounding residual. */
void qf_two_sum(double a, double b, double *s, double *e)
{
    *s = a + b;
    double bb = *s - a;
    *e = (a - (*s - bb)) + (b - bb);
}

/* Split multiplication into its rounded product and rounding residual. */
void qf_two_prod(double a, double b, double *p, double *e)
{
    *p = a * b;
    *e = fma(a, b, -*p);
}

/* Recover the residual when the first addend has the larger magnitude. */
void qf_quick_two_sum(double a, double b, double *s, double *e)
{
    double t = a + b;
    *s = t;
    *e = b - (t - a);
}

/* Split a double into leading and trailing components for Dekker arithmetic. */
void qf_split_double(double x, double *hi, double *lo)
{
    double t = QF_SPLIT * x;
    *hi = t - (t - x);
    *lo = x - *hi;
}

/* Preserve the public TwoSum helper through the shared implementation. */
void qf_inline_two_sum(double a, double b, double *s, double *e)
{
    qf_two_sum(a, b, s, e);
}

/* Preserve the public QuickTwoSum helper through the shared implementation. */
void qf_inline_quick_two_sum(double a, double b, double *s, double *e)
{
    qf_quick_two_sum(a, b, s, e);
}

/* Preserve the public renormalisation helper through the shared implementation. */
qfloat_t qf_inline_renorm(double hi, double lo)
{
    return qf_renorm(hi, lo);
}

/* Normalise a leading component and its trailing residual. */
qfloat_t qf_renorm(double hi, double lo)
{
    qfloat_t r;
    double s, e;
    qf_quick_two_sum(hi, lo, &s, &e);
    r.hi = s;
    r.lo = e;
    return r;
}

/* Capture a native binary64 value without inventing trailing precision. */
qfloat_t qf_from_double(double x)
{
    return (qfloat_t){x, 0.0};
}

/* Compare both components exactly, including equivalent signed zero components. */
bool qf_eq(qfloat_t a, qfloat_t b)
{
    return a.hi == b.hi && a.lo == b.lo;
}

/* Add double-double values with an error-free sum and renormalisation. */
qfloat_t qf_add(qfloat_t a, qfloat_t b)
{
    double s, e1, e2;
    qf_two_sum(a.hi, b.hi, &s, &e1);
    e2 = a.lo + b.lo + e1;
    return qf_renorm(s, e2);
}

/* Subtract double-double values without dropping the trailing components. */
qfloat_t qf_sub(qfloat_t a, qfloat_t b)
{
    double s, e1, e2;
    qf_two_sum(a.hi, -b.hi, &s, &e1);
    e2 = a.lo - b.lo + e1;
    return qf_renorm(s, e2);
}

/* Recover the leading product's residual with one fused operation, then include both cross terms. */
qfloat_t qf_mul(qfloat_t a, qfloat_t b)
{
    double product = a.hi * b.hi;
    double residual = fma(a.hi, b.hi, -product) + (a.hi * b.lo + a.lo * b.hi) + a.lo * b.lo;
    double high = product + residual;
    return (qfloat_t){high, residual - (high - product)};
}

/* Recover the quotient residual directly with fused operations when all intermediates are safely normal. */
qfloat_t qf_div(qfloat_t a, qfloat_t b)
{
    qfloat_t zero = QF_ZERO;

    if (qf_eq(b, zero))
        return QF_NAN;

    double q1 = a.hi / b.hi;
    double numerator = fabs(a.hi), denominator = fabs(b.hi);
    if (numerator >= 0x1p-450 && numerator <= 0x1p450 &&
        denominator >= 0x1p-450 && denominator <= 0x1p450) {
        double residual = fma(-q1, b.hi, a.hi) + fma(-q1, b.lo, a.lo);
        return qf_renorm(q1, residual / b.hi);
    }
    /* Retain the established path outside the guarded normal range and for zero or non-finite inputs. */
    qfloat_t q1q = qf_from_double(q1);

    qfloat_t qb = qf_mul(q1q, b);
    qfloat_t r = qf_sub(a, qb);

    double q2 = r.hi / b.hi;
    qfloat_t q2q = qf_from_double(q2);

    return qf_add(q1q, q2q);
}
