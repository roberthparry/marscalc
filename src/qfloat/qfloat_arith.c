/**
 * @file qfloat_arith.c
 * @brief Double-double real arithmetic primitives.
 *
 * Implements supported elementary arithmetic, powers and roots while maintaining the high and low component
 * representation. These routines form the numerical base for higher mathematical functions.
 *
 * This implements fixed double-double real arithmetic for qfloat_t. Its approximately 106-bit representation
 * is not arbitrary precision or a universal accuracy guarantee.
 */

#include <limits.h>
#include <math.h>

#define MARS_QFLOAT_INTERNAL_ACCESS
#include "qfloat_internal.h"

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

/* Bootstrap from the first selected power, avoiding a unit multiplication and using specialised squares. */
qfloat_t qf_pow_int(qfloat_t x, int n)
{
    if (n == 0) {
        return QF_ONE;
    }

    unsigned int exponent = n < 0 ? 0u - (unsigned int)n : (unsigned int)n;
    qfloat_t base = x;
    while ((exponent & 1u) == 0u) {
        base = qf_sqr(base);
        exponent >>= 1;
    }
    qfloat_t result = base;
    exponent >>= 1;
    while (exponent != 0u) {
        base = qf_sqr(base);
        if (exponent & 1u)
            result = qf_mul(result, base);
        exponent >>= 1;
    }

    return n < 0 ? qf_div(QF_ONE, result) : result;
}

/* Select binary powering only for exact bounded integers, retaining every fractional exponent bit. */
qfloat_t qf_pow(qfloat_t x, qfloat_t y)
{
    /* x == 0 handling */
    if (x.hi == 0.0) {
        double yd = qf_to_double(y);
        if (yd <= 0.0)
            return QF_NAN;
        return QF_ZERO;
    }

    if (y.lo == 0 && y.hi >= INT_MIN && y.hi <= INT_MAX && trunc(y.hi) == y.hi)
        return qf_pow_int(x, (int)y.hi);

    /* Larger finite integer exponents retain the real branch and their true parity. */
    if (x.hi < 0.0) {
        if (!isfinite(y.hi) || !isfinite(y.lo) || !qf_eq(y, qf_floor(y)))
            return QF_NAN;
        qfloat_t magnitude = qf_exp(qf_mul(y, qf_log(qf_neg(x))));
        double parity = fmod(fmod(y.hi, 2.0) + fmod(y.lo, 2.0), 2.0);
        return parity != 0 ? qf_neg(magnitude) : magnitude;
    }

    /* x > 0: general case x^y = exp(y * log(x)) */
    qfloat_t lx = qf_log(x);
    qfloat_t t = qf_mul(y, lx);
    return qf_exp(t);
}

/* Optional: tiny helper for exact 2^k scaling of a qfloat_t */
qfloat_t qf_ldexp(qfloat_t x, int e)
{
    double s = ldexp(1.0, e);

    qfloat_t r;
    r.hi = x.hi * s;
    r.lo = x.lo * s;
    return r;
}

/* Refine a hardware square root with fused and double-double residual corrections in a safe exponent range. */
qfloat_t qf_sqrt(qfloat_t x)
{
    if (qf_isnan(x) || qf_lt(x, QF_ZERO))
        return QF_NAN;
    if (qf_eq(x, QF_ZERO))
        return QF_ZERO;
    if (qf_isinf(x))
        return QF_INF;

    int half_exponent = 0;
    if (x.hi < 0.25 || x.hi > 4) {
        int exponent;
        frexp(x.hi, &exponent);
        half_exponent = exponent / 2;
        /* The scale itself need not fit in a double for tiny inputs; scale the components directly. */
        x = (qfloat_t){ldexp(x.hi, -2 * half_exponent), ldexp(x.lo, -2 * half_exponent)};
    }
    double high = sqrt(x.hi);
    double low = (fma(-high, high, x.hi) + x.lo) / (2 * high);
    qfloat_t root = qf_renorm(high, low);
    qfloat_t residual = qf_sub(x, qf_sqr(root));
    root = qf_add_double(root, (residual.hi + residual.lo) / (2 * root.hi));
    return half_exponent ? (qfloat_t){ldexp(root.hi, half_exponent), ldexp(root.lo, half_exponent)} : root;
}

/* Return the principal real n-th root. */
qfloat_t qf_root(qfloat_t x, unsigned int n)
{
    qfloat_t reciprocal;

    if (n <= 1u || qf_lt(x, QF_ZERO))
        return QF_NAN;
    if (n == 2u)
        return qf_sqrt(x);
    if (qf_eq(x, QF_ZERO) || qf_eq(x, QF_ONE))
        return x;
    reciprocal = qf_div(QF_ONE, qf_from_double((double)n));
    return qf_exp(qf_mul(reciprocal, qf_log(x)));
}

/* Return the principal real cube root. */
qfloat_t qf_cubrt(qfloat_t x)
{
    return qf_root(x, 3u);
}

qfloat_t qf_add_double(qfloat_t x, double y)
{
    double H, h, S, s, e;
    S = y + x.hi;
    e = S - y;
    s = S - e;
    s = (x.hi - e) + (y - s);
    H = S + (s + x.lo);
    h = (s + x.lo) + (S - H);
    qfloat_t r = x;
    r.hi = H + h;
    r.lo = h + (H - r.hi);
    return r;
}

/* Multiply by a native double without splitting either leading operand. */
qfloat_t qf_mul_double(qfloat_t x, double a)
{
    double product = x.hi * a;
    double residual = fma(x.hi, a, -product) + x.lo * a;
    double high = product + residual;
    return (qfloat_t){high, residual - (high - product)};
}

/* Form the square's residual directly, retaining the low-component square as well. */
qfloat_t qf_sqr(qfloat_t x)
{
    double product = x.hi * x.hi;
    double residual = fma(x.hi, x.hi, -product) + 2 * x.hi * x.lo + x.lo * x.lo;
    double high = product + residual;
    return (qfloat_t){high, residual - (high - product)};
}
