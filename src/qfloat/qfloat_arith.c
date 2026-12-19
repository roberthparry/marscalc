/**
 * @file qfloat_arith.c
 * @brief Double-double powers, roots and arithmetic with native double operands.
 *
 * Implements powers, roots, squaring and native-double operations while maintaining the high and low component
 * representation. The four basic binary operations and their error-free transforms belong to qfloat_basic.c.
 *
 * This implements fixed double-double real arithmetic for qfloat_t. Its approximately 106-bit representation
 * is not arbitrary precision or a universal accuracy guarantee.
 */

#include <limits.h>
#include <math.h>

#define MARS_QFLOAT_INTERNAL_ACCESS
#include "qfloat_internal.h"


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
