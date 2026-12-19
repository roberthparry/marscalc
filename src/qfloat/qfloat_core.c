/**
 * @file qfloat_core.c
 * @brief Double-double comparison, classification, rounding and decimal scaling.
 *
 * Implements common predicates, ordering, rounding and scaling helpers. Error-free transforms, native construction
 * and the four basic arithmetic operations belong to qfloat_basic.c, which has no general-number dependency.
 *
 * This implements fixed double-double real arithmetic for qfloat_t. Its approximately 106-bit representation
 * is not arbitrary precision or a universal accuracy guarantee.
 */

#include <math.h>

#include "number-t.h"

#define MARS_QFLOAT_INTERNAL_ACCESS
#include "qfloat_internal.h"


double qf_to_double(qfloat_t x)
{
    return x.hi + x.lo;
}

qfloat_t qf_floor(qfloat_t x)
{
    double fh = floor(x.hi);
    double fl = floor(x.lo);

    double t1 = x.hi - fh;
    double t2 = x.lo - fl;
    double t3 = t1 + t2; /* fractional part of (hi+lo) */

    int t = (int)floor(t3);

    qfloat_t r;

    switch (t) {
        case 0:
            r = qf_from_double(fh);
            r = qf_add(r, qf_from_double(fl));
            break;

        case 1:
            r = qf_from_double(fh);
            r = qf_add(r, qf_from_double(fl + 1.0));
            break;

        case 2:
            r = qf_from_double(fh);
            r = qf_add(r, qf_from_double(fl + 1.0));
            break;
    }

    return r;
}

/* Round the magnitude before restoring the sign, without adding half to a large argument. */
qfloat_t qf_round(qfloat_t x)
{
    if (!isfinite(x.hi) || (x.hi == 0.0 && x.lo == 0.0))
        return x;
    qfloat_t magnitude = qf_abs(x);
    qfloat_t integer = qf_floor(magnitude);
    if (qf_ge(qf_sub(magnitude, integer), QF_HALF))
        integer = qf_add(integer, QF_ONE);
    return x.hi < 0.0 || (x.hi == 0.0 && x.lo < 0.0) ? qf_neg(integer) : integer;
}

/* Use the number layer's wider exponent range for intermediate decimal scaling. */
qfloat_t qf_roundn(qfloat_t x, int n)
{
    if (n == 0 || !isfinite(x.hi) || (x.hi == 0.0 && x.lo == 0.0))
        return qf_round(x);
    number_t fixed = num_create_from_qfloat(x);
    number_t value = num_const_prec(fixed, 160u);
    num_destroy(&fixed);
    number_t result = num_roundn(value, n);
    qfloat_t out = num_to_qfloat(result);
    num_destroy(&result);
    num_destroy(&value);
    return out;
}

/* Share the arbitrary-exponent significant-digit implementation. */
qfloat_t qf_rounds(qfloat_t x, unsigned int n)
{
    number_t fixed = num_create_from_qfloat(x);
    number_t value = num_const_prec(fixed, 160u);
    num_destroy(&fixed);
    number_t result = num_rounds(value, n);
    qfloat_t out = num_to_qfloat(result);
    num_destroy(&result);
    num_destroy(&value);
    return out;
}

/* Round qfloat_t to nearest integer (ties towards positive infinity). */
qfloat_t qf_rint(qfloat_t x)
{
    qfloat_t t = QF_HALF;
    t = qf_add(t, x);
    return qf_floor(t);
}

qfloat_t qf_abs(qfloat_t x)
{
    if (x.hi < 0.0 || (x.hi == 0.0 && x.lo < 0.0)) {
        qfloat_t r;
        r.hi = -x.hi;
        r.lo = -x.lo;
        return r;
    }
    return x;
}

qfloat_t qf_neg(qfloat_t x)
{
    qfloat_t r = {-x.hi, -x.lo};
    return r;
}


bool qf_lt(qfloat_t a, qfloat_t b)
{
    if (a.hi < b.hi)
        return 1;
    if (a.hi > b.hi)
        return 0;
    return a.lo < b.lo;
}

bool qf_le(qfloat_t a, qfloat_t b)
{
    if (a.hi < b.hi)
        return 1;
    if (a.hi > b.hi)
        return 0;
    return a.lo <= b.lo;
}

bool qf_gt(qfloat_t a, qfloat_t b)
{
    if (a.hi > b.hi)
        return 1;
    if (a.hi < b.hi)
        return 0;
    return a.lo > b.lo;
}

bool qf_ge(qfloat_t a, qfloat_t b)
{
    if (a.hi > b.hi)
        return 1;
    if (a.hi < b.hi)
        return 0;
    return a.lo >= b.lo;
}

int qf_cmp(qfloat_t a, qfloat_t b)
{
    if (qf_eq(a, b))
        return 0;
    if (qf_lt(a, b))
        return -1;
    return 1;
}

int qf_signbit(qfloat_t x)
{
    return signbit(x.hi);
}

qfloat_t qf_mul_pow10(qfloat_t x, int k)
{
    double p = pow(10.0, (double)k);
    return qf_mul(x, qf_from_double(p));
}
