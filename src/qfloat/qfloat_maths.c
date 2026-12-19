/**
 * @file qfloat_maths.c
 * @brief Double-double elementary and special functions.
 *
 * Implements the broad real mathematical function families, including supported multivariate and special-function
 * series. Dedicated error-function, Appell, cylindrical and orthogonal-polynomial families have their own units.
 * Selected inverses sit alongside their forward functions, using guarded number refinement before rounding
 * back to the double-double representation.
 *
 * This implements fixed double-double real arithmetic for qfloat_t. Its approximately 106-bit representation
 * is not arbitrary precision or a universal accuracy guarantee.
 */

#include <limits.h>
#include <math.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "internal/number_internal.h"

#define MARS_QFLOAT_INTERNAL_ACCESS
#include "qfloat_internal.h"

static int qf_is_integer(qfloat_t x);

enum {
    QF_GAMMAINV_GAMMA_NEWTON_STEPS = 10,
    QF_GAMMAINV_LOG_NEWTON_STEPS = 20,
    QF_LAMBERT_NEWTON_MAX_STEPS = 50,
    QF_LAMBERT_HALLEY_MAX_STEPS = 40,
    QF_GAMMAINC_MAX_TERMS = 2000,
    QF_HYPERBOLIC_TAIL_LIMIT = 40, /* exp(-2*40) is below double-double relative rounding precision. */
    QF_EI_ASYMP_MAX_TERMS = 50,
    QF_EI_SERIES_MAX_TERMS = 800,
    QF_EI_NEG_ASYMP_MAX_TERMS = 100,
    QF_POLYLOG_SERIES_MAX_TERMS = 10000,
    QF_QDIGAMMA_SERIES_MAX_TERMS = 1000000,
    QF_LAURICELLA_INITIAL_CAPACITY = 16,
    QF_LAURICELLA_MAX_COEFFICIENTS = 16384,
    QF_LAURICELLA_SMALL_TERM_RUN = 8,
    QF_HYPERGEOMETRIC_SERIES_MAX_TERMS = 100000,
    QF_BESSEL_SERIES_MAX_TERMS = 10000,
    QF_LOMMEL_SERIES_MAX_TERMS = 10000
};

static const qfloat_t QF_BESSEL_TOLERANCE = {1e-31, -8.333642060758599e-48};

static const qfloat_t QF_LOMMEL_TOLERANCE = {1e-31, -8.333642060758599e-48};

static int qf_round_to_int(qfloat_t y)
{
    double s, e;
    qf_two_sum(y.hi, y.lo, &s, &e); /* s = hi+lo, e = tiny residual */
    /* s is a double, but it already includes the low part */
    return (int)nearbyint(s);
}

/* Accurate exp(x)-1 for |x| <= 0.5. Scaling by 32 bounds the reconstructed omitted tail below 4e-35. */
static qfloat_t qf_expm1_kernel(qfloat_t x)
{
    if (fabs(x.hi) < 0x1p-106)
        return x;
    /* Exact factorial reciprocals rounded into two doubles using 256-bit MPFR arithmetic. */
    static const qfloat_t coefficients[] = {
        {0x1p+0, 0x0p+0}, /* 1/1! */
        {0x1p-1, 0x0p+0}, /* 1/2! */
        {0x1.5555555555555p-3, 0x1.5555555555555p-57}, /* 1/3! */
        {0x1.5555555555555p-5, 0x1.5555555555555p-59}, /* 1/4! */
        {0x1.1111111111111p-7, 0x1.1111111111111p-63}, /* 1/5! */
        {0x1.6c16c16c16c17p-10, -0x1.f49f49f49f49fp-65}, /* 1/6! */
        {0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01ap-73}, /* 1/7! */
        {0x1.a01a01a01a01ap-16, 0x1.a01a01a01a01ap-76}, /* 1/8! */
        {0x1.71de3a556c734p-19, -0x1.c154f8ddc6cp-73}, /* 1/9! */
        {0x1.27e4fb7789f5cp-22, 0x1.cbbc05b4fa99ap-76}, /* 1/10! */
        {0x1.ae64567f544e4p-26, -0x1.c062e06d1f209p-80}, /* 1/11! */
        {0x1.1eed8eff8d898p-29, -0x1.2aec959e14c06p-83}, /* 1/12! */
        {0x1.6124613a86d09p-33, 0x1.f28e0cc748ebep-87}, /* 1/13! */
    };
    qfloat_t reduced = {x.hi * 0x1p-5, x.lo * 0x1p-5};
    qfloat_t polynomial = coefficients[12];
    for (int k = 11; k >= 0; --k)
        polynomial = qf_add(coefficients[k], qf_mul(reduced, polynomial));
    qfloat_t result = qf_mul(reduced, polynomial);
    /* exp(2x)-1 = 2*(exp(x)-1) + (exp(x)-1)^2 preserves tiny inputs during reconstruction. */
    for (unsigned step = 0; step < 5; ++step) {
        qfloat_t doubled = {2 * result.hi, 2 * result.lo};
        result = qf_add(doubled, qf_sqr(result));
    }
    return result;
}

/* qf_exp_reduce: */
/*   Input:  x  (qf) */
/*   Output: *k (int), *r (qf) with |r| approximately <= ln(2)/2 */
/*  */
/*   x = k*ln2 + r */
/*  */
static void qf_exp_reduce(qfloat_t x, int *k, qfloat_t *r)
{
    /* High/low split of ln2 in double */
    static const double LN2_HI = 6.93147180559945286227e-01; /* 0x3fe62e42fefa3800 */
    static const double LN2_LO = 2.31904681384629955842e-17; /* ln2 - LN2_HI */

    /* y = x * (1/ln2) in qfloat_t */
    qfloat_t y = qf_mul(x, QF_INVLN2);

    /* k = round(y) using qfloat_t-accurate rounding */
    int ki = qf_round_to_int(y);
    *k = ki;

    /* k as double and qfloat_t */
    double kd = (double)ki;
    qfloat_t kq = qf_from_double(kd);

    /* First subtract k * LN2_HI in qfloat_t */
    qfloat_t t_hi = qf_mul_double(kq, LN2_HI);
    qfloat_t r1 = qf_sub(x, t_hi);

    /* Then subtract k * LN2_LO in qfloat_t */
    qfloat_t t_lo = qf_mul_double(kq, LN2_LO);
    qfloat_t r2 = qf_sub(r1, t_lo);

    *r = r2;
}

/* Evaluate the reduced exponential without an out-of-range integer conversion or an overflowing scale factor. */
qfloat_t qf_exp(qfloat_t x)
{
    if (qf_isnan(x))
        return QF_NAN;
    if (x.hi > 710)
        return QF_INF;
    if (x.hi < -746)
        return QF_ZERO;
    if (qf_eq(x, QF_ZERO))
        return QF_ONE;
    if (fabs(x.hi) <= 0.5)
        return qf_add(QF_ONE, qf_expm1_kernel(x));
    int k;
    qfloat_t r;

    qf_exp_reduce(x, &k, &r);

    qfloat_t p = qf_add(QF_ONE, qf_expm1_kernel(r));

    if (k >= -1022 && k <= 1023)
        return qf_ldexp(p, k);
    /* The complete scale need not fit in a double, even when the scaled result is finite. */
    qfloat_t result = {ldexp(p.hi, k), ldexp(p.lo, k)};
    return isinf(result.hi) ? QF_INF : result;
}

/* Reduce the full mantissa around a directly indexed anchor before evaluating a short symmetric series. */
qfloat_t qf_log(qfloat_t x)
{
    /* Rounded high parts and residuals of exact 1/(2k+1), generated with MPFR at 256 bits. */
    static const qfloat_t coefficients[10] = {
        {0x1p+0, 0x0p+0},                               /* 1/1 */
        {0x1.5555555555555p-2, 0x1.5555555555555p-56},   /* 1/3 */
        {0x1.999999999999ap-3, -0x1.999999999999ap-57},  /* 1/5 */
        {0x1.2492492492492p-3, 0x1.2492492492492p-57},   /* 1/7 */
        {0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58},  /* 1/9 */
        {0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59},  /* 1/11 */
        {0x1.3b13b13b13b14p-4, -0x1.3b13b13b13b14p-58}, /* 1/13 */
        {0x1.1111111111111p-4, 0x1.1111111111111p-60},   /* 1/15 */
        {0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1ep-61}, /* 1/17 */
        {0x1.af286bca1af28p-5, 0x1.af286bca1af28p-59},   /* 1/19 */
    };
    /* Native pairs rounded from 512-bit MPFR logarithms; every index is reachable. */
    static const qfloat_t anchors[13] = {
        [ 0] = {   -0x1.7fafa3bd8151cp-2,    0x1.219024acd3b77p-58}, /* log(11/16) */
        [ 1] = {   -0x1.269621134db92p-2,   -0x1.e0efadd9db02bp-56}, /* log(12/16) */
        [ 2] = {   -0x1.a93ed3c8ad9e3p-3,   -0x1.bcafa9de97203p-57}, /* log(13/16) */
        [ 3] = {   -0x1.1178e8227e47cp-3,    0x1.0e63a5f01c691p-58}, /* log(14/16) */
        [ 4] = {   -0x1.08598b59e3a07p-4,    0x1.dd7009902bf32p-58}, /* log(15/16) */
        [ 5] = {                  0x0p+0,                   0x0p+0}, /* log(16/16) */
        [ 6] = {    0x1.f0a30c01162a6p-5,    0x1.85f325c5bbacdp-59}, /* log(17/16) */
        [ 7] = {    0x1.e27076e2af2e6p-4,   -0x1.61578001e0162p-60}, /* log(18/16) */
        [ 8] = {    0x1.5ff3070a793d4p-3,   -0x1.bc60efafc6f6ep-58}, /* log(19/16) */
        [ 9] = {    0x1.c8ff7c79a9a22p-3,   -0x1.4f689f8434012p-57}, /* log(20/16) */
        [10] = {    0x1.1675cababa60ep-2,    0x1.ce63eab883717p-61}, /* log(21/16) */
        [11] = {    0x1.4618bc21c5ec2p-2,    0x1.f42decdeccf1dp-56}, /* log(22/16) */
        [12] = {    0x1.739d7f6bbd007p-2,   -0x1.8c76ceb014b04p-56}, /* log(23/16) */
    };
    if (qf_isnan(x) || qf_lt(x, QF_ZERO))
        return QF_NAN;
    if (qf_eq(x, QF_ZERO))
        return QF_NINF;
    if (qf_isinf(x))
        return QF_INF;
    if (qf_eq(x, QF_ONE))
        return QF_ZERO;
    /* The first omitted term is below relative double-double rounding; avoid halving a subnormal offset. */
    if (x.hi == 1 && fabs(x.lo) < 0x1p-108)
        return (qfloat_t){x.lo, 0};

    int exponent = 0;
    qfloat_t mantissa = x;
    if (x.hi < QF_SQRT_HALF.hi || x.hi > QF_SQRT2.hi) {
        frexp(x.hi, &exponent);
        /* Scale components directly: a reciprocal scale may overflow for a subnormal input. */
        mantissa = (qfloat_t){ldexp(x.hi, -exponent), ldexp(x.lo, -exponent)};
        if (mantissa.hi < QF_SQRT_HALF.hi) {
            mantissa = (qfloat_t){2 * mantissa.hi, 2 * mantissa.lo};
            --exponent;
        }
    }
    unsigned index = (unsigned)(16 * mantissa.hi + 0.5) - 11;
    if (index >= sizeof anchors / sizeof *anchors)
        return QF_NAN;
    qfloat_t anchor = {(index + 11) * 0x1p-4, 0};
    qfloat_t numerator = qf_sub(mantissa, anchor), logarithm = anchors[index];
    if (numerator.hi != 0 || numerator.lo != 0) {
        /* log(m) = log(a) + 2*atanh(t), t=(m-a)/(m+a), |t| <= 1/45.
         * Ten odd coefficients leave a tail below 2*|t|^21/(21*(1-t^2)), less than 2e-36. */
        qfloat_t t = qf_div(numerator, qf_add(mantissa, anchor));
        qfloat_t square = qf_sqr(t), polynomial = coefficients[9];
        for (int k = 8; k >= 0; --k)
            polynomial = qf_add(coefficients[k], qf_mul(square, polynomial));
        qfloat_t product = qf_mul(t, polynomial);
        qfloat_t tail = {2 * product.hi, 2 * product.lo};
        logarithm = index == 5 ? tail : qf_add(logarithm, tail);
    }
    return exponent ? qf_add(logarithm, qf_mul_double(QF_LN2, (double)exponent)) : logarithm;
}

/* Provide the conventional ln shorthand for the natural logarithm. */
qfloat_t qf_ln(qfloat_t x)
{
    return qf_log(x);
}

qfloat_t qf_log10(qfloat_t x)
{
    return qf_div(qf_log(x), QF_LN10);
}

/* Provide the conventional lg shorthand for the common logarithm. */
qfloat_t qf_lg(qfloat_t x)
{
    return qf_log10(x);
}

bool qf_isnan(qfloat_t x)
{
    return (x.hi != x.hi) || (x.lo != x.lo);
}

bool qf_isposinf(qfloat_t x)
{
    return isinf(x.hi) && x.hi > 0.0;
}

bool qf_isneginf(qfloat_t x)
{
    return isinf(x.hi) && x.hi < 0.0;
}

bool qf_isinf(qfloat_t x)
{
    return qf_eq(x, QF_INF) || qf_eq(x, QF_NINF);
}

long qf_get_exponent2(qfloat_t x)
{
    double hi = fabs(x.hi);
    double lo = fabs(x.lo);
    double lead = hi != 0.0 ? hi : lo;
    int exp2 = ilogb(lead);

    return exp2 == FP_ILOGB0 || exp2 == FP_ILOGBNAN ? 0l : (long)exp2;
}

/*------------------------------------------------------------
 *  High-precision sin/cos/tan using Newton refinement
 *
 *  Strategy:
 *    1. Convert x to double.
 *    2. Compute s0 = sin(xd), c0 = cos(xd).
 *    3. Lift to qfloat_t.
 *    4. Refine (s, c) so that s^2 + c^2 = 1 using Newton iteration:
 *
 *         r  = s^2 + c^2 - 1
 *         s' = s - r / (2*s)
 *         c' = c - r / (2*c)
 *
 *    5. After 2–3 iterations, (s, c) have full quad-double accuracy.
 *
 *  This avoids range reduction and polynomial kernels entirely.
 *------------------------------------------------------------*/

/* Reduce x to x = k*(pi/2) + r, with r in [-pi/4, pi/4].
 * Returns k mod 4 (0..3), and stores r in *r_out.
 * This is a first-stage reduction using double for k; good for moderate |x|.
 */
/* Reduce x modulo (pi/2), returning:
 *
 *   r = x - k*(pi/2),  with  r ∈ [-pi/4, +pi/4]
 *   q = k mod 4        (quadrant)
 *
 * This version uses a Payne–Hanek style reduction with
 * high‑precision constants stored as qfloat_t.
 */
static int qf_range_reduce_pi_over_2(qfloat_t x, qfloat_t *r_out)
{
    /* Step 1:  k = nearest integer to x * (2/pi) */
    qfloat_t t = qf_mul(x, QF_2_PI);
    double t_hi = t.hi;           /* safe: only used for rounding */
    long k = (long)llround(t_hi); /* nearest integer */

    /* Step 2:  r = x - k*(pi/2) */
    qfloat_t k_qf = qf_from_double((double)k);
    qfloat_t prod = qf_mul(k_qf, QF_PI_2);
    qfloat_t r = qf_sub(x, prod);

    /* Step 3:  final cleanup: ensure r ∈ [-pi/4, +pi/4] */
    /* If r is slightly outside due to rounding, adjust. */
    if (r.hi > 0.78539816339744830962) { /* > pi/4 */
        r = qf_sub(r, QF_PI_2);
        k += 1;
    } else if (r.hi < -0.78539816339744830962) { /* < -pi/4 */
        r = qf_add(r, QF_PI_2);
        k -= 1;
    }

    *r_out = r;

    /* Quadrant = k mod 4 */
    int q = (int)(k & 3);
    return q;
}

/* Double-double polynomial kernels on the reduced interval [-pi/4, pi/4]. */

/* sin(r) coefficients (odd powers), highest degree first */
static const qfloat_t SIN_COEF[] = {
    /* { 7.2654601791530714e-44, -4.3640971493544333e-61 }, */
    /* { -9.6775929586318907e-41, -3.2022955486455637e-57 }, */
    /* { 1.1516335620771951e-37, -6.0995744578845386e-54 }, */
    /* { -1.2161250415535179e-34, -5.5862905678888081e-51 }, */
    /* { 1.1309962886447716e-31, 1.0498015412959507e-47 }, */
    {-9.183689863795546e-29, -1.4303150396787328e-45},  {6.4469502843844736e-26, -1.9330404233703462e-42},
    {-3.8681701706306841e-23, 8.8431776554823406e-40},  {1.9572941063391263e-20, -1.3643503830087907e-36},
    {-8.2206352466243295e-18, -2.214189411960427e-34},  {2.8114572543455206e-15, 1.6508842730861435e-31},
    {-7.6471637318198164e-13, -7.038728777334537e-30},  {1.6059043836821613e-10, 1.2585294588752098e-26},
    {-2.505210838544172e-08, 1.448814070935912e-24},    {2.7557319223985893e-06, -1.8583932740464721e-22},
    {-0.00019841269841269841, -1.7209558293420644e-22}, {0.0083333333333333332, 1.1564823173178711e-19},
    {-0.16666666666666666, -9.2518585385429707e-18},
};

static const int NSIN = sizeof(SIN_COEF) / sizeof(SIN_COEF[0]);

/* cos(r) coefficients (even powers), highest degree first */
static const qfloat_t COS_COEF[] = {
    /* { 2.6882202662866363e-42, 5.355061165943334e-59 }, */
    /* { -3.3871575355211618e-39, -5.0905614815108499e-56 }, */
    /* { 3.8003907548547434e-36, 1.7457158024652518e-52 }, */
    /* { -3.7699876288159054e-33, -2.5870347832750324e-49 }, */
    /* { 3.2798892370698378e-30, 1.5117542744029879e-46 }, */
    {-2.4795962632247976e-27, 1.2953730964765231e-43},
    {1.6117375710961184e-24, -3.6846573564509786e-41},
    {-8.8967913924505741e-22, 7.9114026148723783e-38},
    {4.1103176233121648e-19, 1.4412973378659449e-36},
    {-1.5619206968586225e-16, -1.191067966027375e-32},
    {4.7794773323873853e-14, 4.3992054858340681e-31},
    {-1.1470745597729725e-11, -2.0655512752830714e-28},
    {2.08767569878681e-09, -1.2073450591132604e-25},
    {-2.7557319223985888e-07, -2.3767714622250291e-23},
    {2.4801587301587302e-05, 2.1511947866775376e-23},
    {-0.0013888888888888889, 5.3005439543735801e-20},
    {0.041666666666666664, 2.3129646346357427e-18},
    {-0.5, 0},
};

static const int NCOS = sizeof(COS_COEF) / sizeof(COS_COEF[0]);

static qfloat_t qf_sin_kernel(qfloat_t x, qfloat_t x2)
{
    qfloat_t p = SIN_COEF[0];
    for (int i = 1; i < NSIN; ++i)
        p = qf_add(SIN_COEF[i], qf_mul(p, x2));
    qfloat_t x3 = qf_mul(x, x2);
    return qf_add(x, qf_mul(x3, p));
}

static qfloat_t qf_cos_kernel(qfloat_t x2)
{
    qfloat_t q = COS_COEF[0];
    for (int i = 1; i < NCOS; ++i)
        q = qf_add(COS_COEF[i], qf_mul(q, x2));
    return qf_add(QF_ONE, qf_mul(x2, q));
}

typedef struct {
    unsigned char use_cos;
    unsigned char negate;
} qfloat_sincos_dispatch_t;

static qfloat_t qf_finish_sincos_dispatch(const qfloat_sincos_dispatch_t *dispatch, qfloat_t s, qfloat_t c)
{
    qfloat_t out = dispatch->use_cos ? c : s;

    return dispatch->negate ? qf_neg(out) : out;
}

static const qfloat_sincos_dispatch_t qf_sin_dispatch[] = {{0, 0}, {1, 0}, {0, 1}, {1, 1}};

static const qfloat_sincos_dispatch_t qf_cos_dispatch[] = {{1, 0}, {0, 1}, {1, 1}, {0, 0}};

static qfloat_t qf_trig_kernel(qfloat_t r, const qfloat_sincos_dispatch_t *dispatch)
{
    qfloat_t r2 = qf_sqr(r);
    qfloat_t out = dispatch->use_cos ? qf_cos_kernel(r2) : qf_sin_kernel(r, r2);

    return dispatch->negate ? qf_neg(out) : out;
}

/* Share reduction and both polynomials with authorised native numeric callers. */
void qfi_sin_cos(qfloat_t x, qfloat_t *s_out, qfloat_t *c_out)
{
    qfloat_t r;
    int q = qf_range_reduce_pi_over_2(x, &r);
    qfloat_t r2 = qf_sqr(r);
    qfloat_t s = qf_sin_kernel(r, r2);
    qfloat_t c = qf_cos_kernel(r2);

    *s_out = qf_finish_sincos_dispatch(&qf_sin_dispatch[q], s, c);
    *c_out = qf_finish_sincos_dispatch(&qf_cos_dispatch[q], s, c);
}

qfloat_t qf_hypot(qfloat_t x, qfloat_t y)
{
    /* double ax = fabs(x.hi); */
    /* double ay = fabs(y.hi); */

    /* Reject extreme magnitudes outright */
    /* if (ax > 1e200 || ay > 1e200) */
    /*    return QF_NAN; */

    /* Normal qfloat_t path (safe mid-range) */

    qfloat_t axq = qf_abs(x);
    qfloat_t ayq = qf_abs(y);

    /* ensure axq >= ayq */
    if (qf_lt(axq, ayq)) {
        qfloat_t tmp = axq;
        axq = ayq;
        ayq = tmp;
    }

    /* if the smaller one is zero, result is the larger */
    if (qf_eq(ayq, QF_ZERO))
        return axq;

    /* r = ayq / axq, so 0 < r <= 1 */
    qfloat_t r = qf_div(ayq, axq);

    /* s = 1 + r*r, in [1,2] */
    qfloat_t one = QF_ONE;
    qfloat_t s = qf_add(one, qf_sqr(r));

    /* t = sqrt(s), in [1, sqrt(2)] */
    qfloat_t t = qf_sqrt(s);

    /* axq * t */
    return qf_mul(axq, t);
}

/* Evaluate only the polynomial needed for sine in the reduced quadrant. */
qfloat_t qf_sin(qfloat_t x)
{
    qfloat_t r;
    int q = qf_range_reduce_pi_over_2(x, &r);
    return qf_trig_kernel(r, &qf_sin_dispatch[q]);
}

/* Evaluate only the polynomial needed for cosine in the reduced quadrant. */
qfloat_t qf_cos(qfloat_t x)
{
    qfloat_t r;
    int q = qf_range_reduce_pi_over_2(x, &r);
    return qf_trig_kernel(r, &qf_cos_dispatch[q]);
}

/* Share sine and cosine evaluation while retaining the existing tangent pole check. */
qfloat_t qf_tan(qfloat_t x)
{
    qfloat_t s, c;
    qfi_sin_cos(x, &s, &c);

    double cd = qf_to_double(c);
    if (fabs(cd) < 1e-30) {
        /* Pole: tan undefined */
        return QF_NAN;
    }

    return qf_div(s, c);
}

qfloat_t qf_sec(qfloat_t x)
{
    return qf_div(QF_ONE, qf_cos(x));
}

qfloat_t qf_cosec(qfloat_t x)
{
    return qf_div(QF_ONE, qf_sin(x));
}

/* Evaluate the cotangent ratio with one shared sine/cosine reduction. */
qfloat_t qf_cot(qfloat_t x)
{
    qfloat_t s, c;
    qfi_sin_cos(x, &s, &c);
    return qf_div(c, s);
}

qfloat_t qf_versin(qfloat_t x)
{
    return qf_sub(QF_ONE, qf_cos(x));
}

qfloat_t qf_vercos(qfloat_t x)
{
    return qf_add(QF_ONE, qf_cos(x));
}

qfloat_t qf_coversin(qfloat_t x)
{
    return qf_sub(QF_ONE, qf_sin(x));
}

qfloat_t qf_covercos(qfloat_t x)
{
    return qf_add(QF_ONE, qf_sin(x));
}

qfloat_t qf_haversin(qfloat_t x)
{
    return qf_mul_double(qf_versin(x), 0.5);
}

qfloat_t qf_havercos(qfloat_t x)
{
    return qf_mul_double(qf_vercos(x), 0.5);
}

qfloat_t qf_hacoversin(qfloat_t x)
{
    return qf_mul_double(qf_coversin(x), 0.5);
}

qfloat_t qf_hacovercos(qfloat_t x)
{
    return qf_mul_double(qf_covercos(x), 0.5);
}

/* Anchors and exact reciprocal coefficients rounded into native pairs with 512-bit MPFR arithmetic. */
static const qfloat_t qf_atan_anchors[17] = {
    [ 0] = { 0x0p+0, 0x0p+0 }, /* atan(0/16) */
    [ 1] = { 0x1.ff55bb72cfdeap-5, -0x1.c934d86d23f1dp-60 }, /* atan(1/16) */
    [ 2] = { 0x1.fd5ba9aac2f6ep-4, -0x1.cd37686760c17p-59 }, /* atan(2/16) */
    [ 3] = { 0x1.7b97b4bce5b02p-3, 0x1.347b0b4f881cap-58 }, /* atan(3/16) */
    [ 4] = { 0x1.f5b75f92c80ddp-3, 0x1.8ab6e3cf7afbdp-57 }, /* atan(4/16) */
    [ 5] = { 0x1.362773707ebccp-2, -0x1.963a544b672d8p-57 }, /* atan(5/16) */
    [ 6] = { 0x1.6f61941e4def1p-2, -0x1.c63aae6f6e918p-56 }, /* atan(6/16) */
    [ 7] = { 0x1.a64eec3cc23fdp-2, -0x1.24dec1b50b7ffp-56 }, /* atan(7/16) */
    [ 8] = { 0x1.dac670561bb4fp-2, 0x1.a2b7f222f65e2p-56 }, /* atan(8/16) */
    [ 9] = { 0x1.0657e94db30dp-1, -0x1.d5b495f6349e6p-56 }, /* atan(9/16) */
    [10] = { 0x1.1e00babdefeb4p-1, -0x1.928df287a668fp-58 }, /* atan(10/16) */
    [11] = { 0x1.345f01cce37bbp-1, 0x1.1021137c71102p-55 }, /* atan(11/16) */
    [12] = { 0x1.4978fa3269ee1p-1, 0x1.2419a87f2a458p-56 }, /* atan(12/16) */
    [13] = { 0x1.5d58987169b18p-1, 0x1.0028e4bc5e7cap-57 }, /* atan(13/16) */
    [14] = { 0x1.700a7c5784634p-1, -0x1.8c34d25aadef6p-56 }, /* atan(14/16) */
    [15] = { 0x1.819d0b7158a4dp-1, -0x1.bf76229d3b917p-56 }, /* atan(15/16) */
    [16] = { 0x1.921fb54442d18p-1, 0x1.1a62633145c07p-55 }, /* atan(16/16) */
};

static const qfloat_t qf_atan_coefficients[10] = {
    { 0x1.5555555555555p-2, 0x1.5555555555555p-56 }, /* 1/3 */
    { -0x1.999999999999ap-3, 0x1.999999999999ap-57 }, /* -1/5 */
    { 0x1.2492492492492p-3, 0x1.2492492492492p-57 }, /* 1/7 */
    { -0x1.c71c71c71c71cp-4, -0x1.c71c71c71c71cp-58 }, /* -1/9 */
    { 0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59 }, /* 1/11 */
    { -0x1.3b13b13b13b14p-4, 0x1.3b13b13b13b14p-58 }, /* -1/13 */
    { 0x1.1111111111111p-4, 0x1.1111111111111p-60 }, /* 1/15 */
    { -0x1.e1e1e1e1e1e1ep-5, -0x1.e1e1e1e1e1e1ep-61 }, /* -1/17 */
    { 0x1.af286bca1af28p-5, 0x1.af286bca1af28p-59 }, /* 1/19 */
    { -0x1.8618618618618p-5, -0x1.8618618618618p-59 }, /* -1/21 */
};

/* For |t| <= 1/32, the omitted alternating tail is bounded by |t|^23/23. */
static qfloat_t qf_atan_kernel(qfloat_t t)
{
    qfloat_t square = qf_sqr(t), polynomial = qf_atan_coefficients[9];
    for (int i = 8; i >= 0; --i)
        polynomial = qf_add(qf_atan_coefficients[i], qf_mul(square, polynomial));
    return qf_sub(t, qf_mul(qf_mul(t, square), polynomial));
}

/* Direct indexing bounds the reduced argument without scanning anchors or iterating towards an angle. */
qfloat_t qf_atan(qfloat_t x)
{
    if (qf_isnan(x))
        return QF_NAN;
    if (fabs(x.hi) < 0x1p-54)
        return x;

    bool negative = qf_signbit(x);
    qfloat_t magnitude = negative ? qf_neg(x) : x;
    if (magnitude.hi > 0x1p116)
        return negative ? qf_neg(QF_PI_2) : QF_PI_2;

    bool reciprocal = qf_gt(magnitude, QF_ONE);
    qfloat_t reduced = reciprocal ? qf_div(QF_ONE, magnitude) : magnitude;
    unsigned index = (unsigned)(16 * reduced.hi + 0.5);
    double anchor = index * 0x1p-4;
    qfloat_t numerator = qf_sub(reduced, (qfloat_t){anchor, 0});
    qfloat_t result = qf_atan_anchors[index];
    if (numerator.hi != 0 || numerator.lo != 0) {
        qfloat_t denominator = qf_add(QF_ONE, qf_mul_double(reduced, anchor));
        qfloat_t tail = qf_atan_kernel(qf_div(numerator, denominator));
        result = index ? qf_add(result, tail) : tail;
    }
    if (reciprocal)
        result = qf_sub(QF_PI_2, result);
    return negative ? qf_neg(result) : result;
}

/* Keep the quotient bounded and avoid a second division when the y coordinate is larger. */
qfloat_t qf_atan2(qfloat_t y, qfloat_t x)
{
    qfloat_t zero = QF_ZERO;

    /* y = 0 */
    if (qf_eq(y, zero)) {
        if (qf_gt(x, zero))
            return zero;
        if (qf_lt(x, zero))
            return QF_PI;
        return zero; /* undefined, return 0 */
    }

    /* x = 0 */
    if (qf_eq(x, zero)) {
        if (qf_gt(y, zero))
            return QF_PI_2;
        else
            return qf_neg(QF_PI_2);
    }

    if (qf_gt(qf_abs(y), qf_abs(x))) {
        qfloat_t angle = qf_atan(qf_div(x, y));
        return qf_gt(y, zero) ? qf_sub(QF_PI_2, angle) : qf_sub(qf_neg(QF_PI_2), angle);
    }

    /* The remaining ratio has magnitude at most one. */
    qfloat_t a = qf_atan(qf_div(y, x));

    if (qf_gt(x, zero))
        return a;

    if (qf_gt(y, zero))
        return qf_add(a, QF_PI);

    return qf_sub(a, QF_PI);
}

/* Factoring the complement avoids cancelling the rounded square near either endpoint. */
static qfloat_t qf_unit_complement_root(qfloat_t x)
{
    return qf_sqrt(qf_mul(qf_sub(QF_ONE, x), qf_add(QF_ONE, x)));
}

/* Evaluate inverse sine with a bounded angular quotient and a factored complement. */
qfloat_t qf_asin(qfloat_t x)
{
    qfloat_t one = QF_ONE;
    qfloat_t zero = QF_ZERO;

    /* Domain check */
    if (qf_gt(qf_abs(x), one))
        return QF_NAN;

    /* Exact endpoints */
    if (qf_eq(x, zero))
        return zero;
    if (qf_eq(x, one))
        return QF_PI_2;
    if (qf_eq(x, qf_neg(one)))
        return qf_neg(QF_PI_2);

    return qf_atan2(x, qf_unit_complement_root(x));
}

/* Form the angle directly, retaining the small result near x = 1 without subtracting two pi/2 values. */
qfloat_t qf_acos(qfloat_t x)
{
    qfloat_t one = QF_ONE;

    if (qf_gt(qf_abs(x), one))
        return QF_NAN;

    return qf_atan2(qf_unit_complement_root(x), x);
}

qfloat_t qf_asec(qfloat_t x)
{
    if (qf_eq(x, QF_ZERO))
        return QF_NAN;
    if (qf_isinf(x))
        return QF_PI_2;
    return qf_acos(qf_div(QF_ONE, x));
}

qfloat_t qf_acosec(qfloat_t x)
{
    if (qf_eq(x, QF_ZERO))
        return QF_NAN;
    if (qf_isinf(x))
        return QF_ZERO;
    return qf_asin(qf_div(QF_ONE, x));
}

qfloat_t qf_acot(qfloat_t x)
{
    if (qf_isposinf(x))
        return QF_ZERO;
    if (qf_isneginf(x))
        return QF_PI;
    return qf_atan2(QF_ONE, x);
}

qfloat_t qf_arcversin(qfloat_t x)
{
    return qf_acos(qf_sub(QF_ONE, x));
}

qfloat_t qf_arcvercos(qfloat_t x)
{
    return qf_acos(qf_sub(x, QF_ONE));
}

qfloat_t qf_arccoversin(qfloat_t x)
{
    return qf_asin(qf_sub(QF_ONE, x));
}

qfloat_t qf_arccovercos(qfloat_t x)
{
    return qf_asin(qf_sub(x, QF_ONE));
}

qfloat_t qf_archaversin(qfloat_t x)
{
    return qf_acos(qf_sub(QF_ONE, qf_mul_double(x, 2.0)));
}

qfloat_t qf_archavercos(qfloat_t x)
{
    return qf_acos(qf_sub(qf_mul_double(x, 2.0), QF_ONE));
}

qfloat_t qf_archacoversin(qfloat_t x)
{
    return qf_asin(qf_sub(QF_ONE, qf_mul_double(x, 2.0)));
}

qfloat_t qf_archacovercos(qfloat_t x)
{
    return qf_asin(qf_sub(qf_mul_double(x, 2.0), QF_ONE));
}

/* Share one exponential, retaining small arguments with the cancellation-free reduced kernel. */
void qfi_sinh_cosh(qfloat_t x, qfloat_t *sine, qfloat_t *cosine)
{
    if (qf_isnan(x)) {
        *sine = *cosine = QF_NAN;
        return;
    }
    if (qf_eq(x, QF_ZERO)) {
        *sine = x;
        *cosine = QF_ONE;
        return;
    }
    qfloat_t magnitude = qf_abs(x), positive_sine;
    if (qf_le(magnitude, QF_HALF)) {
        qfloat_t increment = qf_expm1_kernel(magnitude);
        qfloat_t base = qf_add(QF_ONE, increment);
        qfloat_t denominator = {2 * base.hi, 2 * base.lo};
        qfloat_t correction = qf_mul(increment, qf_div(increment, denominator));
        positive_sine = qf_sub(increment, correction);
        *cosine = qf_add(QF_ONE, correction);
    } else {
        qfloat_t half_exp = qf_isinf(magnitude) ? QF_INF : qf_exp(qf_sub(magnitude, QF_LN2));
        if (qf_isinf(half_exp)) {
            positive_sine = *cosine = QF_INF;
        } else {
            qfloat_t half_inverse = qf_div(QF_QUARTER, half_exp);
            positive_sine = qf_sub(half_exp, half_inverse);
            *cosine = qf_add(half_exp, half_inverse);
        }
    }
    *sine = qf_signbit(x) ? qf_neg(positive_sine) : positive_sine;
}

/* Evaluate hyperbolic sine through the shared stable real kernel. */
qfloat_t qf_sinh(qfloat_t x)
{
    qfloat_t sine, cosine;
    qfi_sinh_cosh(x, &sine, &cosine);
    return sine;
}

/* Evaluate hyperbolic cosine through the shared stable real kernel. */
qfloat_t qf_cosh(qfloat_t x)
{
    qfloat_t sine, cosine;
    qfi_sinh_cosh(x, &sine, &cosine);
    return cosine;
}

/* Preserve tiny arguments and use a decaying exponential on the bounded-ratio branch. */
qfloat_t qf_tanh(qfloat_t x)
{
    if (qf_isnan(x) || qf_eq(x, QF_ZERO))
        return x;
    qfloat_t magnitude = qf_abs(x);
    if (magnitude.hi > QF_HYPERBOLIC_TAIL_LIMIT)
        return qf_signbit(x) ? QF_NEG_ONE : QF_ONE;
    if (qf_le(magnitude, QF_HALF)) {
        qfloat_t sine, cosine;
        qfi_sinh_cosh(x, &sine, &cosine);
        return qf_div(sine, cosine);
    }
    qfloat_t tail = qf_exp(qf_mul_double(magnitude, -2));
    qfloat_t result = qf_div(qf_sub(QF_ONE, tail), qf_add(QF_ONE, tail));
    return qf_signbit(x) ? qf_neg(result) : result;
}

static qfloat_t qf_hyperbolic_reciprocal(qfloat_t value)
{
    if (qf_isinf(value))
        return qf_signbit(value) ? qf_neg(QF_ZERO) : QF_ZERO;
    if (value.hi != 0 && fabs(value.hi) < 0x1p-1022 && isinf(1 / value.hi))
        return qf_signbit(value) ? QF_NINF : QF_INF;
    return qf_div(QF_ONE, value);
}

/* Avoid an indeterminate division when hyperbolic cosine exceeds the stored exponent range. */
qfloat_t qf_sech(qfloat_t x)
{
    qfloat_t magnitude = qf_abs(x);
    if (qf_isinf(magnitude))
        return QF_ZERO;
    if (magnitude.hi > QF_HYPERBOLIC_TAIL_LIMIT)
        return qf_exp(qf_sub(QF_LN2, magnitude));
    return qf_hyperbolic_reciprocal(qf_cosh(x));
}

/* Preserve the signed zero limit when hyperbolic sine exceeds the stored exponent range. */
qfloat_t qf_cosech(qfloat_t x)
{
    qfloat_t magnitude = qf_abs(x);
    if (qf_isinf(magnitude))
        return qf_signbit(x) ? qf_neg(QF_ZERO) : QF_ZERO;
    if (magnitude.hi > QF_HYPERBOLIC_TAIL_LIMIT) {
        qfloat_t result = qf_exp(qf_sub(QF_LN2, magnitude));
        return qf_signbit(x) ? qf_neg(result) : result;
    }
    return qf_hyperbolic_reciprocal(qf_sinh(x));
}

/* Reuse the stable tangent ratio, including its finite limits at large real arguments. */
qfloat_t qf_coth(qfloat_t x)
{
    return qf_hyperbolic_reciprocal(qf_tanh(x));
}

/* Restore the part of an increment lost while forming 1+x, before the logarithm magnifies that loss near zero. */
static qfloat_t qf_log1p_increment(qfloat_t increment)
{
    qfloat_t sum = qf_add(QF_ONE, increment);
    qfloat_t lost = qf_sub(increment, qf_sub(sum, QF_ONE));
    qfloat_t result = qf_log(sum);
    return lost.hi == 0 && lost.lo == 0 ? result : qf_add(result, qf_div(lost, sum));
}

/* Use odd symmetry to avoid negative-argument cancellation and logarithmic scaling before squaring can overflow. */
qfloat_t qf_asinh(qfloat_t x)
{
    if (qf_isnan(x) || qf_isinf(x) || fabs(x.hi) < 0x1p-54)
        return x;
    qfloat_t magnitude = qf_abs(x);
    qfloat_t result;
    if (magnitude.hi > 0x1p54) {
        result = qf_add(qf_log(magnitude), QF_LN2);
    } else {
        qfloat_t square = qf_sqr(magnitude), root = qf_sqrt(qf_add(square, QF_ONE));
        qfloat_t increment = qf_add(magnitude, qf_div(square, qf_add(QF_ONE, root)));
        result = qf_log1p_increment(increment);
    }
    return qf_signbit(x) ? qf_neg(result) : result;
}

/* One factored square root retains endpoint differences; the large-input logarithm avoids intermediate overflow. */
qfloat_t qf_acosh(qfloat_t x)
{
    if (qf_isnan(x) || qf_lt(x, QF_ONE))
        return QF_NAN;
    if (qf_eq(x, QF_ONE))
        return QF_ZERO;
    if (qf_isinf(x))
        return QF_INF;
    if (x.hi > 0x1p54)
        return qf_add(qf_log(x), QF_LN2);
    qfloat_t root = qf_sqrt(qf_mul(qf_sub(x, QF_ONE), qf_add(x, QF_ONE)));
    return qf_log1p_increment(qf_add(qf_sub(x, QF_ONE), root));
}

/* Preserve small increments and avoid a quotient overflow for complements at the subnormal endpoint. */
qfloat_t qf_atanh(qfloat_t x)
{
    qfloat_t magnitude = qf_abs(x);
    if (qf_isnan(x) || qf_ge(magnitude, QF_ONE))
        return QF_NAN;
    if (magnitude.hi < 0x1p-54)
        return x;
    qfloat_t complement = qf_sub(QF_ONE, magnitude), logarithm;
    if (complement.hi >= 0x1p-1000) {
        qfloat_t twice = {2 * magnitude.hi, 2 * magnitude.lo};
        logarithm = qf_log1p_increment(qf_div(twice, complement));
    } else {
        logarithm = qf_sub(qf_log1p_increment(magnitude), qf_log(complement));
    }
    qfloat_t result = {0.5 * logarithm.hi, 0.5 * logarithm.lo};
    return qf_signbit(x) ? qf_neg(result) : result;
}

qfloat_t qf_asech(qfloat_t x)
{
    return qf_acosh(qf_div(QF_ONE, x));
}

qfloat_t qf_acosech(qfloat_t x)
{
    return qf_asinh(qf_div(QF_ONE, x));
}

qfloat_t qf_acoth(qfloat_t x)
{
    return qf_atanh(qf_div(QF_ONE, x));
}

qfloat_t qf_gamma(qfloat_t x)
{
    int is_pos_half_integer = x.hi > 0.0 && !qf_is_integer(x) && qf_is_integer(qf_mul_double(x, 2.0));

    /* The weakest historical gamma regime is below 1.
       Keep that accuracy rescue, but let x >= 1 use the faster
       reduction/polynomial path again. Avoid the half-integers where
       qf_lgamma() intentionally delegates back here. */
    if (x.hi > 0.75 && x.hi < 1.0 && !is_pos_half_integer)
        return qf_exp(qf_lgamma(x));

    /* Reject extreme magnitudes for now */
    if (fabs(x.hi) > 1e+240)
        return (qfloat_t){NAN, NAN};

    /* Coefficients for 1/gamma(1+x) - x ... */
    static const qfloat_t c[] = {
        {0.57721566490153287, -4.9429151524306318e-18},     {-0.6558780715202539, 2.137185197068536e-17},
        {-0.042002635034095237, 1.4920306285650486e-18},    {0.16653861138229148, 1.0189144546842026e-17},
        {-0.042197734555544333, -3.3579992682480126e-18},   {-0.009621971527876973, -5.3000313688302694e-19},
        {0.0072189432466630999, -3.6006537063394298e-19},   {-0.0011651675918590652, 5.6599478538809832e-20},
        {-0.00021524167411495098, 2.3758686180729462e-21},  {0.0001280502823881162, -9.3591244991989629e-21},
        {-2.0134854780788239e-05, 3.0488773972038167e-23},  {-1.2504934821426706e-06, -2.6621409227189828e-23},
        {1.1330272319816959e-06, -4.62223521210487e-23},    {-2.0563384169776071e-07, -3.0061601618645131e-24},
        {6.1160951044814161e-09, -2.6934582981713047e-25},  {5.0020076444692229e-09, -1.5381236140567385e-26},
        {-1.18127457048702e-09, -1.0052356155716209e-25},   {1.0434267116911005e-10, -2.9298419956825013e-27},
        {7.7822634399050708e-12, 4.3972555565958471e-28},   {-3.696805618642206e-12, 2.7050034921703867e-28},
        {5.1003702874544758e-13, 2.2530014610858764e-29},   {-2.0583260535665066e-14, -1.4747481491954327e-30},
        {-5.3481225394230178e-15, -1.6208384686356537e-31}, {1.2267786282382608e-15, -5.0729151460238656e-32},
        {-1.1812593016974588e-16, 6.4222578381496798e-33},  {1.1866922547516004e-18, -4.2037265494226025e-35},
        {1.4123806553180319e-18, -7.5769467011162874e-35},  {-2.2987456844353702e-19, 1.3335481917069349e-36},
        {1.7144063219273374e-20, 5.2307151504269495e-38},   {1.3373517304936931e-22, 2.6434059649079244e-39},
        {-2.0542335517666728e-22, 3.6856892424569032e-39},  {2.7360300486080001e-23, -2.8599315416397761e-39},
        {-1.7323564459105165e-24, -1.75408835081976e-40},   {-2.3606190244992872e-26, -1.2602250169957861e-42},
        {1.8649829417172943e-26, 8.7747756172909715e-43},   {2.2180956242071973e-27, -6.809640315042761e-44},
        {1.2977819749479937e-28, -3.3256924668040879e-45},  {1.1806974749665284e-30, -4.1849492759666025e-48},
        {-1.1245843492770881e-30, -2.0184281548735493e-47}, {1.2770851751408661e-31, 1.0535632367878755e-47},
        {-7.391451169615141e-33, 1.8114253268366172e-49},   {1.1347502575542158e-35, -4.9791058715013262e-52},
        {4.639134641058722e-35, 2.6040634859975001e-52}};

    const int n = (int)(sizeof(c) / sizeof(c[0]));

    /* ss = x, f = 1, sum = 0 */
    qfloat_t ss = x;
    qfloat_t f = QF_ONE;
    qfloat_t sum = QF_ZERO;
    qfloat_t one = QF_ONE;

    /* Reduce x into [1,2) by shifting and accumulating f */
    while (ss.hi > 1.0) {
        ss = qf_sub(ss, one);
        f = qf_mul(f, ss);
    }

    while (ss.hi < 1.0) {
        f = qf_div(f, ss);
        ss = qf_add(ss, one);
    }

    /* If ss == 1, gamma(x) = f */
    if (ss.hi == 1.0 && ss.lo == 0.0)
        return f;

    /* ss = ss - 1 */
    ss = qf_sub(ss, one);

    /* Horner evaluation of polynomial */
    for (int i = n - 1; i >= 0; i--) {
        qfloat_t tmp = qf_mul(ss, sum);
        tmp = qf_add(tmp, c[i]);
        sum = tmp;
    }

    /* temp = 1 + ss * sum */
    qfloat_t temp = qf_add(one, qf_mul(ss, sum));

    /* result = f / temp */
    return qf_div(f, temp);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_factorialinv(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_factorialinv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* lgamma */

/* Chebyshev coefficients for lgamma on x in [1,2] */
/* x = 1.5 + 0.5*y, y in [-1,1] */
static const qfloat_t QF_LGAMMA_C[] = {
    {-6.08999038183025906e-02, -1.67161028145317951e-18}, {4.68966674650670226e-03, -8.00414782984271387e-20},
    {6.03821964754341009e-02, 8.91374388867524059e-19},   {-4.62354291360419882e-03, -1.50080384149393643e-19},
    {5.08594246177812852e-04, -4.64865960072415394e-20},  {-6.48096309907942919e-05, 6.08542959501079400e-21},
    {8.91789555893555209e-06, 3.64946801639257361e-22},   {-1.28460622392681072e-06, 5.13415286655144083e-23},
    {1.90645789381254639e-07, -6.73825530594384962e-24},  {-2.88863999762326789e-08, -1.02191936721667432e-24},
    {4.44388964696602180e-09, 2.32420800108149269e-25},   {-6.91644118641151481e-10, -4.43529847594145473e-26},
    {1.08642239812207473e-10, -6.31783249108896957e-27},  {-1.71936441435665828e-11, -1.65929888887441709e-28},
    {2.73808111348050974e-12, -2.44643404739865581e-29},  {-4.38351981266623460e-13, 2.43587894320257005e-29},
    {7.04983690833580226e-14, 1.80750883256918504e-30},   {-1.13831191223879100e-14, -6.61987983795187872e-31},
    {1.84443899804457734e-15, -1.03502551361958826e-33},  {-2.99791195728252394e-16, -4.70682418520674646e-33},
    {4.88633780521465099e-17, -2.18707254275030300e-33},  {-7.98432732970867613e-18, -2.83974669811037101e-34},
    {1.30761814113621808e-18, 4.59424372259388873e-37},   {-2.14596610292519470e-19, -1.06374646291926466e-35},
    {3.52847599204739409e-20, 1.86807197209395812e-36},   {-5.81174419925206039e-21, 1.07441003363300641e-39},
    {9.58785514221059594e-22, -6.97965797235405770e-38},  {-1.58408867977223588e-22, -7.04997204669257162e-39},
    {2.62079917095521999e-23, -5.14720645065674467e-40},  {-4.34152534587496908e-24, 3.43741543057570546e-41},
    {7.20058323882912525e-25, 2.13645720841362319e-41},   {-1.19557229613262265e-25, -3.99052811166131268e-42},
    {1.98717527367176802e-26, 1.20574236884886726e-42},   {-3.30613691379029724e-27, -3.29526650073585415e-43},
    {5.50559780589002012e-28, -3.18258650823278825e-44},  {-9.17622347123853872e-29, -4.26164431763687497e-45},
    {1.53065795475830925e-29, 8.10791405401706583e-46},   {-2.55521564526239694e-30, 5.58787868610482347e-47},
    {4.26868702632878174e-31, -2.51950511524706172e-48},  {-7.13611652116631315e-32, -2.36529320285422706e-48},
    {1.19375492841650126e-32, 4.16816997158601089e-50},
};

static const int QF_LGAMMA_N = sizeof(QF_LGAMMA_C) / sizeof(QF_LGAMMA_C[0]);

/* x in [1,2] */
/* Chebyshev core: lgamma(x) on x in [1,2] */
/* x = 1.5 + 0.5*y, y in [-1,1] */
static qfloat_t qf_lgamma_core_1_2(qfloat_t x)
{
    qfloat_t one_point_five = qf_div((qfloat_t){3.0, 0.0}, (qfloat_t){2.0, 0.0});
    qfloat_t two = QF_TWO;

    /* y = 2*(x - 1.5) */
    qfloat_t t = qf_sub(x, one_point_five);
    qfloat_t y = qf_mul(two, t);

    qfloat_t b1 = QF_ZERO;
    qfloat_t b2 = QF_ZERO;

    /* k = N .. 1  (do NOT include c[0] in the loop) */
    for (int k = QF_LGAMMA_N - 1; k >= 1; --k) {
        qfloat_t term = qf_mul(y, b1);   /* y*b1 */
        term = qf_add(term, term);       /* 2*y*b1 */
        qfloat_t bk = qf_sub(term, b2);  /* 2*y*b1 - b2 */
        bk = qf_add(bk, QF_LGAMMA_C[k]); /* + c_k */
        b2 = b1;
        b1 = bk;
    }

    /* f(y) = c0 + y*b1 - b2 */
    qfloat_t yb1 = qf_mul(y, b1);
    qfloat_t res = qf_add(QF_LGAMMA_C[0], qf_sub(yb1, b2));
    return res;
}

static int qf_is_integer(qfloat_t x)
{
    /* crude but effective: check hi is integer and lo is (near) zero */
    double r = nearbyint(x.hi);
    if (fabs(x.hi - r) > 1e-30)
        return 0;
    if (fabs(x.lo) > 1e-30)
        return 0;
    return 1;
}

qfloat_t qf_lgamma(qfloat_t x)
{
    if (x.hi <= 0.0 && qf_is_integer(x)) {
        return QF_NAN;
    }

    if (x.hi > 0.0 && !qf_is_integer(x) && qf_is_integer(qf_mul_double(x, 2.0))) {
        return qf_log(qf_gamma(x));
    }

    /* Handle poles and reflection as you already do */
    if (x.hi < 0.5) {
        qfloat_t one_minus_x = qf_sub(QF_ONE, x);
        qfloat_t lg1mx = qf_lgamma(one_minus_x);

        qfloat_t pix = qf_mul(QF_PI, x);
        qfloat_t sin_pix = qf_sin(pix);
        qfloat_t sin_abs = qf_abs(sin_pix);

        qfloat_t term = qf_sub(qf_log(QF_PI), qf_log(sin_abs));
        return qf_sub(term, lg1mx);
    }

    /* Shift x into [1,2] using recurrence */
    qfloat_t acc = QF_ZERO;
    qfloat_t one = QF_ONE;

    qfloat_t z = x;
    while (z.hi > 2.0) {
        qfloat_t zm1 = qf_sub(z, one);
        acc = qf_add(acc, qf_log(zm1));
        z = zm1;
    }
    while (z.hi < 1.0) {
        acc = qf_sub(acc, qf_log(z));
        z = qf_add(z, one);
    }

    /* Now z in [1,2] */
    qfloat_t core = qf_lgamma_core_1_2(z);
    return qf_add(core, acc);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_lgammainv(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_lgammainv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* Evaluate the decreasing positive log-gamma inverse through the native scalar solver. */
qfloat_t qf_lgammainv_m1(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_lgammainv_m1(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* digamma */
static const qfloat_t QF_DIGAMMA_C[] = {
    {-1.90285404176089613e-02, 5.77950654326901646e-19},  {4.91415393029387138e-01, -1.00314059023864708e-17},
    {-5.68157478212447317e-02, 1.47606722184751199e-18},  {8.35782122591431295e-03, 1.84833746441407156e-19},
    {-1.33323285799434262e-03, 2.44253141837223908e-20},  {2.20313287069308242e-04, 7.04743594459306408e-21},
    {-3.70402381784568812e-05, -2.41558762401185015e-21}, {6.28379365485498991e-06, -1.72214002405117141e-23},
    {-1.07126390850618494e-06, -4.15021640019019289e-23}, {1.83128394654841645e-07, 1.31143123378132922e-23},
    {-3.13535093618085118e-08, 1.90437811832256668e-24},  {5.37280877620077694e-09, -3.18422729277816914e-25},
    {-9.21168141597842787e-10, 3.01991146790539010e-26},  {1.57981265214818217e-10, 1.06826244367357038e-26},
    {-2.70986461323804431e-11, 5.33776877776948319e-29},  {4.64872285990968355e-12, -6.42760009157896288e-29},
    {-7.97527256383036903e-13, 5.48906401220595635e-30},  {1.36827238574769926e-13, -3.25172343071082977e-30},
    {-2.34751560606589727e-14, 1.71489761339785169e-32},  {4.02763071556035413e-15, -2.17579728461725310e-32},
    {-6.91025185311790359e-16, -1.95628384008146353e-32}, {1.18560471388633490e-16, 5.29641084491198226e-33},
    {-2.03416896162615605e-17, 1.20954595229290271e-33},  {3.49007496864630452e-18, -1.36622344131104636e-34},
    {-5.98801469349767083e-19, -2.66267378666949710e-35}, {1.02738016280805886e-19, -2.99363748919878719e-36},
    {-1.76270494245610717e-20, 3.49210972887234883e-37},  {3.02432280181569192e-21, 1.27466687154981162e-37},
    {-5.18891683020923120e-22, -1.78666228593633717e-38}, {8.90277303458457169e-23, -2.96369672922930009e-39},
    {-1.52747428994267271e-23, -1.28287361944115855e-39}, {2.62073147989620832e-24, -1.73156098461752579e-41},
    {-4.49646427382207021e-25, 3.84713318267651681e-41},  {7.71471295963450907e-26, 5.40922237403262156e-43},
    {-1.32363547618877013e-26, -1.25706875670109363e-42}, {2.27099943624082203e-27, -1.53013807540290209e-43},
    {-3.89641902153747750e-28, 1.21847106439810112e-44},  {6.68519813888564475e-29, -7.18464767771076781e-46},
    {-1.14699866549129985e-29, -2.89245204428577906e-46}, {1.96793858865896475e-30, 1.48246258276809115e-47},
    {-3.37644881893549909e-31, -7.84061880361953800e-48},
};

static const int QF_DIGAMMA_N = sizeof(QF_DIGAMMA_C) / sizeof(QF_DIGAMMA_C[0]);

/* Asymptotic digamma for x >= 8 */
static qfloat_t qf_digamma_core_1_2(qfloat_t x)
{
    qfloat_t one_point_five = (qfloat_t){1.5, 0.0};
    qfloat_t two = QF_TWO;

    qfloat_t t = qf_sub(x, one_point_five);
    qfloat_t y = qf_mul(two, t);

    qfloat_t b1 = QF_ZERO;
    qfloat_t b2 = QF_ZERO;

    for (int k = QF_DIGAMMA_N - 1; k >= 1; --k) {
        qfloat_t term = qf_mul(y, b1);
        term = qf_add(term, term);
        qfloat_t bk = qf_sub(term, b2);
        bk = qf_add(bk, QF_DIGAMMA_C[k]);
        b2 = b1;
        b1 = bk;
    }

    qfloat_t yb1 = qf_mul(y, b1);
    qfloat_t res = qf_add(QF_DIGAMMA_C[0], qf_sub(yb1, b2));
    return res;
}

static const qfloat_t QF_DIGAMMA_C_8_20[] = {
    {2.54950422984596603e+00, -2.09119746016275927e-16},  {4.68589303047532435e-01, 7.66340925430541880e-18},
    {-5.48629055282131919e-02, 5.94722323398451975e-19},  {8.55970924708734579e-03, -1.55316535645569145e-19},
    {-1.50157808062876012e-03, -5.23010271126881327e-20}, {2.80816752048716517e-04, 3.26891307598668353e-22},
    {-5.46746185277003971e-05, -8.41274598327493914e-22}, {1.09431770690511839e-05, 5.37240696950517601e-22},
    {-2.23469416121451561e-06, 9.43404942376238626e-23},  {4.63336139407399596e-07, 2.02850169436541142e-23},
    {-9.72154361378278585e-08, -6.17292219697947856e-24}, {2.05924060670192887e-08, 8.92944176059212616e-25},
    {-4.39595526923414367e-09, -3.85561470010516859e-25}, {9.44492147297975419e-10, 7.48681058004827020e-26},
    {-2.04030783999987236e-10, 6.37250994137952819e-27},  {4.42783887629607408e-11, -1.00337349061612093e-28},
    {-9.64722203147335565e-12, 7.09849273471600496e-28},  {2.10908948581337061e-12, 1.00923614250666221e-28},
    {-4.62464368342014497e-13, -8.24091266461147395e-30}, {1.01669803272339272e-13, 5.37396311345255245e-30},
    {-2.24027412129914093e-14, 4.15569640714869150e-32},  {4.94642108934845712e-15, -1.35494938565922316e-31},
    {-1.09411631291027294e-15, -3.21679576000587572e-32}, {2.42400588115582970e-16, 2.37780837984352437e-32},
    {-5.37809081710171457e-17, -1.99178852486117083e-33}, {1.19476584815702535e-17, -4.87860090383926079e-34},
    {-2.65730569201736606e-18, -1.58018102531447681e-34}, {5.91636357563904049e-19, -3.01369635443818123e-35},
    {-1.31849693670185424e-19, 6.22264614029992917e-36},  {2.94086832206377069e-20, -4.55650533303423022e-37},
    {-6.56462209470111854e-21, 5.64166333574949169e-38},  {1.46639438931999229e-21, 9.20812396853552739e-38},
    {-3.27771507299573072e-22, -3.11050936062752757e-39}, {7.33071300097256533e-23, -2.33614557130863466e-39},
    {-1.64041447251502394e-23, 1.07940145553020031e-39},  {3.67259686204029976e-24, -2.99094772511882266e-40},
    {-8.22596941684426241e-25, -6.13353410222867454e-42}, {1.84322639825345939e-25, -1.01090471483355077e-41},
    {-4.13174165609741238e-26, 2.82948228976731020e-42},  {9.26482064151839989e-27, -7.64139054045586873e-44},
    {-2.07815517401612575e-27, 1.24097757863511696e-43},  {4.66277914882720062e-28, 1.12128970468799759e-44},
    {-1.04647158273489964e-28, 3.45115668269509025e-45},  {2.34918082945703175e-29, -8.54386302190212043e-46},
    {-5.27476807242550816e-30, -1.96837563137223220e-46}, {1.18462372010939758e-30, -4.05748394249842265e-47},
    {-2.66097316817147352e-31, -2.29281033419110456e-48}, {5.97829110182441406e-32, -3.50820600036048337e-48},
    {-1.34333438600136001e-32, -1.30185301499354292e-48}, {3.01895212801414155e-33, -3.21653300105483220e-50},
    {-6.78560073114749181e-34, -3.59234351763996687e-50}, {1.52537184784109782e-34, -2.76250027186877719e-51},
    {-3.42936919952149926e-35, -1.26344965765483598e-51}, {7.71080878101812822e-36, -5.81648630510925356e-52},
    {-1.73392054486389538e-36, 3.01171404808667397e-53},  {3.89940820263927923e-37, -1.46817298701566144e-53},
    {-8.77011726400388661e-38, 4.27347369163916683e-54},  {1.97263380858744082e-38, -2.65872524920411217e-55},
    {-4.43730537545962758e-39, 2.83184759699717909e-55},  {9.98209137301931613e-40, 1.55764712514258647e-56},
    {-2.24569581745285912e-40, -2.69329227245850776e-57}, {5.05248979264752302e-41, -2.21244120016699501e-57},
    {-1.13679773886279710e-41, 1.38531827473891985e-58},  {2.55789350652751397e-42, 3.83164022160231196e-59},
    {-5.75574590275790612e-43, -2.86680964297605779e-59}, {1.29520698365242855e-43, 1.49934637999608797e-60},
    {-2.91469946287079303e-44, -1.66476245476715657e-60}, {6.55940060653321680e-45, 7.89592189740674819e-62},
    {-1.47621335357011412e-45, 1.08536005285453660e-62},  {3.32236711107112803e-46, 1.43350665400540364e-62},
    {-7.47753787722548085e-47, 4.67408071318429684e-63},  {1.68298874128133347e-47, -6.43586748664060322e-64},
    {-3.78803975904979566e-48, -1.77054886526016087e-64}, {8.52624449917679186e-49, -7.12649910268406436e-65},
    {-1.91915582115639763e-49, -1.03966904242559168e-65}, {4.31987534874810472e-50, -3.00304905000790884e-67},
    {-9.72389110486293897e-51, -7.22149325186610660e-68}, {2.18885135597211899e-51, 9.07490570731457596e-68},
    {-4.92718905179103295e-52, 8.26506117798127763e-69},  {1.10914533469180689e-52, -8.62454683886728293e-69},
    {-2.49679853174101265e-53, -1.39000124035474389e-70},
};

static const int QF_DIGAMMA_N_8_20 = sizeof(QF_DIGAMMA_C_8_20) / sizeof(QF_DIGAMMA_C_8_20[0]);

static qfloat_t qf_digamma_core_8_20(qfloat_t x)
{
    qfloat_t centre = (qfloat_t){14.0, 0.0};
    qfloat_t halfw = (qfloat_t){6.0, 0.0};

    qfloat_t t = qf_sub(x, centre);
    qfloat_t y = qf_div(t, halfw); /* y in [-1,1] */

    qfloat_t b1 = QF_ZERO;
    qfloat_t b2 = QF_ZERO;

    for (int k = QF_DIGAMMA_N_8_20 - 1; k >= 1; --k) {
        qfloat_t term = qf_mul(y, b1);
        term = qf_add(term, term); /* 2*y*b1 */
        qfloat_t bk = qf_sub(term, b2);
        bk = qf_add(bk, QF_DIGAMMA_C_8_20[k]);
        b2 = b1;
        b1 = bk;
    }

    qfloat_t yb1 = qf_mul(y, b1);
    return qf_add(QF_DIGAMMA_C_8_20[0], qf_sub(yb1, b2));
}

static qfloat_t qf_digamma_asymp(qfloat_t x)
{
    /* psi(x) ~ log(x) - 1/(2x) - 1/(12x^2) + 1/(120x^4) - 1/(252x^6) + ... */
    qfloat_t logx = qf_log(x);

    qfloat_t x2 = qf_sqr(x);
    qfloat_t x4 = qf_sqr(x2);
    qfloat_t x6 = qf_mul(x4, x2);

    qfloat_t one = QF_ONE;
    qfloat_t t1 = qf_div(qf_div(one, QF_TWO), x);
    qfloat_t t2 = qf_div(qf_div(one, (qfloat_t){12.0, 0.0}), x2);
    qfloat_t t3 = qf_div(qf_div(one, (qfloat_t){120.0, 0.0}), x4);
    qfloat_t t4 = qf_div(qf_div(one, (qfloat_t){252.0, 0.0}), x6);

    qfloat_t s = qf_sub(logx, t1);
    s = qf_sub(s, t2);
    s = qf_add(s, t3);
    s = qf_sub(s, t4);

    return s;
}

qfloat_t qf_digamma(qfloat_t x)
{
    qfloat_t one = QF_ONE;
    qfloat_t pi = QF_PI;

    /* Poles */
    if (x.hi <= 0.0 && x.hi == floor(x.hi))
        return QF_NAN;

    /* Reflection */
    if (x.hi < 0.5) {
        qfloat_t one_minus_x = qf_sub(one, x);
        qfloat_t psi_1mx = qf_digamma(one_minus_x);

        qfloat_t pix = qf_mul(pi, x);
        qfloat_t sinx, cosx;
        qfi_sin_cos(pix, &sinx, &cosx);
        qfloat_t cot = qf_div(cosx, sinx);

        return qf_sub(psi_1mx, qf_mul(pi, cot));
    }

    /* Region A: reduce upward into [1,2] */
    if (x.hi < 1.0) {
        return qf_sub(qf_digamma(qf_add(x, one)), qf_div(one, x));
    }

    /* Region B: [1,2] → low‑range core */
    if (x.hi <= 2.0) {
        return qf_digamma_core_1_2(x);
    }

    /* Region C: (2,8) → reduce downward into [1,2] */
    if (x.hi < 8.0) {
        return qf_add(qf_digamma(qf_sub(x, one)), qf_div(one, qf_sub(x, one)));
    }

    /* Region D: [8,20] → high‑range core */
    if (x.hi <= 20.0) {
        return qf_digamma_core_8_20(x);
    }

    /* Region E: x > 20 → asymptotic */
    return qf_digamma_asymp(x);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_digammainv(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_digammainv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* Evaluate the q-digamma function on its real principal branch. */
qfloat_t qf_qdigamma(qfloat_t q, qfloat_t z)
{
    const qfloat_t tolerance = qf_from_double(1e-34);
    qfloat_t log_q;
    qfloat_t power;
    qfloat_t sum;

    if (qf_isnan(q) || qf_isnan(z) || qf_le(q, QF_ZERO))
        return QF_NAN;
    if (qf_eq(q, QF_ONE))
        return qf_digamma(z);
    if (qf_gt(q, QF_ONE)) {
        qfloat_t reciprocal = qf_div(QF_ONE, q);
        qfloat_t shifted = qf_sub(z, qf_from_double(1.5));

        return qf_add(qf_qdigamma(reciprocal, z), qf_mul(shifted, qf_log(q)));
    }

    log_q = qf_log(q);
    power = qf_pow(q, z);
    sum = qf_neg(qf_log(qf_sub(QF_ONE, q)));
    for (long k = 0L; k < QF_QDIGAMMA_SERIES_MAX_TERMS; ++k) {
        qfloat_t denominator = qf_sub(QF_ONE, power);
        qfloat_t term;

        if (qf_eq(denominator, QF_ZERO))
            return QF_NAN;
        term = qf_mul(log_q, qf_div(power, denominator));
        sum = qf_add(sum, term);
        if (k > 8L && qf_le(qf_abs(term), qf_mul(tolerance, qf_add(QF_ONE, qf_abs(sum)))))
            return sum;
        power = qf_mul(power, q);
    }
    return QF_NAN;
}

/* trigamma */

/* Asymptotic expansion of psi'(x) for x > 20.
 *
 * psi'(x) ~ 1/x + 1/(2x^2) + sum_{n=1..N} B_{2n} / x^{2n+1}
 *
 * Bernoulli numbers B_2, B_4, ..., B_34 are given as exact rational
 * fractions (numerators fit in 43 bits, exact as double).
 * At x = 20, 17 terms give truncation error < 2e-34 (well within qfloat_t
 * precision).  Optimal-truncation error at x > 20 is < e^{-125} ~ 10^{-55}.
 */
static qfloat_t qf_trigamma_asymp(qfloat_t x)
{
    qfloat_t xi = qf_div(QF_ONE, x);
    qfloat_t xi2 = qf_sqr(xi);
    qfloat_t xip = xi;
    qfloat_t sum = xip; /* 1/x */
    xip = qf_mul(xip, xi);
    sum = qf_add(sum, qf_mul(xip, QF_HALF)); /* 1/(2x^2) */
    xip = qf_mul(xip, xi);                   /* xi^3 */

    for (size_t n = 0u; n < QFI_BERNOULLI_EVEN_TERM_COUNT; n++) {
        qfloat_t coeff =
            qf_div(qf_from_double(QFI_BERNOULLI_EVEN_TERMS[n].num), qf_from_double(QFI_BERNOULLI_EVEN_TERMS[n].den));
        if (QFI_BERNOULLI_EVEN_TERMS[n].sign < 0)
            coeff = qf_neg(coeff);
        sum = qf_add(sum, qf_mul(coeff, xip));
        xip = qf_mul(xip, xi2);
    }
    return sum;
}

qfloat_t qf_trigamma(qfloat_t x)
{
    qfloat_t one = QF_ONE;

    if (qf_isposinf(x))
        return QF_ZERO;

    /* Poles at non-positive integers */
    if (x.hi <= 0.0 && x.hi == floor(x.hi))
        return QF_NAN;

    /* Reflection: psi'(x) + psi'(1-x) = pi^2 / sin^2(pi*x) */
    if (x.hi < 0.5) {
        qfloat_t sinpx = qf_sin(qf_mul(QF_PI, x));
        qfloat_t pi2 = qf_sqr(QF_PI);
        return qf_sub(qf_div(pi2, qf_sqr(sinpx)), qf_trigamma(qf_sub(one, x)));
    }

    /* Recurrence: psi'(x) = psi'(x+1) + 1/x^2 — shift x to > 20 */
    if (x.hi <= 20.0) {
        qfloat_t inv_x2 = qf_div(one, qf_sqr(x));
        return qf_add(inv_x2, qf_trigamma(qf_add(x, one)));
    }

    return qf_trigamma_asymp(x);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_trigammainv(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_trigammainv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* tetragamma — ψ''(x), second derivative of digamma
 *
 * Derived by differentiating the trigamma asymptotic series term by term:
 *   ψ'(x) ≈ 1/x + 1/(2x²) + Σ B_{2k}/x^{2k+1}
 *   ψ''(x) = d/dx ψ'(x) = -1/x² - 1/x³ - Σ (2k+1)·B_{2k}/x^{2k+2}
 *
 * Same Bernoulli numbers as trigamma; the k-th coefficient gains a factor (2k+1).
 * Reflection:  ψ''(x) = ψ''(1-x) + 2π³cos(πx)/sin³(πx)
 * Recurrence:  ψ''(x) = ψ''(x+1) - 2/x³
 * Asymptotic region: x > 20
 */

static qfloat_t qf_tetragamma_asymp(qfloat_t x)
{
    qfloat_t xi = qf_div(QF_ONE, x);
    qfloat_t xi2 = qf_sqr(xi);
    qfloat_t xip = xi2;     /* xi^2 = 1/x^2 */
    qfloat_t sum = xip;     /* leading term: 1/x^2 */
    xip = qf_mul(xip, xi);  /* xi^3 */
    sum = qf_add(sum, xip); /* + 1/x^3 */
    xip = qf_mul(xip, xi);  /* xi^4 — start of Bernoulli terms */

    for (size_t n = 0u; n < QFI_BERNOULLI_EVEN_TERM_COUNT; n++) {
        double mult = (double)(2u * (n + 1u) + 1u);
        qfloat_t raw =
            qf_div(qf_from_double(QFI_BERNOULLI_EVEN_TERMS[n].num), qf_from_double(QFI_BERNOULLI_EVEN_TERMS[n].den));
        qfloat_t coeff = qf_mul(qf_from_double(mult), raw);
        if (QFI_BERNOULLI_EVEN_TERMS[n].sign < 0)
            coeff = qf_neg(coeff);
        sum = qf_add(sum, qf_mul(coeff, xip));
        xip = qf_mul(xip, xi2);
    }

    return qf_neg(sum); /* ψ''(x) = −(sum) */
}

qfloat_t qf_tetragamma(qfloat_t x)
{
    qfloat_t one = QF_ONE;

    if (qf_isposinf(x))
        return QF_ZERO;

    if (x.hi <= 0.0 && x.hi == floor(x.hi))
        return QF_NAN;

    /* Reflection: ψ''(x) = ψ''(1-x) - 2π³cos(πx)/sin³(πx). */
    if (x.hi < 0.5) {
        qfloat_t px = qf_mul(QF_PI, x);
        qfloat_t spx, cpx;
        qfi_sin_cos(px, &spx, &cpx);
        qfloat_t pi3 = qf_mul(QF_PI, qf_sqr(QF_PI));
        qfloat_t refl = qf_div(qf_mul(QF_TWO, qf_mul(pi3, cpx)), qf_mul(spx, qf_sqr(spx)));
        return qf_sub(qf_tetragamma(qf_sub(one, x)), refl);
    }

    /* Recurrence: ψ''(x) = ψ''(x+1) − 2/x³ — shift x > 20 */
    if (x.hi <= 20.0) {
        qfloat_t two_over_x3 = qf_div(QF_TWO, qf_mul(x, qf_sqr(x)));
        return qf_sub(qf_tetragamma(qf_add(x, one)), two_over_x3);
    }

    return qf_tetragamma_asymp(x);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_tetragammainv(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_tetragammainv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

static qfloat_t qf_factorial_uint(unsigned int n)
{
    qfloat_t out = QF_ONE;

    for (unsigned int k = 2u; k <= n; ++k)
        out = qf_mul_double(out, (double)k);
    return out;
}

static qfloat_t qf_bernoulli_even_term(size_t index)
{
    qfloat_t coeff;

    coeff = qf_div(qf_from_double(QFI_BERNOULLI_EVEN_TERMS[index].num),
                   qf_from_double(QFI_BERNOULLI_EVEN_TERMS[index].den));
    return QFI_BERNOULLI_EVEN_TERMS[index].sign < 0 ? qf_neg(coeff) : coeff;
}

static qfloat_t qf_polygamma_asymp(unsigned int order, qfloat_t x)
{
    qfloat_t inv = qf_div(QF_ONE, x);
    qfloat_t inv2 = qf_sqr(inv);
    qfloat_t sum = qf_mul(qf_pow_int(inv, (int)order), qf_factorial_uint(order - 1u));
    qfloat_t power = qf_pow_int(inv, (int)order + 1);
    qfloat_t order_fact = qf_factorial_uint(order);

    sum = qf_add(sum, qf_mul(qf_mul(power, QF_HALF), order_fact));
    power = qf_mul(power, inv);

    for (size_t k = 0u; k < QFI_BERNOULLI_EVEN_TERM_COUNT; ++k) {
        unsigned int two_k = (unsigned int)(2u * (k + 1u));
        qfloat_t coeff = qf_bernoulli_even_term(k);

        for (unsigned int j = 1u; j < order; ++j)
            coeff = qf_mul_double(coeff, (double)(two_k + j));
        sum = qf_add(sum, qf_mul(power, coeff));
        power = qf_mul(power, inv2);
    }

    return (order % 2u) == 0u ? qf_neg(sum) : sum;
}

qfloat_t qf_polygamma(unsigned int order, qfloat_t x)
{
    qfloat_t y;
    qfloat_t accum;
    qfloat_t fact;
    int recurrence_sign;

    if (order == 0u)
        return qf_digamma(x);
    if (qf_isposinf(x))
        return QF_ZERO;
    if (order == 1u)
        return qf_trigamma(x);
    if (order == 2u)
        return qf_tetragamma(x);
    if (qf_isnan(x) || qf_isinf(x) || (qf_le(x, QF_ZERO) && qf_is_integer(x)))
        return QF_NAN;

    y = x;
    accum = QF_ZERO;
    fact = qf_factorial_uint(order);
    recurrence_sign = (order % 2u) == 0u ? 1 : -1;

    while (qf_lt(y, qf_from_double(20.0))) {
        qfloat_t term = qf_mul(fact, qf_div(QF_ONE, qf_pow_int(y, (int)order + 1)));

        accum = recurrence_sign > 0 ? qf_sub(accum, term) : qf_add(accum, term);
        y = qf_add(y, QF_ONE);
    }

    return qf_add(qf_polygamma_asymp(order, y), accum);
}

/* Exact small orders avoid logarithmic round trips; near-integers retain their full fractional component. */
static bool qf_zeta_power_order(qfloat_t s, int *power)
{
    if (s.lo != 0 || !isfinite(s.hi) || fabs(s.hi) > 128 || trunc(s.hi) != s.hi)
        return false;
    *power = -(int)s.hi;
    return true;
}

static void qf_zeta_euler_maclaurin(qfloat_t s, qfloat_t *value_out, qfloat_t *derivative_out)
{
    const unsigned int endpoint = 64u;
    qfloat_t endpoint_value = qf_from_double((double)endpoint);
    int negative_order = 0;
    bool integer_order = qf_zeta_power_order(s, &negative_order);
    qfloat_t sum = QF_ZERO;
    qfloat_t derivative = QF_ZERO;
    qfloat_t log_endpoint = !integer_order || derivative_out ? qf_log(endpoint_value) : QF_ZERO;
    qfloat_t factorial = QF_ONE;
    qfloat_t rising = QF_ONE;
    qfloat_t rising_derivative = QF_ZERO;
    qfloat_t power = QF_ONE;
    qfloat_t power_step = qf_div(QF_ONE, qf_mul(qf_from_double((double)endpoint), qf_from_double((double)endpoint)));

    for (unsigned int n = 1u; n < endpoint; ++n) {
        qfloat_t base = qf_from_double((double)n);
        qfloat_t log_n = !integer_order || derivative_out ? qf_log(base) : QF_ZERO;
        qfloat_t term = integer_order ? qf_pow_int(base, negative_order) : qf_exp(qf_neg(qf_mul(s, log_n)));

        sum = qf_add(sum, term);
        if (derivative_out)
            derivative = qf_sub(derivative, qf_mul(log_n, term));
    }

    {
        qfloat_t s_minus_one = qf_sub(s, QF_ONE);
        qfloat_t endpoint_power = integer_order ? qf_pow_int(endpoint_value, negative_order + 1) :
                                                  qf_exp(qf_mul(qf_sub(QF_ONE, s), log_endpoint));
        qfloat_t tail = qf_div(endpoint_power, s_minus_one);
        qfloat_t half_power = qf_mul(QF_HALF, integer_order ? qf_pow_int(endpoint_value, negative_order) :
                                                             qf_exp(qf_neg(qf_mul(s, log_endpoint))));

        sum = qf_add(sum, tail);
        if (derivative_out) {
            qfloat_t tail_derivative = qf_mul(
                endpoint_power,
                qf_sub(qf_neg(qf_div(log_endpoint, s_minus_one)), qf_div(QF_ONE, qf_sqr(s_minus_one))));

            derivative = qf_add(derivative, tail_derivative);
        }
        sum = qf_add(sum, half_power);
        if (derivative_out)
            derivative = qf_sub(derivative, qf_mul(log_endpoint, half_power));
    }

    for (size_t k = 0u; k < QFI_BERNOULLI_EVEN_TERM_COUNT; ++k) {
        unsigned int rising_count = (unsigned int)(2u * (k + 1u) - 1u);
        qfloat_t bernoulli = qf_bernoulli_even_term(k);
        qfloat_t coefficient;

        factorial = qf_mul_double(factorial, (double)(2u * k + 1u));
        factorial = qf_mul_double(factorial, (double)(2u * k + 2u));
        /* Extend the previous rising factorial by two factors, without division. */
        for (unsigned int j = k == 0u ? 0u : rising_count - 2u; j < rising_count; ++j) {
            qfloat_t factor = qf_add(s, qf_from_double((double)j));

            if (derivative_out)
                rising_derivative = qf_add(qf_mul(rising_derivative, factor), rising);
            rising = qf_mul(rising, factor);
        }
        if (k == 0u)
            power = integer_order ? qf_pow_int(endpoint_value, negative_order - 1) :
                qf_exp(qf_mul(qf_neg(qf_add(s, qf_from_double((double)rising_count))), log_endpoint));
        else
            power = qf_mul(power, power_step);
        coefficient = qf_div(bernoulli, factorial);
        sum = qf_add(sum, qf_mul(coefficient, qf_mul(rising, power)));
        if (derivative_out)
            derivative = qf_add(
                derivative,
                qf_mul(coefficient, qf_mul(qf_sub(rising_derivative, qf_mul(rising, log_endpoint)), power)));
    }

    if (value_out)
        *value_out = sum;
    if (derivative_out)
        *derivative_out = derivative;
}

static bool qf_zeta_is_negative_even_integer(qfloat_t s)
{
    qfloat_t half;

    if (!qf_lt(s, QF_ZERO) || !qf_is_integer(s))
        return false;
    half = qf_mul(s, QF_HALF);
    return qf_is_integer(half);
}

static void qf_zetah_euler_maclaurin(qfloat_t s, qfloat_t a, qfloat_t *value_out,
                                     qfloat_t *derivative_out)
{
    const unsigned int term_count = 64u;
    int negative_order = 0;
    bool integer_order = qf_zeta_power_order(s, &negative_order);
    qfloat_t sum = QF_ZERO;
    qfloat_t derivative = QF_ZERO;
    qfloat_t endpoint = qf_add(a, qf_from_double((double)term_count));
    qfloat_t log_endpoint = !integer_order || derivative_out ? qf_log(endpoint) : QF_ZERO;
    qfloat_t factorial = QF_ONE;
    qfloat_t rising = QF_ONE;
    qfloat_t rising_derivative = QF_ZERO;
    qfloat_t power = QF_ONE;
    qfloat_t power_step = qf_div(QF_ONE, qf_sqr(endpoint));

    for (unsigned int n = 0u; n < term_count; ++n) {
        qfloat_t base = qf_add(a, qf_from_double((double)n));
        qfloat_t log_base = !integer_order || derivative_out ? qf_log(base) : QF_ZERO;
        qfloat_t term = integer_order ? qf_pow_int(base, negative_order) : qf_exp(qf_neg(qf_mul(s, log_base)));

        sum = qf_add(sum, term);
        if (derivative_out)
            derivative = qf_sub(derivative, qf_mul(log_base, term));
    }

    {
        qfloat_t s_minus_one = qf_sub(s, QF_ONE);
        qfloat_t endpoint_power = integer_order ? qf_pow_int(endpoint, negative_order + 1) :
                                                  qf_exp(qf_mul(qf_sub(QF_ONE, s), log_endpoint));
        qfloat_t half_power = qf_mul(QF_HALF, integer_order ? qf_pow_int(endpoint, negative_order) :
                                                             qf_exp(qf_neg(qf_mul(s, log_endpoint))));

        sum = qf_add(sum, qf_div(endpoint_power, s_minus_one));
        if (derivative_out) {
            qfloat_t tail_derivative = qf_mul(
                endpoint_power,
                qf_sub(qf_neg(qf_div(log_endpoint, s_minus_one)),
                       qf_div(QF_ONE, qf_sqr(s_minus_one))));

            derivative = qf_add(derivative, tail_derivative);
        }
        sum = qf_add(sum, half_power);
        if (derivative_out)
            derivative = qf_sub(derivative, qf_mul(log_endpoint, half_power));
    }

    for (size_t k = 0u; k < QFI_BERNOULLI_EVEN_TERM_COUNT; ++k) {
        unsigned int rising_count = (unsigned int)(2u * (k + 1u) - 1u);
        qfloat_t bernoulli = qf_bernoulli_even_term(k);

        factorial = qf_mul_double(factorial, (double)(2u * k + 1u));
        factorial = qf_mul_double(factorial, (double)(2u * k + 2u));
        /* Extend the previous rising factorial by two factors, without division. */
        for (unsigned int j = k == 0u ? 0u : rising_count - 2u; j < rising_count; ++j) {
            qfloat_t factor = qf_add(s, qf_from_double((double)j));

            if (derivative_out)
                rising_derivative = qf_add(qf_mul(rising_derivative, factor), rising);
            rising = qf_mul(rising, factor);
        }
        if (k == 0u)
            power = integer_order ? qf_pow_int(endpoint, negative_order - 1) :
                qf_exp(qf_mul(qf_neg(qf_add(s, qf_from_double((double)rising_count))), log_endpoint));
        else
            power = qf_mul(power, power_step);
        sum = qf_add(sum, qf_mul(qf_div(bernoulli, factorial), qf_mul(rising, power)));
        if (derivative_out)
            derivative = qf_add(
                derivative,
                qf_mul(qf_div(bernoulli, factorial),
                       qf_mul(qf_sub(rising_derivative, qf_mul(rising, log_endpoint)), power)));
    }
    if (value_out)
        *value_out = sum;
    if (derivative_out)
        *derivative_out = derivative;
}

/* Evaluate the Riemann zeta function across the real analytic continuation. */
qfloat_t qf_zeta(qfloat_t s)
{
    /* Exact even arguments are also the coefficients of the accelerated Clausen series.
     * Values follow |B_2k| (2*pi)^(2k)/(2 (2k)!), rounded to two doubles. */
    static const qfloat_t even_zeta[] = {
        {1.6449340668482264, 3.040672350398476e-17},
        {1.0823232337111381, 4.748512042855365e-17},
        {1.0173430619844492, -9.758599166441531e-17},
        {1.0040773561979444, -2.0171748307737844e-17},
        {1.000994575127818, 1.0936913170647002e-16},
        {1.000246086553308, 3.556599124383171e-18},
        {1.0000612481350588, -1.0638574497072141e-16},
        {1.0000152822594086, 4.081759142430904e-17},
        {1.000003817293265, -4.059356892188128e-17},
        {1.0000009539620338, 6.109003488414959e-17},
        {1.0000002384505027, 5.127581332745354e-17},
        {1.000000059608189, -1.1495873729944047e-19},
        {1.0000000149015549, -5.056714709585073e-17},
        {1.000000003725334, -1.646062723884849e-17},
        {1.0000000009313275, -2.7177118683442012e-17},
        {1.000000000232831, 9.562457107023127e-17},
        {1.0000000000582077, 5.996555960166587e-17},
        {1.000000000014552, 6.662675132429289e-18},
        {1.000000000003638, 7.40286938238577e-19},
        {1.0000000000009095, 8.225346069033828e-20},
        {1.0000000000002274, 9.139233192043922e-21},
        {1.0000000000000568, 1.0154678412230818e-21},
        {1.0000000000000142, 1.1282960305241183e-22},
        {1.0000000000000036, 1.2536612743942848e-23},
        {1.0000000000000009, 1.3929563579707038e-24},
        {1.0000000000000002, 1.5477289031520569e-25}
    };
    qfloat_t value;

    if (qf_isnan(s) || qf_isneginf(s))
        return QF_NAN;
    if (qf_isposinf(s))
        return QF_ONE;
    if (qf_eq(s, QF_ONE))
        return QF_INF;
    if (qf_eq(s, QF_ZERO))
        return qf_neg(QF_HALF);
    if (qf_ge(s, qf_from_double(128.0)))
        return QF_ONE;
    if (qf_ge(s, QF_TWO) && qf_is_integer(s)) {
        unsigned int order = (unsigned int)qf_to_double(s);

        if (order <= 52u && (order & 1u) == 0u)
            return even_zeta[order / 2u - 1u];
        if (order >= 54u) {
            qfloat_t sum = QF_ONE;

            for (unsigned int k = 2u; k <= 4u; ++k)
                sum = qf_add(sum, qf_pow_int(qf_from_double((double)k), -(int)order));
            return sum;
        }
    }
    if (qf_zeta_is_negative_even_integer(s))
        return QF_ZERO;
    if (qf_lt(s, QF_ZERO)) {
        qfloat_t one_minus_s = qf_sub(QF_ONE, s);
        qfloat_t two_power = qf_exp(qf_mul(s, qf_log(QF_TWO)));
        qfloat_t pi_power = qf_exp(qf_mul(qf_sub(s, QF_ONE), qf_log(QF_PI)));
        qfloat_t sine = qf_sin(qf_mul(qf_mul(QF_HALF, QF_PI), s));

        return qf_mul(qf_mul(qf_mul(qf_mul(two_power, pi_power), sine), qf_gamma(one_minus_s)),
                      qf_zeta(one_minus_s));
    }

    qf_zeta_euler_maclaurin(s, &value, NULL);
    return value;
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_zetainv(qfloat_t y)
{
    if (!qf_gt(y, QF_ONE)) return QF_NAN;
    NUM_SCOPE(scope);
    number_t value = num_zetainv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* A height-indexed zeta preimage is non-real and cannot fit the real-only result type. */
qfloat_t qf_zetainvn(qfloat_t y, qfloat_t n)
{
    (void)y;
    (void)n;
    return QF_NAN;
}

/* Evaluate the Hurwitz zeta function on its real principal domain. */
qfloat_t qf_zetah(qfloat_t s, qfloat_t a)
{
    qfloat_t value;

    if (qf_isnan(s) || qf_isnan(a) || qf_le(a, QF_ZERO) || qf_isneginf(a))
        return QF_NAN;
    if (qf_eq(a, QF_ONE))
        return qf_zeta(s);
    if (qf_eq(s, QF_ONE))
        return QF_INF;
    if (qf_isposinf(a))
        return qf_gt(s, QF_ONE) ? QF_ZERO : QF_NAN;
    if (qf_isinf(s))
        return qf_isposinf(s) && qf_ge(a, QF_ONE) ? (qf_eq(a, QF_ONE) ? QF_ONE : QF_ZERO) : QF_NAN;
    qf_zetah_euler_maclaurin(s, a, &value, NULL);
    return value;
}

/* Invert the named Hurwitz argument without changing either operand. */
qfloat_t qf_invzetah_s(qfloat_t y, qfloat_t parameter)
{
    NUM_SCOPE(scope);
    number_t value = num_invzetah_s(num_as_inexact_real_prec(num_create_from_qfloat(y), 106),
                                    num_as_inexact_real_prec(num_create_from_qfloat(parameter), 106));
    return num_to_qfloat(value);
}

/* Invert the named Hurwitz argument without changing either operand. */
qfloat_t qf_invzetah_a(qfloat_t y, qfloat_t parameter)
{
    NUM_SCOPE(scope);
    number_t value = num_invzetah_a(num_as_inexact_real_prec(num_create_from_qfloat(y), 106),
                                    num_as_inexact_real_prec(num_create_from_qfloat(parameter), 106));
    return num_to_qfloat(value);
}

/* Evaluate the first Hurwitz zeta derivative with respect to its exponent. */
qfloat_t qf_zatahp(qfloat_t s, qfloat_t a)
{
    qfloat_t derivative;

    if (qf_isnan(s) || qf_isnan(a) || qf_le(a, QF_ZERO) || qf_isneginf(a))
        return QF_NAN;
    if (qf_eq(a, QF_ONE))
        return qf_zetap(s);
    if (qf_eq(s, QF_ONE))
        return qf_neg(QF_INF);
    if (qf_isposinf(a))
        return qf_gt(s, QF_ONE) ? QF_ZERO : QF_NAN;
    if (qf_isinf(s))
        return qf_isposinf(s) && qf_ge(a, QF_ONE) ? QF_ZERO : QF_NAN;
    qf_zetah_euler_maclaurin(s, a, NULL, &derivative);
    return derivative;
}

/* Evaluate the first derivative of the Riemann zeta function. */
qfloat_t qf_zetap(qfloat_t s)
{
    qfloat_t derivative;

    if (qf_isnan(s) || qf_isinf(s))
        return qf_isposinf(s) ? QF_ZERO : QF_NAN;
    if (qf_eq(s, QF_ONE))
        return qf_neg(QF_INF);
    if (qf_eq(s, QF_ZERO))
        return qf_mul(qf_neg(QF_HALF), qf_log(qf_mul(QF_TWO, QF_PI)));
    if (qf_zeta_is_negative_even_integer(s)) {
        unsigned int n = (unsigned int)(-(long)qf_to_double(s) / 2L);
        qfloat_t factorial = qf_factorial_uint(2u * n);
        qfloat_t denominator = qf_mul(QF_TWO, qf_pow_int(qf_mul(QF_TWO, QF_PI), (int)(2u * n)));
        qfloat_t result = qf_div(qf_mul(factorial, qf_zeta(qf_from_double((double)(2u * n + 1u)))), denominator);

        return (n & 1u) != 0u ? qf_neg(result) : result;
    }
    if (qf_lt(s, QF_ZERO)) {
        qfloat_t one_minus_s = qf_sub(QF_ONE, s);
        qfloat_t reflected = qf_zeta(one_minus_s);
        qfloat_t logarithmic_derivative = qf_add(qf_log(QF_TWO), qf_log(QF_PI));
        qfloat_t cotangent = qf_cot(qf_mul(qf_mul(QF_HALF, QF_PI), s));

        logarithmic_derivative = qf_add(logarithmic_derivative, qf_mul(qf_mul(QF_HALF, QF_PI), cotangent));
        logarithmic_derivative = qf_sub(logarithmic_derivative, qf_digamma(one_minus_s));
        logarithmic_derivative = qf_sub(logarithmic_derivative, qf_div(qf_zetap(one_minus_s), reflected));
        return qf_mul(qf_zeta(s), logarithmic_derivative);
    }

    qf_zeta_euler_maclaurin(s, NULL, &derivative);
    return derivative;
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_zetapinv(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_zetapinv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* Evaluate ζ'(1) - ζ'(1, a) after cancelling the shared pole analytically. */
qfloat_t qfi_zetap_difference_at_one(qfloat_t a)
{
    const unsigned int endpoint = 64u;
    const qfloat_t left_endpoint = qf_from_double((double)endpoint);
    qfloat_t right_endpoint;
    qfloat_t left_log;
    qfloat_t right_log;
    qfloat_t difference = QF_ZERO;
    qfloat_t harmonic = QF_ZERO;

    if (qf_isnan(a) || qf_le(a, QF_ZERO) || qf_isinf(a))
        return QF_NAN;

    right_endpoint = qf_add(a, left_endpoint);
    left_log = qf_log(left_endpoint);
    right_log = qf_log(right_endpoint);

    for (unsigned int n = 1u; n < endpoint; ++n) {
        qfloat_t base = qf_from_double((double)n);

        difference = qf_sub(difference, qf_div(qf_log(base), base));
    }
    for (unsigned int n = 0u; n < endpoint; ++n) {
        qfloat_t base = qf_add(a, qf_from_double((double)n));

        difference = qf_add(difference, qf_div(qf_log(base), base));
    }

    difference = qf_add(difference,
                        qf_mul(QF_HALF, qf_sub(qf_sqr(left_log), qf_sqr(right_log))));
    difference = qf_add(
        difference,
        qf_mul(QF_HALF,
               qf_sub(qf_div(right_log, right_endpoint), qf_div(left_log, left_endpoint))));

    for (size_t k = 0u; k < QFI_BERNOULLI_EVEN_TERM_COUNT; ++k) {
        const unsigned int order = (unsigned int)(2u * (k + 1u));
        const unsigned int derivative_order = order - 1u;
        qfloat_t coefficient = qf_div(qf_bernoulli_even_term(k), qf_from_double((double)order));
        qfloat_t left_power;
        qfloat_t right_power;
        qfloat_t left_correction;
        qfloat_t right_correction;

        for (unsigned int j = k == 0u ? 1u : order - 2u; j <= derivative_order; ++j)
            harmonic = qf_add(harmonic, qf_div(QF_ONE, qf_from_double((double)j)));

        left_power = qf_exp(qf_mul_double(qf_neg(left_log), (double)order));
        right_power = qf_exp(qf_mul_double(qf_neg(right_log), (double)order));
        left_correction = qf_mul(qf_sub(harmonic, left_log), left_power);
        right_correction = qf_mul(qf_sub(harmonic, right_log), right_power);
        difference = qf_add(difference, qf_mul(coefficient, qf_sub(left_correction, right_correction)));
    }

    return difference;
}

/* gammainv */

static const qfloat_t QF_GAMMA_MIN_VAL = {0.885603194410888700278815900582588, 0.0};

/* Invert gamma consistently on its increasing positive branch. */
qfloat_t qf_gammainv(qfloat_t y)
{
    qfloat_t logy = qf_log(y);

    /* Non-positive targets are outside the selected positive-argument inverse. */
    if (y.hi <= 0.0)
        return QF_NAN;

    /* Below this minimum there is no positive-argument root; negative lobes are not searched. */
    if (qf_lt(y, QF_GAMMA_MIN_VAL))
        return QF_NAN;

    qfloat_t x;

    if (qf_eq(y, QF_ONE))
        return QF_TWO;
    if (qf_lt(y, QF_ONE)) {
        x = QF_ONE_AND_HALF;
    } else {
        /* For larger y, invert the leading Stirling shape
           x (log x - 1) ~= log(y), which gives
           x ~= log(y) / W(log(y)/e). This is much closer than log(y)
           on the increasing branch. */
        if (logy.hi > 1.0) {
            qfloat_t w = qf_lambert_W0(qf_div(logy, QF_E));
            x = qf_div(logy, w);
        } else {
            /* Small y > 1 stays close to the minimum; keep a simple
               monotone starting point above the minimiser. */
            double yd = y.hi;
            double x0 = log(yd);
            if (x0 < 1.5)
                x0 = 1.5;
            x = qf_from_double(x0);
        }
    }

    if (y.hi > 100.0) {
        /* For larger y on the increasing branch, gamma-space Newton is
           cheaper because qf_gamma() is much faster than qf_lgamma(). */
        for (int i = 0; i < QF_GAMMAINV_GAMMA_NEWTON_STEPS; i++) {
            qfloat_t gx = qf_gamma(x);
            qfloat_t psi = qf_digamma(x);
            qfloat_t f = qf_sub(gx, y);
            qfloat_t den = qf_mul(gx, psi);
            qfloat_t step = qf_div(f, den);
            x = qf_sub(x, step);

            if (qf_abs(step).hi < 1e-31)
                break;
        }
    } else {
        /* Smaller y is more robust in log-space. */
        for (int i = 0; i < QF_GAMMAINV_LOG_NEWTON_STEPS; i++) {
            qfloat_t lg = qf_lgamma(x);
            qfloat_t psi = qf_digamma(x);
            qfloat_t f = qf_sub(lg, logy);
            qfloat_t step = qf_div(f, psi);
            x = qf_sub(x, step);

            if (qf_abs(step).hi < 1e-33)
                break;
        }
    }

    return x;
}

/* Evaluate the decreasing positive gamma inverse through the native scalar solver. */
qfloat_t qf_gammainv_m1(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_gammainv_m1(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* Lambert W: solve W * exp(W) = x.  W0: principal branch, Wm1: lower branch */

/* Newton iteration (stable everywhere) */

static qfloat_t qf_lambert_newton(qfloat_t x, qfloat_t w0)
{
    qfloat_t one = QF_ONE;

    for (int i = 0; i < QF_LAMBERT_NEWTON_MAX_STEPS; ++i) {
        qfloat_t ew = qf_exp(w0);
        qfloat_t wew = qf_mul(w0, ew); /* w e^w */
        qfloat_t f = qf_sub(wew, x);   /* f(w)  */

        qfloat_t denom = qf_mul(ew, qf_add(w0, one)); /* e^w (w+1) */

        qfloat_t step = qf_div(f, denom);
        w0 = qf_sub(w0, step);

        if (qf_abs(step).hi < 1e-33)
            break;
    }
    return w0;
}

/* Halley iteration (fast but unstable near x≈1) */

static qfloat_t qf_lambert_halley(qfloat_t x, qfloat_t w0)
{
    qfloat_t one = QF_ONE;
    qfloat_t two = QF_TWO;

    for (int i = 0; i < QF_LAMBERT_HALLEY_MAX_STEPS; ++i) {
        qfloat_t ew = qf_exp(w0);
        qfloat_t wew = qf_mul(w0, ew);
        qfloat_t f = qf_sub(wew, x);

        qfloat_t wp1 = qf_add(w0, one);
        qfloat_t denom1 = qf_mul(ew, wp1); /* f' = e^w (w+1) */

        qfloat_t wplus2 = qf_add(w0, two);
        qfloat_t f2 = qf_mul(ew, wplus2); /* f'' = e^w (w+2) */

        qfloat_t t = qf_div(f, denom1);
        qfloat_t corr2 = qf_mul(QF_HALF, qf_mul(t, f2));

        qfloat_t denom = qf_sub(denom1, corr2);

        qfloat_t step = qf_div(f, denom);
        w0 = qf_sub(w0, step);

        if (qf_abs(step).hi < 1e-33)
            break;
    }

    return w0;
}

/* Principal branch W0(x) */

qfloat_t qf_lambert_W0(qfloat_t x)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t one = QF_ONE;
    qfloat_t e = QF_E;
    qfloat_t minus_one = QF_NEG_ONE;
    qfloat_t minus_one_over_e = qf_div(minus_one, e);

    /* Domain check */
    if (qf_lt(x, minus_one_over_e))
        return QF_NAN;

    /* Special case x = 0 */
    if (x.hi == 0.0)
        return zero;

    /* Special-case x ≈ -1/e using absolute tolerance */
    qfloat_t diff = qf_abs(qf_sub(x, minus_one_over_e));
    if (diff.hi < 1e-30) /* absolute tolerance */
        return minus_one;

    /* ---------- FIX #1: avoid Halley near x ≈ 1 ---------- */
    if (qf_lt(qf_abs(x), qf_from_double(3.0))) {
        qfloat_t w0 = x; /* safe initial guess */
        return qf_lambert_newton(x, w0);
    }

    /* ---------- Initial guess for general x ---------- */
    qfloat_t w0;

    /* Region A: near -1/e */
    if (qf_le(x, qf_from_double(-0.2))) {
        qfloat_t ex = qf_mul(e, x);
        qfloat_t t = qf_add(one, ex);
        qfloat_t two = QF_TWO;
        t = qf_mul(two, t);
        qfloat_t s = qf_sqrt(t);
        w0 = qf_add(minus_one, s);
    }
    /* Region B: small |x| */
    else if (qf_lt(qf_abs(x), qf_from_double(0.3))) {
        qfloat_t x2 = qf_sqr(x);
        qfloat_t x3 = qf_mul(x2, x);
        w0 = qf_sub(x, x2);
        w0 = qf_add(w0, qf_mul(qf_from_double(1.5), x3));
    }
    /* Region C: large x */
    else {
        qfloat_t L1 = qf_log(x);
        qfloat_t L2 = qf_log(L1);
        qfloat_t L2_over_L1 = qf_div(L2, L1);
        w0 = qf_sub(L1, L2);
        w0 = qf_add(w0, L2_over_L1);
    }

    return qf_lambert_halley(x, w0);
}

/* Lower branch W_{-1}(x) */

qfloat_t qf_lambert_Wm1(qfloat_t x)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t one = QF_ONE;
    qfloat_t e = QF_E;
    qfloat_t minus_one = QF_NEG_ONE;
    qfloat_t minus_one_over_e = qf_div(minus_one, e);

    /* Domain: -1/e <= x < 0 */
    if (qf_lt(x, minus_one_over_e) || qf_ge(x, zero))
        return QF_NAN;

    /* Special-case x ≈ -1/e */
    qfloat_t diff = qf_abs(qf_sub(x, minus_one_over_e));
    if (diff.hi < 1e-30) /* absolute tolerance */
        return minus_one;

    qfloat_t w0;

    /* Region A: near -1/e */
    if (qf_le(x, qf_from_double(-0.2))) {
        qfloat_t ex = qf_mul(e, x);
        qfloat_t t = qf_add(one, ex);
        qfloat_t two = QF_TWO;
        t = qf_mul(two, t);
        qfloat_t s = qf_sqrt(t);
        w0 = qf_sub(minus_one, s);
    }
    /* Region B: near 0− */
    else {
        qfloat_t nx = qf_neg(x);
        qfloat_t L1 = qf_log(nx);
        qfloat_t minus_L1 = qf_neg(L1);
        qfloat_t L2 = qf_log(minus_L1);
        qfloat_t L2_over_L1 = qf_div(L2, L1);
        qfloat_t L1sq = qf_sqr(L1);
        qfloat_t numer = qf_mul(L2, qf_add(qf_neg(QF_TWO), L2));
        qfloat_t corr = qf_div(numer, qf_mul(QF_TWO, L1sq));
        w0 = qf_sub(L1, L2);
        w0 = qf_add(w0, L2_over_L1);
        w0 = qf_add(w0, corr);
    }

    return qf_lambert_halley(x, w0);
}

/* Beta function B(a,b) = Γ(a)Γ(b) / Γ(a+b) */

qfloat_t qf_beta(qfloat_t a, qfloat_t b)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t a_plus_b;

    /* Domain: a>0, b>0 */
    if (qf_le(a, zero) || qf_le(b, zero))
        return QF_NAN;

    a_plus_b = qf_add(a, b);

    /* Moderate positive arguments are cheaper and safe via
       Γ(a)Γ(b)/Γ(a+b) directly. */
    if (a.hi < 20.0 && b.hi < 20.0 && a_plus_b.hi < 20.0) {
        qfloat_t ga = qf_gamma(a);
        qfloat_t gb = qf_gamma(b);
        qfloat_t gab = qf_gamma(a_plus_b);
        return qf_div(qf_mul(ga, gb), gab);
    }

    /* log B(a,b) = lgamma(a) + lgamma(b) - lgamma(a+b) */
    qfloat_t lg_a = qf_lgamma(a);
    qfloat_t lg_b = qf_lgamma(b);
    qfloat_t lg_ab = qf_lgamma(a_plus_b);

    qfloat_t logB = qf_add(lg_a, lg_b);
    logB = qf_sub(logB, lg_ab);

    return qf_exp(logB);
}

/* log-Beta function: log B(a,b) */

qfloat_t qf_logbeta(qfloat_t a, qfloat_t b)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t a_plus_b;

    /* Domain: a>0, b>0 */
    if (qf_le(a, zero) || qf_le(b, zero))
        return QF_NAN;

    a_plus_b = qf_add(a, b);

    qfloat_t lg_a = qf_lgamma(a);
    qfloat_t lg_b = qf_lgamma(b);
    qfloat_t lg_ab = qf_lgamma(a_plus_b);

    qfloat_t logB = qf_add(lg_a, lg_b);
    logB = qf_sub(logB, lg_ab);

    return logB;
}

/* Generalized binomial coefficient C(a,b) = Γ(a+1) / (Γ(b+1) Γ(a-b+1)) */

qfloat_t qf_binomial(qfloat_t a, qfloat_t b)
{
    if (!qf_isnan(a) && !qf_isinf(a) && !qf_isnan(b) && !qf_isinf(b) && qf_eq(b, qf_floor(b))) {
        if (qf_lt(b, QF_ZERO))
            return QF_ZERO;
        if (qf_le(b, qf_from_double(4096.0))) {
            unsigned count = (unsigned)qf_to_double(b);
            qfloat_t result = QF_ONE;
            for (unsigned j = 0; j < count; ++j) {
                result = qf_div(qf_mul(result, qf_sub(a, qf_from_double(j))), qf_from_double(j + 1u));
                if (qf_eq(result, QF_ZERO))
                    break;
            }
            return result;
        }
    }
    qfloat_t one = QF_ONE;

    /* Compute log C(a,b) = lgamma(a+1) - lgamma(b+1) - lgamma(a-b+1) */
    qfloat_t a1 = qf_add(a, one);
    qfloat_t b1 = qf_add(b, one);
    qfloat_t amb1 = qf_add(qf_sub(a, b), one);

    qfloat_t lg_a1 = qf_lgamma(a1);
    qfloat_t lg_b1 = qf_lgamma(b1);
    qfloat_t lg_amb1 = qf_lgamma(amb1);

    qfloat_t logC = qf_sub(lg_a1, lg_b1);
    logC = qf_sub(logC, lg_amb1);

    qfloat_t result = qf_exp(logC);
    /* lgamma stores log(abs(gamma)); restore the three reflection signs explicitly. */
    bool negative = qf_lt(a1, QF_ZERO) && qf_lt(qf_sin(qf_mul(QF_PI, a1)), QF_ZERO);
    negative ^= qf_lt(b1, QF_ZERO) && qf_lt(qf_sin(qf_mul(QF_PI, b1)), QF_ZERO);
    negative ^= qf_lt(amb1, QF_ZERO) && qf_lt(qf_sin(qf_mul(QF_PI, amb1)), QF_ZERO);
    return negative ? qf_neg(result) : result;
}

/* Beta PDF: f(x; a,b) = x^(a-1) (1-x)^(b-1) / B(a,b) */

qfloat_t qf_beta_pdf(qfloat_t x, qfloat_t a, qfloat_t b)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t one = QF_ONE;

    /* Domain: 0 < x < 1, a>0, b>0 */
    if (qf_le(x, zero) || qf_ge(x, one))
        return zero;
    if (qf_le(a, zero) || qf_le(b, zero))
        return QF_NAN;

    qfloat_t log_x = qf_log(x);
    qfloat_t log_1mx = qf_log(qf_sub(one, x));

    qfloat_t a1 = qf_sub(a, one);
    qfloat_t b1 = qf_sub(b, one);

    qfloat_t term1 = qf_mul(a1, log_x);
    qfloat_t term2 = qf_mul(b1, log_1mx);

    qfloat_t logB = qf_logbeta(a, b);

    qfloat_t logpdf = qf_sub(qf_add(term1, term2), logB);

    return qf_exp(logpdf);
}

/* log Beta PDF: log f(x; a,b) = (a-1)log x + (b-1)log(1-x) - log B(a,b) */

qfloat_t qf_logbeta_pdf(qfloat_t x, qfloat_t a, qfloat_t b)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t one = QF_ONE;

    /* Domain: 0 < x < 1, a>0, b>0 */
    if (qf_le(x, zero) || qf_ge(x, one))
        return QF_NAN;
    if (qf_le(a, zero) || qf_le(b, zero))
        return QF_NAN;

    qfloat_t log_x = qf_log(x);
    qfloat_t log_1mx = qf_log(qf_sub(one, x));

    qfloat_t a1 = qf_sub(a, one);
    qfloat_t b1 = qf_sub(b, one);

    qfloat_t term1 = qf_mul(a1, log_x);
    qfloat_t term2 = qf_mul(b1, log_1mx);

    qfloat_t logB = qf_logbeta(a, b);

    return qf_sub(qf_add(term1, term2), logB);
}

/* Standard normal PDF: φ(x) = exp(-x^2/2) / sqrt(2π) */

qfloat_t qf_normal_pdf(qfloat_t x)
{
    if (qf_isnan(x))
        return QF_NAN;
    if (qf_isinf(x))
        return QF_ZERO;
    qfloat_t half = QF_HALF;
    qfloat_t inv_sqrt_2pi;

    /* Compute -x^2 / 2 */
    qfloat_t x2 = qf_sqr(x);
    qfloat_t expo = qf_mul(qf_neg(x2), half);

    /* exp(-x^2/2) */
    qfloat_t e = qf_exp(expo);

    /* Keep the normal paths internally consistent with erf/cdf:
       1/sqrt(2pi) = (1/sqrt(2)) * (1/sqrt(pi)). */
    inv_sqrt_2pi = qf_mul(QF_SQRT_HALF, QF_SQRT1ONPI);
    return qf_mul(inv_sqrt_2pi, e);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_normal_pdfinv(qfloat_t y)
{
    if (qf_eq(y, qf_normal_pdf(QF_ZERO))) return QF_ZERO;
    NUM_SCOPE(scope);
    number_t value = num_normal_pdfinv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* Standard normal log-PDF: log φ(x) = -0.5 * log(2π) - 0.5 * x^2 */

qfloat_t qf_normal_logpdf(qfloat_t x)
{
    if (qf_isnan(x))
        return QF_NAN;
    if (qf_isinf(x))
        return QF_NINF;
    qfloat_t half = QF_HALF;

    qfloat_t x2 = qf_sqr(x);
    qfloat_t term1 = QF_LOG_SQRT_2PI;  /* 0.5 * log(2π) */
    qfloat_t term2 = qf_mul(half, x2); /* 0.5 * x^2 */

    return qf_neg(qf_add(term1, term2));
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_normal_logpdfinv(qfloat_t y)
{
    if (qf_eq(y, qf_normal_logpdf(QF_ZERO))) return QF_ZERO;
    NUM_SCOPE(scope);
    number_t value = num_normal_logpdfinv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* ProductLog(x) = LambertW_0(x) */

qfloat_t qf_productlog(qfloat_t x)
{
    /* principal branch */
    return qf_lambert_W0(x);
}

/* Incomplete gamma: lower γ(s,x), upper Γ(s,x), and P/Q */

static qfloat_t qf_gammainc_series_P(qfloat_t s, qfloat_t x)
{
    /* DLMF 8.7.3: P(s,x) = exp(-x)*x^s * sum x^n/Gamma(s+n+1).
     * With Gamma(s) in the prefactor, term_0=1/s and term_n/term_(n-1)=x/(s+n). */
    qfloat_t one = QF_ONE;
    qfloat_t zero = QF_ZERO;

    if (qf_le(x, zero))
        return zero;

    qfloat_t lgamma_s = qf_lgamma(s);
    qfloat_t log_x = qf_log(x);

    qfloat_t log_pref = qf_sub(qf_mul(s, log_x), x); /* s*log(x) - x */
    log_pref = qf_sub(log_pref, lgamma_s);           /* s*log(x) - x - log Γ(s) */

    qfloat_t pref = qf_exp(log_pref); /* e^{-x} x^s / Γ(s) */

    qfloat_t sum = qf_div(one, s); /* n=0: x^0 / ((s+0) 0!) = 1/s */
    qfloat_t term = sum;

    qfloat_t tol = qf_from_double(1e-34);

    for (int n = 1; n < QF_GAMMAINC_MAX_TERMS; ++n) {
        qfloat_t n_q = qf_from_double((double)n);

        /* The rising denominator already contains the required coefficient; there is no extra n factor. */
        qfloat_t s_plus_n = qf_add(s, n_q);
        term = qf_mul(term, x);
        term = qf_div(term, s_plus_n);
        qfloat_t next = qf_add(sum, term);
        bool unchanged = next.hi == sum.hi && next.lo == sum.lo;
        sum = next;

        qfloat_t at = qf_abs(term);
        if (unchanged || qf_le(at, tol))
            break;
    }

    return qf_mul(pref, sum);
}

/* Q(s,x) via continued fraction when x >= s+1
   Based on standard Lentz algorithm for incomplete gamma.
*/
static qfloat_t qf_gammainc_cf_Q(qfloat_t s, qfloat_t x)
{
    qfloat_t one = QF_ONE;
    qfloat_t zero = QF_ZERO;

    qfloat_t lgamma_s = qf_lgamma(s);
    qfloat_t log_x = qf_log(x);

    qfloat_t log_pref = qf_sub(qf_mul(s, log_x), x); /* s*log(x) - x */
    log_pref = qf_sub(log_pref, lgamma_s);           /* s*log(x) - x - log Γ(s) */

    qfloat_t pref = qf_exp(log_pref); /* e^{-x} x^s / Γ(s) */

    qfloat_t tiny = qf_from_double(1e-300);
    /* Modified Lentz evaluation of the contracted upper-gamma fraction: b_0=x+1-s,
     * a_n=n*(s-n), b_n=b_0+2n. The initial factor is 1/b_0, not a large tiny-denominator multiple. */
    qfloat_t b = qf_sub(qf_add(x, one), s);
    qfloat_t C = qf_div(one, tiny);
    qfloat_t D = qf_div(one, b);
    qfloat_t f = D;

    qfloat_t a, delta;

    for (int n = 1; n < QF_GAMMAINC_MAX_TERMS; ++n) {
        qfloat_t n_q = qf_from_double((double)n);

        /* a_n = n * (s - n) */
        qfloat_t s_minus_n = qf_sub(s, n_q);
        a = qf_mul(n_q, s_minus_n);

        b = qf_add(b, QF_TWO);

        /* D = b + a * D */
        D = qf_add(b, qf_mul(a, D));
        if (qf_eq(D, zero))
            D = tiny;
        D = qf_div(one, D);

        /* C = b + a / C */
        qfloat_t a_over_C = qf_div(a, C);
        C = qf_add(b, a_over_C);
        if (qf_eq(C, zero))
            C = tiny;

        delta = qf_mul(C, D);
        qfloat_t next = qf_mul(f, delta);
        bool unchanged = next.hi == f.hi && next.lo == f.lo;
        f = next;

        /* convergence: |delta - 1| small */
        qfloat_t one_minus_delta = qf_sub(delta, one);
        qfloat_t ad = qf_abs(one_minus_delta);
        if (unchanged || qf_le(ad, qf_from_double(1e-32)))
            break;
    }

    /* Q(s,x) = pref * f */
    return qf_mul(pref, f);
}

/* Regularized P(s,x) and Q(s,x) */

qfloat_t qf_gammainc_P(qfloat_t s, qfloat_t x)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t one = QF_ONE;

    if (qf_le(x, zero))
        return zero;

    if (qf_le(s, zero))
        return QF_NAN;

    /* s = 1: P = 1 - e^{-x} */
    if (qf_eq(s, one)) {
        return qf_sub(one, qf_exp(qf_neg(x)));
    }

    /* s = 1/2: P = erf(sqrt(x)) */
    qfloat_t half = QF_HALF;
    if (qf_eq(s, half)) {
        qfloat_t r = qf_sqrt(x);
        return qf_erf(r);
    }

    qfloat_t s_plus_one = qf_add(s, one);

    if (qf_lt(x, s_plus_one)) {
        return qf_gammainc_series_P(s, x);
    } else {
        qfloat_t Q = qf_gammainc_cf_Q(s, x);
        if (qf_isnan(Q) || qf_isinf(Q)) {
            /* CF failed: compute P via series and complement */
            qfloat_t P = qf_gammainc_series_P(s, x);
            return P;
        }
        return qf_sub(one, Q);
    }
}

qfloat_t qf_gammainc_Q(qfloat_t s, qfloat_t x)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t one = QF_ONE;

    if (qf_le(x, zero))
        return one;

    if (qf_le(s, zero))
        return QF_NAN;

    /* s = 1: Q = e^{-x} */
    if (qf_eq(s, one)) {
        return qf_exp(qf_neg(x));
    }

    /* s = 1/2: Q = erfc(sqrt(x)) */
    qfloat_t half = QF_HALF;
    if (qf_eq(s, half)) {
        qfloat_t r = qf_sqrt(x);
        return qf_erfc(r);
    }

    qfloat_t s_plus_one = qf_add(s, one);

    if (qf_lt(x, s_plus_one)) {
        qfloat_t P = qf_gammainc_series_P(s, x);
        return qf_sub(one, P);
    } else {
        /* CF gives Q directly; if it fails, fall back to series */
        qfloat_t Q = qf_gammainc_cf_Q(s, x);
        if (qf_isnan(Q) || qf_isinf(Q)) {
            qfloat_t P = qf_gammainc_series_P(s, x);
            return qf_sub(one, P);
        }
        return Q;
    }
}

/* Unregularized lower and upper incomplete gamma */

qfloat_t qf_gammainc_lower(qfloat_t s, qfloat_t x)
{
    qfloat_t P = qf_gammainc_P(s, x);
    qfloat_t gamma_s = qf_gamma(s);
    return qf_mul(P, gamma_s);
}

qfloat_t qf_gammainc_upper(qfloat_t s, qfloat_t x)
{
    qfloat_t Q = qf_gammainc_Q(s, x);
    qfloat_t gamma_s = qf_gamma(s);
    return qf_mul(Q, gamma_s);
}

/*===============================================================
   Ei(x) asymptotic for large positive x:
   Ei(x) ~ e^x / x * Σ_{k=0..∞} k! / x^k
  ===============================================================*/
static qfloat_t qf_Ei_asymp_pos(qfloat_t x)
{
    qfloat_t one = QF_ONE;
    qfloat_t invx = qf_div(one, x);

    qfloat_t term = one;
    qfloat_t sum = term;
    qfloat_t prev_abs = qf_abs(term);

    for (int k = 1; k < QF_EI_ASYMP_MAX_TERMS; ++k) {
        qfloat_t kq = qf_from_double((double)k);
        term = qf_mul(term, kq);
        term = qf_mul(term, invx);

        qfloat_t at = qf_abs(term);
        if (qf_gt(at, prev_abs))
            break;
        prev_abs = at;

        sum = qf_add(sum, term);
    }

    return qf_mul(qf_mul(qf_exp(x), invx), sum);
}

/*===============================================================
   E1(x) asymptotic for large positive x
  ===============================================================*/
static qfloat_t qf_E1_asymp_pos(qfloat_t x)
{
    qfloat_t one = QF_ONE;
    qfloat_t invx = qf_div(one, x);

    qfloat_t term = one;
    qfloat_t sum = term;
    qfloat_t prev_abs = qf_abs(term);

    for (int k = 1; k < QF_EI_ASYMP_MAX_TERMS; ++k) {
        qfloat_t kq = qf_from_double((double)k);
        term = qf_mul(term, qf_neg(kq));
        term = qf_mul(term, invx);

        qfloat_t at = qf_abs(term);
        if (qf_gt(at, prev_abs))
            break;
        prev_abs = at;

        sum = qf_add(sum, term);
    }

    return qf_mul(qf_mul(qf_exp(qf_neg(x)), invx), sum);
}

/*===============================================================
   Ei(x) series for small/moderate |x|
   Ei(x) = γ + ln|x| + Σ_{k=1..∞} x^k / (k·k!)
  ===============================================================*/
static qfloat_t qf_Ei_series(qfloat_t x)
{
    qfloat_t ax = qf_abs(x);
    qfloat_t zero = QF_ZERO;

    if (qf_eq(ax, zero))
        return QF_NAN;

    qfloat_t u = x; /* u_1 = x */
    qfloat_t sum = u;

    qfloat_t tol = qf_from_double(1e-40); /* absolute on term */

    for (int k = 2; k < QF_EI_SERIES_MAX_TERMS; ++k) {
        qfloat_t kq = qf_from_double((double)k);

        /* u_k = u_{k-1} * x / k */
        u = qf_div(qf_mul(u, x), kq);

        /* term_k = u_k / k */
        qfloat_t term = qf_div(u, kq);

        sum = qf_add(sum, term);

        if (qf_le(qf_abs(term), tol))
            break;
    }

    qfloat_t log_ax = qf_log(ax);
    return qf_add(qf_add(QF_EULER_MASCHERONI, log_ax), sum);
}

/*===============================================================
   Ei(x) asymptotic for large negative x
  ===============================================================*/
static qfloat_t qf_Ei_asymp_neg(qfloat_t x)
{
    qfloat_t t = qf_neg(x); /* t = -x > 0 */

    qfloat_t one = QF_ONE;
    qfloat_t invt = qf_div(one, t);

    qfloat_t term = one;
    qfloat_t sum = term;
    qfloat_t prev_abs = qf_abs(term);

    for (int k = 1; k < QF_EI_NEG_ASYMP_MAX_TERMS; ++k) {
        qfloat_t kq = qf_from_double((double)k);

        term = qf_mul(term, kq);
        term = qf_mul(term, invt);
        term = qf_neg(term); /* alternating */

        qfloat_t at = qf_abs(term);
        if (qf_gt(at, prev_abs))
            break;
        prev_abs = at;

        sum = qf_add(sum, term);
    }

    qfloat_t e_minus_t = qf_exp(qf_neg(t));
    qfloat_t e_over_t = qf_mul(e_minus_t, invt);

    return qf_neg(qf_mul(e_over_t, sum));
}

/*===============================================================
   Ei(x) — PRIMARY ENTRY POINT (NO CF)
  ===============================================================*/
qfloat_t qf_Ei(qfloat_t x)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t twelve = qf_from_double(12.0);

    qfloat_t ax = qf_abs(x);

    /* |x| ≤ 12: series */
    if (qf_le(ax, twelve))
        return qf_Ei_series(x);

    if (qf_gt(x, zero))
        return qf_Ei_asymp_pos(x);

    return qf_Ei_asymp_neg(x);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_invEi(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_invEi(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* Evaluate Li(x) through its defining Ei(log(x)) identity. */
qfloat_t qf_Li(qfloat_t x)
{
    return qf_Ei(qf_log(x));
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_invLi(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_invLi(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/*===============================================================
   E1(x) — SECONDARY ENTRY POINT
   E1(x) = -Ei(-x) for moderate x
  ===============================================================*/
qfloat_t qf_E1(qfloat_t x)
{
    qfloat_t zero = QF_ZERO;
    qfloat_t twenty = qf_from_double(20.0);

    if (qf_le(x, zero))
        return QF_NAN;

    if (qf_le(x, twenty))
        return qf_neg(qf_Ei(qf_neg(x)));

    return qf_E1_asymp_pos(x);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_invE1(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_invE1(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

static int qf_to_integer_order(qfloat_t value, int *order)
{
    double raw;
    double rounded;

    if (!order || qf_isnan(value) || qf_isinf(value))
        return 0;

    raw = qf_to_double(value);
    rounded = nearbyint(raw);
    if (fabs(raw - rounded) > 1e-28 || rounded < (double)INT_MIN || rounded > (double)INT_MAX)
        return 0;

    *order = (int)rounded;
    return 1;
}

static qfloat_t qf_polylog_series_int(int order, qfloat_t z)
{
    qfloat_t sum = QF_ZERO;
    qfloat_t term = z;
    qfloat_t tol = qf_from_double(1e-34);

    for (int k = 1; k < QF_POLYLOG_SERIES_MAX_TERMS; ++k) {
        qfloat_t denom = qf_pow_int(qf_from_double((double)k), order);
        qfloat_t add = qf_div(term, denom);

        sum = qf_add(sum, add);
        if (qf_le(qf_abs(add), qf_mul(tol, qf_add(QF_ONE, qf_abs(sum)))))
            break;
        term = qf_mul(term, z);
    }

    return sum;
}

qfloat_t qf_dilog(qfloat_t x)
{
    qfloat_t pi2_over_6;
    qfloat_t log_term;
    qfloat_t reduced;
    qfloat_t inner;

    if (qf_isnan(x) || qf_isinf(x))
        return QF_NAN;
    if (qf_eq(x, QF_ZERO))
        return QF_ZERO;
    if (qf_eq(x, QF_ONE))
        return qf_div(qf_sqr(QF_PI), qf_from_double(6.0));
    if (qf_gt(x, QF_ONE))
        return QF_NAN;

    if (qf_lt(x, qf_from_double(-0.5))) {
        qfloat_t one_minus = qf_sub(QF_ONE, x);

        /* Li2(x) = -Li2(x/(x-1)) - log(1-x)^2/2 for negative real x. */
        reduced = qf_div(qf_neg(x), one_minus);
        inner = qf_dilog(reduced);
        log_term = qf_log(one_minus);
        return qf_sub(qf_neg(inner), qf_mul_double(qf_sqr(log_term), 0.5));
    }

    if (qf_gt(x, qf_from_double(0.5))) {
        qfloat_t one_minus_x = qf_sub(QF_ONE, x);

        pi2_over_6 = qf_div(qf_sqr(QF_PI), qf_from_double(6.0));
        log_term = qf_mul(qf_log(x), qf_log(one_minus_x));
        inner = qf_dilog(one_minus_x);
        return qf_sub(qf_sub(pi2_over_6, log_term), inner);
    }

    return qf_polylog_series_int(2, x);
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_diloginv(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_diloginv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

qfloat_t qf_polylog(qfloat_t s, qfloat_t x)
{
    int order;

    if (!qf_to_integer_order(s, &order))
        return QF_NAN;
    if (order < 0)
        return QF_NAN;
    if (order == 0)
        return qf_div(x, qf_sub(QF_ONE, x));
    if (order == 1)
        return qf_polylog1(x);
    if (order == 2)
        return qf_dilog(x);
    if (qf_ge(qf_abs(x), qf_from_double(0.95)))
        return QF_NAN;

    return qf_polylog_series_int(order, x);
}

/* Evaluate the order-one polylogarithm on its real principal branch. */
qfloat_t qf_polylog1(qfloat_t x)
{
    return qf_neg(qf_log(qf_sub(QF_ONE, x)));
}

/* Evaluate the documented inverse branch and round once to double-double. */
qfloat_t qf_polylog1inv(qfloat_t y)
{
    NUM_SCOPE(scope);
    number_t value = num_polylog1inv(num_as_inexact_real_prec(num_create_from_qfloat(y), 106));
    return num_to_qfloat(value);
}

/* Evaluate the Lerch transcendent in the defining real convergence domain. */
qfloat_t qf_lerch_phi(qfloat_t z, qfloat_t s, qfloat_t a)
{
    qfloat_t sum = QF_ZERO;
    qfloat_t power = QF_ONE;
    const qfloat_t tolerance = qf_from_double(1e-34);

    if (qf_isnan(z) || qf_isnan(s) || qf_isnan(a) || qf_le(a, QF_ZERO))
        return QF_NAN;
    if (qf_eq(z, QF_ZERO))
        return qf_pow(a, qf_neg(s));
    if (qf_eq(s, QF_ZERO))
        return qf_div(QF_ONE, qf_sub(QF_ONE, z));
    if (qf_eq(z, QF_ONE))
        return qf_zetah(s, a);
    if (qf_ge(qf_abs(z), QF_ONE))
        return QF_NAN;
    double order = qf_to_double(s);
    bool integer_order = order > INT_MIN && order <= INT_MAX && qf_eq(s, qf_floor(s));
    for (long k = 0L; k < QF_POLYLOG_SERIES_MAX_TERMS; ++k) {
        qfloat_t base = qf_add(a, qf_from_double((double)k));
        qfloat_t denominator = integer_order ? qf_pow_int(base, (int)order) : qf_pow(base, s);
        qfloat_t term = qf_div(power, denominator);

        sum = qf_add(sum, term);
        if (k > 8L && qf_le(qf_abs(term), qf_mul(tolerance, qf_add(QF_ONE, qf_abs(sum)))))
            return sum;
        power = qf_mul(power, z);
    }
    return QF_NAN;
}

/* Evaluate the finite logarithmic sum directly because its degree is finite. */
qfloat_t qf_harmonic_poly(unsigned long degree, qfloat_t argument)
{
    qfloat_t sum = QF_ZERO;
    qfloat_t power = argument;

    for (unsigned long k = 1ul; k <= degree; ++k) {
        sum = qf_add(sum, qf_div(power, qf_from_double((double)k)));
        if (k == degree)
            break;
        power = qf_mul(power, argument);
    }
    return sum;
}

static int qf_lauricella_append(qfloat_t **values, size_t *count, size_t *capacity, qfloat_t value)
{
    qfloat_t *grown;
    size_t next_capacity;

    if (!values || !count || !capacity || *count >= QF_LAURICELLA_MAX_COEFFICIENTS)
        return 0;
    if (*count < *capacity) {
        (*values)[(*count)++] = value;
        return 1;
    }

    next_capacity = *capacity == 0u ? QF_LAURICELLA_INITIAL_CAPACITY : *capacity * 2u;
    if (next_capacity > QF_LAURICELLA_MAX_COEFFICIENTS)
        next_capacity = QF_LAURICELLA_MAX_COEFFICIENTS;
    grown = realloc(*values, next_capacity * sizeof(*grown));
    if (!grown)
        return 0;
    *values = grown;
    *capacity = next_capacity;
    (*values)[(*count)++] = value;
    return 1;
}

static int qf_lauricella_factor(qfloat_t parameter, qfloat_t variable, qfloat_t tolerance, qfloat_t **values_out,
                                size_t *count_out)
{
    qfloat_t *values = NULL;
    qfloat_t term = QF_ONE;
    qfloat_t magnitude_sum = QF_ZERO;
    qfloat_t previous_magnitude = QF_INF;
    size_t count = 0u;
    size_t capacity = 0u;
    unsigned int small_terms = 0u;

    if (!values_out || !count_out)
        return 0;

    for (size_t k = 0u; k < QF_LAURICELLA_MAX_COEFFICIENTS; ++k) {
        qfloat_t magnitude = qf_abs(term);
        qfloat_t scale;

        if (k > 0u && qf_eq(term, QF_ZERO)) {
            *values_out = values;
            *count_out = count;
            return 1;
        }
        if (!qf_lauricella_append(&values, &count, &capacity, term)) {
            free(values);
            return 0;
        }
        magnitude_sum = qf_add(magnitude_sum, magnitude);
        scale = qf_mul(tolerance, qf_add(QF_ONE, magnitude_sum));

        if (k >= 8u && qf_le(magnitude, scale) && qf_le(magnitude, previous_magnitude)) {
            ++small_terms;
            if (small_terms >= QF_LAURICELLA_SMALL_TERM_RUN) {
                *values_out = values;
                *count_out = count;
                return 1;
            }
        } else {
            small_terms = 0u;
        }
        previous_magnitude = magnitude;
        term =
            qf_mul(term, qf_mul(qf_div(qf_add(parameter, qf_from_double((double)k)), qf_from_double((double)(k + 1u))),
                                variable));
        if (qf_isnan(term) || qf_isinf(term)) {
            free(values);
            return 0;
        }
    }

    free(values);
    return 0;
}

qfloat_t qf_lauricella_F(qfloat_t a, const qfloat_t *b, qfloat_t c, const qfloat_t *x, size_t variable_count)
{
    qfloat_t *coefficients = NULL;
    qfloat_t sum = QF_ONE;
    qfloat_t ratio = QF_ONE;
    qfloat_t tol = qf_from_double(1e-34);
    size_t coefficient_count = 1u;
    int small_terms = 0;

    if ((variable_count > 0u && (!b || !x)) || qf_isnan(a) || qf_isnan(c) || qf_isinf(a) || qf_isinf(c))
        return QF_NAN;
    if (variable_count == 0u)
        return QF_ONE;
    for (size_t i = 0u; i < variable_count; ++i) {
        if (qf_isnan(b[i]) || qf_isinf(b[i]) || qf_isnan(x[i]) || qf_isinf(x[i]) || qf_ge(qf_abs(x[i]), QF_ONE))
            return QF_NAN;
    }

    coefficients = malloc(sizeof(*coefficients));
    if (!coefficients)
        return QF_NAN;
    coefficients[0] = QF_ONE;

    for (size_t i = 0u; i < variable_count; ++i) {
        qfloat_t *factor = NULL;
        qfloat_t *next;
        size_t factor_count = 0u;
        size_t next_count;

        if (!qf_lauricella_factor(b[i], x[i], tol, &factor, &factor_count) || factor_count == 0u ||
            factor_count > QF_LAURICELLA_MAX_COEFFICIENTS - coefficient_count + 1u) {
            free(factor);
            free(coefficients);
            return QF_NAN;
        }
        next_count = coefficient_count + factor_count - 1u;
        next = calloc(next_count, sizeof(*next));
        if (!next) {
            free(factor);
            free(coefficients);
            return QF_NAN;
        }
        for (size_t m = 0u; m < coefficient_count; ++m) {
            for (size_t k = 0u; k < factor_count; ++k) {
                next[m + k] = qf_add(next[m + k], qf_mul(coefficients[m], factor[k]));
            }
        }
        free(factor);
        free(coefficients);
        coefficients = next;
        coefficient_count = next_count;
    }

    for (size_t total = 1u; total < coefficient_count; ++total) {
        qfloat_t index = qf_from_double((double)(total - 1u));
        qfloat_t denominator = qf_add(c, index);
        qfloat_t contribution;
        qfloat_t scale;

        if (qf_eq(denominator, QF_ZERO)) {
            free(coefficients);
            return QF_NAN;
        }
        ratio = qf_mul(ratio, qf_div(qf_add(a, index), denominator));
        contribution = qf_mul(ratio, coefficients[total]);
        sum = qf_add(sum, contribution);
        scale = qf_mul(tol, qf_add(QF_ONE, qf_abs(sum)));
        small_terms = qf_le(qf_abs(contribution), scale) ? small_terms + 1 : 0;
        if (small_terms >= 8)
            break;
    }

    free(coefficients);
    return sum;
}

qfloat_t qf_hypergeometric_pFq(const qfloat_t *upper, size_t upper_count, const qfloat_t *lower, size_t lower_count,
                               qfloat_t argument)
{
    qfloat_t sum = QF_ONE;
    qfloat_t term = QF_ONE;
    qfloat_t tolerance = qf_from_double(1e-34);
    bool terminating = false;

    if ((upper_count > 0u && !upper) || (lower_count > 0u && !lower) || qf_isnan(argument) || qf_isinf(argument))
        return QF_NAN;

    for (size_t i = 0u; i < upper_count; ++i) {
        if (qf_isnan(upper[i]) || qf_isinf(upper[i]))
            return QF_NAN;
        if (qf_le(upper[i], QF_ZERO) && qf_eq(upper[i], qf_floor(upper[i])))
            terminating = true;
    }
    for (size_t i = 0u; i < lower_count; ++i) {
        if (qf_isnan(lower[i]) || qf_isinf(lower[i]))
            return QF_NAN;
    }

    /* A non-terminating pFq has radius infinity for p <= q, radius one for
     * p = q + 1, and zero for p > q + 1.  Boundary continuation is not
     * guessed by this defining-series evaluator. */
    if (!terminating) {
        if (upper_count > lower_count + 1u)
            return QF_NAN;
        if (upper_count == lower_count + 1u && qf_ge(qf_abs(argument), QF_ONE))
            return QF_NAN;
    }

    for (int k = 0; k < QF_HYPERGEOMETRIC_SERIES_MAX_TERMS; ++k) {
        qfloat_t index = qf_from_double((double)k);
        qfloat_t next_index = qf_from_double((double)(k + 1));
        qfloat_t numerator = QF_ONE;
        qfloat_t denominator = next_index;
        qfloat_t next_sum;
        qfloat_t scale;

        for (size_t i = 0u; i < upper_count; ++i)
            numerator = qf_mul(numerator, qf_add(upper[i], index));
        for (size_t i = 0u; i < lower_count; ++i)
            denominator = qf_mul(denominator, qf_add(lower[i], index));
        if (qf_eq(denominator, QF_ZERO))
            return QF_NAN;
        term = qf_mul(term, qf_mul(argument, qf_div(numerator, denominator)));
        if (qf_eq(term, QF_ZERO))
            return sum;
        next_sum = qf_add(sum, term);
        scale = qf_mul(tolerance, qf_add(QF_ONE, qf_abs(next_sum)));
        sum = next_sum;
        if (qf_le(qf_abs(term), scale))
            return sum;
    }

    return QF_NAN;
}

static int qf_bessel_integer_order(qfloat_t order, int *value)
{
    double approximate;

    if (!value || qf_isnan(order) || qf_isinf(order) || !qf_eq(order, qf_floor(order)))
        return 0;
    approximate = qf_to_double(order);
    if (!isfinite(approximate) || approximate < (double)INT_MIN || approximate > (double)INT_MAX)
        return 0;
    *value = (int)approximate;
    return 1;
}

static int qf_bessel_series_converged(qfloat_t term, qfloat_t sum)
{
    qfloat_t scale = qf_mul(QF_BESSEL_TOLERANCE, qf_add(QF_ONE, qf_abs(sum)));

    return qf_le(qf_abs(term), scale);
}

static qfloat_t qf_bessel_J_series(qfloat_t order, qfloat_t argument)
{
    qfloat_t half_argument = qf_mul_double(argument, 0.5);
    qfloat_t square = qf_sqr(half_argument);
    qfloat_t gamma = qf_gamma(qf_add(order, QF_ONE));
    qfloat_t term;
    qfloat_t sum;

    if (qf_isnan(gamma) || qf_eq(gamma, QF_ZERO) || qf_isinf(gamma))
        return QF_NAN;
    term = qf_div(qf_pow(half_argument, order), gamma);
    if (qf_isnan(term) || qf_isinf(term))
        return QF_NAN;
    sum = term;

    for (int k = 1; k <= QF_BESSEL_SERIES_MAX_TERMS; ++k) {
        qfloat_t k_value = qf_from_double((double)k);
        qfloat_t denominator = qf_mul(k_value, qf_add(order, k_value));

        if (qf_eq(denominator, QF_ZERO))
            return QF_NAN;
        term = qf_neg(qf_div(qf_mul(term, square), denominator));
        sum = qf_add(sum, term);
        if (qf_bessel_series_converged(term, sum))
            return sum;
    }
    return QF_NAN;
}

qfloat_t qf_bessel_J(qfloat_t order, qfloat_t argument)
{
    int integer_order = 0;
    int sign = 1;

    if (qf_isnan(order) || qf_isnan(argument) || qf_isinf(order) || qf_isinf(argument))
        return QF_NAN;
    if (qf_bessel_integer_order(order, &integer_order)) {
        if (integer_order < 0) {
            if (integer_order == INT_MIN)
                return QF_NAN;
            if ((-integer_order) & 1)
                sign = -sign;
            integer_order = -integer_order;
            order = qf_from_double((double)integer_order);
        }
        if (qf_lt(argument, QF_ZERO)) {
            if (integer_order & 1)
                sign = -sign;
            argument = qf_neg(argument);
        }
    } else if (qf_lt(argument, QF_ZERO)) {
        return QF_NAN;
    }

    if (qf_eq(argument, QF_ZERO)) {
        if (qf_eq(order, QF_ZERO))
            return sign < 0 ? QF_NEG_ONE : QF_ONE;
        if (qf_gt(order, QF_ZERO))
            return QF_ZERO;
        return QF_NAN;
    }

    qfloat_t result = qf_bessel_J_series(order, argument);
    return sign < 0 ? qf_neg(result) : result;
}

static int qf_lommel_is_integer(qfloat_t value)
{
    return !qf_isnan(value) && !qf_isinf(value) && qf_eq(value, qf_floor(value));
}

static int qf_lommel_is_negative_odd_integer(qfloat_t value)
{
    qfloat_t magnitude;
    qfloat_t half;
    qfloat_t remainder;

    if (!qf_lt(value, QF_ZERO) || !qf_lommel_is_integer(value))
        return 0;
    magnitude = qf_neg(value);
    half = qf_mul_double(magnitude, 0.5);
    remainder = qf_sub(magnitude, qf_mul_double(qf_floor(half), 2.0));
    return qf_eq(remainder, QF_ONE);
}

static int qf_lommel_parameters_singular(qfloat_t mu, qfloat_t nu)
{
    return qf_lommel_is_negative_odd_integer(qf_add(mu, nu)) || qf_lommel_is_negative_odd_integer(qf_sub(mu, nu));
}

static qfloat_t qf_lommel_series(qfloat_t mu, qfloat_t nu, qfloat_t argument, int derivative)
{
    qfloat_t exponent = qf_add(mu, QF_ONE);
    qfloat_t denominator = qf_sub(qf_sqr(exponent), qf_sqr(nu));
    qfloat_t square;
    qfloat_t term;
    qfloat_t contribution;
    qfloat_t sum;

    if (qf_isnan(mu) || qf_isnan(nu) || qf_isnan(argument) || qf_isinf(mu) || qf_isinf(nu) || qf_isinf(argument) ||
        qf_lommel_parameters_singular(mu, nu) || (qf_lt(argument, QF_ZERO) && !qf_lommel_is_integer(mu)) ||
        qf_eq(denominator, QF_ZERO))
        return QF_NAN;

    if (qf_eq(argument, QF_ZERO)) {
        if (derivative) {
            if (qf_gt(mu, QF_ZERO) || qf_eq(mu, QF_NEG_ONE))
                return QF_ZERO;
            if (qf_eq(mu, QF_ZERO))
                return qf_div(exponent, denominator);
        } else {
            if (qf_gt(exponent, QF_ZERO))
                return QF_ZERO;
            if (qf_eq(exponent, QF_ZERO))
                return qf_div(QF_ONE, denominator);
        }
        return QF_NAN;
    }

    square = qf_sqr(argument);
    term = qf_div(qf_pow(argument, exponent), denominator);
    if (qf_isnan(term) || qf_isinf(term))
        return QF_NAN;
    contribution = derivative ? qf_div(qf_mul(term, exponent), argument) : term;
    sum = contribution;

    for (int k = 0; k < QF_LOMMEL_SERIES_MAX_TERMS; ++k) {
        qfloat_t index = qf_from_double((double)(2 * k + 3));
        qfloat_t scale;

        exponent = qf_add(mu, index);
        denominator = qf_sub(qf_sqr(exponent), qf_sqr(nu));
        if (qf_eq(denominator, QF_ZERO))
            return QF_NAN;
        term = qf_neg(qf_div(qf_mul(term, square), denominator));
        contribution = derivative ? qf_div(qf_mul(term, exponent), argument) : term;
        sum = qf_add(sum, contribution);
        scale = qf_mul(QF_LOMMEL_TOLERANCE, qf_add(QF_ONE, qf_abs(sum)));
        if (qf_le(qf_abs(contribution), scale))
            return sum;
    }
    return QF_NAN;
}

qfloat_t qf_lommel_S(qfloat_t mu, qfloat_t nu, qfloat_t argument)
{
    return qf_lommel_series(mu, nu, argument, 0);
}

qfloat_t qf_lommel_S_derivative_internal(qfloat_t mu, qfloat_t nu, qfloat_t argument)
{
    return qf_lommel_series(mu, nu, argument, 1);
}

qfloat_t qf_legendre_chi(qfloat_t s, qfloat_t x)
{
    int order;
    qfloat_t x_sq;
    qfloat_t pos;
    qfloat_t neg;

    if (!qf_to_integer_order(s, &order))
        return QF_NAN;
    if (order < 0)
        return QF_NAN;
    if (order == 0) {
        x_sq = qf_sqr(x);
        return qf_div(x, qf_sub(QF_ONE, x_sq));
    }
    if (order == 1)
        return qf_atanh(x);

    pos = qf_polylog(s, x);
    neg = qf_polylog(s, qf_neg(x));
    return qf_mul_double(qf_sub(pos, neg), 0.5);
}
