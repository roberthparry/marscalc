/**
 * @file qcomplex_arith.c
 * @brief Double-double complex arithmetic and elementary inverses.
 *
 * Implements arithmetic and supported elementary complex operations using qfloat components. Branch and domain
 * conventions must remain consistent with the public qcomplex interface.
 * Paired evaluations share real elementary factors with reciprocal functions and complex reflection formulas.
 *
 * This implements fixed double-double complex arithmetic for qcomplex_t. It is distinct from configurable
 * multiprecision complex arithmetic in the number module.
 */

#include <limits.h>
#include <math.h>

#include "qcomplex-t.h"
#define MARS_SHARED_QFLOAT_INTERNAL_ACCESS
#include "internal/qfloat_internal.h"
#define MARS_QCOMPLEX_INTERNAL_ACCESS
#include "qcomplex_internal.h"

/* Native conversion of 1e-18, preserving the existing branch threshold exactly. */
static const qfloat_t QC_LOG_AXIS_TOLERANCE = {0x1.2725dd1d243acp-60, -0x1.7c628066e8ceep-114};

/* Both limbs matter: a zero high limb alone does not identify an axis. */
static inline bool coordinate_is_zero(qfloat_t value) { return value.hi == 0 && value.lo == 0; }

static qfloat_t scale_components(qfloat_t value, int exponent)
{
    return (qfloat_t){ldexp(value.hi, exponent), ldexp(value.lo, exponent)};
}

/* Normalise each projected numerator independently so a tiny coordinate retains its quotient residual. */
static qfloat_t reciprocal_coordinate(qfloat_t value, qfloat_t norm, int norm_exponent)
{
    if (coordinate_is_zero(value))
        return QF_ZERO;
    int exponent;
    frexp(fabs(value.hi), &exponent);
    qfloat_t normal = scale_components(value, -exponent);
    qfloat_t result = scale_components(qf_div(normal, norm), exponent - 2 * norm_exponent);
    if (isinf(result.hi))
        result.lo = 0;
    return result;
}

/* Scale before forming the norm, preserving widely unequal original coordinates independently. */
static qcomplex_t reciprocal_scaled(qcomplex_t z, double largest)
{
    if (!isfinite(largest) || largest == 0 || qc_isnan(z))
        return QC_NAN;
    int exponent;
    frexp(largest, &exponent);
    qcomplex_t normal = qc_make(scale_components(z.re, -exponent), scale_components(z.im, -exponent));
    qfloat_t norm = qf_add(qf_sqr(normal.re), qf_sqr(normal.im));
    return qc_make(reciprocal_coordinate(z.re, norm, exponent),
                   reciprocal_coordinate(qf_neg(z.im), norm, exponent));
}

/* Form the conjugate over the squared norm using only two products and two real divisions. */
qcomplex_t qci_inv(qcomplex_t z)
{
    double real = fabs(z.re.hi), imaginary = fabs(z.im.hi);
    double largest = real > imaginary ? real : imaginary;
    double smallest = real < imaginary ? real : imaginary;
    if (!(largest >= 0x1p-450 && largest <= 0x1p450 && (smallest == 0 || smallest >= 0x1p-450)))
        return reciprocal_scaled(z, largest);
    qfloat_t norm = qf_add(qf_sqr(z.re), qf_sqr(z.im));
    return qc_make(qf_div(z.re, norm), qf_div(qf_neg(z.im), norm));
}

/* Factor the real component and double the smaller factor before forming the imaginary product. */
qcomplex_t qci_sqr(qcomplex_t z)
{
    qfloat_t real = qc_real(z), imaginary = qc_imag(z), product;
    if (fabs(real.hi) <= fabs(imaginary.hi)) {
        qfloat_t twice = {2 * real.hi, 2 * real.lo};
        product = qf_mul(twice, imaginary);
    } else {
        qfloat_t twice = {2 * imaginary.hi, 2 * imaginary.lo};
        product = qf_mul(real, twice);
    }
    return qc_make(qf_mul(qf_sub(real, imaginary), qf_add(real, imaginary)), product);
}

/* Bootstrap the first selected power, sharing this implementation across all native complex consumers. */
qcomplex_t qci_pow_uint(qcomplex_t base, unsigned int exponent)
{
    if (exponent == 0u)
        return QC_ONE;
    while ((exponent & 1u) == 0u) {
        base = qci_sqr(base);
        exponent >>= 1;
    }
    qcomplex_t result = base;
    exponent >>= 1;
    while (exponent != 0u) {
        base = qci_sqr(base);
        if (exponent & 1u)
            result = qc_mul(result, base);
        exponent >>= 1;
    }
    return result;
}

static qcomplex_t qc_pow_int(qcomplex_t z, int n)
{
    unsigned int exponent = n < 0 ? 0u - (unsigned int)n : (unsigned int)n;
    qcomplex_t result = qci_pow_uint(z, exponent);
    return n < 0 ? qci_inv(result) : result;
}

qcomplex_t qc_add(qcomplex_t a, qcomplex_t b)
{
    return qc_make(qf_add(qc_real(a), qc_real(b)), qf_add(qc_imag(a), qc_imag(b)));
}
qcomplex_t qc_sub(qcomplex_t a, qcomplex_t b)
{
    return qc_make(qf_sub(qc_real(a), qc_real(b)), qf_sub(qc_imag(a), qc_imag(b)));
}
qcomplex_t qc_neg(qcomplex_t a)
{
    return qc_make(qf_neg(qc_real(a)), qf_neg(qc_imag(a)));
}
qcomplex_t qc_conj(qcomplex_t a)
{
    return qc_make(qc_real(a), qf_neg(qc_imag(a)));
}

/* Return the complex conjugate through the long-form public alias. */
qcomplex_t qc_conjugate(qcomplex_t a)
{
    return qc_conj(a);
}

qcomplex_t qc_mul(qcomplex_t a, qcomplex_t b)
{
    qfloat_t re = qf_sub(qf_mul(qc_real(a), qc_real(b)), qf_mul(qc_imag(a), qc_imag(b)));
    qfloat_t im = qf_add(qf_mul(qc_real(a), qc_imag(b)), qf_mul(qc_imag(a), qc_real(b)));
    return qc_make(re, im);
}
/* Dispatch exact reciprocals to their scaled kernel; retain the general quotient otherwise. */
qcomplex_t qc_div(qcomplex_t a, qcomplex_t b)
{
    if (a.re.hi == 1 && a.re.lo == 0 && coordinate_is_zero(a.im))
        return qci_inv(b);
    qfloat_t denom = qf_add(qf_sqr(qc_real(b)), qf_sqr(qc_imag(b)));
    qfloat_t re = qf_div(qf_add(qf_mul(qc_real(a), qc_real(b)), qf_mul(qc_imag(a), qc_imag(b))), denom);
    qfloat_t im = qf_div(qf_sub(qf_mul(qc_imag(a), qc_real(b)), qf_mul(qc_real(a), qc_imag(b))), denom);
    return qc_make(re, im);
}

/* Evaluate the complex exponential with one paired polar construction. */
qcomplex_t qc_exp(qcomplex_t z)
{
    qfloat_t exp_re = qf_exp(qc_real(z));
    return qc_from_polar(exp_re, qc_imag(z));
}
/* Evaluate the principal logarithm with the existing branch threshold held as a native constant. */
qcomplex_t qc_log(qcomplex_t z)
{
    if (qf_eq(qc_real(z), QF_NEG_ONE) && qf_lt(qf_abs(qc_imag(z)), QC_LOG_AXIS_TOLERANCE) &&
        !qf_eq(qc_imag(z), QF_ZERO)) {
        return qc_make(QF_ZERO, qf_signbit(qc_imag(z)) ? qf_neg(QF_PI) : QF_PI);
    }
    return qc_make(qf_log(qc_abs(z)), qc_arg(z));
}

/* Provide the conventional ln shorthand for the principal natural logarithm. */
qcomplex_t qc_ln(qcomplex_t z)
{
    return qc_log(z);
}

qcomplex_t qc_log10(qcomplex_t z)
{
    qfloat_t inv_ln10 = qf_div(QF_ONE, QF_LN10);
    return qc_make(qf_mul(qf_log(qc_abs(z)), inv_ln10), qf_mul(qc_arg(z), inv_ln10));
}

/* Provide the conventional lg shorthand for the principal common logarithm. */
qcomplex_t qc_lg(qcomplex_t z)
{
    return qc_log10(z);
}
/* Preserve fractional low components and avoid converting out-of-range real exponents to int. */
qcomplex_t qc_pow(qcomplex_t a, qcomplex_t b)
{
    if (qc_eq(b, QC_ZERO))
        return QC_ONE;

    if (qc_eq(a, QC_ONE))
        return QC_ONE;

    if (qc_eq(b, QC_ONE))
        return a;

    if (qf_eq(qc_imag(b), QF_ZERO)) {
        qfloat_t exponent = qc_real(b);
        if (exponent.lo == 0 && exponent.hi >= INT_MIN && exponent.hi <= INT_MAX &&
            trunc(exponent.hi) == exponent.hi)
            return qc_pow_int(a, (int)exponent.hi);
    }

    if (qf_eq(qc_imag(a), QF_ZERO) && qf_eq(qc_imag(b), QF_ZERO)) {
        if (!qf_signbit(qc_real(a)))
            return qc_make(qf_pow(qc_real(a), qc_real(b)), QF_ZERO);
        qfloat_t exponent = qc_real(b);
        bool real_integer = isfinite(exponent.hi) && isfinite(exponent.lo) && qf_eq(exponent, qf_floor(exponent));
        if (real_integer)
            return qc_make(qf_pow(qc_real(a), qc_real(b)), QF_ZERO);

        qfloat_t mag = qf_pow(qf_abs(qc_real(a)), qc_real(b));
        qfloat_t theta = qf_mul(qc_real(b), QF_PI);
        return qc_from_polar(mag, theta);
    }

    qcomplex_t log_a = qc_log(a);
    qcomplex_t prod = qc_mul(b, log_a);
    return qc_exp(prod);
}
/* Evaluate the principal square root in Cartesian coordinates with power-of-two scaling. */
qcomplex_t qc_sqrt(qcomplex_t z)
{
    if (qc_isnan(z) || qc_isinf(z)) {
        qfloat_t magnitude = qf_sqrt(qc_abs(z));
        return qc_from_polar(magnitude, qf_ldexp(qc_arg(z), -1));
    }
    qfloat_t real = qc_real(z), imaginary = qc_imag(z);
    bool negative_imaginary = qf_signbit(imaginary);
    if (qc_eq(z, QC_ZERO))
        return qc_make(QF_ZERO, negative_imaginary ? qf_neg(QF_ZERO) : QF_ZERO);

    int exponent;
    frexp(fmax(fabs(real.hi), fabs(imaginary.hi)), &exponent);
    int half_exponent = exponent / 2;
    qcomplex_t scaled = qc_make(scale_components(real, -2 * half_exponent),
                                scale_components(imaginary, -2 * half_exponent));
    qfloat_t large = qf_sqrt(qf_ldexp(qf_add(qc_abs(scaled), qf_abs(qc_real(scaled))), -1));
    qfloat_t small = QF_ZERO;
    if (!qf_eq(imaginary, QF_ZERO)) {
        /* Normalise the original imaginary component independently, so an extreme component ratio cannot
         * erase a representable small root component when constructing the scaled magnitude. */
        int imaginary_exponent;
        frexp(fabs(imaginary.hi), &imaginary_exponent);
        small = qf_div(scale_components(qf_abs(imaginary), -imaginary_exponent), qf_ldexp(large, 1));
        small = scale_components(small, imaginary_exponent - half_exponent);
    }
    large = scale_components(large, half_exponent);
    if (qf_lt(real, QF_ZERO))
        return qc_make(small, negative_imaginary ? qf_neg(large) : large);
    return qc_make(large, negative_imaginary ? qf_neg(small) : small);
}

/* Return the single principal n-th root. */
qcomplex_t qc_root(qcomplex_t z, unsigned int n)
{
    qfloat_t reciprocal;

    if (n <= 1u)
        return qc_make(QF_NAN, QF_NAN);
    if (n == 2u)
        return qc_sqrt(z);
    if (qc_eq(z, QC_ZERO) || qc_eq(z, QC_ONE))
        return z;
    reciprocal = qf_div(QF_ONE, qf_from_double((double)n));
    return qc_exp(qci_mul_real(qc_log(z), reciprocal));
}

/* Return the single principal cube root. */
qcomplex_t qc_cubrt(qcomplex_t z)
{
    return qc_root(z, 3u);
}

/* Trigonometric */
/* Share real trigonometric and hyperbolic factors for paired complex consumers. */
void qci_sin_cos(qcomplex_t z, qcomplex_t *sine, qcomplex_t *cosine)
{
    qfloat_t s, c, sh, ch;
    if (coordinate_is_zero(qc_imag(z))) {
        qfi_sin_cos(qc_real(z), &s, &c);
        *sine = qc_make(s, QF_ZERO);
        *cosine = qc_make(c, qf_neg(QF_ZERO));
        return;
    }
    if (coordinate_is_zero(qc_real(z))) {
        qfi_sinh_cosh(qc_imag(z), &sh, &ch);
        *sine = qc_make(QF_ZERO, sh);
        *cosine = qc_make(ch, qf_neg(QF_ZERO));
        return;
    }
    qfi_sin_cos(qc_real(z), &s, &c);
    qfi_sinh_cosh(qc_imag(z), &sh, &ch);

    *sine = qc_make(qf_mul(s, ch), qf_mul(c, sh));
    *cosine = qc_make(qf_mul(c, ch), qf_neg(qf_mul(s, sh)));
}

/* Use the scalar kernel on either axis and shared real factors elsewhere. */
qcomplex_t qc_sin(qcomplex_t z)
{
    if (coordinate_is_zero(qc_imag(z)))
        return qc_make(qf_sin(qc_real(z)), QF_ZERO);
    if (coordinate_is_zero(qc_real(z)))
        return qc_make(QF_ZERO, qf_sinh(qc_imag(z)));
    qfloat_t s, c, sh, ch;
    qfi_sin_cos(qc_real(z), &s, &c);
    qfi_sinh_cosh(qc_imag(z), &sh, &ch);
    return qc_make(qf_mul(s, ch), qf_mul(c, sh));
}

/* Avoid redundant factors on the axes, retaining cosine's negative imaginary zero. */
qcomplex_t qc_cos(qcomplex_t z)
{
    if (coordinate_is_zero(qc_imag(z)))
        return qc_make(qf_cos(qc_real(z)), qf_neg(QF_ZERO));
    if (coordinate_is_zero(qc_real(z)))
        return qc_make(qf_cosh(qc_imag(z)), qf_neg(QF_ZERO));
    qfloat_t s, c, sh, ch;
    qfi_sin_cos(qc_real(z), &s, &c);
    qfi_sinh_cosh(qc_imag(z), &sh, &ch);
    return qc_make(qf_mul(c, ch), qf_neg(qf_mul(s, sh)));
}

/* Form the complex tangent from one paired sine/cosine evaluation. */
qcomplex_t qc_tan(qcomplex_t z)
{
    if (coordinate_is_zero(qc_real(z)))
        return qc_make(QF_ZERO, qf_tanh(qc_imag(z)));
    qcomplex_t sine, cosine;
    qci_sin_cos(z, &sine, &cosine);
    return qc_div(sine, cosine);
}
qcomplex_t qc_sec(qcomplex_t z)
{
    return qci_inv(qc_cos(z));
}
qcomplex_t qc_cosec(qcomplex_t z)
{
    return qci_inv(qc_sin(z));
}
/* Form the complex cotangent from one paired sine/cosine evaluation. */
qcomplex_t qc_cot(qcomplex_t z)
{
    if (coordinate_is_zero(qc_real(z)) && !coordinate_is_zero(qc_imag(z)))
        return qc_make(QF_ZERO, qf_neg(qf_coth(qc_imag(z))));
    qcomplex_t sine, cosine;
    qci_sin_cos(z, &sine, &cosine);
    return qc_div(cosine, sine);
}
qcomplex_t qc_versin(qcomplex_t z)
{
    return qc_sub(QC_ONE, qc_cos(z));
}
qcomplex_t qc_vercos(qcomplex_t z)
{
    return qc_add(QC_ONE, qc_cos(z));
}
qcomplex_t qc_coversin(qcomplex_t z)
{
    return qc_sub(QC_ONE, qc_sin(z));
}
qcomplex_t qc_covercos(qcomplex_t z)
{
    return qc_add(QC_ONE, qc_sin(z));
}
qcomplex_t qc_haversin(qcomplex_t z)
{
    return qc_ldexp(qc_versin(z), -1);
}
qcomplex_t qc_havercos(qcomplex_t z)
{
    return qc_ldexp(qc_vercos(z), -1);
}
qcomplex_t qc_hacoversin(qcomplex_t z)
{
    return qc_ldexp(qc_coversin(z), -1);
}
qcomplex_t qc_hacovercos(qcomplex_t z)
{
    return qc_ldexp(qc_covercos(z), -1);
}
/* Return the principal complex inverse sine. */
qcomplex_t qc_asin(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), QF_ZERO) && qf_gt(qf_abs(qc_real(z)), QF_ONE)) {
        qfloat_t magnitude = qf_acosh(qf_abs(qc_real(z)));

        return qf_signbit(qc_real(z)) ? qc_make(qf_neg(qf_ldexp(QF_PI, -1)), magnitude)
                                      : qc_make(qf_ldexp(QF_PI, -1), magnitude);
    }
    /* asin(z) = -i log(iz + sqrt(1-z^2)) */
    /* -i*(a+bi) = b - ai, so re=qc_imag(ln), im=-qc_real(ln) */
    qcomplex_t iz = qc_make(qf_neg(qc_imag(z)), qc_real(z));
    qcomplex_t sqrt_term = qc_sqrt(qc_sub(QC_ONE, qci_sqr(z)));
    qcomplex_t ln = qc_log(qc_add(iz, sqrt_term));
    return qc_make(qc_imag(ln), qf_neg(qc_real(ln)));
}
/* Return the principal complex inverse cosine. */
qcomplex_t qc_acos(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), QF_ZERO) && qf_gt(qf_abs(qc_real(z)), QF_ONE)) {
        qfloat_t magnitude = qf_acosh(qf_abs(qc_real(z)));

        return qf_signbit(qc_real(z)) ? qc_make(QF_PI, qf_neg(magnitude)) : qc_make(QF_ZERO, qf_neg(magnitude));
    }
    /* acos(z) = -i log(z + i sqrt(1-z^2)) */
    /* -i*(a+bi) = b - ai, so re=qc_imag(ln), im=-qc_real(ln) */
    qcomplex_t sqrt_term = qc_sqrt(qc_sub(QC_ONE, qci_sqr(z)));
    qcomplex_t iz = qc_make(qf_neg(qc_imag(sqrt_term)), qc_real(sqrt_term));
    qcomplex_t ln = qc_log(qc_add(z, iz));
    return qc_make(qc_imag(ln), qf_neg(qc_real(ln)));
}
qcomplex_t qc_atan(qcomplex_t z)
{
    /* atan(z) = (i/2) * [log(1 - iz) - log(1 + iz)] */
    /* (i/2)*(a+bi) = -b/2 + (a/2)i, so re=-qc_imag(diff)/2, im=qc_real(diff)/2 */
    qcomplex_t iz = qc_make(qf_neg(qc_imag(z)), qc_real(z));
    qcomplex_t diff = qc_sub(qc_log(qc_sub(QC_ONE, iz)), qc_log(qc_add(QC_ONE, iz)));
    return qc_make(qf_mul_double(qf_neg(qc_imag(diff)), 0.5), qf_mul_double(qc_real(diff), 0.5));
}
qcomplex_t qc_asec(qcomplex_t z)
{
    if (qc_eq(z, QC_ZERO))
        return QC_NAN;
    if (qf_isinf(qc_real(z)) && qf_eq(qc_imag(z), QF_ZERO))
        return QC_PI_2;
    return qc_acos(qci_inv(z));
}
qcomplex_t qc_acosec(qcomplex_t z)
{
    if (qc_eq(z, QC_ZERO))
        return QC_NAN;
    if (qf_isinf(qc_real(z)) && qf_eq(qc_imag(z), QF_ZERO))
        return QC_ZERO;
    return qc_asin(qci_inv(z));
}
qcomplex_t qc_acot(qcomplex_t z)
{
    if (qf_isposinf(qc_real(z)) && qf_eq(qc_imag(z), QF_ZERO))
        return QC_ZERO;
    if (qf_isneginf(qc_real(z)) && qf_eq(qc_imag(z), QF_ZERO))
        return QC_PI;

    /* acot(z) = (1 / 2i) * log((z + i) / (z - i)).
     * This keeps the branch choice in acot itself rather than inheriting
     * atan(1/z)'s singular behaviour at z = 0. */
    qcomplex_t plus_i = qc_add(z, QC_I);
    qcomplex_t minus_i = qc_sub(z, QC_I);
    qcomplex_t diff = qc_sub(qc_log(plus_i), qc_log(minus_i));

    return qc_make(qf_mul_double(qc_imag(diff), 0.5), qf_mul_double(qf_neg(qc_real(diff)), 0.5));
}
qcomplex_t qc_arcversin(qcomplex_t z)
{
    return qc_acos(qc_sub(QC_ONE, z));
}
qcomplex_t qc_arcvercos(qcomplex_t z)
{
    return qc_acos(qc_sub(z, QC_ONE));
}
qcomplex_t qc_arccoversin(qcomplex_t z)
{
    return qc_asin(qc_sub(QC_ONE, z));
}
qcomplex_t qc_arccovercos(qcomplex_t z)
{
    return qc_asin(qc_sub(z, QC_ONE));
}
qcomplex_t qc_archaversin(qcomplex_t z)
{
    return qc_acos(qc_sub(QC_ONE, qci_mul_double(z, 2.0)));
}
qcomplex_t qc_archavercos(qcomplex_t z)
{
    return qc_acos(qc_sub(qci_mul_double(z, 2.0), QC_ONE));
}
qcomplex_t qc_archacoversin(qcomplex_t z)
{
    return qc_asin(qc_sub(QC_ONE, qci_mul_double(z, 2.0)));
}
qcomplex_t qc_archacovercos(qcomplex_t z)
{
    return qc_asin(qc_sub(qci_mul_double(z, 2.0), QC_ONE));
}
qcomplex_t qc_atan2(qcomplex_t y, qcomplex_t x)
{
    if (qf_eq(qc_imag(y), qf_from_double(0.0)) && qf_eq(qc_imag(x), qf_from_double(0.0)))
        return qc_make(qf_atan2(qc_real(y), qc_real(x)), QF_ZERO);
    return qc_atan(qc_div(y, x));
}

/* Hyperbolic */
/* Share real hyperbolic and trigonometric factors for paired complex consumers. */
void qci_sinh_cosh(qcomplex_t z, qcomplex_t *sine, qcomplex_t *cosine)
{
    qfloat_t s, c, sh, ch;
    if (coordinate_is_zero(qc_imag(z))) {
        qfi_sinh_cosh(qc_real(z), &sh, &ch);
        *sine = qc_make(sh, QF_ZERO);
        *cosine = qc_make(ch, QF_ZERO);
        return;
    }
    if (coordinate_is_zero(qc_real(z))) {
        qfi_sin_cos(qc_imag(z), &s, &c);
        *sine = qc_make(QF_ZERO, s);
        *cosine = qc_make(c, QF_ZERO);
        return;
    }
    qfi_sin_cos(qc_imag(z), &s, &c);
    qfi_sinh_cosh(qc_real(z), &sh, &ch);

    *sine = qc_make(qf_mul(sh, c), qf_mul(ch, s));
    *cosine = qc_make(qf_mul(ch, c), qf_mul(sh, s));
}

/* Use real hyperbolic or trigonometric kernels directly for inputs on either axis. */
qcomplex_t qc_sinh(qcomplex_t z)
{
    if (coordinate_is_zero(qc_imag(z)))
        return qc_make(qf_sinh(qc_real(z)), QF_ZERO);
    if (coordinate_is_zero(qc_real(z)))
        return qc_make(QF_ZERO, qf_sin(qc_imag(z)));
    qfloat_t s, c, sh, ch;
    qfi_sin_cos(qc_imag(z), &s, &c);
    qfi_sinh_cosh(qc_real(z), &sh, &ch);
    return qc_make(qf_mul(sh, c), qf_mul(ch, s));
}

/* Avoid zero and unit products on the axes, including overflowing real hyperbolic values. */
qcomplex_t qc_cosh(qcomplex_t z)
{
    if (coordinate_is_zero(qc_imag(z)))
        return qc_make(qf_cosh(qc_real(z)), QF_ZERO);
    if (coordinate_is_zero(qc_real(z)))
        return qc_make(qf_cos(qc_imag(z)), QF_ZERO);
    qfloat_t s, c, sh, ch;
    qfi_sin_cos(qc_imag(z), &s, &c);
    qfi_sinh_cosh(qc_real(z), &sh, &ch);
    return qc_make(qf_mul(ch, c), qf_mul(sh, s));
}

/* Form complex hyperbolic tangent from one paired evaluation. */
qcomplex_t qc_tanh(qcomplex_t z)
{
    if (coordinate_is_zero(qc_imag(z)))
        return qc_make(qf_tanh(qc_real(z)), QF_ZERO);
    qcomplex_t sine, cosine;
    qci_sinh_cosh(z, &sine, &cosine);
    return qc_div(sine, cosine);
}
qcomplex_t qc_sech(qcomplex_t z)
{
    return qci_inv(qc_cosh(z));
}
qcomplex_t qc_cosech(qcomplex_t z)
{
    return qci_inv(qc_sinh(z));
}
/* Form complex hyperbolic cotangent from one paired evaluation. */
qcomplex_t qc_coth(qcomplex_t z)
{
    if (coordinate_is_zero(qc_imag(z)) && !coordinate_is_zero(qc_real(z)))
        return qc_make(qf_coth(qc_real(z)), QF_ZERO);
    qcomplex_t sine, cosine;
    qci_sinh_cosh(z, &sine, &cosine);
    return qc_div(cosine, sine);
}
/* Real inputs share the stable scalar kernel; non-real inputs retain the principal complex formula. */
qcomplex_t qc_asinh(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), QF_ZERO))
        return qc_make(qf_asinh(qc_real(z)), QF_ZERO);
    /* asinh(z) = log(z + sqrt(z^2 + 1)) */
    return qc_log(qc_add(z, qc_sqrt(qc_add(qci_sqr(z), QC_ONE))));
}
/* Use the scalar endpoint and large-input paths where the principal result is real. */
qcomplex_t qc_acosh(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), QF_ZERO) && qf_ge(qc_real(z), QF_ONE))
        return qc_make(qf_acosh(qc_real(z)), QF_ZERO);
    /* acosh(z) = log(z + sqrt(z+1) * sqrt(z-1)) */
    return qc_log(qc_add(z, qc_mul(qc_sqrt(qc_add(z, QC_ONE)), qc_sqrt(qc_sub(z, QC_ONE)))));
}
/* Real inputs within the unit interval retain full scalar precision without a complex ratio. */
qcomplex_t qc_atanh(qcomplex_t z)
{
    if (qf_eq(qc_imag(z), QF_ZERO) && qf_lt(qf_abs(qc_real(z)), QF_ONE))
        return qc_make(qf_atanh(qc_real(z)), QF_ZERO);
    /* atanh(z) = 0.5 * log((1+z)/(1-z)) */
    return qc_ldexp(qc_log(qc_div(qc_add(QC_ONE, z), qc_sub(QC_ONE, z))), -1);
}
qcomplex_t qc_asech(qcomplex_t z)
{
    return qc_acosh(qci_inv(z));
}
qcomplex_t qc_acosech(qcomplex_t z)
{
    return qc_asinh(qci_inv(z));
}
qcomplex_t qc_acoth(qcomplex_t z)
{
    return qc_atanh(qci_inv(z));
}
