/**
 * @file qcomplex-t.h
 * @brief Fixed double-double precision complex arithmetic.
 *
 * qcomplex_t represents a complex value using qfloat_t real and imaginary parts.
 * The API provides construction, arithmetic, comparisons where defined, conversion
 * and complex mathematical functions, using the fixed precision of its components. Uniform random sampling
 * supplies independent full-width real and imaginary coordinates in the half-open unit square.
 * Selected special-function inverses continue documented real inverse branches into complex targets.
 * Gamma and log gamma include indexed increasing and decreasing positive inverse branches.
 * Continuation follows a checked straight target path; an obstructed path produces NaN, and real targets
 * outside the documented real branch remain invalid.
 *
 * Use this module for complex numerical calculations that need more precision than
 * ordinary double components without a configurable multiprecision representation.
 * Values are passed by value. Precision is approximately 31-32 decimal digits in
 * the representation, not a universal accuracy guarantee for every operation.
 *
 * Use qfloat_t for the underlying real arithmetic and number_t for the common
 * MARS numeric interface, exact values or configurable multiprecision. Complex
 * functions follow their documented branch and domain conventions.
 *
 * Including this header also enables FMT() selection through the module-owned fmt_arg_qcomplex() adapter.
 */

#ifndef MARS_QCOMPLEX_H
#define MARS_QCOMPLEX_H

#include <stdarg.h>
#include <stddef.h>

#include "attributes-t.h"
#include "format-t.h"
#include "qfloat-t.h"

typedef struct _string_t string_t;

/**
 * @brief Double-double complex number (qfloat_t real and imaginary parts)
 */
typedef struct {
    qfloat_t re; /**< Real part */
    qfloat_t im; /**< Imaginary part */
} qcomplex_t;

/**
 * @brief 0 + 0i constant
 */
extern const qcomplex_t QC_ZERO;

/**
 * @brief 1 + 0i constant
 */
extern const qcomplex_t QC_ONE;

/**
 * @brief -1 + 0i constant
 */
extern const qcomplex_t QC_NEG_ONE;

/**
 * @brief 1/2 + 0i constant
 */
extern const qcomplex_t QC_HALF;

/**
 * @brief 1/4 + 0i constant
 */
extern const qcomplex_t QC_QUARTER;

/**
 * @brief 1/8 + 0i constant
 */
extern const qcomplex_t QC_ONE_EIGHTH;

/**
 * @brief 2 + 0i constant
 */
extern const qcomplex_t QC_TWO;

/**
 * @brief 0 + 1i constant
 */
extern const qcomplex_t QC_I;

/**
 * @brief NaN + NaNi constant
 */
extern const qcomplex_t QC_NAN;

/**
 * @brief +inf + 0i constant
 */
extern const qcomplex_t QC_INF;

/**
 * @brief -inf + 0i constant
 */
extern const qcomplex_t QC_NINF;

/**
 * @brief Maximum finite qfloat value on the real axis
 */
extern const qcomplex_t QC_MAX;

/**
 * @brief π + 0i constant
 */
extern const qcomplex_t QC_PI;

/**
 * @brief 2π + 0i constant
 */
extern const qcomplex_t QC_2PI;

/**
 * @brief π/2 + 0i constant
 */
extern const qcomplex_t QC_PI_2;

/**
 * @brief -π/2 + 0i constant
 */
extern const qcomplex_t QC_NEG_PI_2;

/**
 * @brief π/4 + 0i constant
 */
extern const qcomplex_t QC_PI_4;

/**
 * @brief 3π/4 + 0i constant
 */
extern const qcomplex_t QC_3PI_4;

/**
 * @brief π/6 + 0i constant
 */
extern const qcomplex_t QC_PI_6;

/**
 * @brief π/3 + 0i constant
 */
extern const qcomplex_t QC_PI_3;

/**
 * @brief 2/π + 0i constant
 */
extern const qcomplex_t QC_2_PI;

/**
 * @brief e + 0i constant
 */
extern const qcomplex_t QC_E;

/**
 * @brief 1/e + 0i constant
 */
extern const qcomplex_t QC_INV_E;

/**
 * @brief -1/e + 0i constant
 */
extern const qcomplex_t QC_NEG_INV_E;

/**
 * @brief ln(2) + 0i constant
 */
extern const qcomplex_t QC_LN2;

/**
 * @brief ln(10) + 0i constant
 */
extern const qcomplex_t QC_LN10;

/**
 * @brief 1/ln(2) + 0i constant
 */
extern const qcomplex_t QC_INVLN2;

/**
 * @brief sqrt(1/2) + 0i constant
 */
extern const qcomplex_t QC_SQRT_HALF;

/**
 * @brief sqrt(2) + 0i constant
 */
extern const qcomplex_t QC_SQRT2;

/**
 * @brief sqrt(3) + 0i constant
 */
extern const qcomplex_t QC_SQRT3;

/**
 * @brief sqrt(2)/2 + 0i constant
 */
extern const qcomplex_t QC_SQRT2_OVER_TWO;

/**
 * @brief sqrt(3)/2 + 0i constant
 */
extern const qcomplex_t QC_SQRT3_OVER_TWO;

/**
 * @brief sqrt(π) + 0i constant
 */
extern const qcomplex_t QC_SQRT_PI;

/**
 * @brief sqrt(1/π) + 0i constant
 */
extern const qcomplex_t QC_SQRT1ONPI;

/**
 * @brief 2/sqrt(π) + 0i constant
 */
extern const qcomplex_t QC_2_SQRTPI;

/**
 * @brief 1/sqrt(2π) + 0i constant
 */
extern const qcomplex_t QC_INV_SQRT_2PI;

/**
 * @brief log(sqrt(2π)) + 0i constant
 */
extern const qcomplex_t QC_LOG_SQRT_2PI;

/**
 * @brief ln(2π) + 0i constant
 */
extern const qcomplex_t QC_LN_2PI;

/**
 * @brief Euler-Mascheroni constant + 0i
 */
extern const qcomplex_t QC_EULER_MASCHERONI;

/**
 * @brief Construct a qcomplex_t from real and imaginary parts.
 */
static inline qcomplex_t qc_make(qfloat_t re, qfloat_t im) { return (qcomplex_t){re, im}; }

/**
 * @brief Draw a complex value with independent uniform real and imaginary components in [0, 1).
 * @return A point uniformly sampled on the Cartesian square, with each component an exact multiple of 2^-106.
 * Returns QC_NAN if the random source cannot be initialised. This is not a uniform unit-disc distribution.
 * @note Uses qf_rand() and its automatically seeded libsodium source. Independent calls are thread-safe with
 * the default source. The by-value result requires no release and ignores the configured number_t precision.
 */
qcomplex_t qc_rand(void);

/**
 * @brief Return the real component of a complex value.
 */
static inline qfloat_t qc_real(qcomplex_t z) { return z.re; }

/**
 * @brief Return the imaginary component of a complex value.
 */
static inline qfloat_t qc_imag(qcomplex_t z) { return z.im; }

/**
 * @name Basic arithmetic
 * @{
 */
qcomplex_t qc_add(qcomplex_t a, qcomplex_t b); /**< a + b */
qcomplex_t qc_sub(qcomplex_t a, qcomplex_t b); /**< a - b */
qcomplex_t qc_mul(qcomplex_t a, qcomplex_t b); /**< a * b */

/**
 * @brief Divide two native double-double complex values.
 * @param[in] a Numerator, passed by value with normalised qfloat components.
 * @param[in] b Denominator, passed by value with normalised qfloat components.
 * @return By-value quotient; a zero denominator yields NaN components. An exact unit numerator uses a
 * scaled reciprocal kernel that avoids intermediate norm overflow and underflow for finite denominators.
 * Other quotients retain native intermediate exponent limits. Result coordinates may underflow to zero
 * or overflow; non-finite arithmetic may produce NaN. Allocates no storage and requires no release.
 * @note Reentrant; retains no pointers and does not change precision or global state.
 */
qcomplex_t qc_div(qcomplex_t a, qcomplex_t b);

qcomplex_t qc_neg(qcomplex_t a);               /**< -a */
qcomplex_t qc_conj(qcomplex_t a);              /**< conjugate(a) */

/** @brief Return the complex conjugate of @p a; this is the long-form alias of qc_conj(). */
qcomplex_t qc_conjugate(qcomplex_t a);
/** @} */

/**
 * @name Magnitude and argument
 * @{
 */
qfloat_t qc_abs(qcomplex_t z); /**< |z| */
qfloat_t qc_arg(qcomplex_t z); /**< arg(z) */
/** @} */

/**
 * @name Polar form
 * @{
 */

/** Construct z = r * exp(i*theta) from polar coordinates. */
qcomplex_t qc_from_polar(qfloat_t r, qfloat_t theta);

/** Decompose z into (r, theta) where r = |z| and theta = arg(z) in (-pi, pi]. */
void qc_to_polar(qcomplex_t z, qfloat_t *r, qfloat_t *theta);
/** @} */

/**
 * @name Elementary functions
 * @{
 */
qcomplex_t qc_exp(qcomplex_t z);               /**< exp(z) */
qcomplex_t qc_log(qcomplex_t z);               /**< log(z) */

/**
 * @brief Return the principal natural logarithm of @p z.
 *
 * This is a shorthand for qc_log().
 *
 * @param z Input value.
 * @return The same value as qc_log(z).
 */
qcomplex_t qc_ln(qcomplex_t z);
qcomplex_t qc_log10(qcomplex_t z);             /**< log10(z) */

/**
 * @brief Return the principal common logarithm of @p z.
 *
 * This is a shorthand for qc_log10().
 *
 * @param z Input value.
 * @return The same value as qc_log10(z).
 */
qcomplex_t qc_lg(qcomplex_t z);
/**
 * @brief Evaluate a principal complex power without discarding fractional exponent components.
 * @param a Base value, passed by value without transferring ownership.
 * @param b Exponent value, passed by value without transferring ownership.
 * @return a^b at fixed double-double precision. Exact real exponents in the native int range use binary powering;
 * other exponents use the principal logarithmic branch. Real bases with larger exactly integral real exponents
 * retain their real branch. Overflow, underflow and ill-conditioning follow the native component operations.
 * No allocation or release is required, and the operation is reentrant.
 */
qcomplex_t qc_pow(qcomplex_t a, qcomplex_t b);

/**
 * @brief Return the principal complex square root using scaled Cartesian arithmetic.
 * @param z Complex input, passed by value without transferring ownership.
 * @return A double-double complex root with non-negative real part. Signed imaginary zero selects the side
 * of the negative-real branch cut. Independent component scaling preserves representable small results for
 * highly unequal input magnitudes; components below the double exponent range underflow to signed zero.
 * Non-finite inputs retain the existing polar-path behaviour. No allocation or release is required, and the
 * operation is reentrant without changing global precision.
 */
qcomplex_t qc_sqrt(qcomplex_t z);

/** @brief Return the single principal cube root of @p z. */
qcomplex_t qc_cubrt(qcomplex_t z);

/** @brief Return the single principal @p n-th root of @p z, where @p n is greater than one. */
qcomplex_t qc_root(qcomplex_t z, unsigned int n);
/** @} */

/**
 * @name Trigonometric functions
 * @{
 */
qcomplex_t qc_sin(qcomplex_t z);                 /**< sin(z) */
qcomplex_t qc_cos(qcomplex_t z);                 /**< cos(z) */
qcomplex_t qc_tan(qcomplex_t z);                 /**< tan(z) */
qcomplex_t qc_sec(qcomplex_t z);                 /**< sec(z) */
qcomplex_t qc_cosec(qcomplex_t z);               /**< cosec(z) */
qcomplex_t qc_cot(qcomplex_t z);                 /**< cot(z) */
qcomplex_t qc_versin(qcomplex_t z);              /**< versin(z) = 1 - cos(z) */
qcomplex_t qc_vercos(qcomplex_t z);              /**< vercos(z) = 1 + cos(z) */
qcomplex_t qc_coversin(qcomplex_t z);            /**< coversin(z) = 1 - sin(z) */
qcomplex_t qc_covercos(qcomplex_t z);            /**< covercos(z) = 1 + sin(z) */
qcomplex_t qc_haversin(qcomplex_t z);            /**< haversin(z) = (1 - cos(z)) / 2 */
qcomplex_t qc_havercos(qcomplex_t z);            /**< havercos(z) = (1 + cos(z)) / 2 */
qcomplex_t qc_hacoversin(qcomplex_t z);          /**< hacoversin(z) = (1 - sin(z)) / 2 */
qcomplex_t qc_hacovercos(qcomplex_t z);          /**< hacovercos(z) = (1 + sin(z)) / 2 */
qcomplex_t qc_asin(qcomplex_t z);                /**< asin(z) */
qcomplex_t qc_acos(qcomplex_t z);                /**< acos(z) */
qcomplex_t qc_atan(qcomplex_t z);                /**< atan(z) */
qcomplex_t qc_asec(qcomplex_t z);                /**< asec(z) */
qcomplex_t qc_acosec(qcomplex_t z);              /**< acosec(z) */
qcomplex_t qc_acot(qcomplex_t z);                /**< acot(z) */
qcomplex_t qc_arcversin(qcomplex_t z);           /**< arcversin(z) = acos(1 - z) */
qcomplex_t qc_arcvercos(qcomplex_t z);           /**< arcvercos(z) = acos(z - 1) */
qcomplex_t qc_arccoversin(qcomplex_t z);         /**< arccoversin(z) = asin(1 - z) */
qcomplex_t qc_arccovercos(qcomplex_t z);         /**< arccovercos(z) = asin(z - 1) */
qcomplex_t qc_archaversin(qcomplex_t z);         /**< archaversin(z) = acos(1 - 2z) */
qcomplex_t qc_archavercos(qcomplex_t z);         /**< archavercos(z) = acos(2z - 1) */
qcomplex_t qc_archacoversin(qcomplex_t z);       /**< archacoversin(z) = asin(1 - 2z) */
qcomplex_t qc_archacovercos(qcomplex_t z);       /**< archacovercos(z) = asin(2z - 1) */
qcomplex_t qc_atan2(qcomplex_t y, qcomplex_t x); /**< atan2(y, x) */
/** @} */

/**
 * @name Hyperbolic functions
 * @{
 */
qcomplex_t qc_sinh(qcomplex_t z);    /**< sinh(z) */
qcomplex_t qc_cosh(qcomplex_t z);    /**< cosh(z) */
qcomplex_t qc_tanh(qcomplex_t z);    /**< tanh(z) */
qcomplex_t qc_sech(qcomplex_t z);    /**< sech(z) */
qcomplex_t qc_cosech(qcomplex_t z);  /**< cosech(z) */
qcomplex_t qc_coth(qcomplex_t z);    /**< coth(z) */
qcomplex_t qc_asinh(qcomplex_t z);   /**< asinh(z) */
qcomplex_t qc_acosh(qcomplex_t z);   /**< acosh(z) */
qcomplex_t qc_atanh(qcomplex_t z);   /**< atanh(z) */
qcomplex_t qc_asech(qcomplex_t z);   /**< asech(z) */
qcomplex_t qc_acosech(qcomplex_t z); /**< acosech(z) */
qcomplex_t qc_acoth(qcomplex_t z);   /**< acoth(z) */
/** @} */

/**
 * @name Special functions
 * @{
 */
/**
 * @brief Evaluate the complex error function at fixed double-double precision.
 * @param[in] z Argument copied by value; real values use the direct qfloat implementation.
 * @return Value requiring no release, or QC_NAN outside the guarded complex range or on unresolved evaluation.
 * Complex modulus above 140 and required work precision above 65536 bits are unsupported. No shared state is used.
 */
qcomplex_t qc_erf(qcomplex_t z);

/**
 * @brief Evaluate the complementary complex error function with cancellation guards.
 * @param[in] z Argument copied by value; real complementary values use qfloat directly.
 * @return Value requiring no release, or QC_NAN on unsupported range or exhausted accuracy guards.
 * The guarded complex range is the same as qc_erf(); no operand ownership or retained pointer is involved.
 */
qcomplex_t qc_erfc(qcomplex_t z);

/**
 * @brief Evaluate inverse erf using checked native iteration for complex arguments.
 * @param[in] z Argument copied by value; real values retain the established qfloat domain and endpoint behaviour.
 * @return Fixed complex value requiring no release, or QC_NAN if iteration or its residual cannot be resolved.
 * Approximate seeds do not determine result precision; temporary native values are released before return.
 */
qcomplex_t qc_erfinv(qcomplex_t z);

/**
 * @brief Evaluate inverse erfc and verify the defining complementary residual.
 * @param[in] z Argument copied by value; real values use the direct qfloat inverse.
 * @return Fixed complex value requiring no release, or QC_NAN on unresolved iteration or unsupported work size.
 * No shared mutable state or operand ownership is transferred.
 */
qcomplex_t qc_erfcinv(qcomplex_t z);
qcomplex_t qc_gamma(qcomplex_t z);                         /**< gamma function */

/**
 * @brief Evaluate the selected inverse of factorial: y >= Gamma(x_min); returns x >= x_min - 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_factorialinv(qcomplex_t y);

/**
 * @brief Evaluate principal Bessel J for complex order and argument with guarded precision.
 * @param[in] order Order copied by value.
 * @param[in] argument Argument copied by value.
 * @return Fixed complex value requiring no release; QC_NAN for unsupported ranges or unresolved cancellation.
 * The negative real axis takes its upper-bank value. Magnitudes above 1000 and work above 65536 bits are unsupported.
 */
qcomplex_t qc_bessel_J(qcomplex_t order, qcomplex_t argument);

/**
 * @brief Evaluate principal complex Lommel s using its convergent power series.
 * @param[in] mu Exponent parameter copied by value.
 * @param[in] nu Order parameter copied by value.
 * @param[in] argument Principal-branch argument copied by value.
 * @return Fixed complex value requiring no release; QC_NAN at poles or exhausted convergence and cancellation guards.
 * Negative real arguments use the upper bank. Argument modulus above 1000 or work above 65536 bits is unsupported.
 */
qcomplex_t qc_lommel_S(qcomplex_t mu, qcomplex_t nu, qcomplex_t argument);

/**
 * @brief Evaluate principal Bessel Y for real or complex order and argument, including Y_0.
 *
 * The negative real axis takes its upper-bank value. Evaluation uses guarded arbitrary precision before
 * rounding to qcomplex. Negative half-integer orders return zero at the origin; other zero limits,
 * unsupported numerical ranges and exhausted guards return NaN. See docs/qcomplex.md.
 * @param[in] order Complex cylinder order, passed by value.
 * @param[in] argument Complex argument on the principal branch, passed by value.
 * @return Fixed-precision complex value requiring no release, or QC_NAN for unsupported inputs or non-convergence.
 */
qcomplex_t qc_bessel_Y(qcomplex_t order, qcomplex_t argument);

/**
 * @brief Evaluate principal modified Bessel K for complex order and non-zero argument.
 * @param[in] order Complex cylinder order, passed by value.
 * @param[in] argument Non-zero complex argument on the principal branch, passed by value.
 * @return Fixed-precision complex value requiring no release, or QC_NAN for unsupported ranges or non-convergence.
 */
qcomplex_t qc_bessel_K(qcomplex_t order, qcomplex_t argument);

/**
 * @brief Evaluate principal modified Bessel I for complex order and argument, including I_0.
 *
 * The negative real axis takes the upper-bank value, and I_-n = I_n for integral n. Input magnitudes
 * above 1000, undefined zero limits and exhausted numerical guards return NaN. See docs/qcomplex.md.
 */
qcomplex_t qc_bessel_I(qcomplex_t order, qcomplex_t argument);

/**
 * @brief Evaluate the principal modified Struve function L_order(argument) for complex order and argument.
 *
 * The negative real axis takes the upper-bank value. Finite inputs with magnitudes at most 1000 are supported;
 * undefined zero limits and exhausted numerical guards return NaN. See docs/qcomplex.md for numerical limits.
 */
qcomplex_t qc_struve_L(qcomplex_t order, qcomplex_t argument);

/**
 * @brief Evaluate principal ordinary Struve H for complex order and argument.
 *
 * Uses the principal power of the original argument; the negative real axis takes the upper-bank value.
 * Input magnitudes above 1000, undefined zero limits and exhausted numerical guards return NaN.
 * See docs/qcomplex.md for numerical limits and exceptional negative half-integer orders.
 */
qcomplex_t qc_struve_H(qcomplex_t order, qcomplex_t argument);
qcomplex_t qc_lgamma(qcomplex_t z);                        /**< log gamma */

/**
 * @brief Evaluate the selected inverse of lgamma: y >= log Gamma(x_min); returns x >= x_min, where digamma(x_min) = 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_lgammainv(qcomplex_t y);

/**
 * @brief Invert log gamma on its decreasing positive branch, returning 0 < x <= x_min.
 * @param y Target passed by value; real targets must be at least log Gamma(x_min).
 * @return By-value double-double complex root, or NaN on a domain, convergence, work-limit or cancellation failure.
 * The selected real branch defines the complex continuation; the input and global precision are unchanged.
 */
qcomplex_t qc_lgammainv_m1(qcomplex_t y);

qcomplex_t qc_digamma(qcomplex_t z);                       /**< digamma */

/**
 * @brief Evaluate the selected inverse of digamma: all finite real y; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_digammainv(qcomplex_t y);

/**
 * @brief Compute the complex q-digamma function.
 *
 * @param q Complex base inside or outside the unit circle; @f$q=1@f$ selects
 *          the ordinary digamma limit.
 * @param z Complex argument away from the poles.
 * @return @f$\psi_q(z)@f$ on the principal branch, or complex NaN where the
 *         defining continuation is unavailable.
 */
qcomplex_t qc_qdigamma(qcomplex_t q, qcomplex_t z);

/**
 * @brief Evaluate MARS's defined Lambert sum, sum (n+z)^weight Li_order(a q^(n+z)), from n=0.
 * @param a Polylogarithm multiplier.
 * @param q Non-zero base, using its principal logarithm.
 * @param z Initial coordinate.
 * @param weight Real integer polynomial weight in [0,64].
 * @param order Real integer polylogarithm order in [-32,32].
 * @param count Real integer term count in [0,100000], or positive infinity.
 * @return Double-double complex value, or NaN at poles, outside supported ranges or on non-convergence.
 * Infinite series require |q|<1. This parameter convention is a MARS definition, not a standard named
 * special function. There is no ownership transfer or shared mutable state.
 */
qcomplex_t qc_lambert_S(qcomplex_t a, qcomplex_t q, qcomplex_t z, qcomplex_t weight,
                       qcomplex_t order, qcomplex_t count);

qcomplex_t qc_trigamma(qcomplex_t z);                      /**< trigamma */

/**
 * @brief Evaluate the selected inverse of trigamma: y > 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_trigammainv(qcomplex_t y);
qcomplex_t qc_tetragamma(qcomplex_t z);                    /**< tetragamma */

/**
 * @brief Evaluate the selected inverse of tetragamma: y < 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_tetragammainv(qcomplex_t y);
qcomplex_t qc_polygamma(unsigned int order, qcomplex_t z); /**< polygamma ψ⁽ⁿ⁾ */

/**
 * @brief Compute the analytically continued Riemann zeta function.
 *
 * @param z Complex argument; z = 1 is the simple pole.
 * @return ζ(z) at double-double complex precision.
 */
qcomplex_t qc_zeta(qcomplex_t z);

/**
 * @brief Evaluate inverse zeta, selecting the first upper preimage outside its real branch.
 * @param y By-value target: real y > 1 returns the real exponent > 1; finite real y <= 1 selects
 * qc_zetainvn(y, 1). Non-real targets retain the existing inverse-germ continuation.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_zetainv(qcomplex_t y);

/**
 * @brief Select a non-real Riemann-zeta preimage by height at a finite target.
 * @param y Finite target, passed by value and unchanged.
 * @param n Non-zero real integral ordinal: positive above the real axis, negative below it.
 * @return By-value complex double-double result with positive real part, following num_zetainvn()'s
 * ordering and resource limits, or NaN on invalid input, unresolved ordering, convergence or cancellation.
 * No ownership transfers and global precision is unchanged; shared coefficient caches are thread-safe.
 */
qcomplex_t qc_zetainvn(qcomplex_t y, qcomplex_t n);

/**
 * @brief Compute the analytically continued Hurwitz zeta function.
 *
 * @param s Complex exponent argument; s = 1 is the simple pole.
 * @param a Complex shift argument on the principal branch.
 * @return ζ(s, a) at double-double complex precision, or NaN where undefined.
 */
qcomplex_t qc_zetah(qcomplex_t s, qcomplex_t a);

/**
 * @brief Recover the positive shift a in Hurwitz zeta on its positive real monotone branch.
 * @param[in] y Positive target value, borrowed and unchanged.
 * @param s Fixed real exponent greater than 1; borrowed and unchanged.
 * @return By-value double-double result, or NaN on invalid arguments, stopped work or failed convergence.
 */
qcomplex_t qc_invzetah_a(qcomplex_t y, qcomplex_t s);

/**
 * @brief Recover the exponent s > 1 in Hurwitz zeta on its positive real monotone branch.
 * @param[in] y Target value; positive, and greater than 1 when the fixed shift is 1.
 * @param a Fixed real shift at least 1; borrowed and unchanged.
 * @return By-value double-double result, or NaN on invalid arguments, stopped work or failed convergence.
 */
qcomplex_t qc_invzetah_s(qcomplex_t y, qcomplex_t a);

/**
 * @brief Compute the first Hurwitz zeta derivative with respect to its exponent.
 *
 * @param s Complex exponent argument; s = 1 is the double pole of the derivative.
 * @param a Complex shift argument on the principal branch.
 * @return ∂ζ(s, a)/∂s at double-double complex precision, or NaN where undefined.
 */
qcomplex_t qc_zatahp(qcomplex_t s, qcomplex_t a);

/**
 * @brief Compute the first derivative of the Riemann zeta function.
 *
 * @param z Complex argument; z = 1 is the double pole of the derivative.
 * @return ζ′(z) at double-double complex precision.
 */
qcomplex_t qc_zetap(qcomplex_t z);

/**
 * @brief Evaluate the selected inverse of zetap: y < 0; returns x > 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_zetapinv(qcomplex_t y);
qcomplex_t qc_dilog(qcomplex_t z);                         /**< dilogarithm Li₂(z) */

/**
 * @brief Evaluate the selected inverse of dilog: y <= pi^2/6; returns x <= 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_diloginv(qcomplex_t y);

/**
 * @brief Evaluate the holomorphic continuation of the integer-order Clausen function.
 *
 * For even orders this is (Li_order(exp(i z)) - Li_order(exp(-i z)))/(2i);
 * for odd orders it is their half-sum, with principal polylogarithms.
 * The branch is holomorphic on 0 < Re z < 2π and on its 2π translates.
 * Nonreal points on Re z = 2kπ are excluded and return NaN. In the central
 * strip Cl₁(z) = -log(2 sin(z/2)) and Cl_order'(z) = (-1)^order Cl_(order-1)(z).
 * Real inputs use the real periodic function, including its endpoint limits.
 * Order two is equivalent to qc_clausen2(z). The C API requires an explicit order;
 * in expression input, clausen(z) instead aliases clausen2(z), and Cl(n,z) selects an order.
 *
 * @param order Positive integer order.
 * @param z Complex angle in radians.
 * @return Cl_order(z), or NaN for order zero, non-finite input or an excluded branch cut.
 */
qcomplex_t qc_clausen(unsigned long order, qcomplex_t z);

/**
 * @brief Evaluate Cl₂ on the branch and domain documented by qc_clausen().
 *
 * Equivalent to qc_clausen(2, z). The expression parser accepts both clausen(z)
 * and clausen2(z) for this order, and Cl(n,z) for the general family.
 * @param z Complex angle in radians.
 * @return The holomorphic Clausen function, agreeing with qf_clausen2() on the real axis.
 */
qcomplex_t qc_clausen2(qcomplex_t z);

/**
 * @brief Evaluate the selected inverse of clausen2: 0 <= y <= Cl2(pi/3); returns x in [0, pi/3].
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_clausen2inv(qcomplex_t y);

/**
 * @brief Compute the order-one polylogarithm Li₁(z).
 *
 * @param z Complex argument.
 * @return Li₁(z) = -log(1-z) on the principal branch.
 */
qcomplex_t qc_polylog1(qcomplex_t z);

/**
 * @brief Evaluate the selected inverse of polylog1: all finite real y; returns x < 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_polylog1inv(qcomplex_t y);
qcomplex_t qc_polylog(qcomplex_t s, qcomplex_t z);         /**< polylogarithm Li_s(z), integer s */

/** Compute the principal Lerch transcendent Phi(z,s,a) where implemented. */
qcomplex_t qc_lerch_phi(qcomplex_t z, qcomplex_t s, qcomplex_t a);

/**
 * @brief Evaluate the harmonic polynomial @f$H_n(z)=\sum_{k=1}^{n}z^k/k@f$.
 *
 * @param degree Non-negative integer degree.
 * @param argument Complex argument.
 * @return The finite logarithmic sum.
 */
qcomplex_t qc_harmonic_poly(unsigned long degree, qcomplex_t argument);

/**
 * @brief Evaluate the first-kind Chebyshev polynomial @f$T_n(z)@f$ by its three-term recurrence.
 * @param[in] degree Non-negative integral polynomial degree.
 * @param[in] argument Complex argument, copied by value.
 * @return Complex polynomial value in qcomplex precision; ordinary NaN and overflow propagation apply.
 * The result owns no storage and requires no release. No shared state is changed.
 */
qcomplex_t qc_chebyshev_Tn(unsigned long degree, qcomplex_t argument);

/**
 * @brief Evaluate the second-kind Chebyshev polynomial @f$U_n(z)@f$ by its three-term recurrence.
 * @param[in] degree Non-negative integral polynomial degree.
 * @param[in] argument Complex argument, copied by value.
 * @return Complex polynomial value in qcomplex precision; ordinary NaN and overflow propagation apply.
 * The result owns no storage and requires no release. No shared state is changed.
 */
qcomplex_t qc_chebyshev_Un(unsigned long degree, qcomplex_t argument);

/**
 * @brief Evaluate the physicists' Hermite polynomial @f$H_n(z)@f$, with @f$H_1(z)=2z@f$.
 * @param[in] degree Non-negative integral polynomial degree.
 * @param[in] argument Complex argument, copied by value.
 * @return Complex polynomial value in qcomplex precision; ordinary NaN and overflow propagation apply.
 * The result owns no storage and requires no release. No shared state is changed.
 */
qcomplex_t qc_hermite_Hn(unsigned long degree, qcomplex_t argument);

/**
 * @brief Evaluate the Appell F1 function in fixed complex precision.
 * @param[in] a Common upper parameter, passed by value.
 * @param[in] b1 Upper parameter associated with x, passed by value.
 * @param[in] b2 Upper parameter associated with y, passed by value.
 * @param[in] c Lower parameter, passed by value; denominator poles are unsupported.
 * @param[in] x First complex argument in the supported convergence region.
 * @param[in] y Second complex argument in the supported convergence region.
 * @return Complex value requiring no release, or QC_NAN for invalid parameters or non-convergence.
 */
qcomplex_t qc_appell_F1(qcomplex_t a, qcomplex_t b1, qcomplex_t b2, qcomplex_t c, qcomplex_t x, qcomplex_t y);

/**
 * @brief Evaluate Appell F₂(a; b1, b2; c1, c2; x, y).
 * @details Uses the defining series for |x| + |y| < 1; finite terminating numerator polynomials
 * are also supported outside that region. Denominator poles, exhausted numerical budgets and unsupported
 * analytic continuation return the native NaN value. Independent calls are thread-safe.
 * @param[in] a Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] x Borrowed series variable, passed by value and never modified.
 * @param[in] y Borrowed series variable, passed by value and never modified.
 * @return Fixed-precision result owning no separate storage; no release is required.
 */
qcomplex_t qc_appell_F2(qcomplex_t a, qcomplex_t b1, qcomplex_t b2, qcomplex_t c1, qcomplex_t c2, qcomplex_t x, qcomplex_t y);

/**
 * @brief Evaluate Appell F₃(a1, a2; b1, b2; c; x, y).
 * @details Uses the defining series for max(|x|, |y|) < 1; finite terminating numerator polynomials
 * are also supported outside that region. Denominator poles, exhausted numerical budgets and unsupported
 * analytic continuation return the native NaN value. Independent calls are thread-safe.
 * @param[in] a1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] a2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] x Borrowed series variable, passed by value and never modified.
 * @param[in] y Borrowed series variable, passed by value and never modified.
 * @return Fixed-precision result owning no separate storage; no release is required.
 */
qcomplex_t qc_appell_F3(qcomplex_t a1, qcomplex_t a2, qcomplex_t b1, qcomplex_t b2, qcomplex_t c, qcomplex_t x, qcomplex_t y);

/**
 * @brief Evaluate Appell F₄(a, b; c1, c2; x, y).
 * @details Uses the defining series for sqrt(|x|) + sqrt(|y|) < 1; finite terminating numerator polynomials
 * are also supported outside that region. Denominator poles, exhausted numerical budgets and unsupported
 * analytic continuation return the native NaN value. Independent calls are thread-safe.
 * @param[in] a Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] x Borrowed series variable, passed by value and never modified.
 * @param[in] y Borrowed series variable, passed by value and never modified.
 * @return Fixed-precision result owning no separate storage; no release is required.
 */
qcomplex_t qc_appell_F4(qcomplex_t a, qcomplex_t b, qcomplex_t c1, qcomplex_t c2, qcomplex_t x, qcomplex_t y);

/**
 * @brief Evaluate the Lauricella F_D series in fixed complex precision.
 * @param[in] a Common upper parameter, passed by value.
 * @param[in] b Borrowed array of variable_count upper parameters; valid during the call.
 * @param[in] c Lower parameter, passed by value; denominator poles are unsupported.
 * @param[in] x Borrowed array of variable_count complex arguments in the supported convergence region.
 * @param[in] variable_count Number of entries in each array.
 * @return Complex value requiring no release, or QC_NAN for invalid parameters or non-convergence.
 * Array storage is neither retained nor modified.
 */
qcomplex_t qc_lauricella_F(qcomplex_t a, const qcomplex_t *b, qcomplex_t c, const qcomplex_t *x,
                         size_t variable_count);
qcomplex_t qc_hypergeometric_pFq(const qcomplex_t *upper, size_t upper_count, const qcomplex_t *lower,
                                 size_t lower_count, qcomplex_t argument); /**< Generalised hypergeometric pFq */
qcomplex_t qc_legendre_chi(qcomplex_t s, qcomplex_t z);                    /**< Legendre chi chi_s(z), integer s */
/**
 * @brief Invert gamma on the increasing positive branch and its checked complex continuation.
 * @param z Target, passed by value; real targets must be at least gamma's positive minimum.
 * @return Double-double complex root, or NaN for an invalid domain or failed convergence.
 * qc_gammainv(1) returns 2; qc_gammainv_m1() selects the smaller positive branch.
 */
qcomplex_t qc_gammainv(qcomplex_t z);

/**
 * @brief Invert gamma on its decreasing positive branch, returning 0 < x <= x_min.
 * @param y Target passed by value; real targets must be at least Gamma(x_min).
 * @return By-value double-double complex root, or NaN on a domain, convergence, work-limit or cancellation failure.
 * The selected real branch defines the complex continuation; the input and global precision are unchanged.
 */
qcomplex_t qc_gammainv_m1(qcomplex_t y);
qcomplex_t qc_beta(qcomplex_t a, qcomplex_t b);                            /**< beta function */
qcomplex_t qc_logbeta(qcomplex_t a, qcomplex_t b);                         /**< log beta */
/**
 * @brief Evaluate a generalised complex binomial coefficient at fixed double-double precision.
 * @param a Upper argument, passed by value, including fractional and negative real arguments.
 * @param b Lower argument, passed by value. Bounded real integer orders use the falling product;
 * negative integer orders return zero for finite a. Other orders use gamma continuation.
 * @return Coefficient by value, or NaN at unsupported gamma poles. No allocation or release is required.
 * Independent calls are reentrant and leave the supplied arguments unchanged.
 */
qcomplex_t qc_binomial(qcomplex_t a, qcomplex_t b);
qcomplex_t qc_beta_pdf(qcomplex_t x, qcomplex_t a, qcomplex_t b);          /**< beta PDF */
qcomplex_t qc_logbeta_pdf(qcomplex_t x, qcomplex_t a, qcomplex_t b);       /**< log beta PDF */
qcomplex_t qc_normal_pdf(qcomplex_t z);                                    /**< normal PDF */

/**
 * @brief Evaluate the selected inverse of normal_pdf: 0 < y <= 1/sqrt(2*pi); returns the non-negative x.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_normal_pdfinv(qcomplex_t y);
/**
 * @brief Evaluate the Gaussian cumulative distribution without cancelling the negative tail.
 * @param z Complex argument copied by value; real values use the qfloat implementation.
 * @return Fixed complex value requiring no release, or QC_NAN on an exhausted error-function guard.
 * The complex range is inherited from qc_erfc(); no caller-owned storage is retained or modified.
 */
qcomplex_t qc_normal_cdf(qcomplex_t z);
qcomplex_t qc_normal_logpdf(qcomplex_t z);                                 /**< normal log PDF */

/**
 * @brief Evaluate the selected inverse of normal_logpdf: y <= -log(2*pi)/2; returns the non-negative x.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_normal_logpdfinv(qcomplex_t y);
/**
 * @brief Evaluate an integer branch of complex Lambert W.
 * @param[in] branch Integer branch selector.
 * @param[in] z Complex argument, passed by value.
 * @return Fixed-precision complex value requiring no release, or QC_NAN on non-convergence.
 */
qcomplex_t qc_lambert_Wn(int branch, qcomplex_t z);

/**
 * @brief Evaluate the minus-one branch of complex Lambert W.
 * @param[in] z Complex argument, passed by value.
 * @return Fixed-precision complex value requiring no release, or QC_NAN on non-convergence.
 */
qcomplex_t qc_lambert_Wm1(qcomplex_t z);
qcomplex_t qc_productlog(qcomplex_t z);                   /**< product log (Lambert W principal branch) */
qcomplex_t qc_gammainc_lower(qcomplex_t s, qcomplex_t x); /**< lower incomplete gamma */
qcomplex_t qc_gammainc_upper(qcomplex_t s, qcomplex_t x); /**< upper incomplete gamma */
qcomplex_t qc_gammainc_P(qcomplex_t s, qcomplex_t x);     /**< regularised lower gamma */
qcomplex_t qc_gammainc_Q(qcomplex_t s, qcomplex_t x);     /**< regularised upper gamma */
qcomplex_t qc_Ei(qcomplex_t z);                           /**< exponential integral Ei */

/**
 * @brief Evaluate the selected inverse of Ei: all finite real y; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_invEi(qcomplex_t y);
qcomplex_t qc_Li(qcomplex_t z);                           /**< logarithmic integral Li */

/**
 * @brief Evaluate the selected inverse of Li: all finite real y; returns x > 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_invLi(qcomplex_t y);
qcomplex_t qc_E1(qcomplex_t z);                           /**< exponential integral E1 */

/**
 * @brief Evaluate the selected inverse of E1: y > 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_invE1(qcomplex_t y);
/** @} */

/**
 * @name Utility
 * @{
 */
qcomplex_t qc_ldexp(qcomplex_t z, int k);        /**< z * 2^k */
qcomplex_t qc_floor(qcomplex_t z);               /**< floor(z) */

/** @brief Round each component to the nearest integer, with exact halves away from zero. */
qcomplex_t qc_round(qcomplex_t z);

/** Round each component to n decimal places, with halves away from zero. */
qcomplex_t qc_roundn(qcomplex_t z, int n);

/** Round each component to n significant decimal digits; zero digits returns NaN components. */
qcomplex_t qc_rounds(qcomplex_t z, unsigned int n);

/**
 * @brief Return the direction of a complex number, with zero mapped to zero.
 * @param argument Complex value to normalise; the input is passed by value.
 * @return argument/abs(argument) for finite nonzero inputs, or zero for either signed zero.
 * Purely real inputs, including signed infinities, return real -1, zero or +1. NaN inputs and non-real
 * infinities return complex NaN. Scaling avoids overflow in the intermediate magnitude.
 */
qcomplex_t qc_sgn(qcomplex_t argument);

/** @brief Unit step, with value one half at zero; non-real inputs are undefined. */
qcomplex_t qc_step(qcomplex_t argument);

/** @brief Unit-width rectangular pulse, with half-height endpoints. */
qcomplex_t qc_rect(qcomplex_t argument);

/** @brief Unit-height triangular pulse supported on the interval [-1, 1]. */
qcomplex_t qc_tri(qcomplex_t argument);

/** @brief Even unit-radius aperture profile, with half-height endpoints. */
qcomplex_t qc_circ(qcomplex_t argument);

/** @brief Normalised sinc sin(pi*x)/(pi*x), continued by one at zero. */
qcomplex_t qc_sinc(qcomplex_t argument);

/**
 * @brief Evaluate the selected inverse of sinc: 0 <= y <= 1; returns x in [0, 1] for sin(pi*x)/(pi*x).
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qcomplex_t qc_invsinc(qcomplex_t y);
qcomplex_t qc_hypot(qcomplex_t x, qcomplex_t y); /**< sqrt(|x|^2 + |y|^2) */
/** @} */

/**
 * @name Comparison
 * @{
 */
bool qc_eq(qcomplex_t a, qcomplex_t b); /**< a == b */
bool qc_isnan(qcomplex_t z);            /**< isnan(z) */
bool qc_isinf(qcomplex_t z);            /**< isinf(z) */
bool qc_isposinf(qcomplex_t z);         /**< isposinf(z) */
bool qc_isneginf(qcomplex_t z);         /**< isneginf(z) */
/** @} */

/**
 * @brief Convert qcomplex_t to a newly allocated string.
 * @param z Complex number.
 * @return  Newly allocated string, or NULL on allocation failure.
 */
string_t *qc_to_string(qcomplex_t z);

/**
 * @brief Convert qcomplex_t to a newly allocated string.
 *
 * Preferred spelling for string_t-returning APIs. qc_to_string() is retained
 * as a convenience alias.
 *
 * @param z Complex number.
 * @return  Newly allocated string, or NULL on allocation failure.
 */
string_t *qc_to_text(qcomplex_t z);

/**
 * @brief Parse qcomplex_t from string.
 * @param s Input string (e.g. "3 + 4i", "2e-5 - 1.2e3i", "5i", "7", etc.)
 * @return Parsed qcomplex_t (NaN if parsing fails)
 */
qcomplex_t qc_from_string(const char *s);

/**
 * @brief Parse qcomplex_t from text.
 *
 * This is the string_t-based parser. qc_from_string() is the convenience
 * wrapper for callers with ordinary C string literals.
 *
 * @param text Input text.
 * @return Parsed qcomplex_t (NaN if parsing fails).
 */
qcomplex_t qc_from_text(const string_t *text);

/**
 * @brief Internal printf-style formatter with full qcomplex_t and qfloat_t support.
 *
 * qc_vsprintf handles all standard printf specifiers plus:
 *
 *   - %z : fixed-decimal complex  — formats as "a + bi" or "a - bi" using %q per part
 *   - %Z : scientific complex     — formats as "a + bi" or "a - bi" using %Q per part
 *   - %q : fixed-decimal qfloat_t  (same as qf_vsprintf)
 *   - %Q : scientific qfloat_t    (same as qf_vsprintf)
 *
 * Flags (+, space, -, 0, #), width, and precision are fully supported.
 * For %z/%Z, precision controls decimal places on each component; width
 * and alignment flags apply to the assembled "a ± bi" string.
 *
 * IMPORTANT: qcomplex_t and qfloat_t arguments are passed BY VALUE.
 *
 *     qcomplex_t z = qc_make(qf_from_double(3.0), qf_from_double(4.0));
 *     qc_printf("%z\n", z);          yields "3 + 4i"
 *     qc_printf("%.4z\n", z);        yields "3.0000 + 4.0000i"
 *     qc_printf("%Z\n", z);          yields "3e+0 + 4e+0i"
 *
 * @param out      Output buffer (NULL for dry-run count).
 * @param out_size Size of output buffer.
 * @param fmt      Format string.
 * @param ap       Variadic argument list.
 * @return Number of characters written (excluding null terminator).
 */
int qc_vsprintf(char *out, size_t out_size, const char *fmt, va_list ap);

/**
 * @brief Format text into a new string_t with full qcomplex_t support.
 *
 * This is the string-owning counterpart to qc_vsprintf(). The caller owns the
 * returned string and must release it with string_free().
 *
 * @param fmt  Format string.
 * @param ap   Variadic argument list.
 * @return     Newly allocated formatted string, or NULL on error.
 */
string_t *qc_vsprintf_text(const char *fmt, va_list ap);

/**
 * @brief printf-style formatter with full qcomplex_t and qfloat_t support.
 *
 * Extends snprintf() with %z, %Z (qcomplex_t) and %q, %Q (qfloat_t).
 * All other specifiers behave exactly like snprintf().
 *
 * @param out      Output buffer.
 * @param out_size Size of output buffer.
 * @param fmt      Format string.
 * @param ...      Additional arguments.
 * @return Number of characters written (excluding null terminator).
 */
int qc_sprintf(char *out, size_t out_size, const char *fmt, ...);

/**
 * @brief Format text into a new string_t with full qcomplex_t support.
 *
 * This is the string-owning counterpart to qc_sprintf(). The caller owns the
 * returned string and must release it with string_free().
 *
 * @param fmt  Format string.
 * @param ...  Additional arguments.
 * @return     Newly allocated formatted string, or NULL on error.
 */
string_t *qc_sprintf_text(const char *fmt, ...);

/**
 * @brief printf to stdout with full qcomplex_t and qfloat_t support.
 *
 * Extends printf() with %z, %Z (qcomplex_t) and %q, %Q (qfloat_t).
 * All other specifiers behave exactly like printf().
 *
 * @param fmt Format string.
 * @param ... Additional arguments.
 * @return Number of characters written.
 * @deprecated Use fmt_print() with FMT() bindings; retained for compatibility.
 */
int qc_printf(const char *fmt, ...) MARS_DEPRECATED("Use fmt_print() with FMT() bindings instead.");

/**
 * @brief Copy native complex components into a typed formatting binding.
 * @param value Copied scalar; both coordinates retain their native precision.
 * @return Allocation-free descriptor requiring no release.
 * @note Including this header enables FMT() selection. Capturing cannot fail
 * or change formatting diagnostics. Native presentations and their validation are owned by this module.
 */
fmt_arg_t fmt_arg_qcomplex(qcomplex_t value);

#undef MARS_FMT_SELECT_QC_
/** @brief Enable this module's constructor in FMT() without changing other type associations. */
#define MARS_FMT_SELECT_QC_(value, next) _Generic((value), qcomplex_t: fmt_arg_qcomplex, default: next)

#endif /* MARS_QCOMPLEX_H */
