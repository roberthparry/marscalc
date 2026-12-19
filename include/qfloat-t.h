/**
 * @file qfloat-t.h
 * @brief Double-double precision floating‑point type (≈106 bits, ~32 decimal digits).
 *
 * Use qfloat_t for real numerical calculations needing more precision than a single
 * double while retaining a fixed-size, by-value representation. The module provides
 * arithmetic, comparisons, conversions, full-width uniform random sampling and mathematical functions over this type.
 * Special-function inverses retain double-double inputs and use guarded work on documented real branches.
 * Gamma and log gamma include indexed increasing and decreasing positive inverse branches.
 * Basic construction and arithmetic have an independent binary64/libm implementation; higher
 * numerical families may use the general number layer as documented in the module guide.
 *
 * This is fixed double-double arithmetic, not arbitrary-precision or exact rational
 * arithmetic. Use number_t when a calculation needs those facilities, or qcomplex_t
 * for complex values built from qfloat_t components. Representation precision does
 * not guarantee the same number of accurate digits for ill-conditioned operations.
 *
 * This module implements a "double‑double" floating‑point number, represented as
 * the unevaluated sum of two IEEE‑754 doubles:
 *
 *      x = hi + lo
 *
 * where:
 *   - `hi` stores the leading 53 bits of precision
 *   - `lo` stores the trailing error term
 *
 * Together they provide ~106 bits of precision (about 31–32 decimal digits).
 *
 * The implementation follows classic algorithms from:
 *   - Dekker (1971)
 *   - Knuth, TAOCP Vol. 2
 *   - Bailey et al., QD Library
 *
 * All operations maintain the invariant:
 *
 *      |lo| <= 0.5 * ulp(hi)
 *
 * ensuring a unique, normalised representation.
 *
 * Including this header also enables FMT() selection through the module-owned fmt_arg_qfloat() adapter.
 */

#ifndef MARS_QFLOAT_H
#define MARS_QFLOAT_H

#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stddef.h>

#include "attributes-t.h"
#include "format-t.h"

typedef struct _string_t string_t;

/**
 * @struct qfloat_t
 * @brief Double-double precision floating-point number.
 *
 * A qfloat_t stores a number as:
 *
 *      value = hi + lo
 *
 * where `hi` contains the main value and `lo` contains the residual error.
 * This representation yields approximately 106 bits of precision.
 */
typedef struct {
    double hi; /**< Leading part (most significant 53 bits). */
    double lo; /**< Trailing part (error term, ~53 bits).    */
} qfloat_t;

#ifndef QF_SPLIT
#define QF_SPLIT 134217729.0
#endif

/** @brief Store the rounded sum of two doubles in @p s and its rounding residual in @p e. */
void qf_inline_two_sum(double a, double b, double *s, double *e);

/** @brief Store the sum and rounding residual, assuming the magnitude of @p a is at least that of @p b. */
void qf_inline_quick_two_sum(double a, double b, double *s, double *e);

/** @brief Renormalise a leading component and a smaller residual into a double-double value. */
qfloat_t qf_inline_renorm(double hi, double lo);

/* -------------------------------------------------------------------------
   Constants
   ------------------------------------------------------------------------- */

/** @brief Zero */
extern const qfloat_t QF_ZERO;

/** @brief One */
extern const qfloat_t QF_ONE;

/** @brief Negative one */
extern const qfloat_t QF_NEG_ONE;

/** @brief One half */
extern const qfloat_t QF_HALF;

/** @brief Two */
extern const qfloat_t QF_TWO;

/** @brief Ten */
extern const qfloat_t QF_TEN;

/** @brief NaN */
extern const qfloat_t QF_NAN;

/** @brief +∞ */
extern const qfloat_t QF_INF;

/** @brief -∞ */
extern const qfloat_t QF_NINF;

/** @brief Maximum possible qfloat_t value */
extern const qfloat_t QF_MAX;

/** @brief PI */
extern const qfloat_t QF_PI;

/** @brief 2*PI */
extern const qfloat_t QF_2PI;

/** @brief PI/2 */
extern const qfloat_t QF_PI_2;

/** @brief -PI/2 */
extern const qfloat_t QF_NEG_PI_2;

/** @brief PI/4 */
extern const qfloat_t QF_PI_4;

/** @brief 3*PI/4 */
extern const qfloat_t QF_3PI_4;

/** @brief PI/6 */
extern const qfloat_t QF_PI_6;

/** @brief PI/3 */
extern const qfloat_t QF_PI_3;

/** @brief 2/PI */
extern const qfloat_t QF_2_PI;

/** @brief e */
extern const qfloat_t QF_E;

/** @brief 1/e */
extern const qfloat_t QF_INV_E;

/** @brief -1/e */
extern const qfloat_t QF_NEG_INV_E;

/** @brief ln(2) */
extern const qfloat_t QF_LN2;

/** @brief ln(10) */
extern const qfloat_t QF_LN10;

/** @brief 1/ln(2) */
extern const qfloat_t QF_INVLN2;

/** @brief sqrt(0.5) */
extern const qfloat_t QF_SQRT_HALF;

/** @brief sqrt(2) */
extern const qfloat_t QF_SQRT2;

/** @brief sqrt(3) */
extern const qfloat_t QF_SQRT3;

/** @brief sqrt(2)/2 */
extern const qfloat_t QF_SQRT2_OVER_TWO;

/** @brief sqrt(3)/2 */
extern const qfloat_t QF_SQRT3_OVER_TWO;

/** @brief sqrt(2π) */
extern const qfloat_t QF_SQRT_2PI;

/** @brief sqrt(π) */
extern const qfloat_t QF_SQRT_PI;

/** @brief sqrt(π/2) */
extern const qfloat_t QF_SQRT_PI_OVER_TWO;

/** @brief sqrt(1/π) */
extern const qfloat_t QF_SQRT1ONPI;

/** @brief 2*sqrt(1/π) */
extern const qfloat_t QF_2_SQRTPI;

/** @brief -2*sqrt(1/π) */
extern const qfloat_t QF_NEG_TWO_OVER_SQRT_PI;

/** @brief 1/sqrt(2π) */
extern const qfloat_t QF_INV_SQRT_2PI;

/** @brief ln(sqrt(2π)) */
extern const qfloat_t QF_LOG_SQRT_2PI;

/** @brief ln(2π) */
extern const qfloat_t QF_LN_2PI;

/** @brief Euler–Mascheroni constant γ */
extern const qfloat_t QF_EULER_MASCHERONI;

/** @brief Golden ratio φ */
extern const qfloat_t QF_PHI;

/** @brief π² */
extern const qfloat_t QF_PI_SQUARED;

/** @brief (2π)³ */
extern const qfloat_t QF_2PI_CUBED;

/** @brief 3/2 */
extern const qfloat_t QF_ONE_AND_HALF;

/** @brief 1/3 */
extern const qfloat_t QF_ONE_THIRD;

/** @brief 1/4 */
extern const qfloat_t QF_QUARTER;

/** @brief 1/6 */
extern const qfloat_t QF_ONE_SIXTH;

/** @brief 1/8 */
extern const qfloat_t QF_ONE_EIGHTH;

/** @brief 1/10 */
extern const qfloat_t QF_ONE_TENTH;

/* -------------------------------------------------------------------------
   Constructors and conversions
   ------------------------------------------------------------------------- */

/**
 * @brief Construct a qfloat_t from a double.
 *
 * The result is exact because `hi = x` and `lo = 0`.
 *
 * @param x Input double.
 * @return qfloat_t representing x exactly.
 */
qfloat_t qf_from_double(double x);

/**
 * @brief Draw a uniformly distributed double-double value in [0, 1).
 * @return An exact multiple of 2^-106, selected using 106 independent random bits, or QF_NAN if
 * the random source cannot be initialised. Zero is included and one is excluded, even when hi rounds to one.
 * @note Uses the automatically seeded libsodium random source; no srand() call or caller-owned state is needed.
 * Independent calls are thread-safe with the default source. The by-value result requires no release.
 * The configured number_t precision does not change this fixed 106-bit sampling grid.
 */
qfloat_t qf_rand(void);

/**
 * @brief Convert a qfloat_t to a double.
 *
 * Returns `hi + lo`, rounded to nearest double.
 *
 * @param x Input qfloat_t.
 * @return Nearest double approximation.
 */
double qf_to_double(qfloat_t x);

/**
 * @brief Parse a decimal string into a qfloat_t.
 *
 * Supported formats:
 *   - integer and fractional parts
 *   - optional leading sign
 *   - scientific notation (`e` or `E`)
 *
 * Parsing is performed using exact decimal accumulation and exponentiation
 * by squaring, ensuring full double‑double precision.
 *
 * @param s Null‑terminated decimal string.
 * @return Parsed qfloat_t value.
 */
qfloat_t qf_from_string(const char *s);

/**
 * @brief Parse text into a qfloat_t.
 *
 * This is the string_t-based parser. qf_from_string() is the convenience
 * wrapper for callers with ordinary C string literals.
 *
 * @param text Input text.
 * @return Parsed qfloat_t value.
 */
qfloat_t qf_from_text(const string_t *text);

/**
 * @brief Convert a qfloat_t to normalised scientific notation.
 *
 * Produces exactly 32 significant digits in the form:
 *
 *      ±d.dddddddddddddddddddddddddddddd e±NN
 *
 * where the mantissa is in [1,10).
 *
 * @param x Input qfloat_t.
 * @return  Newly allocated string, or NULL on allocation failure.
 */
string_t *qf_to_text(qfloat_t x);

/**
 * @brief Convert a qfloat_t to normalised scientific notation.
 *
 * Convenience alias for qf_to_text(). The caller owns the returned string and
 * must release it with string_free().
 *
 * @param x Input qfloat_t.
 * @return  Newly allocated string, or NULL on allocation failure.
 */
string_t *qf_to_string(qfloat_t x);

/**
 * @brief Returns the absolute value of a qfloat_t (Windel's algorithm).
 *
 * @param x Input qfloat_t.
 * @return Absolute value of `x`.
 */
qfloat_t qf_abs(qfloat_t x);

/**
 * @param x Input qfloat_t.
 * @return -x (double-double precision).
 */
qfloat_t qf_neg(qfloat_t x);

/**
 * @brief Returns true if `a == b`.
 *
 * @param a Input qfloat_t.
 * @param b Input qfloat_t.
 * @return True if `a == b`.
 */
bool qf_eq(qfloat_t a, qfloat_t b);

/**
 * @brief Returns true if `a < b`.
 *
 * @param a Input qfloat_t.
 * @param b Input qfloat_t.
 * @return True if `a < b`.
 */
bool qf_lt(qfloat_t a, qfloat_t b);

/**
 * @brief Returns true if `a <= b`.
 *
 * @param a Input qfloat_t.
 * @param b Input qfloat_t.
 * @return True if `a <= b`.
 */
bool qf_le(qfloat_t a, qfloat_t b);

/**
 * @brief Returns true if `a > b`.
 *
 * @param a Input qfloat_t.
 * @param b Input qfloat_t.
 * @return True if `a > b`.
 */
bool qf_gt(qfloat_t a, qfloat_t b);

/**
 * @brief  Returns true if `a >= b`.
 *
 * @param a Input qfloat_t.
 * @param b Input qfloat_t.
 * @return True if `a >= b`.
 */
bool qf_ge(qfloat_t a, qfloat_t b);

/**
 * @brief Compares two qfloat_t values.
 *
 * @param a Input qfloat_t.
 * @param b Input qfloat_t.
 * @return -1 if `a < b`, 0 if `a == b`, 1 if `a > b`.
 */
int qf_cmp(qfloat_t a, qfloat_t b);

/**
 * @brief Returns the sign bit of a qfloat_t.
 *
 * @param x Input qfloat_t.
 * @return Sign bit of `x`.
 */
int qf_signbit(qfloat_t x);

/**
 * @brief Returns the base-2 exponent of a finite nonzero qfloat_t.
 *
 * This is analogous to `ilogb()` for qfloat_t values. For zero, NaN, and
 * infinities, this function returns 0.
 *
 * @param x Input qfloat_t.
 * @return Unbiased base-2 exponent, or 0 for zero/non-finite inputs.
 */
long qf_get_exponent2(qfloat_t x);

/**
 * @brief Square a normalised double-double value using a fused leading-product residual.
 * @param x Input value, passed by value without transferring ownership.
 * @return The square at double-double precision, including the low-component square. Overflow and underflow
 * follow the stored double components; the result is not an exact rational product. No allocation or release
 * is required. The operation is reentrant and does not change global precision.
 */
qfloat_t qf_sqr(qfloat_t x);

/**
 * @brief Returns the floor of a qfloat_t.
 *
 * @param x Input qfloat_t.
 * @return Floor of `x`.
 */
qfloat_t qf_floor(qfloat_t x);

/** @brief Round to the nearest integer, with exact halves away from zero; preserve non-finite inputs. */
qfloat_t qf_round(qfloat_t x);

/** Round to n decimal places, with halves away from zero; negative n rounds to powers of ten. */
qfloat_t qf_roundn(qfloat_t x, int n);

/** Round to n significant decimal digits, with halves away from zero; zero digits returns NaN. */
qfloat_t qf_rounds(qfloat_t x, unsigned int n);

/**
 * @brief Real signum: -1 for negative arguments, zero at either signed zero, and +1 for positive arguments.
 * @param argument Real input, including either infinity.
 * @return The sign of the argument, or NaN when the argument is NaN.
 */
qfloat_t qf_sgn(qfloat_t argument);

/** @brief Unit step, with value one half at zero; non-real inputs are undefined. */
qfloat_t qf_step(qfloat_t argument);

/** @brief Unit-width rectangular pulse, with half-height endpoints. */
qfloat_t qf_rect(qfloat_t argument);

/** @brief Unit-height triangular pulse supported on the interval [-1, 1]. */
qfloat_t qf_tri(qfloat_t argument);

/** @brief Even unit-radius aperture profile, with half-height endpoints. */
qfloat_t qf_circ(qfloat_t argument);

/** @brief Normalised sinc sin(pi*x)/(pi*x), continued by one at zero. */
qfloat_t qf_sinc(qfloat_t argument);

/**
 * @brief Evaluate the selected inverse of sinc: 0 <= y <= 1; returns x in [0, 1] for sin(pi*x)/(pi*x).
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_invsinc(qfloat_t y);

/**
 * @brief Multiply a qfloat_t by a power of 10.
 *
 * @param x   Input qfloat_t.
 * @param k   Power of 10 to multiply by.
 * @return `x * 10^k` exactly.
 */
qfloat_t qf_mul_pow10(qfloat_t x, int k);

/**
 * @brief Internal printf‑style formatter with full qfloat_t support.
 *
 * qf_vsprintf implements the %q and %Q format specifiers for qfloat_t values.
 *
 * IMPORTANT:
 *   qfloat_t arguments to %q and %Q are passed BY VALUE through the variadic
 *   argument list. Callers of qf_sprintf() and qf_printf() should therefore
 *   pass qfloat_t directly, not qfloat_t*.
 *
 *       qfloat_t x = qf_from_double(3.14);
 *       qf_printf("x = %q\n", x);   valid usage
 *
 * Supported qfloat_t‑specific format specifiers:
 *   - %Q : scientific notation (uppercase exponent)
 *   - %q : fixed‑format decimal with fallback to scientific
 *
 * All non‑qfloat_t specifiers are delegated to snprintf().
 *
 * @param out       Output buffer.
 * @param out_size  Size of output buffer.
 * @param fmt       Format string.
 * @param ap        Variadic argument list.
 * @return Number of characters written (excluding null terminator).
 */
int qf_vsprintf(char *out, size_t out_size, const char *fmt, va_list ap);

/**
 * @brief Format text into a new string_t with full qfloat_t support.
 *
 * This is the string-owning counterpart to qf_vsprintf(). The caller owns the
 * returned string and must release it with string_free().
 *
 * @param fmt  Format string.
 * @param ap   Variadic argument list.
 * @return     Newly allocated formatted string, or NULL on error.
 */
string_t *qf_vsprintf_text(const char *fmt, va_list ap);

/**
 * @brief Print formatted text with full qfloat_t support.
 *
 * qf_sprintf extends snprintf() with two qfloat_t‑specific format specifiers:
 *
 *   - %Q : scientific notation (uppercase exponent)
 *   - %q : fixed‑format decimal with fallback to scientific
 *
 * IMPORTANT:
 *   qfloat_t arguments to %q and %Q MUST be passed by value.
 *
 *       qfloat_t x = qf_from_double(3.14);
 *       qf_sprintf(buf, n, "x = %q", x);   valid usage
 *
 * All non‑qfloat_t specifiers behave exactly like snprintf().
 *
 * @param out       Output buffer.
 * @param out_size  Size of output buffer.
 * @param fmt       Format string.
 * @param ...       Additional arguments.
 * @return Number of characters written (excluding null terminator).
 */
int qf_sprintf(char *out, size_t out_size, const char *fmt, ...);

/**
 * @brief Format text into a new string_t with full qfloat_t support.
 *
 * This is the string-owning counterpart to qf_sprintf(). The caller owns the
 * returned string and must release it with string_free().
 *
 * @param fmt  Format string.
 * @param ...  Additional arguments.
 * @return     Newly allocated formatted string, or NULL on error.
 */
string_t *qf_sprintf_text(const char *fmt, ...);

/**
 * @brief Print formatted text with full qfloat_t support.
 *
 * qf_printf behaves like printf(), but adds support for:
 *
 *   - %Q : scientific notation (uppercase exponent)
 *   - %q : fixed‑format decimal with fallback to scientific
 *
 * IMPORTANT:
 *   qfloat_t arguments to %q and %Q MUST be passed by value.
 *
 *       qfloat_t x = qf_from_double(3.14159);
 *       qf_printf("x = %Q\n", x);   valid usage
 *
 * All other format specifiers behave exactly like printf().
 *
 * @param fmt Format string.
 * @param ... Additional arguments.
 * @return Number of characters written.
 * @deprecated Use fmt_print() with FMT() bindings; retained for compatibility.
 */
int qf_printf(const char *fmt, ...) MARS_DEPRECATED("Use fmt_print() with FMT() bindings instead.");

/* -------------------------------------------------------------------------
   Basic arithmetic
   ------------------------------------------------------------------------- */

/**
 * @brief Add two qfloat_t values.
 *
 * Uses error-free transformations (TwoSum + renormalisation).
 *
 * @param a First operand.
 * @param b Second operand.
 * @return a + b (double‑double precision).
 */
qfloat_t qf_add(qfloat_t a, qfloat_t b);

/**
 * @brief Add a double to a qfloat_t.
 *
 * @param x qfloat_t value.
 * @param y double value.
 * @return x + y (double‑double precision).
 */
qfloat_t qf_add_double(qfloat_t x, double y);

/**
 * @brief Subtract two qfloat_t values.
 *
 * @param a Minuend.
 * @param b Subtrahend.
 * @return a - b (double‑double precision).
 */
qfloat_t qf_sub(qfloat_t a, qfloat_t b);

/**
 * @brief Multiply two qfloat_t values.
 *
 * A fused multiply-add recovers the leading product's residual, followed by both cross products and the
 * low-component product. This avoids an intermediate operand-splitting overflow for finite products.
 *
 * @param a First normalised operand, passed by value without transferring ownership.
 * @param b Second normalised operand, passed by value without transferring ownership.
 * @return a * b at double-double precision, subject to the stored doubles' overflow and underflow. No allocation
 * or release is required; the operation is reentrant and does not change global precision.
 */
qfloat_t qf_mul(qfloat_t a, qfloat_t b);

/**
 * @brief Multiply a qfloat_t by a double.
 *
 * @param x Normalised input value, passed by value without transferring ownership.
 * @param a Native double multiplier.
 * @return x * a at double-double precision using a fused leading-product residual, subject to the stored
 * doubles' overflow and underflow. No allocation or release is required; the operation is reentrant and does
 * not change global precision.
 */
qfloat_t qf_mul_double(qfloat_t x, double a);

/**
 * @brief Divide two qfloat_t values.
 *
 * Uses a two‑step Newton‑style quotient:
 *
 *      q1 = a.hi / b.hi
 *      r  = a - q1*b
 *      q2 = r.hi / b.hi
 *      return q1 + q2
 *
 * @param a Numerator.
 * @param b Denominator.
 * @return a / b (double‑double precision).
 */
qfloat_t qf_div(qfloat_t a, qfloat_t b);

/**
 * @brief Raise a qfloat_t to an integer power.
 *
 * Computes @f$ x^n @f$ using exponentiation‑by‑squaring, which provides
 * logarithmic complexity and full double‑double precision. Negative
 * exponents are supported and return:
 *
 *      x^n = 1 / x^{-n}
 *
 * Special cases:
 *   - @f$x^0 = 1@f$ for all @f$x \neq 0@f$
 *   - @f$0^n = 0@f$ for all @f$n > 0@f$
 *
 * No overflow, underflow, or domain errors are detected beyond those
 * inherent in the qfloat_t representation.
 *
 * @param x Base value.
 * @param n Integer exponent (may be negative).
 * @return @f$x^n@f$ computed in double‑double precision.
 */
qfloat_t qf_pow_int(qfloat_t x, int n);

/**
 * @brief Raise a qfloat_t to a qfloat_t power.
 *
 * Exact exponents in the native int range use binary powering. Other positive-base powers use the identity:
 *
 *      x^y = exp( y * log(x) )
 *
 * Fractional low components remain part of the exponent. Negative bases require an exactly integral exponent;
 * larger finite integers use the logarithm of the magnitude and the parity of both stored components.
 *
 * Domain rules:
 *   - If @f$x < 0@f$ and @f$y@f$ is not an integer, the result is NaN.
 *   - If @f$x = 0@f$ and @f$y \le 0@f$, the result is NaN.
 *   - If @f$x = 0@f$ and @f$y > 0@f$, the result is @f$0@f$.
 *
 * The NaN value is represented as a qfloat_t with both components set to
 * IEEE‑754 NaN.
 *
 * @param x Base value.
 * @param y Exponent value.
 * @return @f$x^y@f$ in double‑double precision, or qfloat_t‑NaN on domain error.
 */
qfloat_t qf_pow(qfloat_t x, qfloat_t y);

/* -------------------------------------------------------------------------
   Elementary functions
   ------------------------------------------------------------------------- */

qfloat_t qf_ldexp(qfloat_t x, int k);

/**
 * @brief Square root of a qfloat_t.
 *
 * Starts from the leading component's native square root and corrects its fused and double-double residuals.
 * Power-of-two scaling keeps finite positive inputs, including subnormals, inside a safe arithmetic range.
 *
 * @param x Real input, passed by value without transferring ownership.
 * @return sqrt(x) at double-double precision. Zero returns positive zero; positive infinity remains infinity.
 * Negative inputs and NaN return NaN. No allocation or release is required; the operation is reentrant and
 * does not change global precision.
 */
qfloat_t qf_sqrt(qfloat_t x);

/**
 * @brief Principal cube root of a non-negative qfloat_t.
 *
 * @param x Input value.
 * @return The principal cube root, or qfloat_t-NaN when @p x is negative.
 */
qfloat_t qf_cubrt(qfloat_t x);

/**
 * @brief Principal @p n-th root of a non-negative qfloat_t.
 *
 * @param x Input value.
 * @param n Integer root order, which must be greater than one.
 * @return The principal root, or qfloat_t-NaN on a domain error.
 */
qfloat_t qf_root(qfloat_t x, unsigned int n);

/**
 * @brief Natural exponential function.
 *
 * Reduces by ln(2), evaluates a 13-coefficient polynomial for a small exponential increment and reconstructs
 * with five squarings. The increment form retains small arguments without subtracting nearly equal values.
 *
 * @param x Real input, passed by value without transferring ownership.
 * @return exp(x) at double-double precision. Positive infinity and overflow return positive infinity;
 * negative infinity and underflow return positive zero. NaN remains NaN, and either zero returns one.
 * Finite results near the exponent limits may have fewer representable trailing bits. No allocation or release
 * is required; the operation is reentrant and does not change global precision.
 */
qfloat_t qf_exp(qfloat_t x);

/**
 * @brief Natural logarithm.
 *
 * Reduces both components by powers of two and a directly indexed dyadic anchor, then evaluates a
 * ten-coefficient symmetric series. Small offsets from one are retained without an exponential correction;
 * finite positive subnormal values and representable subnormal offsets from one are supported.
 *
 * @param x Real input, passed by value without transferring ownership.
 * @return log(x) at double-double precision. Either signed zero returns negative infinity; positive infinity
 * remains positive infinity. Negative arguments and NaN return NaN. No allocation or release is required;
 * the operation is reentrant and does not change global precision.
 */
qfloat_t qf_log(qfloat_t x);

/**
 * @brief Natural-logarithm shorthand.
 *
 * @param x Input value (must be > 0).
 * @return The same value as qf_log(x).
 */
qfloat_t qf_ln(qfloat_t x);

/**
 * @brief Common logarithm.
 *
 * @param x Input value (must be > 0).
 * @return log10(x) (double-double precision).
 */
qfloat_t qf_log10(qfloat_t x);

/**
 * @brief Common-logarithm shorthand.
 *
 * @param x Input value (must be > 0).
 * @return The same value as qf_log10(x).
 */
qfloat_t qf_lg(qfloat_t x);

/**
 * @brief Test whether a qfloat_t is a NaN value.
 *
 * A qfloat_t NaN is represented by setting both components (`hi` and `lo`)
 * to IEEE‑754 NaN. This function returns true if either component is NaN.
 *
 * The test is performed using the property that NaN is the only value
 * that does not compare equal to itself.
 *
 * @param x Input qfloat_t.
 * @return Non‑zero if x is NaN, zero otherwise.
 */
bool qf_isnan(qfloat_t x);

/**
 * @brief Test whether a qfloat_t is a positive infinity value.
 *
 * A qfloat_t positive infinity is represented by setting the high component
 * (`hi`) to IEEE-754 positive infinity, and the low component (`lo`) to zero.
 *
 * @param x Input qfloat_t.
 * @return Non-zero if x is positive infinity, zero otherwise.
 */
bool qf_isposinf(qfloat_t x);

/**
 * @brief Test whether a qfloat_t is a negative infinity value.
 *
 * A qfloat_t negative infinity is represented by setting the high component
 * (`hi`) to IEEE-754 negative infinity, and the low component (`lo`) to zero.
 *
 * @param x Input qfloat_t.
 * @return Non-zero if x is negative infinity, zero otherwise.
 */
bool qf_isneginf(qfloat_t x);

bool qf_isinf(qfloat_t x);

/**
 * @brief Compute 10 raised to an integer power.
 *
 * Returns @f$10^n@f$ using qf_pow_int() for full double‑double precision.
 * This is a convenience wrapper used internally by formatting routines
 * and decimal conversion code.
 *
 * Special cases:
 *   - @f$10^0 = 1@f$
 *   - Negative exponents return @f$1 / 10^{-n}@f$
 *
 * @param n Integer exponent (may be negative).
 * @return @f$10^n@f$ in double‑double precision.
 */
qfloat_t qf_pow10(int n);

/**
 * @brief High-precision hypotenuse.
 *
 * Computes sqrt(x^2 + y^2) to full quad-double precision.
 *
 * @param x First operand.
 * @param y Second operand.
 * @return sqrt(x^2 + y^2) as a quad-double.
 */
qfloat_t qf_hypot(qfloat_t x, qfloat_t y);

/**
 * @brief High‑precision sine.
 *
 * Computes sin(x) to full quad‑double precision.
 *
 * @param x  Angle in radians.
 * @return   sin(x) as a quad‑double.
 */
qfloat_t qf_sin(qfloat_t x);

/**
 * @brief High‑precision cosine.
 *
 * Computes cos(x) to full quad‑double precision.
 *
 * @param x  Angle in radians.
 * @return   cos(x) as a quad‑double.
 */
qfloat_t qf_cos(qfloat_t x);

/**
 * @brief High‑precision tangent.
 *
 * Computes tan(x) = sin(x) / cos(x) to full quad‑double precision.
 * Returns NaN at points where the tangent function is undefined.
 *
 * @param x  Angle in radians.
 * @return   tan(x) as a quad‑double, or NaN at a pole.
 */
qfloat_t qf_tan(qfloat_t x);

/**
 * @brief High-precision secant.
 *
 * Computes sec(x) = 1 / cos(x) to full quad-double precision.
 *
 * @param x Angle in radians.
 * @return sec(x) as a quad-double, or NaN at a pole.
 */
qfloat_t qf_sec(qfloat_t x);

/**
 * @brief High-precision cosecant.
 *
 * Computes cosec(x) = 1 / sin(x) to full quad-double precision.
 *
 * @param x Angle in radians.
 * @return cosec(x) as a quad-double, or NaN at a pole.
 */
qfloat_t qf_cosec(qfloat_t x);

/**
 * @brief High-precision cotangent.
 *
 * Computes cot(x) = 1 / tan(x) to full quad-double precision.
 *
 * @param x Angle in radians.
 * @return cot(x) as a quad-double, or NaN at a pole.
 */
qfloat_t qf_cot(qfloat_t x);
qfloat_t qf_versin(qfloat_t x);
qfloat_t qf_vercos(qfloat_t x);
qfloat_t qf_coversin(qfloat_t x);
qfloat_t qf_covercos(qfloat_t x);
qfloat_t qf_haversin(qfloat_t x);
qfloat_t qf_havercos(qfloat_t x);
qfloat_t qf_hacoversin(qfloat_t x);
qfloat_t qf_hacovercos(qfloat_t x);

/**
 * @brief Inverse tangent function.
 *
 * Reduces the magnitude around a directly indexed dyadic anchor, then evaluates a short Taylor tail.
 * Native double-double constants and arithmetic retain approximately 106-bit precision. NaN returns NaN,
 * infinite arguments return signed pi/2, and tiny arguments retain their input, including signed zero.
 *
 * @param x Input value.
 * @return atan(x) (double‑double precision).
 */
qfloat_t qf_atan(qfloat_t x);

/**
 * @brief Inverse tangent function of two arguments.
 *
 * Computes the double-double quadrant angle using a quotient whose magnitude is at most one.
 * The established axis convention returns +pi for x < 0 and y = 0, and +0 when both coordinates are zero.
 *
 * @param y First argument.
 * @param x Second argument.
 * @return atan2(y, x) (double‑double precision).
 */
qfloat_t qf_atan2(qfloat_t y, qfloat_t x);

/**
 * @brief High-precision inverse sine.
 *
 * Uses atan2(x, sqrt((1-x)*(1+x))) in double-double arithmetic. Factoring the complement avoids
 * cancellation in a rounded x*x near either endpoint. Inputs outside [-1,1] and NaN return NaN.
 *
 * @param x Input value.
 * @return asin(x) (double-double precision).
 */
qfloat_t qf_asin(qfloat_t x);

/**
 * @brief High-precision inverse cosine.
 *
 * Uses atan2(sqrt((1-x)*(1+x)), x) in double-double arithmetic, avoiding subtraction from pi/2
 * when the result is small. Inputs outside [-1,1] and NaN return NaN.
 *
 * @param x Input value.
 * @return acos(x) (double-double precision).
 */
qfloat_t qf_acos(qfloat_t x);

/**
 * @brief High-precision inverse secant.
 *
 * Computes asec(x) = acos(1 / x) to full quad-double precision.
 *
 * @param x Input value.
 * @return asec(x) (double-double precision).
 */
qfloat_t qf_asec(qfloat_t x);

/**
 * @brief High-precision inverse cosecant.
 *
 * Computes acosec(x) = asin(1 / x) to full quad-double precision.
 *
 * @param x Input value.
 * @return acosec(x) (double-double precision).
 */
qfloat_t qf_acosec(qfloat_t x);

/**
 * @brief High-precision inverse cotangent.
 *
 * Computes acot(x) with the principal real branch in [0, pi].
 *
 * @param x Input value.
 * @return acot(x) (double-double precision).
 */
qfloat_t qf_acot(qfloat_t x);
qfloat_t qf_arcversin(qfloat_t x);
qfloat_t qf_arcvercos(qfloat_t x);
qfloat_t qf_arccoversin(qfloat_t x);
qfloat_t qf_arccovercos(qfloat_t x);
qfloat_t qf_archaversin(qfloat_t x);
qfloat_t qf_archavercos(qfloat_t x);
qfloat_t qf_archacoversin(qfloat_t x);
qfloat_t qf_archacovercos(qfloat_t x);

/**
 * @brief Evaluate hyperbolic sine with the shared cancellation-free exponential kernel.
 * @param x Real input, passed by value without transferring ownership.
 * @return sinh(x) at double-double precision, preserving signed zero. Signed infinity and overflow retain
 * their signs; NaN remains NaN. No allocation or release is required, and the operation is reentrant.
 */
qfloat_t qf_sinh(qfloat_t x);

/**
 * @brief Hyperbolic cosine function.
 *
 * Shares one exponential with hyperbolic sine and preserves small-argument corrections.
 *
 * @param x Real input, passed by value without transferring ownership.
 * @return cosh(x) at double-double precision. Either infinity and overflow return positive infinity; NaN
 * remains NaN. No allocation or release is required, and the operation is reentrant.
 */
qfloat_t qf_cosh(qfloat_t x);

/**
 * @brief High-precision hyperbolic tangent function.
 *
 * Uses a stable small-argument ratio or a decaying exponential, avoiding growing-exponential overflow.
 *
 * @param x Real input, passed by value without transferring ownership.
 * @return tanh(x) at double-double precision, preserving signed zero and tending to signed one at infinity.
 * NaN remains NaN. No allocation or release is required, and the operation is reentrant.
 */
qfloat_t qf_tanh(qfloat_t x);

/**
 * @brief High-precision hyperbolic secant.
 *
 * Computes sech(x) = 1 / cosh(x), using a decaying exponential for large magnitudes.
 *
 * @param x Real input, passed by value without transferring ownership.
 * @return sech(x) at double-double precision, retaining representable tails even when cosh(x) overflows.
 * Either infinity returns positive zero; NaN remains NaN. No allocation or release is required; it is reentrant.
 */
qfloat_t qf_sech(qfloat_t x);

/**
 * @brief High-precision hyperbolic cosecant.
 *
 * Computes cosech(x) = 1 / sinh(x), using a signed decaying exponential for large magnitudes.
 *
 * @param x Real input, passed by value without transferring ownership.
 * @return cosech(x) at double-double precision, retaining representable tails when sinh(x) overflows. Infinity
 * and underflow produce signed zero; tiny non-zero arguments can overflow to signed infinity. Zero and NaN
 * return NaN. No allocation or release is required; the operation is reentrant.
 */
qfloat_t qf_cosech(qfloat_t x);

/**
 * @brief High-precision hyperbolic cotangent.
 *
 * Computes coth(x) = 1 / tanh(x) using the stable real tangent kernel.
 *
 * @param x Real input, passed by value without transferring ownership.
 * @return coth(x) at double-double precision. Either infinity tends to signed one; zero and NaN return NaN.
 * Overflow at tiny non-zero arguments produces signed infinity. No allocation or release is required; it is reentrant.
 */
qfloat_t qf_coth(qfloat_t x);

/**
 * @brief High-precision inverse hyperbolic sine.
 *
 * Evaluates the positive magnitude and restores odd symmetry to avoid cancellation for negative inputs.
 * Tiny arguments retain their input, including signed zero. Large magnitudes use log(|x|)+log(2), avoiding
 * overflowing a square or doubling the input. NaN and signed infinities propagate; precision is double-double.
 *
 * @param x Input value.
 * @return asinh(x) (double-double precision).
 */
qfloat_t qf_asinh(qfloat_t x);

/**
 * @brief High-precision inverse hyperbolic cosine.
 *
 * Uses one factored square root near the endpoint and log(x)+log(2) for large inputs, at double-double precision.
 * One returns zero, positive infinity returns infinity, and inputs below one or NaN return NaN.
 *
 * @param x Input value.
 * @return acosh(x) (double-double precision).
 */
qfloat_t qf_acosh(qfloat_t x);

/**
 * @brief Inverse hyperbolic tangent function.
 *
 * Computes log((1+x)/(1-x))/2 at double-double precision. Inputs with |x| >= 1 and NaN return NaN.
 *
 * @param x Input value.
 * @return atanh(x) (double-double precision).
 */
qfloat_t qf_atanh(qfloat_t x);

/**
 * @brief High-precision inverse hyperbolic secant.
 *
 * Computes asech(x) = acosh(1 / x) to full quad-double precision.
 *
 * @param x Input value.
 * @return asech(x) (double-double precision).
 */
qfloat_t qf_asech(qfloat_t x);

/**
 * @brief High-precision inverse hyperbolic cosecant.
 *
 * Computes acosech(x) = asinh(1 / x) to full quad-double precision.
 *
 * @param x Input value.
 * @return acosech(x) (double-double precision).
 */
qfloat_t qf_acosech(qfloat_t x);

/**
 * @brief High-precision inverse hyperbolic cotangent.
 *
 * Computes acoth(x) = atanh(1 / x) to full quad-double precision.
 *
 * @param x Input value.
 * @return acoth(x) (double-double precision).
 */
qfloat_t qf_acoth(qfloat_t x);

/**
 * @brief Compute the gamma function for a qfloat_t argument.
 *
 * @param x Input value.
 * @return gamma(x) (double-double precision).
 */
qfloat_t qf_gamma(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of factorial: y >= Gamma(x_min); returns x >= x_min - 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_factorialinv(qfloat_t y);

/**
 * @brief Evaluate the real error function with native double-double arithmetic.
 * @param[in] x Normalised by-value argument; signed zero is preserved.
 * @return By-value erf(x). Infinities yield signed one and NaN yields NaN. Small arguments use an odd
 * polynomial; larger arguments share the complementary-tail kernel. Accuracy is limited by native
 * double-double rounding and exponent range, rather than arbitrary precision or guaranteed correct rounding.
 * @note Reentrant; allocates no storage, retains no pointers and requires no release.
 */
qfloat_t qf_erf(qfloat_t x);

/**
 * @brief Evaluate the real complementary error function without discarding representable positive tails.
 * @param[in] x Normalised by-value argument.
 * @return By-value erfc(x). Positive infinity yields zero, negative infinity yields two, and NaN yields NaN.
 * Directly indexed central expansions and a shared continued fraction avoid complementary cancellation;
 * delayed scaling preserves subnormal tails until final rounding. Native accuracy and exponent limits apply.
 * @note Reentrant; allocates no storage, retains no pointers and requires no release.
 */
qfloat_t qf_erfc(qfloat_t x);

/**
 * @brief Evaluate the inverse error function with native double-double arithmetic.
 * @param[in] x Normalised by-value probability argument.
 * @return By-value erfinv(x), subject to native conditioning and exponent limits. Values whose leading
 * component reaches either endpoint -1 or 1 are rejected with NaN, including inward low-component offsets.
 * @note Reentrant; allocates no storage, retains no pointers and requires no release.
 */
qfloat_t qf_erfinv(qfloat_t x);

/**
 * @brief Evaluate the inverse complementary error function with native double-double arithmetic.
 * @param[in] x Normalised by-value probability argument in [0, 2].
 * @return By-value erfcinv(x). Leading zero and two yield positive and negative infinity respectively;
 * out-of-range inputs yield NaN. Central inputs use inverse polynomials; remaining inputs share an inverse-error
 * starting estimate and retain the inverse-erf leading-endpoint restrictions. Small probabilities are refined
 * directly with erfc to avoid cancellation.
 * @note Reentrant; allocates no storage, retains no pointers and requires no release.
 */
qfloat_t qf_erfcinv(qfloat_t x);

/**
 * @brief Compute the natural logarithm of the absolute value of the gamma function
 * for a qfloat_t argument.
 *
 * @param x Input value.
 * @return log(|gamma(x)|) (double-double precision).
 */
qfloat_t qf_lgamma(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of lgamma: y >= log Gamma(x_min); returns x >= x_min, where digamma(x_min) = 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_lgammainv(qfloat_t y);

/**
 * @brief Invert log gamma on its decreasing positive branch, returning 0 < x <= x_min.
 * @param y Target passed by value, at least log Gamma(x_min), where digamma(x_min) = 0.
 * @return By-value double-double root, or NaN on a domain, convergence, work-limit or cancellation failure.
 * The caller's default numerical precision is unchanged.
 */
qfloat_t qf_lgammainv_m1(qfloat_t y);

/**
 * @brief Compute the digamma function for a qfloat_t argument.
 *
 * @param x Input value.
 * @return digamma(x) (double-double precision).
 */
qfloat_t qf_digamma(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of digamma: all finite real y; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_digammainv(qfloat_t y);

/**
 * @brief Compute the q-digamma function.
 *
 * Evaluates the logarithmic derivative of the q-gamma function.  The defining
 * series is used for @f$0<q<1@f$, reciprocal-base continuation is used for
 * @f$q>1@f$, and @f$q=1@f$ returns the ordinary digamma limit.
 *
 * @param q Positive real base.
 * @param z Real argument away from the poles.
 * @return @f$\psi_q(z)@f$, or NaN outside the implemented real domain.
 */
qfloat_t qf_qdigamma(qfloat_t q, qfloat_t z);

/**
 * @brief Evaluate the real member of MARS's explicitly defined Lambert sum.
 * @param a Polylogarithm multiplier.
 * @param q Non-zero base, using its principal logarithm.
 * @param z Initial coordinate; the index starts at zero.
 * @param weight Integer polynomial weight in [0,64].
 * @param order Integer polylogarithm order in [-32,32].
 * @param count Integer term count in [0,100000], or positive infinity.
 * @return Double-double sum (n+z)^weight Li_order(a q^(n+z)), or NaN for non-real results, poles,
 * invalid inputs or non-convergence. Infinite series require |q|<1. The parameter convention is a
 * MARS definition, not a standard named special function. No ownership transfer or shared state is involved.
 */
qfloat_t qf_lambert_S(qfloat_t a, qfloat_t q, qfloat_t z, qfloat_t weight, qfloat_t order, qfloat_t count);

/**
 * @brief Compute the trigamma function (psi'(x), the first derivative of
 *        digamma) for a qfloat_t argument.
 *
 * @param x Input value. Must not be a non-positive integer (pole).
 * @return trigamma(x) (double-double precision).
 */
qfloat_t qf_trigamma(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of trigamma: y > 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_trigammainv(qfloat_t y);

/**
 * @brief Compute the tetragamma function ψ''(x) (second derivative of digamma).
 *
 * Uses the asymptotic Bernoulli series for x > 20, with recurrence and
 * reflection to extend to all non-integer x.  Full qfloat_t precision.
 *
 * @param x Input value. Must not be a non-positive integer (pole).
 * @return tetragamma(x) (double-double precision).
 */
qfloat_t qf_tetragamma(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of tetragamma: y < 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_tetragammainv(qfloat_t y);

/**
 * @brief Compute the polygamma function ψ⁽ⁿ⁾(x).
 *
 * Orders 0, 1, and 2 dispatch to qf_digamma(), qf_trigamma(), and
 * qf_tetragamma(). Higher orders use recurrence and a Bernoulli asymptotic
 * expansion for non-pole positive arguments.
 *
 * @param order Derivative order n.
 * @param x Input value. Must not be a non-positive integer pole.
 * @return ψ⁽ⁿ⁾(x) (double-double precision).
 */
qfloat_t qf_polygamma(unsigned int order, qfloat_t x);

/**
 * @brief Compute the Riemann zeta function by analytic continuation.
 *
 * @param x Argument of the zeta function. The value 1 is its simple pole.
 * @return ζ(x) at double-double precision, infinity at the pole, or NaN when undefined.
 */
qfloat_t qf_zeta(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of zeta: y > 1; returns x > 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_zetainv(qfloat_t y);

/**
 * @brief Request a height-ordered non-real inverse in the real-only interface.
 * @param y Finite target passed by value and unchanged.
 * @param n Non-zero integral ordinal passed by value.
 * @return NaN because an indexed non-real preimage cannot be represented by qfloat_t; invalid indices
 * also return NaN. Use qc_zetainvn() or num_zetainvn() to retain the complex result. No ownership transfers.
 */
qfloat_t qf_zetainvn(qfloat_t y, qfloat_t n);

/**
 * @brief Compute the Hurwitz zeta function by analytic continuation.
 *
 * The real backend accepts a strictly positive second argument. Use qcomplex
 * when the second argument lies outside that real principal domain.
 *
 * @param s Exponent argument. The value 1 is the function's simple pole.
 * @param a Strictly positive shift argument.
 * @return ζ(s, a) at double-double precision, infinity at the pole, or NaN when undefined.
 */
qfloat_t qf_zetah(qfloat_t s, qfloat_t a);

/**
 * @brief Recover the positive shift a in Hurwitz zeta on its positive real monotone branch.
 * @param[in] y Positive target value, borrowed and unchanged.
 * @param s Fixed real exponent greater than 1; borrowed and unchanged.
 * @return By-value double-double result, or NaN on invalid arguments, stopped work or failed convergence.
 */
qfloat_t qf_invzetah_a(qfloat_t y, qfloat_t s);

/**
 * @brief Recover the exponent s > 1 in Hurwitz zeta on its positive real monotone branch.
 * @param[in] y Target value; positive, and greater than 1 when the fixed shift is 1.
 * @param a Fixed real shift at least 1; borrowed and unchanged.
 * @return By-value double-double result, or NaN on invalid arguments, stopped work or failed convergence.
 */
qfloat_t qf_invzetah_s(qfloat_t y, qfloat_t a);

/**
 * @brief Compute the first derivative of the Hurwitz zeta function with respect to its exponent.
 *
 * @param s Exponent argument. The value 1 is a double pole of the derivative.
 * @param a Strictly positive shift argument.
 * @return ∂ζ(s, a)/∂s at double-double precision, or NaN when undefined.
 */
qfloat_t qf_zatahp(qfloat_t s, qfloat_t a);

/**
 * @brief Compute the first derivative of the Riemann zeta function.
 *
 * @param x Argument of the zeta derivative. The value 1 is a double pole.
 * @return ζ′(x) at double-double precision, negative infinity at the pole, or NaN when undefined.
 */
qfloat_t qf_zetap(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of zetap: y < 0; returns x > 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_zetapinv(qfloat_t y);

/**
 * @brief Compute the principal dilogarithm Li₂(x).
 *
 * Real-valued for x <= 1 on the principal branch. Arguments beyond the real
 * branch cut return NaN in qfloat; use qcomplex for complex branch values.
 *
 * @param x Input value.
 * @return Li₂(x) (double-double precision where covered).
 */
qfloat_t qf_dilog(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of dilog: y <= pi^2/6; returns x <= 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_diloginv(qfloat_t y);

/**
 * @brief Evaluate the real, 2π-periodic Clausen function of positive integer order.
 *
 * Even orders use sum sin(k theta)/k^order; odd orders use sum cos(k theta)/k^order.
 * Cl₁(theta) = -log(2 |sin(theta/2)|). Evaluation uses real arithmetic throughout.
 * For order >= 2, the derivative is (-1)^order Cl_(order-1).
 * Order two is equivalent to qf_clausen2(theta). The C API requires an explicit order;
 * in expression input, clausen(theta) instead aliases clausen2(theta), and Cl(n,theta) selects an order.
 *
 * @param order Positive integer order.
 * @param theta Real angle in radians.
 * @return Cl_order(theta), positive infinity at the Cl₁ poles, or NaN for order zero or non-finite input.
 */
qfloat_t qf_clausen(unsigned long order, qfloat_t theta);

/**
 * @brief Evaluate Cl₂(theta) = sum sin(k theta)/k² using real arithmetic.
 *
 * Equivalent to qf_clausen(2, theta). The expression parser accepts both clausen(theta)
 * and clausen2(theta) for this order, and Cl(n,theta) for the general family.
 * @param theta Real angle in radians.
 * @return The odd, 2π-periodic Clausen function, or NaN for non-finite input.
 */
qfloat_t qf_clausen2(qfloat_t theta);

/**
 * @brief Evaluate the selected inverse of clausen2: 0 <= y <= Cl2(pi/3); returns x in [0, pi/3].
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_clausen2inv(qfloat_t y);

/**
 * @brief Compute the order-one polylogarithm Li₁(x).
 *
 * @param x Input value.
 * @return Li₁(x) = -log(1-x), or NaN outside the real principal branch.
 */
qfloat_t qf_polylog1(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of polylog1: all finite real y; returns x < 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_polylog1inv(qfloat_t y);

/**
 * @brief Compute the polylogarithm Li_s(x) for integer real orders.
 *
 * The order argument must be an integer-valued qfloat. Orders 0, 1, and 2 have
 * direct formulae; higher positive orders use the defining series in its
 * convergence disk.
 *
 * @param s Integer order.
 * @param x Input value.
 * @return Li_s(x), or NaN outside implemented coverage.
 */
qfloat_t qf_polylog(qfloat_t s, qfloat_t x);

/** Compute the Lerch transcendent Phi(z,s,a) in its defining convergence disc. */
qfloat_t qf_lerch_phi(qfloat_t z, qfloat_t s, qfloat_t a);

/**
 * @brief Evaluate the harmonic polynomial @f$H_n(x)=\sum_{k=1}^{n}x^k/k@f$.
 *
 * @param degree Non-negative integer degree.
 * @param argument Real argument.
 * @return The finite logarithmic sum.
 */
qfloat_t qf_harmonic_poly(unsigned long degree, qfloat_t argument);

/**
 * @brief Evaluate the first-kind Chebyshev polynomial @f$T_n(x)@f$ by its three-term recurrence.
 * @param[in] degree Non-negative integral polynomial degree.
 * @param[in] argument Real argument, copied by value.
 * @return Polynomial value in qfloat precision; ordinary qfloat NaN and overflow propagation apply.
 * The result owns no storage and requires no release. No shared state is changed.
 */
qfloat_t qf_chebyshev_Tn(unsigned long degree, qfloat_t argument);

/**
 * @brief Evaluate the second-kind Chebyshev polynomial @f$U_n(x)@f$ by its three-term recurrence.
 * @param[in] degree Non-negative integral polynomial degree.
 * @param[in] argument Real argument, copied by value.
 * @return Polynomial value in qfloat precision; ordinary qfloat NaN and overflow propagation apply.
 * The result owns no storage and requires no release. No shared state is changed.
 */
qfloat_t qf_chebyshev_Un(unsigned long degree, qfloat_t argument);

/**
 * @brief Evaluate the physicists' Hermite polynomial @f$H_n(x)@f$, with @f$H_1(x)=2x@f$.
 * @param[in] degree Non-negative integral polynomial degree.
 * @param[in] argument Real argument, copied by value.
 * @return Polynomial value in qfloat precision; ordinary qfloat NaN and overflow propagation apply.
 * The result owns no storage and requires no release. No shared state is changed.
 */
qfloat_t qf_hermite_Hn(unsigned long degree, qfloat_t argument);

/**
 * @brief Compute Appell's hypergeometric function F1.
 *
 * Uses the defining double series in the bidisc |x| < 1, |y| < 1. Arguments
 * outside the implemented convergence region return NaN.
 *
 * @param a First numerator parameter.
 * @param b1 First Appell numerator parameter.
 * @param b2 Second Appell numerator parameter.
 * @param c Denominator parameter.
 * @param x First variable.
 * @param y Second variable.
 * @return F1(a; b1, b2; c; x, y), or NaN outside implemented coverage.
 */
qfloat_t qf_appell_F1(qfloat_t a, qfloat_t b1, qfloat_t b2, qfloat_t c, qfloat_t x, qfloat_t y);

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
qfloat_t qf_appell_F2(qfloat_t a, qfloat_t b1, qfloat_t b2, qfloat_t c1, qfloat_t c2, qfloat_t x, qfloat_t y);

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
qfloat_t qf_appell_F3(qfloat_t a1, qfloat_t a2, qfloat_t b1, qfloat_t b2, qfloat_t c, qfloat_t x, qfloat_t y);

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
qfloat_t qf_appell_F4(qfloat_t a, qfloat_t b, qfloat_t c1, qfloat_t c2, qfloat_t x, qfloat_t y);

/**
 * @brief Compute the Lauricella hypergeometric function F_D in n variables.
 *
 * The b and x arrays must each contain variable_count values.  The defining
 * multivariate series is used in the polydisc max |x_i| < 1.  Appell F1 is
 * the variable_count == 2 member of this family.
 * @param[in] a Common upper parameter, passed by value.
 * @param[in] b Borrowed array of variable_count upper parameters; valid during the call.
 * @param[in] c Lower parameter, passed by value; denominator poles are unsupported.
 * @param[in] x Borrowed array of variable_count real arguments in the supported convergence region.
 * @param[in] variable_count Number of entries in each array.
 * @return Fixed-precision value requiring no release, or QF_NAN for invalid parameters or non-convergence.
 * Array storage is neither retained nor modified.
 */
qfloat_t qf_lauricella_F(qfloat_t a, const qfloat_t *b, qfloat_t c, const qfloat_t *x, size_t variable_count);

/**
 * @brief Compute the generalised hypergeometric function pFq.
 *
 * The numerator and denominator parameter arrays may be empty when their
 * corresponding count is zero.  The defining series is used wherever it
 * converges, including terminating series.
 */
qfloat_t qf_hypergeometric_pFq(const qfloat_t *upper, size_t upper_count, const qfloat_t *lower, size_t lower_count,
                               qfloat_t argument);

/**
 * @brief Compute the Legendre chi function chi_s(x) for integer real orders.
 *
 * Uses chi_s(x) = (Li_s(x) - Li_s(-x)) / 2. The order argument must be an
 * integer-valued qfloat.
 *
 * @param s Integer order.
 * @param x Input value.
 * @return chi_s(x), or NaN outside implemented coverage.
 */
qfloat_t qf_legendre_chi(qfloat_t s, qfloat_t x);

/** @brief Bessel function of the first kind J_order(argument), for real order. */
qfloat_t qf_bessel_J(qfloat_t order, qfloat_t argument);

/**
 * @brief Evaluate the real modified Bessel function I_order(argument), including I_0.
 *
 * Negative arguments require integral order, and I_-n = I_n for integral n. Finite inputs with magnitudes
 * at most 1000 are supported. Undefined zero limits and exhausted numerical guards return NaN.
 * See docs/qfloat.md for precision and range limits.
 */
qfloat_t qf_bessel_I(qfloat_t order, qfloat_t argument);

/**
 * @brief Evaluate modified Bessel K for real order and positive argument.
 * @param[in] order Real cylinder order, passed by value.
 * @param[in] argument Positive real argument, passed by value.
 * @return Fixed-precision value requiring no release, or QF_NAN outside supported ranges or on non-convergence.
 */
qfloat_t qf_bessel_K(qfloat_t order, qfloat_t argument);

/**
 * @brief Evaluate the real modified Struve function L_order(argument).
 *
 * Negative arguments require integral order. Finite inputs with magnitudes at most 1000 are supported;
 * singular zero limits, non-real results and exhausted numerical guards return NaN. Negative half-integer
 * orders include their vanishing reciprocal-gamma coefficients. See docs/qfloat.md for numerical limits.
 */
qfloat_t qf_struve_L(qfloat_t order, qfloat_t argument);

/**
 * @brief Evaluate the real ordinary Struve function H_order(argument).
 *
 * Negative arguments require integral order. Negative half-integer orders include their vanishing
 * reciprocal-gamma coefficients. Input magnitudes above 1000, undefined zero limits and exhausted
 * numerical guards return NaN. See docs/qfloat.md for precision and range limits.
 */
qfloat_t qf_struve_H(qfloat_t order, qfloat_t argument);

/**
 * @brief Evaluate Bessel Y_order(argument) for real order and non-negative argument, including Y_0.
 *
 * Guarded multiprecision evaluation is rounded to qfloat. Negative half-integer orders return zero at the
 * origin. Other zero limits, negative arguments, non-finite inputs and exhausted guards return NaN.
 * See docs/qfloat.md for numerical range limits.
 */
qfloat_t qf_bessel_Y(qfloat_t order, qfloat_t argument);

/**
 * @brief Lower-case Lommel function s_(mu,nu)(argument), for real parameters.
 *
 * This evaluates the convergent defining series. Singular parameter pairs and
 * real-domain violations return NaN.
 */
qfloat_t qf_lommel_S(qfloat_t mu, qfloat_t nu, qfloat_t argument);

/**
 * @brief Invert gamma on its increasing positive branch, Γ₀⁻¹.
 * @param y Target at least gamma's positive minimum; passed by value.
 * @return Double-double root at or above the positive digamma zero, or NaN outside the domain or on failure.
 * qf_gammainv(1) returns 2; qf_gammainv_m1() selects the smaller positive root.
 */
qfloat_t qf_gammainv(qfloat_t y);

/**
 * @brief Invert gamma on its decreasing positive branch, returning 0 < x <= x_min.
 * @param y Target passed by value, at least Gamma(x_min), where digamma(x_min) = 0.
 * @return By-value double-double root, or NaN on a domain, convergence, work-limit or cancellation failure.
 * The caller's default numerical precision is unchanged.
 */
qfloat_t qf_gammainv_m1(qfloat_t y);

/**
 * @brief Compute the principal branch of the Lambert W function.
 *
 * @param x Input value.
 * @return W0(x) (double-double precision).
 */
qfloat_t qf_lambert_W0(qfloat_t x);

/**
 * @brief Compute the -1 branch of the Lambert W function.
 *
 * @param x Input value.
 * @return W_{-1}(x) (double-double precision).
 */
qfloat_t qf_lambert_Wm1(qfloat_t x);

/**
 * @brief Compute the beta function for two qfloat_t arguments.
 *
 * @param a First argument.
 * @param b Second argument.
 * @return beta(a, b) (double-double precision).
 */
qfloat_t qf_beta(qfloat_t a, qfloat_t b);

/**
 * @brief Compute the logarithm of the beta function.
 *
 * @param a First argument.
 * @param b Second argument.
 * @return log(beta(a, b)) (double-double precision).
 */
qfloat_t qf_logbeta(qfloat_t a, qfloat_t b);

/**
 * @brief Evaluate a generalised real binomial coefficient at fixed double-double precision.
 * @param a Upper argument, passed by value; fractional and negative values are supported.
 * @param b Lower argument, passed by value. Bounded non-negative integer orders use a falling product;
 * negative integer orders return zero for finite a. Other orders use signed logarithmic gamma continuation.
 * @return Coefficient by value, or NaN for an unsupported gamma pole. No allocation or release is required.
 * Independent calls are reentrant and do not modify either argument.
 */
qfloat_t qf_binomial(qfloat_t a, qfloat_t b);

/**
 * @brief Probability density function of the beta distribution.
 *
 * @param x Input value.
 * @param a First shape parameter.
 * @param b Second shape parameter.
 * @return f(x; a, b) (double-double precision).
 */
qfloat_t qf_beta_pdf(qfloat_t x, qfloat_t a, qfloat_t b);

/**
 * @brief Logarithm of the probability density function of the beta distribution.
 *
 * @param x Input value.
 * @param a First shape parameter.
 * @param b Second shape parameter.
 * @return log(f(x; a, b)) (double-double precision).
 */
qfloat_t qf_logbeta_pdf(qfloat_t x, qfloat_t a, qfloat_t b);

/**
 * @brief Probability density function of the standard normal distribution.
 *
 * @param x Input value.
 * @return φ(x) (double-double precision).
 */
qfloat_t qf_normal_pdf(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of normal_pdf: 0 < y <= 1/sqrt(2*pi); returns the non-negative x.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_normal_pdfinv(qfloat_t y);

/**
 * @brief Cumulative distribution function of the standard normal distribution.
 * @param x Input value.
 * @return Φ(x) (double-double precision).
 */
qfloat_t qf_normal_cdf(qfloat_t x);

/**
 * @brief Logarithm of the probability density function of the standard normal distribution.
 *
 * @param x Input value.
 * @return log(φ(x)) (double-double precision).
 */
qfloat_t qf_normal_logpdf(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of normal_logpdf: y <= -log(2*pi)/2; returns the non-negative x.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_normal_logpdfinv(qfloat_t y);

/**
 * @brief Compute the product log of a qfloat_t argument.
 *
 * @param x Input value.
 * @return Lambert W function of x (double-double precision).
 */
qfloat_t qf_productlog(qfloat_t x);

/**
 * @brief Lower incomplete gamma γ(s, x) = ∫_0^x t^{s-1} e^{-t} dt
 */
qfloat_t qf_gammainc_lower(qfloat_t s, qfloat_t x);

/**
 * @brief Upper incomplete gamma Γ(s, x) = ∫_x^∞ t^{s-1} e^{-t} dt
 */
qfloat_t qf_gammainc_upper(qfloat_t s, qfloat_t x);

/**
 * @brief Regularized lower incomplete gamma P(s, x) = γ(s, x) / Γ(s)
 */
qfloat_t qf_gammainc_P(qfloat_t s, qfloat_t x);

/**
 * @brief Regularized upper incomplete gamma Q(s, x) = Γ(s, x) / Γ(s)
 */
qfloat_t qf_gammainc_Q(qfloat_t s, qfloat_t x);

/**
 * @brief Exponential integral Ei(x) = -PV ∫_{-x}^{∞} (e^{-t} / t) dt
 *
 * Principal value on the real axis, with the usual branch cut on (-∞, 0].
 */
qfloat_t qf_Ei(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of Ei: all finite real y; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_invEi(qfloat_t y);

/**
 * @brief Logarithmic integral Li(x) = Ei(ln(x)).
 */
qfloat_t qf_Li(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of Li: all finite real y; returns x > 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_invLi(qfloat_t y);

/**
 * @brief Exponential integral E1(x) = ∫_{x}^{∞} (e^{-t} / t) dt,  x > 0
 */
qfloat_t qf_E1(qfloat_t x);

/**
 * @brief Evaluate the selected inverse of E1: y > 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return By-value double-double result, or NaN on domain, convergence, work-limit or cancellation failure.
 */
qfloat_t qf_invE1(qfloat_t y);

/**
 * @brief Copy native real components into a typed formatting binding.
 * @param value Copied scalar; all components retain their native precision.
 * @return Allocation-free descriptor requiring no release.
 * @note Including this header enables FMT() selection. Capturing cannot fail
 * or change formatting diagnostics. Native presentations and their validation are owned by this module.
 */
fmt_arg_t fmt_arg_qfloat(qfloat_t value);

#undef MARS_FMT_SELECT_QF_
/** @brief Enable this module's constructor in FMT() without changing other type associations. */
#define MARS_FMT_SELECT_QF_(value, next) _Generic((value), qfloat_t: fmt_arg_qfloat, default: next)

#endif /* MARS_QFLOAT_H */
