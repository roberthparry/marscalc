/**
 * @file number-t.h
 * @brief Generic numeric value cluster with by-value public handles.
 *
 * Use number_t as the common scalar type when arithmetic must combine exact values,
 * high-precision real or complex numbers and mathematical or exact physical constants. The API
 * supplies construction, conversion, comparison, arithmetic, mathematical functions
 * and textual presentation across its supported numeric representations. Special-function inverses use explicit
 * monotone real branches and checked complex continuation. Uniform random real construction fills every bit of
 * the current default precision directly, without passing through a fixed-precision representation.
 * Gamma and log gamma include indexed increasing and decreasing positive inverse branches.
 * Selected inverse functions support up to 32768 requested bits; non-real targets follow a checked straight
 * continuation from their real inverse germ. Invalid real domains and unresolved continuation produce NaN.
 * Sexagesimal angle output preserves multiprecision values and rounds carries before displaying degrees,
 * minutes and seconds; the dms brace presentation interprets bare numerical angles as radians.
 * Rational multiples of named π constants retain intrinsic identity through eligible arithmetic, cloning,
 * precision changes and session storage. Trigonometric special cases return existing constants directly;
 * decimal approximations are never inferred to be π, and non-zero offsets use ordinary finite-precision arithmetic.
 * Named MPFR mathematical constants use correctly rounded direct operations or certified outward-rounded
 * composite formulas. Their decimal presentations certify the final rounding from the retained identity,
 * including Catalan's constant G and Apéry's constant ζ(3); ordinary computed values retain their stored precision.
 *
 * Choose this layer for general MARS numerical work and configurable multiprecision.
 * Use qfloat_t or qcomplex_t directly only when their fixed double-double precision
 * is specifically required. Precision and exactness depend on the input
 * representation and the operation, rather than on the public handle's size.
 *
 * `number_t` is a fixed-size public value type that can represent several
 * numeric backends behind one uniform interface. The current implementation
 * may store exact, fixed-precision, or multiprecision numeric representations
 * internally while keeping one stable public API.
 *
 * Construction is explicit for typed inputs. `num_create_from_double()` and
 * `num_create_from_cdouble()` keep double precision; `num_create_from_qfloat()`
 * and `num_create_from_qcomplex()` keep double-double precision. String
 * parsing chooses the most suitable representation by syntax:
 *
 * - integer text -> an internal MPZ-backed exact integer
 * - `a/b` fraction text -> an internal MPQ-backed exact rational
 * - decimal / scientific real text -> an internal MPFR-backed real
 * - complex text -> an internal exact or multiprecision complex representation
 *
 * Unless a precision is specified explicitly, multiprecision construction uses
 * the current default precision (`1024` bits initially). Setter functions for
 * inexact values preserve the destination precision policy, while exact
 * setters such as `num_set_long()` and `num_set_frac()` replace the destination
 * with exact storage.
 *
 * Ownership model:
 *
 * - functions returning `number_t` return a live value
 * - callers should call `num_destroy(&value)` when finished with any such value
 * - passing `number_t` by value performs a shallow copy only
 * - shallow copies may alias the same heap-backed payload internally
 * - use `num_clone()` when an independent live copy is required
 * - `string_t *` strings returned by `num_to_string()` must be released with
 *   `string_free()`
 *
 * For immortal-backed values such as `NUM_PI`, `NUM_E`, and `NUM_HALF`,
 * `num_destroy(&value)` is safe and may be a no-op.
 *
 * Pure arithmetic helpers never mutate their by-value inputs. Functions that
 * write to an existing `number_t` take a `number_t *` destination.
 * Native result-display policies are separate from storage: num_display_kind() and num_component_display()
 * expose exact, floating and mixed presentation categories without changing values or allocating copies.
 *
 * Including this header also enables FMT() selection through the module-owned fmt_arg_number() adapter.
 */

#ifndef MARS_NUMBER_H
#define MARS_NUMBER_H

#include <stdarg.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "attributes-t.h"
#include "format-t.h"
#include "qfloat-t.h"
#include "qcomplex-t.h"

typedef struct _string_t string_t;

/**
 * @brief Fixed-size public storage for a generic numeric value.
 *
 * Callers may copy, return, and pass `number_t` by value. The storage words
 * are public only so the type has a known size; callers must treat them as
 * opaque and must not inspect or modify them directly.
 *
 * Some `number_t` values may own heap-backed payload internally, so
 * `num_destroy()` must be used to release resources when a live value is no
 * longer needed.
 */
#define NUMBER_STORAGE_WORDS 5u

typedef struct _number_t {
    uint64_t storage[NUMBER_STORAGE_WORDS];
} number_t;

/** @brief Result presentation policy, independent of exactness, storage backend and mathematical value. */
typedef enum _num_display_t {
    NUM_DISPLAY_INHERIT = 0, /**< Retain the existing policy, or infer it from the native representation. */
    NUM_DISPLAY_EXACT = 1, /**< Preserve integer/fraction presentation; integral results need no decimal point. */
    NUM_DISPLAY_FLOATING = 2, /**< Present a real integral result with a decimal point, such as 1.0. */
    NUM_DISPLAY_DEPENDENT = 3, /**< An operation selects its category from its operands, as with factorial. */
    NUM_DISPLAY_MIXED = 4 /**< Query result for differing complex component display categories. */
} num_display_t;

/**
 * @brief Inspect a result's native display category without changing its value or storage.
 * @param number Borrowed numeric handle; no allocation or ownership transfer occurs.
 * @return Exact or floating for a scalar or uniform complex value, mixed for differing complex component
 * categories, or NUM_DISPLAY_INHERIT for invalid input. No mathematical value or exactness property changes.
 * A floating mathematical result may retain exact integer or rational storage. This is advisory presentation
 * metadata; comparisons and exactness queries ignore it. Immortal constants are never modified.
 */
num_display_t num_display_kind(number_t number);

/**
 * @brief Inspect one component's advertised presentation category without allocating a numeric copy.
 * @param number Borrowed real or complex value. @param imaginary False for the real component; true for the imaginary.
 * @return NUM_DISPLAY_EXACT or NUM_DISPLAY_FLOATING, or NUM_DISPLAY_INHERIT for invalid input.
 * A real scalar's absent imaginary component is exact zero. Mixed complex values retain independent component
 * categories; a fixed floating mathematical result may advertise floating presentation for both components.
 */
num_display_t num_component_display(number_t number, bool imaginary);

typedef enum number_primality_t {
    NUMBER_PRIMALITY_UNKNOWN = -1,
    NUMBER_PRIMALITY_COMPOSITE = 0,
    NUMBER_PRIMALITY_PRIME = 1
} number_primality_t;

typedef struct {
    number_t prime;
    unsigned long exponent;
} number_factor_t;

typedef struct {
    size_t count;
    number_factor_t *items;
} number_factors_t;

typedef union {
    qfloat_t value;
    uint64_t words[2];
} number_inline_qfloat_bits_t;

typedef union {
    qcomplex_t value;
    uint64_t words[4];
} number_inline_qcomplex_bits_t;

/** @brief Return the storage kind tag without validating the numeric value. */
static inline uint32_t number_inline_kind(number_t number) { return (uint32_t)number.storage[0]; }

/** @brief Extract the stored double-double value; @p number must use the qfloat backend. */
qfloat_t number_inline_qfloat(number_t number);

/** @brief Extract the stored complex value; @p number must use the qcomplex backend. */
qcomplex_t number_inline_qcomplex(number_t number);

/** @brief Extract the real component; @p number must use the qcomplex backend. */
qfloat_t number_inline_qcomplex_real(number_t number);

/** @brief Extract the imaginary component; @p number must use the qcomplex backend. */
qfloat_t number_inline_qcomplex_imag(number_t number);

/** @brief Construct a fixed-precision qfloat value without changing its components. */
number_t number_inline_make_qfloat(qfloat_t value);

/** @brief Construct a fixed-precision qcomplex value from its real and imaginary components. */
number_t number_inline_make_qcomplex_parts(qfloat_t real, qfloat_t imag);

/** @brief Construct a fixed-precision qcomplex value without changing its components. */
static inline number_t number_inline_make_qcomplex(qcomplex_t value) {
    return number_inline_make_qcomplex_parts(value.re, value.im);
}

/**
 * @brief Opaque temporary lifetime scope for heap-backed `number_t` results.
 *
 * While a scope is active, newly created heap-backed temporary results are
 * reclaimed automatically by `num_scope_leave()`, unless they are explicitly
 * detached first. This is meant for temporary-heavy internal code paths that
 * would otherwise create and destroy many short-lived `number_t` values.
 *
 * The best-performing pattern is usually:
 * - keep short-lived intermediates inside the active scope
 * - keep any rolling or returned value as an ordinary owned `number_t`
 * - detach only when a scoped result truly needs to survive the scope
 *
 * The type is intentionally opaque; callers should only use the
 * `num_scope_*` APIs or the `NUM_SCOPE(name)` helper macro.
 */
typedef struct _num_scope_t num_scope_t;

/** @name Lifecycle
 * Constructors and pure transforms in this section return a live `number_t`
 * by value. Call `num_destroy(&value)` when the returned value is no longer
 * needed.
 *
 * Constructors taking `const ... *` inputs clone or otherwise capture the
 * referenced value into the returned `number_t`. They do not make the caller
 * responsible for extending the source object's lifetime.
 *
 * Returned values are owning values. Even though `number_t` itself is passed
 * by value, the returned object may still manage heap-backed internal state.
 * @{
 */
number_t num_new(void);
number_t num_new_with_prec_bits(size_t precision_bits);

/**
 * @brief Draw a uniformly distributed real number in [0, 1) at the current default precision.
 * @return An owned multiprecision real, selected uniformly from k/2^p for integers 0 <= k < 2^p,
 * where p is num_get_default_prec_bits(). Zero is included and one is excluded. Returns an invalid value
 * if p is outside MPFR's supported range, the random source cannot be initialised, or payload allocation fails.
 * @note Uses the automatically seeded libsodium random source and fills all p bits directly, without
 * conversion through double or qfloat_t. Release with num_destroy(), or the active numeric scope.
 * Independent calls follow number_t's ordinary ownership and default-precision threading rules; do not
 * change the process-wide default precision concurrently with construction. No manual seed is required.
 */
number_t num_rand(void);

number_t num_create_from_long(long value);
number_t num_create_from_frac(long numerator, long denominator);
number_t num_create_from_double(double value);
number_t num_create_from_cdouble(double _Complex value);
number_t num_create_from_qfloat(qfloat_t value);
number_t num_create_from_qcomplex(qcomplex_t value);

/**
 * @brief Parses text into the most suitable numeric representation.
 *
 * Accepted forms include:
 *
 * - integers such as `42` or `-7`
 * - rationals of the form `a/b`, such as `5/6`
 * - decimal or scientific real values such as `32.123` or `1e-23`
 * - complex values of the forms `a + bi`, `a - bi`, or `bi`
 *
 * Examples accepted by the current parser:
 *
 * - `1 + i`
 * - `1 - i`
 * - `1e-23 + 2.3e12i`
 * - `1e-23 + (2.3e12)i`
 * - `3i`
 * - `1/2 - 3/2i`
 *
 * Examples not accepted by the current parser:
 *
 * - `1/i`
 *
 * Returns a live `number_t` by value. On parse failure, returns an invalid
 * `number_t`.
 */
number_t num_create_from_string(const char *text);

/**
 * @brief Parse a number from a string object.
 *
 * This is the string_t-based counterpart to num_create_from_string(). It
 * accepts the same literal forms while avoiding C-string parsing once callers
 * already hold text as a string_t. The input is borrowed and is not modified.
 *
 * @param text  Number literal to parse. Must not be @c NULL.
 * @return      Live parsed value, or an invalid number on parse failure.
 */
number_t num_create_from_text(const string_t *text);

/**
 * @brief Return the canonical text spelling for a recognised shared constant.
 *
 * The returned pointer is process-lifetime static storage owned by the
 * library. It is intended for serialisation layers that need a compact,
 * stable spelling for named constants. Mathematical spellings such as `π`
 * are preferred.
 *
 * @param value  Number to inspect.
 * @return       Canonical spelling, or @c NULL if @p value is not a
 *               recognised shared constant.
 */
const char *num_constant_name(number_t value);

/**
 * @brief Parse a recognised shared constant spelling from a string object.
 *
 * Accepts canonical mathematical spellings such as `π`, `γ`, `√2`, and
 * typeable Greek aliases such as `@pi`, `@gamma`, and `@phi`. The `@` prefix
 * is reserved for Greek aliases; non-Greek constants use ordinary names such
 * as `e`, `i`, `inf`, `ln2`, and `sqrt2`.
 * One optional leading `+` is accepted; repeated or combined leading signs are rejected.
 *
 * @param text  Constant spelling to parse.
 * @param out   Receives a live `number_t` on success. Must not be @c NULL.
 * @return      @c true on success, @c false when @p text is not a recognised
 *              constant spelling.
 * @note The successful output is an owned handle released with num_destroy(). Failure leaves @p out unchanged.
 */
bool num_constant_value_text(const string_t *text, number_t *out);

/**
 * @brief Convenience wrapper for parsing a recognised shared constant.
 *
 * This accepts a C string for user convenience, then delegates to the
 * string_t-based parser.
 *
 * @param text  Constant spelling to parse.
 * @param out   Receives a live `number_t` on success. Must not be @c NULL.
 * @return      @c true on success, @c false when @p text is not a recognised
 *              constant spelling.
 * @note Accepts the same optional leading `+` as num_constant_value_text(). The successful output is an owned
 * handle released with num_destroy(); failure leaves @p out unchanged.
 */
bool num_constant_value(const char *text, number_t *out);

/** @name Shared constants
 * Process-lifetime immutable `number_t` values.
 *
 * These constants may be copied by value:
 *
 * ```c
 * number_t x = NUM_PI;
 * ```
 *
 * Calling `num_destroy()` on a local copy is always safe. Callers must not
 * pass the global constant objects themselves by address to mutating APIs.
 * @{
 */

extern const number_t NUM_ZERO;         /**< exact 0 */
extern const number_t NUM_ONE;          /**< exact 1 */
extern const number_t NUM_NEG_ONE;      /**< exact -1 */
extern const number_t NUM_HALF;         /**< exact ½ */
extern const number_t NUM_ONE_AND_HALF; /**< exact ³/₂ */
extern const number_t NUM_ONE_THIRD;    /**< exact ⅓ */
extern const number_t NUM_QUARTER;      /**< exact ¼ */
extern const number_t NUM_ONE_SIXTH;    /**< exact ⅙ */
extern const number_t NUM_ONE_EIGHTH;   /**< exact ⅛ */
extern const number_t NUM_ONE_TENTH;    /**< exact ¹/₁₀ */
extern const number_t NUM_TWO;          /**< exact 2 */
extern const number_t NUM_TEN;          /**< exact 10 */
extern const number_t NUM_NAN;          /**< NaN */
extern const number_t NUM_INF;          /**< +∞ */
extern const number_t NUM_NINF;         /**< -∞ */

/** @name Circular constants
 * Constants built from `pi`.
 * @{
 */
extern const number_t NUM_PI;       /**< π */
extern const number_t NUM_2PI;      /**< 2π */
extern const number_t NUM_PI_2;     /**< π/2 */
extern const number_t NUM_NEG_PI_2; /**< -π/2 */
extern const number_t NUM_PI_4;     /**< π/4 */
extern const number_t NUM_3PI_4;    /**< 3π/4 */
extern const number_t NUM_PI_6;     /**< π/6 */
extern const number_t NUM_PI_3;     /**< π/3 */
extern const number_t NUM_2_PI;     /**< 2/π */
/** @} */

/** @name Exponential and logarithmic constants
 * Constants built from `e` and natural logarithms.
 * @{
 */
extern const number_t NUM_E;                /**< e */
extern const number_t NUM_INV_E;            /**< 1/e */
extern const number_t NUM_NEG_INV_E;        /**< -1/e */
extern const number_t NUM_LN2;              /**< ln(2) */
extern const number_t NUM_LN10;             /**< ln(10) */
extern const number_t NUM_INVLN2;           /**< 1/ln(2) */
extern const number_t NUM_EULER_MASCHERONI; /**< Euler-Mascheroni γ */
extern const number_t NUM_PHI;              /**< golden ratio φ */
/** @} */

/**
 * @brief Immortal Catalan constant G, with correctly rounded MPFR materialisation.
 * @details Lazily evaluated at the selected precision; clones share the immortal handle. Use num_const_prec()
 * for an owned precision snapshot. Releasing a borrowed handle with num_destroy() is harmless.
 */
extern const number_t NUM_CATALAN;

/**
 * @brief Immortal Apéry constant ζ(3), with correctly rounded MPFR materialisation.
 * @details Lazily evaluated at the selected precision; clones share the immortal handle. Use num_const_prec()
 * for an owned precision snapshot. Releasing a borrowed handle with num_destroy() is harmless.
 */
extern const number_t NUM_APERY;

/** @name Root and Gaussian-normalisation constants
 * Algebraic roots and common constants from Gaussian / gamma-function formulae.
 * @{
 */
extern const number_t NUM_SQRT_HALF;            /**< √(1/2) */
extern const number_t NUM_SQRT2;                /**< √2 */
extern const number_t NUM_SQRT3;                /**< √3 */
extern const number_t NUM_SQRT2_OVER_TWO;       /**< √2/2 */
extern const number_t NUM_SQRT3_OVER_TWO;       /**< √3/2 */
extern const number_t NUM_SQRT_2PI;             /**< √(2π) */
extern const number_t NUM_SQRT_PI;              /**< √π */
extern const number_t NUM_SQRT_PI_OVER_TWO;     /**< √(π/2) */
extern const number_t NUM_SQRT1ONPI;            /**< 1/√π */
extern const number_t NUM_2_SQRTPI;             /**< 2/√π */
extern const number_t NUM_NEG_TWO_OVER_SQRT_PI; /**< -2/√π */
extern const number_t NUM_INV_SQRT_2PI;         /**< 1/√(2π) */
extern const number_t NUM_LOG_SQRT_2PI;         /**< log(√(2π)) */
extern const number_t NUM_LN_2PI;               /**< ln(2π) */
extern const number_t NUM_PI_SQUARED;           /**< π² */
extern const number_t NUM_2PI_CUBED;            /**< (2π)³ */
/** @} */

extern const number_t NUM_I;     /**< i */
extern const number_t NUM_NEG_I; /**< -i */
/** @} */

/**
 * @brief Returns an owning `number_t` representing `10^exponent10`.
 *
 * Call `num_destroy(&value)` when finished with the returned value.
 */
number_t num_pow10(int exponent10);

/** @name Exact physical and conventional constants (SI-valued, immortal scalars)
 * These carry no dimensions; use quantity_new() to attach the documented units.
 * num_destroy() is harmless on copies. num_const() materialises at the selected
 * precision and rational-size budget without changing these exact definitions.
 * @{
 */
/** @brief Exact speed of light in vacuum, 299792458 m/s. */
extern const number_t NUM_SPEED_OF_LIGHT;

/** @brief Exact positive elementary charge, 1.602176634 × 10⁻¹⁹ C. */
extern const number_t NUM_ELEMENTARY_CHARGE;

/** @brief Exact Planck constant, 6.62607015 × 10⁻³⁴ J s. */
extern const number_t NUM_PLANCK;

/** @brief Exact Boltzmann constant, 1.380649 × 10⁻²³ J/K. */
extern const number_t NUM_BOLTZMANN;

/** @brief Exact Avogadro constant, 6.02214076 × 10²³ mol⁻¹. */
extern const number_t NUM_AVOGADRO;

/** @brief Exact conventional standard gravity, 9.80665 m/s²; not local gravity. */
extern const number_t NUM_STANDARD_GRAVITY;

/** @brief Exact astronomical unit in metres. */
extern const number_t NUM_ASTRONOMICAL_UNIT;

/** @brief Exact Julian year in seconds (365.25 days). */
extern const number_t NUM_JULIAN_YEAR;
/** @} */

/**
 * @brief Extract independently owned exact integer numerator and positive denominator.
 *
 * Accepts exact integers and rationals, including immortal constants, without
 * applying the floating-point precision budget. Outputs must be distinct,
 * initialised number_t objects and are replaced only on success. Inexact,
 * complex or invalid input returns false and leaves both outputs unchanged.
 */
bool num_get_fraction_parts(number_t value, number_t *numerator, number_t *denominator);

/**
 * @brief Returns an independent live copy of a `number_t`.
 *
 * Use this when a duplicated value must later be destroyed independently from
 * the original.
 */
number_t num_clone(const number_t number);

/**
 * @brief Materialises a named constant using the current default precision policy.
 *
 * Integers and rationals within the selected rational-size budget remain exact.
 * Larger rational constants are rounded without modifying their immortal definitions.
 * Inexact multiprecision constants such as `NUM_PI` or `NUM_E` are realised at
 * the library's current default working precision.
 */
number_t num_const(number_t constant);

/**
 * @brief Materialises a named constant at an explicit binary precision.
 *
 * This is the direct way to request a multiprecision constant such as `NUM_PI`
 * or `NUM_I` at a specific number of bits. Integers remain exact; rational
 * materialisation uses the requested precision's size budget, not the global one.
 * Inexact multiprecision constants are rebuilt or copied at `precision_bits`.
 * Passing `0` uses the current default working precision instead.
 */
number_t num_const_prec(number_t constant, size_t precision_bits);

/**
 * @brief Materialises a named constant at an explicit decimal-significance target.
 *
 * This behaves like `num_const_prec()`, but the requested precision is given in
 * significant decimal digits instead of bits. Exact constants remain exact;
 * inexact multiprecision constants are realised at a binary precision large
 * enough to represent at least `significant_digits` decimal digits.
 */
number_t num_const_prec_digits(number_t constant, size_t significant_digits);

/**
 * @brief Releases any owned payload and resets a number to the invalid state.
 *
 * Call this exactly once for each live owning `number_t` value when it is no
 * longer needed. It is safe to call on an already-cleared value.
 *
 * Because `number_t` uses shallow by-value copies, callers must avoid destroying
 * multiple aliases of the same underlying payload unless they first made an
 * independent copy with `num_clone()`.
 */
void num_destroy(number_t *number);

/** @brief Release a numeric payload through the generic lifetime dispatcher, as for num_destroy(). */
void num_destroy_slow(number_t *number);
/** @} */

/** @name Temporary scopes
 * Implicit scopes for temporary heap-backed numeric results.
 *
 * Outside any active scope, constructors and arithmetic helpers behave as
 * usual and callers should release returned live values with `num_destroy()`.
 *
 * Inside an active scope, newly created heap-backed results are reclaimed
 * automatically when the scope is left. Such temporaries must not outlive the
 * scope unless they are detached from it first with `num_scope_detach()`.
 * Detaching a plain heap-backed scoped value transfers that existing value out
 * of the scope. Detaching an arena-backed scoped value materialises an
 * ordinary owning copy so it can survive scope teardown safely.
 *
 * In hot paths, scopes work best for short-lived intermediates. Rolling state
 * that is updated repeatedly should usually remain an ordinary owned value and
 * be destroyed explicitly when replaced, rather than being repeatedly detached.
 *
 * On compilers that support `__attribute__((cleanup(...)))`, `NUM_SCOPE(name)`
 * declares a local scope handle, enters it immediately, and leaves it
 * automatically on block exit.
 *
 * Scopes are nestable and must be left in last-in, first-out order.
 * @{
 */
num_scope_t *num_scope_enter(void);
void num_scope_leave(num_scope_t **scope);
bool num_scope_is_active(void);
number_t num_scope_detach(number_t value);

#define NUM_SCOPE(name) __attribute__((cleanup(num_scope_leave))) num_scope_t *name = num_scope_enter()
/** @} */

/** @name Precision, setup, and conversion
 * Setter functions mutate an existing destination in place.
 *
 * Precision setters affect only backends where precision is meaningful.
 * Exact integer and rational representations may treat such requests as
 * metadata no-ops.
 *
 * All setters in this section return:
 * - `0` on success
 * - `-1` on invalid input or unsupported conversion
 *
 * Getter functions in this section return the requested value directly.
 * For precision getters, a result of `0` means that precision is not
 * meaningful for the current backend.
 * @{
 */

/**
 * @brief Set the global multiprecision working precision and wildcard format-mask display budget.
 * @param precision_bits Non-zero binary significand precision for subsequent numerical work.
 * @return Zero on success, or -1 for zero; failure leaves both defaults unchanged. Acquires no resources.
 * @note Existing values retain their precision. #(*) mask runs read the updated digit budget per render.
 * Coordinate changes with concurrent numerical users; this process-wide setting is not thread-local.
 */
int num_set_default_prec_bits(size_t precision_bits);

/**
 * @brief Read the global multiprecision working precision in binary significand bits.
 * @return Current non-zero precision; no failure or ownership transfer occurs.
 * @note Coordinate access with concurrent changes to the process-wide numerical default.
 */
size_t num_get_default_prec_bits(void);

/**
 * @brief Set global working precision and the wildcard mask budget using decimal significant digits.
 * @param significant_digits Non-zero requested decimal precision, converted to sufficient binary precision.
 * @return Zero on success, or -1 for invalid precision; failure leaves defaults unchanged. Acquires no resources.
 * @note Existing values retain their precision. Global #(*) mask counts are read when rendering.
 * Coordinate changes with concurrent numerical users; this process-wide setting is not thread-local.
 */
int num_set_default_prec_digits(size_t significant_digits);

/**
 * @brief Read the decimal significant-digit budget corresponding to global working precision.
 * @return Binary precision converted to decimal digits using the numerical precision convention.
 * @note Allocates nothing and transfers no ownership; coordinate with concurrent changes to the global default.
 */
size_t num_get_default_prec_digits(void);

/** Per-value working precision, expressed in bits or decimal digits. */
int num_set_prec_bits(number_t *number, size_t precision_bits);
size_t num_get_prec_bits(const number_t number);

/**
 * @brief Returns the effective working precision in bits.
 *
 * Unlike `num_get_prec_bits()`, exact backends return the precision they should
 * participate with when mixed into inexact numeric work.
 */
size_t num_get_effective_prec_bits(const number_t number);
int num_set_prec_digits(number_t *number, size_t significant_digits);
size_t num_get_prec_digits(const number_t number);

/** In-place value replacement helpers. */
int num_set_long(number_t *number, long value);
int num_set_frac(number_t *number, long numerator, long denominator);
int num_set_double(number_t *number, double value);
int num_set_cdouble(number_t *number, double _Complex value);
int num_set_qfloat(number_t *number, qfloat_t value);
int num_set_qcomplex(number_t *number, qcomplex_t value);

/**
 * @brief Replaces a number by parsing the same literal forms as `num_create_from_string()`.
 *
 * Returns `0` on success and `-1` on invalid input or parse failure.
 */
int num_set_from_string(number_t *number, const char *text);

/**
 * @brief Replaces a number by parsing text from a string object.
 *
 * This is the string_t-based counterpart to num_set_from_string().
 *
 * Returns `0` on success and `-1` on invalid input or parse failure.
 */
int num_set_from_text(number_t *number, const string_t *text);

/**
 * @brief Formats a numeric value as a newly allocated string object.
 *
 * Returns a newly allocated string that must be released with `string_free()`.
 */
string_t *num_to_string(const number_t number);

/**
 * @brief Format a finite real angle as degrees, minutes and seconds without changing its stored value.
 * @param angle Borrowed real angle; complex values with zero imaginary part are accepted.
 * @param radians True for radian input, false for degree input; output always uses degree symbols.
 * @param decimal_places Maximum fractional second places from 0 to 100000, or -1 for a precision-derived default.
 * @return Owned UTF-8 text released with string_free(), or NULL with errno set for invalid arguments, excessive
 * precision/range or allocation failure. The sign applies to the whole angle; signed zero is retained.
 * @note Rounds total arcseconds before decomposition, carrying into minutes/degrees. Trailing fractional zeros
 * are omitted. Angles are not reduced modulo a turn. Numeric context is restored; use the normal number_t
 * threading rules. The dms presentation in fmt_print() interprets unqualified numerical input as radians.
 */
string_t *num_to_dms(number_t angle, bool radians, int decimal_places);

/**
 * @brief Convert a real numeric value to a machine double.
 * @param number Borrowed value, including complex storage with an exactly zero imaginary component; not modified.
 * @return Rounded double, or NAN for an invalid or non-real input. Values outside the double range may overflow.
 * @note No ownership transfers. The caller retains its input; conversion does not change the default precision.
 */
double num_to_double(const number_t number);

/**
 * @brief Convert a real numeric value to a double-double scalar.
 * @param number Borrowed value, including complex storage with an exactly zero imaginary component; not modified.
 * @return Rounded qfloat_t, or QF_NAN for an invalid or non-real input. Values outside its range may overflow.
 * @note No ownership transfers. The caller retains its input; conversion does not change the default precision.
 */
qfloat_t num_to_qfloat(const number_t number);
/** @} */

/** @name Formatted output
 * `number_t` values participate in the library's formatted output helpers.
 *
 * The `%n` conversion prints a pretty human-readable representation.
 * The `%N` conversion prefers scientific notation for floating-point and
 * complex backends and otherwise falls back to the ordinary exact form.
 *
 * Width and precision follow the library's floating formatting rules when the
 * active backend is floating-point or complex. For exact integer and rational
 * backends, floating-style precision specifiers are ignored.
 *
 * Return values follow the corresponding `printf` / `snprintf` conventions.
 * @{
 */

/** @brief `%n` / `%N` formatting helper returning a newly allocated string. */
string_t *num_vsprintf_text(const char *fmt, va_list ap);

/** @brief `%n` / `%N` formatting helper returning a newly allocated string. */
string_t *num_sprintf_text(const char *fmt, ...);

/** @brief `%n` / `%N` formatting helpers. `number_t` arguments are passed by value. */
int num_vsprintf(char *out, size_t out_size, const char *fmt,
                 va_list ap);                                      /**< caller-provided buffer, `va_list` form */
int num_sprintf(char *out, size_t out_size, const char *fmt, ...); /**< caller-provided buffer, variadic form */

/**
 * @brief Print native number conversions to standard output using the retained printf-style interface.
 * @param fmt Borrowed format string; number conversions consume borrowed number_t values.
 * @param ... Arguments matching the format, evaluated once and retained only for this call.
 * @return Written byte count, or -1 on formatting or output failure; no ownership is transferred.
 * @deprecated Use fmt_print() with FMT() bindings; this interface remains available for compatibility.
 */
int num_printf(const char *fmt, ...) MARS_DEPRECATED("Use fmt_print() with FMT() bindings instead.");
/** @} */

/** @name Queries and comparisons
 * Query helpers inspect the current stored value.
 *
 * Equality is supported across mixed backends through the generic promotion
 * rules. Ordering (`num_lt`, `num_le`, `num_gt`, `num_ge`, `num_cmp`) is only
 * meaningful for real values; if either operand is non-real, the relational
 * predicates return `false` and `num_cmp` returns `0`.
 *
 * These functions do not take ownership of their inputs and never mutate the
 * passed values.
 *
 * Predicate functions return `true` or `false`. Scalar getters return the
 * requested property directly. Comparison functions return either a boolean
 * relation result or, for `num_cmp(...)`, an integer ordering result.
 * @{
 */
/**
 * @brief Test whether storage retains an exact integer or rational mathematical value.
 * @param number Borrowed numeric value; never changed or retained.
 * @return True for exact integer/fraction storage, including a complex value with two exact components;
 * false for invalid values and any value containing a floating-point component. Display metadata is independent:
 * a floating function may return an exact stored constant with a floating display category.
 */
bool num_is_exact(const number_t number);
bool num_is_real(const number_t number);
bool num_is_integer(const number_t number);
bool num_is_finite(const number_t number);
bool num_is_nan(const number_t number);
bool num_is_inf(const number_t number);
bool num_is_zero(const number_t number);
bool num_is_one(const number_t number);

short num_get_sign(const number_t number);
long num_get_exponent2(const number_t number);
size_t num_get_mantissa_bits(const number_t number);
bool num_get_mantissa_u64(const number_t number, uint64_t *out);
int num_sign(const number_t number);

bool num_eq(const number_t a, const number_t b);
bool num_lt(const number_t a, const number_t b);
bool num_le(const number_t a, const number_t b);
bool num_gt(const number_t a, const number_t b);
bool num_ge(const number_t a, const number_t b);
int num_cmp(const number_t a, const number_t b);
/** @} */

/** @name Core arithmetic
 * Every function in this section returns an owning `number_t` by value. Call
 * `num_destroy(&result)` when finished with it.
 *
 * Binary operations may promote operands internally to a common backend before
 * evaluating the operation.
 *
 * Input values are passed by value but are treated as borrowed read-only
 * handles. Implementations must not clear or otherwise destroy them.
 * @{
 */
number_t num_neg(const number_t number);
number_t num_abs(const number_t number);
number_t num_inv(const number_t number);
number_t num_conj(const number_t number);
number_t num_real_part(const number_t number);
number_t num_imag_part(const number_t number);
number_t num_arg(const number_t number);

/** @brief Add two values using their existing backend and precision rules. */
number_t num_add(const number_t a, const number_t b);

/** @brief Subtract two values using their existing backend and precision rules. */
number_t num_sub(const number_t a, const number_t b);

/** @brief Multiply two values using their existing backend and precision rules. */
number_t num_mul(const number_t a, const number_t b);

/** @brief Divide two values using their existing backend and precision rules. */
number_t num_div(const number_t a, const number_t b);

/** @brief Add two values through the generic dispatcher, as for num_add(). */
number_t num_add_slow(const number_t a, const number_t b);

/** @brief Subtract two values through the generic dispatcher, as for num_sub(). */
number_t num_sub_slow(const number_t a, const number_t b);

/** @brief Multiply two values through the generic dispatcher, as for num_mul(). */
number_t num_mul_slow(const number_t a, const number_t b);

/** @brief Divide two values through the generic dispatcher, as for num_div(). */
number_t num_div_slow(const number_t a, const number_t b);
number_t num_add_long(const number_t number, long value);
number_t num_mul_long(const number_t number, long value);
number_t num_pow(const number_t base, const number_t exponent);
number_t num_pow_int(const number_t base, int exponent);
number_t num_ldexp(const number_t number, int exponent2);
/** @} */

/** @name Exact integer and number-theory helpers
 * These helpers accept exact integer `number_t` inputs. Value-returning
 * helpers return `NUM_NAN` when given unsupported inputs such as fractions,
 * inexact values, negative factorial arguments, or zero moduli.
 * @{
 */
number_t num_factorial(unsigned long n);

/**
 * @brief Evaluate the selected inverse of factorial: y >= Gamma(x_min); returns x >= x_min - 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_factorialinv(number_t y);
number_t num_fibonacci(unsigned long n);

/**
 * @brief Returns the integer partition count `p(n)` exactly.
 *
 * `p(n)` counts the ways to write non-negative integer `n` as a sum of
 * positive integers, ignoring order. Negative exact integers return `0`;
 * unsupported inputs, including fractions and inexact values, return
 * `NUM_NAN`.
 * @param number Borrowed exact integral argument; never modified or consumed.
 * @return Independently owned exact integer, or NaN for unsupported input, allocation failure,
 * cancellation, deadline/work exhaustion or failure to certify an integer. Release with num_destroy(&result).
 * Small arguments use Euler's recurrence; larger single values use a Rademacher series with outward-rounded
 * arithmetic and a proved tail bound. Precision is chosen for certification, independently of display precision.
 * Both algorithms cooperate with the current computation_t; cancellation never publishes a partial count.
 * Independent calls retain no shared table and do not change the caller's numerical precision.
 */
number_t num_partition(const number_t number);
number_t num_isqrt(const number_t number);

number_t num_gcd(const number_t a, const number_t b);
number_t num_lcm(const number_t a, const number_t b);
number_t num_mod(const number_t number, const number_t modulus);
int num_divmod(const number_t number, const number_t divisor, number_t *quotient, number_t *remainder);
int num_gcdext(const number_t a, const number_t b, number_t *gcd_out, number_t *x_out, number_t *y_out);

/**
 * @brief Compute exact modular exponentiation without constructing the unreduced power.
 * @param[in] base Borrowed exact integer base; not changed or consumed.
 * @param[in] exponent Borrowed non-negative exact integer exponent; not changed or consumed.
 * @param[in] modulus Borrowed positive exact integer modulus; not changed or consumed.
 * @return Owned exact integer residue, released with num_destroy(), or NUM_NAN for invalid inputs or allocation
 * failure. Arbitrary-width integers are retained without conversion to floating point; modulus one returns zero.
 * Evaluation uses the calling thread's number scope and does not modify global precision.
 */
number_t num_powmod(const number_t base, const number_t exponent, const number_t modulus);
number_t num_modinv(const number_t number, const number_t modulus);

bool num_is_prime(const number_t number);
number_primality_t num_prove_prime(const number_t number);
number_t num_next_prime(const number_t number);
number_t num_prev_prime(const number_t number);

/**
 * @brief Factorise a positive exact integer, honouring the current computation control.
 * @param[in] number Borrowed exact integer; its value is not changed or consumed.
 * @return Owned complete factorisation, released with num_factors_free(), or NULL for invalid input,
 * allocation failure, cancellation, an exhausted work budget or a deadline. One returns an empty factor list.
 * No partial factorisation is returned. Uncontrolled calls have no fixed work or operand bit-length limit;
 * runtime depends on the prime factors. A scoped computation_run() can bound trial division and factor removal.
 */
number_factors_t *num_factors(const number_t number);

/**
 * @brief Release a factorisation and every independently owned prime value it contains.
 * @param[in] factors Owned factorisation to consume; NULL is accepted. Do not use its items afterwards.
 */
void num_factors_free(number_factors_t *factors);

size_t num_bit_length(const number_t number);
bool num_test_bit(const number_t number, size_t bit_index);
number_t num_set_bit(const number_t number, size_t bit_index);
number_t num_clear_bit(const number_t number, size_t bit_index);
number_t num_bit_not(const number_t number);
number_t num_bit_and(const number_t a, const number_t b);
number_t num_bit_or(const number_t a, const number_t b);
number_t num_bit_xor(const number_t a, const number_t b);
number_t num_shl(const number_t number, long bits);
number_t num_shr(const number_t number, long bits);
/** @} */

/** @name Elementary functions
 * Functions returning `number_t` in this section return an owning value by
 * value. Call `num_destroy(&result)` when finished with it.
 *
 * If a backend does not support an operation natively, the implementation may
 * promote to a richer floating or complex backend first.
 * @{
 */
number_t num_exp(const number_t number);
number_t num_log(const number_t number);

/**
 * @brief Return the principal natural logarithm of @p number.
 *
 * This is a shorthand for num_log().
 *
 * @param number Input value.
 * @return The same owning value as num_log(number).
 */
number_t num_ln(const number_t number);
number_t num_log10(const number_t number);

/**
 * @brief Return the principal common logarithm of @p number.
 *
 * This is a shorthand for num_log10().
 *
 * @param number Input value.
 * @return The same owning value as num_log10(number).
 */
number_t num_lg(const number_t number);
number_t num_sqrt(const number_t number);

/**
 * @brief Return the single principal cube root of @p number.
 *
 * Negative real inputs are promoted to the complex domain.
 */
number_t num_cubrt(const number_t number);

/**
 * @brief Return the single principal root of @p number with integer order @p order.
 *
 * The order must be a real integer greater than one. Negative real radicands
 * are promoted to the complex domain.
 */
number_t num_root(const number_t number, const number_t order);

/** @brief Return the square, preserving exact integer and rational arithmetic within the precision budget. */
number_t num_sqr(const number_t number);
number_t num_floor(const number_t number);

/** @brief Round to the nearest integer, with exact halves away from zero; round complex components separately. */
number_t num_round(const number_t number);

/** Round to n decimal places (negative n rounds to powers of ten), with halves away from zero. */
number_t num_roundn(const number_t number, int n);

/** Round each real or complex component to n significant decimal digits; zero digits returns NaN. */
number_t num_rounds(const number_t number, unsigned int n);

number_t num_ceil(const number_t number);

/**
 * @brief Return the real sign or finite complex direction without reducing the input's numeric precision.
 * @param argument Borrowed real or complex input, left unchanged.
 * @return An owning argument/abs(argument) for finite nonzero complex inputs, or an exact -1, zero or +1
 * for real inputs, including signed infinities. Either signed zero gives exact zero. NaN inputs and
 * non-real infinities return NaN. Release the result with num_destroy(). Intermediate scaling avoids overflow.
 */
number_t num_sgn(number_t argument);

/** @brief Unit step, with value one half at zero; non-real inputs are undefined. */
number_t num_step(number_t argument);

/** @brief Unit-width rectangular pulse, with half-height endpoints. */
number_t num_rect(number_t argument);

/** @brief Unit-height triangular pulse supported on the interval [-1, 1]. */
number_t num_tri(number_t argument);

/** @brief Even unit-radius aperture profile, with half-height endpoints. */
number_t num_circ(number_t argument);

/** @brief Normalised sinc sin(pi*x)/(pi*x), continued by one at zero. */
number_t num_sinc(number_t argument);

/**
 * @brief Evaluate the selected inverse of sinc: 0 <= y <= 1; returns x in [0, 1] for sin(pi*x)/(pi*x).
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_invsinc(number_t y);
number_t num_mul_pow10(const number_t number, int exponent10);
number_t num_hypot(const number_t a, const number_t b);

/**
 * @brief Computes `sin(x)` and `cos(x)` into caller-provided outputs.
 *
 * `sin_out` and `cos_out` must point to fresh or already-cleared `number_t`
 * objects, such as values returned by `num_new()`. This function does not
 * release any existing live contents in those outputs; callers remain
 * responsible for clearing them first if needed.
 */
int num_sincos(const number_t x, number_t *sin_out, number_t *cos_out);
number_t num_sin(const number_t number);
number_t num_cos(const number_t number);
number_t num_tan(const number_t number);
number_t num_sec(const number_t number);
number_t num_cosec(const number_t number);
number_t num_cot(const number_t number);
number_t num_versin(const number_t number);
number_t num_vercos(const number_t number);
number_t num_coversin(const number_t number);
number_t num_covercos(const number_t number);
number_t num_haversin(const number_t number);
number_t num_havercos(const number_t number);
number_t num_hacoversin(const number_t number);
number_t num_hacovercos(const number_t number);
number_t num_atan(const number_t number);
number_t num_atan2(const number_t y, const number_t x);
number_t num_asin(const number_t number);
number_t num_acos(const number_t number);
number_t num_asec(const number_t number);
number_t num_acosec(const number_t number);
number_t num_acot(const number_t number);
number_t num_arcversin(const number_t number);
number_t num_arcvercos(const number_t number);
number_t num_arccoversin(const number_t number);
number_t num_arccovercos(const number_t number);
number_t num_archaversin(const number_t number);
number_t num_archavercos(const number_t number);
number_t num_archacoversin(const number_t number);
number_t num_archacovercos(const number_t number);
number_t num_sinh(const number_t number);
number_t num_cosh(const number_t number);

/**
 * @brief Computes `sinh(x)` and `cosh(x)` into caller-provided outputs.
 *
 * `sinh_out` and `cosh_out` must point to fresh or already-cleared `number_t`
 * objects, such as values returned by `num_new()`. This function does not
 * release any existing live contents in those outputs; callers remain
 * responsible for destroying them first if needed.
 */
int num_sinhcosh(const number_t x, number_t *sinh_out, number_t *cosh_out);
number_t num_tanh(const number_t number);
number_t num_sech(const number_t number);
number_t num_cosech(const number_t number);
number_t num_coth(const number_t number);
number_t num_asinh(const number_t number);
number_t num_acosh(const number_t number);
number_t num_atanh(const number_t number);
number_t num_asech(const number_t number);
number_t num_acosech(const number_t number);
number_t num_acoth(const number_t number);
/** @} */

/** @name Special functions
 * Every function in this section returns an owning `number_t` by value. Call
 * `num_destroy(&result)` when finished with it.
 *
 * Special functions typically promote to the richest available backend needed
 * to evaluate the requested function.
 * @{
 */
number_t num_gamma(const number_t number);
number_t num_lgamma(const number_t number);

/**
 * @brief Evaluate the selected inverse of lgamma: y >= log Gamma(x_min); returns x >= x_min, where digamma(x_min) = 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_lgammainv(number_t y);

/**
 * @brief Invert log gamma on its decreasing positive branch, returning 0 < x <= x_min.
 * @param y Borrowed target value; real y must be at least log Gamma(x_min).
 * @return Owned result; release with num_destroy(). NaN denotes a domain, convergence, work-limit or cancellation failure.
 * The selected real branch defines the complex continuation; the input and global precision are unchanged.
 */
number_t num_lgammainv_m1(number_t y);

number_t num_digamma(const number_t number);

/**
 * @brief Evaluate the selected inverse of digamma: all finite real y; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_digammainv(number_t y);

/**
 * @brief Evaluate the q-digamma function using the widest participating backend.
 *
 * @param q Scalar base.
 * @param z Scalar argument.
 * @return An owning number containing @f$\psi_q(z)@f$, or NaN outside the implemented domain.
 */
number_t number_qdigamma(const number_t q, const number_t z);

/**
 * @brief Evaluate the q-digamma function.
 *
 * This is the conventional @c num_ alias of number_qdigamma().
 *
 * @param q Scalar base.
 * @param z Scalar argument.
 * @return An owning number containing @f$\psi_q(z)@f$, or NaN outside the implemented domain.
 */
number_t num_qdigamma(const number_t q, const number_t z);

/**
 * @brief Evaluate MARS's explicitly defined generalised Lambert sum, lambert_S.
 * @param a Borrowed polylogarithm multiplier.
 * @param q Borrowed non-zero base; powers use its principal logarithm.
 * @param z Borrowed initial coordinate.
 * @param weight Borrowed integer polynomial weight in [0,64].
 * @param order Borrowed integer polylogarithm order in [-32,32].
 * @param count Borrowed integer term count in [0,100000], or positive infinity.
 * @return Owned sum of (n+z)^weight Li_order(a q^(n+z)), starting at n=0. Infinite sections require
 * |q|<1. Invalid inputs, poles, exhausted work or non-convergence return NaN. Release with num_destroy(),
 * or use an enclosing NUM_SCOPE. The parameter convention is a MARS definition, not a standard named
 * special function. Inputs are unchanged; scratch storage and temporary precision are thread-local.
 */
number_t num_lambert_S(number_t a, number_t q, number_t z, number_t weight, number_t order, number_t count);

/**
 * @brief Evaluate trigamma with guarded multiprecision real and complex asymptotics.
 * @param number Argument, retained by the caller; non-positive integers are poles.
 * @return Owning first polygamma, or NaN at a pole or on exhausted convergence guards.
 * Release with num_destroy(), or use an enclosing NUM_SCOPE. The input is not consumed or modified.
 */
number_t num_trigamma(const number_t number);

/**
 * @brief Evaluate the selected inverse of trigamma: y > 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_trigammainv(number_t y);
/**
 * @brief Evaluate the second polygamma with guarded multiprecision real and complex asymptotics.
 * @param number Argument, retained by the caller; non-positive integers are poles.
 * @return Owning second polygamma, or NaN at a pole or on exhausted convergence guards.
 * Release with num_destroy(), or use an enclosing NUM_SCOPE. The input is not consumed or modified.
 */
number_t num_tetragamma(const number_t number);

/**
 * @brief Evaluate the selected inverse of tetragamma: y < 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_tetragammainv(number_t y);
/**
 * @brief Evaluate an integral-order derivative of digamma without narrowing multiprecision operands.
 * @param order Derivative order, with zero denoting digamma.
 * @param number Argument, retained by the caller; non-positive integers are poles.
 * @return Owning polygamma value, or NaN at a pole or on exhausted convergence guards.
 * Release with num_destroy(), or use an enclosing NUM_SCOPE. The input is not consumed or modified.
 */
number_t num_polygamma(unsigned int order, const number_t number);

/**
 * @brief Evaluate the analytically continued Riemann zeta function.
 *
 * @param number Real or complex argument; 1 is the simple pole.
 * @return An owning number containing ζ(number).
 */
number_t num_zeta(const number_t number);

/**
 * @brief Evaluate the real inverse of zeta, falling back to the first upper non-real preimage.
 * @param y Borrowed target. Real y > 1 selects the real exponent > 1; finite real y <= 1 selects
 * num_zetainvn(y, 1). Non-real targets retain the continuation of the existing real inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_zetainv(number_t y);

/**
 * @brief Select a non-real Riemann-zeta preimage by its imaginary height at the supplied target.
 * @param y Borrowed finite real or complex target, unchanged and not consumed.
 * @param n Borrowed non-zero real integer. Positive indices count upper-half-plane solutions in
 * increasing imaginary part; negative indices count lower solutions in increasing absolute height.
 * @return Owned complex s with Re(s) > 0 and zeta(s) = y, at y's effective precision; release with
 * num_destroy() or NUM_SCOPE. The index does not raise the target precision. Real solutions and
 * trivial preimages with Re(s) <= 0 are excluded. Indices exceeding 512, heights exceeding 512,
 * unresolved boundary roots or height ties, failed convergence and cancellation return NaN rather
 * than a guessed ordinal. Scratch storage is call-local; shared mathematical coefficients are thread-safe.
 */
number_t num_zetainvn(number_t y, number_t n);

/**
 * @brief Evaluate Riemann zeta and its first derivative together.
 * @param number Borrowed real or complex exponent; its backend and precision are preserved.
 * @param[out] derivative Pointer receiving an independently owning derivative; its previous contents
 * are not released. Must not point to the caller's input handle.
 * @return Owning zeta value. Both outputs become NaN for invalid input or exhausted convergence guards.
 * A NULL derivative pointer requests only the value. MPFR and MPC evaluations share their finite sum and
 * Euler–Maclaurin recurrence; other backends retain their ordinary kernels. Release both outputs with
 * num_destroy(), or use NUM_SCOPE. Shared bounded coefficient caches are thread-safe.
 */
number_t num_zeta_pair(const number_t number, number_t *derivative);

/**
 * @brief Evaluate the analytically continued Hurwitz zeta function.
 *
 * @param s Real or complex exponent argument; 1 is the simple pole.
 * @param a Real or complex shift argument on the principal branch.
 * @return An owning number containing ζ(s, a).
 */
number_t num_zetah(const number_t s, const number_t a);

/**
 * @brief Recover the positive shift a in Hurwitz zeta on its positive real monotone branch.
 * @param[in] y Positive target value, borrowed and unchanged.
 * @param s Fixed real exponent greater than 1; borrowed and unchanged.
 * @return Owned scalar; release with num_destroy(). NaN denotes invalid arguments, stopped work or failed convergence.
 */
number_t num_invzetah_a(number_t y, number_t s);

/**
 * @brief Recover the exponent s > 1 in Hurwitz zeta on its positive real monotone branch.
 * @param[in] y Target value; positive, and greater than 1 when the fixed shift is 1.
 * @param a Fixed real shift at least 1; borrowed and unchanged.
 * @return Owned scalar; release with num_destroy(). NaN denotes invalid arguments, stopped work or failed convergence.
 */
number_t num_invzetah_s(number_t y, number_t a);

/** Compute the Lerch transcendent Phi(z,s,a), preserving the numeric backend. */
number_t number_lerch_phi(const number_t z, const number_t s, const number_t a);

/** Compatibility spelling following the existing num_* arithmetic API. */
number_t num_lerch_phi(const number_t z, const number_t s, const number_t a);

/**
 * @brief Evaluate the first Hurwitz zeta derivative with respect to its exponent.
 *
 * @param s Real or complex exponent argument; 1 is the double pole of the derivative.
 * @param a Real or complex shift argument on the principal branch.
 * @return An owning number containing ∂ζ(s, a)/∂s.
 */
number_t num_zatahp(const number_t s, const number_t a);

/**
 * @brief Evaluate the first derivative of the Riemann zeta function.
 *
 * @param number Real or complex argument; 1 is the double pole of the derivative.
 * @return An owning number containing ζ′(number).
 */
number_t num_zetap(const number_t number);

/**
 * @brief Evaluate the selected inverse of zetap: y < 0; returns x > 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_zetapinv(number_t y);
number_t num_dilog(const number_t number);

/**
 * @brief Evaluate the selected inverse of dilog: y <= pi^2/6; returns x <= 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_diloginv(number_t y);

/**
 * @brief Evaluate the integer-order Clausen function at the number's native precision.
 *
 * For real angles, even orders use the sine Fourier series and odd orders the cosine series,
 * with Cl₁(theta) = -log(2 |sin(theta/2)|); evaluation remains entirely real.
 * For nonreal angles the principal polylogarithm difference (even order) or sum (odd order)
 * defines the holomorphic branch described by qc_clausen(). Nonreal points on Re z = 2kπ
 * are excluded. For order >= 2 the derivative is (-1)^order Cl_(order-1).
 * The C API requires an explicit order; num_clausen2(theta) selects order two.
 * In expression input, clausen(theta) aliases clausen2(theta); use Cl(n,theta) for an explicit order.
 *
 * @param order Positive integer order.
 * @param theta Real or complex angle in radians.
 * @return An owning number containing Cl_order(theta), or NaN outside the domain; release with num_destroy().
 */
number_t num_clausen(unsigned long order, const number_t theta);

/**
 * @brief Evaluate Cl₂ with the real or holomorphic semantics of num_clausen().
 *
 * Equivalent to num_clausen(2, theta). Both clausen(theta) and clausen2(theta)
 * select this order in expression input; the general family is written Cl(n,theta).
 * @param theta Real or complex angle in radians.
 * @return An owning number containing Cl₂(theta), or NaN outside the domain; release with num_destroy().
 */
number_t num_clausen2(const number_t theta);

/**
 * @brief Evaluate the selected inverse of clausen2: 0 <= y <= Cl2(pi/3); returns x in [0, pi/3].
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_clausen2inv(number_t y);

/**
 * @brief Evaluate the order-one polylogarithm Li₁(z).
 *
 * @param number Real or complex argument on the principal branch.
 * @return An owning number containing Li₁(number).
 */
number_t num_polylog1(const number_t number);

/**
 * @brief Evaluate the selected inverse of polylog1: all finite real y; returns x < 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_polylog1inv(number_t y);
number_t num_polylog(const number_t order, const number_t number);

/**
 * @brief Evaluate the harmonic polynomial @f$H_n(z)=\sum_{k=1}^{n}z^k/k@f$.
 *
 * @param degree Non-negative integer degree.
 * @param argument Real or complex argument.
 * @return An owning number containing the finite logarithmic sum, or NaN for an invalid degree.
 */
number_t num_harmonic_poly(const number_t degree, const number_t argument);

/**
 * @brief Evaluate the first-kind Chebyshev polynomial @f$T_n(z)@f$ by its three-term recurrence.
 * @param[in] degree Borrowed real integer degree between zero and INT_MAX; never consumed.
 * @param[in] argument Borrowed real or complex argument; never consumed.
 * @return Owned polynomial value, or NaN for an invalid degree. Release with num_destroy() or a numeric scope.
 * Arithmetic follows the active numeric precision and preserves exact values where the number backend permits.
 */
number_t num_chebyshev_Tn(number_t degree, number_t argument);

/**
 * @brief Evaluate the second-kind Chebyshev polynomial @f$U_n(z)@f$ by its three-term recurrence.
 * @param[in] degree Borrowed real integer degree between zero and INT_MAX; never consumed.
 * @param[in] argument Borrowed real or complex argument; never consumed.
 * @return Owned polynomial value, or NaN for an invalid degree. Release with num_destroy() or a numeric scope.
 * Arithmetic follows the active numeric precision and preserves exact values where the number backend permits.
 */
number_t num_chebyshev_Un(number_t degree, number_t argument);

/**
 * @brief Evaluate the physicists' Hermite polynomial @f$H_n(z)@f$, with @f$H_1(z)=2z@f$.
 * @param[in] degree Borrowed real integer degree between zero and INT_MAX; never consumed.
 * @param[in] argument Borrowed real or complex argument; never consumed.
 * @return Owned polynomial value, or NaN for an invalid degree. Release with num_destroy() or a numeric scope.
 * Arithmetic follows the active numeric precision and preserves exact values where the number backend permits.
 */
number_t num_hermite_Hn(number_t degree, number_t argument);

/**
 * @brief Evaluate Appell F1 using a total-degree recurrence for multiprecision real and complex operands.
 * @param a First upper parameter, retained by the caller.
 * @param b1 Upper parameter paired with x, retained by the caller.
 * @param b2 Upper parameter paired with y, retained by the caller.
 * @param c Lower parameter, retained by the caller; denominator poles are unsupported.
 * @param x First argument, retained by the caller; the convergent series requires |x| < 0.95.
 * @param y Second argument, retained by the caller; the convergent series requires |y| < 0.95.
 * @return Owning result at the participating precision; NaN on a pole, unsupported range or exhausted guard.
 * Release with num_destroy(), or use an enclosing NUM_SCOPE. No input is consumed or modified.
 */
number_t num_appell_F1(const number_t a, const number_t b1, const number_t b2, const number_t c, const number_t x,
                       const number_t y);

/**
 * @brief Evaluate Appell F₂(a; b1, b2; c1, c2; x, y).
 * @details Uses the defining series for |x| + |y| < 1; finite terminating numerator polynomials
 * are also supported outside that region. Denominator poles, exhausted numerical budgets and unsupported
 * analytic continuation return NaN. Independent calls are thread-safe.
 * @param[in] a Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] x Borrowed series variable, passed by value and never modified.
 * @param[in] y Borrowed series variable, passed by value and never modified.
 * @return Owned numerical result; release with num_destroy(), or use a NUM_SCOPE.
 */
number_t num_appell_F2(number_t a, number_t b1, number_t b2, number_t c1, number_t c2, number_t x, number_t y);

/**
 * @brief Evaluate Appell F₃(a1, a2; b1, b2; c; x, y).
 * @details Uses the defining series for max(|x|, |y|) < 1; finite terminating numerator polynomials
 * are also supported outside that region. Denominator poles, exhausted numerical budgets and unsupported
 * analytic continuation return NaN. Independent calls are thread-safe.
 * @param[in] a1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] a2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] x Borrowed series variable, passed by value and never modified.
 * @param[in] y Borrowed series variable, passed by value and never modified.
 * @return Owned numerical result; release with num_destroy(), or use a NUM_SCOPE.
 */
number_t num_appell_F3(number_t a1, number_t a2, number_t b1, number_t b2, number_t c, number_t x, number_t y);

/**
 * @brief Evaluate Appell F₄(a, b; c1, c2; x, y).
 * @details Uses the defining series for sqrt(|x|) + sqrt(|y|) < 1; finite terminating numerator polynomials
 * are also supported outside that region. Denominator poles, exhausted numerical budgets and unsupported
 * analytic continuation return NaN. Independent calls are thread-safe.
 * @param[in] a Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] b Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c1 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] c2 Borrowed hypergeometric parameter, passed by value and never modified.
 * @param[in] x Borrowed series variable, passed by value and never modified.
 * @param[in] y Borrowed series variable, passed by value and never modified.
 * @return Owned numerical result; release with num_destroy(), or use a NUM_SCOPE.
 */
number_t num_appell_F4(number_t a, number_t b, number_t c1, number_t c2, number_t x, number_t y);

/**
 * @brief Evaluate the Lauricella F_D series at the participating numeric precision.
 * @param[in] a Borrowed common upper parameter; not consumed.
 * @param[in] b Borrowed array of variable_count upper parameters; valid during the call.
 * @param[in] c Borrowed lower parameter; denominator poles are unsupported.
 * @param[in] x Borrowed array of variable_count arguments in the supported convergence region.
 * @param[in] variable_count Number of entries in each array.
 * @return Owned result, or NaN for invalid parameters or failed convergence; release with num_destroy().
 * Inputs are neither retained nor modified; callers must observe the number module's threading rules.
 */
number_t num_lauricella_F(const number_t a, const number_t *b, const number_t c, const number_t *x,
                          size_t variable_count);
number_t num_hypergeometric_pFq(const number_t *upper, size_t upper_count, const number_t *lower, size_t lower_count,
                                const number_t argument);
number_t num_legendre_chi(const number_t order, const number_t number);
/**
 * @brief Evaluate principal Bessel J for real or complex orders and arguments.
 * @param order Cylinder order, retained by the caller.
 * @param argument Cylinder argument, retained by the caller; the negative real axis uses the upper-bank value.
 * @return Owning result at the participating precision; NaN for undefined limits or exhausted numerical guards.
 * Complex series inputs above magnitude 1000 and work above 65536 bits are unsupported. Release with
 * num_destroy(), or use an enclosing NUM_SCOPE. Inputs are not consumed or modified.
 */
number_t num_bessel_J(const number_t order, const number_t argument);

/**
 * @brief Evaluate principal modified Bessel K for real or complex orders and arguments.
 * @param order Borrowed cylinder order; not modified or retained after the call.
 * @param argument Borrowed cylinder argument; not modified or retained after the call.
 * @return Owning result at the widest input precision, or NaN for zero arguments, non-finite inputs or
 * unsupported numerical ranges. Release with num_destroy(); an enclosing NUM_SCOPE reclaims ordinary
 * temporary results automatically. Use num_scope_detach() to retain a result beyond that scope.
 */
number_t num_bessel_K(const number_t order, const number_t argument);

/**
 * @brief Evaluate principal modified Bessel I, returning an owning number at the widest input precision.
 *
 * Supports real and complex orders and arguments, including I_0 and I_-n = I_n for integral n.
 * The negative real axis takes the upper-bank value. Input magnitudes above 1000, undefined zero limits,
 * work precision above 65536 bits and exhausted numerical guards return NaN. See docs/number.md.
 */
number_t num_bessel_I(const number_t order, const number_t argument);

/**
 * @brief Evaluate the principal modified Struve function L_order(argument), returning an owning number.
 *
 * Real and complex inputs use guarded multiprecision series, including negative half-integer orders.
 * The negative real axis takes the upper-bank value. Input magnitudes above 1000, undefined zero limits,
 * work precision above 65536 bits and exhausted numerical guards return NaN. See docs/number.md for details.
 */
number_t num_struve_L(const number_t order, const number_t argument);

/**
 * @brief Evaluate principal ordinary Struve H, returning an owning number at the widest input precision.
 *
 * Supports complex orders and arguments, including vanishing reciprocal-gamma coefficients at negative
 * half-integer orders. The negative real axis takes the upper-bank value. Input magnitudes above 1000,
 * undefined zero limits or exhausted numerical guards return NaN. See docs/number.md for numerical limits.
 */
number_t num_struve_H(const number_t order, const number_t argument);

/**
 * @brief Evaluate principal Bessel Y, returning an owning number at the widest input precision.
 *
 * Supports real and complex inputs, including Y_0 and negative integer orders. At zero argument, negative
 * half-integer orders return zero; other orders return NaN. Exact negative real arguments take the upper-bank
 * value. Non-finite inputs, unsupported ranges and exhausted guards return NaN. See docs/number.md.
 * @param order Borrowed cylinder order; not modified or retained after the call.
 * @param argument Borrowed cylinder argument; not modified or retained after the call.
 * @return Owning result or NaN as described above. Release with num_destroy(); an enclosing NUM_SCOPE
 * reclaims temporary results automatically. Use num_scope_detach() to retain a result beyond that scope.
 */
number_t num_bessel_Y(const number_t order, const number_t argument);
/**
 * @brief Evaluate the principal Lommel s function for real or complex parameters.
 * @param mu First parameter, retained by the caller.
 * @param nu Second parameter, retained by the caller.
 * @param argument Function argument, retained by the caller; principal powers use the upper bank of the cut.
 * @return Owning result; NaN for singular parameters, undefined limits or exhausted numerical guards.
 * The complex series supports |argument| <= 1000 and work up to 65536 bits. Release with num_destroy(), or
 * use an enclosing NUM_SCOPE. Inputs are not consumed or modified.
 */
number_t num_lommel_S(const number_t mu, const number_t nu, const number_t argument);
/**
 * @brief Invert gamma on its increasing positive branch, Γ₀⁻¹.
 * @param number Borrowed target y, retained unchanged; real targets must be at least gamma's positive minimum.
 * @return Owned root x at or above the positive digamma zero; num_gammainv(1) is 2. Release with num_destroy().
 * Non-real targets follow the checked complex continuation. Invalid domains or failed convergence return NaN.
 * Use num_gammainv_m1() for the smaller positive root.
 */
number_t num_gammainv(const number_t number);

/**
 * @brief Invert gamma on its decreasing positive branch, returning 0 < x <= x_min.
 * @param y Borrowed target value; real y must be at least Gamma(x_min).
 * @return Owned result; release with num_destroy(). NaN denotes a domain, convergence, work-limit or cancellation failure.
 * The selected real branch defines the complex continuation; the input and global precision are unchanged.
 */
number_t num_gammainv_m1(number_t y);
/**
 * @brief Evaluate the Gaussian error function without reducing multiprecision inputs to double.
 * @param number Real or complex argument, retained by the caller.
 * @return Owning result, or NaN for non-finite complex inputs or exhausted numerical guards.
 * The complex series supports |number| <= 140, subject to a 65536-bit work limit. Release with num_destroy(),
 * or use an enclosing NUM_SCOPE. The input is not consumed or modified.
 */
number_t num_erf(const number_t number);
/**
 * @brief Evaluate complementary erf, retaining small real complementary values with MPFR.
 * @param number Real or complex argument, retained by the caller.
 * @return Owning result, or NaN outside the complex-series guards documented for num_erf().
 * Release with num_destroy(), or use an enclosing NUM_SCOPE. The input is not consumed or modified.
 */
number_t num_erfc(const number_t number);
/**
 * @brief Evaluate inverse erf using checked multiprecision Halley refinement.
 * @param number Real argument in [-1, 1], or a complex argument on the supported principal branch.
 * @return Owning inverse, signed infinity at real endpoints, or NaN outside the supported range or on
 * non-convergence. Complex iterates obey the guards of num_erf(). Release with num_destroy(), or use an
 * enclosing NUM_SCOPE. The input is retained by the caller and is not modified.
 */
number_t num_erfinv(const number_t number);
/**
 * @brief Evaluate inverse erfc directly, preserving small positive real probabilities.
 * @param number Real argument in [0, 2], or a complex argument on the supported principal branch.
 * @return Owning inverse, signed infinity at real endpoints, or NaN outside the supported range or on
 * non-convergence. Complex iterates obey the guards of num_erf(). Release with num_destroy(), or use an
 * enclosing NUM_SCOPE. The input is retained by the caller and is not modified.
 */
number_t num_erfcinv(const number_t number);
/**
 * @brief Evaluate an integer branch of Lambert W.
 * @param[in] branch Borrowed integer branch selector; not consumed.
 * @param[in] number Borrowed real or complex argument; not consumed or modified.
 * @return Owned value, or NaN for an invalid branch, unsupported domain or failed convergence.
 * Release with num_destroy(); numeric precision follows the participating argument. MPFR/MPC branches use
 * guarded refinement without a double-double intermediate. The branch selector must fit a signed int.
 */
number_t num_lambert_Wn(const number_t branch, const number_t number);

/**
 * @brief Evaluate the principal branch W_0 of Lambert W.
 * @param[in] number Borrowed real or complex argument; not consumed or modified.
 * @return Owned value at the participating precision, or NaN on failure; release with num_destroy().
 * Complex MPFR/MPC arguments retain their arbitrary precision through guarded refinement.
 */
number_t num_lambert_W0(const number_t number);

/**
 * @brief Evaluate the minus-one branch W_-1 of Lambert W.
 * @param[in] number Borrowed real or complex argument; not consumed or modified.
 * @return Owned value at the participating precision, or NaN on failure; release with num_destroy().
 * Real arguments outside [-1/e, 0) use the complex branch at the participating precision.
 */
number_t num_lambert_Wm1(const number_t number);

/**
 * @brief Evaluate Euler's beta function, preserving exact positive-integer results.
 * @param[in] a First borrowed real or complex argument; not consumed or modified.
 * @param[in] b Second borrowed real or complex argument; not consumed or modified.
 * @return Owned result; release with num_destroy(). Exact positive integers give an exact rational within
 * the working precision's rational-size budget when the smaller argument fits unsigned long.
 * Other inputs use the participating numerical precision and backend domain conventions;
 * allocation or evaluation failure returns NaN.
 */
number_t num_beta(const number_t a, const number_t b);
number_t num_logbeta(const number_t a, const number_t b);
/**
 * @brief Evaluate the generalised binomial coefficient, preserving exact rational coefficients where possible.
 * @param n Borrowed upper argument, which may be fractional, negative or complex.
 * @param k Borrowed lower argument. Non-negative integer orders use the falling product for bounded orders;
 * negative integer orders return zero for finite n. Other orders use the supported gamma continuation.
 * @return Owning coefficient; release with num_destroy() or an enclosing NUM_SCOPE. Invalid or unsupported
 * gamma continuations return NaN. Floating results retain the participating operands' precision rules.
 * Neither input is consumed or modified; independent calls are reentrant.
 */
number_t num_binomial(const number_t n, const number_t k);
number_t num_beta_pdf(const number_t x, const number_t a, const number_t b);
number_t num_logbeta_pdf(const number_t x, const number_t a, const number_t b);
/**
 * @brief Evaluate the standard Gaussian density at real or complex working precision.
 * @param number Argument retained by the caller.
 * @return Owning density; non-finite inputs follow the selected backend's NaN/infinity conventions.
 * Release with num_destroy(), or use an enclosing NUM_SCOPE. The input is not consumed or modified.
 */
number_t num_normal_pdf(const number_t number);

/**
 * @brief Evaluate the selected inverse of normal_pdf: 0 < y <= 1/sqrt(2*pi); returns the non-negative x.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_normal_pdfinv(number_t y);
/**
 * @brief Evaluate the standard Gaussian cumulative distribution without cancelling its negative tail.
 * @param number Real or complex argument retained by the caller.
 * @return Owning cumulative value, or NaN on an exhausted complex error-function guard.
 * MPC operands retain their working precision. Release with num_destroy(), or use an enclosing NUM_SCOPE.
 * The input is not consumed or modified.
 */
number_t num_normal_cdf(const number_t number);
/**
 * @brief Evaluate the analytic standard Gaussian log density at the participating precision.
 * @param number Real or complex argument retained by the caller.
 * @return Owning analytic log density; non-finite inputs follow the backend's NaN/infinity conventions.
 * Release with num_destroy(), or use an enclosing NUM_SCOPE. The input is not consumed or modified.
 */
number_t num_normal_logpdf(const number_t number);

/**
 * @brief Evaluate the selected inverse of normal_logpdf: y <= -log(2*pi)/2; returns the non-negative x.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_normal_logpdfinv(number_t y);
number_t num_productlog(const number_t number);
number_t num_gammainc_lower(const number_t s, const number_t x);
number_t num_gammainc_upper(const number_t s, const number_t x);
number_t num_gammainc_P(const number_t s, const number_t x);
number_t num_gammainc_Q(const number_t s, const number_t x);
number_t num_Ei(const number_t number);

/**
 * @brief Evaluate the selected inverse of Ei: all finite real y; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_invEi(number_t y);

/** @brief Evaluate the logarithmic integral Li(x) = Ei(ln(x)). */
number_t num_Li(const number_t number);

/**
 * @brief Evaluate the selected inverse of Li: all finite real y; returns x > 1.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_invLi(number_t y);
number_t num_E1(const number_t number);

/**
 * @brief Evaluate the selected inverse of E1: y > 0; returns x > 0.
 * @param y Borrowed scalar argument; the documented real branch defines the initial inverse germ.
 * @return Owned result at the operand's effective precision; release with num_destroy().
 * NaN denotes a domain, convergence, work-limit or cancellation failure; inputs and global precision are unchanged.
 */
number_t num_invE1(number_t y);
/** @} */

/**
 * @brief Borrow a native numerical handle for typed formatting.
 * @param value Borrowed shallow handle; never modified or destroyed by formatting.
 * @return Allocation-free descriptor, valid until the caller destroys or changes the borrowed payload.
 * @note Including this header enables FMT() selection. Capturing cannot fail
 * or change formatting diagnostics. Native presentations and their validation are owned by this module.
 */
fmt_arg_t fmt_arg_number(number_t value);

/**
 * @brief Obtain this module's immutable finite-number input adapter.
 * @return Borrowed process-lifetime adapter; never free it. SCAN() selects it automatically for number_t.
 * Accepts finite native numerical literals, including ASCII and Unicode fractions. Failed scans leave
 * the destination unchanged; successful scans replace its unique ownership. Initialise destinations to zero
 * or live values. Obtaining the adapter allocates nothing and changes no diagnostics; calls are reentrant.
 */
const fmt_scan_adapter_t *fmt_scan_adapter_number(void);

#undef MARS_SCAN_SELECT_NUM_
/** @brief Select native numerical input conversion without evaluating the destination. */
#define MARS_SCAN_SELECT_NUM_(value, next) \
    _Generic(&(value), number_t *: fmt_scan_adapter_number(), default: next)

#undef MARS_FMT_SELECT_NUM_
/** @brief Enable this module's constructor in FMT() without changing other type associations. */
#define MARS_FMT_SELECT_NUM_(value, next) _Generic((value), number_t: fmt_arg_number, default: next)

#endif
