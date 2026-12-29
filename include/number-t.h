/**
 * @file number-t.h
 * @brief Exact and variable-precision real and complex arithmetic for MARS.
 *
 * Number provides owning values for arbitrary-width integers, reduced fractions, floating-point
 * numbers and complex numbers. It supports arithmetic, comparisons, elementary and special functions,
 * integer mathematics, named mathematical constants and random sampling. Individual functions document
 * their branches, admitted domains, precision rules and resource limits. Some special-function
 * continuations use experimental accuracy policies rather than universal correct-rounding guarantees.
 *
 * Constructors, cloning and mathematical operations return values by value. Operations borrow their
 * operands without consuming or changing them. Release an owned value with num_destroy(), which also
 * resets its handle. Assignment alone may create an ownership alias: use num_clone() when both copies
 * must be destroyed independently. Shared immortal constants retain their identities when cloned.
 * NUM_SCOPE() optionally reclaims temporary results at block exit; detach a result with
 * num_scope_detach() before keeping it beyond that scope.
 *
 * Integer and rational arithmetic remains exact where the mathematical result permits it. Set the
 * process-wide default precision before creating inexact values, or change an individual value with
 * num_set_prec_bits(). Increasing the precision of an ordinary rounded value does not restore discarded
 * digits; named constants retain the identity needed to obtain further digits. Complex components may
 * have different exactness and display policies. Use the validity, NaN and infinity queries together
 * with each operation's failure contract when accepting numerical input.
 *
 * Input accepts integer radix notation, decimal text, a/b fractions, vulgar fraction glyphs and
 * superscript/subscript fractions. C-string conversion and the optional MARS string_t bridge provide
 * owned text results. Including this header also enables FMT() and SCAN() for Number values; explicit
 * masks, mathematical presentation and DMS formatting are documented by their respective functions.
 * Display preferences do not alter the numerical value or its ownership.
 *
 * Independent immutable values may be used concurrently. Synchronise mutation or destruction of a shared
 * owning handle, and coordinate changes to the process-wide default precision when several threads depend on it.
 */
#ifndef MARS_NUMBER_H
#define MARS_NUMBER_H

#include <stdbool.h>
#include <stddef.h>
#include <stdarg.h>
#include <stdint.h>

#include "format-t.h"
#include "qcomplex-t.h"

/**
 * @name Types and handle
 * @{
 */
/**
 * @brief Fixed-size owning numerical handle, returned and passed by value.
 * @note Treat its storage as opaque. Assignment may create a borrowed alias, which must not be
 * destroyed independently. Use num_clone() to obtain independent ownership for every representation.
 */
typedef struct _number_t {
    /** @brief Opaque implementation storage; callers must not inspect or modify it. */
    uintptr_t storage[3];
} number_t;

/** @brief Presentation policy, independent of mathematical exactness and concrete numerical storage. */
typedef enum _num_display_t {
    NUM_DISPLAY_INHERIT = 0,   /**< No policy for an invalid value, or use the representation's native policy. */
    NUM_DISPLAY_EXACT = 1,     /**< Prefer an exact integer or fraction presentation. */
    NUM_DISPLAY_FLOATING = 2,  /**< Prefer a rounded decimal presentation, including for an exact stored value. */
    NUM_DISPLAY_DEPENDENT = 3, /**< Reserved operation policy; never returned for a live scalar. */
    NUM_DISPLAY_MIXED = 4      /**< Complex components have different presentation policies. */
} num_display_t;

/** @brief Integer quotient rounding policy; remainder always satisfies dividend = quotient*divisor + remainder. */
typedef enum _number_round_t {
    NUMBER_TRUNCATE, /**< Round towards zero. */
    NUMBER_FLOOR,    /**< Round towards negative infinity. */
    NUMBER_CEILING   /**< Round towards positive infinity. */
} number_round_t;

/** @brief Opaque reproducible generator; not a cryptographic random source. */
typedef struct _num_random_t num_random_t;

/** @brief Borrowed declaration of MARS text storage; owned results are released with string_free(). */
typedef struct _string_t string_t;

/**
 * @brief Opaque, thread-local lifetime scope for newly created owning numerical values.
 * @note Enter with num_scope_enter() and leave in reverse order on the same thread. Values created in
 * the scope must be detached to remain usable after leaving it. Automatic reclamation does not reset
 * caller-side handles; do not subsequently use or destroy expired values or their borrowed aliases.
 */
typedef struct _num_scope_t num_scope_t;

/** @brief Evidence category for an integer primality decision. */
typedef enum _number_primality_t {
    NUMBER_PRIMALITY_UNKNOWN   = -1, /**< No proof, unsupported input or allocation failure. */
    NUMBER_PRIMALITY_COMPOSITE = 0,  /**< A composite value, or an integer less than two. */
    NUMBER_PRIMALITY_PRIME     = 1   /**< A proven prime, currently established deterministically through 64 bits. */
} number_primality_t;

/** @brief One independently owned prime power in a complete integer factorisation. */
typedef struct _number_factor_t {
    number_t prime;        /**< Owned proven prime, released with its enclosing num_factors_free(). */
    unsigned long exponent; /**< Positive multiplicity of this prime. */
} number_factor_t;

/** @brief Complete ascending prime factorisation, owned until num_factors_free(). */
typedef struct _number_factors_t {
    size_t count;            /**< Number of distinct proven primes; zero for the factorisation of one. */
    number_factor_t *items; /**< Owned array of count entries, never freed separately. */
} number_factors_t;

/** @} */

/**
 * @name Construction, replacement and lifetime
 * @{
 */
/**
 * @brief Construct an exact zero.
 * @return Owned zero, or an invalid handle on allocation failure. Release with num_destroy().
 */
number_t num_new(void);

/**
 * @brief Construct a positive floating zero at an explicit significant binary precision.
 * @param precision_bits Non-zero valid significant bits; the process-wide default is unchanged.
 * @return Independent floating owner released with num_destroy(), or invalid with EINVAL for an
 * unsupported precision or ENOMEM on allocation failure. Subsequent arithmetic uses this stored
 * precision. The owner honours the calling thread's scope; separate calls are reentrant.
 */
number_t num_new_with_prec_bits(size_t precision_bits);

/**
 * @brief Construct an exact signed integer from a native long.
 * @param value Signed input, captured without retaining any caller storage.
 * @return Owned integer, or an invalid handle on allocation failure. Release with num_destroy().
 */
number_t num_create_from_long(long value);

/**
 * @brief Construct the exact reduced fraction numerator/denominator.
 * @param numerator Signed native numerator, captured exactly and never retained by address.
 * @param denominator Non-zero signed native denominator; either sign is accepted.
 * @return Independent exact value released with num_destroy(), or invalid with EDOM for zero denominator
 * or allocation failure. The denominator is positive; integral results use integer storage.
 */
number_t num_create_from_frac(long numerator, long denominator);

/** @brief Capture a binary64 value with 53 significant binary digits.
 * @param value Native value, copied without a text conversion.
 * @return Independent owner released with num_destroy(), or invalid on allocation/range failure.
 * Quiet NaN, signed infinities and signed zero survive. The default precision is unchanged and does not
 * affect this constructor; use num_set_prec_bits() to change the returned value's working precision.
 */
number_t num_create_from_double(double value);

/**
 * @brief Retain a supplied qfloat value with its 106-bit working precision.
 * @param value Borrowed native pair copied by value. NaN propagates; opposite infinities produce NaN.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * The complete sum of the supplied components and signed zero survive. Subsequent arithmetic rounds
 * to the working precision. The default precision is unchanged and does not affect this constructor;
 * use num_set_prec_bits() to change the returned value's working precision. Independent calls are reentrant.
 */
number_t num_create_from_qfloat(qfloat_t value);

/** @brief Capture two real-only components in independently typed complex storage.
 * @param real Borrowed real value, unchanged. @param imaginary Borrowed real value, unchanged.
 * @return Independent owner released with num_destroy(), or invalid on complex input/allocation failure.
 * Components retain exact storage or their own floating precision; no input is retained.
 */
number_t num_create_from_parts(number_t real, number_t imaginary);

/** @brief Capture both binary64 Cartesian components with 53 significant binary digits.
 * @param value Native complex value copied by value.
 * @return Independent owner released with num_destroy(), or invalid on allocation/range failure.
 * Each component retains its classification and signed zero. The default precision is unchanged and does not
 * affect this constructor. Use num_set_prec_bits() to change the returned value's working precision.
 */
number_t num_create_from_cdouble(double _Complex value);

/**
 * @brief Retain two independently classified qfloat Cartesian components with 106-bit working precision.
 * @param value Borrowed native complex pair copied by value, never retained.
 * @return Independent complex owner released with num_destroy(), or invalid with EDOM/ENOMEM/EOVERFLOW.
 * Each complete supplied component and its signed zero survive. The default precision is unchanged and does
 * not affect this constructor; use num_set_prec_bits() to change the returned value's working precision.
 */
number_t num_create_from_qcomplex(qcomplex_t value);

/**
 * @brief Construct a numerical literal, including exact fractions and Cartesian components.
 * @param text Borrowed NUL-terminated integer, finite decimal, a/b ratio, vulgar fraction glyph,
 * superscript/subscript ratio, nan, inf, infinity, signed infinity glyph or real +/- imaginary-i literal.
 * Special ASCII names are case-insensitive. Finite decimal points select floating storage; integer/fraction
 * parts remain exact. Unicode ratios accept / or ⁄. Cartesian components allow surrounding whitespace;
 * this is literal input, not a general mathematical expression parser.
 * @return Independent owner, or invalid with EINVAL for malformed input, EDOM for zero exact denominator,
 * or allocation failure. Denominator-one fractions compact to integer storage.
 * Release successful results with num_destroy(); the input text is never retained.
 */
number_t num_create_from_string(const char *text);

/**
 * @brief Parse the same exact integer/fraction literals from a MARS string.
 * @param text Borrowed string, unchanged and never retained; NULL is rejected.
 * @return Independent value released with num_destroy(), or invalid on syntax, domain or allocation failure.
 * Linking this optional bridge also uses the MARS string module.
 */
number_t num_create_from_text(const string_t *text);

/**
 * @brief Parse an exact integer in a selected radix.
 * @param text Borrowed NUL-terminated digits with an optional leading sign, without whitespace.
 * @param base Radix 2..62; up to 36 letters are case-insensitive, above 36 uppercase precedes lowercase.
 * @return Owned integer released with num_destroy(), or invalid on syntax, radix, size or allocation failure; text is
 * not retained.
 */
number_t num_create_from_base(const char *text, unsigned base);

/**
 * @brief Import a portable big-endian unsigned magnitude with a separate sign.
 * @param bytes Borrowed bytes; NULL permitted only for zero count.
 * @param count Number of readable bytes; leading zeros are accepted.
 * @param negative Whether a non-zero magnitude is negative.
 * @return Owned integer released with num_destroy(), or invalid on input, size or allocation failure. No input bytes
 * are retained.
 */
number_t num_create_from_bytes(const unsigned char *bytes, size_t count, bool negative);

/**
 * @brief Draw a pseudo-random finite real in [0,1) using the default significant binary precision.
 * @return Independent floating owner released with num_destroy(), or invalid on entropy-source,
 * allocation or precision failure, with errno preserved. All requested bits are drawn directly;
 * zero is included and one is excluded. Each thread is automatically seeded from operating-system
 * entropy and reseeded after a process fork. This is not a cryptographic interface. Failed allocation
 * may advance the stream; defaults are unchanged and results honour the calling thread's scope.
 */
number_t num_rand(void);

/**
 * @brief Draw a standard normally distributed real, with mean zero and standard deviation one.
 * @return Independent floating owner at the default binary precision, released with num_destroy(),
 * or invalid with the entropy, allocation or range error preserved in errno. Continuous samples are
 * rounded to nearest even; their tails are not truncated at the selected precision. Rounding discretises
 * the distribution, so its finite-precision variance need not be exactly one. The stream is shared with
 * num_rand(), independently seeded per thread and reseeded after a process fork. Defaults and host rounding
 * modes are unchanged; temporary scopes apply. A failed call may advance the stream. This numerical
 * sampler is not a cryptographic interface.
 */
number_t num_rand_norm(void);

/**
 * @brief Replace a number with an exact signed integer.
 * @param[in,out] number Owning destination, which may be live or zero-initialised; must not be NULL.
 * @param value Signed input, captured without retaining caller storage.
 * @return 0 on success, -1 for NULL or allocation failure, leaving the numerical destination unchanged.
 */
int num_set_long(number_t *number, long value);

/**
 * @brief Replace a live or cleared number with a reduced native fraction transactionally.
 * @param[in,out] number Required owning destination; unchanged on failure.
 * @param numerator Signed numerator.
 * @param denominator Non-zero signed denominator.
 * @return Zero on success, minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW on failure. Previous storage is
 * released only after the new value succeeds. Ordinary scope tracking applies to the new value.
 */
int num_set_frac(number_t *number, long numerator, long denominator);

/**
 * @brief Replace a mutable owning value with a finite binary64 input transactionally.
 * @param[in,out] number Required owning destination, live or cleared; unchanged on failure.
 * @param value Native finite input copied without parsing text.
 * @return Zero on success, minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW on failure.
 * Existing floating precision and complex storage are preserved; exact/cleared destinations use the
 * default precision. Immortal aliases reject mutation. Shared mutation requires synchronisation.
 */
int num_set_double(number_t *number, double value);

/**
 * @brief Replace a mutable value with the exact sum of a finite qfloat pair, rounded once.
 * @param[in,out] number Required owning destination, live or cleared; unchanged on failure.
 * @param value Native finite pair copied without a decimal conversion or loss of its low component.
 * @return Zero on success, minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW on failure.
 * Existing floating precision and complex storage are preserved; exact/cleared destinations use the
 * default precision. Immortal aliases reject mutation. Shared mutation requires synchronisation.
 */
int num_set_qfloat(number_t *number, qfloat_t value);

/**
 * @brief Replace a mutable value with finite binary64 Cartesian components transactionally.
 * @param[in,out] number Required owning destination, live or cleared; unchanged on failure.
 * @param value Native finite complex input copied without parsing text.
 * @return Zero on success, minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW on failure.
 * Existing floating precision is preserved, otherwise the default is used. Successful storage is complex;
 * immortal aliases reject mutation. Signed zeros survive and shared mutation requires synchronisation.
 */
int num_set_cdouble(number_t *number, double _Complex value);

/**
 * @brief Replace a mutable value with finite qfloat Cartesian components transactionally.
 * @param[in,out] number Required owning destination, live or cleared; unchanged on failure.
 * @param value Native finite complex pair copied without retaining caller storage.
 * @return Zero on success, minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW on failure.
 * Existing floating precision is preserved, otherwise the default is used. Successful storage is complex;
 * immortal aliases reject mutation. Signed zeros survive and shared mutation requires synchronisation.
 */
int num_set_qcomplex(number_t *number, qcomplex_t value);

/**
 * @brief Replace a live or cleared number by parsing an exact integer/fraction literal.
 * @param[in,out] number Required owning destination, unchanged on failure.
 * @param text Borrowed NUL-terminated literal, unchanged and never retained.
 * @return Zero on success, minus one on invalid arguments, syntax, domain or allocation failure.
 */
int num_set_from_string(number_t *number, const char *text);

/**
 * @brief Replace a number using the same exact literal syntax from a MARS string.
 * @param[in,out] number Required owning destination, unchanged on failure.
 * @param text Borrowed string, unchanged and never retained.
 * @return Zero on success, minus one on invalid arguments, syntax, domain or allocation failure.
 */
int num_set_from_text(number_t *number, const string_t *text);

/**
 * @brief Clone a numerical value into independent storage.
 * @param value Borrowed handle; its ownership is not consumed or transferred.
 * @return Independently owned copy, shared immortal alias, or an invalid handle for invalid input/allocation failure.
 * Release with num_destroy(); destroying either copy does not affect the other. Immortal clones perform
 * no allocation, digit generation or reference counting and retain the same permanent identity.
 */
number_t num_clone(number_t value);

/**
 * @brief Release a numerical payload and reset its handle to the invalid state.
 * @param[in,out] value Owning handle, or NULL. Calling again on a cleared handle is harmless.
 * @return Nothing. Ordinary shallow aliases of a released payload become invalid. For an immortal constant,
 * only the local handle is cleared: its permanent backing object and every other alias remain live.
 * @note Destroy each ordinary owning value exactly once; clone before requiring independent ownership.
 */
void num_destroy(number_t *value);

/**
 * @brief Enter a nested temporary lifetime scope on the calling thread.
 * @return Owned scope token, or NULL on allocation failure with the preceding scope unchanged.
 * Newly created owning values are reclaimed by num_scope_leave(); existing values and shared constants are not adopted.
 * Release tokens in reverse order on their creating thread. Detach a result to preserve it after leaving the scope.
 */
num_scope_t *num_scope_enter(void);

/**
 * @brief Query whether the calling thread has an active numerical lifetime scope.
 * @return true inside an entered scope, false otherwise; no allocation or mutation occurs.
 */
bool num_scope_is_active(void);

/**
 * @brief Remove a value from its temporary lifetime scope without changing its exact numerical value.
 * @param value Borrowed live handle, whose existing ownership is transferred out of its scope.
 * @return The same owning handle, which survives all active scope exits and must be released with num_destroy().
 * Invalid and already unscoped values pass through unchanged. No allocation occurs; detaching through
 * a borrowed alias preserves the original owner too. Scoped values must remain on their owning thread.
 */
number_t num_scope_detach(number_t value);

/**
 * @brief Reclaim the innermost scope's remaining owning values and clear its token.
 * @param[in,out] scope Address of the innermost owned token; NULL and cleared tokens are harmless.
 * @return Nothing. An out-of-order or wrong-thread release sets errno to EINVAL and changes nothing.
 * Explicitly destroyed or detached values are not reclaimed again. Every borrowed alias of a reclaimed
 * value expires; caller-side handles are not reset and must not subsequently be used or destroyed.
 * Normal block exit, return and goto invoke this through NUM_SCOPE(); longjmp and process exit do not.
 */
void num_scope_leave(num_scope_t **scope);

/**
 * @brief Enter a temporary lifetime scope and leave automatically when its enclosing C block exits.
 * @param name New local scope-token identifier, available to check allocation success or leave explicitly.
 * @note Requires the GCC/Clang cleanup attribute, as NUM_SCOPE() does for number_t. If entry returns NULL,
 * the preceding scope remains active; check name before relying on a new scope boundary.
 */
#define NUM_SCOPE(name) __attribute__((cleanup(num_scope_leave))) num_scope_t *name = num_scope_enter()

/** @} */

/**
 * @name Queries and comparisons
 * @{
 */
/**
 * @brief Check whether a handle denotes a live numerical value.
 * @param value Borrowed handle; zero-initialised and destroyed handles are invalid.
 * @return true for a live value, false for an invalid handle; no allocation or mutation occurs.
 */
static inline bool num_is_valid(number_t value) {
    return value.storage[2] != 0;
}

/**
 * @brief Test for exact integer or rational storage.
 * @param number Borrowed value, never modified or retained.
 * @return The predicate result; false for invalid input. No allocation or failure occurs.
 */
bool num_is_exact(const number_t number);

/**
 * @brief Test whether a supported finite value is mathematically an integer.
 * @param number Borrowed value, never modified or retained.
 * @return True for exact integers, integral ordinary floating values and complex containers with
 * an integral real component and zero imaginary component; false for other or invalid values.
 * Either signed floating zero is integral. Named non-integral constants retain their identity even
 * when a low-precision snapshot rounds to an integer. This does not change storage or coerce inputs
 * for integer-only APIs. No allocation, ownership transfer, failure or errno/default change occurs;
 * independent immutable calls are reentrant.
 */
bool num_is_integer(const number_t number);

/**
 * @brief Test for a supported real numerical value.
 * @param number Borrowed value, never modified or retained.
 * @return The predicate result; false for invalid input. No allocation or failure occurs.
 */
bool num_is_real(const number_t number);

/**
 * @brief Test for a finite numerical value.
 * @param number Borrowed value, never modified or retained.
 * @return The predicate result; false for invalid input. No allocation or failure occurs.
 */
bool num_is_finite(const number_t number);

/**
 * @brief Test for NaN or a cleared numerical handle.
 * @param number Borrowed live or cleared handle, unchanged and never retained.
 * @return True for a NaN component or an invalid handle; false for other live values.
 * A Cartesian value may contain both NaN and infinity, making both queries true. No allocation, errno, precision-default
 * or environment changes occur; immutable calls are reentrant.
 */
bool num_is_nan(const number_t number);

/**
 * @brief Test whether either stored real or imaginary component is an infinity.
 * @param number Borrowed live or cleared handle, unchanged and never retained.
 * @return True for an infinite component of either sign, false for finite values and invalid handles.
 * NaN in the other component does not hide infinity. No allocation, errno, precision-default or
 * environment changes occur; immutable calls are reentrant.
 */
bool num_is_inf(const number_t number);

/**
 * @brief Test for exact zero.
 * @param number Borrowed value, never modified or retained.
 * @return The predicate result; false for invalid input. No allocation or failure occurs.
 */
bool num_is_zero(const number_t number);

/**
 * @brief Test for exact positive one.
 * @param number Borrowed value, never modified or retained.
 * @return The predicate result; false for invalid input. No allocation or failure occurs.
 */
bool num_is_one(const number_t number);

/**
 * @brief Read a finite real value's numerical sign.
 * @param value Borrowed handle; its ownership is not consumed.
 * @return -1, 0 or 1; invalid handles and signed zeros give zero. A non-real value gives zero with EDOM.
 * Ordinary values allocate nothing; named constants may materialise their precision-growing snapshot,
 * returning zero with errno set on failure. No default, host-mode or ownership change occurs.
 */
int num_sign(const number_t value);

/**
 * @brief Read numerical sign using the short return type of the corresponding Number query.
 * @param number Borrowed valid real value or real-axis complex container, unchanged and never retained.
 * @return Minus one, zero or one; zero for an invalid handle, either signed zero or a non-real value.
 * Non-real input sets EDOM. Named constants retain their ordinary precision-growing materialisation policy;
 * allocation failure during that materialisation returns zero with errno set. Ordinary queries allocate
 * nothing, change neither precision nor host mode and are reentrant for independent immutable inputs.
 */
short num_get_sign(const number_t number);

/**
 * @brief Extract the real coordinate of a real or complex value.
 * @param number Borrowed live value, unchanged and never retained.
 * @return Independent real value released with num_destroy(), or invalid on input or allocation failure.
 * A real input retains its value; a complex input contributes its real coordinate, preserving that coordinate's
 * precision and exactness.
 */
number_t num_real_part(const number_t number);

/**
 * @brief Extract the imaginary coordinate of a real or complex value.
 * @param number Borrowed live value, unchanged and never retained.
 * @return Independent real value released with num_destroy(), or invalid on input or allocation failure.
 * Real inputs give exact zero. A complex coordinate retains its precision, exactness and signed zero.
 */
number_t num_imag_part(const number_t number);

/**
 * @brief Compare two ordered real values.
 * @param a Borrowed first value, unchanged and never retained.
 * @param b Borrowed second value, unchanged and never retained.
 * @return -1, zero or +1 according to a versus b. Failure returns zero with errno set; this includes invalid
 * handles, NaN, non-real values and allocation failure. Use num_eq(), num_lt() or num_le() when an unordered
 * result must not be mistaken for equality. Exact pairs compare exactly; a floating operand causes exact
 * operands to be captured at the common working precision. No comparison tolerance is added.
 */
int num_cmp(const number_t a, const number_t b);

/**
 * @brief Test numerical equality of two real or complex values.
 * @param a Borrowed first value, unchanged and never retained.
 * @param b Borrowed second value, unchanged and never retained.
 * @return Whether both values are equal; false for NaN, invalid handles or allocation failure. Complex equality
 * compares both coordinates. Exact pairs compare exactly; mixed exact/floating coordinates use the common
 * working precision, with no tolerance. Independent immutable calls are reentrant.
 */
bool num_eq(const number_t a, const number_t b);

/**
 * @brief Test whether the first real value is strictly smaller than the second.
 * @param a Borrowed first real value, unchanged and never retained.
 * @param b Borrowed second real value, unchanged and never retained.
 * @return The relation result, or false for NaN, non-real values, invalid handles or allocation failure.
 * Exact and mixed-precision comparisons follow num_cmp(); no tolerance is added. Independent calls are reentrant.
 */
bool num_lt(const number_t a, const number_t b);

/**
 * @brief Test whether the first real value is smaller than or equal to the second.
 * @param a Borrowed first real value, unchanged and never retained.
 * @param b Borrowed second real value, unchanged and never retained.
 * @return The relation result, or false for NaN, non-real values, invalid handles or allocation failure.
 * Exact and mixed-precision comparisons follow num_cmp(); no tolerance is added. Independent calls are reentrant.
 */
bool num_le(const number_t a, const number_t b);

/**
 * @brief Test whether the first real value is strictly greater than the second.
 * @param a Borrowed first real value, unchanged and never retained.
 * @param b Borrowed second real value, unchanged and never retained.
 * @return The relation result, or false for NaN, non-real values, invalid handles or allocation failure.
 * Exact and mixed-precision comparisons follow num_cmp(); no tolerance is added. Independent calls are reentrant.
 */
bool num_gt(const number_t a, const number_t b);

/**
 * @brief Test whether the first real value is greater than or equal to the second.
 * @param a Borrowed first real value, unchanged and never retained.
 * @param b Borrowed second real value, unchanged and never retained.
 * @return The relation result, or false for NaN, non-real values, invalid handles or allocation failure.
 * Exact and mixed-precision comparisons follow num_cmp(); no tolerance is added. Independent calls are reentrant.
 */
bool num_ge(const number_t a, const number_t b);

/** @} */

/**
 * @name Arithmetic
 * @{
 */
/**
 * @brief Add two exact, floating or Cartesian values.
 * @param[in] left Borrowed left operand.
 * @param[in] right Borrowed right operand.
 * @return Independently owned sum, or an invalid handle for input, allocation or numerical-range failure.
 * Release with num_destroy() or the calling thread's temporary scope. Exact inputs remain exact; other
 * inputs follow the established effective-precision rules. Neither input nor precision default is changed.
 */
number_t num_add(const number_t left, const number_t right);

/**
 * @brief Subtract two exact, floating or Cartesian values.
 * @param[in] left Borrowed minuend.
 * @param[in] right Borrowed subtrahend.
 * @return Independently owned difference, or invalid for input, allocation or numerical-range failure.
 * Release with num_destroy() or the calling thread's temporary scope. Exact inputs remain exact; other
 * inputs follow the established effective-precision rules. Neither input nor precision default is changed.
 */
number_t num_sub(const number_t left, const number_t right);

/**
 * @brief Multiply two exact, floating or Cartesian values.
 * @param[in] left Borrowed left operand.
 * @param[in] right Borrowed right operand; may equal left for a square.
 * @return Independently owned product, or invalid for input, allocation or numerical-range failure.
 * Release with num_destroy() or the calling thread's temporary scope. Exact inputs remain exact; other
 * inputs follow the established effective-precision rules. Neither input nor precision default is changed.
 */
number_t num_mul(const number_t left, const number_t right);

/**
 * @brief Divide exact, floating or Cartesian values without truncating exact fractions.
 * @param left Borrowed dividend, unchanged and never retained; may equal right.
 * @param right Borrowed non-zero divisor, unchanged and never retained.
 * @return Independent result released with num_destroy() or the calling thread's temporary scope, or invalid
 * on input, zero-divisor, allocation or numerical-range failure with errno set. Exact results reduce and
 * compact; other inputs follow their effective-precision rules. Inputs and defaults remain unchanged.
 */
number_t num_div(const number_t left, const number_t right);

/**
 * @brief Compute accumulator + left*right.
 * @param accumulator Borrowed initial real or complex value, unchanged and never retained.
 * @param left Borrowed first factor, unchanged and never retained.
 * @param right Borrowed second factor, unchanged and never retained.
 * @return Independent result released with num_destroy(), or invalid on input, allocation or range failure.
 * Exact inputs stay exact. Floating work follows a multiplication and then an addition, with their ordinary
 * precision and non-finite rules; this operation does not promise a single fused rounding.
 */
number_t num_addmul(number_t accumulator, number_t left, number_t right);

/**
 * @brief Compute accumulator - left*right.
 * @param accumulator Borrowed initial real or complex value, unchanged and never retained.
 * @param left Borrowed first factor, unchanged and never retained.
 * @param right Borrowed second factor, unchanged and never retained.
 * @return Independent result released with num_destroy(), or invalid on input, allocation or range failure.
 * Exact inputs stay exact. Floating work follows a multiplication and then a subtraction, with their ordinary
 * precision and non-finite rules; this operation does not promise a single fused rounding.
 */
number_t num_submul(number_t accumulator, number_t left, number_t right);

/**
 * @brief Add a native integer to a real or complex value.
 * @param number Borrowed live value, unchanged and never retained.
 * @param value Native signed operand.
 * @return Independent result released with num_destroy(), following num_add()'s precision and failure rules.
 * Exact inputs remain exact; floating and complex inputs retain their ordinary numerical policy.
 */
number_t num_add_long(const number_t number, long value);

/**
 * @brief Multiply a real or complex value by a native integer.
 * @param number Borrowed live value, unchanged and never retained.
 * @param value Native signed operand.
 * @return Independent result released with num_destroy(), following num_mul()'s precision and failure rules.
 * Exact inputs remain exact; floating and complex inputs retain their ordinary numerical policy.
 */
number_t num_mul_long(const number_t number, long value);

/**
 * @brief Negate an exact or finite real or complex value.
 * @param number Borrowed valid value, never consumed or modified.
 * @return Independently owned negation, or an invalid handle for invalid input, domain or allocation failure.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_neg(const number_t number);

/**
 * @brief Return the non-negative real magnitude of an exact or finite real or complex value.
 * @param number Borrowed valid value, never consumed or modified; complex values use their Euclidean norm.
 * @return Independently owned magnitude, or an invalid handle for invalid input, domain or allocation failure.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_abs(const number_t number);

/**
 * @brief Return the real sign or the unit direction of a finite complex number.
 * @param number Borrowed real or complex value, never modified or retained.
 * @return Independently owned exact -1, zero or one for a real input, or number/abs(number) for a
 * finite non-real input; release with num_destroy(). Real infinities have their ordinary signs.
 * NaN and non-real infinities return NaN; invalid handles fail. Complex direction results retain at
 * least106 significant bits. Defaults and host rounding are unchanged; independent calls are reentrant.
 */
number_t num_sgn(const number_t number);

/**
 * @brief Return a reciprocal using the original value's concrete arithmetic and precision policy.
 * @param number Borrowed live integer, rational, floating or Cartesian value, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Exact inputs retain exact results and exact zero fails with EDOM. Floating and Cartesian division
 * retains its classified-zero, infinity and NaN rules. Inexact results use the stored source budget;
 * changing only the calling default cannot widen or narrow them. No source or host-mode change occurs,
 * new owners follow the calling scope and independent immutable calls are reentrant.
 */
number_t num_inv(const number_t number);

/**
 * @brief Return the complex conjugate, reversing the imaginary coordinate's sign.
 * @param number Borrowed real or complex value, unchanged and never retained.
 * @return Independent value released with num_destroy(), or invalid on input or allocation failure.
 * Real inputs retain their value. Coordinates retain their precision and exactness.
 */
number_t num_conj(const number_t number);

/**
 * @brief Square a real or complex value.
 * @param number Borrowed live value, unchanged and never retained.
 * @return Independent result released with num_destroy(), or invalid on input, allocation or range failure.
 * Exact inputs stay exact; floating and complex results follow num_mul()'s precision and non-finite rules.
 */
number_t num_sqr(const number_t number);

/**
 * @brief Raise a real or complex base to a real or complex exponent.
 * @param base Borrowed live base, unchanged and never retained.
 * @param exponent Borrowed live exponent, unchanged and never retained.
 * @return Independent result released with num_destroy(), or invalid on input, domain, allocation or range failure.
 * Exact integer powers retain exact results where supported. Other powers use the principal complex branch and
 * the operands' precision rules; 0^0 is one. Non-finite inputs follow the corresponding numerical limits.
 */
number_t num_pow(const number_t base, const number_t exponent);

/**
 * @brief Raise a real or complex value to a signed native integer exponent.
 * @param number Borrowed live value, unchanged and never retained.
 * @param exponent Signed exponent; a negative exponent requires a non-zero base.
 * @return Independent result released with num_destroy(), following num_pow()'s precision and failure rules.
 * Exact inputs remain exact when their integer power is defined.
 */
number_t num_pow_int(const number_t number, int exponent);

/**
 * @brief Construct an exact signed integer power of ten.
 * @param exponent10 Signed decimal exponent; negative values produce a rational.
 * @return Owned exact value, or invalid on domain/allocation failure; release with num_destroy().
 */
number_t num_pow10(int exponent10);

/**
 * @brief Multiply a real or Cartesian value by an integer power of ten.
 * @param number Borrowed live value, unchanged and never retained.
 * @param exponent10 Signed decimal exponent; INT_MIN is accepted for finite components.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * Exact integers and fractions remain exact. Floating components round once to nearest, with ties to
 * even, at the input's effective precision; exact Cartesian components remain exact. Named constants
 * regenerate while ordinary captured digits stay fixed. Zero scaling and zero values preserve their
 * existing precision, container and signed zeros. Infinities retain their signs and NaNs remain NaNs;
 * Cartesian coordinates scale independently, including when the other coordinate is non-finite.
 * Large finite exponents use bounded powers of five
 * and a separate binary scale rather than exponent-sized integer storage. Exact results still require
 * their complete integer/fraction storage. An exhausted finite refinement budget reports ERANGE.
 * Sources, precision defaults and host rounding mode remain unchanged. Ordinary scopes apply and
 * independent immutable calls are reentrant; shared source mutation requires serialisation.
 */
number_t num_mul_pow10(const number_t number, int exponent10);

/**
 * @brief Scale a real or complex value by a power of two.
 * @param number Borrowed live value, unchanged and never retained.
 * @param exponent2 Signed binary exponent; fractional results remain exact.
 * @return Independent result released with num_destroy(), or invalid on input, range or allocation failure.
 * Exact inputs stay exact; floating coordinates keep their precision, signs and non-finite classes.
 */
number_t num_ldexp(const number_t number, int exponent2);

/**
 * @brief Divide signed integers, producing a quotient truncated towards zero and its remainder.
 * @param[in] dividend Borrowed signed integer, passed by value and not consumed.
 * @param[in] divisor Borrowed non-zero signed integer, passed by value and not consumed.
 * @param[out] quotient Owning destination, live or zero-initialised, for the quotient; must differ from remainder.
 * @param[out] remainder Owning destination for dividend - quotient*divisor, with the dividend's sign or zero.
 * @return 0 on success, -1 for NULL outputs, invalid inputs, aliased output payloads, a zero divisor or allocation failure.
 * Failure leaves both owning destinations unchanged. Successful output replaces and releases each preceding value.
 * @note Either output may be the original handle from which an input was passed. Both results are computed before
 * either destination is replaced. No input storage is retained; release both outputs with num_destroy().
 */
int num_divmod(const number_t dividend, const number_t divisor,
                  number_t *quotient, number_t *remainder);

/**
 * @brief Divide with an explicit integer rounding direction.
 * @param a Borrowed dividend.
 * @param b Borrowed non-zero divisor.
 * @param rounding Truncation, floor or ceiling.
 * @param quotient Owning output, distinct from remainder; may own an input.
 * @param remainder Owning output satisfying a = quotient*b + remainder.
 * @return Zero on success; -1 on invalid arguments, zero divisor or allocation failure; preserves outputs on failure.
 */
int num_divmod_round(number_t a, number_t b, number_round_t rounding, number_t *quotient, number_t *remainder);

/**
 * @brief Compute a checked exact integer quotient.
 * @param dividend Borrowed dividend.
 * @param divisor Borrowed non-zero divisor.
 * @return Owned quotient released with num_destroy(), or invalid on inexact division (EDOM), invalid input or
 * allocation failure.
 */
number_t num_divexact(number_t dividend, number_t divisor);

/** @} */

/**
 * @name Number theory and integer operations
 * @{
 */
/**
 * @brief Test exact divisibility.
 * @param number Borrowed integer.
 * @param divisor Borrowed divisor; zero divides only zero.
 * @return True for divisibility; false for invalid input or failure. No input is consumed.
 */
bool num_is_divisible(number_t number, number_t divisor);

/**
 * @brief Test congruence modulo an integer.
 * @param left Borrowed first integer.
 * @param right Borrowed second integer.
 * @param modulus Borrowed modulus; zero requests equality.
 * @return True for congruence; false for invalid input or failure. Inputs remain unchanged.
 */
bool num_is_congruent(number_t left, number_t right, number_t modulus);

/**
 * @brief Compute the non-negative greatest common divisor of two exact integers.
 * @param left Borrowed signed integer; ownership is not consumed.
 * @param right Borrowed signed integer; ownership is not consumed.
 * @return Independently owned exact GCD, or an invalid handle for invalid inputs or allocation failure.
 * gcd(0,0) is zero and gcd(a,0) is abs(a). Release with num_destroy(); neither input is modified.
 */
number_t num_gcd(const number_t left, const number_t right);

/**
 * @brief Compute g >= 0 and Bezout coefficients satisfying a*x + b*y = g.
 * @param a Borrowed integer; ownership is not consumed.
 * @param b Borrowed integer; ownership is not consumed.
 * @param[out] gcd_out Owning destination for g, live or cleared.
 * @param[out] x_out Owning destination for x, distinct from both other output owners.
 * @param[out] y_out Owning destination for y, distinct from both other output owners.
 * @return Zero on success, -1 on invalid inputs, aliased outputs or allocation failure.
 * Failure preserves all destinations. Inputs may be output owners; all results are computed first.
 * Release each result with num_destroy(); gcdext(0,0) returns g=0,x=1,y=0.
 */
int num_gcdext(const number_t a, const number_t b,
               number_t *gcd_out, number_t *x_out, number_t *y_out);

/**
 * @brief Compute the non-negative least common multiple of two integers.
 * @param a Borrowed first integer, not consumed or modified.
 * @param b Borrowed second integer, not consumed or modified.
 * @return Zero if either input is zero, as an independently owned value, or invalid on input/domain/allocation failure.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_lcm(const number_t a, const number_t b);

/**
 * @brief Reduce an integer modulo the absolute value of a non-zero modulus.
 * @param number Borrowed dividend, not consumed or modified.
 * @param modulus Borrowed non-zero modulus, not consumed or modified.
 * @return Owned residue in [0,abs(modulus)), or invalid on input/domain/allocation failure.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_mod(const number_t number, const number_t modulus);

/**
 * @brief Find an integer inverse modulo an absolute modulus.
 * @param number Borrowed integer to invert, not consumed or modified.
 * @param modulus Borrowed non-zero modulus, not consumed or modified.
 * @return Owned residue in [0,abs(modulus)), or invalid on input/domain/allocation failure.
 * Non-coprime inputs have no inverse; zero moduli are rejected.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_modinv(const number_t number, const number_t modulus);

/**
 * @brief Compute exact modular exponentiation without forming the unreduced power.
 * @param base Borrowed integer, not changed or retained.
 * @param exponent Borrowed non-negative integer, not changed or retained.
 * @param modulus Borrowed positive integer, not changed or retained.
 * @return Owned residue in [0,modulus), or invalid on input/domain/allocation failure.
 * Modulus one returns zero. Release with num_destroy().
 */
number_t num_powmod(const number_t base, const number_t exponent, const number_t modulus);

/**
 * @brief Compute modular power with a fixed arithmetic schedule for secret exponent bits.
 * @param base Borrowed integer; initial public reduction is variable-time.
 * @param exponent Borrowed positive integer; its bit length is public.
 * @param modulus Borrowed positive odd modulus; its bit length is public.
 * @return Owned residue released with num_destroy(), or invalid on domain, size or allocation failure. Fixed-width
 * masked arithmetic avoids exponent-bit branches and indexed lookups; this experimental implementation has no
 * independent side-channel certification.
 */
number_t num_powmod_sec(number_t base, number_t exponent, number_t modulus);

/**
 * @brief Compute the generalised quadratic residue symbol.
 * @param numerator Borrowed signed integer.
 * @param denominator Borrowed signed integer, including zero and even values.
 * @return -1, zero or one; returns zero and sets errno on invalid input or allocation failure. Inputs remain unchanged.
 */
int num_kronecker(number_t numerator, number_t denominator);

/**
 * @brief Compute the Jacobi quadratic residue symbol.
 * @param numerator Borrowed signed integer.
 * @param denominator Borrowed positive odd integer.
 * @return -1, zero or one; zero with errno on domain, input or allocation failure. Inputs remain unchanged.
 */
int num_jacobi(number_t numerator, number_t denominator);

/**
 * @brief Compute the Legendre symbol for an odd prime modulus.
 * @param numerator Borrowed integer.
 * @param prime Borrowed positive odd prime; primality is a caller precondition.
 * @return -1, zero or one; zero with errno on input, domain or allocation failure. No primality proof is performed.
 */
int num_legendre(number_t numerator, number_t prime);

/**
 * @brief Remove every occurrence of an integer factor.
 * @param number Borrowed non-zero signed integer.
 * @param factor Borrowed integer with magnitude greater than one; its magnitude is used.
 * @param reduced Owning output retaining the input sign.
 * @param multiplicity Output count written only on success.
 * @return Zero on success, -1 on input, domain, count overflow or allocation failure; outputs are preserved on failure.
 */
int num_remove_factor(number_t number, number_t factor, number_t *reduced, size_t *multiplicity);

/**
 * @brief Compute the floor of the non-negative integer square root.
 * @param number Borrowed integer, never consumed or modified.
 * @return Owned non-negative integer root, or invalid for a negative/invalid input or allocation failure.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_isqrt(const number_t number);

/**
 * @brief Compute an integer nth root truncated towards zero.
 * @param number Borrowed integer; negative inputs require odd degree.
 * @param degree Positive root degree.
 * @return Owned integer root released with num_destroy(), or invalid on domain, size or allocation failure.
 */
number_t num_iroot(number_t number, unsigned long degree);

/**
 * @brief Compute an integer root and its exact power remainder.
 * @param number Borrowed integer.
 * @param degree Positive root degree; negative inputs require odd degree.
 * @param root Owning root output, distinct from remainder; may own number.
 * @param remainder Owning output for number-root^degree; may own number.
 * @return Zero on success; -1 on invalid arguments, domain or allocation failure; outputs are preserved on failure.
 */
int num_irootrem(number_t number, unsigned long degree, number_t *root, number_t *remainder);

/**
 * @brief Test whether an integer is a perfect square.
 * @param number Borrowed integer.
 * @return True for a non-negative perfect square, including zero; false for invalid input or failure.
 */
bool num_is_square(number_t number);

/**
 * @brief Test whether an integer is an exact integer power with exponent greater than one.
 * @param number Borrowed integer; negative powers require odd exponents.
 * @return True for a perfect power, including zero and units; false for invalid input or failure.
 */
bool num_is_power(number_t number);

/**
 * @brief Test an integer for primality, using deterministic evidence through 64 bits.
 * @param number Borrowed integer, never modified or retained.
 * @return True for a proven 64-bit prime, a Mersenne prime proved by Lucas--Lehmer, or a larger
 * probable prime passing Baillie--PSW and one additional reproducibly selected Miller--Rabin witness;
 * false for invalid inputs, composites or allocation failure. Other larger true results are not proofs.
 * No input storage is retained; work grows with the bit length.
 */
bool num_is_prime(const number_t number);

/**
 * @brief Distinguish a proven prime, a composite and an unresolved probable prime.
 * @param number Borrowed integer, never modified or retained.
 * @return PRIME for deterministic evidence through 64 bits, COMPOSITE for a witnessed composite,
 * or UNKNOWN for a larger probable prime, invalid input or failure. Inputs remain unchanged.
 */
number_primality_t num_prove_prime(const number_t number);

/**
 * @brief Find the first prime candidate strictly greater than an integer.
 * @param number Borrowed integer, never consumed or modified.
 * @return Owned prime candidate, or invalid on input/allocation failure. Values below two return two.
 * Through 64 bits results are proven; larger results use the documented probable-prime policy.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_next_prime(const number_t number);

/**
 * @brief Find the first prime candidate strictly less than an integer.
 * @param number Borrowed integer, never consumed or modified.
 * @return Owned prime candidate, or invalid on input/domain/allocation failure. Inputs at most two fail.
 * Through 64 bits results are proven; larger results use the documented probable-prime policy.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_prev_prime(const number_t number);

/**
 * @brief Factorise a positive integer completely, retaining proven factors only.
 * @param number Borrowed positive integer, never modified or retained.
 * @return Owned complete ascending factorisation, or NULL for invalid input or allocation failure.
 * One has an empty factorisation. Release with num_factors_free(); no partial result is returned.
 * Native composites use deterministic primality testing and bounded Pollard searches with an exact trial fallback.
 * Larger unresolved factors use exact trial division; runtime can be very large and has no fixed work budget.
 */
number_factors_t *num_factors(const number_t number);

/**
 * @brief Release a complete factorisation and all its independently owned prime values.
 * @param factors Owned result to consume, or NULL. All entries become invalid after this call.
 * @return Nothing. No borrowed numerical input is destroyed.
 */
void num_factors_free(number_factors_t *factors);

/**
 * @brief Compute n! exactly, using balanced products.
 * @param n Non-negative native integer index; no state is retained.
 * @return Owned positive integer, or invalid on allocation/range failure; 0! is one.
 * Release with num_destroy(). Work and storage grow with n.
 */
number_t num_factorial(unsigned long n);

/**
 * @brief Compute n*(n-step)*(n-2*step) and so on.
 * @param n Non-negative starting integer; zero gives one.
 * @param step Positive decrement; two computes the double factorial.
 * @return Owned integer released with num_destroy(), or invalid on zero step, range or allocation failure.
 */
number_t num_multifactorial(unsigned long n, unsigned long step);

/**
 * @brief Multiply all primes not exceeding n.
 * @param n Inclusive non-negative prime bound.
 * @return Owned integer released with num_destroy(), or invalid on range or allocation failure.
 */
number_t num_primorial(unsigned long n);

/**
 * @brief Compute a binomial coefficient for an exact, finite real or complex upper argument.
 * @param n Borrowed upper number, not consumed or modified; negative and named values are supported.
 * @param k Borrowed finite real or complex lower argument, unchanged. Negative integral values return zero.
 * @return Independent coefficient, released with num_destroy(), or invalid with EINVAL for invalid inputs,
 * EDOM at unsupported poles, ENOMEM for allocation failure or EOVERFLOW for an unrepresentable result size.
 * Integer and rational upper arguments preserve exact coefficient products and final fraction reduction.
 * Exact complex arguments preserve exact components; finite real/complex arguments use guarded products
 * at their existing precision, regenerating named components on wider retries. Non-integral or large lower
 * arguments use the analytic continuation through Beta. Non-negative integral n with integral k>n returns
 * zero. Defaults and borrowed inputs are unchanged; immutable independent calls are reentrant.
 */
number_t num_binomial(const number_t n, const number_t k);

/**
 * @brief Compute the nth Fibonacci number exactly, with F(0)=0 and F(1)=1.
 * @param n Non-negative native integer index; no state is retained.
 * @return Owned non-negative integer, or invalid on allocation/range failure.
 * Release with num_destroy(). Work and storage grow with the result.
 */
number_t num_fibonacci(unsigned long n);

/**
 * @brief Compute adjacent Fibonacci numbers.
 * @param n Non-negative index; at zero the previous value is F(-1)=1.
 * @param current Owning output for F(n), distinct from previous.
 * @param previous Owning output for F(n-1).
 * @return Zero on success, -1 on invalid outputs, range or allocation failure; outputs are preserved on failure.
 */
int num_fibonacci_pair(unsigned long n, number_t *current, number_t *previous);

/**
 * @brief Compute the nth Lucas number, L(0)=2 and L(1)=1.
 * @param n Non-negative sequence index.
 * @return Owned integer released with num_destroy(), or invalid on range or allocation failure.
 */
number_t num_lucas(unsigned long n);

/**
 * @brief Compute adjacent Lucas numbers.
 * @param n Non-negative index; at zero the previous value is L(-1)=-1.
 * @param current Owning output for L(n), distinct from previous.
 * @param previous Owning output for L(n-1).
 * @return Zero on success, -1 on invalid outputs, range or allocation failure; outputs are preserved on failure.
 */
int num_lucas_pair(unsigned long n, number_t *current, number_t *previous);

/**
 * @brief Count unordered partitions of a non-negative integer.
 * @param number Borrowed integer, never consumed or modified.
 * @return Owned exact count, or invalid on input/range/allocation failure. Negative integers return zero.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_partition(const number_t number);

/**
 * @brief Complement the significant binary digits of a non-negative integer.
 * @param number Borrowed non-negative integer, unchanged; zero has one significant binary digit.
 * @return Owned exact complement, or invalid for negative/non-integral input or allocation failure.
 * For example, eight (1000 in binary) becomes seven (0111), and zero becomes one.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_bit_not(const number_t number);

/**
 * @brief Intersect infinite two's-complement bit sequences.
 * @param a Borrowed first integer, not consumed or modified.
 * @param b Borrowed second integer, not consumed or modified.
 * @return The exact bitwise AND, as an independently owned value, or invalid on input/domain/allocation failure.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_bit_and(const number_t a, const number_t b);

/**
 * @brief Unite infinite two's-complement bit sequences.
 * @param a Borrowed first integer, not consumed or modified.
 * @param b Borrowed second integer, not consumed or modified.
 * @return The exact bitwise OR, as an independently owned value, or invalid on input/domain/allocation failure.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_bit_or(const number_t a, const number_t b);

/**
 * @brief Take the exclusive OR of infinite two's-complement bit sequences.
 * @param a Borrowed first integer, not consumed or modified.
 * @param b Borrowed second integer, not consumed or modified.
 * @return The exact bitwise XOR, as an independently owned value, or invalid on input/domain/allocation failure.
 * Release successful results with num_destroy(); no borrowed storage is retained.
 */
number_t num_bit_xor(const number_t a, const number_t b);

/**
 * @brief Shift an integer's magnitude left, retaining its sign.
 * @param number Borrowed integer, not consumed or modified.
 * @param bits Signed distance. A negative distance divides by a power of two, truncating towards zero.
 * @return Independently owned integer, or invalid on input/domain/range/allocation failure.
 * Release with num_destroy(); no input storage is retained.
 */
number_t num_shl(const number_t number, long bits);

/**
 * @brief Divide an integer by a power of two, truncating towards zero.
 * @param number Borrowed integer, not consumed or modified.
 * @param bits Signed distance. A negative distance shifts left exactly, without fixed-width wrap.
 * @return Independently owned integer, or invalid on input/domain/range/allocation failure.
 * Release with num_destroy(); no input storage is retained.
 */
number_t num_shr(const number_t number, long bits);

/**
 * @brief Set a bit in an infinite two's-complement integer.
 * @param number Borrowed integer, not consumed or modified.
 * @param bit_index Native operand or index. Bit zero is least significant; negative inputs have infinitely many leading ones.
 * @return Independently owned integer, or invalid on input/domain/range/allocation failure.
 * Release with num_destroy(); no input storage is retained.
 */
number_t num_set_bit(const number_t number, size_t bit_index);

/**
 * @brief Clear a bit in an infinite two's-complement integer.
 * @param number Borrowed integer, not consumed or modified.
 * @param bit_index Native operand or index. Bit zero is least significant; negative inputs have infinitely many leading ones.
 * @return Independently owned integer, or invalid on input/domain/range/allocation failure.
 * Release with num_destroy(); no input storage is retained.
 */
number_t num_clear_bit(const number_t number, size_t bit_index);

/**
 * @brief Toggle an infinite two's-complement bit.
 * @param number Borrowed integer.
 * @param bit_index Least-significant-first bit index.
 * @return Owned integer released with num_destroy(), or invalid on input, range or allocation failure.
 */
number_t num_toggle_bit(number_t number, size_t bit_index);

/**
 * @brief Inspect an infinite two's-complement bit, including sign extension.
 * @param number Borrowed integer, not changed or retained.
 * @param bit_index Zero-based least-significant-first index, including arbitrarily large indexes.
 * @return The bit value, or false for invalid input. Allocates nothing.
 */
bool num_test_bit(const number_t number, size_t bit_index);

/**
 * @brief Obtain the number of bits in an integer's absolute magnitude.
 * @param number Borrowed integer, not changed or retained.
 * @return Significant magnitude bits; zero for zero or invalid input. Allocates nothing.
 */
size_t num_bit_length(const number_t number);

/**
 * @brief Count set bits in an infinite two's-complement integer.
 * @param number Borrowed integer.
 * @return Population count; SIZE_MAX for a negative integer, invalid input or overflow. No allocation.
 */
size_t num_popcount(number_t number);

/**
 * @brief Count differing bits in two infinite integer bit sequences.
 * @param left Borrowed first integer.
 * @param right Borrowed second integer.
 * @return Hamming distance; SIZE_MAX for differing signs, invalid input or overflow. No allocation.
 */
size_t num_hamdist(number_t left, number_t right);

/**
 * @brief Find a selected bit at or above a starting position.
 * @param number Borrowed integer with infinite sign extension.
 * @param start Inclusive least-significant-first bit index.
 * @param set True searches for one, false for zero.
 * @return First matching index, or SIZE_MAX when none is representable or input is invalid. No allocation.
 */
size_t num_scan_bit(number_t number, size_t start, bool set);

/**
 * @brief Create an independent reproducible pseudo-random integer stream.
 * @param seed Initial seed expanded into a non-zero private generator state.
 * @return Owned generator released with num_random_free(), or NULL on allocation failure. Not suitable for
 * cryptography.
 */
num_random_t *num_random_new(uint64_t seed);

/**
 * @brief Release a pseudo-random integer stream.
 * @param random Owned generator to consume, or NULL.
 * @return Nothing. All views expire; concurrent use of one generator requires external synchronisation.
 */
void num_random_free(num_random_t *random);

/**
 * @brief Generate a uniform integer in [0,2^bits).
 * @param random Borrowed mutable generator, exclusively accessed for this call.
 * @param bits Maximum bit length; zero returns zero.
 * @return Owned integer released with num_destroy(), or invalid on invalid generator, size or allocation failure.
 * Generator state may advance on failure.
 */
number_t num_random_bits(num_random_t *random, size_t bits);

/**
 * @brief Generate an unbiased integer below a positive bound by rejection sampling.
 * @param random Borrowed mutable generator, exclusively accessed for this call.
 * @param bound Borrowed positive integer.
 * @return Owned uniform integer in [0,bound), released with num_destroy(), or invalid on input, domain or allocation
 * failure.
 */
number_t num_random_below(num_random_t *random, number_t bound);

/**
 * @brief Generate an integer with alternating random-length bit runs for stress testing.
 * @param random Borrowed mutable generator, exclusively accessed for this call.
 * @param bits Requested exact bit length; zero returns zero.
 * @return Owned non-negative integer released with num_destroy(), or invalid on input, size or allocation failure.
 * Distribution is deliberately non-uniform.
 */
number_t num_random_runs(num_random_t *random, size_t bits);

/** @} */

/**
 * @name Precision and conversion
 * @{
 */
/**
 * @brief Set the process-wide significant binary precision for subsequent floating-point construction.
 * @param bits Non-zero requested precision; exponent and allocation arithmetic must remain representable.
 * @return Zero on success, or -1 with EINVAL for an invalid precision, leaving the previous default unchanged.
 * The initial default is 1024 bits. Existing values and exact arithmetic are unchanged. Atomic access
 * prevents torn concurrent reads; callers should coordinate policy changes within a calculation.
 */
int num_set_default_prec_bits(size_t bits);

/**
 * @brief Read the current process-wide floating-point precision policy.
 * @return Significant binary bits, initially 1024; no allocation or ownership transfer occurs.
 * Atomic reads may be used concurrently with default updates.
 */
size_t num_get_default_prec_bits(void);

/**
 * @brief Set the default using a significant decimal-digit budget.
 * @param digits Positive significant decimal digits, converted upwards to sufficient binary precision.
 * @return Zero on success, or -1 with EINVAL for an invalid budget; the previous policy survives failure.
 * Existing values retain their precision and exact values retain every digit; concurrent policy rules
 * match num_set_default_prec_bits(). No numerical storage is allocated.
 */
int num_set_default_prec_digits(size_t digits);

/**
 * @brief Read the decimal significant-digit budget guaranteed by the current binary precision.
 * @return floor(bits*log10(2)); very small binary budgets may report zero decimal digits.
 * Allocates nothing, transfers no ownership and uses one atomic default read.
 */
size_t num_get_default_prec_digits(void);

/**
 * @brief Change a floating value's stored precision, preserving its value on failure.
 * @param number Required address of a live owning value; exact integers and fractions are preserved unchanged.
 * @param bits Non-zero requested significant binary precision.
 * @return Zero on success, or -1 with EINVAL/ENOTSUP/allocation failure, preserving the original value.
 * Lower precision rounds; greater precision preserves ordinary values without reconstructing discarded
 * information. Owned named-constant snapshots regenerate their mathematical value at the new budget.
 * The successful replacement retains ordinary num_destroy() and scope ownership.
 * Shared mutation requires synchronisation; independent values may be changed concurrently.
 * A local alias of an immortal constant becomes an owned snapshot; the shared constant is unchanged.
 * Never pass the address of a const global to this mutator.
 */
int num_set_prec_bits(number_t *number, size_t bits);

/**
 * @brief Query a live value's stored floating precision.
 * @param number Borrowed value, unchanged and never retained.
 * @return Significant bits, or zero for exact integers/fractions and invalid handles.
 * No allocation or ownership transfer occurs; concurrent immutable reads are safe.
 */
size_t num_get_prec_bits(number_t number);

/**
 * @brief Change stored precision using a significant decimal-digit budget.
 * @param number Required address of a live owning value; exact values remain exact.
 * @param digits Positive decimal budget, converted upwards using the same rule as the default setter.
 * @return Zero on success, or -1 for invalid input or concrete rounding failure, preserving the original value.
 * Ownership and threading rules match num_set_prec_bits(); no discarded information is reconstructed.
 */
int num_set_prec_digits(number_t *number, size_t digits);

/**
 * @brief Query the decimal significant-digit budget guaranteed by stored floating precision.
 * @param number Borrowed value, unchanged and never retained.
 * @return floor(bits*log10(2)), or zero for exact/invalid values; no allocation or ownership transfer occurs.
 * Concurrent immutable reads are safe; shared mutation requires synchronisation.
 */
size_t num_get_prec_digits(number_t number);

/**
 * @brief Query the working precision an exact or inexact value contributes to floating work.
 * @param number Borrowed live value, unchanged and never retained.
 * @return Stored floating precision for inexact values, the current default for exact values, or zero for invalid input.
 * Exact storage is never rounded by this query. It allocates nothing and reads the default atomically.
 */
size_t num_get_effective_prec_bits(number_t number);

/**
 * @brief Read floor(log2(abs(number))) from original numerical storage without floating conversion.
 * @param number Borrowed real value or real-axis complex container, unchanged and never retained.
 * @return Leading binary exponent; zero for zero, an invalid handle or a non-real value. EOVERFLOW
 * reports an exponent outside native long range; named materialisation failures retain errno and give zero.
 * Exact fractions are compared through aligned borrowed words without allocating shifted integers.
 * Floating values use their current stored or named snapshot. Defaults and host mode remain unchanged;
 * ordinary immutable calls allocate nothing and are reentrant.
 */
long num_get_exponent2(const number_t number);

/**
 * @brief Count the significant bits of a floating value's canonical odd unsigned significand.
 * @param number Borrowed live value, unchanged and never retained; complex inputs inspect their real component.
 * @return Actual significand length after removing binary trailing zeros, or zero for zero, invalid input
 * or exact integer/rational storage. This reports stored significant digits, rather than unused precision
 * capacity. EOVERFLOW reports a length outside size_t; named materialisation failures retain errno.
 * Named snapshots follow their ordinary precision policy. Other queries allocate nothing, preserve defaults
 * and host mode, and permit independent immutable calls.
 */
size_t num_get_mantissa_bits(const number_t number);

/**
 * @brief Read a floating value's canonical odd unsigned significand when it fits in uint64_t.
 * @param number Borrowed live value, unchanged and never retained; complex inputs inspect their real component.
 * @param[out] mantissa Required output, written only on success; the numerical sign is queried separately.
 * @return True for a non-zero floating significand of at most64 bits; false preserves mantissa for a wider
 * significand, zero, exact integer/rational storage, NULL output, invalid input or failed named materialisation.
 * Materialisation retains its errno on failure. Defaults and host mode remain unchanged; ordinary queries
 * allocate nothing and independent immutable calls are reentrant.
 */
bool num_get_mantissa_u64(const number_t number, uint64_t *mantissa);

/**
 * @brief Convert a real numerical value to IEEE binary64 with nearest-even rounding.
 * @param number Borrowed integer, rational, finite float or real-axis complex container, unchanged and never retained.
 * @return Nearest-even double, signed infinity on overflow, signed zero on underflow, or NaN with EINVAL
 * for invalid input and EDOM for a non-real value. Subnormal and halfway results are independent of the
 * host rounding direction. Finite sources retain their complete stored values for conversion;
 * named constants are evaluated at sufficient precision.
 * Allocation failure returns NaN with ENOMEM; other generation failures retain errno. Stored source
 * precision, exactness, precision defaults and host mode remain unchanged. Immutable calls are reentrant.
 */
double num_to_double(const number_t number);

/**
 * @brief Convert a real value to a nearest-leading-double and nearest exact-residual qfloat pair.
 * @param number Borrowed integer, fraction, finite float or real-axis complex container, unchanged and never retained.
 * @return Pair whose hi is nearest-even binary64 and whose lo is nearest-even binary64 of number-hi.
 * A leading overflow returns signed infinity with a zero low component; invalid/non-real inputs return
 * QF_NAN with EINVAL/EDOM. Exact residual zero has a positive low zero; other underflow signs survive.
 * Source digits are retained through both decisions, including sparse residuals beyond106 relative bits.
 * Named identities are evaluated at sufficient precision; explicit rounded snapshots retain their
 * stored digits. Allocation/range failures return QF_NAN
 * with errno set. Defaults, source precision and host rounding mode remain unchanged; immutable calls are reentrant.
 */
qfloat_t num_to_qfloat(const number_t number);

/**
 * @brief Convert an exact real value to a normalised binary mantissa and separate exponent.
 * @param number Borrowed integer or rational.
 * @param exponent Required output for the binary exponent.
 * @return Signed mantissa of magnitude in [0.5,1); zero for zero. Integer conversion rounds towards zero,
 * while rational conversion rounds to nearest, ties to even. NaN with errno on invalid input, allocation
 * failure or exponent overflow. The exponent output is unchanged on failure.
 */
double num_to_double_exp(number_t number, long *exponent);

/**
 * @brief Convert exactly to a signed native long.
 * @param number Borrowed integer.
 * @param value Required destination, written only if the integer fits.
 * @return True on exact success; false preserves output for invalid input or overflow. No allocation.
 */
bool num_to_long(number_t number, long *value);

/**
 * @brief Convert exactly to an unsigned native long.
 * @param number Borrowed integer.
 * @param value Required destination, written only if the integer fits.
 * @return True on exact success; false preserves output for invalid input, negative input or overflow. No allocation.
 */
bool num_to_ulong(number_t number, unsigned long *value);

/**
 * @brief Check representability in a specified primitive integer width.
 * @param number Borrowed integer.
 * @param bits Positive target width in bits.
 * @param is_signed True selects a two's-complement signed target; false an unsigned target.
 * @return True when representable; false for invalid input or zero width. No allocation.
 */
bool num_fits_integer(number_t number, unsigned bits, bool is_signed);

/**
 * @brief Extract independent exact integer numerator and positive denominator.
 * @param value Borrowed live integer or rational, unchanged; may alias either output's value.
 * @param[in,out] numerator Required owning destination, live or cleared, distinct from denominator.
 * @param[in,out] denominator Required owning destination, live or cleared, distinct from numerator.
 * @return True on success, false for invalid input/output or allocation failure, preserving both outputs.
 * Successful outputs are released with num_destroy() and follow ordinary temporary-scope rules.
 */
bool num_get_fraction_parts(number_t value, number_t *numerator, number_t *denominator);

/**
 * @brief Export a portable minimal big-endian magnitude; zero needs zero bytes.
 * @param number Borrowed signed integer; sign is queried separately with num_sign().
 * @param bytes Writable output, or NULL to query the required length.
 * @param capacity Available bytes; ignored for a length-only query.
 * @param used Required output for the byte count.
 * @return Zero on success; -1 on invalid arguments or insufficient capacity. Buffer and used remain unchanged on
 * failure.
 */
int num_to_bytes(number_t number, unsigned char *bytes, size_t capacity, size_t *used);

/**
 * @brief Render an exact integer in a selected radix.
 * @param number Borrowed integer.
 * @param base Radix 2..62; digits above nine use lowercase through radix 36, then uppercase followed by lowercase.
 * @return Owned NUL-terminated text released with free(), or NULL on invalid input, radix, size or allocation failure.
 */
char *num_to_base(number_t number, unsigned base);

/**
 * @brief Render an exact value as canonical integer or numerator/denominator C text.
 * @param number Borrowed live integer or rational, not consumed or modified.
 * @return Independently allocated NUL-terminated text, released with free(), or NULL on failure.
 * Zero is "0"; fractions use reduced signed numerator and positive denominator.
 * Negatives use one leading minus. No precision is lost or grouping added.
 * Invalid input sets errno to EINVAL; allocation/size failures set ENOMEM/EOVERFLOW.
 * Independent calls are reentrant; mutation of a shared input requires serialisation.
 */
char *num_to_c_string(const number_t number);

/**
 * @brief Render a number as an owned MARS string, preserving exact fractions.
 * @param number Borrowed live number, not consumed or modified.
 * @return Independently owned exact string, released with string_free(), or NULL on invalid input or failure.
 * Integers use ordinary decimal digits; reduced fractions use vulgar glyphs where available and
 * superscript/subscript fraction notation otherwise. num_to_c_string() instead retains parseable ASCII a/b.
 * Finite points use their ordinary decimal presentation; complex components retain independent types.
 * Mathematical zero is written as "0" regardless of its stored sign. Use num_to_c_string(), an
 * explicit numerical format or DMS output when the sign of a floating zero must remain visible.
 * String construction may additionally fail to allocate.
 * This optional bridge requires the existing MARS string module, without changing the numerical implementation.
 * Independent calls are reentrant; mutation of a shared input requires serialisation.
 */
string_t *num_to_string(const number_t number);

/** @} */

/**
 * @name Elementary functions
 * @{
 */
/**
 * @brief Return the exponential.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_exp(const number_t number);

/**
 * @brief Return the exponential minus one, avoiding cancellation near zero.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_expm1(const number_t number);

/**
 * @brief Return the base-two exponential.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_exp2(const number_t number);

/**
 * @brief Return the base-ten exponential.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_exp10(const number_t number);

/**
 * @brief Return the principal natural logarithm.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_log(const number_t number);

/** @brief Return the principal natural logarithm, synonymous with num_log().
 * @param number Borrowed input, unchanged. @return Owner released with num_destroy(), or invalid on
 * domain/range/allocation failure. Independent immutable calls are reentrant.
 */
number_t num_ln(const number_t number);

/**
 * @brief Return the principal logarithm of one plus the input.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_log1p(const number_t number);

/**
 * @brief Return the principal base-two logarithm.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_log2(const number_t number);

/**
 * @brief Return the principal base-ten logarithm.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_log10(const number_t number);

/** @brief Return the principal common logarithm, synonymous with num_log10().
 * @param number Borrowed input, unchanged. @return Owner released with num_destroy(), or invalid on
 * domain/range/allocation failure. Independent immutable calls are reentrant.
 */
number_t num_lg(const number_t number);

/**
 * @brief Return the circular sine in radians.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Recognised named-angle identities retain exact rational storage where possible. Inexact results use
 * effective precision. Experimental guarded refinement is tested against reference
 * results but is not a universal correct-rounding certificate. Independent immutable calls are reentrant.
 */
number_t num_sin(const number_t number);

/**
 * @brief Return the circular cosine in radians.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Recognised named-angle identities retain exact rational storage where possible. Inexact results use
 * effective precision. Experimental guarded refinement is tested against reference
 * results but is not a universal correct-rounding certificate. Independent immutable calls are reentrant.
 */
number_t num_cos(const number_t number);

/**
 * @brief Compute sine and cosine together in radians.
 * @param number Borrowed live real or complex value, unchanged and never retained.
 * @param[out] sin_out Required fresh or cleared destination for an independent num_destroy() owner.
 * @param[out] cos_out Required distinct fresh or cleared destination, released likewise.
 * @return Zero after publishing both answers, with inexact results at the input's effective precision;
 * recognised named-angle identities may retain exact rational storage. Minus one with
 * EINVAL/ENOMEM/EOVERFLOW leaves both destinations unchanged. Existing live destination contents must
 * be released before the call. Signed zeros are retained. Guarded refinement is extensively checked,
 * but is not a universal correct-rounding certificate. Immutable disjoint calls are reentrant.
 */
int num_sincos(const number_t number, number_t *sin_out, number_t *cos_out);

/**
 * @brief Return the circular tangent in radians.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Recognised named-angle identities retain exact rational storage where possible. Inexact results use
 * effective precision. Experimental guarded refinement is tested against reference
 * results but is not a universal correct-rounding certificate. Independent immutable calls are reentrant.
 */
number_t num_tan(const number_t number);

/**
 * @brief Return the reciprocal cosine.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Recognised named-angle identities retain exact rational storage where possible. Inexact results use
 * effective precision. Experimental guarded refinement is tested against reference
 * results but is not a universal correct-rounding certificate. Independent immutable calls are reentrant.
 */
number_t num_sec(const number_t number);

/**
 * @brief Return the reciprocal sine.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Recognised named-angle identities retain exact rational storage where possible. Inexact results use
 * effective precision. Experimental guarded refinement is tested against reference
 * results but is not a universal correct-rounding certificate. Independent immutable calls are reentrant.
 */
number_t num_cosec(const number_t number);

/**
 * @brief Return the reciprocal tangent.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Recognised named-angle identities retain exact rational storage where possible. Inexact results use
 * effective precision. Experimental guarded refinement is tested against reference
 * results but is not a universal correct-rounding certificate. Independent immutable calls are reentrant.
 */
number_t num_cot(const number_t number);

/**
 * @brief Return the principal inverse sine in radians.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_asin(const number_t number);

/**
 * @brief Return the principal inverse cosine in radians.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_acos(const number_t number);

/**
 * @brief Return the principal inverse tangent in radians.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_atan(const number_t number);

/**
 * @brief Return the quadrant-aware angle of a real Cartesian pair, or atan(y/x) for non-real inputs.
 * @param y Borrowed ordinate, unchanged and never retained; signed zero selects the branch side.
 * @param x Borrowed abscissa, unchanged and never retained; a real signed zero selects the axis quadrant.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Real results lie in [-pi,pi], retain signed zero and use the greater effective operand precision.
 * Real-valued complex inputs use their real components. Non-real continuation follows the existing
 * Number convention atan(y/x). No input/default precision changes; independent calls are reentrant.
 */
number_t num_atan2(const number_t y, const number_t x);

/**
 * @brief Return the principal inverse secant, acos(1/x).
 * @param number Borrowed live real or complex value, unchanged and never retained.
 * @return Independent nearest-even result at the effective operand precision, released with num_destroy().
 * Real-domain failures promote to the principal complex continuation. Poles, invalid inputs,
 * allocation failures and exponent overflow return an invalid handle with errno set. Exact inputs
 * use the default precision; named constants retain their precision-growing identity. Calls are reentrant.
 */
number_t num_asec(const number_t number);

/**
 * @brief Return the principal inverse cosecant, asin(1/x).
 * @param number Borrowed live real or complex value, unchanged and never retained.
 * @return Independent nearest-even result at the effective operand precision, released with num_destroy().
 * Real-domain failures promote to the principal complex continuation. Poles, invalid inputs,
 * allocation failures and exponent overflow return an invalid handle with errno set. Exact inputs
 * use the default precision; named constants retain their precision-growing identity. Calls are reentrant.
 */
number_t num_acosec(const number_t number);

/**
 * @brief Return the inverse cotangent, (log(x+i)-log(x-i))/(2i), with real range [0,pi].
 * @param number Borrowed live real or complex value, unchanged and never retained.
 * @return Independent nearest-even result at the effective operand precision, released with num_destroy().
 * Real-domain failures promote to the principal complex continuation. Poles, invalid inputs,
 * allocation failures and exponent overflow return an invalid handle with errno set. Exact inputs
 * use the default precision; named constants retain their precision-growing identity. Calls are reentrant.
 */
number_t num_acot(const number_t number);

/**
 * @brief Return the principal argument of a real or complex value in radians.
 * @param number Borrowed valid value, unchanged and never retained; complex signed zeros select the cut side.
 * @return Independent real owner in [-pi,pi], released with num_destroy(), or invalid with
 * EINVAL/ENOMEM/EOVERFLOW. The result uses the input's effective precision. Real positive values and
 * positive zero give positive zero; negative values and negative zero give pi. Reentrant for immutable inputs.
 */
number_t num_arg(const number_t number);

/**
 * @brief Evaluate the versine: 1-cos(x).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Real results propagate source and circular error before rounding.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_versin(const number_t number);

/**
 * @brief Evaluate the vercosine: 1+cos(x).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Real results propagate source and circular error before rounding.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_vercos(const number_t number);

/**
 * @brief Evaluate the coversine: 1-sin(x).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Real results propagate source and circular error before rounding.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_coversin(const number_t number);

/**
 * @brief Evaluate the covercosine: 1+sin(x).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Real results propagate source and circular error before rounding.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_covercos(const number_t number);

/**
 * @brief Evaluate the haversine: (1-cos(x))/2.
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Real results propagate source and circular error before rounding.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_haversin(const number_t number);

/**
 * @brief Evaluate the havercosine: (1+cos(x))/2.
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Real results propagate source and circular error before rounding.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_havercos(const number_t number);

/**
 * @brief Evaluate the hacoversine: (1-sin(x))/2.
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Real results propagate source and circular error before rounding.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_hacoversin(const number_t number);

/**
 * @brief Evaluate the hacovercosine: (1+sin(x))/2.
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Real results propagate source and circular error before rounding.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_hacovercos(const number_t number);

/**
 * @brief Evaluate the principal inverse versine: acos(1-x).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Inverse values select the principal acos/asin branch.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_arcversin(const number_t number);

/**
 * @brief Evaluate the principal inverse vercosine: acos(x-1).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Inverse values select the principal acos/asin branch.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_arcvercos(const number_t number);

/**
 * @brief Evaluate the principal inverse coversine: asin(1-x).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Inverse values select the principal acos/asin branch.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_arccoversin(const number_t number);

/**
 * @brief Evaluate the principal inverse covercosine: asin(x-1).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Inverse values select the principal acos/asin branch.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_arccovercos(const number_t number);

/**
 * @brief Evaluate the principal inverse haversine: acos(1-2*x).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Inverse values select the principal acos/asin branch.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_archaversin(const number_t number);

/**
 * @brief Evaluate the principal inverse havercosine: acos(2*x-1).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Inverse values select the principal acos/asin branch.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_archavercos(const number_t number);

/**
 * @brief Evaluate the principal inverse hacoversine: asin(1-2*x).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Inverse values select the principal acos/asin branch.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_archacoversin(const number_t number);

/**
 * @brief Evaluate the principal inverse hacovercosine: asin(2*x-1).
 * @param number Borrowed real or complex source, unchanged and never retained; angles use radians.
 * @return Independent result at the source's effective precision, released with num_destroy(), or
 * invalid with EINVAL/ENOMEM/EOVERFLOW/EDOM after a numerical failure. Exact rational endpoint
 * distances and growing named identities are preserved. Inverse values select the principal acos/asin branch.
 * Complex continuations use the existing guarded-agreement policy, without a universal rounding
 * certificate. Defaults remain unchanged and independent immutable calls are reentrant.
 */
number_t num_archacovercos(const number_t number);

/**
 * @brief Evaluate normalised sinc(source)=sin(pi*source)/(pi*source), with the unit limit at zero.
 * @param source Borrowed finite real or complex value, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * Zero returns exact one and integral real arguments return exact zero. Other real results are
 * floating at effective precision; mathematically real axes return scalar owners. Original exact
 * fractions retain their original values and named constants retain their mathematical identities.
 * Real binary exponents are limited to32768 and numerical precision to65536 bits. Imaginary-axis magnitudes must be below
 * 65536. The current non-axis complex region requires1/64<=|Re(source)|<2 and
 * 1/64<=|Im(source)|<1/2; wider continuation remains unfinished. These experimental resource limits
 * may reject finite values. Defaults and host mode stay unchanged; ordinary scopes apply and
 * immutable inputs with independently owned results permit reentrant calls.
 */
number_t num_sinc(number_t source);

/**
 * @brief Invert normalised sinc on its real decreasing branch, mapping [0,1] to [1,0].
 * @param source Borrowed finite real target in [0,1], unchanged and never retained. A complex target
 * with zero imaginary part uses the same real branch and retains Cartesian storage.
 * @return Independent Number owner released with num_destroy(), or an invalid owner with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Scalar zero/one targets return exact one/zero. Other results
 * use effective source precision, including an enclosing complex operand's higher-precision zero.
 * Tiny original distances from one remain significant. Real-axis complex results have the opposite
 * imaginary-zero sign to their input.
 * Non-real targets continue this real branch along a straight target path. Unresolved stationary
 * points or resource limits report ERANGE. Complex results have at most8192 significant bits,
 * with additional headroom required for the calculation; real work is limited to65536 bits.
 * Defaults and host rounding remain unchanged, scratch never escapes, ordinary temporary scopes
 * apply, and immutable sources with separately owned results permit reentrant calls.
 */
number_t num_invsinc(number_t source);

/**
 * @brief Return the hyperbolic sine.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_sinh(const number_t number);

/**
 * @brief Return the hyperbolic cosine.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_cosh(const number_t number);

/**
 * @brief Compute hyperbolic sine and cosine together.
 * @param number Borrowed live real or complex value, unchanged and never retained.
 * @param[out] sinh_out Required fresh or cleared destination for an independent num_destroy() owner.
 * @param[out] cosh_out Required distinct fresh or cleared destination, released likewise.
 * @return Zero after publishing both answers at the input's effective precision; minus one with
 * EINVAL/ENOMEM/EOVERFLOW leaves both destinations unchanged. Existing live destination contents must
 * be released before the call. Signed zeros are retained. Guarded refinement is extensively checked,
 * but is not a universal correct-rounding certificate. Immutable disjoint calls are reentrant.
 */
int num_sinhcosh(const number_t number, number_t *sinh_out, number_t *cosh_out);

/**
 * @brief Return the hyperbolic tangent.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_tanh(const number_t number);

/**
 * @brief Return the reciprocal hyperbolic cosine.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_sech(const number_t number);

/**
 * @brief Return the reciprocal hyperbolic sine.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_cosech(const number_t number);

/**
 * @brief Return the reciprocal hyperbolic tangent.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_coth(const number_t number);

/**
 * @brief Return the principal inverse hyperbolic sine.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_asinh(const number_t number);

/**
 * @brief Return the principal inverse hyperbolic cosine.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_acosh(const number_t number);

/**
 * @brief Return the principal inverse hyperbolic tangent.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Correct rounding is not guaranteed for every input.
 * Independent immutable calls are reentrant.
 */
number_t num_atanh(const number_t number);

/**
 * @brief Return the principal inverse hyperbolic secant, acosh(1/x).
 * @param number Borrowed live real or complex value, unchanged and never retained.
 * @return Independent nearest-even result at the effective operand precision, released with num_destroy().
 * Real-domain failures promote to the principal complex continuation. Poles, invalid inputs,
 * allocation failures and exponent overflow return an invalid handle with errno set. Exact inputs
 * use the default precision; named constants retain their precision-growing identity. Calls are reentrant.
 */
number_t num_asech(const number_t number);

/**
 * @brief Return the principal inverse hyperbolic cosecant, asinh(1/x).
 * @param number Borrowed live real or complex value, unchanged and never retained.
 * @return Independent nearest-even result at the effective operand precision, released with num_destroy().
 * Real-domain failures promote to the principal complex continuation. Poles, invalid inputs,
 * allocation failures and exponent overflow return an invalid handle with errno set. Exact inputs
 * use the default precision; named constants retain their precision-growing identity. Calls are reentrant.
 */
number_t num_acosech(const number_t number);

/**
 * @brief Return the principal inverse hyperbolic cotangent, atanh(1/x).
 * @param number Borrowed live real or complex value, unchanged and never retained.
 * @return Independent nearest-even result at the effective operand precision, released with num_destroy().
 * Real-domain failures promote to the principal complex continuation. Poles, invalid inputs,
 * allocation failures and exponent overflow return an invalid handle with errno set. Exact inputs
 * use the default precision; named constants retain their precision-growing identity. Calls are reentrant.
 */
number_t num_acoth(const number_t number);

/**
 * @brief Return the principal square root, preserving exact real roots.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Non-negative real roots use exact integer rounding;
 * complex roots retain guarded refinement without a universal correct-rounding certificate.
 * Independent immutable calls are reentrant.
 */
number_t num_sqrt(const number_t number);

/**
 * @brief Return the principal cube root.
 * @param number Borrowed valid value, unchanged and never retained; real inputs promote to complex when needed.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/EINVAL/ENOMEM/EOVERFLOW.
 * Floating results use effective precision. Non-negative real roots use exact integer rounding;
 * negative real inputs follow the principal complex branch, whose guarded refinement has no universal
 * correct-rounding certificate. Independent immutable calls are reentrant.
 */
number_t num_cubrt(const number_t number);

/**
 * @brief Return the single principal root for a finite, non-zero real or complex order.
 * @param number Borrowed valid radicand, unchanged and never retained.
 * @param order Borrowed valid finite, non-zero index, unchanged and never retained.
 * @return Independent result released with num_destroy(), or invalid with EINVAL for an invalid
 * radicand, EDOM for an invalid, zero or non-finite index, or ENOMEM/EOVERFLOW on failure.
 * For non-zero radicands the principal value is exp(Log(number)/order), using the principal natural logarithm.
 * Order one returns a clone. A zero radicand gives zero when the order has a positive real part;
 * other orders of a zero radicand return invalid with EDOM.
 * Integer orders from two through INT_MAX use the radicand's effective precision; an exact integer
 * index does not increase its budget. General orders use the operands' combined precision. Orders two and three retain
 * their existing square/cube-root rules. Exact results are retained where supported, and named constants
 * grow with working precision. Negative real and non-real radicands use the principal complex branch.
 * Floating results are approximations; correct rounding is not guaranteed for every input.
 * Inputs, defaults and host rounding modes are unchanged; ordinary ownership scopes apply.
 * Independent immutable calls are reentrant.
 */
number_t num_root(const number_t number, const number_t order);


/**
 * @brief Return the non-negative Euclidean norm sqrt(abs(left)^2+abs(right)^2).
 * @param left Borrowed valid real or complex value, unchanged and never retained.
 * @param right Borrowed valid real or complex value, unchanged and never retained.
 * @return Independent real owner released with num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * Perfect integer/rational norms retain exact storage. Otherwise results use the greater effective
 * operand precision, rounding to nearest with ties to even. Captured finite coordinates use certified
 * interval rounding with an exact tie fallback; named identities regenerate at increasing precision.
 * Products are scaled before evaluation so an overflowing intermediate square does not reject a
 * representable norm. Temporary scopes apply normally and independent immutable calls are reentrant.
 */
number_t num_hypot(const number_t left, const number_t right);

/**
 * @brief Floor a real value, or each coordinate of a Cartesian value.
 * @param number Borrowed live value, unchanged and never retained. Exact inputs use exact integer division;
 * floating coordinates retain their stored precision, signed zero and non-finite classes.
 * @return Independent scoped num_destroy() owner with integer presentation, or invalid with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE for invalid input, allocation or materialisation failure. Exact coordinates
 * remain exact. Calls are reentrant and preserve defaults and the host rounding mode.
 */
number_t num_floor(const number_t number);

/**
 * @brief Ceil a real value, or each coordinate of a Cartesian value.
 * @param number Borrowed live value, unchanged and never retained. Exact inputs use exact integer division;
 * floating coordinates retain precision and non-finite classes, including negative zero when rounding to zero.
 * @return Independent scoped num_destroy() owner with integer presentation, or invalid with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. Exact coordinates remain exact; allocation and named materialisation
 * failures return no partial owner. Calls are reentrant and preserve defaults and host rounding.
 */
number_t num_ceil(const number_t number);

/**
 * @brief Round each real or Cartesian coordinate to an integer, with exact halves away from zero.
 * @param number Borrowed live value, unchanged and never retained. Exact inputs remain exact; floating
 * coordinates retain their precision. Signed zero, infinities and NaNs preserve their classes and signs.
 * @return Independent scoped num_destroy() owner with integer presentation, or invalid with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE for invalid input, allocation or materialisation failure. No input is
 * modified, including on failure. Calls are reentrant and preserve defaults and host rounding.
 */
number_t num_round(const number_t number);

/**
 * @brief Round each real or Cartesian coordinate to decimal places, with halves away from zero.
 * @param number Borrowed live value, unchanged and never retained. Exact coordinates retain complete
 * rational results; floating coordinates use their complete stored dyadic value for the decimal decision.
 * @param places Decimal places; negative values round to powers of ten. Zero follows num_round().
 * @return Independent scoped num_destroy() owner, or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * Floating coordinates retain their individual source precision and undergo one final nearest-even
 * binary capture. Signed zeros, infinities and NaNs survive; named constants become ordinary snapshots
 * at their public precision. Exact coordinates request exact presentation; finite floating coordinates
 * request floating presentation for non-zero places, while non-finite coordinates request integer presentation
 * as for num_round(). Proved zero/unchanged bounds avoid enormous powers for extreme requests,
 * including INT_MIN and INT_MAX. Separate floating exponents remain compact; exact output size may
 * still require substantial allocation. Defaults, sources and host rounding remain unchanged;
 * independently owned calls are reentrant and failure never modifies the source.
 */
number_t num_roundn(const number_t number, int places);

/**
 * @brief Round each real or Cartesian coordinate to significant decimal digits, with halves away from zero.
 * @param number Borrowed live value, unchanged and never retained. Each coordinate selects its own
 * decimal order and keeps its exact or floating storage policy, as described for num_roundn().
 * @param digits Positive significant-digit count; zero is rejected with EDOM.
 * @return Independent scoped num_destroy() owner, or invalid with EDOM for zero digits, EINVAL for an
 * invalid input, or ENOMEM/EOVERFLOW/ERANGE. Floating results retain their separate source precisions,
 * zero signs and non-finite classes. Very large counts, including UINT_MAX, return the original
 * stored value when a source bound proves unchanged rounding. Each non-zero finite floating coordinate
 * requests integer presentation when its selected decimal places are zero, and floating presentation
 * otherwise. Floating zeros and non-finite coordinates retain their incoming presentation preference.
 * No source, default or host-mode
 * mutation occurs; ordinary immutable calls are reentrant and failure leaves the source intact.
 */
number_t num_rounds(const number_t number, unsigned digits);

/** @} */

/**
 * @name Special functions
 * @{
 */
/**
 * @brief Evaluate the meromorphic gamma function for real or complex arguments and scalar classified values.
 * @param number Borrowed valid value, unchanged and never retained; complex storage is retained.
 * @return Independent floating or complex value at effective precision, released with num_destroy(),
 * or invalid with EINVAL, EDOM at non-positive integer poles, or ENOMEM/EOVERFLOW/ERANGE.
 * Positive integers agree with factorial(n-1). Scalar positive infinity returns positive infinity;
 * scalar negative infinity and NaN return NaN. Complex infinities are unsupported. Non-real results
 * have a finite resource limit below63872 working bits and may fail earlier with ERANGE.
 * Correct rounding is not guaranteed for every complex input. Sources, defaults and host rounding
 * are unchanged; temporary scopes apply and independent immutable calls are reentrant.
 */
number_t num_gamma(const number_t number);

/**
 * @brief Evaluate real log-Gamma where Gamma is positive, or its analytic non-real continuation.
 * @param number Borrowed valid real or complex value, unchanged and never retained; complex
 * storage is retained. Non-real values use the branch cut along the non-positive real axis.
 * @return Independent floating or complex value at effective precision, released with num_destroy(),
 * or invalid with EINVAL, EDOM at real poles or negative Gamma values, or ENOMEM/EOVERFLOW/ERANGE.
 * Real arguments one and two return positive zero. Complex logarithms retain continuous phase,
 * without reducing the imaginary part modulo a turn. Scalar NaN propagates; either signed scalar
 * infinity gives positive infinity. Complex infinities are unsupported. Complex accuracy and resource
 * limits follow num_gamma(). Sources, defaults and host rounding are unchanged; scopes apply and
 * independent immutable calls are reentrant.
 */
number_t num_lgamma(const number_t number);

/**
 * @brief Invert Gamma on its increasing positive real branch or its selected non-real continuation.
 * @param number Borrowed finite real target at least Gamma's positive minimum, or non-real target,
 * unchanged and never retained. A zero imaginary component retains the real branch and container.
 * @return Independent floating or complex root, released with num_destroy(), or invalid with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Real roots lie at or above the positive digamma zero;
 * target one returns two. Scalar NaN and either infinity return NaN. A real target below Gamma's
 * positive minimum fails with EDOM. Non-real targets select the continuation of the increasing
 * real branch using the principal logarithm of the target; global branch uniqueness and correct
 * rounding are not guaranteed. Non-real precision is limited to63000 bits and can exhaust resources
 * sooner. Sources, defaults and host rounding are unchanged; scopes apply and immutable calls are reentrant.
 */
number_t num_gammainv(const number_t number);

/**
 * @brief Invert Gamma on its decreasing positive real branch or selected non-real lower continuation.
 * @param number Borrowed finite real target at least Gamma's positive minimum, or non-real target,
 * unchanged and never retained. A zero imaginary component retains the real branch and container.
 * @return Independent floating or complex root, released with num_destroy(), or invalid with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Positive real roots lie at or below the positive digamma zero;
 * target one returns one and the named sqrt(pi) returns one half. Scalar NaN and either infinity
 * return NaN. A real target below Gamma's positive minimum fails with EDOM. Non-real targets use
 * the selected continuation of this lower branch; the accuracy and resource limits of num_gammainv()
 * apply. Sources, defaults and host rounding are unchanged; scopes apply and immutable calls are reentrant.
 */
number_t num_gammainv_m1(const number_t number);

/**
 * @brief Invert log Gamma on its increasing positive real branch or its selected non-real continuation.
 * @param number Borrowed finite real target at least log Gamma's positive-argument minimum, or
 * non-real target, unchanged and never retained. A real-valued complex container retains its real branch.
 * @return Independent floating or complex root at effective precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Real roots lie at or above the positive digamma
 * zero; target zero returns two. The logarithmic target is used directly, so a representable answer
 * need not be rejected because exp(target) would overflow. Scalar NaN and either infinity return NaN.
 * Selected complex branches, accuracy and resource limits follow num_gammainv(). Sources, defaults
 * and host rounding are unchanged; scopes apply and independent immutable calls are reentrant.
 */
number_t num_lgammainv(const number_t number);

/**
 * @brief Invert log Gamma on its decreasing positive real branch or selected non-real continuation.
 * @param number Borrowed finite real target at least log Gamma's positive-argument minimum, or
 * non-real target, unchanged and never retained. A real-valued complex container retains its real branch.
 * @return Independent floating or complex root at effective precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Positive real roots lie at or below the positive
 * digamma zero; target zero returns one. The logarithmic target is used directly without first
 * exponentiating it. Scalar NaN and either infinity return NaN. An unrepresentable result exponent
 * reports EOVERFLOW. Selected complex branches, accuracy and other resource limits follow
 * num_gammainv_m1(). Sources, defaults and host rounding are unchanged; scopes apply and immutable
 * independent calls are reentrant.
 */
number_t num_lgammainv_m1(const number_t number);

/**
 * @brief Invert factorial's increasing real continuation Gamma(x+1), including its non-real germ.
 * @param number Borrowed finite real target at least Gamma's positive minimum, or non-real target,
 * unchanged and never retained. A zero imaginary component retains the real branch and container.
 * @return Independent floating or complex root at effective precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. The real result is at least the positive digamma
 * zero minus one; target one returns one. This is Gamma-inverse(target)-1, with the subtraction included
 * before final rounding. Domain, selected complex branch, accuracy, non-finite inputs and resource
 * limits follow num_gammainv(). Sources, defaults and host rounding are unchanged; scopes apply and
 * immutable independent calls are reentrant.
 */
number_t num_factorialinv(const number_t number);

/**
 * @brief Evaluate lower incomplete Gamma, gamma(a,z), with its principal finite continuation.
 * @param a Borrowed finite real or complex shape, unchanged and never retained.
 * @param z Borrowed real or complex coordinate, including positive infinity at a positive real shape; unchanged.
 * @return Independent floating or complex value at the greatest effective input precision,
 * released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Non-positive
 * integral shapes are poles. Scalar negative coordinates require an integral shape; explicit
 * complex coordinates select principal powers and their signed-zero cut side. Zero coordinates give
 * zero at regular shapes. At positive real shape and coordinate positive infinity, the result is
 * Gamma(a). Correct rounding is not guaranteed for every input; finite arguments may exceed resource
 * limits. Sources, defaults and host rounding are unchanged; scopes apply and immutable calls are reentrant.
 */
number_t num_gammainc_lower(const number_t a, const number_t z);

/**
 * @brief Evaluate upper incomplete Gamma, Gamma(a,z), on the principal coordinate branch.
 * @param a Borrowed finite real or complex shape, unchanged and never retained.
 * @param z Borrowed real or complex coordinate, including positive infinity at a positive real shape; unchanged.
 * @return Independent floating or complex value at the greatest effective input precision,
 * released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Non-zero coordinates
 * admit non-positive integral shapes. At zero coordinates, regular shapes give Gamma(a) and poles fail
 * with EDOM. Scalar negative coordinates require an integral shape; explicit complex coordinates select
 * principal powers and their signed-zero cut side. At positive real shape and coordinate positive
 * infinity, the result is zero. Accuracy, resource limits, ownership and threading follow
 * num_gammainc_lower(); sources, defaults and host rounding are unchanged.
 */
number_t num_gammainc_upper(const number_t a, const number_t z);

/**
 * @brief Evaluate regularised lower incomplete Gamma, P(a,z)=gamma(a,z)/Gamma(a).
 * @param a Borrowed finite real or complex shape, unchanged and never retained.
 * @param z Borrowed real or complex coordinate, including positive infinity at a positive real shape; unchanged.
 * @return Independent floating or complex value at the greatest effective input precision,
 * released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Non-positive integral
 * shapes give one at non-zero coordinates; their joint singularity at zero fails with EDOM. Regular
 * shapes give zero at coordinate zero. At positive real shape and coordinate positive infinity, the
 * result is one. Negative-coordinate branches, accuracy, resource limits, ownership and threading
 * follow num_gammainc_lower(); sources, defaults and host rounding are unchanged.
 */
number_t num_gammainc_P(const number_t a, const number_t z);

/**
 * @brief Evaluate regularised upper incomplete Gamma, Q(a,z)=Gamma(a,z)/Gamma(a).
 * @param a Borrowed finite real or complex shape, unchanged and never retained.
 * @param z Borrowed real or complex coordinate, including positive infinity at a positive real shape; unchanged.
 * @return Independent floating or complex value at the greatest effective input precision,
 * released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Non-positive integral
 * shapes give zero at non-zero coordinates; their joint singularity at zero fails with EDOM. Regular
 * shapes give one at coordinate zero. At positive real shape and coordinate positive infinity, the
 * result is zero. Negative-coordinate branches, accuracy, resource limits, ownership and threading
 * follow num_gammainc_lower(); sources, defaults and host rounding are unchanged.
 */
number_t num_gammainc_Q(const number_t a, const number_t z);

/**
 * @brief Evaluate Euler's beta function Gamma(a)*Gamma(b)/Gamma(a+b).
 * @param a Borrowed valid real or complex first argument, unchanged and never retained.
 * @param b Borrowed valid second argument, with the same ownership and lifetime rules.
 * @return Independent value released with num_destroy(), or invalid with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE/ENOTSUP. Exact integer partners through4096 can retain exact
 * fractions and cancel removable Gamma poles. A denominator pole gives zero when both numerator
 * factors are regular. Larger cancelled-pole cases may fail with EOVERFLOW. Inexact results use the
 * greater effective input precision; complex results preserve their two components. General complex
 * precision is limited to63680 bits and individual inputs may exhaust resources sooner. Correct rounding
 * is not guaranteed for every input. Sources, defaults and host rounding are unchanged; temporary scopes
 * apply and independent immutable calls are reentrant.
 */
number_t num_beta(const number_t a, const number_t b);

/**
 * @brief Evaluate real log-Beta or its analytic complex log-Gamma composition.
 * @param a Borrowed finite real or complex first argument, unchanged and never retained.
 * @param b Borrowed finite second argument, with the same ownership and lifetime rules.
 * @return Independent floating or complex value at the greater effective input precision,
 * released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Real arguments
 * must both be positive; one and one give positive zero. Genuinely non-real arguments select
 * Lgamma(a)+Lgamma(b)-Lgamma(a+b), which need not equal the principal logarithm of Beta.
 * Signed imaginary zero selects the negative real-axis cut bank. General complex precision is limited
 * to63680 bits; inputs may exhaust resources sooner. Correct rounding is not guaranteed for every
 * input. Sources, defaults and host rounding are unchanged; scopes apply and immutable calls are reentrant.
 */
number_t num_logbeta(const number_t a, const number_t b);

/**
 * @brief Evaluate the beta density x^(a-1)*(1-x)^(b-1)/B(a,b).
 * @param x Borrowed valid finite real or complex coordinate, unchanged and never retained.
 * @param a Borrowed finite first shape, unchanged and never retained. With two real shapes, both
 * must be positive; real-valued complex containers are accepted.
 * @param b Borrowed finite second shape, with the same ownership and domain rules as a.
 * @return Independent floating or complex owner at the greatest effective argument precision, released
 * with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE/ENOTSUP. Real coordinates
 * outside the open interval (0,1), including both endpoints, return positive floating zero. Invalid
 * shapes fail with EDOM. Genuinely non-real shapes select principal complex powers and analytic
 * log-Beta normalisation, including real coordinates outside the real density's support. An endpoint
 * unit shape removes its singular factor and returns the other shape; a positive real endpoint-power
 * exponent proves a zero density. Other endpoint singularities fail with EDOM. Original complements
 * and shape differences are formed before finite capture, preserving tiny distances from one.
 * Real work encloses the combined expression; complex work uses guarded rounded agreement, not a
 * universal rounding certificate. Exact/named sources regenerate. General complex-shape result
 * budgets are limited to 63,552 bits, with guarded work below 63,680; other complex work remains
 * bounded below 63,936 bits. Further retries can exhaust resources sooner. Complex storage is retained;
 * inputs, defaults and host modes remain unchanged. New owners honour temporary scopes and immutable
 * arguments with independently owned results permit concurrent calls.
 */
number_t num_beta_pdf(const number_t x, const number_t a, const number_t b);

/**
 * @brief Evaluate (a-1)*log(x)+(b-1)*log(1-x)-log(B(a,b)) before final rounding.
 * @param x Borrowed finite coordinate, unchanged and never retained. With positive real shapes,
 * real coordinates must lie in (0,1); genuinely non-real shapes select principal continuation.
 * @param a Borrowed finite first shape, unchanged and never retained. With two real shapes, both
 * must be positive. Real-valued complex containers are accepted.
 * @param b Borrowed finite second shape, with the same ownership and domain rules as a.
 * @return Independent floating or complex owner at the greatest effective argument precision, released
 * with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE/ENOTSUP. Uniform densities
 * give positive zero. The analytic complex log density is the sum of principal logarithmic terms,
 * without reducing the combined imaginary part to the principal logarithm of the density. Unit-shape
 * endpoint identities return the principal logarithm of the other shape; other endpoints fail with
 * EDOM, including zero density limits whose logarithm is not finite. Real work
 * retains original endpoint distances and an absolute cancellation radius; complex work uses guarded
 * rounded agreement. Work limits, real-axis storage, scope, lifetime and concurrency rules match
 * num_beta_pdf(). No argument, precision default or host rounding mode is changed.
 */
number_t num_logbeta_pdf(const number_t x, const number_t a, const number_t b);

/**
 * @brief Evaluate digamma, the logarithmic derivative Gamma'(z)/Gamma(z).
 * @param number Borrowed valid real or Cartesian value, unchanged and never retained; a zero imaginary
 * component is accepted and its real-valued container retained.
 * @return Independent floating or complex value at effective precision, released with num_destroy(),
 * or invalid with EINVAL, EDOM at non-positive integer poles, or ENOMEM/EOVERFLOW/ERANGE.
 * Distances from poles and small imaginary components remain significant; they are not rounded
 * to a nearby real pole before evaluation. Numerical precision is limited to63648 bits, with finite
 * coordinate and resource restrictions that may reject inputs sooner. Correct rounding is not
 * guaranteed for every complex input. Scalar positive infinity returns positive infinity; scalar
 * negative infinity and NaN return NaN. Complex infinities are unsupported. Sources, defaults and
 * host rounding are unchanged; scopes apply and independent immutable calls are reentrant.
 */
number_t num_digamma(const number_t number);

/**
 * @brief Evaluate trigamma, the first derivative of digamma.
 * @param number Borrowed valid real or Cartesian value, unchanged and never retained; a real-valued
 * Cartesian container is retained.
 * @return Independent floating or complex owner released with num_destroy(), or invalid with EINVAL,
 * EDOM for non-positive integer poles, or ENOMEM/EOVERFLOW/ERANGE. Real differentiated expansions enclose
 * the result at effective precision. Cartesian work shares num_digamma()'s trial coordinate and guarded
 * precision limits, retaining original offsets. Bounded work uses absolute rounding radii; other work
 * requires two widened rounded results to agree and remains experimental. Sources regenerate on refinement;
 * no identity is inferred from rounded digits, defaults are unchanged and immutable calls are reentrant.
 * Scalar positive infinity returns positive floating zero; scalar negative infinity and NaN return
 * an owned NaN. These conventions do not extend to complex non-finite arguments.
 */
number_t num_trigamma(const number_t number);

/**
 * @brief Evaluate tetragamma, the second derivative of digamma.
 * @param number Borrowed valid real or Cartesian value, unchanged and never retained; a real-valued
 * Cartesian container is retained.
 * @return Independent floating or complex owner released with num_destroy(), or invalid with EINVAL,
 * EDOM for non-positive integer poles, or ENOMEM/EOVERFLOW/ERANGE. Real error bounds retain cancellation
 * across reflection; half-integer cotangent terms vanish exactly. Cartesian work shares num_digamma()'s
 * trial coordinate and guarded precision limits, retaining original pole distances. Bounded work uses
 * absolute rounding radii; other work requires independently widened agreement and remains experimental.
 * Sources regenerate on every retry, defaults remain unchanged and immutable calls are reentrant.
 * Scalar positive infinity returns negative floating zero; scalar negative infinity and NaN return
 * an owned NaN. Complex non-finite arguments remain unsupported.
 */
number_t num_tetragamma(const number_t number);

/**
 * @brief Evaluate an integral-order derivative of digamma.
 * @param order Non-negative derivative order; zero, one and two select digamma, trigamma and tetragamma.
 * @param number Borrowed valid real or Cartesian value, unchanged and never retained; a real-valued
 * Cartesian container is retained. Genuinely non-real arguments also admit higher integral orders.
 * @return Independent floating or complex value at effective precision, released with num_destroy(),
 * or invalid with EINVAL, EDOM at non-positive integer poles, or ENOMEM/EOVERFLOW/ERANGE.
 * Original distances from poles and small imaginary components are retained. Complex coordinate,
 * accuracy and precision limits follow num_digamma(); exhausted resources report ERANGE. Scalar
 * NaN and negative infinity return NaN. At scalar positive infinity, order zero returns positive
 * infinity; positive orders return signed zero, positive for odd orders and negative for even
 * orders, including UINT_MAX. Sources, defaults and host rounding are unchanged; scopes apply and
 * independent immutable calls are reentrant.
 */
number_t num_polygamma(unsigned int order, const number_t number);

/**
 * @brief Evaluate principal q-digamma, the logarithmic derivative of q-Gamma.
 * @param q Borrowed positive real or non-zero Cartesian base away from the unit circle, unchanged
 * and never retained; real one selects the implemented ordinary real/Cartesian digamma domain.
 * @param z Borrowed real or Cartesian argument away from the selected branch's poles, unchanged
 * and never retained. Real non-positive integral arguments are poles for positive real bases.
 * @return Independent floating or complex value at the widest effective input precision,
 * released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Bases greater
 * than one use reciprocal-base continuation; base one gives ordinary digamma. Real argument
 * magnitudes above1024 and exhausted numerical resources fail explicitly. Complex branches and
 * base-one restrictions follow num_digamma(). Correct rounding is not guaranteed for every input.
 * Sources, defaults and host rounding are unchanged; scopes apply and immutable calls are reentrant.
 */
number_t num_qdigamma(const number_t q, const number_t z);

/**
 * @brief Invert digamma on its positive real branch or selected non-real analytic continuation.
 * @param number Borrowed valid finite real or complex target, unchanged and never retained. A zero
 * imaginary component retains its real branch and complex container.
 * @return Independent floating or complex root at effective precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Every finite real target has one positive
 * root. A real-valued complex input retains that branch and its complex container. Non-real targets
 * select the continuation of this positive real branch; global branch uniqueness and correct rounding
 * are not guaranteed. Non-real precision is limited to63000 bits and resource exhaustion can occur
 * sooner. Scalar NaN and either infinity return NaN. Sources, defaults and host rounding are unchanged;
 * scopes apply and independent immutable calls are reentrant.
 */
number_t num_digammainv(const number_t number);

/**
 * @brief Invert trigamma on its positive real branch or selected non-real analytic continuation.
 * @param number Borrowed strictly positive finite real target or non-real target, unchanged and
 * never retained. A zero imaginary component retains its real branch and container.
 * @return Independent floating or complex owner at effective precision, real roots strictly positive, released
 * with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Zero and negative targets
 * are outside the real branch. Native differentiated Gamma coefficients and a monotone residual bound
 * establish final rounding; exact and named targets regenerate on retries. New owners honour the
 * calling thread's scope, defaults remain unchanged and independent immutable calls are reentrant.
 * Scalar NaN and either infinity return an owned NaN; finite-domain errors still report EDOM.
 * Non-real work shares num_digammainv()'s original-target capture, bounded continuation, independent
 * higher guards, precision limits and experimental agreement policy, using forward order one and
 * slope order two. These checks do not establish global branch uniqueness.
 */
number_t num_trigammainv(const number_t number);

/**
 * @brief Invert tetragamma on its positive real branch or selected non-real analytic continuation.
 * @param number Borrowed strictly negative finite real target or non-real target, unchanged and
 * never retained. A zero imaginary component retains its real branch and container.
 * @return Independent floating or complex owner at effective precision, real roots strictly positive, released
 * with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Zero and positive targets
 * lie outside this branch. Every finite negative real target has one positive root.
 * Exact and named targets regenerate during retries, defaults remain unchanged and separate immutable
 * calls are reentrant. New owners honour the calling thread's temporary scope. Scalar NaN and either
 * infinity return an owned NaN; finite-domain errors still report EDOM.
 * Non-real targets share num_digammainv()'s continuation limits. Exhausted paths report ERANGE,
 * including near-axis targets 1+/-1e-30i. Correct rounding is not guaranteed for every input.
 */
number_t num_tetragammainv(const number_t number);

/**
 * @brief Evaluate the entire Gaussian error function at the source's effective precision.
 * @param number Borrowed valid real or complex source, unchanged and never retained.
 * @return Independent floating or complex value at effective precision, released with num_destroy(),
 * or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Real signed zero is retained. Real infinities return
 * signed one; NaN propagates, with two NaN components for a complex real-axis source. Genuinely
 * non-real inputs require both coordinate magnitudes below256. Finite inputs may exceed resource
 * limits; correct rounding is not guaranteed for every complex input. Sources, defaults and host
 * rounding are unchanged; scopes apply and independent immutable calls are reentrant.
 */
number_t num_erf(const number_t number);

/**
 * @brief Evaluate the entire complementary error function without discarding small real tails.
 * @param number Borrowed valid real or complex source, unchanged and never retained.
 * @return Independent floating or complex value at effective precision, released with num_destroy(),
 * or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Zero returns one, positive infinity gives positive
 * zero, and negative infinity gives two. Small positive real tails are retained without subtracting a
 * previously rounded erf value from one. Complex domains, accuracy, resource limits and NaN conventions
 * follow num_erf(). Sources, defaults and host rounding are unchanged; scopes apply and immutable
 * independent calls are reentrant.
 */
number_t num_erfc(const number_t number);

/**
 * @brief Evaluate the principal inverse Gaussian error function.
 * @param number Borrowed valid real or complex source, unchanged and never retained.
 * @return Independent floating or complex owner at the source's effective precision, released with
 * num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Real arguments in(-1,1) give a
 * real result; arguments beyond that interval use principal complex continuation. Endpoints-1 and1
 * return negative and positive infinity respectively; NaN propagates. Cartesian real-axis endpoints
 * retain the imaginary zero's sign. Real signed zero is retained.
 * Original exact and named sources are recaptured on wider retries. Bounded forward residuals and
 * derivative or Rouche neighbourhoods precede common endpoint rounding; finite work is limited to
 * 65,500 bits and the complex forward family's documented resources. Defaults and host mode are
 * unchanged. Results honour the calling thread's temporary scope; immutable independent calls are reentrant.
 */
number_t num_erfinv(const number_t number);

/**
 * @brief Evaluate the principal inverse complementary Gaussian error function.
 * @param number Borrowed valid real or complex source, unchanged and never retained.
 * @return Independent floating or complex owner at effective precision, released with num_destroy(),
 * or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Real arguments in(0,2) give real results; values
 * beyond that interval use principal complex continuation. Zero and two return positive and negative
 * infinity respectively; NaN propagates. Cartesian endpoint imaginary zeros reverse sign with the
 * negative derivative. One returns positive floating zero. Small complementary
 * probabilities are retained directly, including exact fractions. Precision, accuracy, resource limits,
 * temporary scopes and threading follow num_erfinv(); defaults and the host rounding mode remain unchanged.
 */
number_t num_erfcinv(const number_t number);

/**
 * @brief Evaluate the entire standard Gaussian cumulative function erfc(-z/sqrt(2))/2.
 * @param source Borrowed valid real or complex source, unchanged and never retained.
 * @return Independent floating or complex owner at the source's effective precision, released with
 * num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Exact sources retain their original
 * values and named constants retain their mathematical identities.
 * Small negative real tails are retained directly, and real-axis imaginary zero signs are preserved.
 * Positive and negative real infinity return one and positive zero respectively. Real-axis NaN
 * propagates, with two NaN components for a Cartesian source; these limits retain effective precision.
 * General complex work uses the forward error family's bounded coordinate region; work and capture
 * budgets are limited to 65,536 bits. These experimental resource limits can reject finite arguments.
 * Defaults and the host rounding mode remain unchanged. Results honour the calling thread's temporary
 * scope; immutable sources with independently owned results permit concurrent calls.
 */
number_t num_normal_cdf(const number_t source);

/**
 * @brief Evaluate the standard Gaussian density exp(-z*z/2)/sqrt(2*pi).
 * @param number Borrowed valid real or complex source, unchanged and never retained.
 * @return Independent floating or complex owner at effective precision, released with num_destroy(),
 * or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Correct rounding is not guaranteed for every complex
 * input. Zero returns a precision-growing named normalisation value. Defaults remain unchanged; new owners honour the calling thread's
 * temporary scope and independent immutable calls are reentrant.
 * Either real infinity returns positive floating zero; Cartesian imaginary zeros follow the negative
 * real derivative at positive infinity and the positive derivative at negative infinity. Real-axis
 * NaN propagates, with two NaN components for a Cartesian source, at the original effective precision.
 */
number_t num_normal_pdf(const number_t number);

/**
 * @brief Evaluate the analytic standard Gaussian log density -z*z/2-log(2*pi)/2.
 * @param number Borrowed valid real or complex source, unchanged and never retained.
 * @return Independent floating or complex owner at effective precision, released with num_destroy(),
 * or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. This directly evaluates the log density, including
 * when the density would underflow. Zero returns a named maximum that regenerates at larger precision.
 * Correct rounding is not guaranteed for every complex input. Defaults remain
 * unchanged; ordinary scopes reclaim new owners and independent immutable calls are reentrant.
 * Either real infinity returns negative infinity. Cartesian imaginary zeros follow the derivative
 * -z; real-axis NaN gives NaN, with two NaN components for a Cartesian source. Limits retain effective precision.
 */
number_t num_normal_logpdf(const number_t number);

/**
 * @brief Invert the standard Gaussian density on its non-negative real branch.
 * @param target Borrowed valid target, unchanged and never retained. The real branch has
 * 0 < target <= 1/sqrt(2*pi). A genuinely complex target uses the principal complex continuation.
 * @return Independent floating or complex owner at effective precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Scalar zero returns NaN, and other scalar
 * targets outside the real branch report EDOM. An explicitly Cartesian zero has an infinite limit;
 * Cartesian endpoint imaginary zeros reverse sign with the decreasing real inverse. Real-axis NaN
 * propagates, with two NaN Cartesian components. These limits retain effective precision.
 * The named maximum and its correctly rounded representation at the input precision give zero.
 * Complex roots use principal logarithm and square-root branches, retaining signed-zero cut sides. Sources/defaults remain unchanged, new owners honour temporary scopes,
 * and independent immutable calls are reentrant.
 */
number_t num_normal_pdfinv(number_t target);

/**
 * @brief Invert the analytic standard Gaussian log density on its non-negative real branch.
 * @param target Borrowed valid target, unchanged and never retained. The real branch has
 * target <= -log(2*pi)/2. Scalar targets above the maximum report EDOM; genuinely complex targets
 * use the principal complex square-root continuation.
 * @return Independent floating or complex owner at effective precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. The named maximum and its correctly rounded
 * ordinary representation at the input precision both give zero. Complex roots retain signed-zero
 * branch sides. Correct rounding is not guaranteed for every complex input. Original values are retained; defaults remain unchanged, scopes reclaim new owners and immutable calls are reentrant.
 * Negative real infinity returns positive infinity; Cartesian endpoint imaginary zeros reverse sign.
 * Real-axis NaN propagates, with two NaN Cartesian components, at the original effective precision.
 */
number_t num_normal_logpdfinv(number_t target);

/**
 * @brief Evaluate the real principal-value exponential integral or its principal complex continuation.
 * @param source Borrowed valid real or complex value, unchanged and never retained.
 * @return Independent floating or complex owner at effective precision, released with num_destroy(),
 * or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Real axes select the real principal value; a Cartesian
 * imaginary zero follows the sign of the real-axis derivative. Non-real inputs use the principal
 * logarithm in Euler's constant+Log(z)+sum(z^k/(k*k!)). Either real zero returns negative infinity;
 * positive infinity returns itself and negative infinity returns negative zero. Real-axis NaN
 * propagates, with two NaN components for a Cartesian source. Results are rounded at effective precision.
 * The general domain admits real |x|<4096 and Cartesian |Re(z)|,|Im(z)|<512; selected larger real
 * arguments below2^20 are also supported. Numerical precision is limited to65536 bits. Resource bounds may reject
 * finite arguments. Defaults and host mode remain unchanged; numerical scopes apply to new owners,
 * and immutable sources with independently owned results permit concurrent calls.
 */
number_t num_Ei(const number_t source);

/**
 * @brief Evaluate the positive real inverse Ei branch and bounded non-real continuations of that germ.
 * @param source Borrowed finite real or Cartesian target, unchanged and never retained.
 * @return Independent positive real or selected complex root at effective precision, released with
 * num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Real targets select the unique
 * positive root. Real-axis complex inputs retain their container, a positive imaginary zero and
 * the widest stored component precision. Non-real targets continue this germ in a bounded
 * right-half-plane region; other branches are unsupported. Roots must remain below2^20 and within
 * num_Ei()'s finite precision and coordinate limits. Finite targets may exceed supported resources.
 * Correct rounding is not guaranteed for every complex input. Sources, defaults and host rounding
 * are unchanged; scopes apply and independent immutable calls are reentrant.
 */
number_t num_invEi(number_t source);

/**
 * @brief Evaluate E1 with real principal values and principal non-real logarithmic continuation.
 * @param source Borrowed valid real or complex source, unchanged and never retained.
 * @return Independent floating or complex owner at effective precision, released with num_destroy(),
 * or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Positive real values equal the integral of exp(-t)/t
 * from the argument to infinity; negative real axes retain the real principal value -Ei(-x), with
 * derivative-signed Cartesian imaginary zeros. Non-real inputs use -Euler-Log(z)-sum((-z)^k/(k*k!)).
 * Results are rounded at effective precision while retaining the original input value.
 * Either real zero returns positive infinity; positive infinity returns positive zero and negative
 * infinity returns negative infinity. Real-axis NaN propagates, with two NaN Cartesian components.
 * Argument/work limits and ownership,
 * scope, default-precision and threading behaviour follow num_Ei(); host rounding mode is unchanged.
 */
number_t num_E1(const number_t source);

/**
 * @brief Evaluate the positive real inverse E1 branch and bounded non-real continuations of that germ.
 * @param source Borrowed positive finite real target, or an admitted Cartesian target with positive real part.
 * The source is unchanged and never retained.
 * @return Independent positive real or selected complex root at effective precision, released with
 * num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Non-positive target real parts
 * fail with EDOM; zero's infinite limiting root is unsupported. Non-real targets continue the positive
 * real inverse in a bounded region. Only this branch is selected, and finite inputs may exceed
 * supported resources. Precision, accuracy, complex zero signs, ownership and threading follow
 * num_invEi(); sources, defaults and host rounding are unchanged.
 */
number_t num_invE1(number_t source);

/**
 * @brief Evaluate the logarithmic integral Li(source)=Ei(Log(source)).
 * @param source Borrowed scalar or Cartesian value, unchanged and never retained.
 * @return Independent floating or complex owner at effective precision, released with num_destroy(),
 * or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Positive real arguments retain the real principal
 * value; negative scalars and non-real inputs use the principal logarithm and Ei continuation.
 * Real zero returns the negative-zero limiting value; one returns negative infinity. These limits also
 * admit Cartesian real axes, retaining derivative-signed imaginary zeros. Positive infinity returns
 * itself; NaN propagates, with two NaN components for a Cartesian source. Negative infinity remains unsupported.
 * Cartesian positive real axes retain principal real values with derivative-signed imaginary zeros.
 * Results retain the original input value and follow Ei's finite domain and precision limits,
 * including its65536-bit ceiling. These resource limits can reject finite inputs. Defaults and host rounding mode remain
 * unchanged; results honour the calling thread's ordinary scopes. Immutable sources with independent
 * result owners permit reentrant calls; precision-growing constants preserve existing generations.
 */
number_t num_Li(const number_t source);

/**
 * @brief Evaluate the real inverse Li branch above one and bounded principal continuations of that germ.
 * @param source Borrowed finite real or admitted Cartesian target, unchanged and never retained.
 * @return Independent real root above one, or a selected complex continuation, at effective precision,
 * released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. A root
 * mathematically above one may round to one for a sufficiently negative real target. Non-real targets
 * continue the real branch using Li-inverse(target)=exp(Ei-inverse(target)). Other branches are
 * unsupported. Complex zero signs, precision, accuracy, resources, ownership and threading follow
 * num_invEi(); sources, defaults and host rounding are unchanged.
 */
number_t num_invLi(number_t source);

/**
 * @brief Evaluate the Riemann zeta function.
 * @param source Borrowed finite exponent or scalar classified value, unchanged and never retained.
 * @return Independent real or complex owner released with num_destroy(), or invalid with EDOM at
 * the pole and ERANGE on exhausted finite work/precision bounds. Source precision selects the result;
 * exact sources use the current default. Shared immutable coefficient generations are thread-safe.
 * Scalar positive infinity returns an owned floating one; negative infinity and NaN return an owned
 * NaN. These limits retain physical source precision without the finite16384-bit result cap. Non-finite
 * Cartesian continuations remain unsupported. Rounded agreement is experimental, not universal correct rounding.
 */
number_t num_zeta(const number_t source);

/**
 * @brief Evaluate the analytic first derivative of the Riemann zeta function.
 * @param source Borrowed finite exponent or scalar classified value, unchanged and never retained.
 * @return Independent owner released with num_destroy(), or invalid with the same pole, resource,
 * precision and ownership rules as num_zeta(). Scalar positive infinity returns an owned positive
 * floating zero, matching Number; scalar negative infinity and NaN return an owned NaN. Classified
 * limits retain physical source precision without the finite work cap. Independent immutable calls are reentrant.
 */
number_t num_zetap(const number_t source);

/**
 * @brief Evaluate the Riemann zeta function and its analytic first derivative together.
 * @param source Borrowed finite real/Cartesian exponent or scalar classified value, unchanged and never retained.
 * @param[out] derivative Optional fresh destination receiving an independently owning slope; previous
 * contents are not released. Must not point to the caller's input handle. NULL requests only the value.
 * @return Independent zeta owner, or invalid with EINVAL for invalid input, EDOM at the pole and
 * ENOMEM/EOVERFLOW/ERANGE for failed finite work. Both fresh results are invalid on failure. Destroy
 * each with num_destroy() or use NUM_SCOPE(). Both results use the input's effective precision;
 * exact sources use the current default. Cartesian storage survives real-valued results. Original
 * pole distances and named mathematical identities are preserved.
 * Scalar classified inputs share num_zeta() and num_zetap() limits, producing independent owners
 * at source precision. Finite precision is currently bounded by 8192 bits. Correct rounding is not
 * guaranteed for every input. Independent calls
 * are reentrant and neither defaults nor the host rounding mode change.
 */
number_t num_zeta_pair(const number_t source, number_t *derivative);

/**
 * @brief Invert real zeta above one, selecting height index +1 for finite real targets at or below one.
 * @param target Borrowed finite real or complex target, unchanged and never retained.
 * @return Independent owner released with num_destroy(), or invalid with EDOM/ERANGE/allocation errors
 * for unsupported or unresolved work. The real indexed fallback follows num_zetainvn(). Complex
 * targets continue the real inverse germ along a straight target path, rather than choosing a height ordinal.
 * Real inversion retains the original target at guard precision. Default precision and host modes are unchanged;
 * shared coefficients are thread-safe and ordinary automatic temporary scopes apply.
 */
number_t num_zetainv(const number_t target);

/**
 * @brief Select a non-real Riemann-zeta preimage by height at the supplied target.
 * @param target Borrowed finite target, unchanged and never retained.
 * @param n Borrowed non-zero real integer ordinal: positive above the axis, negative below it.
 * @return Independent complex owner with positive real part, released with num_destroy(), or invalid
 * with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE when input, ordinal, boundary ordering or refinement fails.
 * Counted solutions exclude real and non-positive-real-part preimages. Ordinals and imaginary heights
 * are bounded by 512 and the right search boundary by 64. Target precision selects the result; the index
 * does not raise it. Ordering and correct rounding are not guaranteed for every target; an unresolved
 * ordering, boundary or accuracy decision fails with ERANGE. Source values, precision defaults and host
 * rounding modes are unchanged. Ordinary temporary scopes apply; independent immutable calls are reentrant.
 */
number_t num_zetainvn(const number_t target, const number_t n);

/**
 * @brief Recover the unique real exponent above one having the supplied negative Riemann-zeta derivative.
 * @param target Borrowed strictly negative real target or finite non-real continuation target, unchanged
 * and never retained. Real-valued Cartesian storage is permitted; scalar zero is outside the real branch.
 * @return Independent num_destroy() root owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * The stored target precision selects the result; exact targets use the current default. Correct rounding
 * is not guaranteed for every input.
 * The initial finite exponent limit is4096 and final precision8192 bits. Cartesian containers retain both
 * final coordinate budgets. Defaults and host rounding stay unchanged; immutable calls are reentrant.
 */
number_t num_zetapinv(const number_t target);

/**
 * @brief Evaluate Hurwitz zeta on its principal shift branch.
 * @param exponent Borrowed finite real or Cartesian exponent, unchanged and never retained; one is the pole.
 * @param shift Borrowed finite real or complex shift, away from non-positive integer poles; unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. The wider
 * stored operand precision selects the result; two exact operands use the default. Real shifts are currently
 * bounded above by 2^128, general exponent coordinates by64 and1024 respectively, and final precision by8192 bits.
 * Positive real exponents extend through4096. Complex shift coordinates are bounded by4096 in magnitude.
 * Exponent one returns positive infinity. Cartesian containers survive real-valued results. Original
 * exact and named inputs regenerate on every refinement. Analytic tails precede experimental wider agreement;
 * this is not universal rounding certification. Defaults and host mode remain unchanged; calls are reentrant.
 */
number_t num_zetah(const number_t exponent, const number_t shift);

/**
 * @brief Evaluate the analytic Hurwitz-zeta derivative with respect to its exponent.
 * @param exponent Borrowed finite real or Cartesian exponent, unchanged and never retained; one is the double pole.
 * @param shift Borrowed finite real or complex shift away from its non-positive integer poles, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with the same domain, resource, precision and ownership
 * rules as num_zetah(). Exponent one returns negative infinity. Shared coefficient generations are
 * synchronised; immutable calls are reentrant.
 * This preserves the existing Number spelling zatahp. Neither defaults nor the host rounding mode changes.
 */
number_t num_zatahp(const number_t exponent, const number_t shift);

/**
 * @brief Invert the exponent argument of Hurwitz zeta, including continuation of its real branch above one.
 * @param target Borrowed positive real or finite complex target; real targets at shift one must exceed one.
 * Never retained or changed.
 * @param shift Borrowed real shift at least one, or a finite complex continuation parameter; unchanged and never retained.
 * @return Independent num_destroy() root owner, or invalid with the precision, ownership and failure
 * rules of num_invzetah_a(). The initial native finite root range ends at4096. Original near-one
 * differences are formed before capture, and sufficiently large targets have a proved rounded-one
 * endpoint. Complex targets continue the selected real germ along a straight target path; unresolved
 * branch points or resource limits fail. Other roots retain experimental independently wider agreement.
 * Cartesian storage survives
 * real-valued answers. Neither host rounding nor defaults changes; immutable calls are reentrant.
 */
number_t num_invzetah_s(const number_t target, const number_t shift);

/**
 * @brief Invert the shift argument of Hurwitz zeta, including the continuation of its positive real branch.
 * @param target Borrowed positive real target or finite complex continuation target, unchanged and never retained.
 * @param exponent Borrowed real exponent greater than one, or a finite complex continuation parameter; unchanged.
 * @return Independent root at the greater stored operand precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Two exact operands use the current default.
 * Real-valued complex inputs retain their container. Complex targets continue the positive real
 * branch along a straight target path; unresolved branch points or resource limits fail explicitly.
 * Exponents are bounded by4095, shifts by2^128 and final precision by8192 bits. Correct rounding is
 * not guaranteed for every input. Sources, defaults and host rounding are unchanged; scopes apply
 * and independent immutable calls are reentrant.
 */
number_t num_invzetah_a(const number_t target, const number_t exponent);

/**
 * @brief Evaluate the Lerch transcendent Phi(z,s,a).
 * @param z Borrowed finite scalar or Cartesian series argument, unchanged and never retained.
 * @param s Borrowed finite scalar or Cartesian order, unchanged and never retained.
 * @param a Borrowed finite scalar or Cartesian shift, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Non-positive integer orders through minus64 use rational generating functions, retaining exact
 * arithmetic for exact inputs and rounding ordinary stored inputs only at the final quotient. Named
 * operands regenerate during guarded refinement. Other admitted inputs require |z|<.99 and |s|,|a|<=128;
 * non-positive real shifts are excluded and at most 65536 terms are used. Zero argument, zero order and
 * unit argument use their power, geometric and Hurwitz identities with those constituent precision rules.
 * General disk results use the greatest stored input precision, or the default when all inputs are exact,
 * through 8192 bits; original shifts near negative integer poles retain their distance before capture.
 * Real-valued Cartesian containers survive. Analytic truncation bounds accompany conservative arithmetic
 * allowances and independent wider agreement, an experimental rather than universal rounding certificate.
 * Selected accuracy and owning-timing evidence is recorded separately. Independent immutable
 * calls are reentrant; host rounding, numerical defaults and all original values remain unchanged.
 */
number_t num_lerch_phi(const number_t z, const number_t s, const number_t a);

/**
 * @brief Return the principal order-one polylogarithm Li1(z)=-log(1-z).
 * @param number Borrowed valid real or complex value, unchanged and never retained.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Small inputs and exact distances to the branch point at one remain significant.
 * A real value above one follows -log(1-z); explicit complex signed zeros select the corresponding
 * limiting branch. The pole at one is rejected. Results use
 * effective precision, named sources regenerate and independent immutable calls are reentrant. Guarded
 * refinement is experimental accuracy evidence, not a universal correct-rounding certificate.
 */
number_t num_polylog1(const number_t number);

/**
 * @brief Return the principal inverse of Li1, evaluated as -expm1(-z).
 * @param number Borrowed valid real value or complex value with -pi<Im(z)<pi, unchanged and never retained.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Every finite real input is admitted; complex strip boundaries and values outside the strip are rejected.
 * Expm1 preserves near-zero components without subtracting two rounded values near one. Results use
 * effective precision and named sources regenerate. Finite exponent limits still apply. Immutable calls
 * are reentrant; guarded refinement does not provide a universal correct-rounding certificate.
 */
number_t num_polylog1inv(const number_t number);

/**
 * @brief Evaluate the principal dilogarithm Li2(source).
 * @param source Borrowed finite scalar or Cartesian value, unchanged and never retained.
 * @return Independent num_destroy() floating/complex owner at effective source precision, or an invalid
 * owner with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Scalar real arguments through one retain real
 * output, including signed zero; larger scalars use the principal negative imaginary coordinate
 * -pi*log(source). Explicit Cartesian real axes retain both coordinates: above one, a positive
 * imaginary zero selects the upper bank and a negative zero the lower bank. Elsewhere that zero sign
 * survives. Exact fractions and named coordinates regenerate before refinement; original tiny
 * distances from one are formed before floating capture. Non-real continuation retains original
 * coordinates and includes logarithmic reconstruction magnitudes in its separate nearest-even
 * component rounding; unresolved cancellation or work beyond the bounded 65536-bit region fails with
 * ERANGE. Non-finite values remain unsupported. Defaults and host rounding stay unchanged; ordinary
 * numerical temporary scopes apply and independent immutable sources permit reentrant calls.
 */
number_t num_dilog(const number_t source);

/**
 * @brief Evaluate the principal real inverse dilogarithm or continue its selected complex branch.
 * @param source Borrowed finite target, unchanged and never retained. Real targets must lie strictly
 * at or below pi*pi/6 and return roots at or below one. Non-real targets continue the real germ along
 * a straight target path. Exact fractions and named coordinates regenerate
 * during guarded refinement. Real-axis Cartesian targets retain storage and their imaginary zero sign.
 * @return Independent owning result at the source's effective precision, released with num_destroy(),
 * or an invalid handle with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE for invalid arguments, unsupported
 * domains, allocation, exponent or bounded-work failures. Zero retains its sign. Original dyadics
 * resolve tiny one-sided midpoint corrections without replacing the source by a rounded work capture.
 * Real and local complex roots use explicit residual bounds. Wider continuations require agreement
 * between independently guarded results, without a universal correct-rounding guarantee.
 * Source/default precision and host rounding mode remain unchanged. Independent immutable inputs
 * permit reentrant calls. Unresolved stationary points and resource limits report ERANGE; non-finite
 * targets remain unsupported. Complex continuation requires additional precision headroom below8192 bits.
 */
number_t num_diloginv(const number_t source);

/**
 * @brief Return the principal non-negative integer-order polylogarithm Li_order(source).
 * @param order Borrowed exactly integral real selector within the non-negative C-int range.
 * Its own stored precision does not promote source. Neither operand is consumed or changed.
 * @param source Borrowed live real or Cartesian argument, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL for invalid handles, EDOM for
 * an unsupported order or finite-only pole, and ENOMEM/EOVERFLOW/ERANGE for construction/resource
 * failure. Order zero retains exact arithmetic; orders one and two reuse their existing controllers.
 * Orders three through4096 currently admit result precisions through8192 bits with guarded work
 * below15936 bits. Zero and ordinary real floating inputs below unit magnitude can also admit
 * larger C-int orders when a leading-term remainder proves the final rounding. The principal cut
 * is[1,+infinity); an implicit real argument chooses its lower
 * bank, while explicit Cartesian signed zero retains its bank. Ordinary source precision, named
 * identity regeneration, automatic scopes and immutable ownership follow the other mathematical
 * functions. Defaults and host mode remain unchanged; independent immutable calls are reentrant.
 */
number_t num_polylog(const number_t order, const number_t source);

/**
 * @brief Return the principal integer-order Legendre chi, (Li_order(z)-Li_order(-z))/2.
 * @param order Borrowed exactly integral real selector within the non-negative C-int range;
 * its precision does not promote source. Neither input is consumed or modified.
 * @param source Borrowed live real or Cartesian argument, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Order zero retains the exact z/(1-z*z) identity. The small disk uses a direct odd-power series;
 * principal continuation preserves the original two cut banks and tiny offsets from either endpoint.
 * Orders one and two share established enclosed controllers; higher orders currently admit orders
 * through 4096 and result budgets through 8192 bits with work below 15936 bits. Zero and ordinary
 * real floating inputs below unit magnitude also admit larger orders once a remainder proves
 * the final rounding. Finite-only poles fail
 * rather than fabricate infinities. Automatic scopes apply; defaults/host mode remain unchanged and
 * immutable independent calls are reentrant.
 */
number_t num_legendre_chi(const number_t order, const number_t source);

/**
 * @brief Evaluate an explicit positive-integer-order real or principal holomorphic Clausen function.
 * @param order Positive integer order. Real even orders use sine Fourier coefficients and odd orders
 * use cosine coefficients; order one is -log(2*abs(sin(theta/2))). Order two shares num_clausen2().
 * @param theta Borrowed finite scalar or Cartesian radian angle, unchanged and never retained.
 * @return Independent floating/complex owner at effective source precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Non-real inputs follow the principal
 * polylogarithm difference/sum and exclude vertical cuts Re(theta)=2*k*pi. Recognised real order-one
 * poles return positive infinity. Original exact and named coordinates regenerate
 * during refinement; rounded pi snapshots remain distinct from exact named endpoints. Odd orders
 * preserve zeta/eta endpoint identities, and even orders retain zero sides. Cartesian storage consists
 * of two independent real components. Orders other than two currently admit at most8192 result bits
 * and16000 guarded work bits; non-real orders are bounded by4096. Exhausted source-reduction,
 * cancellation, exponent or work budgets fail explicitly. The derivative for order>=2 is
 * (-1)^order*Cl_(order-1). Defaults, source precision and host rounding mode remain unchanged;
 * independent immutable calls are reentrant. Full-domain and non-finite compatibility remain experimental.
 */
number_t num_clausen(unsigned long order, const number_t theta);

/**
 * @brief Evaluate the real or principal holomorphic order-two Clausen function.
 * @param theta Borrowed finite scalar or Cartesian angle in radians, unchanged and never retained.
 * @return Independent owning floating/complex value at effective source precision, released with
 * num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Real values follow the periodic
 * sine Fourier series. Non-real values follow the principal polylogarithm difference, excluding
 * vertical cuts Re(theta)=2*k*pi. Either scalar signed zero survives; named pi and twice pi give
 * exact zero, while ordinary rounded snapshots retain their numerical endpoint gaps. Named sources
 * retain their mathematical identities. Both complex components are preserved. Numerical precision is
 * currently bounded below64000 bits; unusually
 * large source exponents or severe component cancellation can exceed it. Immutable calls are
 * reentrant; source/default precision and host rounding modes remain unchanged.
 */
number_t num_clausen2(const number_t theta);

/**
 * @brief Invert order-two Clausen on its increasing real branch or selected complex continuation.
 * @param source Borrowed finite scalar or Cartesian target, unchanged and never retained. Original
 * exact fractions and named constants regenerate during refinement rather than becoming fixed snapshots.
 * @return Independent floating/complex owner at effective source precision, released with num_destroy(),
 * or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Real targets must lie in[0,Cl2(pi/3)] and select
 * roots in[0,pi/3]. Either real zero sign selects positive zero; a real-axis complex result has positive
 * imaginary zero. Genuinely non-real targets require positive real part and select the certified
 * preimage in0<Re(z)<pi,Im(z)>0 for positive imaginary part, with conjugation for negative imaginary part.
 * Unsupported image points and unresolved bounded work fail rather than selecting another branch.
 * Tiny non-zero imaginary components remain significant. Numerical precision is bounded below64000
 * bits; finite resource limits may reject inputs sooner. Non-finite inputs are unsupported. Correct
 * rounding is not guaranteed for every complex target. Source/default precision
 * and host rounding modes stay unchanged; independent immutable calls are reentrant.
 */
number_t num_clausen2inv(const number_t source);

/**
 * @brief Evaluate the principal Lambert branch W0 on its real domain and a bounded complex region.
 * @param source Borrowed finite scalar or Cartesian target in the branch-zero domain of
 * num_lambert_Wn(), unchanged and never retained.
 * @return Independent num_destroy() owner at effective source precision, or invalid with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Exact inputs use the default precision; original fractions
 * and named constants regenerate during refinement. Named -1/e returns exact minus one, named e
 * returns exact one, and either signed zero retains its sign and storage precision. Named snapshots
 * retain those identities; ordinary rounded approximations do not acquire them. Numerical precision is
 * limited to65536 bits, subject to finite exponent limits. Complex continuations follow
 * num_lambert_Wn(), including signed-zero axes and
 * the named -pi/2 identity. Cartesian results retain both components and effective source precision.
 * Original coordinate magnitudes above sixteen are unsupported outside the finite real domain.
 * Defaults and host mode remain unchanged. Normal scopes apply; immutable calls are reentrant.
 */
number_t num_lambert_W0(const number_t source);

/**
 * @brief Evaluate the decreasing real Lambert branch W-1 and its bounded complex continuation.
 * @param source Borrowed finite scalar or Cartesian target in the minus-one domain of
 * num_lambert_Wn(), unchanged and never retained.
 * @return Independent num_destroy() owner at effective source precision, or invalid with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Named -1/e and its named snapshots return exact minus one.
 * Other results use effective precision; exact inputs use the default precision. Scalar real inputs in [-1/e,0)
 * return the decreasing real root. Other finite roots share num_lambert_Wn() with label minus one,
 * including signed-zero Cartesian sides. Zero is outside this finite domain and returns EDOM. Guarded
 * work is limited to 65536 bits and finite exponential exponent limits. Defaults and host mode
 * remain unchanged. Normal temporary scopes apply; independent immutable calls are reentrant.
 */
number_t num_lambert_Wm1(const number_t source);

/**
 * @brief Evaluate a selected integer branch of Lambert W.
 * @param branch Borrowed exactly integral real-valued selector within the signed C-int range, unchanged.
 * @param source Borrowed finite scalar or Cartesian target, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Scalar branch zero retains its real domain [-1/e,infinity), and branch minus one its decreasing
 * real domain [-1/e,0), including exact named identities. Other roots admit original coordinate magnitudes at most
 * sixteen. Zero has only the finite principal result. Cartesian axes retain their signed-zero sides;
 * named -pi/2 additionally preserves the corresponding exact imaginary pi/2 identity. Other results
 * use effective source precision, independent of selector precision; exact sources use the default.
 * Original fractions and named values regenerate during refinement. A native local root disk and
 * disjoint phase windows identify the branch before nearest-even component rounding. Work is limited
 * to 65536 bits; unresolved seeds, disks meeting root axes or ambiguous phase windows may return ERANGE.
 * The broader mathematical domain and non-finite results remain unfinished. Source, default precision
 * and host rounding mode remain unchanged. Normal scopes apply; immutable calls are reentrant.
 */
number_t num_lambert_Wn(const number_t branch, const number_t source);

/**
 * @brief Evaluate product log as an alias for the principal Lambert branch W0.
 * @param source Borrowed finite scalar or Cartesian target in the supported W0 domain, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with the errno failures of num_lambert_W0().
 * Precision, exact named identities, signed zero, resource limits, admitted and unsupported complex
 * domains, temporary scopes and reentrancy are identical to num_lambert_W0().
 */
number_t num_productlog(const number_t source);

/**
 * @brief Evaluate the explicitly defined generalised Lambert sum S(a,q,z;r,s;N).
 * @param a Borrowed finite polylogarithm multiplier, unchanged and never retained.
 * @param q Borrowed finite non-zero base; powers use its principal logarithm.
 * @param z Borrowed finite initial coordinate, unchanged and never retained.
 * @param weight Borrowed real integer polynomial degree in [0,64]; its precision does not widen the result.
 * @param order Borrowed real integer polylogarithm order in [-32,32], including private rational orders.
 * @param count Borrowed real integer term count in [0,100000], or positive infinity.
 * @return Independent sum of (n+z)^weight*Li_order(a*q^(n+z)) for 0<=n<count, released with
 * num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Infinite sections require
 * modulus(q)<1 and convergence within the resource bound. Zero sections and zero multipliers are
 * recognised before rejecting a zero base. Bounded exact finite sections and constant-base moments
 * retain exact algebra; numerical results use the greatest stored budget of a,q,z, or the default
 * when all three are exact. Selectors never widen it. One-term zero moments still reject a polylogarithm
 * pole. Correct rounding is not guaranteed for every complex input.
 * Current numerical budgets are at most 8192 bits. No default or host-mode change occurs; ordinary
 * scopes apply and independent immutable calls are reentrant. The parameter convention is a MARS
 * definition, not a universally standardised special-function notation.
 */
number_t num_lambert_S(number_t a, number_t q, number_t z,
                        number_t weight, number_t order, number_t count);

/**
 * @brief Evaluate principal Bessel J for real or complex orders and arguments.
 * @param order Borrowed finite real or Cartesian order, unchanged and never retained.
 * @param argument Borrowed finite argument, unchanged; a negative real axis takes the principal power bank.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Negative integral orders use J(-n,z)=(-1)^n J(n,z). Defined zero-argument limits retain exact zero or one;
 * other results use the widest effective input precision and preserve Cartesian containers. Each coordinate
 * of the order is bounded by1000. Closed orders ±1/2 and ±3/2 accept larger finite arguments;
 * other argument coordinates are bounded by1000. Final precision is at most63000 bits and guarded work at
 * most63840 bits. Original exact/named values regenerate on refinement. Guarded rounded agreement is
 * experimental, not a universal rounding certificate. Defaults, inputs and host mode remain unchanged;
 * calling-thread scopes apply and independent immutable calls are reentrant.
 */
number_t num_bessel_J(const number_t order, const number_t argument);

/**
 * @brief Evaluate principal Bessel Y for real or Cartesian orders and arguments.
 * @param order Borrowed finite cylinder order, unchanged and never retained.
 * @param argument Borrowed finite coordinate; signed Cartesian zeros select the negative-real cut bank.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Negative integer orders retain their parity. Negative half orders
 * have exact zero limits at zero; other zero arguments report EDOM. Non-integer orders use principal
 * connection formulas with original distances from integer/half-integer orders retained. The widest
 * effective input precision applies and Cartesian containers survive real results. Order coordinates
 * are bounded by1000. Orders ±1/2 and ±3/2 accept larger finite arguments; other argument coordinates
 * are bounded by1000, except that real integer-order arguments may also use the larger asymptotic domain.
 * Final precision is bounded by63000 and work by63840 bits. General guarded agreement
 * is experimental, not a universal rounding certificate. Scopes apply; defaults and host modes remain
 * unchanged and independent immutable calls are reentrant.
 */
number_t num_bessel_Y(const number_t order, const number_t argument);

/**
 * @brief Evaluate principal modified Bessel I for real or complex orders and arguments.
 * @param order Borrowed finite real or Cartesian order, unchanged and never retained.
 * @param argument Borrowed finite argument, unchanged; a negative real axis takes the principal power bank.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Negative integral orders use I(-n,z)=I(n,z). Defined zero-argument limits retain exact zero or one;
 * other results use the widest effective input precision and preserve Cartesian containers. Each coordinate
 * of the order is bounded by1000. Closed orders ±1/2 and ±3/2 accept larger finite arguments;
 * other argument coordinates are bounded by1000. Final precision is at most63000 bits and guarded work at
 * most63840 bits. Original exact/named values regenerate on refinement. Guarded rounded agreement is
 * experimental, not a universal rounding certificate. Defaults, inputs and host mode remain unchanged;
 * calling-thread scopes apply and independent immutable calls are reentrant.
 */
number_t num_bessel_I(const number_t order, const number_t argument);

/**
 * @brief Evaluate principal modified Bessel K for real or Cartesian orders and arguments.
 * @param order Borrowed finite cylinder order, unchanged and never retained.
 * @param argument Borrowed finite non-zero coordinate; signed Cartesian zeros select the negative-real cut bank.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Integer orders share harmonic and polynomial work; K(-n,z)=K(n,z). Half orders use an exponential
 * times an exact finite polynomial. Non-integer orders retain original distances from the connection
 * formula's removable order poles. Positive real integer cases enclose final rounding; general
 * guarded agreement is experimental. The widest effective precision applies and Cartesian containers
 * survive real results. Order coordinates are bounded by1000. Exact half-integer orders accept larger
 * finite arguments. Real integer-order arguments also admit the larger asymptotic domain; other
 * argument coordinates are bounded by1000. Final precision is bounded by63000
 * and work by63840 bits.
 * Scopes apply; defaults and host mode stay unchanged and immutable calls are reentrant.
 * Accuracy, complete-domain and performance qualification remain pending.
 */
number_t num_bessel_K(const number_t order, const number_t argument);

/**
 * @brief Evaluate the principal ordinary Struve function H of the given order and argument.
 * @param order Borrowed finite real or Cartesian cylinder order, unchanged and never retained.
 * @param argument Borrowed finite coordinate, unchanged; a negative real cut follows its principal power bank.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Defined zero limits remain exact except at order minus one, whose 2/pi value is rounded at the widest
 * effective input precision. Complex inputs retain complex results even when the imaginary part is zero.
 * Order coordinates have magnitude at most 1000. Orders -3/2, -1/2 and 1/2 accept larger finite arguments;
 * other argument coordinates have magnitude at most 1000. Result precision is limited to 63000 bits.
 * Correct rounding is not guaranteed for every input. Temporary scopes apply; defaults and the host
 * rounding mode remain unchanged. Independent immutable calls are reentrant.
 */
number_t num_struve_H(const number_t order, const number_t argument);

/**
 * @brief Evaluate the principal modified Struve function L of the given order and argument.
 * @param order Borrowed finite real or Cartesian cylinder order, unchanged and never retained.
 * @param argument Borrowed finite coordinate, unchanged; a negative real cut follows its principal power bank.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Defined zero limits remain exact except at order minus one, whose 2/pi value is rounded at the widest
 * effective input precision. Complex inputs retain complex results even when the imaginary part is zero.
 * Order coordinates have magnitude at most 1000. Orders -3/2, -1/2 and 1/2 accept larger finite arguments;
 * other argument coordinates have magnitude at most 1000. Result precision is limited to 63000 bits.
 * Correct rounding is not guaranteed for every input. Temporary scopes apply; defaults and the host
 * rounding mode remain unchanged. Independent immutable calls are reentrant.
 */
number_t num_struve_L(const number_t order, const number_t argument);

/**
 * @brief Evaluate principal lower-case Lommel s using Number's historical capital-S API spelling.
 * @param mu Borrowed finite first parameter, unchanged and never retained.
 * @param nu Borrowed finite second parameter, unchanged and never retained.
 * @param argument Borrowed finite coordinate; signed Cartesian zeros retain the negative-real cut bank.
 * @return Independent num_destroy() owner at the widest effective input precision, or invalid with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Parameter poles mu+1+nu=-2k or mu+1-nu=-2k, k>=0, report EDOM.
 * Original parameter values retain their distances from shifted-parameter poles; named parameters
 * retain their mathematical identities. Defined zero-argument limits and explicit Cartesian containers are preserved. Coordinates
 * currently have magnitude at most1000, final precision at most63000 bits and guarded work at most63800.
 * Outside the positive-parameter region, non-zero ordinary parameter coordinates below2^-63800 exceed
 * the admitted exact-offset resource budget.
 * Guarded rounded agreement is experimental, not a universal rounding certificate. Scopes apply; inputs,
 * defaults and host mode remain unchanged and independent immutable calls are reentrant. Broader accuracy
 * and performance qualification remains pending.
 */
number_t num_lommel_S(const number_t mu, const number_t nu, const number_t argument);

/**
 * @brief Evaluate the defining generalised hypergeometric series for real or complex arguments.
 * @param upper Borrowed array of upper_count live finite parameters, unchanged; NULL is allowed for zero count.
 * @param upper_count Number of upper parameters; array and scratch-size arithmetic must fit size_t.
 * @param lower Borrowed array of lower_count live finite parameters, unchanged; NULL is allowed for zero count.
 * @param lower_count Number of lower parameters; denominator poles encountered before termination are rejected.
 * @param argument Borrowed live finite real or Cartesian argument, unchanged and never retained.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * The widest effective operand precision selects floating results; exact terminating polynomials retain
 * exact components. Non-terminating series require p<=q, or p=q+1 inside the open unit disk. Analytic
 * continuation outside the defining region is unsupported. Numerical precision is bounded below63840
 * bits; finite resource limits may reject inputs sooner. Cartesian inputs retain both components.
 * Correct rounding is not guaranteed for every input. No inputs, defaults or host modes change;
 * no array is retained after return, ordinary scopes own the result and immutable calls are reentrant.
 */
number_t num_hypergeometric_pFq(const number_t *upper, size_t upper_count,
                                const number_t *lower, size_t lower_count, const number_t argument);

/**
 * @brief Evaluate Appell F1(a;b1,b2;c;x,y).
 * @param a Borrowed common upper parameter; unchanged and never retained.
 * @param b1 Borrowed upper parameter associated with x; unchanged and never retained.
 * @param b2 Borrowed upper parameter associated with y; unchanged and never retained.
 * @param c Borrowed lower parameter; poles through a required finite degree are rejected.
 * @param x Borrowed first argument; unchanged and never retained.
 * @param y Borrowed second argument; unchanged and never retained.
 * @return Independent owner released with num_destroy() or a surrounding NUM_SCOPE; invalid
 * with EINVAL/EDOM/ERANGE/ENOMEM/EOVERFLOW for invalid sources, poles, unsupported range or exhausted
 * work. Bounded terminating exact sources retain exact polynomials. Ordinary finite polynomial inputs
 * retain every source digit before final rounding; named inputs regenerate during wider refinement.
 * The general series requires Re(c)>=1/2, argument one-norms below one, and parameter one-norms
 * below256. The identity a=c, excluding non-positive real integers, uses principal powers and removes
 * the restriction on c. The greatest stored input precision selects the result; all-exact numerical
 * work uses the default. Cartesian inputs retain a Cartesian result. Numerical precision is bounded
 * below15936 bits; individual inputs may exhaust resources sooner. Correct rounding is not guaranteed
 * for every input. Independent immutable calls are reentrant; defaults, host rounding and source owners
 * remain unchanged.
 */
number_t num_appell_F1(const number_t a, const number_t b1, const number_t b2, const number_t c,
                         const number_t x, const number_t y);

/**
 * @brief Evaluate Appell F2(a;b1,b2;c1,c2;x,y) for real or complex arguments.
 * @param a Borrowed common upper parameter, unchanged and never retained.
 * @param b1 Borrowed upper parameter associated with x, unchanged.
 * @param b2 Borrowed upper parameter associated with y, unchanged.
 * @param c1 Borrowed lower parameter associated with x; required poles are rejected.
 * @param c2 Borrowed lower parameter associated with y; required poles are rejected.
 * @param x Borrowed first argument, unchanged and never retained.
 * @param y Borrowed second argument, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ERANGE/ENOMEM/EOVERFLOW.
 * Bounded termination through total degree64 retains exact results for exact sources. Ordinary finite
 * polynomials retain complete source digits before rounding; named sources regenerate on refinement.
 * Initial infinite work requires active lower real parts>3/4, source one-norms and upper sums<32,
 * and(4/3)(|x|_1+|y|_1)<1/2. Broad continuation remains pending. Every original source contributes its
 * precision and Cartesian policy, including inactive axes. Final floating precision is at most8192.
 * Error endpoints precede publication; selected qualification is separate from public-name availability.
 * Caller-owned inputs, defaults and host modes remain unchanged; independent immutable calls are reentrant.
 */
number_t num_appell_F2(number_t a, number_t b1, number_t b2, number_t c1, number_t c2,
                         number_t x, number_t y);

/**
 * @brief Evaluate Appell F3(a1,a2;b1,b2;c;x,y) with separate upper lists for each axis.
 * @param a1 Borrowed first upper parameter associated with x, unchanged.
 * @param a2 Borrowed first upper parameter associated with y, unchanged.
 * @param b1 Borrowed second upper parameter associated with x, unchanged.
 * @param b2 Borrowed second upper parameter associated with y, unchanged.
 * @param c Borrowed common lower parameter; poles required before termination are rejected.
 * @param x Borrowed first argument, unchanged and never retained.
 * @param y Borrowed second argument, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ERANGE/ENOMEM/EOVERFLOW.
 * Finite work requires both active axes to terminate with total degree through64. Initial infinite
 * work requires Re(c)>3/4, source one-norms and upper sums<32, and(4/3)max(|x|_1,|y|_1)<1/2.
 * The value x+y=0 is admitted. Remaining precision, exactness, ownership, endpoint and threading
 * policies match num_appell_F2().
 * No source, default or host rounding mode changes; broad continuation and full qualification remain pending.
 */
number_t num_appell_F3(number_t a1, number_t a2, number_t b1, number_t b2, number_t c,
                         number_t x, number_t y);

/**
 * @brief Evaluate Appell F4(a,b;c1,c2;x,y) with two common upper parameters.
 * @param a Borrowed first common upper parameter, unchanged and never retained.
 * @param b Borrowed second common upper parameter, unchanged and never retained.
 * @param c1 Borrowed lower parameter associated with x; required poles are rejected.
 * @param c2 Borrowed lower parameter associated with y; required poles are rejected.
 * @param x Borrowed first argument, unchanged and never retained.
 * @param y Borrowed second argument, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ERANGE/ENOMEM/EOVERFLOW.
 * Either non-positive integral upper parameter through-64 terminates the total-degree polynomial.
 * Initial infinite work requires active lower real parts>3/4, source one-norms and upper sums<32,
 * and(4/3)(sqrt(|x|_1)+sqrt(|y|_1))^2<1/2. Remaining precision, exactness, source regeneration,
 * ownership, endpoint and threading policies match num_appell_F2(). Broader continuation is pending;
 * no source, default or host rounding mode changes and independent immutable calls are reentrant.
 */
number_t num_appell_F4(number_t a, number_t b, number_t c1, number_t c2, number_t x, number_t y);

/**
 * @brief Evaluate the multivariate Lauricella F_D function.
 * @param a Borrowed common upper parameter; unchanged and never retained.
 * @param b Borrowed array of variable_count upper parameters; NULL is permitted only for zero count.
 * @param c Borrowed lower parameter; required denominator poles are rejected.
 * @param x Borrowed array of variable_count arguments; NULL is permitted only for zero count.
 * @param variable_count Number of readable entries in both arrays, from zero through16.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ERANGE/ENOMEM/EOVERFLOW.
 * Zero active variables give one. Zero arguments or zero upper parameters remove their variables;
 * every original operand still contributes its precision and Cartesian presentation policy.
 * Non-positive integral a through-64, or bounded termination of every active upper parameter with
 * total degree through64, selects exact generating-polynomial work. Poles beyond that degree are
 * irrelevant. Other admission, precision, ownership, rounding and threading rules match num_appell_F1().
 * Sources and array addresses remain borrowed for the call only; no default or host-mode change occurs.
 */
number_t num_lauricella_F(const number_t a, const number_t *b, const number_t c,
                            const number_t *x, size_t variable_count);

/**
 * @brief Evaluate the first-kind Chebyshev polynomial T_degree(argument).
 * @param degree Borrowed real integer from zero through INT_MAX; finite integral floating values are accepted.
 * @param argument Borrowed real or complex argument; unchanged and never consumed or retained.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL for invalid handles,
 * EDOM for a non-integral/out-of-range degree (including a named irrational constant), or ENOMEM/EOVERFLOW.
 * Exact inputs
 * retain exact integer/rational real and imaginary components. Inexact inputs use their effective precision
 * without a universal correct-rounding guarantee.
 * Degree zero returns exact one. Defaults are unchanged and independent immutable calls are reentrant.
 */
number_t num_chebyshev_Tn(number_t degree, number_t argument);

/**
 * @brief Evaluate the second-kind Chebyshev polynomial U_degree(argument).
 * @param degree Borrowed real integer from zero through INT_MAX; finite integral floating values are accepted.
 * @param argument Borrowed real or complex argument; unchanged and never consumed or retained.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL for invalid handles,
 * EDOM for a non-integral/out-of-range degree (including a named irrational constant), or ENOMEM/EOVERFLOW.
 * Exact inputs
 * retain exact integer/rational real and imaginary components. Inexact inputs use their effective precision
 * without a universal correct-rounding guarantee.
 * Degree zero returns exact one. Defaults are unchanged and independent immutable calls are reentrant.
 */
number_t num_chebyshev_Un(number_t degree, number_t argument);

/**
 * @brief Evaluate the physicists' Hermite polynomial, with H_0(x)=1 and H_1(x)=2*x.
 * @param degree Borrowed real integer from zero through INT_MAX; finite integral floating values are accepted.
 * @param argument Borrowed real or complex argument; unchanged and never consumed or retained.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL for invalid handles,
 * EDOM for a non-integral/out-of-range degree (including a named irrational constant), or ENOMEM/EOVERFLOW.
 * Exact inputs
 * retain exact integer/rational real and imaginary components. Inexact inputs use their effective precision
 * without a universal correct-rounding guarantee.
 * Degree zero returns exact one. Defaults are unchanged and independent immutable calls are reentrant.
 */
number_t num_hermite_Hn(number_t degree, number_t argument);

/**
 * @brief Evaluate the finite harmonic polynomial sum(argument^k/k, k=1..degree).
 * @param degree Borrowed real integer from zero through INT_MAX; finite integral floating values are accepted.
 * @param argument Borrowed real or complex argument, unchanged and never consumed or retained.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL for invalid handles,
 * EDOM for a non-integral/out-of-range degree (including named irrational constants), or ENOMEM/EOVERFLOW.
 * Exact real/complex inputs retain integer/rational components. Inexact inputs retain their effective
 * precision, without a universal correct-rounding guarantee.
 * Degree zero returns exact zero; degree one returns an independent copy of argument.
 * Defaults remain unchanged; independent immutable calls are reentrant.
 */
number_t num_harmonic_poly(number_t degree, number_t argument);

/**
 * @brief Return the unit step, taking the exact value one half at zero.
 * @param number Borrowed real value, including real infinities and a complex value with a zero imaginary part.
 * @return Exact zero, half or one; release the local result with num_destroy(). Invalid input returns
 * an invalid handle with EINVAL; non-real input returns invalid with EDOM. Allocation or constant
 * materialisation failure returns invalid with ENOMEM/EOVERFLOW. The input and default precision are
 * unchanged, no borrowed storage is retained, and independent immutable calls are reentrant.
 */
number_t num_step(const number_t number);

/**
 * @brief Return the unit-width rectangular pulse, with half-height endpoints at minus and plus one half.
 * @param number Borrowed real value, including real infinities and a complex value with a zero imaginary part.
 * @return Exact one inside the support, half at either endpoint, or zero outside; release the local
 * result with num_destroy(). Invalid/non-real inputs return invalid with EINVAL/EDOM; allocation or
 * constant materialisation failure returns invalid with ENOMEM/EOVERFLOW. Comparisons retain every
 * source digit, inputs/default precision are unchanged, and independent immutable calls are reentrant.
 */
number_t num_rect(const number_t number);

/**
 * @brief Return the unit triangular pulse, max(1-abs(number),0), on the real line.
 * @param number Borrowed real value, including real infinities and a complex value with a zero imaginary part.
 * @return Independently owned pulse value, released with num_destroy(). Integer/rational inputs retain
 * exact results; an interior floating result retains the input's effective precision. Invalid/non-real
 * inputs return invalid with EINVAL/EDOM; allocation or size failure returns invalid with ENOMEM/EOVERFLOW.
 * No input or default precision changes, no source storage is retained, and independent calls are reentrant.
 */
number_t num_tri(const number_t number);

/**
 * @brief Return the even unit-radius aperture profile, with half-height endpoints at minus and plus one.
 * @param number Borrowed real value, including real infinities and a complex value with a zero imaginary part.
 * @return Exact one inside the unit radius, half at either endpoint, or zero outside; release the local
 * result with num_destroy(). Invalid/non-real inputs return invalid with EINVAL/EDOM; allocation or
 * constant materialisation failure returns invalid with ENOMEM/EOVERFLOW. Comparisons retain every
 * source digit, inputs/default precision are unchanged, and independent immutable calls are reentrant.
 */
number_t num_circ(const number_t number);

/** @} */

/**
 * @name Formatting and scanning
 * @{
 */
/**
 * @brief Inspect a value's presentation policy without converting its numerical storage.
 * @param number Borrowed live or invalid handle, unchanged and never retained.
 * @return Exact or floating for a scalar; the common component policy or mixed for a complex value;
 * inherit for invalid input. Explicit result policies take precedence over storage defaults.
 * No allocation, ownership transfer or precision/default/errno change occurs. Read-only calls are reentrant.
 */
num_display_t num_display_kind(number_t number);

/**
 * @brief Inspect the independent presentation policy of a real or imaginary component.
 * @param number Borrowed live or invalid handle, unchanged and never retained.
 * @param imaginary True selects the imaginary component; false selects the real component.
 * @return Exact or floating, or inherit for invalid input. A scalar's absent imaginary component is
 * exact zero. An explicit whole-complex policy applies to both components. This query allocates nothing,
 * does not transfer ownership and preserves errno, precision defaults and host rounding; reentrant.
 */
num_display_t num_component_display(number_t number, bool imaginary);

/**
 * @brief Render a finite real angle as degrees, minutes and seconds without changing its stored value.
 * @param angle Borrowed live real angle; a complex container with zero imaginary component is accepted.
 * @param radians True interprets input as radians, false as degrees; output always uses degree symbols.
 * @param decimal_places Maximum fractional second places from zero through 100000, or -1 for a default
 * derived from the larger of the source's effective precision and the current construction precision.
 * @return Independent UTF-8 string_free() owner, or NULL with EINVAL for invalid arguments/non-real input,
 * ENOMEM for allocation failure or EOVERFLOW for excessive precision, exponent or unresolved bounds.
 * Total arcseconds round halfway away from zero before decomposition, so carries cross component boundaries.
 * The sign applies to the complete angle, including signed zero; turns are never reduced modulo 360.
 * Ordinary points retain their exact stored value. Named identities and radian conversion use native
 * outward endpoints until the final rounded decimal integer agrees. Work and source exponents are bounded
 * by 1048576 bits; exponent-sized exact integer workspace is required. Sources, precision defaults and host
 * rounding remain unchanged. Immutable independent values permit concurrent calls; the optional string module
 * is required. Typed dms presentation interprets an unqualified numerical value as radians.
 */
string_t *num_to_dms(number_t angle, bool radians, int decimal_places);

/**
 * @brief Format borrowed Number values with the string module's printf-style parser.
 * @param format Borrowed non-NULL format string. Percent-n consumes a Number value by value and produces
 * human numerical text; percent-N prefers scientific notation for floating and complex values. These
 * conversions never write through a pointer. Exact scalar integers and fractions ignore precision.
 * Floating percent-n precision counts significant decimal digits (zero means one); percent-N precision
 * counts digits after the decimal point. Omitted precision uses the source's decimal precision budget.
 * Width, left alignment, sign, space and zero padding are supported; width counts UTF-8 bytes.
 * Ordinary conversions follow string_sprintf(). Length modifiers on Number conversions are invalid.
 * @param arguments Live matching arguments, advanced by the parser; use va_copy() if retaining them.
 * @return Independently owned text released with string_free(), or NULL with EINVAL for invalid arguments,
 * ENOMEM for allocation failure or EOVERFLOW for an unsupported precision/size. Inputs and precision defaults
 * remain unchanged. Named constants refine decimal endpoints; finite points retain their stored value.
 * This optional string-only interface is reentrant for independent immutable sources.
 */
string_t *num_vsprintf_text(const char *format, va_list arguments);

/**
 * @brief Return owned printf-style text with borrowed Number percent-n and percent-N arguments.
 * @param format Borrowed format string with the conversions and precision rules of num_vsprintf_text().
 * @param ... Matching arguments; numerical values are passed by value and never consumed.
 * @return Independent string_free() owner, or NULL with the errors documented by num_vsprintf_text().
 * Inputs and defaults remain unchanged; independent immutable inputs may be used concurrently.
 */
string_t *num_sprintf_text(const char *format, ...);

/**
 * @brief Format Number and ordinary conversions into a bounded caller-owned buffer.
 * @param[out] output Destination buffer, or NULL only when capacity is zero. A successful non-zero-capacity
 * call always terminates the copied prefix with NUL, including when the full text does not fit.
 * @param capacity Buffer capacity in bytes including NUL; zero performs a required-length query.
 * @param format Borrowed format string with the rules of num_vsprintf_text().
 * @param arguments Live matching arguments, advanced by the parser; values remain borrowed.
 * @return Full required UTF-8 byte count excluding NUL, or -1 on invalid arguments, allocation, range or
 * formatting failure. Failure leaves output unchanged. A count beyond INT_MAX reports EOVERFLOW.
 * The caller owns the buffer; sources/defaults are unchanged and independent calls are reentrant.
 */
int num_vsprintf(char *output, size_t capacity, const char *format, va_list arguments);

/**
 * @brief Format borrowed Number arguments into a bounded NUL-terminated buffer.
 * @param[out] output Caller-owned buffer, or NULL for a zero-capacity required-length query.
 * @param capacity Destination capacity including NUL; truncation retains the full required return count.
 * @param format Borrowed format string with the rules of num_vsprintf_text().
 * @param ... Matching arguments, including borrowed Number values passed by value.
 * @return Full required byte count, or -1 with the failure and unchanged-buffer guarantees of num_vsprintf().
 * No source is consumed or modified; independent calls are reentrant.
 */
int num_sprintf(char *output, size_t capacity, const char *format, ...);

/**
 * @brief Write printf-style Number output to standard output.
 * @param format Borrowed format string with the rules of num_vsprintf_text().
 * @param ... Matching arguments; Number values are borrowed by value for this call.
 * @return Written UTF-8 byte count, or -1 on formatting, allocation, range or stream failure. A stream failure
 * can leave partial output; counts beyond INT_MAX report EOVERFLOW. The stream remains caller-owned and
 * open. Formatting never modifies sources/defaults; concurrent stream users follow the C stream rules.
 */
int num_printf(const char *format, ...);

/**
 * @brief Borrow an independent numerical handle for typed numerical formatting.
 * @param value Borrowed live number, retained shallowly until the format call completes.
 * @return Allocation-free descriptor; never destroys or modifies the number.
 * Supports default, n and N presentations, outer sign/alignment/width, colours and compiled numeric masks.
 * Like number_t, n/N precision leaves exact values exact. The additional d presentation rejects precision.
 * Masks support exact decimal rounding, percentages, scientific notation and mixed/improper fractions.
 * Floating n/N output rounds decimal text natively; complex components retain their independent types.
 * Dms presentation formats a real input as radians using num_to_dms(), with fractional-second precision.
 * Keep value alive and unchanged throughout rendering; separate values may be formatted concurrently.
 * @note Including this header enables FMT() selection. Capturing does not change formatting diagnostics.
 */
fmt_arg_t fmt_arg_number(number_t value);

/**
 * @brief Obtain this module's immutable exact-number input adapter.
 * @return Borrowed process-lifetime adapter; never free it. SCAN() selects it automatically for number_t.
 * Accepts exact decimal integers, finite decimal literals, ASCII fractions and Unicode fraction forms. Parse failures preserve
 * the preceding destination. Successful scans replace its unique ownership; initialise it to zero or a live value.
 * No allocation or diagnostic change occurs when obtaining the adapter; independent calls are reentrant.
 */
const fmt_scan_adapter_t *fmt_scan_adapter_number(void);

#undef MARS_SCAN_SELECT_NUM_
/** @brief Select native exact-number input conversion without evaluating the destination. */
#define MARS_SCAN_SELECT_NUM_(value, next) \
    _Generic(&(value), number_t *: fmt_scan_adapter_number(), default: next)

#undef MARS_FMT_SELECT_NUM_
/** @brief Enable this module's constructor in FMT() without changing other type associations. */
#define MARS_FMT_SELECT_NUM_(value, next) _Generic((value), number_t: fmt_arg_number, default: next)
/** @} */

/**
 * @name Shared immortal constants
 * These read-only handles retain identity and survive ordinary destruction. Cloning aliases the
 * shared object without allocation. Floating digits grow lazily with the default precision; exact
 * constants retain exact integers or fractions. Never pass the address of a global to a mutator.
 * Use num_const_prec() for an ordinary owned precision snapshot. Quiet NaN and signed infinity
 * identities follow the same precision and ownership policy.
 * @{
 */
/** @brief Shared immortal exact zero; destruction of a local alias is harmless. */
extern const number_t NUM_ZERO;

/** @brief Shared quiet NaN identity; destroying local aliases never releases the constant. */
extern const number_t NUM_NAN;

/** @brief Shared positive infinity identity, following the current default precision policy. */
extern const number_t NUM_INF;

/** @brief Shared negative infinity identity, following the current default precision policy. */
extern const number_t NUM_NINF;

/** @brief Shared immortal exact one; destruction of a local alias is harmless. */
extern const number_t NUM_ONE;

/** @brief Shared immortal exact minus one; destruction of a local alias is harmless. */
extern const number_t NUM_NEG_ONE;

/** @brief Shared immortal exact one half; destruction of a local alias is harmless. */
extern const number_t NUM_HALF;

/** @brief Shared immortal exact three halves; destruction of a local alias is harmless. */
extern const number_t NUM_ONE_AND_HALF;

/** @brief Shared immortal exact one third; destruction of a local alias is harmless. */
extern const number_t NUM_ONE_THIRD;

/** @brief Shared immortal exact one quarter; destruction of a local alias is harmless. */
extern const number_t NUM_QUARTER;

/** @brief Shared immortal exact one sixth; destruction of a local alias is harmless. */
extern const number_t NUM_ONE_SIXTH;

/** @brief Shared immortal exact one eighth; destruction of a local alias is harmless. */
extern const number_t NUM_ONE_EIGHTH;

/** @brief Shared immortal exact one tenth; destruction of a local alias is harmless. */
extern const number_t NUM_ONE_TENTH;

/** @brief Shared immortal exact two; destruction of a local alias is harmless. */
extern const number_t NUM_TWO;

/** @brief Shared immortal exact ten; destruction of a local alias is harmless. */
extern const number_t NUM_TEN;

/** @brief Shared immortal pi; destruction of a local alias is harmless. */
extern const number_t NUM_PI;

/** @brief Shared immortal natural logarithm of two; destruction of a local alias is harmless. */
extern const number_t NUM_LN2;

/** @brief Shared immortal natural logarithm of ten; destruction of a local alias is harmless. */
extern const number_t NUM_LN10;

/** @brief Shared immortal natural exponential base; destruction of a local alias is harmless. */
extern const number_t NUM_E;

/** @brief Shared immortal twice pi; destruction of a local alias is harmless. */
extern const number_t NUM_2PI;

/** @brief Shared immortal pi over two; destruction of a local alias is harmless. */
extern const number_t NUM_PI_2;

/** @brief Shared immortal minus pi over two; destruction of a local alias is harmless. */
extern const number_t NUM_NEG_PI_2;

/** @brief Shared immortal pi over four; destruction of a local alias is harmless. */
extern const number_t NUM_PI_4;

/** @brief Shared immortal three pi over four; destruction of a local alias is harmless. */
extern const number_t NUM_3PI_4;

/** @brief Shared immortal pi over six; destruction of a local alias is harmless. */
extern const number_t NUM_PI_6;

/** @brief Shared immortal pi over three; destruction of a local alias is harmless. */
extern const number_t NUM_PI_3;

/** @brief Shared immortal two over pi; destruction of a local alias is harmless. */
extern const number_t NUM_2_PI;

/** @brief Shared immortal reciprocal exponential base; destruction of a local alias is harmless. */
extern const number_t NUM_INV_E;

/** @brief Shared immortal negative reciprocal exponential base; destruction of a local alias is harmless. */
extern const number_t NUM_NEG_INV_E;

/** @brief Shared immortal reciprocal natural logarithm of two; destruction of a local alias is harmless. */
extern const number_t NUM_INVLN2;

/** @brief Shared immortal Euler–Mascheroni constant; destruction of a local alias is harmless. */
extern const number_t NUM_EULER_MASCHERONI;

/** @brief Shared immortal golden ratio; destruction of a local alias is harmless. */
extern const number_t NUM_PHI;

/** @brief Shared immortal Catalan constant; destruction of a local alias is harmless. */
extern const number_t NUM_CATALAN;

/** @brief Shared immortal Apéry constant; destruction of a local alias is harmless. */
extern const number_t NUM_APERY;

/** @brief Shared immortal square root of one half; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT_HALF;

/** @brief Shared immortal square root of two; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT2;

/** @brief Shared immortal square root of three; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT3;

/** @brief Shared immortal square root of two divided by two; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT2_OVER_TWO;

/** @brief Shared immortal square root of three divided by two; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT3_OVER_TWO;

/** @brief Shared immortal square root of twice pi; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT_2PI;

/** @brief Shared immortal square root of pi; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT_PI;

/** @brief Shared immortal square root of pi/2; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT_PI_OVER_TWO;

/** @brief Shared immortal reciprocal square root of pi; destruction of a local alias is harmless. */
extern const number_t NUM_SQRT1ONPI;

/** @brief Shared immortal two over the square root of pi; destruction of a local alias is harmless. */
extern const number_t NUM_2_SQRTPI;

/** @brief Shared immortal minus two over the square root of pi; destruction of a local alias is harmless. */
extern const number_t NUM_NEG_TWO_OVER_SQRT_PI;

/** @brief Shared immortal reciprocal square root of twice pi; destruction of a local alias is harmless. */
extern const number_t NUM_INV_SQRT_2PI;

/** @brief Shared immortal natural logarithm of the square root of twice pi; destruction of a local alias is harmless. */
extern const number_t NUM_LOG_SQRT_2PI;

/** @brief Shared immortal natural logarithm of twice pi; destruction of a local alias is harmless. */
extern const number_t NUM_LN_2PI;

/** @brief Shared immortal pi squared; destruction of a local alias is harmless. */
extern const number_t NUM_PI_SQUARED;

/** @brief Shared immortal cube of twice pi; destruction of a local alias is harmless. */
extern const number_t NUM_2PI_CUBED;

/** @brief Shared immortal imaginary unit; destruction of a local alias is harmless. */
extern const number_t NUM_I;

/** @brief Shared immortal negative imaginary unit; destruction of a local alias is harmless. */
extern const number_t NUM_NEG_I;

/** @brief Shared immortal SI speed of light; destruction of a local alias is harmless. */
extern const number_t NUM_SPEED_OF_LIGHT;

/** @brief Shared immortal SI elementary charge; destruction of a local alias is harmless. */
extern const number_t NUM_ELEMENTARY_CHARGE;

/** @brief Shared immortal SI Planck constant; destruction of a local alias is harmless. */
extern const number_t NUM_PLANCK;

/** @brief Shared immortal SI Boltzmann constant; destruction of a local alias is harmless. */
extern const number_t NUM_BOLTZMANN;

/** @brief Shared immortal SI Avogadro constant; destruction of a local alias is harmless. */
extern const number_t NUM_AVOGADRO;

/** @brief Shared immortal standard gravitational acceleration; destruction of a local alias is harmless. */
extern const number_t NUM_STANDARD_GRAVITY;

/** @brief Shared immortal astronomical unit; destruction of a local alias is harmless. */
extern const number_t NUM_ASTRONOMICAL_UNIT;

/** @brief Shared immortal Julian year in seconds; destruction of a local alias is harmless. */
extern const number_t NUM_JULIAN_YEAR;
/** @brief Test whether a handle aliases a shared immortal constant.
 * @param number Borrowed live or invalid handle, unchanged and not retained.
 * @return True only for a named shared object; no allocation, counting or digit generation occurs.
 */
bool num_is_immortal(number_t number);

/** @brief Read the canonical name retained by a shared constant or an owned floating constant snapshot.
 * @param number Borrowed handle, unchanged. @return Static name, or NULL for an unnamed/invalid value.
 * Names and identities survive precision changes; the returned text must never be freed or modified.
 */
const char *num_constant_name(number_t number);

/** @brief Look up a shared constant by its canonical name.
 * @param name Borrowed NUL-terminated canonical name, without the NUM_ prefix; unchanged and not retained.
 * @param out Required output handle, written on success; it must not contain a live owner.
 * @return True with a shared handle, or false with EINVAL preserving out for an unknown name/NULL.
 * Lookup takes constant time. No numerical digits are generated or retained.
 */
bool num_constant_value(const char *name, number_t *out);

/** @brief Look up a canonical constant name held in a MARS string.
 * @param name Borrowed string, unchanged and not retained; embedded NULs are invalid.
 * @param out Required fresh output handle, written only on success.
 * @return True with a shared handle, or false with EINVAL on invalid/unknown text; no numerical allocation.
 */
bool num_constant_value_text(const string_t *name, number_t *out);

/** @brief Materialise a constant using the current default precision.
 * @param constant Borrowed constant or ordinary value, unchanged and not retained.
 * @return Ordinary owned snapshot released with num_destroy(), or invalid on input/allocation/range failure.
 * Shared exact snapshots follow num_const_prec()'s budget rule; ordinary exact values remain exact.
 * This never changes a named shared object.
 */
number_t num_const(number_t constant);

/** @brief Materialise a constant as an ordinary owned value at a specified precision.
 * @param constant Borrowed shared handle, unchanged and not retained; ordinary values are copied.
 * @param precision Binary precision, or zero for the current default. Ordinary exact values remain exact.
 * @return Independent snapshot released with num_destroy(), or invalid on EINVAL/ENOMEM/EOVERFLOW.
 * Increasing the requested precision regenerates named floating constants; it does not pad old rounded digits.
 * Snapshots retain their own precision after default changes. Independent calls are safe concurrently.
 * A shared exact constant remains exact when its integer ratio fits the requested budget; otherwise
 * its snapshot is rounded to that many significant binary bits. The shared value always remains exact.
 */
number_t num_const_prec(number_t constant, size_t precision);

/** @brief Materialise a constant using a decimal significant-digit budget.
 * @param constant Borrowed constant or ordinary value, unchanged and not retained.
 * @param digits Required significant digits, or zero for the current default.
 * @return Ordinary owned snapshot released with num_destroy(), or invalid on input/allocation/range failure.
 * The binary budget is ceil(digits*log2(10)); exact shared snapshots follow num_const_prec()'s budget rule.
 * Ordinary exact values remain exact. Concurrent calls are safe.
 */
number_t num_const_prec_digits(number_t constant, size_t digits);

/** @brief Return the shared immortal pi handle without allocation.
 * @return NUM_PI; destroying a local copy is harmless. Digits materialise lazily at effective precision.
 */
number_t num_pi(void);

/** @brief Return the shared immortal natural exponential base without allocation.
 * @return NUM_E; destroying a local copy is harmless. Use num_const_prec() for an owned snapshot.
 */
number_t num_e(void);

/** @} */


#endif
