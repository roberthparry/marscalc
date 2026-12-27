/**
 * @file number_rational.h
 * @brief Controlled construction and inspection of the experimental exact rational backend.
 *
 * The number facade, rational implementation and its differential tests share these
 * declarations. Numerator and positive denominator are always reduced. Persistent
 * storage is private to numq; borrowed views expose only immutable integer digits.
 * The rational operation row participates in ordinary number ownership and dispatch.
 * Application callers continue to use number-t.h, without selecting concrete types.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once

#if !defined(MARS_NUMBER_RATIONAL_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS immediately before this header"
#endif

#include "number-t.h"

/** @brief Private exact rational owner; release only with numq_free(). */
typedef struct _numq_t numq_t;

/** @brief Declaration-only immutable integer view shared through number_integer.h. */
typedef struct _number_integer_view_t number_integer_view_t;

/** @brief Immutable canonical rational digits, borrowed until their owner is released. */
typedef struct _numq_view_t {
    const uint64_t *numerator;   /**< Unsigned numerator digits; NULL is permitted for zero length. */
    size_t numerator_count;      /**< Significant numerator word count; zero denotes rational zero. */
    const uint64_t *denominator; /**< Non-zero positive denominator digits, coprime to numerator. */
    size_t denominator_count;    /**< Significant denominator word count, always positive. */
    bool negative;               /**< Sign of a non-zero numerator; canonical zero is never negative. */
} numq_view_t;

/**
 * @brief Construct a reduced exact fraction from two borrowed integer handles.
 * @param numerator Live exact integer, unchanged and never retained.
 * @param denominator Live non-zero exact integer, unchanged and never retained; either sign is accepted.
 * @return Independent rational owner released with numq_free(), or NULL with EINVAL for invalid inputs,
 * EDOM for a zero denominator, or ENOMEM/EOVERFLOW for allocation/size failure. Zero is normalised to
 * 0/1; the denominator is positive and common factors are cancelled exactly. The private owner
 * remains manually owned until num_rational_publish() transfers it to ordinary number scope ownership.
 * Independent calls are reentrant.
 */
numq_t *numq_create(number_t numerator, number_t denominator);

/**
 * @brief Divide borrowed integer handles, reusing a short divisor's first exact remainder for reduction.
 * @param numerator Required live exact integer handle, unchanged and never retained.
 * @param denominator Required live exact integer handle of either sign, unchanged and never retained.
 * @return Independent exact result, or invalid with EINVAL for invalid/non-integer inputs, EDOM for a zero
 * denominator, or ENOMEM/EOVERFLOW on allocation/size failure. Release with num_destroy(); ordinary temporary
 * scopes apply. Wide numerators and one- or two-word divisors share the bounded quotient workspace; other
 * shapes retain ordinary canonical construction. Integral answers compact directly, and fractions remain
 * reduced exactly. Temporary storage is released before return; immutable calls are reentrant.
 */
number_t numq_divide_integer_short(const number_t *numerator, const number_t *denominator);

/**
 * @brief Parse a Unicode fraction glyph or superscript/subscript exact ratio.
 * @param text Borrowed NUL-terminated fraction, optionally signed; never changed or retained.
 * @return Independent exact number released with num_destroy(), or invalid with EINVAL for malformed input,
 * EDOM for a zero denominator or ENOMEM/EOVERFLOW on allocation/size failure. Both ASCII slash and fraction
 * slash are accepted between scripted components. No floating-point conversion occurs; calls are reentrant.
 */
number_t numq_from_unicode(const char *text);

/**
 * @brief Look up an exact vulgar-fraction glyph from validated unsigned canonical coefficients.
 * @param numerator Positive or zero coefficient, passed by value.
 * @param denominator Positive coefficient, passed by value; an unsupported or zero value declines.
 * @return Borrowed immutable UTF-8 glyph of static lifetime, or NULL when no single glyph is available.
 * Nothing is allocated or retained; the source coefficients and all defaults are unchanged. Reentrant.
 */
const char *numq_vulgar_glyph(uint64_t numerator, uint64_t denominator);

/**
 * @brief Look up the mathematical UTF-8 spelling of one exact decimal script digit.
 * @param digit Decimal digit from zero through nine; other values decline.
 * @param subscript True requests a subscript, false a superscript.
 * @return Borrowed immutable NUL-terminated two- or three-byte glyph, or NULL for an invalid digit.
 * Static storage remains valid for the programme lifetime; no allocation, state or ownership changes occur.
 */
const char *numq_script_glyph(unsigned digit, bool subscript);

/**
 * @brief Copy a canonical fraction into one independently owned allocation.
 * @param value Borrowed rational owner, unchanged and never retained.
 * @return Independent copy released with numq_free(), or NULL with EINVAL for NULL input or ENOMEM.
 * Views of either copy remain valid independently. Concurrent immutable reads are safe.
 */
numq_t *numq_clone(const numq_t *value);

/**
 * @brief Release one private rational owner and all its integer digit storage.
 * @param value Owned rational from this interface, or NULL; never pass a borrowed alias twice.
 * @return Nothing. Every view of the released owner expires. Other owners remain valid.
 */
void numq_free(numq_t *value);

/**
 * @brief Borrow immutable numerator and denominator digits without allocating.
 * @param value Borrowed live rational owner, unchanged and never retained.
 * @param[out] view Required destination; cleared when value is NULL.
 * @return True on success; false for a NULL owner or destination. The view expires when value is
 * released. No owner/control layout is exposed, and independent immutable reads are thread-safe.
 */
bool numq_borrow(const numq_t *value, numq_view_t *view);

/**
 * @brief Check whether a canonical private rational can compact to an integer.
 * @param value Borrowed live owner, unchanged and not retained; NULL is permitted.
 * @return True for a non-NULL owner with denominator one, including canonical zero; false otherwise.
 * No allocation or failure occurs. Concurrent immutable reads are safe.
 */
bool numq_is_integer(const numq_t *value);

/**
 * @brief Inspect the sign of a canonical fraction without allocating.
 * @param value Borrowed rational owner or NULL, unchanged and never retained.
 * @return Minus one, zero or one; zero for NULL. Immutable concurrent reads are safe.
 */
int numq_sign(const numq_t *value);

/**
 * @brief Invert a non-zero canonical fraction without recomputing its GCD.
 * @param value Borrowed rational owner, unchanged and never retained.
 * @return Independent reciprocal released with numq_free(), or NULL with EINVAL for NULL, EDOM
 * for zero or ENOMEM on allocation failure. The denominator remains positive; no views are retained.
 */
numq_t *numq_reciprocal(const numq_t *value);

/**
 * @brief Copy the signed numerator as an independently owned exact integer.
 * @param value Borrowed rational owner, unchanged and never retained.
 * @return Integer released with num_destroy(), or invalid with EINVAL for NULL or allocation failure.
 * The returned integer follows ordinary number temporary-scope rules and outlives the rational owner.
 */
number_t numq_numerator(const numq_t *value);

/**
 * @brief Copy the positive denominator as an independently owned exact integer.
 * @param value Borrowed rational owner, unchanged and never retained.
 * @return Integer released with num_destroy(), or invalid with EINVAL for NULL or allocation failure.
 * The returned integer follows ordinary number temporary-scope rules and outlives the rational owner.
 */
number_t numq_denominator(const numq_t *value);

/**
 * @brief Render a canonical fraction exactly as numerator/denominator decimal text.
 * @param value Borrowed rational owner, unchanged and never retained.
 * @return Independently allocated NUL-terminated text released with free(), or NULL with EINVAL,
 * ENOMEM or EOVERFLOW. An integral fraction omits /1; zero is "0". No precision is lost and no
 * mixed-fraction presentation is applied. Concurrent immutable reads are safe.
 */
char *numq_to_c_string(const numq_t *value);

/**
 * @brief Copy a canonical rational with the requested numerator sign.
 * @param value Borrowed live owner, unchanged and never retained.
 * @param negative Requested sign; zero remains non-negative.
 * @return Independent owner released with numq_free(), or NULL with EINVAL/ENOMEM.
 */
numq_t *numq_copy_sign(const numq_t *value, bool negative);

/**
 * @brief Capture independently borrowed integer parts proved coprime by the caller.
 * @param numerator Live integer, unchanged; a non-zero numerator must be coprime to denominator.
 * @param denominator Live non-zero integer of either sign, unchanged.
 * @return Independent canonical owner released with numq_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Zero normalises to 0/1. This controlled entry skips GCD, never its ownership checks.
 */
numq_t *numq_capture_canonical(number_t numerator, number_t denominator);

/**
 * @brief Capture products of already cross-cancelled fraction components in their final rational allocation.
 * @param parts Four immutable magnitude views in numerator, denominator, numerator, denominator order; unchanged.
 * Denominator factors must be non-zero, and the numerator and denominator products must be coprime.
 * @return Independent canonical owner released with numq_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Zero becomes 0/1. No component owner is created; recursive integer scratch is released before return.
 * Ordinary publication remains the caller's responsibility. Independent calls are reentrant.
 */
numq_t *numq_capture_products(const number_integer_view_t *parts);

/**
 * @brief Square a canonical rational directly without repeating reduction or creating integer owners.
 * @param value Borrowed live canonical rational, unchanged and never retained; either sign is permitted.
 * @return Independent non-negative canonical owner released with numq_free(), or NULL with EINVAL
 * for NULL input and ENOMEM/EOVERFLOW for allocation or size failure. Zero remains canonical 0/1.
 * All borrowed source views stay valid; defaults are unchanged and immutable calls are reentrant.
 */
numq_t *numq_square(const numq_t *value);

/**
 * @brief Cross-cancel canonical fraction factors using proved positive word GCDs, then capture their products.
 * @param parts Four immutable magnitude views in numerator, denominator, numerator, denominator order; unchanged.
 * @param first Exact GCD of the first numerator and second denominator, at least one.
 * @param second Exact GCD of the second numerator and first denominator, at least one.
 * @return Independent canonical owner released with numq_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Denominators must be non-zero. Temporary digit scratch is released before return; no component owner
 * is created or retained. Ordinary publication remains the caller's responsibility; calls are reentrant.
 */
numq_t *numq_capture_word_products(const number_integer_view_t *parts, uint64_t first, uint64_t second);

/**
 * @brief Capture a sum or difference of fractions whose positive denominators have been proved coprime.
 * @param parts Four immutable magnitude views in numerator, positive denominator, numerator, positive denominator order.
 * @param subtract True computes the difference; false computes the sum. No input is changed or retained.
 * @return Independent reduced owner released with numq_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Only the result and any oversized temporary limb workspace allocate. Zero becomes 0/1; no component owners
 * are created or retained. Ordinary publication remains the caller's responsibility; calls are reentrant.
 */
numq_t *numq_capture_coprime_sum(const number_integer_view_t *parts, bool subtract);

/**
 * @brief Sum canonical fractions using a proved positive one-word denominator GCD.
 * @param parts Four immutable magnitude views in numerator, positive denominator, numerator, positive denominator order.
 * @param common Their exact denominator GCD, greater than one; the caller proves this before calling.
 * @param subtract True computes the difference; false computes the sum. Inputs remain unchanged.
 * @return Independent reduced owner released with numq_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Bounded products, exact divisions and final cancellation use borrowed scratch, released before return.
 * No intermediate numerical owner is created or retained; independent calls are reentrant.
 */
numq_t *numq_capture_word_sum(const number_integer_view_t *parts, uint64_t common, bool subtract);

/**
 * @brief Add or subtract fractions whose components fit unsigned 64-bit magnitudes.
 * @param left Borrowed exact real value, unchanged and never retained.
 * @param right Borrowed exact real value, unchanged and never retained.
 * @param subtract True selects left minus right; false selects addition.
 * @param[out] matched Required destination; false means the general-width route is needed.
 * @return Independent owner released with numq_free(), or NULL for an unmatched size or allocation failure.
 * A matched failure retains true in matched. Denominator-GCD reduction uses exact native 128-bit products;
 * a 129-bit sum is captured with its proved carry. Only the canonical result allocates; no input is
 * modified or retained and calls are reentrant.
 */
numq_t *numq_add_short(number_t left, number_t right, bool subtract, bool *matched);

/**
 * @brief Multiply or divide fractions whose components fit unsigned 64-bit magnitudes.
 * @param left Borrowed exact real value, unchanged and never retained.
 * @param right Borrowed exact real value, unchanged and never retained.
 * @param divide True selects left divided by right; false selects multiplication.
 * @param[out] matched Required destination; false means the general-width route is needed.
 * @return Independent owner released with numq_free(), or NULL for unmatched size, a zero divisor (EDOM)
 * or allocation failure. A matched failure retains true in matched. Narrow inputs reduce one exact product;
 * larger components cancel cross factors before multiplying. Only the canonical result allocates.
 * No input is modified or retained; calls are reentrant.
 */
numq_t *numq_mul_short(number_t left, number_t right, bool divide, bool *matched);

/**
 * @brief Publish an owned rational with ordinary numeric scope tracking and integer compaction.
 * @param value Consumed rational owner or NULL; denominator one compacts to integer storage.
 * @return Owning number value released with num_destroy(), or invalid on allocation/tracking failure.
 */
number_t num_rational_publish(numq_t *value);

/**
 * @brief Compare exact integer/rational values without narrowing their precision.
 * @param left Borrowed live exact real value, unchanged.
 * @param right Borrowed live exact real value, unchanged.
 * @param[out] order Required destination for minus one, zero or one, unchanged on failure.
 * @return True on success; false with EINVAL/ENOMEM/EOVERFLOW, retaining all input ownership.
 */
bool num_rational_compare(number_t left, number_t right, int *order);

/**
 * @brief Raise an exact integer or rational to an arbitrary signed integer power.
 * @param base Borrowed exact real input, unchanged.
 * @param exponent Borrowed signed integer, unchanged.
 * @return Owned exact result released with num_destroy(), or invalid with EDOM for zero to a negative
 * power or a non-integer exponent, or allocation/range failure. No input ownership is consumed.
 */
number_t num_rational_power(number_t base, number_t exponent);

/**
 * @brief Convert a non-integral rational to correctly rounded binary64.
 * @param value Borrowed live rational, unchanged.
 * @param exponent Optional output for a frexp-style exponent; NULL requests the ordinary binary64 value.
 * @return Rounded value or normalised mantissa, signed zero/overflow as appropriate; NaN with errno
 * on allocation/range failure. No precision is lost before the final binary64 rounding.
 */
double num_rational_double(number_t value, long *exponent);
