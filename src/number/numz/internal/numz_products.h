/**
 * @file numz_products.h
 * @brief Private exact powers, factorials and balanced factor-product interfaces.
 *
 * The integer owner supplies two disjoint result buffers and reusable multiply
 * workspace. Powers and factorial/binomial product trees share these borrowed-span
 * contracts and leave persistent result construction to the integer owner.
 * Applications use the ordinary number-t.h arithmetic functions.
 */
#pragma once
#if !defined(MARS_NUMZ_PRODUCTS_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_PRODUCTS_INTERNAL_ACCESS immediately before this header"
#endif

#include <stddef.h>
#include <stdint.h>

#include "number-t.h"

/**
 * @brief Compute an unsigned power into the final buffer using alternating scratch.
 * @param[out] output Disjoint capacity-word result storage; borrowed for this call.
 * @param[in] base Normalised non-zero magnitude, unchanged and not retained.
 * @param count Positive readable base length in words.
 * @param exponent Exponent greater than two.
 * @param[in,out] temporary Disjoint capacity-word intermediate buffer.
 * @param[in,out] workspace Disjoint scratch sufficient for both multiply/square queries at capacity words.
 * @return Normalised positive result length. The owner must bound capacity by
 * ceil(bit_length(base) * exponent / 64) + 1, including raw products' leading zero word.
 * No allocation or failure path exists with valid spans; independent calls are reentrant.
 */
size_t numz_power_words(uint64_t *output, const uint64_t *base, size_t count, unsigned long exponent,
                         uint64_t *temporary, uint64_t *workspace);

/**
 * @brief Borrow valid integer operands and materialise only the final exact power.
 * @param base Borrowed live integer, unchanged and not retained.
 * @param exponent Borrowed non-negative integer, unchanged and not retained.
 * @return Independently owned result, released with num_destroy(), or invalid on
 * allocation or size failure. Exponents whose non-unit result cannot fit addressable
 * memory set EOVERFLOW. Ordinary temporary-scope ownership applies; calls are reentrant.
 */
number_t numz_power_owned(number_t base, number_t exponent);

/**
 * @brief Raise a valid borrowed integer to an already decoded non-negative exponent.
 * @param base Borrowed live integer, unchanged and not retained; the caller validates its handle.
 * @param exponent Native non-negative exponent, with zero yielding one, including for zero base.
 * @return Independently owned exact result released with num_destroy(), or invalid
 * on allocation/size failure. Size overflow sets EOVERFLOW; independent calls are reentrant.
 * This is the common implementation for both public power entry points, not another public API.
 */
number_t numz_power_unsigned_owned(number_t base, unsigned long exponent);

/**
 * @brief Compute a non-negative factorial with one final owner and borrowed product-tree scratch.
 * @param n Non-negative index; zero and one yield one.
 * @return Independent exact integer released with num_destroy(), or invalid on allocation/size
 * failure (errno ENOMEM/EOVERFLOW). Ordinary temporary-scope ownership applies; calls are reentrant.
 */
number_t numz_factorial_owned(unsigned long n);

/**
 * @brief Form an even double factorial with one final owner and one combined binary shift.
 * @param n Non-negative even index, validated by the caller; zero gives one. Odd indices are unsupported.
 * @return Independent exact result released with num_destroy(), or invalid on allocation or checked-size failure
 * (errno ENOMEM/EOVERFLOW). Primitive results require no heap owner. Ordinary temporary-scope ownership applies;
 * all scratch is local or released before return, and independent calls are reentrant.
 */
number_t numz_even_double_factorial_owned(unsigned long n);

/**
 * @brief Fill a borrowed output with the balanced product n! times a power of two.
 * @param[out] output Disjoint storage for ceil((n * bit_width(n) + extra_twos) / 64) + 1 words, borrowed for this call.
 * @param n Index at least two.
 * @param extra_twos Non-negative additional binary exponent; zero gives the ordinary factorial.
 * @param[in,out] workspace Disjoint scratch of numz_binomial_storage_words(1, n - 1) words.
 * @return Normalised positive result length. All sizes must be checked by the caller; no allocation,
 * retained state or failure path exists with valid spans. Independent calls are reentrant.
 */
size_t numz_factorial_words(uint64_t *output, unsigned long n, unsigned long extra_twos, uint64_t *workspace);

/**
 * @brief Multiply a non-empty list of positive packed factors through one borrowed-span tree.
 * @param output Disjoint result storage for count words, never retained.
 * @param factors Borrowed positive word factors, readable for count entries; unchanged.
 * @param count Positive factor count, checked for storage-size overflow by the caller.
 * @param workspace Disjoint scratch of numz_binomial_storage_words(1,count) words.
 * @return Normalised positive result length, at most count; no allocation or failure path occurs
 * for valid spans. The inputs and outputs must be disjoint; independent calls are reentrant.
 */
size_t numz_factor_product_words(uint64_t *output, const uint64_t *factors, size_t count, uint64_t *workspace);

/**
 * @brief Bound reusable scratch for a balanced binomial numerator, factorial and final division.
 * @param upper_count Positive normalised upper-argument word length.
 * @param terms Positive reduced lower argument, no greater than the upper argument.
 * @return Sufficient scratch words, or SIZE_MAX for invalid sizes or byte-size overflow.
 * No allocation or retained state; independent calls are thread-safe.
 */
size_t numz_binomial_storage_words(size_t upper_count, unsigned long terms);

/**
 * @brief Compute a positive binomial coefficient with balanced products and one final division.
 * @param[out] output Disjoint storage for upper_count * terms words, borrowed for the call.
 * @param[in] upper Borrowed positive normalised upper argument, at least terms.
 * @param upper_count Readable upper-argument word length, positive.
 * @param terms Positive lower argument after symmetry reduction.
 * @param[in,out] workspace Disjoint scratch of numz_binomial_storage_words(upper_count, terms) words.
 * @return Normalised positive result length. Preconditions and sufficient spans are required;
 * no allocation, retained state or ordinary failure path exists. Independent calls are reentrant.
 */
size_t numz_binomial_words(uint64_t *output, const uint64_t *upper, size_t upper_count,
                            unsigned long terms, uint64_t *workspace);

/**
 * @brief Borrow any live integer upper argument and publish its exact generalised binomial coefficient.
 * @param upper Borrowed valid integer, not consumed or changed.
 * @param lower Borrowed valid lower argument, not consumed or changed. Negative values return zero.
 * @return Independent owning integer released with num_destroy(), or invalid on allocation/size failure.
 * Negative upper arguments preserve the exact alternating sign. No input or scratch storage is retained;
 * independent calls are thread-safe. Allocation errors set errno; size overflow sets EOVERFLOW.
 */
number_t numz_binomial_owned(number_t upper, number_t lower);
