/**
 * @file numz_root.h
 * @brief Private exact square/nth roots and bounded odd-root modular lifting.
 *
 * Integer implementations and their differential tests share scalar declarations only.
 * The x86-64 backend uses a hardware approximation followed by exact integer checks;
 * the portable backend uses integer Newton refinement. Odd-root residues reject
 * impossible bounded perfect powers, with separate exact-power verification.
 * Ordinary nth roots share checked word frames for exact Newton refinement and
 * optional remainders or inexactness witnesses, avoiding intermediate owning values.
 * Public callers use num_isqrt(), num_iroot() and num_is_power().
 */
#pragma once
#if !defined(MARS_NUMZ_ROOT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_ROOT_INTERNAL_ACCESS immediately before including numz_root.h"
#endif

#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>

/** @brief Automatic-storage threshold of the borrowed root kernel; wider spans use checked scratch. */
enum {
    /** @brief Maximum allocation-free input length, below the recursive product crossover. */
    NUMZ_ROOT_BOUNDED_WORDS = 15
};

/**
 * @brief Compute an exact integer nth root with an optional remainder and inexactness witness.
 * @param input Borrowed normalised magnitude, unchanged; NULL is permitted only when count is zero.
 * @param count Significant input words; lengths through NUMZ_ROOT_BOUNDED_WORDS allocate no scratch.
 * @param degree Root degree, at least three; degrees exceeding the input's bit length are supported.
 * @param root Disjoint writable span of at least max(count,1) words; receives the normalised floor root.
 * @param remainder Optional disjoint count-word remainder span; NULL omits remainder computation.
 * @param remainder_count Required when remainder is non-NULL; receives its significant length.
 * May be NULL when remainder is NULL; otherwise receives zero for an omitted remainder.
 * @param[out] inexact Optional destination, true exactly when input is not the root's exact power.
 * @return Significant root length, or SIZE_MAX with ENOMEM/EOVERFLOW on scratch failure. Empty input
 * yields zero. All spans must be mutually disjoint. Small spans cannot fail under these preconditions.
 * Dynamic scratch is released before return and no state is retained. A floating estimate is only a seed;
 * exact integer division proves the result in every floating rounding mode. Calls are reentrant.
 */
size_t numz_root_words(const uint64_t *input, size_t count, unsigned long degree,
                        uint64_t *root, uint64_t *remainder, size_t *remainder_count, bool *inexact);

/**
 * @brief Round a non-negative cube root after discarding a fixed number of low binary digits.
 * @param input Borrowed normalised magnitude, unchanged; NULL is permitted only for zero count.
 * @param count Significant input words, checked for workspace overflow by the implementation.
 * @param discarded Number of low root bits removed, from two through 63, established by the caller.
 * @param source_tail Whether a non-zero fraction below one input unit was discarded from input.
 * @param[out] root Disjoint writable max(count,1)-word span, receiving the nearest-even integer to
 * cuberoot(input+tail)/2^discarded. The unspecified tail lies strictly between zero and one when present.
 * @return Significant rounded length, zero for zero input, or SIZE_MAX with ENOMEM/EOVERFLOW.
 * A proved prefix enclosure can settle rounding without forming the full exact root. Ambiguous
 * boundaries retain exact correction and remainder decisions. No input or scratch address escapes;
 * dynamic workspace is released, and independent calls preserve the floating environment and are reentrant.
 */
size_t numz_cube_root_rounded_words(const uint64_t *input, size_t count, unsigned discarded,
                                    bool source_tail, uint64_t *root);

/**
 * @brief Round a non-negative integer-order root directly to a coarser binary grid.
 * @param input Borrowed normalised magnitude, unchanged; NULL is permitted only for zero count.
 * @param count Significant input words, checked for scratch-size overflow.
 * @param degree Root order, at least three; orders exceeding the input's bit length are supported.
 * @param discarded Low root bits removed, from two through 63, established by the caller.
 * @param source_tail Whether the exact input has a positive fractional tail below one integer unit.
 * @param[out] root Disjoint writable max(count,1)-word span receiving the nearest-even rounded root
 * divided by 2^discarded; only the returned significant span is initialised.
 * @return Significant result length, zero for rounded zero, or SIZE_MAX with ENOMEM/EOVERFLOW.
 * A proved Newton interval may settle rounding before an exact remainder is needed. Ambiguous
 * midpoints retain complete integer correction. No borrowed storage escapes, scratch is released,
 * and independent immutable calls preserve the host rounding mode and are reentrant.
 */
size_t numz_root_rounded_words(const uint64_t *input, size_t count, unsigned long degree,
                               unsigned discarded, bool source_tail, uint64_t *root);

/**
 * @brief Recover the unique odd root of an odd word modulo 2^64.
 * @param value Odd low word of the borrowed integer magnitude, passed by value.
 * @param degree Odd degree, at least three; every representable odd degree is supported.
 * @return Unique odd word r such that r^degree equals value modulo 2^64.
 * This modular equality does not prove an integer perfect power. The caller must
 * bound the integer root and verify its complete power before accepting it.
 * Allocates nothing, cannot fail for valid inputs and retains no state; reentrant.
 */
uint64_t numz_root_odd_word(uint64_t value, unsigned long degree);

/**
 * @brief Compute the exact floor square root of an unsigned word, including zero.
 * @param value Input magnitude, copied by value without retained storage.
 * @return Exact unsigned floor root; no allocation or failure. Independent calls are thread-safe.
 * The assembly backend accepts every IEEE rounding direction without changing the rounding mode;
 * its approximation may set floating-point status flags, but never determines the unchecked result.
 */
uint64_t numz_isqrt_word(uint64_t value);

/**
 * @brief Compute the exact floor square root of an unsigned two-word magnitude.
 * @param low Least-significant word.
 * @param high Most-significant word, including zero.
 * @return Exact unsigned root, which always fits one word; no allocation or failure.
 * Inputs are not retained; threading and floating-environment behaviour match numz_isqrt_word().
 */
uint64_t numz_isqrt_pair(uint64_t low, uint64_t high);

/**
 * @brief Compute a normalised four-word magnitude's exact root and optional remainder.
 * @param input Borrowed four-word least-significant-first magnitude; input[3] must be at least 2^62.
 * @param root Output span of two words, permitted to exactly alias input.
 * @param remainder Optional output span of three words, disjoint from root; NULL omits remainder storage.
 * @return Nothing; no allocation, failure or retained state for valid spans. All input words
 * are read before any output is written. Independent spans are thread-safe.
 */
void numz_isqrt_quad(const uint64_t *input, uint64_t *root, uint64_t *remainder);

/**
 * @brief Compute a normalised eight-word magnitude's exact root and optional remainder.
 * @param input Borrowed eight-word least-significant-first magnitude; input[7] must be at least 2^62.
 * @param root Output span of four words, permitted to exactly alias input.
 * @param remainder Optional output span of five words, disjoint from root; NULL omits remainder storage.
 * @return Nothing; no allocation or failure for valid spans. All borrowed inputs are consumed
 * before outputs are published. Independent spans are thread-safe; no state is retained.
 */
void numz_isqrt_oct(const uint64_t *input, uint64_t *root, uint64_t *remainder);

/**
 * @brief Bound borrowed scratch storage for recursive normalised integer roots.
 * @param count Even input length, at least two words; unequal half blocks need no power-of-two padding.
 * @return Required word count, zero for native base cases, or SIZE_MAX for invalid lengths or overflow.
 * No allocation or retained state; independent calls are reentrant.
 */
size_t numz_root_workspace_words(size_t count);

/** @brief Maximum radicand word count covered by the maintained exact workspace lookup. */
enum { NUMZ_ROOT_WORKSPACE_LIMIT = 256 };

/**
 * @brief Derive recursive root scratch requirements directly from the current arithmetic planners.
 * @param count Even input length of at least two words; no numerical data is inspected.
 * @return Required scratch words, zero for native base cases, or SIZE_MAX for invalid lengths or overflow.
 * The owning generator and configuration checks use this uncached derivation to maintain and verify
 * the finite lookup. Ordinary root callers use numz_root_workspace_words(). Nothing is allocated,
 * retained or modified; independent calls are reentrant and leave the floating environment unchanged.
 */
size_t numz_root_workspace_general_words(size_t count);

/**
 * @brief Compute a normalised even word span's exact floor root and optional remainder.
 * @param input Borrowed count-word magnitude, with input[count-1] at least 2^62.
 * @param count Even word count, at least two; the high root block may be one word longer than the low block.
 * @param root Disjoint writable span of count/2 words, all initialised by the call.
 * @param remainder Optional disjoint writable span of count/2+1 words; NULL omits persistent remainder output.
 * @param workspace Disjoint borrowed scratch of numz_root_workspace_words(count) words; NULL for base cases.
 * @return Nothing; no allocation or failure for valid spans. No input or scratch storage is retained.
 * The caller checks workspace bounds before reserving memory. Independent spans are thread-safe.
 */
void numz_isqrt_recursive(const uint64_t *input, size_t count, uint64_t *root,
                           uint64_t *remainder, uint64_t *workspace);

/**
 * @brief Compute an exact floor square-root prefix, discarding one low root word.
 * @param input Borrowed normalised count-word magnitude, with input[count-1] at least 2^62.
 * @param count Even input length, at least four, checked by the caller before reserving workspace.
 * @param[out] root Disjoint writable count/2-word span, receiving floor(sqrt(input)/2^64).
 * @param workspace Disjoint borrowed scratch of count/2+1+numz_root_workspace_words(count) words.
 * @return Significant prefix length. No allocation, failure or retained state for valid spans.
 * A bounded upper candidate settles ordinary prefixes; ambiguous boundaries receive exact correction.
 * Adding two low zero input words therefore gives the original integer's exact floor root.
 * Independent spans are reentrant; neither floating-point estimates nor tolerances determine the result.
 */
size_t numz_isqrt_floor_prefix(const uint64_t *input, size_t count, uint64_t *root, uint64_t *workspace);
