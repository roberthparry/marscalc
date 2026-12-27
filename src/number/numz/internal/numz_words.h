/**
 * @file numz_words.h
 * @brief Private declaration interface for interchangeable integer word kernels.
 *
 * The integer implementation and its backend tests share these declarations. The
 * selected backend owns the implementation; this interface exposes no number or
 * numz storage layout. Application callers should use number-t.h. Private
 * consumers explicitly enable this declaration interface at each direct include.
 */
#pragma once

#if !defined(MARS_NUMZ_WORDS_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_WORDS_INTERNAL_ACCESS immediately before including numz_words.h"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/**
 * @brief Form floor((left+right)/2) across two unsigned fixed-width spans.
 * @param[out] output Borrowed count-word destination; may equal either or both inputs exactly.
 * @param[in] left Borrowed count-word first operand, including any leading zeros.
 * @param[in] right Borrowed count-word second operand; retained unchanged unless exactly aliased.
 * @param count Readable/writable word count; zero permits NULL pointers and performs no memory access.
 * @return Discarded low bit, zero or one. The full addition carry is included in the quotient's high bit.
 * No allocation, failure or retained state. Partial overlaps are unsupported; independent spans are reentrant.
 */
uint64_t numz_words_add_halve(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count);

/**
 * @brief Form floor(((left-right) modulo 2^(64*count))/2) across unsigned fixed-width spans.
 * @param[out] output Borrowed count-word destination; may equal either or both inputs exactly.
 * @param[in] left Borrowed count-word minuend, including any leading zeros.
 * @param[in] right Borrowed count-word subtrahend; unchanged unless exactly aliased.
 * @param count Readable/writable word count; zero permits NULL pointers and performs no memory access.
 * @return Discarded low bit plus twice the final subtraction borrow; zero denotes an exact non-negative half.
 * No allocation, failure or retained state. Partial overlaps are unsupported; independent spans are reentrant.
 */
uint64_t numz_words_sub_halve(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count);

/**
 * @brief Form a fixed-width unsigned sum and difference from the same original operands.
 * @param[in,out] left Borrowed count-word first operand, overwritten by (left+right) modulo 2^(64*count).
 * @param[in] right Borrowed count-word second operand; may equal left or difference exactly.
 * @param[out] difference Borrowed count-word destination for (left-right) modulo 2^(64*count), disjoint from left.
 * @param count Readable/writable span length; zero permits NULL pointers and performs no memory access.
 * @return Addition carry plus twice the subtraction borrow, each zero or one.
 * Inputs may contain leading zeros. Partial overlaps are unsupported. No allocation, failure or retained state;
 * independent destinations are reentrant. An exactly aliased right operand changes with its destination.
 */
uint64_t numz_words_butterfly(uint64_t *left, const uint64_t *right, uint64_t *difference, size_t count);

/**
 * @brief Form zero minus a fixed-width word span and an incoming subtraction borrow.
 * @param[out] output Required count-word destination; NULL is permitted when count is zero.
 * @param[in] input Borrowed least-significant-first count-word span; may equal output exactly.
 * @param count Number of words, including any leading zeros; zero performs no memory access.
 * @param borrow Incoming subtraction borrow, required to be zero or one.
 * @return Outgoing borrow, zero or one; for an empty span, returns the incoming borrow unchanged.
 * Arithmetic is modulo 2^(64*count). Partial overlaps are unsupported; no storage is retained,
 * allocated or released, and no failure path exists. Independent buffers may be processed concurrently.
 */
uint64_t numz_words_negate(uint64_t *output, const uint64_t *input, size_t count, uint64_t borrow);

/**
 * @brief Add one to a normalised non-zero magnitude without an auxiliary operand span.
 * @param[out] output Required count-word destination plus one extra word if a full carry is possible;
 * may equal input exactly. A proved impossible carry needs no extra writable word.
 * @param[in] input Borrowed normalised least-significant-first magnitude, unchanged unless exactly aliased.
 * @param count Positive significant input length; count+1 must be representable and addressable.
 * @return Significant result length, either count or count+1. The extra output word is written only on carry.
 * No allocation, retained storage or failure path exists for valid arguments. Partial overlaps are unsupported;
 * independent spans may be processed concurrently.
 */
size_t numz_words_increment(uint64_t *output, const uint64_t *input, size_t count);

/**
 * @brief Subtract one from a normalised non-zero magnitude without an auxiliary operand span.
 * @param[out] output Required count-word destination; may equal input exactly.
 * @param[in] input Borrowed normalised least-significant-first magnitude, unchanged unless exactly aliased.
 * @param count Positive significant input length, including a one-word magnitude of one.
 * @return Significant result length, either count or count-1; decrementing one returns zero.
 * No allocation, retained storage or failure path exists for valid arguments. Partial overlaps are unsupported;
 * independent spans may be processed concurrently.
 */
size_t numz_words_decrement(uint64_t *output, const uint64_t *input, size_t count);

/**
 * @brief Immutable inverses modulo 256 for odd byte values, indexed by (odd & 255) / 2.
 * Each of the 128 slots is used. Three Newton refinements extend a seed to an
 * exact inverse modulo 2^64. Shared by native and portable kernels; no ownership,
 * initialisation, failure or mutable state exists, and concurrent reads are safe.
 */
extern const uint8_t numz_odd_inverse_bytes[128];

/** @brief Scalar results of unsigned word division; no storage is owned or retained. */
typedef struct {
    /** @brief Significant quotient words written to the caller's quotient span. */
    size_t quotient_count;
    /** @brief Unsigned remainder, strictly below the non-zero divisor. */
    uint64_t remainder;
} numz_word_division_t;

/** @brief Borrowed numerical parameters for exact two-digit reciprocal reduction; no storage is owned. */
typedef struct {
    /** @brief Normalised non-zero divisor with its high bit set. */
    uint64_t divisor;
    /** @brief Middle digit of floor((B^3-1)/divisor), where B=2^64 and the high digit is one. */
    uint64_t inverse_high;
    /** @brief Low digit of the same exact reciprocal. */
    uint64_t inverse_low;
    /** @brief Original divisor's normalisation shift, from zero through 63. */
    uint64_t shift;
} numz_word_reciprocal_t;

/**
 * @brief Reduce a borrowed magnitude using a previously prepared exact word reciprocal.
 * @param input Least-significant-first digits, readable for count entries; NULL only for zero count.
 * @param count Readable word count, including any leading zeroes.
 * @param reciprocal Normalised divisor and exact three-word reciprocal, prepared as for pair division.
 * @return Ordinary remainder modulo divisor>>shift; requires a positive original divisor. No allocation,
 * mutation or retained storage occurs. Independent calls and shared immutable descriptors are thread-safe.
 */
uint64_t numz_remainder_prepared_words(const uint64_t *input, size_t count,
                                      const numz_word_reciprocal_t *reciprocal);

/** @brief Fail compilation if the four-word descriptor's native assembly hand-off layout changes. */
_Static_assert(sizeof(numz_word_reciprocal_t) == 32 && offsetof(numz_word_reciprocal_t, divisor) == 0 &&
               offsetof(numz_word_reciprocal_t, inverse_high) == 8 &&
               offsetof(numz_word_reciprocal_t, inverse_low) == 16 &&
               offsetof(numz_word_reciprocal_t, shift) == 24, "native word-reciprocal descriptor layout");

/**
 * @brief Reduce an even unread span with caller-prepared exact reciprocal parameters.
 * @param[in,out] output Storage for count quotient words, with consumed high digits already initialised.
 * @param[in] input Borrowed unread least-significant-first original words; may equal output exactly.
 * @param count Original normalised dividend length, at least remaining_count.
 * @param remaining_count Even number of unread words; zero permits NULL input.
 * @param prefix Remainder of consumed original digits, below the original divisor.
 * @param[in] reciprocal Borrowed immutable, correctly prepared normalised divisor, reciprocal and shift.
 * @return Normalised quotient length and original unnormalised remainder; no failure path exists.
 * @note No allocation or retained storage. The descriptor must remain valid throughout the call. Partial
 * overlaps are unsupported. The full quotient of the normalised dividend has at most one leading zero word.
 * Empty original input permits NULL output. Independent spans and immutable descriptors allow concurrent calls.
 */
numz_word_division_t numz_divide_prepared_pairs(uint64_t *output, const uint64_t *input, size_t count,
                                               size_t remaining_count, uint64_t prefix,
                                               const numz_word_reciprocal_t *reciprocal);

/**
 * @brief Divide a normalised unsigned magnitude by one non-zero word.
 * @param[out] output Storage for count quotient words; may equal input exactly, but must not partially overlap it.
 * @param[in] input Borrowed least-significant-first magnitude with a non-zero top word when count is non-zero.
 * @param count Input length; zero permits NULL input and output and returns two zero results.
 * @param divisor Non-zero unsigned word; the caller checks this precondition.
 * @return Normalised quotient length, either count or count - 1 for non-empty input, and its unsigned remainder.
 * The caller publishes the returned remainder only after this function has consumed all input words.
 * @note No allocation, retained state or failure path; independent buffers may be processed concurrently.
 */
numz_word_division_t numz_words_div_word(uint64_t *output, const uint64_t *input, size_t count, uint64_t divisor);

/**
 * @brief Divide two digits per reduction using a wider exact reciprocal.
 * @param[in,out] output Storage for count quotient words, possibly equal to input exactly; partial overlap is unsupported.
 * @param[in] input Borrowed original low remaining_count words, least-significant first.
 * @param count Original normalised dividend length, at least remaining_count.
 * @param divisor Non-zero unsigned divisor.
 * @param remaining_count Number of unread input words; every consumed high quotient digit is already written.
 * @param prefix Remainder of the consumed prefix, strictly below divisor; zero if no prefix was consumed.
 * @return Normalised quotient length and unsigned remainder; empty input with zero prefix returns two zeros.
 * @note The full quotient has at most one leading zero word. No allocation, retained state or failure
 * path exists. No unread input word is overwritten before it is consumed; independent spans permit concurrent calls.
 */
numz_word_division_t numz_divide_word_pairs(uint64_t *output, const uint64_t *input, size_t count,
                                           uint64_t divisor, size_t remaining_count, uint64_t prefix);

/**
 * @brief Double a borrowed word span, loading each input word once.
 * @param[out] output Storage for count low result words; may equal input exactly.
 * @param[in] input Borrowed least-significant-first words; normalisation is not required.
 * @param count Word count; zero permits NULL pointers and performs no accesses.
 * @return High carry, either zero or one; zero for empty input. No extra output word is written.
 * @note Partial overlaps are unsupported. There is no allocation, retained storage or failure path;
 * independent buffers permit concurrent calls.
 */
uint64_t numz_words_double(uint64_t *output, const uint64_t *input, size_t count);

/**
 * @brief Double a normalised magnitude and publish its complete normalised length.
 * @param[out] output Storage for count + 1 words; may equal input exactly.
 * @param[in] input Borrowed normalised least-significant-first words.
 * @param count Input length; zero permits NULL pointers and performs no accesses.
 * @return Result length, count or count + 1 for non-empty input, or zero for empty input.
 * @note The extra word is written only when needed for a carry. Partial overlaps are unsupported;
 * there is no allocation, retained storage or failure path. Independent buffers allow concurrent calls.
 */
size_t numz_words_double_magnitude(uint64_t *output, const uint64_t *input, size_t count);

/**
 * @brief Square a word span, evaluating each off-diagonal product once.
 * @param[out] output Storage for exactly 2*count words; may equal input exactly when count is at most nine.
 * @param[in] input Borrowed least-significant-first words; leading zero words are permitted.
 * @param count Input word count; zero permits NULL spans and performs no accesses.
 * @return Highest product word, including zero when the full span has a leading zero; zero for empty input.
 * @note Every output word is initialised. No allocation, retained storage or failure path exists.
 * Larger outputs must be disjoint from input. Independent buffers may be processed concurrently;
 * partial overlaps are unsupported.
 */
uint64_t numz_words_square(uint64_t *output, const uint64_t *input, size_t count);

/**
 * @brief Square exactly four words through the fixed-size kernel, without repeating length dispatch.
 * @param[out] output Storage for eight words, all initialised; may equal input exactly.
 * @param[in] input Borrowed least-significant-first span of four words, including possible leading zeroes.
 * @return Highest product word, including zero when the eight-word result has a leading zero.
 * No allocation, retained state or failure occurs; NULL pointers and partial overlaps are unsupported.
 * Independent spans may be processed concurrently.
 */
uint64_t numz_words_square_four(uint64_t *output, const uint64_t *input);

/**
 * @brief Copy complete words without allocating or changing their representation.
 * @param[out] output Storage for count words; may equal input exactly.
 * @param[in] input Borrowed source containing count words; partial overlaps are unsupported.
 * @param count Word count; zero permits NULL pointers and performs no memory accesses.
 * @return Always true, allowing the owning value-copy API to tail-call the kernel after reserving storage.
 * @note No storage is retained. Independent buffers may be processed concurrently.
 */
bool numz_words_copy(uint64_t *output, const uint64_t *input, size_t count);

/**
 * @brief Multiply unsigned word spans and return the most-significant product word.
 * @param[out] output Storage for left_count + right_count words; all those words are written for non-empty inputs.
 * @param[in] left Borrowed least-significant-first words; leading zero words are permitted.
 * @param left_count Left word count, at least right_count when both counts are non-zero.
 * @param[in] right Borrowed least-significant-first words; leading zero words and exact equality with left are permitted.
 * @param right_count Right word count. Either count being zero permits NULL pointers and performs no memory accesses.
 * @return Word at output[left_count + right_count - 1], or zero for an empty input; there is no failure path.
 * For non-empty normalised operands, the product length is left_count + right_count minus one if this word is zero.
 * @note output must not overlap either input, except that exact aliases are permitted when right_count is at most three
 * or when both counts are four.
 * Partial overlaps are unsupported. No storage is retained; independent buffers may be processed concurrently.
 */
uint64_t numz_words_mul(uint64_t *output, const uint64_t *left, size_t left_count,
                        const uint64_t *right, size_t right_count);

/**
 * @brief Multiply by a two-word magnitude and publish the normalised product length.
 * @param[out] output Storage for left_count + 2 words; may equal either input exactly.
 * @param[in] left Borrowed least-significant-first normalised magnitude.
 * @param left_count Left length, at least two when non-zero; zero permits NULL pointers and performs no accesses.
 * @param[in] right Borrowed normalised magnitude of exactly two words; may equal left when left_count is two.
 * @param[out] used_count Normalised product length; must be disjoint from all word spans. May be NULL for empty input,
 * which leaves it untouched. The pointer is borrowed only for this call.
 * @return Always true, permitting the owning value operation to tail-call this allocation-free kernel.
 * @note Partial overlaps are unsupported. No storage is retained; independent spans may be processed concurrently.
 */
bool numz_words_mul_two(uint64_t *output, const uint64_t *left, size_t left_count,
                        const uint64_t *right, size_t *used_count);

/**
 * @brief Multiply a normalised magnitude by a normalised three-word magnitude.
 * @param[out] output Storage for left_count + 3 words; may equal either input exactly.
 * @param[in] left Borrowed least-significant-first normalised magnitude.
 * @param left_count Left length, at least three when non-zero; zero permits NULL pointers without memory accesses.
 * @param[in] right Borrowed normalised magnitude of exactly three words; may equal left when left_count is three.
 * @return Most-significant output word, or zero for an empty input. No allocation or failure path exists.
 * @note Partial overlaps are unsupported. No storage is retained; independent spans may be processed concurrently.
 */
uint64_t numz_words_mul_three(uint64_t *output, const uint64_t *left, size_t left_count, const uint64_t *right);

/**
 * @brief Multiply two normalised four-word magnitudes without allocating scratch storage.
 * @param[out] output Writable storage for eight words; may equal either input exactly.
 * @param[in] left Borrowed least-significant-first normalised magnitude of exactly four words.
 * @param[in] right Borrowed normalised magnitude of exactly four words; may equal left exactly.
 * @return Most-significant output word. There is no allocation or failure path; NULL pointers are unsupported.
 * @note Partial overlaps are unsupported. No storage is retained; independent spans may be processed concurrently.
 */
uint64_t numz_words_mul_four(uint64_t *output, const uint64_t *left, const uint64_t *right);

/**
 * @brief Multiply two unsigned two-word spans using a complete fixed-size product.
 * @param[out] output Writable storage for four words; may equal either input exactly.
 * @param[in] left Borrowed least-significant-first two-word span, permitting leading or complete zero words.
 * @param[in] right Borrowed two-word span with either word allowed to be zero; may equal left exactly.
 * @return Most-significant output word. No allocation or failure path exists; NULL pointers are unsupported.
 * @note Partial overlaps are unsupported. No storage is retained; independent spans may be processed concurrently.
 */
uint64_t numz_words_mul_pair(uint64_t *output, const uint64_t *left, const uint64_t *right);

/**
 * @brief Multiply a word span by one word, returning and storing the final high word.
 * @param[out] output Storage for count + 1 words when count is non-zero; may equal input exactly.
 * @param[in] input Borrowed least-significant-first words; partial overlaps are unsupported.
 * @param count Input word count; zero permits NULL pointers and performs no memory accesses.
 * @param multiplier Unsigned multiplier, including zero.
 * @return Final carry word, also written at output[count], or zero for an empty input. There is no failure path.
 * @note No storage is retained; independent spans may be processed concurrently.
 */
uint64_t numz_words_mul_word(uint64_t *output, const uint64_t *input, size_t count, uint64_t multiplier);

/**
 * @brief Add equal-length unsigned magnitudes with an initial carry of zero.
 * @param[out] output Storage for count least-significant-first words.
 * @param[in] left Borrowed left magnitude containing count words.
 * @param[in] right Borrowed right magnitude containing count words.
 * @param count Word count; zero permits NULL pointers and performs no memory accesses.
 * @return Final carry, either zero or one; there is no allocation or failure path.
 * @note output may equal either input exactly; partial overlaps are unsupported.
 * No storage is retained. Independent buffers may be processed concurrently.
 */
uint64_t numz_words_add(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count);

/**
 * @brief Subtract equal-length unsigned magnitudes with an initial borrow of zero.
 * @param[out] output Storage for count least-significant-first result words, modulo 2^(64*count).
 * @param[in] left Borrowed left magnitude containing count words.
 * @param[in] right Borrowed right magnitude containing count words.
 * @param count Word count; zero permits NULL pointers and performs no memory accesses.
 * @return Final borrow, either zero or one; there is no allocation or failure path.
 * @note output may equal either input exactly; partial overlaps are unsupported.
 * No storage is retained. Independent buffers may be processed concurrently.
 */
uint64_t numz_words_sub(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count);

/**
 * @brief Subtract one fixed-width span directly from another, returning the final borrow.
 * @param[in,out] value Writable count-word minuend, replaced by the difference modulo 2^(64*count).
 * @param[in] right Borrowed count-word subtrahend; may equal value exactly, otherwise must be disjoint.
 * @param count Fixed span length; leading zeros are permitted and zero permits both pointers to be NULL.
 * @return Zero or one for the final unsigned borrow. No normalisation, allocation, failure or retained state
 * occurs. Partial overlaps are unsupported; independent output spans may be processed concurrently.
 * Exact in-place callers avoid a redundant source/destination pair and share the selected word backend.
 */
uint64_t numz_words_sub_inplace(uint64_t *value, const uint64_t *right, size_t count);

/**
 * @brief Subtract twice a borrowed magnitude from a fixed-width value in one traversal.
 * @param[in,out] value Writable count-word value, replaced modulo 2^(64*count).
 * @param[in] right Borrowed count-word magnitude; may equal value exactly, otherwise must be disjoint.
 * @param count Fixed word count; zero permits NULL spans and performs no accesses.
 * @return Combined outgoing shift carry and subtraction borrow, from zero through two. No allocation or failure
 * path exists; the caller must subtract this value from any higher output words. No storage is retained.
 * @note Partial overlaps are unsupported; independent writable spans permit concurrent calls.
 */
uint64_t numz_words_sub_twice(uint64_t *value, const uint64_t *right, size_t count);


/**
 * @brief Double a fixed-width value and subtract a borrowed magnitude in one traversal.
 * @param[in,out] value Writable count-word value, replaced modulo 2^(64*count).
 * @param[in] right Borrowed count-word magnitude; may equal value exactly, otherwise must be disjoint.
 * @param count Fixed word count; zero permits NULL spans and performs no accesses.
 * @return Signed high word, from minus one through one; add it to twice any original higher value word.
 * No allocation or failure path exists, and no storage is retained. Partial overlaps are unsupported;
 * independent writable spans permit concurrent calls.
 */
int64_t numz_words_twice_sub(uint64_t *value, const uint64_t *right, size_t count);

/**
 * @brief Add normalised magnitudes, including unequal lengths, and return the result length.
 * @param[out] output Storage for large_count + 1 words, or NULL if both counts are zero.
 * @param[in] large Borrowed normalised magnitude of large_count words, least-significant word first.
 * @param[in] small Borrowed normalised magnitude of small_count words, least-significant word first.
 * @param large_count Longer input length, at least small_count; zero permits NULL inputs and output.
 * @param small_count Shorter input length; zero permits a NULL small pointer.
 * @return Normalised length, from zero through large_count + 1; there is no allocation or failure path.
 * @note output may equal either input exactly, with sufficient allocation; partial overlaps are unsupported.
 * No storage is retained. Independent buffers may be processed concurrently.
 */
size_t numz_words_add_magnitude(uint64_t *output, const uint64_t *large, const uint64_t *small,
                               size_t large_count, size_t small_count);

/**
 * @brief Subtract normalised magnitudes, including unequal lengths, and return the result length.
 * @param[out] output Storage for large_count words, or NULL if both counts are zero.
 * @param[in] large Borrowed normalised magnitude of large_count words, numerically at least small.
 * @param[in] small Borrowed normalised magnitude of small_count words; may equal large numerically.
 * @param large_count Longer input length, at least small_count; zero permits NULL inputs and output.
 * @param small_count Shorter input length; zero permits a NULL small pointer.
 * @return Normalised length, from zero through large_count; there is no allocation or failure path.
 * @note output may equal either input exactly; partial overlaps are unsupported. Inputs are least-significant-first.
 * No storage is retained. Independent buffers may be processed concurrently.
 */
size_t numz_words_sub_magnitude(uint64_t *output, const uint64_t *large, const uint64_t *small,
                               size_t large_count, size_t small_count);

/**
 * @brief Add a short normalised magnitude to a strictly longer normalised magnitude.
 * @param[out] output Writable storage for at least large_count + 1 words.
 * @param[in] large Borrowed least-significant-first magnitude of large_count words; its top word is non-zero.
 * @param[in] small Borrowed least-significant-first magnitude of small_count words; its top word is non-zero.
 * @param large_count Larger magnitude length, strictly greater than small_count.
 * @param small_count Short magnitude length, from one to three words.
 * @return Normalised result length, either large_count or large_count + 1; no allocation or failure path.
 * @note output may equal either input exactly; the corresponding allocation must still hold the full result.
 * Partial overlaps are unsupported. No storage is retained; independent buffers may be processed concurrently.
 */
size_t numz_words_add_short(uint64_t *output, const uint64_t *large, const uint64_t *small,
                           size_t large_count, size_t small_count);

/**
 * @brief Subtract a short normalised magnitude from a strictly longer normalised magnitude.
 * @param[out] output Writable storage for at least large_count words.
 * @param[in] large Borrowed least-significant-first magnitude of large_count words; its top word is non-zero.
 * @param[in] small Borrowed least-significant-first magnitude of small_count words; its top word is non-zero.
 * @param large_count Larger magnitude length, strictly greater than small_count.
 * @param small_count Short magnitude length, from one to three words.
 * @return Positive normalised result length, at most large_count; no allocation or failure path.
 * @note output may equal either input exactly; the corresponding allocation must still hold the full result.
 * Partial overlaps are unsupported. No storage is retained; independent buffers may be processed concurrently.
 */
size_t numz_words_sub_short(uint64_t *output, const uint64_t *large, const uint64_t *small,
                           size_t large_count, size_t small_count);
