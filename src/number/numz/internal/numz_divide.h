/**
 * @file numz_divide.h
 * @brief Private borrowed-span interface for normalised multiword integer division.
 *
 * The number owner supplies quotient/remainder storage and reusable scratch space.
 * The division implementation copies and normalises both inputs before writing
 * either result, permitting exact destination/input aliases without exposing the
 * owning representation. Ordinary callers use num_divmod() in number-t.h.
 */
#pragma once

#if !defined(MARS_NUMZ_DIVIDE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS immediately before including numz_divide.h"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"

/**
 * @brief Select recursive exact division from the shared operand-length policy.
 * @param count Prepared dividend length, at least divisor_count.
 * @param divisor_count Positive divisor length, established by the caller.
 * @return True when both divisor and quotient spans justify recursive blocks; false selects digit division.
 * This unchecked classifier reads no operands, allocates nothing and retains no state.
 */
static inline bool numz_divide_recursive_selected(size_t count, size_t divisor_count) {
    return divisor_count >= 24 && count - divisor_count >= 24;
}

/**
 * @brief Divide an unsigned word span exactly by an integer from two through 65535.
 * @param[out] quotient Writable count-word span, allowed to equal dividend exactly.
 * @param dividend Borrowed count-word least-significant-first input; leading zeros are permitted.
 * @param count Word length; zero performs no input/output access and allows NULL spans.
 * @param divisor Integer in [2,65535], established by the caller; common values use an immutable reciprocal table.
 * @return Exact remainder below divisor. Every quotient word is written; inputs remain unchanged
 * unless exactly aliased. Partial overlaps are unsupported. No allocation, failure, retained state
 * or floating-environment change occurs for valid arguments; independent spans are thread-safe.
 */
uint64_t numz_divide_small_span(uint64_t *quotient, const uint64_t *dividend, size_t count, uint64_t divisor);

/** @brief Compute the bounded short quotient using baseline x86-64 carry and product instructions.
 * @param[out] quotient Disjoint count-divisor_count+2 writable words, fully initialised and never retained.
 * @param[in,out] dividend Writable count+1 scratch words, with dividend[count] initially zero.
 * @param count Significant dividend length, at least divisor_count and at most NUM_INTEGER_BOUNDED_DIVIDEND_WORDS.
 * @param divisor Borrowed disjoint divisor_count words with the most significant bit set, unchanged.
 * @param divisor_count Divisor length from three through NUM_INTEGER_BOUNDED_DIVISOR_WORDS, proved by the caller.
 * @return Significant length of Q, enclosing exact floor q as Q-(2*(count-divisor_count+2)+4)<=q<=Q.
 * No allocation, failure, errno change or retained storage occurs. Independent calls are reentrant.
 * This private native entry is absent in the portable backend; ordinary callers use the controlled interface.
 */
size_t numz_divide_bounded_x86_64(uint64_t *quotient, uint64_t *dividend, size_t count,
                                 const uint64_t *divisor, size_t divisor_count);

/** @brief Compute the same bounded short quotient using BMI2 products on a supporting x86-64 processor.
 * @param[out] quotient Disjoint count-divisor_count+2 writable words, fully initialised and never retained.
 * @param[in,out] dividend Writable count+1 scratch words, with dividend[count] initially zero.
 * @param count Significant dividend length, at least divisor_count and at most NUM_INTEGER_BOUNDED_DIVIDEND_WORDS.
 * @param divisor Borrowed disjoint divisor_count words with the most significant bit set, unchanged.
 * @param divisor_count Divisor length from three through NUM_INTEGER_BOUNDED_DIVISOR_WORDS, proved by the caller.
 * @return Significant length of Q, enclosing exact floor q as Q-(2*(count-divisor_count+2)+4)<=q<=Q.
 * No allocation, failure, errno change or retained storage occurs. Independent calls are reentrant.
 * Calling without BMI2 support is invalid. The native loader selects this entry only after feature detection;
 * it is absent in the portable backend. Ordinary callers use the controlled interface.
 */
size_t numz_divide_bounded_bmi2(uint64_t *quotient, uint64_t *dividend, size_t count,
                               const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Bound the tighter quotient surplus retained by prepared root division.
 * @param count Prepared length at least divisor_count; 2*(count-divisor_count+2)+4 must fit size_t.
 * @param divisor_count Normalised divisor length at least three, established by the prepared caller.
 * @return Maximum non-negative difference between the upper quotient and the exact floor quotient.
 * The bound follows numz_divide_bounded_prepared()'s algorithm and recursive leaf size. It must not
 * replace the larger documented per-digit bound of numz_divide_bounded_recursive().
 * It needs no operands, allocation, ownership, retained state or errno change; calls are reentrant.
 * Consumers must retain the full returned bound when certifying a later rounded operation.
 */
size_t numz_divide_bounded_surplus(size_t count, size_t divisor_count);

/**
 * @brief Form a bounded large quotient using exact upper blocks and a recursively bounded final block.
 * @param[out] quotient Disjoint count-divisor_count+2 writable words, fully initialised and never retained.
 * @param[in,out] dividend Writable count+1 scratch words, initially zero at dividend[count]; destroyed.
 * @param count Significant dividend length, from divisor_count through NUM_INTEGER_BOUNDED_DIVIDEND_WORDS.
 * @param divisor Borrowed disjoint divisor_count words with their most significant bit set; unchanged.
 * @param divisor_count Divisor length from 48 through NUM_INTEGER_BOUNDED_DIVISOR_WORDS, proved by the caller.
 * @return Significant length of upper quotient Q. The exact floor q satisfies
 * Q-(2*(count-divisor_count+2)+4)<=q<=Q, matching the existing controlled interface.
 * Automatic scratch uses the checked recursive-division bound at these bounded sizes; no allocation,
 * failure, errno change or retained storage occurs. Independent calls are reentrant. The last consumed
 * dividend is not a remainder. Both numerical backends may use this owning-module unchecked entry.
 */
size_t numz_divide_bounded_recursive(uint64_t *quotient, uint64_t *dividend, size_t count,
                                     const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Bound a recursive quotient using independently checked, caller-owned product scratch.
 * @param[out] quotient Disjoint count-divisor_count+2 writable words, fully initialised and never retained.
 * @param[in,out] dividend Writable count+1 scratch words, initially zero at dividend[count]; destroyed.
 * @param count Prepared dividend length, at least divisor_count+24; its workspace bound must be finite.
 * @param divisor Borrowed disjoint divisor_count words with the top bit set; unchanged and never retained.
 * @param divisor_count Divisor length at least 48, established by the caller.
 * @param scratch Disjoint writable numz_divide_blocks_storage_words(count) words, checked by the caller.
 * @return Significant length of upper quotient Q; exact floor q lies in
 * [Q-numz_divide_bounded_surplus(count,divisor_count),Q]. The final dividend is not an exact remainder.
 * No allocation, failure, errno change or retained storage occurs for valid prepared spans. Independent
 * disjoint calls are reentrant. Unlike the automatic-frame entry, the checked caller controls the size limit.
 */
size_t numz_divide_bounded_prepared(uint64_t *quotient, uint64_t *dividend, size_t count,
                                    const uint64_t *divisor, size_t divisor_count, uint64_t *scratch);

/** @brief Owning-module name for the shared scalar quotient/remainder result; it contains no private storage. */
typedef number_digit_division_t numz_digit_division_t;

/**
 * @brief Divide a two-word numerator whose quotient fits one word.
 * @param high Upper numerator word, strictly less than divisor.
 * @param low Lower numerator word.
 * @param divisor Non-zero unsigned divisor; the caller proves both scalar preconditions.
 * @return Exact one-word quotient and remainder. Invalid preconditions are unsupported.
 * @note No allocation, retained state or failure path; independent calls may run concurrently.
 */
numz_digit_division_t numz_divide_digit(uint64_t high, uint64_t low, uint64_t divisor);

/**
 * @brief Cancel a positive odd divisor from scratch and verify the exact quotient.
 * @param[out] quotient Disjoint storage for dividend_count-divisor_count+1 words.
 * @param[in,out] dividend Positive normalised magnitude followed by an extra writable zero word; destroyed by the call.
 * @param dividend_count Significant numerator length, at least divisor_count.
 * @param divisor Borrowed normalised odd magnitude, disjoint from writable spans and unchanged on return.
 * @param divisor_count Significant denominator length, at least two.
 * @param inverse Exact multiplicative inverse of divisor[0] modulo 2^64.
 * @return Positive significant quotient length for exact division; zero for an inexact quotient. Failed quotient
 * contents are unspecified. No allocation, retained state or other failure path exists for valid arguments.
 * Immutable divisors and independent scratch buffers permit concurrent calls.
 */
size_t numz_divide_cancel(uint64_t *quotient, uint64_t *dividend, size_t dividend_count,
                          const uint64_t *divisor, size_t divisor_count, uint64_t inverse);

/**
 * @brief Solve an odd division's low triangular system modulo a fixed power of two.
 * @param[out] quotient Disjoint storage for exactly count low quotient words, all initialised.
 * @param[in,out] dividend Mutable scratch containing count low numerator words; destroyed by the call.
 * @param count Positive number of low words to recover.
 * @param divisor Borrowed count low divisor words, unchanged; divisor[0] must be odd.
 * @param inverse Exact inverse of divisor[0] modulo 2^64.
 * @return Nothing. The result is only the quotient modulo 2^(64*count); this does not prove ordinary exact
 * divisibility. Callers must check the complete product before publishing a checked quotient. Spans must be
 * disjoint, with no allocation, retained state or failure path; independent scratch allows concurrent calls.
 */
void numz_divide_low_odd(uint64_t *quotient, uint64_t *dividend, size_t count,
                         const uint64_t *divisor, uint64_t inverse);

/**
 * @brief Compute an exact word remainder using bounded radix-power folding for long spans.
 * @param words Borrowed least-significant-first words, not retained or modified; NULL is valid when count is zero.
 * @param count Number of readable words, with leading zeroes permitted.
 * @param divisor Positive unsigned word; zero is unsupported.
 * @return Ordinary non-negative remainder strictly below divisor. No allocation, retained state or failure path;
 * independent borrowed spans may be processed concurrently.
 */
uint64_t numz_remainder_word(const uint64_t *words, size_t count, uint64_t divisor);

/**
 * @brief Reduce a borrowed magnitude with precomputed four-word folding parameters.
 * @param words Borrowed least-significant-first digits, unchanged; NULL only when count is zero.
 * @param count Readable digit count, including any leading zeroes.
 * @param divisor Positive word divisor; zero is unsupported.
 * @param powers Borrowed five-word array containing B^i modulo divisor for i=1..5, where B=2^64.
 * The values must be canonical remainders; no storage is retained or modified.
 * @return Exact ordinary remainder below divisor. Empty input and divisor one give zero.
 * The caller prepares the parameters once; calls allocate nothing and have no failure path for valid
 * inputs. Immutable parameters may be shared concurrently; all input spans are read-only.
 */
uint64_t numz_remainder_folded_words(const uint64_t *words, size_t count, uint64_t divisor,
                                    const uint64_t powers[5]);

/**
 * @brief Reduce at most eight borrowed words using prepared half-word residues.
 * @param words Borrowed least-significant-first words, unchanged; NULL only when count is zero.
 * @param count Number of readable words, from zero through eight; leading zeroes are permitted.
 * @param divisor Unsigned divisor from two through 2^27, inclusive.
 * @param powers Borrowed 2*count canonical residues (2^32)^i modulo divisor, starting with one;
 * NULL is permitted only when count is zero. The array is neither retained nor modified.
 * @param reciprocal Exact integer floor((2^64-1)/divisor), prepared by the caller.
 * @return Exact non-negative remainder below divisor. Valid inputs cannot fail; no allocation
 * or retained state exists. Immutable inputs and parameters may be shared concurrently.
 */
uint64_t numz_remainder_small_prepared(const uint64_t *words, size_t count, uint32_t divisor,
                                      const uint32_t *powers, uint64_t reciprocal);

/**
 * @brief Reduce a borrowed word span by a two-word divisor without constructing a quotient.
 * @param words Borrowed least-significant-first words; leading zeroes are permitted, NULL only for zero count.
 * @param count Number of readable words, including zero.
 * @param divisor Positive unsigned divisor whose high word is non-zero.
 * @return Exact ordinary non-negative remainder strictly below divisor. Allocates and retains nothing;
 * independent calls are reentrant. The divisor-width precondition is required.
 */
unsigned __int128 numz_remainder_pair(const uint64_t *words, size_t count, unsigned __int128 divisor);

/**
 * @brief Divide a scratch dividend by a normalised multiword divisor without allocating storage.
 * @param[out] quotient Storage for dividend_count - divisor_count + 1 exact quotient words.
 * @param[in,out] dividend Scratch span of dividend_count + 1 words, reduced to the normalised remainder.
 * @param dividend_count Original significant dividend length, at least divisor_count.
 * @param[in] divisor Borrowed normalised divisor with its top bit set, disjoint from the writable spans.
 * @param divisor_count Significant divisor length, at least two.
 * @return Nothing. All quotient words are initialised; the remainder occupies the dividend's low divisor_count words.
 * @note The extra high word is no greater than the divisor's top word, and the complete quotient must fit
 * the advertised quotient span. Spans are borrowed and disjoint;
 * no failure path or retained state exists. Independent spans may be processed concurrently.
 */
void numz_divide_normalised(uint64_t *quotient, uint64_t *dividend, size_t dividend_count,
                             const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Apply the baseline native exact normalised-division kernel to validated disjoint spans.
 * @param[out] quotient Writable dividend_count-divisor_count+1 words, all initialised before return.
 * @param[in,out] dividend Writable dividend_count+1 words, reduced to the low divisor_count-word remainder.
 * @param dividend_count Original significant input length, at least divisor_count.
 * @param divisor Borrowed normalised divisor with its top bit set; never modified or retained.
 * @param divisor_count Significant divisor length, at least two.
 * @return Nothing. The extra input word and quotient capacity obey numz_divide_normalised()'s contract.
 * No allocation, failure, optional instruction or retained state occurs. Independent spans are reentrant.
 * This entry is linked only in the native backend and is also used to verify fallback selection.
 */
void numz_divide_normalised_x86_64(uint64_t *quotient, uint64_t *dividend, size_t dividend_count,
                                  const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Apply the BMI2 exact normalised-division kernel to validated disjoint spans.
 * @param[out] quotient Writable dividend_count-divisor_count+1 words, all initialised before return.
 * @param[in,out] dividend Writable dividend_count+1 words, reduced to the low divisor_count-word remainder.
 * @param dividend_count Original significant input length, at least divisor_count.
 * @param divisor Borrowed normalised divisor with its top bit set; never modified or retained.
 * @param divisor_count Significant divisor length, at least two.
 * @return Nothing. The extra input word and quotient capacity obey numz_divide_normalised()'s contract.
 * The caller must establish BMI2 support. No allocation, failure or retained state occurs; independent
 * spans are reentrant. The loader normally selects this entry without a per-call CPU feature probe.
 */
void numz_divide_normalised_bmi2(uint64_t *quotient, uint64_t *dividend, size_t dividend_count,
                               const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Apply dual-carry native quotient subtraction to validated normalised division spans.
 * @param[out] quotient Writable dividend_count-divisor_count+1 words, completely initialised on return.
 * @param[in,out] dividend Writable dividend_count+1 words, reduced to the low divisor_count-word remainder.
 * @param dividend_count Original significant dividend length, at least divisor_count.
 * @param divisor Borrowed normalised divisor with its top bit set, unchanged and never retained.
 * @param divisor_count Significant divisor length, at least two; larger update spans share the BMI2 loop.
 * @return Nothing; all span, extra-word and quotient bounds follow numz_divide_normalised().
 * The caller must establish BMI2 and ADX support. Allocates nothing, retains no state and has no failure
 * path for valid disjoint spans. Independent spans may be processed concurrently.
 */
void numz_divide_normalised_adx(uint64_t *quotient, uint64_t *dividend, size_t dividend_count,
                              const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Stream a magnitude through a two-word divisor, without normalisation scratch.
 * @param quotient Writable count-1 words; may exactly alias input.
 * @param remainder Writable two-word remainder, disjoint from quotient; may alias input.
 * @param input Borrowed count-word magnitude, unchanged unless it aliases an output.
 * @param count Significant input length, at least two.
 * @param divisor Positive two-word divisor, with a non-zero high word.
 * @return Significant quotient length, possibly zero. Both remainder words are initialised.
 * Input is consumed from high to low before publication; partial overlaps are unsupported.
 * No allocation, retained state or failure path exists. Independent spans may run concurrently.
 */
size_t numz_divide_pair_words(uint64_t *quotient, uint64_t *remainder, const uint64_t *input,
                               size_t count, unsigned __int128 divisor);

/**
 * @brief Divide normalised magnitudes after the owner proves dividend >= divisor and divisor_count >= 2.
 * @param[out] quotient Storage for dividend_count - divisor_count + 1 words.
 * @param[out] remainder Storage for divisor_count words, disjoint from quotient.
 * @param[in] dividend Borrowed least-significant-first non-zero normalised dividend.
 * @param dividend_count Number of dividend words, at least divisor_count.
 * @param[in] divisor Borrowed least-significant-first non-zero normalised divisor.
 * @param divisor_count Number of divisor words, at least two.
 * @param[in,out] workspace Scratch span of dividend_count + divisor_count + 2 words, disjoint from all other spans.
 * @param[out] remainder_count Writable normalised remainder length, disjoint from every word span.
 * @return Normalised quotient length. The preconditions guarantee a non-zero quotient; no allocation or failure path.
 * @note Either result may exactly alias either input, because scratch copies are completed first. Partial overlaps
 * are unsupported. All spans are borrowed for this call; independent spans may be processed concurrently.
 */
size_t numz_divide_magnitudes(uint64_t *quotient, uint64_t *remainder,
                              const uint64_t *dividend, size_t dividend_count,
                              const uint64_t *divisor, size_t divisor_count,
                              uint64_t *workspace, size_t *remainder_count);

/**
 * @brief Bound storage for recursive division of magnitudes no longer than count words.
 * @param count Maximum significant input length.
 * @return Required scratch words, or SIZE_MAX on word or byte-size overflow.
 * No storage is allocated or retained; independent calls may execute concurrently.
 */
size_t numz_divide_recursive_storage_words(size_t count);

/**
 * @brief Bound scratch for recursive division of already normalised caller-owned spans.
 * @param count Maximum dividend length, established before preparing storage.
 * @return Scratch word count, or SIZE_MAX on word/byte-size overflow. Input-copy storage is excluded.
 * No allocation, ownership transfer, retained state or errno change occurs; calls are reentrant.
 */
size_t numz_divide_blocks_storage_words(size_t count);

/**
 * @brief Divide prepared normalised spans in place through exact recursive quotient blocks.
 * @param[out] quotient Disjoint writable count-divisor_count+1 words, all initialised before return.
 * @param[in,out] dividend Writable count+1 words, destroyed; its low divisor_count words become the exact remainder.
 * @param count Dividend span length, at least divisor_count; padding zeros are permitted.
 * @param divisor Borrowed disjoint divisor_count words with the most significant bit set; unchanged.
 * @param divisor_count Positive normalised divisor length, at least two.
 * @param workspace Disjoint scratch of numz_divide_blocks_storage_words(count) words, destroyed.
 * @return Nothing. The dividend's extra high word must initially be below the divisor's high word.
 * Preconditions exclude failure; no allocation, copying of operands, owners or retained addresses occur.
 * Independent disjoint calls are reentrant. Unprepared callers use numz_divide_recursive().
 */
void numz_divide_prepared_blocks(uint64_t *quotient, uint64_t *dividend, size_t count,
                                  const uint64_t *divisor, size_t divisor_count, uint64_t *workspace);

/**
 * @brief Divide large unsigned magnitudes using exact recursive quotient blocks.
 * @param[out] quotient Disjoint storage for dividend_count-divisor_count+1 words.
 * @param[out] remainder Disjoint storage for divisor_count words.
 * @param dividend Borrowed normalised numerator, at least the divisor, unchanged on return.
 * @param dividend_count Significant numerator length, at least divisor_count.
 * @param divisor Borrowed normalised denominator, unchanged on return.
 * @param divisor_count Significant denominator length, at least two.
 * @param workspace Disjoint caller-owned scratch of numz_divide_recursive_storage_words(dividend_count) words.
 * @param[out] remainder_count Significant remainder length; zero denotes exact division.
 * @return Significant quotient length. Exact output/input aliases are supported; partial overlaps are unsupported.
 * There is no allocation, retained state or failure path for valid spans. Independent calls may run concurrently.
 */
size_t numz_divide_recursive(uint64_t *quotient, uint64_t *remainder,
                              const uint64_t *dividend, size_t dividend_count,
                              const uint64_t *divisor, size_t divisor_count,
                              uint64_t *workspace, size_t *remainder_count);

/** @brief Selected private quotient/remainder algorithm and its borrowed scratch requirement. */
typedef struct {
    /** @brief Required scratch words; SIZE_MAX denotes a size overflow and prohibits execution. */
    size_t workspace_words;
    /**
     * @brief Divide the supplied magnitudes using this plan's algorithm.
     * @param quotient Writable dividend_count-divisor_count+1 words, disjoint from remainder.
     * @param remainder Writable divisor_count words.
     * @param dividend Borrowed positive numerator, at least the divisor; exact output aliasing is permitted.
     * @param dividend_count Significant numerator length used when selecting the plan.
     * @param divisor Borrowed positive denominator, with at least two significant words.
     * @param divisor_count Significant denominator length used when selecting the plan.
     * @param workspace Disjoint borrowed scratch of workspace_words words, destroyed by this call.
     * @param remainder_count Writable significant remainder length, zero for exact division.
     * @return Significant quotient length. Inputs are captured before output publication; no allocation,
     * retained state or failure path exists for valid spans. Independent spans support concurrent calls.
     */
    size_t (*execute)(uint64_t *quotient, uint64_t *remainder, const uint64_t *dividend, size_t dividend_count,
                      const uint64_t *divisor, size_t divisor_count, uint64_t *workspace, size_t *remainder_count);
} numz_divide_plan_t;

/**
 * @brief Select short or recursive division and bound its workspace without allocating storage.
 * @param dividend_count Significant numerator length, at least divisor_count.
 * @param divisor_count Significant denominator length, at least two.
 * @return Immutable-by-value execution plan; workspace_words is SIZE_MAX on size overflow.
 * Retains no state and is reentrant. Execute only with these same lengths and sufficient disjoint scratch.
 */
numz_divide_plan_t numz_divide_plan(size_t dividend_count, size_t divisor_count);
