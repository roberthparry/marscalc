/**
 * @file numz_multiply.h
 * @brief Private interface for exact recursive and convolution products with bounded workspace.
 *
 * The owning integer implementation reserves storage once and supplies disjoint
 * output and workspace spans. Recursive and convolution strategies use the selected word
 * backend without accessing number storage layouts or external arithmetic. Backend
 * tests share this declaration-only interface; application callers use number-t.h.
 */
#pragma once

#if !defined(MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS immediately before including numz_multiply.h"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/** @brief Provisional algorithm boundary, measured and adjusted without preprocessor macros. */
enum {
    /** @brief Minimum shorter-operand length for recursive multiplication. */
    NUMZ_MULTIPLY_RECURSIVE_WORDS = 16,
    /** @brief Minimum square length for recursive recombination using the faster short square kernels. */
    NUMZ_SQUARE_RECURSIVE_WORDS = 20,
    /** @brief Minimum longer-operand length for the four-by-two-block interpolation candidate. */
    NUMZ_MULTIPLY_TOOM42_WORDS = 96,
    /** @brief Minimum longer-operand length for balanced three-way evaluation and interpolation. */
    NUMZ_MULTIPLY_TOOM3_WORDS = 96,
    /** @brief Minimum square length for three-way interpolation over symmetric base kernels. */
    NUMZ_SQUARE_TOOM3_WORDS = 256,
    /** @brief Minimum balanced magnitude length for eleven-point six-way interpolation. */
    NUMZ_MULTIPLY_TOOM6_WORDS = 1024,
    /** @brief Minimum square length for six-way interpolation; evaluated operands share all recursive squares. */
    NUMZ_SQUARE_TOOM6_WORDS = 2048,
    /** @brief Minimum balanced input length for exact Fermat convolution instead of recursive interpolation. */
    NUMZ_MULTIPLY_FFT_WORDS = 2048,
    /** @brief Maximum single-input length admitted by the automatic balanced transform dispatcher. */
    NUMZ_MULTIPLY_FFT_LIMIT = 1 << 19
};

/**
 * @brief Select the shared three-way block width without overflowing the input length.
 * @param count Normalised longer magnitude length in words.
 * @return The next odd ceiling-third width. Carry-extended product and square evaluations then have even
 * lengths for fused recursive recombination. No failure, allocation or state exists.
 */
static inline size_t numz_multiply_toom3_block_words(size_t count) {
    return (count / 3 + (count % 3 != 0)) | (size_t)1;
}

/**
 * @brief Divide an exactly divisible word span by three during interpolation.
 * @param[in,out] words Borrowed least-significant-first magnitude, overwritten by its quotient.
 * @param count Available input length, optionally including leading zero words; zero permits NULL.
 * @return Normalised quotient length. No allocation or retained storage is involved.
 * @note Exact divisibility is an internal precondition; a non-zero final carry aborts the process.
 * Independent spans may be processed concurrently, and no words outside the supplied span are written.
 */
size_t numz_multiply_divide_three_exact(uint64_t *words, size_t count);

/**
 * @brief Obtain a conservative workspace bound for the recursive product.
 * @param left_count Left normalised magnitude length in words.
 * @param right_count Right normalised magnitude length in words; either operand may be longer.
 * @return Required workspace words, zero for base cases, or SIZE_MAX if the bound overflows.
 * @note The function allocates nothing and retains no state. Callers must also check byte-allocation limits.
 */
size_t numz_multiply_workspace_words(size_t left_count, size_t right_count);

/**
 * @brief Obtain the independently bounded workspace required by recursive squaring.
 * @param count Normalised input length in words.
 * @return Required workspace words, zero below the square crossover, or SIZE_MAX on overflow.
 * @note No allocation or state is retained. Callers must separately check byte-allocation limits.
 */
size_t numz_square_workspace_words(size_t count);

/**
 * @brief Bound the owning square's product, optional alias copy and recursive workspace in constant time.
 * @param count Normalised input length, at least ten words.
 * @param alias Whether the result is the same owning object as the input.
 * @return Conservative total allocation in words, or SIZE_MAX for a shorter input or an overflow/byte-limit failure.
 * @note No allocation or retained storage. This owner-side bound complements the recursive workspace
 * query; both aliased and disjoint results use the same conservative overflow limit. Independent calls are safe.
 */
size_t numz_square_storage_words(size_t count, bool alias);

/**
 * @brief Multiply normalised unsigned magnitudes with caller-owned recursive workspace.
 * @param[out] output Storage for left_count + right_count words, disjoint from both inputs and workspace.
 * @param[in] left Borrowed least-significant-first normalised magnitude.
 * @param left_count Left input length; either count being zero permits NULL pointers and performs no writes.
 * @param[in] right Borrowed normalised magnitude; may equal left exactly.
 * @param right_count Right input length; either operand may be longer.
 * @param[in,out] workspace Borrowed writable storage of at least numz_multiply_workspace_words() words;
 * may be NULL when that bound is zero. Its contents are unspecified after return.
 * @return Normalised product length; zero for an empty input. There is no allocation or failure path.
 * @note Inputs remain unchanged. No storage is retained; independent spans may be processed concurrently.
 */
size_t numz_multiply_words(uint64_t *output, const uint64_t *left, size_t left_count,
                           const uint64_t *right, size_t right_count, uint64_t *workspace);

/**
 * @brief Square a normalised magnitude with symmetry-aware base cases and recursive recombination.
 * @param[out] output Storage for 2*count words, disjoint from input and workspace.
 * @param[in] input Borrowed least-significant-first normalised words; unchanged on return.
 * @param count Input word count; zero permits NULL pointers and performs no accesses.
 * @param[in,out] workspace At least numz_square_workspace_words(count) caller-owned words,
 * disjoint from input and output; may be NULL when that bound is zero. Contents are unspecified afterwards.
 * @return Normalised square length; zero for an empty input. No allocation or failure path exists.
 * @note No storage is retained; independent spans permit concurrent calls.
 */
size_t numz_multiply_square(uint64_t *output, const uint64_t *input, size_t count, uint64_t *workspace);

/**
 * @brief Add two normalised borrowed spans without allocation.
 * @param[out] output Storage for max(left_count, right_count) + 1 words; may equal either input exactly.
 * @param[in] left Borrowed least-significant-first magnitude; may be NULL when left_count is zero.
 * @param left_count Left magnitude length.
 * @param[in] right Borrowed magnitude; may be NULL when right_count is zero.
 * @param right_count Right magnitude length.
 * @return Normalised sum length. Empty inputs permit NULL output and perform no accesses; no failure path exists.
 * @note Partial overlaps are unsupported. All spans remain caller-owned; independent buffers allow concurrent calls.
 */
size_t numz_multiply_add_spans(uint64_t *output, const uint64_t *left, size_t left_count,
                              const uint64_t *right, size_t right_count);

/**
 * @brief Subtract normalised magnitudes in magnitude order, reporting the mathematical sign separately.
 * @param[out] output Storage for max(left_count, right_count) words; may equal either input exactly.
 * @param[in] left Borrowed least-significant-first magnitude; NULL is allowed when left_count is zero.
 * @param left_count Left magnitude length.
 * @param[in] right Borrowed magnitude; NULL is allowed when right_count is zero.
 * @param right_count Right magnitude length.
 * @param[out] negative Receives whether left is strictly less than right; must be non-NULL and disjoint from spans.
 * @return Normalised absolute difference length. Empty inputs perform no span accesses; no failure path exists.
 * @note Partial overlaps are unsupported. No storage is retained; independent buffers permit concurrent calls.
 */
size_t numz_multiply_difference(uint64_t *output, const uint64_t *left, size_t left_count,
                               const uint64_t *right, size_t right_count, bool *negative);

/**
 * @brief Add a borrowed span into an initialised wider output whose exact sum fits.
 * @param[in,out] output Initialised writable output words; the exact sum must fit output_count words.
 * @param output_count Available initialised output length, at least input_count.
 * @param[in] input Borrowed least-significant-first magnitude; may equal output exactly.
 * @param input_count Input length; zero permits NULL spans and performs no accesses.
 * @return Nothing; there is no allocation or failure path. Partial overlaps are unsupported.
 * @note No storage is retained; independent buffers allow concurrent calls.
 */
void numz_multiply_add_into(uint64_t *output, size_t output_count, const uint64_t *input, size_t input_count);

/**
 * @brief Multiply a four-block magnitude by a two-block magnitude using five exact products.
 * @param[out] output Storage for left_count + right_count words, disjoint from inputs and workspace.
 * @param[in] left Borrowed normalised least-significant-first magnitude.
 * @param left_count Longer length, at least NUMZ_MULTIPLY_TOOM42_WORDS; with h = ceil(left_count/4), left_count > 3*h.
 * @param[in] right Borrowed normalised magnitude; input spans may overlap each other.
 * @param right_count Shorter length, strictly greater than h and at most 2*h.
 * @param[in,out] workspace Caller-owned storage of at least numz_multiply_workspace_words() words, disjoint from
 * the inputs and output. Its contents are unspecified afterwards; all storage remains caller-owned.
 * @return Normalised product length; there is no allocation or failure path for the stated preconditions.
 * @note Interpolation uses exact divisions only. No storage is retained; independent buffers allow concurrent calls.
 */
size_t numz_multiply_toom42(uint64_t *output, const uint64_t *left, size_t left_count,
                           const uint64_t *right, size_t right_count, uint64_t *workspace);

/**
 * @brief Multiply balanced three-block magnitudes using five exact point products.
 * @param output Disjoint destination for left_count+right_count words.
 * @param left Borrowed normalised longer magnitude.
 * @param left_count Longer length, at least NUMZ_MULTIPLY_TOOM3_WORDS.
 * @param right Borrowed normalised shorter magnitude, allowed to equal left for a square.
 * @param right_count Shorter length, strictly greater than twice numz_multiply_toom3_block_words(left_count).
 * @param workspace Disjoint caller-owned scratch of numz_multiply_workspace_words(left_count,right_count) words.
 * @return Normalised product length. No allocation, retained storage or failure occurs for valid spans;
 * exact division by two and three is proved by polynomial interpolation. Independent spans are thread-safe.
 */
size_t numz_multiply_toom3(uint64_t *output, const uint64_t *left, size_t left_count,
                          const uint64_t *right, size_t right_count, uint64_t *workspace);

/**
 * @brief Multiply balanced six-block magnitudes using eleven exact point products.
 * @param output Disjoint destination for left_count+right_count words.
 * @param left Borrowed normalised longer magnitude.
 * @param left_count Longer length, at least NUMZ_MULTIPLY_TOOM6_WORDS.
 * @param right Borrowed normalised shorter magnitude; may equal left for a square.
 * @param right_count Shorter length, strictly greater than 5*ceil(left_count/6).
 * @param workspace Disjoint caller-owned scratch of numz_multiply_workspace_words(left_count,right_count) words.
 * @return Normalised product length. No storage is allocated or retained; exact divisibility follows from
 * integer polynomial interpolation. Independent spans may be processed concurrently.
 */
size_t numz_multiply_toom6(uint64_t *output, const uint64_t *left, size_t left_count,
                          const uint64_t *right, size_t right_count, uint64_t *workspace);
