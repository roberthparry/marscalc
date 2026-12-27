/**
 * @file numz_gcd.h
 * @brief Private, allocation-free greatest-common-divisor kernels for signed integer storage.
 *
 * numz.c supplies magnitudes and owns all persistent and scratch storage. The kernels
 * use unsigned binary GCD for a single word and verified leading-word Euclidean
 * batches for larger values, with recursive half-GCD above a measured crossover.
 * Common powers of two are removed and restored exactly. Extended GCD returns a
 * bounded Bezout coefficient, while half-GCD supplies borrowed reduction-matrix
 * views to both algorithms. Tests share these declarations without owner layouts;
 * public callers use number-t.h.
 */
#pragma once

#if !defined(MARS_NUMZ_GCD_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_GCD_INTERNAL_ACCESS immediately before including numz_gcd.h"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/** @brief Largest short dividend reduced directly before the two-word GCD kernel, shared by both owner paths. */
enum { NUMZ_GCD_PAIR_REMAINDER_WORDS = 8 };

/** @brief First dividend length where odd two-word cancellation replaces ordinary two-word remainder. */
enum { NUMZ_GCD_PAIR_CANCELLATION_WORDS = 4 };

/** @brief Exact signed transformation for a verified batch of Euclidean quotient steps; owns no storage. */
typedef struct _numz_gcd_matrix_t {
    int64_t a; /**< First row's left coefficient. */
    int64_t b; /**< First row's right coefficient. */
    int64_t c; /**< Second row's left coefficient. */
    int64_t d; /**< Second row's right coefficient. */
} numz_gcd_matrix_t;

/**
 * @brief Construct an exact bounded transformation from two aligned 128-bit leading prefixes.
 * @param left_low Low 64 bits of the first non-negative prefix; not retained.
 * @param left_high High prefix word.
 * @param right_low Low 64 bits of the second non-negative prefix; not retained.
 * @param right_high High prefix word; either input may be larger.
 * @return Forward signed matrix reducing the larger exact full value first. Identity means no batch
 * was proved. Coefficients remain below 2^63 in magnitude; the two aligned input truncation errors
 * must each lie in [0,1). The selected native/C implementation allocates nothing and is thread-safe.
 */
numz_gcd_matrix_t numz_gcd_prefix_matrix(uint64_t left_low, uint64_t left_high,
                                        uint64_t right_low, uint64_t right_high);

/**
 * @brief Prove a bounded batch of Euclidean steps using aligned two-word prefixes and exact error bounds.
 * @param left Borrowed normalised magnitude, at least right in value.
 * @param left_count Significant left length, at least two.
 * @param right Borrowed normalised non-zero magnitude.
 * @param right_count Significant right length, at least two and no greater than left_count.
 * @return Exact bounded transformation, or the identity when no batch is proved. Allocates nothing;
 * inputs remain unchanged and independent calls are thread-safe. All coefficients fit signed 64 bits.
 */
numz_gcd_matrix_t numz_gcd_leading_matrix(const uint64_t *left, size_t left_count,
                                         const uint64_t *right, size_t right_count);

/**
 * @brief Apply a proved bounded reduction matrix to two full magnitudes without allocation.
 * @param first Destination for left_count words, disjoint from both inputs and second.
 * @param second Destination for left_count words, disjoint from inputs and first.
 * @param left Borrowed first magnitude; leading zero words are permitted.
 * @param left_count First span length and output capacity.
 * @param right Borrowed second magnitude; leading zero words are permitted.
 * @param right_count Second span length, no greater than left_count.
 * @param matrix Proved transformation with opposite-signed coefficients in each row and magnitude below 2^63.
 * Both results must be non-negative and fit left_count words. Row signs must be [+,-;-,+] or [-,+;+,-],
 * allowing zero coefficients. Euclidean batches and proved binary-symbol batches satisfy these bounds;
 * binary callers include a high zero word before removing their shared power-of-two denominator.
 * @return Nothing; both outputs are non-negative, may contain leading zeroes, and retain no storage.
 * Independent spans may be processed concurrently; unproved matrices are unsupported.
 */
void numz_gcd_apply_matrix(uint64_t *first, uint64_t *second, const uint64_t *left, size_t left_count,
                            const uint64_t *right, size_t right_count, numz_gcd_matrix_t matrix);

/**
 * @brief Compute an unsigned single-word greatest common divisor without allocation.
 * @param left First magnitude, including zero.
 * @param right Second magnitude, including zero.
 * @return Non-negative exact GCD; gcd(0,0) is zero. No state is retained; thread-safe.
 */
uint64_t numz_gcd_word(uint64_t left, uint64_t right);

/**
 * @brief Finish a word GCD after reduction by an already odd divisor.
 * @param divisor Positive odd divisor, including one.
 * @param remainder Reduced non-negative value strictly below divisor, including zero.
 * @return Exact non-negative GCD of divisor and remainder. No allocation, retained state or failure
 * path exists for valid inputs. The native entry shares the ordinary binary loop while avoiding repeated
 * zero, order and common-power checks. Independent calls may run concurrently.
 */
uint64_t numz_gcd_finish_word(uint64_t divisor, uint64_t remainder);

/**
 * @brief Reduce a borrowed magnitude modulo an odd word up to an invertible radix factor and sign.
 * @param words Borrowed least-significant-first words; not retained or modified.
 * @param count Number of readable words; positive, with leading zeroes permitted.
 * @param divisor Positive odd divisor, including one.
 * @return Residue in [0,divisor) with the same GCD with divisor as the input. This is not an ordinary
 * remainder: input + residue*2^(64*count) is divisible by divisor. Allocates nothing; thread-safe.
 */
uint64_t numz_gcd_odd_residue(const uint64_t *words, size_t count, uint64_t divisor);

/**
 * @brief Compute the GCD of a non-zero borrowed magnitude and a non-zero word without allocation.
 * @param words Borrowed least-significant-first words; not retained or modified.
 * @param count Positive significant word count.
 * @param divisor Positive word magnitude, with arbitrary parity.
 * @return Exact positive GCD, restoring common powers of two. Calls retain no state and are thread-safe.
 */
uint64_t numz_gcd_span_word(const uint64_t *words, size_t count, uint64_t divisor);

/**
 * @brief Remove a common power of two from two writable normalised magnitudes.
 * @param left Borrowed writable first magnitude; its full original capacity remains available.
 * @param left_count In/out significant first length; zero permits a NULL first span.
 * @param right Borrowed writable second magnitude, disjoint from left.
 * @param right_count In/out significant second length; zero permits a NULL second span.
 * @param bits Receives the residual shift from zero through 63; must be non-NULL.
 * @return Common whole zero words removed, in addition to bits. Zero inputs leave both unchanged.
 * No allocation or retained state; independent spans may be processed concurrently.
 */
size_t numz_gcd_strip_common(uint64_t *left, size_t *left_count, uint64_t *right, size_t *right_count,
                             unsigned *bits);

/**
 * @brief Restore a previously removed common power of two to a reduced GCD.
 * @param output Destination for the restored result, at most count+zero_words+1 words; a carry word is
 * written only when non-zero. The original smaller operand's capacity always suffices for a GCD.
 * @param value Borrowed normalised reduced GCD; may equal output exactly.
 * @param count Significant reduced length; zero permits NULL value and output.
 * @param zero_words Whole radix words to prepend.
 * @param bits Additional left shift, from zero through 63.
 * @return Significant restored length. The owner proves the final result fits its original GCD capacity;
 * no allocation, failure or retained state occurs. Partial overlaps are unsupported. Independent calls are safe.
 */
size_t numz_gcd_restore_common(uint64_t *output, const uint64_t *value, size_t count,
                               size_t zero_words, unsigned bits);

/** @brief By-value two-word unsigned GCD result; owns no storage and has no retained state. */
typedef struct _numz_gcd_pair_t {
    uint64_t low; /**< Least-significant word. */
    uint64_t high; /**< Most-significant word, possibly zero. */
} numz_gcd_pair_t;

/**
 * @brief Compute a two-word unsigned GCD without allocating or requiring scratch storage.
 * @param left_low Least-significant word of the first magnitude.
 * @param left_high Non-zero most-significant word of the first magnitude.
 * @param right_low Least-significant word of the second magnitude.
 * @param right_high Non-zero most-significant word of the second magnitude.
 * @return Exact non-zero GCD as independent words. Inputs are borrowed scalar values, never modified.
 * @note Thread-safe; requires GNU unsigned 128-bit arithmetic and no optional processor instructions.
 */
numz_gcd_pair_t numz_gcd_pair(uint64_t left_low, uint64_t left_high, uint64_t right_low, uint64_t right_high);

/**
 * @brief Cancel a borrowed span modulo an odd two-word divisor using low-word inverses.
 * @param words Borrowed least-significant-first magnitude; NULL is permitted for zero count.
 * @param count Readable word count, including optional leading zeroes.
 * @param divisor Non-zero odd unsigned divisor, up to 128 bits.
 * @return Carry c strictly below divisor, satisfying input + c * 2^(64*count) = 0 modulo divisor.
 * The scaled residue preserves GCD because the radix is coprime to divisor. No allocation,
 * input mutation or retained state exists; independent calls are reentrant.
 */
unsigned __int128 numz_gcd_odd_pair_residue(const uint64_t *words, size_t count, unsigned __int128 divisor);

/**
 * @brief Compute the exact GCD of a borrowed span and a two-word scalar without scratch allocation.
 * @param words Borrowed least-significant-first magnitude, unchanged; NULL is permitted for zero count.
 * @param count Readable word count, including optional leading zeroes.
 * @param low Least-significant divisor word.
 * @param high Non-zero most-significant divisor word.
 * @return Exact non-zero GCD. Short spans use ordinary remainder; longer spans remove the divisor's
 * power of two and use scaled cancellation, restoring the common power afterwards. No ownership
 * or failure path exists with valid spans; independent calls are reentrant.
 */
numz_gcd_pair_t numz_gcd_span_pair(const uint64_t *words, size_t count, uint64_t low, uint64_t high);

/**
 * @brief Bound all GCD scratch, including recursive reduction above the measured crossover.
 * @param count Maximum significant operand length.
 * @return Required words, or SIZE_MAX on word/byte-allocation overflow. No allocation or retained state;
 * independent calls are thread-safe. Small operands retain the six-span Lehmer workspace.
 */
size_t numz_gcd_storage_words(size_t count);

/**
 * @brief Compute an exact multiword GCD using recursive reductions, Lehmer batches and Euclidean fallback.
 * @param output Borrowed destination for at least min(left_count,right_count) words; may alias either input.
 * @param left Borrowed normalised non-zero least-significant-first magnitude.
 * @param left_count Significant length, at least two.
 * @param right Borrowed normalised non-zero least-significant-first magnitude.
 * @param right_count Significant length, at least two.
 * @param workspace Borrowed disjoint scratch span of numz_gcd_storage_words(max(left_count,right_count)) words.
 * @return Significant result length, at least one. Does not allocate or fail for valid spans.
 * @note Inputs are copied before output is written. Partial overlaps are unsupported. No storage
 * is retained; independent spans are thread-safe. The implementation requires GNU signed 128-bit arithmetic.
 */
size_t numz_gcd_magnitudes(uint64_t *output, const uint64_t *left, size_t left_count,
                           const uint64_t *right, size_t right_count, uint64_t *workspace);

/** @brief Borrowed extended reduction result; every span expires when its caller-owned workspace expires. */
typedef struct _numz_gcdext_view_t {
    const uint64_t *gcd; /**< Normalised non-negative GCD span, borrowed from the supplied storage. */
    const uint64_t *coefficient; /**< Absolute first-input coefficient, borrowed from the supplied storage. */
    size_t gcd_count; /**< Significant GCD words; zero only when both inputs are zero. */
    size_t coefficient_count; /**< Significant coefficient words; zero denotes a zero coefficient. */
    bool negative; /**< Sign of a non-zero coefficient. */
} numz_gcdext_view_t;

/** @brief Exact word-sized GCD and signed first-input coefficient, containing no owned storage. */
typedef struct _numz_gcdext_word_t {
    uint64_t gcd; /**< Non-negative greatest common divisor. */
    uint64_t coefficient; /**< Absolute first-input coefficient. */
    bool negative; /**< Sign of a non-zero first-input coefficient. */
} numz_gcdext_word_t;

/**
 * @brief Compute the exact extended reduction for two native unsigned magnitudes.
 * @param left First magnitude, including zero; not retained.
 * @param right Second magnitude, including zero; not retained.
 * @return Non-negative GCD and signed first-input coefficient; both-zero inputs return gcd zero and coefficient one.
 * No allocation or failure path exists. Coefficients are exact, no state is retained, and calls are thread-safe.
 */
numz_gcdext_word_t numz_gcdext_word(uint64_t left, uint64_t right);

/**
 * @brief Bound all coefficient, product and optional recursive half-GCD workspace for an extended reduction.
 * @param count Maximum significant input length, including zero.
 * @return Required 64-bit words, or SIZE_MAX when the size or byte count would overflow.
 * Allocates nothing and retains no state; independent calls are thread-safe.
 */
size_t numz_gcdext_storage_words(size_t count);

/**
 * @brief Reduce two magnitudes and retain their exact first-input Bezout coefficient.
 * @param storage Caller-owned writable span of numz_gcdext_storage_words(max(left_count,right_count)) words.
 * Before entry, place the first input at storage and the second at storage + 2*max(left_count,right_count) + 2.
 * @param left_count Normalised first-input length; zero denotes zero.
 * @param right_count Normalised second-input length; zero denotes zero.
 * @return Borrowed GCD and signed coefficient x satisfying gcd = left*x + right*y for some integer y.
 * No allocation, retained state or failure path exists for the stated bounds. All storage is scratch and
 * may be overwritten. Independent spans permit concurrent calls; partial overlaps with external data are unsupported.
 */
numz_gcdext_view_t numz_gcdext_magnitudes(uint64_t *storage, size_t left_count, size_t right_count);

/** @brief Measured private algorithm boundaries, in native 64-bit words. */
enum {
    NUMZ_HGCD_DISPATCH_WORDS = 256 /**< Minimum full operand length for half-GCD dispatch. */
};

/** @brief Borrowed reduction result; every matrix span remains valid until its workspace is reused. */
typedef struct _numz_hgcd_view_t {
    const uint64_t *entry[4]; /**< Non-negative inverse transformation in row-major order. */
    size_t count[4]; /**< Significant matrix-entry lengths; zero permits an unspecified pointer. */
    size_t first_count; /**< Significant length of the first reduced magnitude. */
    size_t second_count; /**< Significant length of the second reduced magnitude, possibly zero. */
    bool negative; /**< Whether the inverse transformation has determinant minus one. */
} numz_hgcd_view_t;

/**
 * @brief Bound recursive half-GCD storage, including all matrix and product scratch.
 * @param count Maximum significant operand length, at least two for a reduction.
 * @return Required words, or SIZE_MAX if the word or byte-allocation bound overflows.
 * No allocation or retained state is involved; independent calls are thread-safe.
 */
size_t numz_hgcd_storage_words(size_t count);

/**
 * @brief Reduce ordered non-zero magnitudes until the second occupies at most count/2+1 words.
 * @param first Destination for left_count+2 words, disjoint from both inputs, second and workspace.
 * @param second Destination for left_count+2 words, disjoint from inputs, first and workspace.
 * @param left Borrowed normalised larger magnitude, unchanged on return.
 * @param left_count Significant larger length, at least two.
 * @param right Borrowed normalised smaller magnitude, unchanged on return.
 * @param right_count Significant smaller length, at least two and no greater than left_count.
 * @param workspace Disjoint writable span of numz_hgcd_storage_words(left_count) words.
 * @return Exact reduced lengths and borrowed inverse matrix satisfying input = matrix * output.
 * Identity is returned when the second input already meets the stopping bound. There is no allocation
 * or failure path for valid spans. No storage is retained; independent calls may execute concurrently.
 */
numz_hgcd_view_t numz_hgcd_reduce(uint64_t *first, uint64_t *second,
                                 const uint64_t *left, size_t left_count,
                                 const uint64_t *right, size_t right_count, uint64_t *workspace);

/**
 * @brief Propose one recursive leading-third reduction without composing an unnecessary outer matrix.
 * @param first Disjoint destination for left_count words; unspecified when no proposal is accepted.
 * @param second Disjoint destination for left_count words; unspecified when no proposal is accepted.
 * @param left Borrowed normalised larger magnitude, unchanged on return.
 * @param left_count Significant larger length, at least NUMZ_HGCD_DISPATCH_WORDS.
 * @param right Borrowed normalised non-zero smaller magnitude, unchanged on return.
 * @param right_count Significant smaller length, no greater than left_count.
 * @param workspace Disjoint scratch of numz_hgcd_storage_words(left_count) words.
 * @return Borrowed inverse transformation and reduced lengths; count[1] is zero if no step is accepted.
 * A successful proposal strictly reduces both magnitudes and preserves their GCD. No allocation or
 * retained storage; independent spans may execute concurrently. Callers retain their Lehmer fallback.
 */
numz_hgcd_view_t numz_hgcd_step(uint64_t *first, uint64_t *second,
                               const uint64_t *left, size_t left_count,
                               const uint64_t *right, size_t right_count, uint64_t *workspace);
