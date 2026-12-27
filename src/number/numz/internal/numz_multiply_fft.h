/**
 * @file numz_multiply_fft.h
 * @brief Private exact transform multiplication over three finite prime fields.
 *
 * The integer implementation and differential benchmarks supply disjoint word
 * spans and caller-owned scratch. Radix2^32 coefficients are reconstructed
 * exactly by the Chinese remainder theorem. Three primes below2^29 allow
 * bounded lazy residues below twice the prime within transform stages. This experimental kernel allocates
 * nothing and does not select itself in the ordinary numerical dispatcher.
 * Applications use number-t.h rather than this private interface.
 */
#pragma once
#if !defined(MARS_NUMZ_MULTIPLY_FFT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_MULTIPLY_FFT_INTERNAL_ACCESS immediately before including numz_multiply_fft.h"
#endif

#include <stddef.h>
#include <stdint.h>

/**
 * @brief Apply one complete transform stage to packed Montgomery residues.
 * @param[in,out] data Caller-owned packed uint32_t residues, accessed without type punning.
 * @param count Total residue count, a power of two at least width.
 * @param width Radix stage width, a power of two at least two, dividing count.
 * @param[in] roots Disjoint packed half-width powers of the stage root, unchanged on return.
 * @param modulus Odd transform prime below2^29; inputs are below twice modulus and roots below modulus.
 * @param negative_inverse Negative inverse of modulus modulo2^32.
 * @return Nothing; Montgomery residues remain below twice modulus in the same span.
 * No allocation, failure or retained state. Independent buffers permit concurrent calls.
 */
typedef void (*numz_multiply_fft_stage_t)(unsigned char *data, size_t count, size_t width,
                                       const unsigned char *roots, uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Multiply packed Montgomery residues pointwise into the first span.
 * @param[in,out] left Caller-owned packed uint32_t residues, replaced by reduced products.
 * @param[in] right Equally sized borrowed residue span; may equal left exactly.
 * @param count Residue count; zero performs no accesses.
 * @param modulus Odd transform prime below2^29; input residues are below twice modulus.
 * @param negative_inverse Negative inverse of modulus modulo2^32.
 * @return Nothing; result residues are below twice modulus. No allocation, failure or retained state.
 * Partial overlap is unsupported.
 * Independent spans may be processed concurrently.
 */
typedef void (*numz_multiply_fft_pointwise_t)(unsigned char *left, const unsigned char *right, size_t count,
                                           uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Fill consecutive packed Montgomery powers from exponent zero.
 * @param[out] roots Caller-owned count-residue output span; zero permits NULL.
 * @param count Number of consecutive powers.
 * @param root Reduced Montgomery representation of the base.
 * @param one Canonical starting value, normally Montgomery unity; an ordinary seed produces ordinary powers.
 * @param modulus Odd transform prime below2^29, greater than root and one.
 * @param negative_inverse Negative inverse of modulus modulo2^32.
 * @return Nothing; no allocation, failure or retained state. Independent output spans are thread-safe.
 */
typedef void (*numz_multiply_fft_powers_t)(unsigned char *roots, size_t count, uint32_t root, uint32_t one,
                                        uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Import complete words into a zero-padded packed Montgomery digit span.
 * @param output Caller-owned packed output of count residues; zero count permits NULL.
 * @param count Residue capacity, at least twice words.
 * @param input Borrowed native64-bit words; zero words permits NULL.
 * @param words Complete input word count, unchanged by the call.
 * @param modulus Odd transform prime below2^29.
 * @param negative_inverse Negative inverse of modulus modulo2^32.
 * @param square Montgomery conversion factor2^64 modulo modulus.
 * @return Nothing; all storage is borrowed and no allocation, failure or retained state exists.
 * Input and output are disjoint; independent calls are thread-safe.
 */
typedef void (*numz_multiply_fft_import_t)(unsigned char *output, size_t count, const uint64_t *input, size_t words,
                                        uint32_t modulus, uint32_t negative_inverse, uint32_t square);

/**
 * @brief Scale a packed span by a canonical factor with Montgomery reduction.
 * @param data Caller-owned packed residue span, replaced by its scaled residues; zero count permits NULL.
 * @param count Residue count.
 * @param factor Reduced scalar, either Montgomery encoded or ordinary as required by the caller.
 * @param modulus Odd transform prime below2^29; residues are below twice modulus and factor below modulus.
 * @param negative_inverse Negative inverse modulo2^32.
 * @return Nothing; canonical output loses one Montgomery factor. No allocation, failure or retained state.
 * Independent spans permit concurrent calls.
 */
typedef void (*numz_multiply_fft_scale_t)(unsigned char *data, size_t count, uint32_t factor,
                                       uint32_t modulus, uint32_t negative_inverse);

/** @brief Immutable private stage operations; no storage ownership or mutable backend state. */
typedef struct {
    /** @brief Forward decimation-in-frequency stage using the supplied root powers. */
    numz_multiply_fft_stage_t forward;
    /** @brief Inverse decimation-in-time stage using the supplied inverse root powers. */
    numz_multiply_fft_stage_t inverse;
    /** @brief Reduced pointwise products in the common bit-reversed order. */
    numz_multiply_fft_pointwise_t pointwise;
    /** @brief Consecutive powers without a serial dependency between every output residue. */
    numz_multiply_fft_powers_t powers;
    /** @brief Exact conversion from native integer words to packed field residues. */
    numz_multiply_fft_import_t import;
    /** @brief Contiguous exact scaling, including inverse-length normalisation. */
    numz_multiply_fft_scale_t scale;
    /** @brief Final inverse stage with ordinary scaled roots, producing canonical ordinary residues. */
    numz_multiply_fft_stage_t normalise;
} numz_multiply_fft_methods_t;

/**
 * @brief Finish an inverse transform and remove its Montgomery encoding and length factor together.
 * @param data Caller-owned packed residues below twice modulus, changed in place.
 * @param count Power-of-two total count, at least two, equal to width.
 * @param width Complete final-stage width, equal to count.
 * @param roots Disjoint ordinary powers scaled by the inverse count; roots[0] is the inverse count.
 * @param modulus Odd transform prime below2^29, greater than every root.
 * @param negative_inverse Negative inverse modulo2^32.
 * @return Nothing; output is canonical ordinary residues. No allocation, failure or retained state.
 * Independent spans are thread-safe; all storage remains borrowed.
 */
void numz_multiply_fft_normalise_c(unsigned char *data, size_t count, size_t width, const unsigned char *roots,
                                  uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Apply portable importing described by numz_multiply_fft_import_t.
 * @param output Caller-owned packed residues, disjoint from input; zero count permits NULL.
 * @param count Capacity in residues, at least twice words.
 * @param input Borrowed input words; zero words permits NULL.
 * @param words Number of complete64-bit words.
 * @param modulus Transform prime below2^29.
 * @param negative_inverse Negative inverse modulo2^32.
 * @param square Montgomery factor2^64 modulo modulus.
 * @return Nothing; no allocation, failure or retained state. Independent spans are thread-safe.
 */
void numz_multiply_fft_import_c(unsigned char *output, size_t count, const uint64_t *input, size_t words,
                               uint32_t modulus, uint32_t negative_inverse, uint32_t square);

/**
 * @brief Apply portable scaling described by numz_multiply_fft_scale_t.
 * @param data Caller-owned packed residues; zero count permits NULL.
 * @param count Residue count.
 * @param factor Reduced scalar with encoding selected by the caller.
 * @param modulus Transform prime below2^29, greater than factor; residues are below twice modulus.
 * @param negative_inverse Negative inverse modulo2^32.
 * @return Nothing; no allocation, failure or retained state. Independent spans are thread-safe.
 */
void numz_multiply_fft_scale_c(unsigned char *data, size_t count, uint32_t factor,
                              uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Fill portable powers described by numz_multiply_fft_powers_t.
 * @param roots Caller-owned packed output residues; zero count permits NULL.
 * @param count Number of consecutive powers, beginning with the supplied seed.
 * @param root Reduced Montgomery base.
 * @param one Canonical starting seed, either Montgomery encoded or ordinary.
 * @param modulus Transform prime below2^29, greater than root and one.
 * @param negative_inverse Negative inverse modulo2^32.
 * @return Nothing; no allocation, failure or retained state. Independent spans are thread-safe.
 */
void numz_multiply_fft_powers_c(unsigned char *roots, size_t count, uint32_t root, uint32_t one,
                              uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Apply the portable forward stage described by numz_multiply_fft_stage_t.
 * @param data Writable packed residues; all spans remain caller-owned.
 * @param count Total power-of-two residue count.
 * @param width Power-of-two stage width dividing count, at least two.
 * @param roots Disjoint borrowed half-width Montgomery root powers.
 * @param modulus Transform prime below2^29; residues are below twice modulus, roots below modulus.
 * @param negative_inverse Negative inverse modulo2^32.
 * @return Nothing; no allocation, failure or retained state. Independent spans are thread-safe.
 */
void numz_multiply_fft_forward_c(unsigned char *data, size_t count, size_t width, const unsigned char *roots,
                                uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Apply the portable inverse stage described by numz_multiply_fft_stage_t.
 * @param data Writable packed residues; all spans remain caller-owned.
 * @param count Total power-of-two residue count.
 * @param width Power-of-two stage width dividing count, at least two.
 * @param roots Disjoint borrowed half-width inverse Montgomery root powers.
 * @param modulus Transform prime below2^29; residues are below twice modulus, roots below modulus.
 * @param negative_inverse Negative inverse modulo2^32.
 * @return Nothing; no allocation, failure or retained state. Independent spans are thread-safe.
 */
void numz_multiply_fft_inverse_c(unsigned char *data, size_t count, size_t width, const unsigned char *roots,
                                uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Apply portable pointwise multiplication described by numz_multiply_fft_pointwise_t.
 * @param left Writable packed residues; replaced by the exact reduced pointwise products.
 * @param right Equally sized borrowed residues; may equal left exactly.
 * @param count Residue count; zero performs no accesses.
 * @param modulus Transform prime below2^29; residues are below twice modulus.
 * @param negative_inverse Negative inverse modulo2^32.
 * @return Nothing; no allocation, failure or retained state. Partial overlap is unsupported.
 * Independent buffers are thread-safe.
 */
void numz_multiply_fft_pointwise_c(unsigned char *left, const unsigned char *right, size_t count,
                                  uint32_t modulus, uint32_t negative_inverse);

/**
 * @brief Select optional native transform operations when the processor and operating system support them.
 * @return Borrowed process-lifetime immutable methods, or NULL for portable fallback. No ownership transfers.
 * @note Defined only by the native build. The selection allocates nothing, retains no caller data and is thread-safe.
 */
const numz_multiply_fft_methods_t *numz_multiply_fft_native_methods(void);

/**
 * @brief Bound the complete scratch for an exact finite-field transform product.
 * @param left_count First normalised input length in64-bit words.
 * @param right_count Second normalised input length in64-bit words.
 * @return Scratch words, zero if either input is empty, or SIZE_MAX for unsupported sizes or overflow.
 * @note At most2^21 radix2^32 transform positions are supported. Each coefficient
 * is below2^84; the product of the three primes exceeds2^84. No allocation,
 * mutation or retained state occurs; independent calls are thread-safe.
 */
size_t numz_multiply_fft_workspace_words(size_t left_count, size_t right_count);

/**
 * @brief Multiply borrowed normalised magnitudes using exact finite-field transforms.
 * @param[out] output Disjoint writable storage for left_count+right_count words.
 * @param[in] left Borrowed least-significant-first magnitude, unchanged on return.
 * @param left_count Significant first-input words.
 * @param[in] right Borrowed second magnitude; may overlap left, including an exact square.
 * @param right_count Significant second-input words; either operand may be longer.
 * @param[in,out] workspace Disjoint caller-owned storage of at least the queried scratch word count.
 * Its byte contents are unspecified afterwards; declared uint64_t arrays are supported without type punning.
 * @return Significant product words, zero for an empty input, or SIZE_MAX for unsupported sizes or
 * a missing non-empty span, leaving output unchanged in those failure cases.
 * @note Empty inputs permit NULL spans and perform no accesses. Valid non-empty inputs are normalised.
 * No allocation or state escapes. Independent disjoint calls may run concurrently.
 */
size_t numz_multiply_fft(uint64_t *output, const uint64_t *left, size_t left_count,
                                const uint64_t *right, size_t right_count, uint64_t *workspace);
