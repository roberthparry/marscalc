/**
 * @file numz_multiply_fft_fermat.h
 * @brief Private exact multiplication experiment with power-of-two roots modulo a Fermat ring.
 *
 * Integer kernels and their differential tests supply borrowed word spans and
 * complete caller-owned scratch. The implementation splits inputs into word
 * blocks, convolves them modulo2^K+1 and reconstructs the full integer product.
 * Large balanced ordinary products select this strategy through the private
 * multiplication dispatcher. Its point-product strategies share the same residue
 * and scratch contracts here. There is no public Fourier interface. Applications use number-t.h.
 */
#pragma once
#if !defined(MARS_NUMZ_MULTIPLY_FFT_FERMAT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_MULTIPLY_FFT_FERMAT_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/**
 * @brief Bound complete Fermat multiplication scratch for an explicit or automatically selected split.
 * @param left_count Normalised first-input length in native64-bit words.
 * @param right_count Normalised second-input length in native64-bit words.
 * @param split_log2 Zero for the private automatic plan, otherwise the transform logarithm from2 through12.
 * @return Caller-owned scratch word count covering both automatically selected product/square plans;
 * zero for either empty input, or SIZE_MAX for invalid/unsupported sizes.
 * Combined non-empty inputs are limited to2^20 words. No allocation, mutation or retained state occurs.
 * Independent queries are thread-safe.
 */
size_t numz_multiply_fft_fermat_split_workspace_words(size_t left_count, size_t right_count, unsigned split_log2);

/**
 * @brief Multiply normalised magnitudes through an explicit Fermat convolution plan.
 * @param output Required storage for left_count+right_count words, disjoint from inputs and workspace.
 * @param left Borrowed least-significant-first words, unchanged by the call.
 * @param left_count Significant first-input length.
 * @param right Borrowed second-input words; input spans may overlap each other, including an exact square.
 * @param right_count Significant second-input length.
 * @param split_log2 Zero for automatic planning, otherwise a transform logarithm from2 through12.
 * @param workspace Disjoint caller-owned storage of at least the corresponding queried word count.
 * @return Normalised product length, zero for either empty input, or SIZE_MAX for unsupported sizes or missing
 * non-empty spans, preserving output on failure. Empty inputs permit NULL spans and perform no accesses.
 * No allocation or storage ownership escapes; independent calls with disjoint scratch are thread-safe.
 */
size_t numz_multiply_fft_fermat_split(uint64_t *output, const uint64_t *left, size_t left_count,
                                      const uint64_t *right, size_t right_count, unsigned split_log2,
                                      uint64_t *workspace);

/**
 * @brief Bound scratch using the private automatic Fermat multiplication plan.
 * @param left_count Normalised first-input word count.
 * @param right_count Normalised second-input word count.
 * @return Scratch words covering both automatic product/square plans, zero for either empty input,
 * or SIZE_MAX for unsupported sizes or overflow.
 * No allocation, mutation or retained state occurs. Independent queries are thread-safe.
 */
size_t numz_multiply_fft_fermat_workspace_words(size_t left_count, size_t right_count);

/**
 * @brief Bound automatic transform scratch for every input up to a maximum length.
 * @param maximum_count Greatest single-input word count; values above the automatic transform limit are clamped.
 * @return Sufficient scratch words for all admitted smaller products, or SIZE_MAX if a bound overflows.
 * Zero needs no scratch. Planning examines the bounded set of transform splits and modular-reduction boundaries;
 * it allocates nothing and retains no state. Intended for enclosing recursive workspace bounds, not applications.
 * Independent queries are thread-safe.
 */
size_t numz_multiply_fft_fermat_bound_workspace_words(size_t maximum_count);

/**
 * @brief Multiply normalised magnitudes using the private automatic Fermat plan.
 * @param output Required disjoint storage for left_count+right_count product words.
 * @param left Borrowed first magnitude, unchanged on return.
 * @param left_count Significant first-input word count.
 * @param right Borrowed second magnitude; may overlap left, including an exact square.
 * @param right_count Significant second-input word count.
 * @param workspace Disjoint caller-owned scratch of at least the corresponding queried size.
 * @return Normalised product length, zero for either empty input, or SIZE_MAX for unsupported sizes or missing
 * non-empty spans, without changing output on failure. Empty inputs permit NULL spans and perform no accesses.
 * No allocation or retained state; independent calls with disjoint scratch are thread-safe.
 */
size_t numz_multiply_fft_fermat(uint64_t *output, const uint64_t *left, size_t left_count,
                                const uint64_t *right, size_t right_count, uint64_t *workspace);

/**
 * @brief Bound all scratch for one modular point product.
 * @param words Positive modulus exponent in native64-bit words; K=64*words.
 * @return Scratch words, or SIZE_MAX for zero, overflow or unsupported recursive scratch bounds.
 * No allocation, mutation or retained state. Independent calls are thread-safe.
 */
size_t numz_multiply_fft_fermat_mod_workspace_words(size_t words);

/**
 * @brief Multiply low-word residues modulo2^(64*words)+1.
 * @param output Required words+1 writable canonical residue, whose top word is zero except for2^K itself.
 * It may equal either input exactly, but must be disjoint from workspace.
 * @param left Borrowed words-word magnitude below2^K, unchanged except where explicitly aliased with output.
 * @param right Borrowed words-word magnitude below2^K; may equal left for a square.
 * @param words Positive modulus exponent in words.
 * @param square Whether both inputs denote the same magnitude; enables independent square kernels.
 * @param workspace Disjoint caller-owned scratch of at least the queried size; contents unspecified afterwards.
 * @return Nothing; no allocation, failure or retained state for valid queried sizes and disjoint spans.
 * Partial output/input overlap is unsupported. Independent calls with disjoint scratch are thread-safe.
 */
void numz_multiply_fft_fermat_mod(uint64_t *output, const uint64_t *left, const uint64_t *right,
                                  size_t words, bool square, uint64_t *workspace);
