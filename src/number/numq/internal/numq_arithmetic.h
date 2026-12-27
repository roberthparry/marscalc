/**
 * @file numq_arithmetic.h
 * @brief Private reduced word-product entries shared by numq ownership and selected arithmetic kernels.
 *
 * Only numq sources consume these declarations. Kernels pass scalar magnitudes and return an independent
 * canonical rational owner; they never inspect its private storage. Other modules use the declaration-only
 * number rational interface, and public callers use number-t.h.
 */
#pragma once
#if !defined(MARS_NUMQ_ARITHMETIC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMQ_ARITHMETIC_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stdint.h>

/** @brief Private rational owner, released with numq_free() through the owning module's interface. */
typedef struct _numq_t numq_t;

/**
 * @brief Capture a proved coprime pair of native magnitudes without repeating reduction.
 * @param numerator Non-negative magnitude, captured by value; zero normalises to 0/1.
 * @param denominator Positive coprime denominator, captured by value.
 * @param negative Whether a non-zero numerator is negative.
 * @return Independent owner released with numq_free(), or NULL with ENOMEM/EOVERFLOW; no input is retained.
 * Caller proves denominator positivity and coprimality. Calls are reentrant and ordinary publication follows capture.
 */
numq_t *numq_capture_pair(unsigned __int128 numerator, unsigned __int128 denominator, bool negative);

/**
 * @brief Cross-cancel and multiply two canonical fractions with full native-word components.
 * @param left_n First unsigned numerator; zero is permitted with its canonical denominator one.
 * @param left_d First positive denominator, coprime to left_n.
 * @param right_n Second unsigned numerator; zero follows the same canonical rule.
 * @param right_d Second positive denominator, coprime to right_n.
 * @param negative Requested result sign; zero remains non-negative.
 * @return Independent canonical owner released with numq_free(), or NULL on allocation failure.
 * All inputs are captured by value; no scratch or borrowed storage escapes. Independent calls are reentrant.
 */
numq_t *numq_multiply_words(uint64_t left_n, uint64_t left_d, uint64_t right_n, uint64_t right_d, bool negative);
