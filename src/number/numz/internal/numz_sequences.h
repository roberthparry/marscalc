/**
 * @file numz_sequences.h
 * @brief Private Fibonacci, Lucas and partition algorithms with bounded scratch storage.
 *
 * Sequence implementations construct only their final numerical result. Callers
 * inside the numerical module share this declaration-only interface without
 * exposing concrete integer layouts. Application callers use number-t.h.
 */
#pragma once
#if !defined(MARS_NUMZ_SEQUENCES_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_SEQUENCES_INTERNAL_ACCESS immediately before this header"
#endif

#include <stddef.h>

#include "number-t.h"

/**
 * @brief Count unordered positive-integer summands through an exact packed recurrence.
 * @param n Non-negative integer to partition; zero has one empty partition.
 * @return Independently owned exact count, or invalid for allocation failure or an excessive storage bound
 * (EOVERFLOW). Release with num_destroy(). No borrowed storage or intermediate allocation survives return;
 * independent calls are reentrant and use no shared mutable state.
 */
number_t numz_partition(unsigned long n);

/**
 * @brief Compute an exact Fibonacci number using two squares per multiword doubling.
 * @param n Non-negative index, not retained; zero gives zero.
 * @return Independently owned exact integer, released with num_destroy(), or invalid on allocation
 * failure or workspace-size overflow (errno EOVERFLOW). No state is retained; independent calls are thread-safe.
 */
number_t numz_fibonacci(unsigned long n);

/**
 * @brief Compute adjacent Fibonacci values using the native prefix and shared square kernels.
 * @param n Non-negative index; F(-1) is one when n is zero.
 * @param current Owning output for F(n), distinct from previous; live or cleared on entry.
 * @param previous Owning output for F(n-1), live or cleared on entry.
 * @return Zero on success; -1 for invalid or aliased outputs, size or allocation failure, preserving both owners.
 * No workspace escapes. Release successful results with num_destroy(); independent calls are reentrant.
 */
int numz_fibonacci_pair(unsigned long n, number_t *current, number_t *previous);

/**
 * @brief Produce adjacent Lucas values from shared native prefixes and borrowed doubling scratch.
 * @param n Non-negative index; L(-1) is minus one when n is zero.
 * @param current Required owning destination for L(n), live or cleared.
 * @param previous Required owning destination for L(n-1), distinct from current.
 * @return Zero on success, -1 for invalid/aliased destinations, allocation failure or size overflow.
 * Destinations remain unchanged on failure; release successful values with num_destroy(). No input or
 * scratch is retained, and independent calls are reentrant.
 */
int numz_lucas_values(unsigned long n, number_t *current, number_t *previous);

/**
 * @brief Compute one Lucas value without a temporary destination owner or an unused predecessor.
 * @param n Non-negative index; zero gives two.
 * @return Independent exact integer released with num_destroy(), or invalid on allocation or size failure
 * (errno ENOMEM/EOVERFLOW). No state or scratch is retained; independent calls are reentrant.
 */
number_t numz_lucas(unsigned long n);

/**
 * @brief Allocate the final positive multiword Fibonacci result and fill it directly.
 * @param n Index greater than 186; smaller indices must use numz_fibonacci().
 * @return Independent owning integer released with num_destroy(), or invalid on allocation or size failure.
 * The integer representation remains private to its owner; calls retain no input or scratch storage.
 */
number_t numz_fibonacci_owned(unsigned long n);

/**
 * @brief Bound the entire final Fibonacci product span, including a possible leading zero word.
 * @param n Index greater than 186; not retained.
 * @return Sufficient output capacity in words for numz_fibonacci_words(), including both factors' rounded
 * word lengths. No allocation, retained state or failure occurs; independent calls are thread-safe.
 */
static inline size_t numz_fibonacci_storage_words(unsigned long n) {
    return 2 * ((n / 2 - n / 8 + 2) / 64 + 1);
}

/**
 * @brief Fill a caller-owned magnitude with the exact Fibonacci value at a multiword index.
 * @param n Index greater than 186.
 * @param output Writable disjoint storage of at least numz_fibonacci_storage_words(n) words, borrowed for this call.
 * @return Normalised non-zero word count, or zero on allocation or size failure. Output is unspecified on failure.
 * Scratch is released before return; independent calls are reentrant.
 */
size_t numz_fibonacci_words(unsigned long n, uint64_t *output);
