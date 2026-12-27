/**
 * @file number_random.h
 * @brief Declaration-only native random-stream facilities shared by the Number samplers and their tests.
 *
 * The stream layout and lazy comparison storage remain private to their implementations. Public callers
 * use num_rand(), num_rand_norm() or the reproducible integer interface in number-t.h. These facilities
 * supply numerical pseudo-random sampling, with no cryptographic guarantee or external numerical engine.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once

#if !defined(MARS_NUMBER_RANDOM_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_RANDOM_INTERNAL_ACCESS immediately before including number_random.h"
#endif

#include "number-t.h"

/** @brief Private finite owner returned by native sampling; release it with numf_free(). */
typedef struct _numf_t numf_t;

/**
 * @brief Obtain the automatically seeded stream belonging to the calling thread.
 * @return Borrowed live stream, or NULL with the entropy or fork-registration error in errno.
 * The pointer is neither retained beyond the thread nor freed by the caller. A child process reseeds
 * before its first automatic draw; separate threads have independent storage and require no locking.
 */
num_random_t *num_random_automatic_stream(void);

/**
 * @brief Advance a live native stream by one uniformly distributed 64-bit word.
 * @param random Required borrowed mutable stream, exclusively accessed during the call.
 * @return The next word; no allocation, failure or ownership transfer occurs. Automatic seeding must
 * have succeeded already, or the caller must supply a live num_random_new() stream.
 */
uint64_t num_random_word(num_random_t *random);

/**
 * @brief Sample a standard normal and round its lazily generated binary expansion once, to nearest even.
 * @param random Required borrowed mutable native stream, exclusively accessed during the call.
 * @param precision Valid non-zero significant binary precision, independent of the process default.
 * @return Independent finite numf_free() owner, or NULL with EINVAL, ENOMEM or EOVERFLOW. Failure may
 * advance the stream. Integer comparisons implement Karney's continuous sampler without a precision
 * dependent tail cut-off; unrepresentable storage or integer-part counters fail instead of clipping.
 * No spare deviate survives a call and no default or host rounding mode is changed.
 */
numf_t *num_random_normal(num_random_t *random, size_t precision);
