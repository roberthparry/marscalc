/**
 * @file number_core.h
 * @brief Controlled word import, inspection and scratch policy for the Number implementation.
 *
 * The owning integer implementation, differential tests and developer benchmarks share these
 * declarations. They expose no numerical or allocator layout. Application callers construct,
 * clone, destroy and calculate with numbers through number-t.h; they never select arenas.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once

#if !defined(MARS_NUMBER_CORE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_CORE_INTERNAL_ACCESS immediately before including number_core.h"
#endif

#include <stddef.h>
#include <stdint.h>

#include "number-t.h"

/** @brief Opaque reusable scratch arena; release a caller-owned reference with num_arena_free(). */
typedef struct _number_arena_t number_arena_t;

/**
 * @brief Add into reusable compatible numerical storage, without allocating a result handle.
 * @param left Borrowed first operand, required to be live.
 * @param right Borrowed second operand, required to be live.
 * @param result Borrowed live destination, which may alias either operand.
 * @return true on success; false for NULL, invalid/incompatible handles or allocation failure,
 * preserving result numerically. No operand storage is retained; shared values require serialisation.
 */
bool num_add_into(const number_t *left, const number_t *right, number_t *result);

/**
 * @brief Subtract into reusable compatible numerical storage.
 * @param left Borrowed live minuend.
 * @param right Borrowed live subtrahend.
 * @param result Borrowed live destination, which may alias either operand.
 * @return true on success; false for NULL, invalid/incompatible handles or allocation failure,
 * preserving result numerically. No operand storage is retained; shared values require serialisation.
 */
bool num_sub_into(const number_t *left, const number_t *right, number_t *result);

/**
 * @brief Multiply into reusable compatible numerical storage.
 * @param left Borrowed live first operand.
 * @param right Borrowed live second operand; may equal left for a square.
 * @param result Borrowed live destination, which may alias either operand.
 * @return true on success; false for NULL, invalid/incompatible handles or allocation failure,
 * preserving result numerically. No operand storage is retained; shared values require serialisation.
 */
bool num_mul_into(const number_t *left, const number_t *right, number_t *result);

/**
 * @brief Compute a non-negative integer GCD into reusable compatible storage.
 * @param left Borrowed live signed integer, including zero.
 * @param right Borrowed live signed integer, including zero.
 * @param result Borrowed live destination, which may alias either input; its scratch policy is retained.
 * @return true on success; false for NULL, invalid/incompatible handles or allocation failure,
 * preserving result numerically. Persistent capacity may grow on failure. gcd(0,0) is zero.
 * @note No input storage is retained; shared values or arenas require serialisation.
 */
bool num_gcd_into(const number_t *left, const number_t *right, number_t *result);

/**
 * @brief Divide integers into two reusable destinations with a quotient truncated towards zero.
 * @param dividend Borrowed live dividend.
 * @param divisor Borrowed live non-zero divisor.
 * @param quotient Borrowed live quotient destination, distinct from remainder; may alias either operand.
 * @param remainder Borrowed live remainder destination, distinct from quotient; may alias either operand.
 * @return true on success; false preserves both numerical destinations for NULL, invalid/incompatible handles,
 * coincident destinations, zero divisor or allocation failure. Persistent capacities may grow on failure.
 * @note No operand storage is retained. Shared values and associated arenas require serialisation.
 */
bool num_divmod_into(const number_t *dividend, const number_t *divisor,
                         number_t *quotient, number_t *remainder);

/**
 * @brief Replace an already live destination without constructing a fresh handle.
 * @param number Borrowed live destination; its private storage policy is retained.
 * @param value Signed native input to capture exactly.
 * @return true on success; false for NULL, invalid destination or allocation failure, preserving its value.
 * @note Allocates no handle; numerical storage may grow. Concurrent mutation requires serialisation.
 */
bool num_set_long_into(number_t *number, long value);

/**
 * @brief Inspect the sign through a borrowed optional handle pointer.
 * @param value Borrowed real value, or NULL; no numerical storage is retained or modified.
 * @return -1, 0 or 1; zero for NULL or invalid input. Allocates nothing.
 */
int num_sign_of(const number_t *value);

/**
 * @brief Create a reusable scratch arena with a small inline buffer.
 * @return Owned arena reference, or NULL on allocation failure. Release with num_arena_free().
 * @note Arenas own only temporary workspace. Operations sharing an arena must be serialised.
 */
number_arena_t *num_arena_new(void);

/**
 * @brief Release one owned arena reference.
 * @param arena Owned reference, or NULL. Associated values and active internal scopes retain their own references.
 * @return Nothing. The final reference releases all cached scratch blocks and the arena itself.
 * @note This does not release or invalidate any number's persistent value storage.
 */
void num_arena_free(number_arena_t *arena);

/**
 * @brief Obtain the arena's currently retained scratch capacity in bytes.
 * @param arena Borrowed arena, or NULL.
 * @return Cached word-buffer capacity, including its inline buffer; zero for NULL. Control metadata is excluded.
 * @note No allocation or mutation; concurrent access to the same arena requires synchronisation.
 */
size_t num_arena_capacity(const number_arena_t *arena);

/**
 * @brief Set a ceiling on retained scratch-buffer capacity.
 * @param arena Borrowed arena, which must be idle.
 * @param bytes Maximum cached word-buffer bytes, rounded down to whole words; must cover existing capacity.
 * @return true on success, false for NULL, active scopes or a limit below existing capacity, without mutation.
 * @note The default limit is the addressable allocation bound. Trim the arena before reducing its cached capacity.
 */
bool num_arena_set_limit(number_arena_t *arena, size_t bytes);

/**
 * @brief Release an idle arena's cached heap blocks, retaining its inline buffer and configured limit.
 * @param arena Borrowed arena, or NULL.
 * @return true on success, false for NULL or an active scope, without mutation.
 * @note Associated numerical values remain valid. Independent arenas may be trimmed concurrently.
 */
bool num_arena_trim(number_arena_t *arena);

/**
 * @brief Allocate a zero integer whose temporary arithmetic uses a shared scratch arena.
 * @param arena Borrowed arena retained by the value; NULL selects ordinary per-result workspace.
 * @return Independently owned value, or an invalid handle on allocation/reference-count failure.
 * Release with num_destroy().
 * @note Persistent digits never belong to the arena. The caller may release its arena reference before the value.
 * Arithmetic uses the result's arena; division prefers the quotient's arena, then the remainder's arena.
 * Values sharing an arena require serialised operations, even when their numerical storage is independent.
 */
number_t num_new_with_arena(number_arena_t *arena);

/**
 * @brief Import a signed magnitude as least-significant-first native 64-bit words.
 * @param value Destination handle; must be non-NULL and denote a live value.
 * @param words Source words, borrowed for this call; may be NULL when count is zero.
 * @param count Source word count; leading zero words are discarded.
 * @param negative Whether a non-zero magnitude is negative. Zero has no sign.
 * @return true on success; false for invalid arguments or allocation failure, leaving value unchanged.
 */
bool num_set_words(number_t *value, const uint64_t *words, size_t count, bool negative);

/**
 * @brief Copy an integer without sharing its storage.
 * @param result Destination; may equal value.
 * @param value Borrowed source.
 * @return true on success, false for NULL arguments or allocation failure; result is unchanged on failure.
 * @note This private reusable-copy operation changes only the numerical value, preserving the
 * destination's scratch-arena association. Invalid handles are rejected without mutation.
 */
bool num_copy(number_t *result, const number_t *value);

/**
 * @brief Obtain the number of significant 64-bit words.
 * @param value Borrowed value, or NULL.
 * @return Significant word count; zero for zero or NULL.
 */
size_t num_word_count(const number_t *value);

/**
 * @brief Read one magnitude word without exposing private storage.
 * @param value Borrowed value, or NULL.
 * @param index Least-significant-first word index.
 * @return The word, or zero when value is NULL or index is out of range.
 */
uint64_t num_word(const number_t *value, size_t index);
