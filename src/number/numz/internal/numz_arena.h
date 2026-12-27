/**
 * @file numz_arena.h
 * @brief Declaration-only scratch scopes and inspection for the independent numerical experiment.
 *
 * Owning arithmetic borrows aligned word spans through stack-allocated LIFO
 * scope tokens. Blocks and arena control storage remain opaque. Tests inspect
 * read-only counters without duplicating allocator representations. Internal
 * consumers select arenas through number_core.h; public callers use only
 * the numerical lifecycle and arithmetic in number-t.h.
 */
#pragma once

#if !defined(MARS_NUMZ_ARENA_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_ARENA_INTERNAL_ACCESS immediately before including numz_arena.h"
#endif

#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"

/** @brief Opaque backing block, owned exclusively by an arena. */
typedef struct _numz_arena_block_t numz_arena_block_t;

/** @brief Stack-owned scope token; zero-initialise before use and release strictly in reverse acquisition order. */
typedef struct _numz_arena_scope_t numz_arena_scope_t;

/** @brief Borrowed span and opaque checkpoint bookkeeping; only words is intended for arithmetic access. */
struct _numz_arena_scope_t {
    /** @brief Borrowed 16-byte-aligned word span, valid until this scope is released; NULL for an empty span. */
    uint64_t *words;
    /** @brief Retained arena while active, otherwise NULL. */
    number_arena_t *arena;
    /** @brief Enclosing active token, or NULL; not owned. */
    numz_arena_scope_t *parent;
    /** @brief Opaque preceding block checkpoint; not owned. */
    numz_arena_block_t *previous_block;
    /** @brief Preceding block's occupied word count. */
    size_t previous_used;
    /** @brief Enclosing scopes' live requested words. */
    size_t previous_live;
};

/** @brief Read-only counters copied from an arena; no pointers or storage are borrowed by the view. */
typedef struct {
    /** @brief Current retained word-buffer capacity. */
    size_t reserved_words;
    /** @brief Words requested by active scopes, excluding alignment padding. */
    size_t live_words;
    /** @brief Largest simultaneous live requested-word count. */
    size_t peak_words;
    /** @brief Cached blocks, including the inline block. */
    size_t blocks;
    /** @brief Successful heap-block allocations over this arena's lifetime. */
    size_t allocations;
    /** @brief Owned value, caller and active-scope references. */
    size_t references;
} numz_arena_view_t;

/**
 * @brief Retain an arena for an associated value or another internal owner.
 * @param arena Borrowed arena, or NULL for ordinary storage.
 * @return true on success, including NULL; false if the reference counter would overflow, without mutation.
 * @note Release each successful non-NULL retained reference with num_arena_free(); shared use is serialised.
 */
bool numz_arena_retain(number_arena_t *arena);

/**
 * @brief Acquire an aligned word span and save the enclosing arena position.
 * @param arena Borrowed non-NULL arena, retained for the scope's lifetime.
 * @param count Requested words; zero creates an empty but properly nested scope.
 * @param[out] scope Zero-initialised or previously released token, borrowed until release.
 * @return true on success, false for invalid arguments, active token, capacity/byte-limit overflow or allocation
 * failure. A failed request leaves the token, live spans, arena position and references unchanged.
 * @note Returned words are uninitialised. Growth never relocates a live span. No numerical value may retain
 * these words after release. Nested requests use the same arena and must be released in LIFO order.
 */
bool numz_arena_acquire(number_arena_t *arena, size_t count, numz_arena_scope_t *scope);

/**
 * @brief Release the innermost scope and restore the enclosing arena position.
 * @param scope Active innermost token; cleared on success. NULL, inactive and out-of-order tokens are rejected.
 * @return true on success, false without mutation for an invalid release.
 * @note All pointers obtained from this scope expire. The final scope reference may destroy an otherwise
 * unreferenced arena. Releasing an outermost scope keeps the largest cached block ready for the next operation.
 */
bool numz_arena_release(numz_arena_scope_t *scope);

/**
 * @brief Copy read-only allocator counters for tests and developer measurements.
 * @param arena Borrowed arena.
 * @param[out] view Writable independent counter snapshot.
 * @return true on success, false for NULL arguments without modifying the destination.
 * @note The snapshot owns no resources; access to a shared arena must be serialised.
 */
bool numz_arena_inspect(const number_arena_t *arena, numz_arena_view_t *view);

/**
 * @brief Inspect a numerical value's independently owned persistent word capacity.
 * @param value Borrowed value, or NULL.
 * @return Persistent word capacity, or zero for NULL; shared arena storage is excluded.
 * @note No allocation, retained storage or mutation. Concurrent writes to the value require synchronisation.
 */
size_t numz_value_capacity_words(const number_t *value);
