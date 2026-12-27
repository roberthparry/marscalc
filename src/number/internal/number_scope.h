/**
 * @file number_scope.h
 * @brief Declaration-only ownership registration and inspection for numerical temporary scopes.
 *
 * Heap backends register successful allocations and unregister them before release.
 * The tracker owns no concrete layouts: stable records and an address index remain
 * private to number_scope.c. Tests inspect counters without duplicating that storage.
 * Numerical owner allocation separately recycles bounded released raw blocks; its aligned
 * capacity prefix never depends on a numerical value's current digit count.
 * Ordinary consumers use the num_scope_* lifecycle in number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once

#if !defined(MARS_NUMBER_SCOPE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_SCOPE_INTERNAL_ACCESS immediately before including number_scope.h"
#endif

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

/**
 * @brief Allocate independent aligned raw storage for a numerical owner.
 * @param bytes Positive required writable capacity; no value or source address is retained.
 * @return Uninitialised storage of at least bytes, or NULL with ENOMEM/EOVERFLOW. Release only with
 * num_owned_release(), never free(). The private capacity prefix remains independent of numerical
 * metadata. Released small blocks may be recycled within a 512-KiB per-thread bound, including their
 * prefixes. Thread/process cleanup releases idle blocks. Defaults and host mode are unchanged;
 * independent allocations are reentrant.
 */
void *num_owned_allocate(size_t bytes);

/**
 * @brief End the lifetime of one raw numerical owner allocation.
 * @param allocation Unique num_owned_allocate() result or NULL, consumed and unusable afterwards.
 * @return Nothing; retains only bounded released storage, otherwise returns it to malloc. Actual
 * reserved capacity comes from the allocation prefix, including after numerical metadata shrinks.
 * Thread/process cleanup releases idle storage. No numerical result is interpreted or reused, no
 * numerical owner is constructed, and errno, defaults and host mode remain unchanged. Independent
 * allocations may be released concurrently; each allocation must be released exactly once.
 */
void num_owned_release(void *allocation);

/**
 * @brief Release idle numerical allocation blocks without touching any live owner.
 * @return Nothing; all existing allocations, thread cleanup registration, errno and numerical defaults
 * remain unchanged. Subsequent allocation starts with empty free lists. Native allocation-failure
 * fixtures use this to establish a deterministic cold allocator. Only the calling thread is affected;
 * no other thread's cache or numerical value is inspected.
 */
void num_owned_release_idle_storage(void);

/** @brief Calling thread's innermost scope, or NULL; only the scope implementation may change it.
 * Native x86-64 entries already require initial-exec TLS; their C consumers use the same access model. */
extern _Thread_local num_scope_t *num_scope_current
#if defined(__x86_64__) && defined(__linux__)
    __attribute__((tls_model("initial-exec")))
#endif
    ;

/**
 * @brief Register a newly constructed heap-backed value with the calling thread's current scope.
 * @param value Borrowed initialised heap handle; no caller-side handle address is retained.
 * @return true on success or when no scope is active; false on allocation/size failure with no adoption.
 * A backend must release its newly constructed value on failure. Existing ownership is never duplicated.
 * Inline primitives and immortal constants bypass ownership registration. All scoped lifetime operations
 * stay on the creating thread; shared constant descriptors remain live after every scope has ended.
 */
bool num_scope_register(number_t value);

/**
 * @brief Remove a heap payload from the address index before its backend releases it.
 * @param payload Borrowed payload address; NULL or an unregistered address is harmless.
 * @return Nothing. Uses an amortised constant-time lookup without allocation or numerical mutation.
 * Previously registered record storage is available for reuse in its owning scope.
 */
void num_scope_forget(const void *payload);

/** @brief Read-only scope and thread-index counters, copied without borrowing implementation storage. */
typedef struct _num_scope_view_t {
    size_t owned_values; /**< Currently registered values owned by the inspected scope. */
    size_t record_blocks; /**< Retained record blocks; reuse depends on peak simultaneous ownership. */
    size_t indexed_values; /**< Registered heap values across this thread's active scopes. */
    size_t index_capacity; /**< Retained address slots, released on leaving the outermost scope. */
} num_scope_view_t;

/**
 * @brief Inspect an active scope on its creating thread without exposing its layout.
 * @param scope Borrowed live token, or NULL to inspect only the calling thread's address index.
 * @param[out] view Required destination for independently copied counters.
 * @return true on success, false for NULL output. Passing another thread's token is invalid.
 * Inspection allocates nothing and retains no handles; inactive freed tokens must never be inspected.
 */
bool num_scope_inspect(const num_scope_t *scope, num_scope_view_t *view);
