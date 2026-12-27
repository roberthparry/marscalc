/**
 * @file numz_storage_internal.h
 * @brief Implementation-only integer descriptors and their independent storage lifecycle.
 *
 * The numerical implementation may initialise a descriptor in caller-owned storage
 * and borrow stack or arena digits. Growth acquires only a digit buffer; clearing
 * releases that buffer without freeing the descriptor or borrowed storage. Heap
 * descriptor allocation is separate. No descriptor may escape through number_t
 * without the owning integer implementation capturing independent persistent storage.
 * Tests use declaration-only fixtures, never this private representation.
 */
#pragma once

#if !defined(MARS_NUMZ_STORAGE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_STORAGE_INTERNAL_ACCESS immediately before this header"
#endif

#include <limits.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/** @brief Private signed-magnitude descriptor; its storage lifetime is independent of its address. */
typedef struct _numz_t numz_t;

/**
 * @brief Private per-thread reusable owning control; numeric digits are never retained here.
 * NULL denotes an enabled empty slot, address one denotes an unavailable slot, and larger addresses
 * denote a released 32-byte control. Only the owning implementation may pop or fill an enabled slot;
 * numz_control_allocate() initialises its lifetime tracking. Thread/process cleanup disables the slot.
 * A popped control becomes independently live and must eventually reach numz_control_release().
 */
extern _Thread_local void *numz_control_idle;

/** @brief Maximum independently reusable adjacent allocation; at most one such span is retained per thread. */
enum { NUMZ_ADJACENT_CACHE_LIMIT = 1024 + sizeof(size_t) };

/**
 * @brief Private released adjacent storage; NULL enables capture, address one disables it, and larger addresses own bytes.
 * Only the owning implementation may pop or fill an enabled slot. Contents have no live numerical meaning.
 * A pop must clear this slot before using any bytes; numz_adjacent_allocate() initialises exit tracking.
 */
extern _Thread_local void *numz_adjacent_idle;

/** @brief Safe writable byte count of the released adjacent slot; meaningful only when its address is greater than one. */
extern _Thread_local size_t numz_adjacent_bytes;

/**
 * @brief Allocate independent adjacent storage, optionally reusing one released bounded allocation on this thread.
 * @param bytes Required positive writable byte count; contents must never be interpreted before initialisation.
 * @return Independently live maximally aligned storage, or NULL with ENOMEM/EOVERFLOW. Release with numz_adjacent_release().
 * Requests above NUMZ_ADJACENT_CACHE_LIMIT bypass the dedicated slot. Number's bounded raw pool supplies
 * remaining requests and records their actual capacities. Reuse never aliases a live allocation. Exclusive transfer
 * between threads is permitted; idle spans are reclaimed at normal thread/process exit without public API changes.
 */
void *numz_adjacent_allocate(size_t bytes);

/**
 * @brief Release adjacent storage with a known safe writable size, retaining at most one bounded idle span on this thread.
 * @param allocation Owned numz_adjacent_allocate() storage, or NULL; referenced resources must already be released.
 * @param bytes Writable byte count, no greater than the original allocation; contents cease to represent a live number.
 * @return Nothing; unavailable or occupied slots and oversized allocations return to the bounded raw
 * allocator. Independently live allocations may be transferred exclusively before release. The dedicated
 * slot retains at most NUMZ_ADJACENT_CACHE_LIMIT safe writable bytes; no numerical lifetime survives release.
 */
void numz_adjacent_release(void *allocation, size_t bytes);

/**
 * @brief Allocate private owning-control storage, optionally reusing one released control on this thread.
 * @param bytes Required object size; only the 32-byte class is cached, with at least eight-byte alignment.
 * @return Independently live storage, or NULL with ENOMEM. Release only with numz_control_release().
 * Numeric digits are never retained in the cache. A live control survives its creating thread and may
 * be transferred exclusively; one idle control per thread is reclaimed at normal thread/process exit.
 * Other object sizes and unsupported alignment profiles use the shared numerical allocator.
 */
void *numz_control_allocate(size_t bytes);

/**
 * @brief Release private owning-control storage or a managed adjacent owner whose digits grew separately.
 * @param control Owned numz_control_allocate() or num_owned_allocate() storage, or NULL; release owned digits first.
 * @return Nothing. At most one eligible empty control remains in the dedicated slot; other managed
 * storage follows Number's bounded raw-pool policy. No live numerical value is retained. Exclusive
 * transfer from another thread is permitted. Release ends the caller's ownership immediately;
 * direct free() must not be used for either managed allocation form.
 */
void numz_control_release(void *control);

/** @brief Complete implementation-only descriptor; never exposed by a public or controlled test interface. */
struct _numz_t {
    uint64_t *words; /**< Borrowed or independently owned least-significant-first digits; NULL when unreserved. */
    size_t used; /**< Significant digit count, no greater than capacity; zero has sign zero. */
    size_t capacity : sizeof(size_t) * CHAR_BIT - 3; /**< Writable digit capacity, bounded by the byte allocation limit. */
    size_t owns_words : 1; /**< Whether clear releases words; adjacent, stack and arena buffers remain borrowed. */
    ptrdiff_t sign : 2; /**< Normalised numerical sign: minus one, zero or one. */
};

/**
 * @brief Initialise an existing descriptor as zero without allocating any storage.
 * @param value Required uninitialised or cleared descriptor, owned by the caller.
 * @return Nothing; cannot fail. Use numz_clear() before discarding or reinitialising a live value.
 * No storage is retained. Independent descriptors may be initialised concurrently.
 */
static inline void numz_init(numz_t *value) {
    *value = (numz_t){0};
}

/**
 * @brief Initialise zero using a caller-owned writable digit span without allocating or retaining it.
 * @param value Required uninitialised or cleared descriptor.
 * @param words Borrowed buffer valid until clear or successful growth; NULL only when capacity is zero.
 * @param capacity Buffer length in digits, no greater than SIZE_MAX / sizeof(uint64_t).
 * @return Nothing; cannot fail for valid arguments. Contents are untouched; used and sign become zero.
 * Arithmetic destinations require at least two reserved digits. Growth preserves significant digits,
 * acquires independent storage and never releases the original span. Shared mutation needs serialisation.
 */
static inline void numz_init_buffer(numz_t *value, uint64_t *words, size_t capacity) {
    *value = (numz_t){.words = words, .capacity = capacity};
}

/**
 * @brief Allocate and initialise a zero descriptor without allocating digits.
 * @return Independently owned descriptor released with numz_free(), or NULL with ENOMEM on failure.
 * The descriptor never participates in number temporary tracking; its caller controls its lifetime.
 */
numz_t *numz_alloc(void);

/**
 * @brief Release independently owned digits and reset a descriptor to unreserved zero.
 * @param value Borrowed live descriptor or NULL; its address and any original borrowed buffer are not freed.
 * @return Nothing. Repeated clear is safe, cannot fail and leaves the descriptor reusable.
 * Shared mutation requires serialisation; independent descriptors may be cleared concurrently.
 */
void numz_clear(numz_t *value);

/**
 * @brief Clear and release a descriptor created by numz_alloc().
 * @param value Owned allocated descriptor or NULL; never pass a stack or embedded descriptor.
 * @return Nothing. All independent digit storage and the descriptor are released exactly once.
 */
void numz_free(numz_t *value);

/**
 * @brief Ensure writable digit capacity while retaining a descriptor's numerical value.
 * @param value Required initialised descriptor, unchanged on failure.
 * @param count Minimum capacity; zero needs no allocation and successful growth reserves at least two digits.
 * @return true on success; false with EINVAL for NULL, EOVERFLOW for an unaddressable span or ENOMEM.
 * Only significant digits are copied; new digits are uninitialised. Borrowed storage is never freed;
 * superseded owned storage is released.
 * A successful growth invalidates the descriptor's previous owned digit pointer. It never moves its address.
 */
bool numz_reserve(numz_t *value, size_t count);
