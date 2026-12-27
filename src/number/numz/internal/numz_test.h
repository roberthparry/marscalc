/**
 * @file numz_test.h
 * @brief Controlled borrowed-span fixtures for the integer owner's boundary tests.
 *
 * This declaration-only interface exposes input views, never owner layouts.
 * Its implementation is compiled into the test-only owner object and is absent
 * from the normal library. Applications use number-t.h.
 */
#pragma once
#if !defined(MARS_NUMZ_TEST_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_TEST_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"

/** @brief Independent descriptor observations; no implementation storage or pointers escape through this view. */
typedef struct _numz_test_storage_state_t {
    size_t used;     /**< Observed significant digit count. */
    size_t capacity; /**< Observed writable digit capacity. */
    int sign;        /**< Observed normalised numerical sign. */
    bool owns_words; /**< Whether this descriptor owns an independent digit allocation. */
    bool reserved;   /**< Whether the corresponding capacity request succeeded. */
    int error;       /**< errno immediately after the request, cleared before that request. */
    uint64_t words[4]; /**< First four observed significant digits; unused elements are zero. */
} numz_test_storage_state_t;

/** @brief Read-only report from a complete private descriptor lifecycle fixture. */
typedef struct _numz_test_storage_report_t {
    bool created;       /**< Whether stack initialisation or explicit descriptor allocation succeeded. */
    bool captured;      /**< Whether independent persistent result construction succeeded. */
    bool cleared;       /**< Whether the first clear reset every descriptor field. */
    bool cleared_again; /**< Whether repeated clear retained that empty state. */
    numz_test_storage_state_t states[2]; /**< Numerical and storage observations after two capacity requests. */
} numz_test_storage_report_t;

/** @brief Borrowed normalised test magnitude, retained only for one fixture call. */
typedef struct _numz_test_span_t {
    const uint64_t *words; /**< Read-only least-significant-first words; zero count permits an unreadable pointer. */
    size_t count;          /**< Significant word count, from zero through 129; individual fixture limits are documented below. */
    bool negative;         /**< Sign of a non-zero magnitude; ignored when count is zero. */
} numz_test_span_t;

/** @brief Owning logical operations exercised against guarded, borrowed fixture spans. */
typedef enum {
    NUMZ_TEST_COMPLEMENT,      /**< Exact infinite two's-complement NOT; bit index is ignored. */
    NUMZ_TEST_SET_BIT,         /**< Set one bit, retaining the input's infinite sign extension. */
    NUMZ_TEST_CLEAR_BIT,       /**< Clear one bit, retaining the input's infinite sign extension. */
    NUMZ_TEST_OWNED_BIT_COUNT, /**< Number of valid fixture operation selectors. */
} numz_test_owned_bit_t;

/**
 * @brief Apply an owning logical callback to exactly bounded, read-only fixture storage.
 * @param source Required normalised borrowed magnitude with zero through nine words; zero permits an unreadable pointer.
 * @param operation Valid complement, set-bit or clear-bit selector.
 * @param bit_index Selected bit for set/clear, ignored for complement.
 * @return Independent exact result released with num_destroy(), or invalid on allocation/size failure
 * or invalid fixture arguments (EINVAL). No descriptor or input pointer escapes; ordinary temporary-scope
 * ownership applies. The input stays unchanged and need only survive this call. Only test executables link
 * the implementation; disjoint fixtures may be used concurrently.
 */
number_t numz_test_owned_bits(const numz_test_span_t *source, numz_test_owned_bit_t operation, size_t bit_index);

/**
 * @brief Combine guarded borrowed spans through the owner's selected exact arithmetic implementation.
 * @param left Required input view with at most 129 significant words; its storage remains borrowed.
 * @param right Required second view with at most 129 words; at least one input has two or more words.
 * At least one input must have two or more words; no additional readable input slots are required.
 * @param output Required writable storage for one more word than the larger input, disjoint from both inputs.
 * @param used Required output significant-word count, written on success.
 * @param sign Required output sign, from minus one through one, written on success.
 * @return true on success; false for invalid pointers or unsupported counts, without modifying output values.
 * Valid fixtures allocate nothing and cannot fail. Inputs remain unchanged and no storage is retained;
 * independent fixture buffers may be used concurrently. Only test executables link this implementation.
 */
bool numz_test_combine_bounded(const numz_test_span_t *left, const numz_test_span_t *right,
                               uint64_t *output, size_t *used, int *sign);

/**
 * @brief Check bounded arithmetic with synthetic capacity metadata, without allocating that capacity.
 * @param left Required borrowed normalised input of zero through 129 words; at least one input has two or more.
 * @param right Required second borrowed normalised input of zero through 129 words, unchanged and not retained.
 * At least one input must have two or more words.
 * @param output Required disjoint writable span of one more word than the larger input, regardless of capacity.
 * @param capacity Advertised word capacity, greater than both input counts and at most SIZE_MAX / sizeof(uint64_t).
 * @param used Required significant-word count output, written on success.
 * @param sign Required sign output, minus one through one, written on success.
 * @return true for an exact signed sum; false for invalid pointers, counts or capacity, leaving outputs unchanged.
 * This fixture proves the physical result bound before publishing the synthetic capacity. Valid calls allocate
 * nothing, retain nothing and cannot fail; no synthetic descriptor is released or escapes. Only test executables
 * link this implementation. Independent input/output fixtures may be used concurrently.
 */
bool numz_test_combine_capacity(const numz_test_span_t *left, const numz_test_span_t *right,
                               uint64_t *output, size_t capacity, size_t *used, int *sign);

/**
 * @brief Multiply exactly bounded borrowed spans through the selected reusable integer callback.
 * @param left Required normalised input view of one through 129 words, borrowed for this call.
 * @param right Required normalised input view of one through 129 words; at least one input has at most two words.
 * @param output Required writable storage for the sum of the two word counts, disjoint from both inputs.
 * @param used Required significant-word count, written on success.
 * @param sign Required output sign, minus one or one, written on success.
 * @return true on success; false for invalid pointers or unsupported counts without modifying output values.
 * Valid fixtures allocate nothing and cannot fail. Inputs remain unchanged; no storage is retained. Independent
 * fixture buffers may be used concurrently. Only test executables link this implementation.
 */
bool numz_test_product_bounded(const numz_test_span_t *left, const numz_test_span_t *right,
                               uint64_t *output, size_t *used, int *sign);

/**
 * @brief Copy an exactly bounded borrowed span through the owner's selected copy implementation.
 * @param source Required normalised view with zero through nine significant words, borrowed for this call.
 * @param output Required storage for exactly source->count writable words, disjoint from the source;
 * zero count permits an unreadable pointer because no digits are accessed.
 * @param used Required significant-word count, written on success.
 * @param sign Required output sign, from minus one through one, written on success.
 * @return true on success; false for invalid pointers or unsupported counts without modifying output values.
 * Valid fixtures allocate nothing and cannot fail. Input storage remains unchanged and is not retained;
 * independent fixture buffers may be used concurrently. Only test executables link this implementation.
 */
bool numz_test_copy_bounded(const numz_test_span_t *source, uint64_t *output, size_t *used, int *sign);

/**
 * @brief Initialise a private descriptor, request two capacities, capture its value and release its storage.
 * @param source Required normalised input view with zero through four words; its original span is unchanged.
 * @param capacity Readable borrowed span capacity, at least source->count; zero permits NULL words.
 * @param first First requested digit capacity, including deliberately unaddressable requests.
 * @param second Second requested capacity, performed even when the first request fails.
 * @param allocate Whether to allocate the descriptor explicitly instead of initialising local stack storage.
 * @param report Required independent observations, reset before the fixture starts.
 * @param result Required uninitialised output handle; independent on success, invalid on capture failure.
 * @return true when a valid fixture ran, including reported allocation failures; false for invalid arguments.
 * The descriptor is always cleared twice, then freed only if explicitly allocated. No descriptor or borrowed
 * storage escapes. Release a valid result with num_destroy(); its ordinary scope policy is preserved.
 * This implementation is linked into test executables only. Independent fixtures may run concurrently.
 */
bool numz_test_storage_lifecycle(const numz_test_span_t *source, size_t capacity, size_t first, size_t second,
                                 bool allocate, numz_test_storage_report_t *report, number_t *result);

/**
 * @brief Release the calling thread's idle integer allocation caches for ownership fixtures.
 * @return Nothing; this cannot fail. Every live numerical value and the thread's cache-reuse policy remain unchanged.
 * This test-only operation releases cached empty controls and adjacent spans, without transferring ownership.
 * Call it with allocation injection disabled before checking balanced releases or imposing a fresh failure budget.
 * No other thread's storage is inspected. The implementation is linked only into verification executables.
 */
void numz_test_release_idle_storage(void);
