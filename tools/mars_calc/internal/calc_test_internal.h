/**
 * @file calc_test_internal.h
 * @brief Narrow, test-only inspection and fixture setup for opaque calculator controllers.
 *
 * These declarations let headless tests inspect registers and provenance without depending on controller,
 * replay-page or instruction layouts. Views borrow their data; the implementation is linked only into the
 * calculator test executable. Ordinary clients use calc_engine.h and calc_session.h.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_test_internal.h"
#endif
#ifndef MARS_SHARED_CALC_TEST_INTERNAL_H
#define MARS_SHARED_CALC_TEST_INTERNAL_H

#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_replay_internal.h"

/** @brief Read-only test view, independent of the controller's private representation. */
typedef struct {
    const number_t *stack; /**< Borrowed bottom-to-top operands; valid until the controller changes. */
    number_t result; /**< Borrowed answer, available only when has_result is true; never destroy it. */
    number_t memory; /**< Borrowed MS register, available only when has_memory is true; never destroy it. */
    number_t infix; /**< Borrowed parked answer, available only when has_infix is true; never destroy it. */
    size_t result_position; /**< Answer's one-based provenance position, or zero when unavailable. */
    unsigned undo_count; /**< Number of retained Undo snapshots. */
    unsigned redo_count; /**< Number of retained Redo snapshots. */
    bool has_result; /**< Whether the answer is set. */
    bool has_memory; /**< Whether MS is set. */
    bool has_infix; /**< Whether a parked Infix answer exists. */
    bool infix_pending; /**< Whether the next RPN selection must push the committed Infix answer. */
} calc_test_state_t;

/** @brief Source properties needed by provenance regressions, without an instruction or page definition. */
typedef struct {
    const string_t *text; /**< Borrowed source text, or NULL without a recorded answer. */
    bool literal; /**< Whether the answer's instruction preserves literal digits. */
    bool frozen; /**< Whether the answer's instruction freezes a native value. */
} calc_test_instruction_t;

/**
 * @brief Inspect current registers without cloning or altering numbers.
 * @param calculator Borrowed controller, accessed exclusively until all borrowed view data is no longer used.
 * @return Borrowed view valid until mutation or calc_free(); NULL input yields an empty view. Release nothing.
 */
calc_test_state_t calc_test_state(const calc_t *calculator);

/**
 * @brief Read the configured Undo capacity for a bounded session fixture.
 * @return Maximum retained snapshots; no allocation, mutation or failure occurs.
 */
unsigned calc_test_undo_limit(void);

/**
 * @brief Borrow the controller's opaque replay cursor for encoding and count checks.
 * @param calculator Borrowed controller, or NULL.
 * @return Borrowed cursor, or NULL. Never free it; it remains valid until controller mutation or destruction.
 */
const calc_replay_t *calc_test_replay(const calc_t *calculator);

/**
 * @brief Install a decoded copy of the same replay list in a controller fixture.
 * @param calculator Borrowed mutable controller.
 * @param replay Owned replacement with the same instruction count; ownership transfers only on success.
 * @param refresh Whether to recompute current registers at the selected guarded precision before replacement.
 * @return True after replacement; false for invalid arguments, mismatched count or refresh failure, preserving
 * the controller and leaving replay owned by the caller. Call serially; Undo references retain their positions.
 */
bool calc_test_replace_replay(calc_t *calculator, calc_replay_t *replay, bool refresh);

/**
 * @brief Inspect the recorded source of the current answer.
 * @param calculator Borrowed controller, accessed exclusively while using the returned text.
 * @return Read-only properties with borrowed text valid until mutation or calc_free(); empty without provenance.
 */
calc_test_instruction_t calc_test_result_instruction(const calc_t *calculator);

/**
 * @brief Seed a legacy cached-only RPN operand without applying the caller's rational-size budget.
 * @param calculator Borrowed empty RPN controller with no registers, history or replay instructions.
 * @param value Borrowed finite source, copied losslessly as X and the answer; never consumed.
 * @return True on success; false for invalid state or allocation failure, leaving the controller unchanged.
 * The fixture owns its controller and releases it with calc_free(). Call serially.
 */
bool calc_test_seed_legacy(calc_t *calculator, number_t value);

#endif
