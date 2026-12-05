/**
 * @file calc_state_internal.h
 * @brief Owning calculator values shared only by the controller and session persistence implementation.
 *
 * Operands and Undo/Redo snapshots own their numeric handles. Application callers use calc_engine.h; session
 * decoding constructs a separate controller and publishes it only after the complete record validates.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_state_internal.h"
#endif
#ifndef MARS_CALC_STATE_INTERNAL_H
#define MARS_CALC_STATE_INTERNAL_H

#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_replay_internal.h"

/** @brief Maximum retained undo snapshots; new actions evict the oldest. */
enum { CALC_UNDO_LIMIT = 16 };

/** @brief One independently owned set of calculator operands and registers. */
typedef struct _calc_values_t {
    number_t stack[CALC_STACK_LIMIT]; /**< Owning operands in bottom-to-top order. */
    number_t result; /**< Owning answer when has_result is true. */
    number_t memory; /**< Owning memory register when has_memory is true. */
    number_t infix; /**< Owning parked Infix answer, independently of the RPN stack. */
    size_t stack_positions[CALC_STACK_LIMIT]; /**< One-based result positions for stack operands; zero is frozen legacy data. */
    size_t result_position; /**< Visible answer's replay position. */
    size_t memory_position; /**< Memory register's captured replay position. */
    size_t infix_position; /**< Parked Infix answer's replay position. */
    size_t count; /**< Number of live stack operands. */
    bool has_result; /**< Whether the answer owns a live value. */
    bool has_memory; /**< Whether the memory register owns a live value. */
    bool has_infix; /**< Whether a parked Infix answer is available. */
    bool infix_pending; /**< A committed Infix answer must become a new X on the next RPN entry. */
} calc_values_t;

/** @brief Private controller storage; confine each instance to one thread at a time. */
struct _calc_t {
    calc_values_t values; /**< Current owning values. */
    calc_values_t *undo[CALC_UNDO_LIMIT]; /**< Owning snapshots, oldest first. */
    unsigned undo_count; /**< Number of live snapshots. */
    calc_values_t *redo[CALC_UNDO_LIMIT]; /**< Owning undone states, next Redo last; persisted with Undo. */
    unsigned redo_count; /**< Number of live Redo snapshots. */
    calc_replay_t *replay; /**< Owning forward instruction list shared by worker snapshots through immutable pages. */
    size_t compact_after; /**< Next instruction count triggering amortised removal of unreachable records. */
    unsigned precision; /**< Selected working precision in bits. */
    calc_mode_t mode; /**< Infix or RPN entry. */
    calc_angle_mode_t angles; /**< Circular angle convention. */
    const char *error; /**< Borrowed static diagnostic, never serialised as a calculation. */
};

#endif
