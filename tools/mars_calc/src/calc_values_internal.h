/**
 * @file calc_values_internal.h
 * @brief Private cached-value ownership and replay-position synchronisation for calculator transactions.
 *
 * Controller and session code share these bounded operations. Numeric caches are copied losslessly; original
 * instruction positions survive copies and Undo. Refreshing prepares every live value before publishing any.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_values_internal.h"
#endif
#ifndef MARS_CALC_VALUES_INTERNAL_H
#define MARS_CALC_VALUES_INTERNAL_H

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_state_internal.h"

/** @brief Maximum live cache/position pairs in one state, including parked Infix and memory. */
enum { CALC_VALUE_ROOTS = CALC_STACK_LIMIT + 3, CALC_ALL_ROOTS = CALC_VALUE_ROOTS * (2 * CALC_UNDO_LIMIT + 1) };

/** @brief Release owned numeric caches and reset positions. @param values Required initialised state. */
void calc_values_clear(calc_values_t *values);

/**
 * @brief Apply the calculator's exact-integer size bound to a temporary restored snapshot.
 * @param values Mutable owning snapshot. @param bits Guarded working precision.
 * @return True on success; false may leave a partially converted snapshot, to be discarded with calc_values_clear().
 * Replay positions and original source instructions are retained. This helper does not change global precision.
 */
bool calc_values_bound(calc_values_t *values, unsigned bits);

/**
 * @brief Copy numerical caches losslessly, retaining their replay positions.
 * @param copy Required zero-initialised destination. @param source Borrowed source.
 * @return True on success; false leaves a partially populated destination released with calc_values_clear().
 */
bool calc_values_copy(calc_values_t *copy, const calc_values_t *source);

/**
 * @brief Select the visible answer and transfer a newly committed Infix answer onto the preserved RPN stack once.
 * @param values Borrowed owning state. @param mode Target entry convention.
 * @return True on success; false for invalid arguments, stack overflow or allocation failure, preserving all state.
 * Creates no Undo snapshot or arithmetic instruction. The caller updates the controller's mode after success.
 */
bool calc_values_select(calc_values_t *values, calc_mode_t mode);

/**
 * @brief Collect direct addresses of active replay positions and numerical caches.
 * @param values Borrowed mutable state. @param positions Required CALC_VALUE_ROOTS-element output array.
 * @param numbers Optional parallel CALC_VALUE_ROOTS-element output array.
 * @return Active field count. Returned addresses remain valid until the owning state is replaced.
 */
size_t calc_values_positions(calc_values_t *values, size_t **positions, number_t **numbers);

/**
 * @brief Replay every live cached value at a selected working precision, freezing legacy values as needed.
 * @param values Mutable state. @param replay Mutable owning list. @param bits Working precision with guards.
 * @return True after atomic cache/position replacement, false on failure/cancellation with inputs unchanged.
 */
bool calc_values_refresh(calc_values_t *values, calc_replay_t *replay, unsigned bits);

/**
 * @brief Collect current, Undo and Redo result-position addresses for compaction and session persistence.
 * @param calculator Borrowed controller. @param positions Required CALC_ALL_ROOTS-element output array.
 * @return Active address count; zero for NULL. Returned addresses follow the controller's lifetime.
 */
size_t calc_all_positions(const calc_t *calculator, size_t **positions);

#endif
