/**
 * @file calc_history_internal.h
 * @brief Private bounded transaction history for calculator ownership and replay restoration.
 *
 * The engine uses this interface to commit, clone and release history. Restoring a transaction refreshes its
 * recorded sources at current precision and selects the current entry mode; mode switches are never transactions.
 * Both history directions and their replay sources are persisted by the session module.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_history_internal.h"
#endif
#ifndef MARS_CALC_HISTORY_INTERNAL_H
#define MARS_CALC_HISTORY_INTERNAL_H

#include "calc_engine.h"

/**
 * @brief Capture current values before a successful transaction and discard the abandoned Redo branch.
 * @param calculator Required exclusively accessed controller.
 * @return True on success; false on allocation failure or cancellation with both histories unchanged.
 * The caller must finish its prepared transaction without further fallible work after this succeeds.
 */
bool calc_history_save(calc_t *calculator);

/**
 * @brief Release all Undo and Redo snapshots without changing current values or the replay list.
 * @param calculator Required exclusively accessed controller. No allocation or failure occurs.
 */
void calc_history_clear(calc_t *calculator);

/**
 * @brief Copy both histories for an independent worker transaction.
 * @param copy Required controller with empty histories. @param source Borrowed exclusively accessed controller.
 * @return True on success; false leaves partial owned history that calc_history_clear() or calc_free() releases.
 */
bool calc_history_copy(calc_t *copy, const calc_t *source);

/**
 * @brief Restore one preceding or undone transaction at the current precision and in the current entry mode.
 * @param calculator Required exclusively accessed controller. @param redo True for Redo, false for Undo.
 * @return True on success; false for empty history, allocation failure, cancellation or an impossible mode
 * transfer. Failure preserves current values and both histories, and calc_error() describes the reason.
 */
bool calc_history_step(calc_t *calculator, bool redo);

#endif
