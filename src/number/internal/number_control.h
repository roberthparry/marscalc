/**
 * @file number_control.h
 * @brief Optional computation checkpoints shared by the native numerical algorithms.
 *
 * Number's concrete algorithms call these declaration-only helpers at bounded work boundaries and before
 * publishing results. Applications establish cancellation and work budgets through computation-t.h. A standalone
 * numerical build without the computation module simply continues. No controller representation is exposed.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#ifndef MARS_NUMBER_CONTROL_H
#define MARS_NUMBER_CONTROL_H

#if !defined(MARS_NUMBER_CONTROL_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_CONTROL_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>

/**
 * @brief Check whether the current calculation may continue without consuming a work unit.
 * @return True without an active controller, otherwise the current controller's continuation decision.
 * No ownership is transferred. The calling thread's calculation scope is used and cleanup remains synchronous.
 */
bool number_work_poll(void);

/**
 * @brief Reserve one unit of algorithm work and report its current stage.
 * @param stage Borrowed stage description, used only during this call.
 * @return True without an active controller or when its work reservation succeeds; false on cancellation,
 * exhausted budget or deadline. No storage escapes; independent calculation scopes are thread-local.
 */
bool number_work_step(const char *stage);

#endif
