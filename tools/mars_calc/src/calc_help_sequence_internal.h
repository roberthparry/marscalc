/**
 * @file calc_help_sequence_internal.h
 * @brief Private GTK rendering of mode-aware entry lessons and their complete display traces.
 *
 * The topic builder adds these walkthroughs to the RPN or Infix guide. They display shared teaching data and
 * never run operations against a user's calculator. Native guide checks consume the same trace through
 * calc_tutorial_internal.h instead of including this GUI implementation interface.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_help_sequence_internal.h"
#endif
#ifndef MARS_CALC_HELP_SEQUENCE_INTERNAL_H
#define MARS_CALC_HELP_SEQUENCE_INTERNAL_H

#include <gtk/gtk.h>

/**
 * @brief Build mode-appropriate lessons with algebra and interactive controls covering every key press.
 * @param rpn True for stack snapshots; false for one Infix display and evaluation on =.
 * @param degrees True for the current DEG angle convention; false for RAD. Does not alter the calculator's setting.
 * @return Floating widget for parenting; GTK owns all state afterwards. Allocation exhaustion is process-fatal.
 * Requires the GTK main thread and does not access calculator values, settings, memory or the network.
 * Infix cards offer independent Keyboard and Keypad traces through a centred switch, initially set to Keypad.
 * Switching input source restarts that card without changing calculator mode or numerical state.
 */
GtkWidget *calc_help_sequence_new(bool rpn, bool degrees);

/**
 * @brief Wrap the entry topic's scroll view with a formula overlay following its current lesson or practice exercise.
 * @param scroll Unparented page scroll view; the returned widget takes GTK ownership when parented.
 * @return Floating overlay for parenting. It owns its pinning state and disconnects its signals on release.
 * Allocation exhaustion is process-fatal. Scroll updates are coalesced without frame polling.
 */
GtkWidget *calc_help_sequence_pin_wrap(GtkScrolledWindow *scroll);

/**
 * @brief Bind a newly built lesson set to its page's formula overlay, including after an angle-mode change.
 * @param wrapper Borrowed widget from calc_help_sequence_pin_wrap(); invalid wrappers are ignored.
 * @param lessons Borrowed widget from calc_help_sequence_new(), or NULL to detach; retained through a weak reference only.
 * @note Original formulas remain in normal document flow. A formula is pinned only within its own lesson or
 * practice exercise and is released before covering the next section. Rebinding also resets any practice pin.
 */
void calc_help_sequence_pin_bind(GtkWidget *wrapper, GtkWidget *lessons);

/**
 * @brief Assemble all tutorial algebra, notes, captions and states for the Help search index.
 * @param rpn Selected entry mode, matching the visible walkthrough.
 * @param degrees Current angle convention, matching the visible walkthrough.
 * @return Owned UTF-8 text released with g_free(). Allocation exhaustion is process-fatal; no calculator work occurs.
 */
char *calc_help_sequence_search(bool rpn, bool degrees);

#endif
