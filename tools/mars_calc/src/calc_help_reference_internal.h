/**
 * @file calc_help_reference_internal.h
 * @brief Private widget construction and live keypad status for the offline function reference.
 *
 * The Help controller owns the returned GTK list. This interface uses catalogue identities and keypad
 * descriptors; it neither evaluates functions nor retains calculator values. Use the shared Help controller
 * interface outside the Help implementation. All calls require the GTK main thread.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_help_reference_internal.h"
#endif
#ifndef MARS_CALC_HELP_REFERENCE_INTERNAL_H
#define MARS_CALC_HELP_REFERENCE_INTERNAL_H

#include <gtk/gtk.h>

/**
 * @brief Create reference rows containing descriptions, key captions, argument order and searchable aliases.
 * @return Floating list widget owned by GTK after parenting; its metadata is released with the widget.
 * Allocation exhaustion follows GTK's fatal policy. No numerical state or external services are accessed.
 */
GtkWidget *calc_help_reference_new(void);

/**
 * @brief Refresh keypad availability ticks, entry-mode captions and RPN instructions.
 * @param list Borrowed list returned by calc_help_reference_new(); NULL is ignored.
 * @param rpn True for RPN operand captions; false for Infix captions.
 * @param extra Number of currently displayed optional keys, including constants, from zero to 32.
 * @note Catalogue-indexed rows are updated only when the state changes; nothing is allocated per frame.
 * All Inv/Hyp combinations count as available regardless of the currently selected modifiers.
 */
void calc_help_reference_update(GtkWidget *list, bool rpn, unsigned extra);

#endif
