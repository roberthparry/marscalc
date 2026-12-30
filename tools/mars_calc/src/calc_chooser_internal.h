/**
 * @file calc_chooser_internal.h
 * @brief Private GTK function chooser driven by the numerical catalogue.
 *
 * The desktop window receives a selected function and argument count, then inserts a native call or
 * submits an RPN transaction. The chooser contains discovery widgets only; it never evaluates mathematics.
 * Call on the GTK main thread and keep the callback context alive until the owning window is released.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_chooser_internal.h"
#endif
#ifndef MARS_CALC_CHOOSER_INTERNAL_H
#define MARS_CALC_CHOOSER_INTERNAL_H

#include <gtk/gtk.h>

#include "calc_functions.h"

/**
 * @brief Receive an explicit chooser action on the GTK main thread.
 * @param context Borrowed application context. @param function Immutable process-lifetime function description.
 * @param argument_count Selected count within the function's permitted range.
 * @note The callback owns nothing and must copy any state required by asynchronous work.
 */
typedef void (*calc_function_selected_fn)(void *context, const calc_function_t *function, unsigned argument_count);

/**
 * @brief Receive an explicit named-constant choice on the GTK main thread.
 * @param context Borrowed application context. @param name Immutable calculator constant name, never released here.
 * @note The callback owns nothing and must copy any state needed by asynchronous work.
 */
typedef void (*calc_constant_selected_fn)(void *context, const char *name);

/**
 * @brief Create a searchable menu of functions unavailable on the keypad, with signatures and argument counts.
 * @param selected Required function callback. @param constant_selected Required named-constant callback.
 * @param context Borrowed callback context, never released here.
 * @param screens Borrowed phone page stack containing a page named "calculator", or NULL for a desktop popup.
 * The stack must outlive the returned button; its new "functions" page is owned by GTK.
 * @return Floating chooser button for parenting; its owned state is freed with the widget.
 * The phone button opens a separate screen; the desktop menu button opens a popup. Call on the GTK main thread.
 * Each phone opening retains the search but clears the selection and hides confirmation until a new choice is made.
 */
GtkWidget *calc_chooser_new(calc_function_selected_fn selected, calc_constant_selected_fn constant_selected,
                           void *context, GtkStack *screens);

/**
 * @brief Dismiss the function selector while retaining its search query.
 * @param widget Borrowed button returned by calc_chooser_new(); invalid widgets are ignored.
 * @return True if a visible selector was dismissed; false if it was already hidden or the button was invalid.
 * No ownership transfers or numerical operations occur. Call on the GTK main thread.
 */
bool calc_chooser_dismiss(GtkWidget *widget);

/**
 * @brief Fit the separate phone function screen above the keyboard while retaining native list scrolling.
 * @param widget Borrowed chooser button created by calc_chooser_new(); invalid widgets are ignored.
 * @param width Available window width in logical pixels; widths below 64 are ignored.
 * @param height Unobscured height in logical pixels; short viewports retain search, scrollable results and Apply.
 * @return Nothing. Selection, callbacks, ownership and the main calculator size are unchanged.
 * Call on the GTK main thread. Desktop choosers and heights below 96 are ignored.
 */
void calc_chooser_set_phone_size(GtkWidget *widget, unsigned width, unsigned height);

/**
 * @brief Match argument-count controls and empty-selection guidance to the current entry mode.
 * @param widget Borrowed chooser button created by calc_chooser_new(); invalid widgets are ignored.
 * @param rpn True for RPN, which needs a count for variable-argument functions; false for Infix.
 * Fixed counts and Infix argument ranges appear as text. No count controls appear before selection,
 * for constants or for functions without arguments. Existing selection and count are retained.
 * @note Call on the GTK main thread. No ownership transfers or numerical state changes occur.
 */
void calc_chooser_set_rpn(GtkWidget *widget, bool rpn);

/**
 * @brief Check whether a catalogue name belongs to this chooser after keypad exclusions.
 * @param widget Borrowed chooser button created by calc_chooser_new(). @param name Borrowed exact function name.
 * @return True for an available menu entry; false for invalid, unknown or keypad-accessible names. No state changes occur.
 */
bool calc_chooser_contains(GtkWidget *widget, const char *name);

/**
 * @brief Exclude functions accessible in visible optional keypad groups, including their aliases.
 * @param widget Borrowed chooser button created by calc_chooser_new().
 * @param groups Number of visible optional buttons, from zero to 32, whether arranged as rows or columns.
 * Invalid widgets or counts are ignored.
 * @note Invalidates the bounded menu filter and clears a selection that has moved onto the keypad.
 * No numerical state changes or ownership transfers occur; use only on the GTK main thread.
 */
void calc_chooser_set_shortcuts(GtkWidget *widget, unsigned groups);

/**
 * @brief Select and activate a catalogue entry through the chooser's normal Apply button.
 * @param widget Borrowed chooser button created by calc_chooser_new(). @param name Borrowed exact function name.
 * @param argument_count Requested count; invalid names/counts leave the selection unchanged.
 * @return True after emitting the selection callback; false on invalid arguments or a function already on the keypad.
 * @note Used by native widget verification and keyboard integrations; no mathematical evaluation occurs here.
 */
bool calc_chooser_select(GtkWidget *widget, const char *name, unsigned argument_count);

/**
 * @brief Inspect whether an additional constant remains available in the discovery menu.
 * @param widget Borrowed chooser. @param index Zero-based calc_constant_at() position.
 * @return True for a valid constant whose button is hidden; false otherwise. No ownership or state changes occur.
 */
bool calc_chooser_contains_constant(GtkWidget *widget, unsigned index);

/**
 * @brief Select a named constant through the chooser's normal activation route.
 * @param widget Borrowed chooser. @param index Zero-based calc_constant_at() position.
 * @return True after the callback is invoked; false for an invalid index or a constant already on the keypad.
 * @note Use on the GTK main thread; numerical work belongs to the callback and no ownership transfers here.
 */
bool calc_chooser_select_constant(GtkWidget *widget, unsigned index);

#endif
