/**
 * @file calc_shortcuts_internal.h
 * @brief Private native layout for optional calculator function rows and columns.
 *
 * The window wraps its uniform keypad with fixed-priority shortcuts on the left and above. Its allocated area
 * selects rows and columns and updates the function chooser's exclusions. Buttons reuse the chooser's numerical selection
 * callback; this module neither evaluates expressions nor owns calculator state. Call on the GTK main thread.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_shortcuts_internal.h"
#endif
#ifndef MARS_CALC_SHORTCUTS_INTERNAL_H
#define MARS_CALC_SHORTCUTS_INTERNAL_H

#include <gtk/gtk.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_chooser_internal.h"

/**
 * @brief Wrap a uniform keypad with responsive scientific shortcuts on the left and above.
 * @param keypad Unparented mathematical grid containing six permanent columns and eight rows; GTK takes its reference.
 * @param stack_inspect Borrowed Stack toggle already belonging to the keypad.
 * @param chooser Borrowed function menu belonging to the same window.
 * @param selected Required function callback. @param constant_selected Required named-constant callback.
 * @param context Borrowed callback context, valid for the keypad's lifetime.
 * @return Floating GTK widget for parenting. It owns the keypad and additional widgets; GTK releases all state
 * with the widget. GTK allocation failures follow GTK's normal fatal policy.
 * @note Uses actual allocated keypad space. No frame polling or window-size signal is used.
 */
GtkWidget *calc_shortcuts_wrap(GtkGrid *keypad, GtkWidget *stack_inspect, GtkWidget *chooser,
                               calc_function_selected_fn selected, calc_constant_selected_fn constant_selected, void *context);

/**
 * @brief Match the nth-root label and stack-action visibility to the selected entry convention.
 * @param keypad Borrowed grid initialised by calc_shortcuts_wrap().
 * @param rpn True for the Xth root of Y and visible Swap/Drop controls; false hides those RPN actions.
 * @note Invalid/uninitialised grids are ignored. This changes presentation only and retains all numerical values.
 */
void calc_shortcuts_set_mode(GtkGrid *keypad, bool rpn);

/**
 * @brief Select automatic phone reflow of the permanent keys instead of additional desktop shortcuts.
 * @param keypad Borrowed grid initialised by calc_shortcuts_wrap(); invalid grids are ignored.
 * @param phone True for six portrait columns or twelve landscape columns, chosen from available space.
 * @return Nothing. Existing widgets, callbacks and numerical values are retained. Call on the GTK main thread.
 */
void calc_shortcuts_set_phone(GtkGrid *keypad, bool phone);

/**
 * @brief Reflow phone keys before GTK measures a changed viewport.
 * @param keypad Borrowed grid initialised by calc_shortcuts_wrap(); other grids are ignored.
 * @param width Available keypad width in logical pixels, excluding surrounding padding.
 * @param height Available viewport height in logical pixels, used to distinguish portrait from landscape.
 * @return Nothing. Changes geometry only and retains all widget ownership. Non-phone grids are unchanged.
 * Call on the GTK main thread before resizing the window.
 */
void calc_shortcuts_set_phone_size(GtkGrid *keypad, unsigned width, unsigned height);

/**
 * @brief Report the phone arrangement accepted by the native keypad.
 * @param keypad Borrowed grid initialised by calc_shortcuts_wrap().
 * @return Six or twelve for a phone keypad; zero for other or uninitialised grids. No ownership transfers.
 * Call on the GTK main thread after selecting the viewport size.
 */
unsigned calc_shortcuts_phone_columns(GtkGrid *keypad);

/**
 * @brief Borrow an optional button by priority position for native input integration and widget checks.
 * @param keypad Borrowed grid initialised by calc_shortcuts_wrap(). @param index Zero-based shortcut position.
 * @return Borrowed button, or NULL for an uninitialised grid or invalid index. Valid for the wrapper's lifetime;
 * never unref it. Visibility reflects the current geometry. Call only on the GTK main thread.
 */
GtkWidget *calc_shortcuts_button(GtkGrid *keypad, unsigned index);

/**
 * @brief Borrow an additional symbolic constant button by priority position.
 * @param keypad Borrowed grid initialised by calc_shortcuts_wrap(). @param index Zero-based calc_constant_at() position.
 * @return Borrowed button, or NULL for an invalid grid/index. Never unref it; its lifetime belongs to the wrapper.
 */
GtkWidget *calc_shortcuts_constant_button(GtkGrid *keypad, unsigned index);

#endif
