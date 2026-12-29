/**
 * @file calc_help_internal.h
 * @brief Shared application interface for Marscalc's native offline Help and About windows.
 *
 * The desktop window owns one help controller and parents its menu button. Native GUI tests use the same
 * declarations and ordinary GTK actions; numerical controller clients do not need this GTK interface.
 * All operations run on the GTK main thread. Calculator values and saved sessions are never modified here.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_help_internal.h"
#endif
#ifndef MARS_CALC_HELP_INTERNAL_H
#define MARS_CALC_HELP_INTERNAL_H

#include <gtk/gtk.h>

#include "string-t.h"

/** @brief Opaque owner of the Help menu, offline guide and About window; release with calc_help_free(). */
typedef struct _calc_help_t calc_help_t;

/**
 * @brief Create the separate Help menu and register its window actions and F1 accelerator.
 * @param parent Borrowed calculator application window, which must outlive this controller.
 * @return Owned controller released with calc_help_free(), or NULL for an invalid parent.
 * @note Installs win.help, win.shortcuts and win.about. Disables automatic select-all on label focus in this
 * application's GTK settings, preserving manual selection and keyboard access. No desktop preferences are saved.
 * GLib allocation exhaustion is process-fatal.
 */
calc_help_t *calc_help_new(GtkApplicationWindow *parent);

/**
 * @brief Destroy auxiliary windows, disable and disconnect the owned actions, and release controller storage.
 * @param help Owned controller; NULL is accepted. Its menu must no longer be used after this call.
 * @note The parent retains its disabled action entries until replacement or destruction. No settings are saved.
 */
void calc_help_free(calc_help_t *help);

/**
 * @brief Borrow the question-mark menu button for parenting beside the settings cog.
 * @param help Borrowed controller.
 * @return Borrowed widget retained by the controller and, after parenting, GTK; NULL for a NULL controller.
 */
GtkWidget *calc_help_button(calc_help_t *help);

/**
 * @brief Fit the offline guide and About window to a phone viewport.
 * @param help Borrowed controller; NULL is ignored.
 * @param width Available width in logical pixels, at least 320; smaller widths are ignored.
 * @param height Available height in logical pixels, at least 240; smaller heights are ignored.
 * @return Nothing. Remembers the size for unopened windows and resizes existing ones without changing their topic.
 * Help fills the viewport with independently scrollable topics; About remains a compact scrollable window.
 * Calculator values and settings are unchanged. Call on the GTK main thread.
 */
void calc_help_set_phone_size(calc_help_t *help, unsigned width, unsigned height);

/**
 * @brief Refresh the Help and About logos using the selected skin's calculator SVG.
 * @param help Borrowed controller. @param svg Borrowed complete SVG, never retained.
 * @return True after replacing the retained texture; false for invalid input or decoding failure, preserving the logo.
 */
bool calc_help_set_icon(calc_help_t *help, const string_t *svg);

/**
 * @brief Observe the calculator grid's optional-key count for live reference ticks.
 * @param help Borrowed controller; NULL is ignored.
 * @param keypad Borrowed mathematical grid, or NULL to detach. A weak reference prevents lifetime extension.
 * @note The grid may be destroyed before Help. Freeing Help clears the grid's borrowed controller pointer.
 */
void calc_help_bind_keypad(calc_help_t *help, GtkWidget *keypad);

/**
 * @brief Refresh Getting started examples, operand captions and instructions for the selected entry mode.
 * @param help Borrowed controller; NULL is ignored.
 * @param rpn True for RPN, false for Infix.
 * @note Cached state also applies when Help is first opened. An open guide retains its current topic and query;
 * Every topic, shortcut description, reference introduction and search index follows the new mode. Infix
 * instructions omit stack terminology. Rebuilding a walkthrough returns it to its first step.
 * Calculator values are unchanged.
 */
void calc_help_set_key_mode(calc_help_t *help, bool rpn);

/**
 * @brief Refresh worked RPN lessons and their Infix equivalents for the live angle convention.
 * @param help Borrowed controller; NULL is ignored. @param degrees True for DEG; false for RAD.
 * @note An open walkthrough restarts at its first step with matching algebra, keys, snapshots and search text.
 * The live calculator's angle setting, values, pending entry and memory are never changed by Help.
 */
void calc_help_set_angle_mode(calc_help_t *help, bool degrees);

/**
 * @brief Report the number of optional keys currently displayed by the responsive layout.
 * @param help Borrowed controller; NULL is ignored.
 * @param count Visible optional-key count, including constants, from zero to 32; larger counts are ignored.
 * @note Changes update reference ticks immediately when the guide exists, without recreating its rows.
 */
void calc_help_set_extra_keys(calc_help_t *help, unsigned count);

#endif
