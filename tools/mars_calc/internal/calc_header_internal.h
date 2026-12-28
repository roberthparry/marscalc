/**
 * @file calc_header_internal.h
 * @brief Shared native title-bar controls and tooltip policy for the calculator and its Help illustrations.
 *
 * GUI construction and the illustrated guide use the same GTK widgets and semantic CSS classes for
 * mode indicators, precision steps and icon menus. These constructors add no callbacks or calculator
 * dependencies. Callers attach actions or make the widgets non-interactive for illustrations.
 * All calls require the GTK main thread.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_header_internal.h"
#endif
#ifndef MARS_CALC_HEADER_INTERNAL_H
#define MARS_CALC_HEADER_INTERNAL_H

#include <stdbool.h>
#include <gtk/gtk.h>

/**
 * @brief Create a compact title-bar indicator or precision step without an action handler.
 * @param caption Borrowed UTF-8 caption, copied by GTK; NULL produces an empty indicator.
 * @param precision_step True for the bordered precision-step style; false for a plain text indicator.
 * @return Floating GTK button for parenting; GTK owns it afterwards. Allocation exhaustion is process-fatal.
 * No calculator state is retained or modified. Focus-on-click is disabled, as in the calculator title bar.
 */
GtkWidget *calc_header_indicator_new(const char *caption, bool precision_step);

/**
 * @brief Create a title-bar menu button using an existing symbolic icon resource.
 * @param icon_name Borrowed icon-theme name, copied by GTK; NULL leaves the menu without an icon.
 * @param description Borrowed UTF-8 tooltip; NULL leaves it unset. GTK copies the text.
 * @return Floating menu button for parenting; GTK owns it afterwards. Allocation exhaustion is process-fatal.
 * The caller supplies the menu or popover. No callbacks or calculator state are retained by this constructor.
 */
GtkWidget *calc_header_menu_new(const char *icon_name, const char *description);

/**
 * @brief Create the Help menu button with a skin-coloured, theme-independent circled question mark.
 * @return Floating GTK menu button for parenting; GTK owns its symbol and drawing callback afterwards.
 * Allocation exhaustion is process-fatal. The caller supplies the menu or popover and action handlers.
 * No calculator state is retained. Call only on the GTK main thread, as with the other title-bar constructors.
 */
GtkWidget *calc_header_help_new(void);

/**
 * @brief Enable desktop tooltips or suppress them throughout one served calculator process.
 * @param enabled True for ordinary desktop behaviour; false prevents newly mapped widgets showing tooltips.
 * @return Nothing. No widget ownership or calculator state changes. Call on the GTK main thread before
 * constructing a window. This affects only this process; other calculator instances are unchanged.
 * Re-enabling affects subsequent tooltip updates and maps; previously suppressed widgets retain their flags.
 */
void calc_header_set_tooltips_enabled(bool enabled);

/**
 * @brief Set a widget's explanatory tooltip while respecting the served application's tooltip policy.
 * @param widget Borrowed widget; NULL is ignored.
 * @param description Borrowed UTF-8 text copied by GTK, or NULL to clear it.
 * @return Nothing. Text remains available for inspection when visible tooltips are disabled, but hovering
 * cannot display it. Ownership stays with GTK. Call on the GTK main thread.
 */
void calc_header_tooltip(GtkWidget *widget, const char *description);

#endif
