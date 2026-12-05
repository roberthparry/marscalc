/**
 * @file calc_help_credits_internal.h
 * @brief Private constructor for the calculator About window's grouped acknowledgements.
 *
 * Used by the Help controller while constructing one native About dialog. Only project, library and artwork
 * attribution text crosses this interface; controller storage and numerical state remain private. Complete
 * distribution notices and source records are maintained in packaging/marscalc/copyright.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_help_credits_internal.h"
#endif
#ifndef MARS_CALC_HELP_CREDITS_INTERNAL_H
#define MARS_CALC_HELP_CREDITS_INTERNAL_H

#include <gtk/gtk.h>

/**
 * @brief Add numerical, desktop, support, data and artwork acknowledgements to an About dialog.
 * @param about Borrowed native About dialog; an invalid object is rejected through GTK's runtime checks.
 * Call once during construction on the GTK main thread. GTK copies the credit strings; the caller retains
 * ownership of the dialog. No files, network resources or calculator values are accessed. Allocation
 * exhaustion follows GTK's process-fatal policy; no ownership is returned or transferred.
 */
void calc_help_about_add_credits(GtkAboutDialog *about);

#endif
