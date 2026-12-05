/**
 * @file calc_help_usage_internal.h
 * @brief Private Help orientation page and packaged still screenshot illustration.
 *
 * The topic builder constructs the first Help page through this interface. Its nested screenshot is loaded
 * from a single packaged PNG. No runtime captures, refresh callbacks or network services are used.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_help_usage_internal.h"
#endif
#ifndef MARS_CALC_HELP_USAGE_INTERNAL_H
#define MARS_CALC_HELP_USAGE_INTERNAL_H

#include <gtk/gtk.h>

/**
 * @brief Build orientation instructions with a screenshot of this same Help page and its reference tick legend.
 * @param rpn True for RPN directions; false for Infix single-display instructions without stack references.
 * @return Floating widget for parenting. GTK owns the loaded image afterwards; a missing asset leaves an empty frame.
 * Allocation exhaustion is process-fatal. Requires the main thread; never changes live calculator state.
 */
GtkWidget *calc_help_usage_new(bool rpn);

/**
 * @brief Assemble navigation, practising and reference legend prose from the same records as the visible page.
 * @param rpn Selected entry mode; only the matching prose is indexed.
 * @return Owned UTF-8 text for release with g_free(); allocation exhaustion is process-fatal.
 */
char *calc_help_usage_search(bool rpn);

#endif
