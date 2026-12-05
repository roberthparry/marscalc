/**
 * @file calc_text_view_internal.h
 * @brief Private content-sized GTK editor for the calculator answer display.
 *
 * The display uses this GtkTextView subclass so GTK can centre complete result text using its native
 * alignment machinery. Vertical measurement lays out the current buffer with Pango rather than using the previous
 * frame's cached content height. Editing and scrolling retain GtkTextView's ordinary behaviour.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_text_view_internal.h"
#endif
#ifndef MARS_CALC_TEXT_VIEW_INTERNAL_H
#define MARS_CALC_TEXT_VIEW_INTERNAL_H

#include <gtk/gtk.h>

/**
 * @brief Create an editable text view whose centred results measure their current complete buffer with Pango.
 * @return Floating GtkTextView widget for the owning display to parent. GTK releases it with its widget tree.
 * Native GTK alignment handles placement; no centring margins, offsets or calculator values are calculated.
 * GTK_ALIGN_FILL retains ordinary vertical editor measurement. Horizontal overflow stays in the scroll
 * adjustments rather than requesting a wider window. Call only on the GTK main thread after gtk_init().
 */
GtkWidget *calc_text_view_new(void);

#endif
