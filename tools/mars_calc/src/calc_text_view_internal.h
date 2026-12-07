/**
 * @file calc_text_view_internal.h
 * @brief Private content-sized GTK editor for the calculator answer display.
 *
 * The display uses this GtkTextView subclass so GTK can centre complete result text using its native
 * alignment machinery. Vertical measurement uses the current rendered line geometry, including fallback fonts
 * and text tags, rather than a separate Pango layout or the previous frame's cached height. Editing and scrolling
 * retain GtkTextView's ordinary behaviour. Fraction glyphs use a proportional sans-serif face at the same
 * font size, avoiding the cramped single-cell fractions in monospace fonts. Candidate line measurements
 * share those attributes so complex-answer reflow agrees with the painted display.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_text_view_internal.h"
#endif
#ifndef MARS_CALC_TEXT_VIEW_INTERNAL_H
#define MARS_CALC_TEXT_VIEW_INTERNAL_H

#include <gtk/gtk.h>

/**
 * @brief Create an editable text view whose centred results measure their complete current rendered lines.
 * @return Floating GtkTextView widget for the owning display to parent. GTK releases it with its widget tree.
 * Native GTK alignment handles placement; no centring margins, offsets or calculator values are calculated.
 * GTK_ALIGN_FILL retains ordinary vertical editor measurement. Horizontal overflow stays in the scroll
 * adjustments rather than requesting a wider window. Call only on the GTK main thread after gtk_init().
 */
GtkWidget *calc_text_view_new(void);

/**
 * @brief Create a candidate text layout with the editor's fraction typography.
 * @param view Borrowed calculator editor whose CSS supplies the base font and size.
 * @param text Borrowed, valid, null-terminated UTF-8 candidate answer text.
 * @return Newly owned PangoLayout; release with g_object_unref(). Fraction characters use the same
 * proportional face as the text buffer, while all other characters retain the base font. Call only on
 * the GTK main thread. The layout does not retain @p text or modify the editor's contents.
 */
PangoLayout *calc_text_view_layout(GtkWidget *view, const char *text);

#endif
