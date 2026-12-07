/**
 * @file calc_fraction_internal.h
 * @brief Controlled fraction-key presentation shared by the native calculator, Help and GUI tests.
 *
 * The entry module derives the mixed-number cue from the current editable token. Consumers need no
 * parsing state or private controller layout. The same native caption attributes appear on the keypad
 * and in offline Help, while answer presentation remains under the window controller's control.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_fraction_internal.h"
#endif
#ifndef MARS_SHARED_CALC_FRACTION_INTERNAL_H
#define MARS_SHARED_CALC_FRACTION_INTERNAL_H

#include <stdbool.h>
#include <gtk/gtk.h>

/**
 * @brief Set a native key caption, making b/c smaller than the whole part in an a b/c caption.
 * @param label Borrowed main-thread GTK label, owned by its button or Help illustration.
 * @param caption Borrowed UTF-8 caption, copied by GTK; NULL means an empty caption.
 * @return Nothing. Other captions restore ordinary label typography. GTK owns the resulting text and
 * attributes; the caller retains ownership of @p label. No calculator value or entry is changed.
 */
void calc_fraction_key_label(GtkLabel *label, const char *caption);

/**
 * @brief Refresh the fraction button from the editable token or the current answer presentation.
 * @param button Borrowed main-thread native keypad button with an ordinary GtkLabel child.
 * @param buffer Borrowed display buffer; its text, selection and insertion point are unchanged.
 * @param editing True for an editable entry; false for a completed answer or diagnostic.
 * @param answer_caption Borrowed answer caption, such as Frac or Dec; copied by GTK when not editing.
 * @return Nothing. A completed ordinary fraction or an unfinished mixed fraction at the cursor shows
 * a b/c; other editable tokens show a/b. Only the bounded neighbouring fraction token is inspected.
 * Tooltip and native label attributes follow the caption. No state or widget references are retained.
 */
void calc_fraction_key_update(GtkButton *button, GtkTextBuffer *buffer, bool editing, const char *answer_caption);

#endif
