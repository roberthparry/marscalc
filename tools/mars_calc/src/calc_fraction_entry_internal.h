/**
 * @file calc_fraction_entry_internal.h
 * @brief Private, lossless fraction editing for the calculator's GTK entry.
 *
 * The display calls these main-thread helpers before ordinary buffer insertion and backspace. Unicode
 * text carries the numerator, denominator and optional whole part, including unfinished entries, so
 * existing session storage and exact parsing need no parallel numeric state or new persistence format.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_fraction_entry_internal.h"
#endif
#ifndef MARS_CALC_FRACTION_ENTRY_INTERNAL_H
#define MARS_CALC_FRACTION_ENTRY_INTERNAL_H

#include <stdbool.h>
#include <gtk/gtk.h>

/**
 * @brief Handle a fraction separator or digits within an editable fraction.
 * @param buffer Borrowed main-thread entry buffer.
 * @param location Insertion iterator, updated after a handled edit.
 * @param text Borrowed UTF-8 insertion bytes.
 * @param length Number of bytes in @p text.
 * @return True if handled, including a redundant separator; stop the original insert-text emission.
 * False leaves ordinary GTK insertion responsible for the text. Replacement respects the input bound.
 */
bool calc_fraction_entry_insert(GtkTextBuffer *buffer, GtkTextIter *location, const char *text, int length);

/**
 * @brief Delete the last denominator digit or undo an unfinished fraction separator.
 * @param view Borrowed main-thread calculator editor.
 * @return True if handled; stop the original backspace emission. False permits normal GTK backspace.
 * A selection is always left to GTK. No calculator values or constant identities are inferred.
 */
bool calc_fraction_entry_backspace(GtkTextView *view);

#endif
