/**
 * @file calc_entry_internal.h
 * @brief Private GTK entry annotations retaining constant identities behind displayed digits and symbols.
 *
 * The display owns the text buffer. This helper stores constant origins in invisible GTK tags, drops an
 * origin when its digits are edited, and serialises bounded character ranges for session and draft recovery.
 * It performs no mathematical rewriting. All calls belong to the GTK main thread.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_entry_internal.h"
#endif
#ifndef MARS_CALC_ENTRY_INTERNAL_H
#define MARS_CALC_ENTRY_INTERNAL_H

#include <gtk/gtk.h>

#include "string-t.h"

/**
 * @brief Remove all calculator constant tags from a borrowed buffer.
 * @param buffer Main-thread text buffer; owned by the display. @return Nothing; releases tag metadata.
 */
void calc_entry_clear(GtkTextBuffer *buffer);

/**
 * @brief Mark displayed digits or a symbol as an explicitly inserted named constant.
 * @param buffer Borrowed main-thread buffer. @param start Inclusive character offset. @param end Exclusive offset.
 * @param name Borrowed constant identity, copied on success.
 * @return True on success; false on invalid ranges, an unknown identity or allocation failure. Text is unchanged.
 */
bool calc_entry_mark(GtkTextBuffer *buffer, unsigned start, unsigned end, const char *name);

/**
 * @brief Copy an entry's evaluation source, replacing intact annotated constants with their identities.
 * @param buffer Borrowed main-thread buffer.
 * @return Owned source released with string_free(), or NULL on allocation failure. Edited digits remain literals.
 */
string_t *calc_entry_source(GtkTextBuffer *buffer);

/**
 * @brief Encode intact constant ranges without expanding or recomputing their mathematical values.
 * @param buffer Borrowed main-thread buffer.
 * @return Owned bounded metadata released with string_free(), or NULL on allocation failure or excessive size.
 */
string_t *calc_entry_export(GtkTextBuffer *buffer);

/**
 * @brief Restore validated constant ranges over an already restored numerical entry.
 * @param buffer Borrowed main-thread buffer. @param annotations Borrowed metadata; NULL means no constants.
 * @return True on success; false on malformed ranges, unknown identities or allocation failure. Text is untouched.
 * Existing annotations are cleared first. Failure clears all partially restored annotations.
 */
bool calc_entry_import(GtkTextBuffer *buffer, const string_t *annotations);

/**
 * @brief Keep newly inserted characters outside inherited constant annotations.
 * @param buffer Borrowed text buffer. @param end Iterator after GTK's inserted text.
 * @param text Inserted UTF-8 bytes. @param length Inserted byte count. @param data Unused callback context.
 * @return Nothing. Connect after insert-text; editing inside a constant invalidates its complete original digits.
 * Only constant-identity tags are removed from inserted characters; independent typography tags remain intact.
 */
void calc_entry_inserted(GtkTextBuffer *buffer, GtkTextIter *end, char *text, int length, gpointer data);

/**
 * @brief Exercise constant entry, edits, retained views and session recovery in an isolated GTK smoke fixture.
 * @return True when all checks pass; false otherwise. Owns and releases its display, controllers and temporary files.
 * Call only from the optional main-thread smoke route after GTK initialisation; user state is never accessed.
 */
bool calc_smoke_entry_sources(void);

#endif
