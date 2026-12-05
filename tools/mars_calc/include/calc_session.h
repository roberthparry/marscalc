/**
 * @file calc_session.h
 * @brief Bounded, lossless calculator sessions independent of GTK.
 *
 * Saves one current session by atomic replacement beside the preference file. Numbers retain their backend,
 * precision, exact fractions and signed zeros. Original literals, constant identities and a forward numerical
 * replay list are retained for later precision changes; loading never executes its operations. Loading creates nothing and
 * malformed or unsupported records leave the caller's controller untouched. A session includes at most 64
 * operands, sixteen retained Undo/Redo snapshots and bounded UTF-8 drafts. Existing version 1 and 2 sessions
 * remain readable, including their Undo history. Use exclusively from one thread at a time.
 */
#ifndef MARS_CALC_SESSION_H
#define MARS_CALC_SESSION_H

#include "calc_engine.h"

/** @brief Owned editable drafts and value-only display choices for a saved desktop session. */
typedef struct _calc_session_view_t {
    string_t *input; /**< Owned pending entry, including incomplete expressions; released by calc_session_view_clear(). */
    string_t *drafts[2]; /**< Owned inactive/active mode drafts, indexed by calc_mode_t. */
    string_t *annotations; /**< Owned constant identities and character ranges for the pending numerical entry. */
    string_t *draft_annotations[2]; /**< Owned constant ranges accompanying each mode draft. */
    calc_presentation_t presentation; /**< Decimal, fraction, percent or DMS answer presentation. */
    bool editing; /**< Restore input rather than the answer, even for an empty draft. */
    bool stack; /**< Keep the separate stack pane enabled; temporarily hidden in Infix, retained across launches. */
    bool inverse; /**< Retain inverse keypad functions. */
    bool hyperbolic; /**< Retain hyperbolic keypad functions. */
    unsigned cursor; /**< Pending entry insertion offset in Unicode characters. */
    unsigned anchor; /**< Pending entry selection-anchor offset in Unicode characters. */
} calc_session_view_t;

/**
 * @brief Release a session's owned draft strings and reset all fields; accepts NULL.
 * @param view Caller-owned view, initialised to zero or populated by the session API.
 * @return No value; does not release the view structure itself.
 */
void calc_session_view_clear(calc_session_view_t *view);

/**
 * @brief Resolve a session filename beside the selected preference file, without creating storage.
 * @param preferences Borrowed absolute preference filename.
 * @return Owned filename released with string_free(), or NULL for invalid input/allocation failure.
 */
string_t *calc_session_path(const string_t *preferences);

/**
 * @brief Atomically replace one checksummed session, including shared replay instructions and native caches.
 * @note Both Undo and Redo, including their reachable sources, are saved without changing the live controller.
 * @param path Borrowed absolute filename. @param calculator Borrowed exclusively accessed controller.
 * @param view Borrowed display choices and drafts; strings may be NULL to represent empty drafts.
 * @return True after syncing and publishing the complete private record; false on invalid state, excessive
 * size, allocation or I/O failure. All caller-owned state is preserved on failure. The previous file survives
 * failures before publication; a final directory-sync failure may leave the complete new file, with uncertain
 * crash durability. Successful publication syncs both the file and directory before reporting success.
 */
bool calc_session_save(const string_t *path, const calc_t *calculator, const calc_session_view_t *view);

/**
 * @brief Restore a complete session into independently owned state, without evaluating any saved expression.
 * @param path Borrowed absolute filename. @param calculator Required output, owning the previous controller.
 * @param view Required zero-initialised or owning destination; replaced only on successful restoration.
 * @param found Required output, set true only when a valid saved session replaces the destinations.
 * @return True for a restored or absent file; false for invalid arguments, corruption, unsupported versions,
 * excessive size or I/O/allocation failure. An absent file creates nothing. Existing destinations remain
 * untouched on absence/failure. Release a restored controller with calc_free() and drafts with calc_session_view_clear().
 */
bool calc_session_load(const string_t *path, calc_t **calculator, calc_session_view_t *view, bool *found);

#endif
