/**
 * @file calc_storage_internal.h
 * @brief Controlled internal bounded file reads and atomic replacements for calculator preferences and sessions.
 *
 * All I/O uses the MARS file module. Reads create nothing; replacement writes use private staging resources
 * and clean them on success or failure. Application callers use calc_preferences.h or calc_session.h.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_storage_internal.h"
#endif
#ifndef MARS_CALC_STORAGE_INTERNAL_H
#define MARS_CALC_STORAGE_INTERNAL_H

#include "string-t.h"

/**
 * @brief Read an existing bounded text record without creating directories or files.
 * @param path Borrowed absolute filename. @param limit Maximum accepted bytes.
 * @param text Required output, initially NULL; receives an owned string released with string_free().
 * @return True for success or an absent file (NULL output); false for invalid input, embedded NUL, excessive
 * length, allocation or I/O failure. Failure leaves the output NULL. Calls are synchronous and exclusive.
 */
bool calc_storage_read(const string_t *path, size_t limit, string_t **text);

/**
 * @brief Sync a complete private record and atomically replace the destination.
 * @param path Borrowed absolute filename. @param text Borrowed complete record, not modified or retained.
 * @return True after syncing the private file, publishing it by rename and syncing its containing directory.
 * False on invalid input, allocation or I/O failure. Failures before rename preserve the previous destination;
 * a final directory-sync failure leaves a complete replacement whose crash durability is uncertain. Parent
 * directories may be created and are synced before publication, through their first pre-existing directory.
 * Existing ancestors above that anchor are neither opened nor synced. Staging resources are cleaned on normal return.
 */
bool calc_storage_write(const string_t *path, const string_t *text);

#endif
