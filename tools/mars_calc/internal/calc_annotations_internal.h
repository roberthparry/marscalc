/**
 * @file calc_annotations_internal.h
 * @brief Controlled internal native validation of named-constant entry ranges shared by sessions and the GTK display.
 *
 * Session validation must remain independent of GTK. These bounded records identify character ranges and
 * explicitly selected constants; they never infer an identity from numerical digits or evaluate a function.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_annotations_internal.h"
#endif
#ifndef MARS_CALC_ANNOTATIONS_INTERNAL_H
#define MARS_CALC_ANNOTATIONS_INTERNAL_H

#include "string-t.h"

/** @brief One validated constant annotation using GTK-compatible Unicode code-point offsets. */
typedef struct _calc_annotation_t {
    unsigned start; /**< Inclusive character offset. */
    unsigned end; /**< Exclusive character offset. */
    char name[128]; /**< NUL-terminated, known constant identity. */
} calc_annotation_t;

/**
 * @brief Decode one non-empty annotation record without computing a constant approximation.
 * @param cursor Required borrowed input cursor; advances on success. @param annotation Required output record.
 * @return True for one valid record; false on invalid numbers, names or delimiters. Output is unspecified on failure.
 */
bool calc_annotation_next(const char **cursor, calc_annotation_t *annotation);

/**
 * @brief Validate all annotation identities, ordered ranges and offsets against their visible entry.
 * @param text Borrowed UTF-8 entry, or NULL for empty text. @param annotations Borrowed records, or NULL for none.
 * @return True for valid bounded metadata; false for malformed records, overlapping ranges or excessive lengths.
 * No state is modified and no mathematical operations are executed.
 */
bool calc_annotations_valid(const string_t *text, const string_t *annotations);

#endif
