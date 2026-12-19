/**
 * @file format_scan_internal.h
 * @brief Private typed destination metadata and staged values for atomic text scanning.
 *
 * Shared only by the format scanner and its scalar conversion unit. Public callers use SCAN() and fmt_scan()
 * from format-t.h. Destination metadata is immutable; staged strings belong to one scan until committed or freed.
 */
#if !defined(MARS_FORMAT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_FORMAT_INTERNAL_ACCESS immediately before including format_scan_internal.h"
#endif
#ifndef MARS_FORMAT_SCAN_INTERNAL_H
#define MARS_FORMAT_SCAN_INTERNAL_H

#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_internal.h"

/** @brief Decoded borrowing destination; never owns its name or destination storage. */
typedef struct {
    const char *name; /**< Borrowed field name, or NULL for a positional destination. */
    void *destination; /**< Borrowed writable object or buffer. */
    size_t size; /**< Object size or complete buffer capacity. */
    fmt_scan_type_t type; /**< Fundamental destination type. */
    const fmt_scan_adapter_t *adapter; /**< Borrowed immutable module conversion, or NULL for native types. */
} fmt_scan_impl_t;

/** @brief One staged conversion, owned by the current scanning call. */
typedef struct {
    fmt_scan_impl_t target; /**< Borrowed destination metadata. */
    intmax_t signed_value; /**< Parsed signed integer before native narrowing. */
    uintmax_t unsigned_value; /**< Parsed unsigned integer, boolean or ASCII character. */
    string_t *text; /**< Owned exact text, freed on failure or transferred to a string destination. */
    void *prepared; /**< Owned module staging state; adapter->release frees it after failure or commit. */
    bool assigned; /**< True after this destination's one field has been successfully parsed. */
} fmt_scan_slot_t;

/** @brief Closed scanner conversion families, independent of integer rank. */
typedef enum {
    FMT_SCAN_SIGNED_VALUE, /**< Signed integer with native limits. */
    FMT_SCAN_UNSIGNED_VALUE, /**< Unsigned integer with native limits. */
    FMT_SCAN_CHARACTER_VALUE, /**< One ASCII byte. */
    FMT_SCAN_BOOLEAN_VALUE, /**< true/false or 0/1. */
    FMT_SCAN_BUFFER_VALUE, /**< Bounded character array. */
    FMT_SCAN_STRING_VALUE, /**< Owned string pointer. */
    FMT_SCAN_ADAPTER_VALUE /**< Module-owned staged input conversion. */
} fmt_scan_class_t;

/** @brief Immutable native type policy, indexed directly by fmt_scan_type_t. */
typedef struct {
    size_t size; /**< Required scalar size, or zero for a variable-capacity text buffer. */
    fmt_scan_class_t category; /**< Scalar or text conversion family. */
    intmax_t minimum; /**< Signed lower bound; zero for other categories. */
    uintmax_t maximum; /**< Largest non-negative integer; zero for text categories. */
    /**
     * @brief Commit an already validated staged value without allocation or failure.
     * @param slot Required exclusively owned staged conversion; its destination is writable.
     * @return Nothing. String commits free the previous owned value and transfer slot->text; other commits copy bytes.
     */
    void (*commit)(fmt_scan_slot_t *slot);
} fmt_scan_type_info_t;

/**
 * @brief Resolve a scanner type through the immutable direct-index metadata table.
 * @param type Public destination tag.
 * @return Borrowed process-lifetime policy, or NULL for an invalid type; never free it. Reentrant and allocation-free.
 */
const fmt_scan_type_info_t *fmt_scan_type_info(fmt_scan_type_t type);

/**
 * @brief Parse a native scalar with checked limits into its private staging slot.
 * @param[in,out] slot Required staging destination; caller-owned public storage is never written here.
 * @param part Borrowed compiled replacement field, used for type options and diagnostics.
 * @param[in,out] input Required borrowed cursor, advanced only after success.
 * @param[out] error Optional formatting diagnostic, also published to the calling thread.
 * @return True on success, false for invalid text, incompatible options or range overflow. Retains no input.
 */
bool fmt_scan_scalar(fmt_scan_slot_t *slot, const fmt_part_t *part, const char **input, fmt_error_t *error);

#endif
