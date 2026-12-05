/**
 * @file format_colours_internal.h
 * @brief Private compiled colour prefixes for native presentations and semantic binding roles.
 *
 * Used only by the formatter compiler and renderer. Type-owning adapters use the borrowed prefix accessors in
 * format-t.h. No mathematical types or static lookup tables belong to this interface.
 */
#ifndef MARS_FORMAT_COLOURS_INTERNAL_H
#define MARS_FORMAT_COLOURS_INTERNAL_H
#if !defined(MARS_FORMAT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Private header requires MARS_FORMAT_INTERNAL_ACCESS."
#endif

#include "format-t.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

/** @brief Template-owned styles resolved once from leading bracket directives. */
struct _fmt_colours_t {
    fmt_mask_decoration_t decoration[FMT_COLOUR_ROLE_COUNT]; /**< Compiled effects and foreground values. */
    char prefix[FMT_COLOUR_ROLE_COUNT][48]; /**< Complete SGR prefixes, or empty strings. */
    bool selected[FMT_COLOUR_ROLE_COUNT]; /**< Whether a role was explicitly supplied. */
    char begin[FMT_COLOUR_ROLE_COUNT][56]; /**< Reset followed by an independent role's SGR prefix. */
    char restore[56]; /**< Reset followed by the default foreground and effects. */
};

/**
 * @brief Compile leading colour brackets when they qualify a native presentation or contain binding overrides.
 * @param text Borrowed field span, not necessarily NUL-terminated.
 * @param length Exact readable span length.
 * @param native Type-owned native syntax takes precedence over automatic mask recognition.
 * @param[out] consumed Required byte count; zero leaves ordinary mask brackets to the mask compiler.
 * @param[out] colours Required destination for an owned plan, released with free(), or NULL when unused.
 * @param[out] error Optional failure details.
 * @return True on success, false on allocation, invalid role style or syntax failure; retains no input storage.
 */
bool fmt_colours_compile(const char *text, size_t length, bool native, size_t *consumed, fmt_colours_t **colours,
                         fmt_error_t *error);

/**
 * @brief Decorate owned native presentation text with its compiled default style.
 * @param text Owned text, consumed even on failure; NULL is accepted.
 * @param colours Borrowed immutable plan or NULL.
 * @return Owned text released with string_free(), or NULL on allocation failure. Reentrant.
 */
string_t *fmt_colours_apply(string_t *text, const fmt_colours_t *colours);

#endif
