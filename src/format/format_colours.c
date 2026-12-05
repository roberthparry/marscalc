/**
 * @file format_colours.c
 * @brief Compile native-presentation colour prefixes and semantic binding overrides.
 *
 * Leading brackets reuse the colour and effect perfect hashes. Two checked role slots recognise const and var;
 * rendering borrows prebuilt reset/restore sequences without parsing names or learning about native value types.
 * Ordinary numeric/date mask sections retain their existing independent colour-selection rules.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "format-t.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_colours_internal.h"

static fmt_colour_role_t fmt_colours_role(const char *text, size_t length, size_t *offset)
{
    static const struct { const char *name; size_t length; fmt_colour_role_t role; } roles[2] = {
        {"var", 3u, FMT_COLOUR_VAR},
        {"const", 5u, FMT_COLOUR_CONST},
    };
    size_t word = 0u;
    while (word < length && text[word] != ' ')
        ++word;
    size_t slot = fmt_mask_lower((unsigned char)text[0]) & 1u;
    if (word != roles[slot].length || fmt_mask_ascii_compare(text, roles[slot].name, word))
        return FMT_COLOUR_VALUE;
    *offset = word;
    while (*offset < length && text[*offset] == ' ')
        ++*offset;
    return roles[slot].role;
}

/* Compile owned presentation prefixes, leaving ordinary mask sections intact. */
bool fmt_colours_compile(const char *text, size_t length, bool native, size_t *consumed, fmt_colours_t **colours,
                         fmt_error_t *error)
{
    *consumed = 0u;
    *colours = NULL;
    if (!length || text[0] != '[')
        return true;
    fmt_colours_t plan = {0};
    size_t at = 0u;
    while (at < length && text[at] == '[') {
        size_t first = at + 1u, end = first;
        while (end < length && text[end] != ']')
            ++end;
        if (end == length)
            return true;
        size_t offset = 0u;
        fmt_colour_role_t role = fmt_colours_role(text + first, end - first, &offset);
        if (!fmt_mask_colour(plan.prefix[role], sizeof(plan.prefix[role]), &plan.decoration[role],
                             text + first + offset, end - first - offset))
            return true;
        if (role != FMT_COLOUR_VALUE && (!plan.decoration[role].has_colour ||
            (plan.decoration[role].styles & (FMT_STYLE_SUPERSCRIPT | FMT_STYLE_SUBSCRIPT))))
            return fmt_error_set(error, FMT_ERROR_TYPE, SIZE_MAX, SIZE_MAX,
                                 "binding overrides require a colour with optional ANSI text effects");
        plan.selected[role] = true;
        at = end + 1u;
    }
    bool bindings = plan.selected[FMT_COLOUR_CONST] || plan.selected[FMT_COLOUR_VAR];
    if (!at || (!native && !bindings && at < length && fmt_mask_detect(text + at, length - at)))
        return true;
    for (unsigned role = FMT_COLOUR_CONST; role < FMT_COLOUR_ROLE_COUNT; ++role)
        if (plan.selected[role])
            snprintf(plan.begin[role], sizeof(plan.begin[role]), "\033[0m%s", plan.prefix[role]);
    snprintf(plan.restore, sizeof(plan.restore), "\033[0m%s", plan.prefix[FMT_COLOUR_VALUE]);
    *colours = malloc(sizeof(**colours));
    if (!*colours)
        return fmt_error_set(error, FMT_ERROR_MEMORY, SIZE_MAX, SIZE_MAX, "cannot allocate native colour prefixes");
    **colours = plan;
    *consumed = at;
    return true;
}

/* Apply a compiled default prefix without reinterpreting the native presentation. */
string_t *fmt_colours_apply(string_t *text, const fmt_colours_t *colours)
{
    if (!text || !colours || !colours->selected[FMT_COLOUR_VALUE])
        return text;
    return fmt_colour_apply(text, &colours->decoration[FMT_COLOUR_VALUE], colours->prefix[FMT_COLOUR_VALUE]);
}

/* Borrow the resolved independent colour of a binding role. */
const char *fmt_colours_begin(const fmt_options_t *options, fmt_colour_role_t role)
{
    return options && options->colours && role > FMT_COLOUR_VALUE && role < FMT_COLOUR_ROLE_COUNT &&
           options->colours->selected[role] ? options->colours->begin[role] : NULL;
}

/* Restore the containing field's base colour and effects. */
const char *fmt_colours_restore(const fmt_options_t *options)
{
    return options && options->colours ? options->colours->restore : "";
}
