/**
 * @file format_colour.c
 * @brief Compile formatting text effects, colour names and numbered palettes into terminal SGR prefixes.
 *
 * Uses an immutable minimal perfect-hash dictionary for CSS opaque names and the MARS Amber and Peach additions.
 * The original eight colour names retain terminal-theme SGR codes; other names and numbered palette entries
 * use fixed RGB. A separate nine-slot perfect hash resolves seven text effects and their spelling aliases.
 * Effects accumulate within each section, while later foreground selections replace earlier colours.
 * Script effects select Unicode substitutions; no terminal-specific script controls are emitted.
 * Resolution allocates nothing and runs only while compiling custom format sections; rendering reuses one prefix.
 */
#include <ctype.h>
#include <stdio.h>
#include <string.h>

#include "format-t.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

static unsigned fmt_colour_style(const char *text, size_t length)
{
    /* Seed 46 places all nine spellings in nine occupied slots, with no probing or empty entries. */
    static const struct { const char *name; size_t length; fmt_style_t flag; } names[9] = {
        {"dim",            3u, FMT_STYLE_DIM},
        {"underlined",    10u, FMT_STYLE_UNDERLINE},
        {"italic",         6u, FMT_STYLE_ITALIC},
        {"subscript",      9u, FMT_STYLE_SUBSCRIPT},
        {"bold",           4u, FMT_STYLE_BOLD},
        {"strike",         6u, FMT_STYLE_STRIKE},
        {"underline",      9u, FMT_STYLE_UNDERLINE},
        {"strikethrough", 13u, FMT_STYLE_STRIKE},
        {"superscript",   11u, FMT_STYLE_SUPERSCRIPT},
    };
    uint32_t hash = UINT32_C(2166136261) ^ UINT32_C(46);
    for (size_t i = 0; i < length; ++i)
        hash = (hash ^ fmt_mask_lower((unsigned char)text[i])) * UINT32_C(16777619);
    hash ^= hash >> 16u;
    size_t slot = hash % 9u;
    return length == names[slot].length && !fmt_mask_ascii_compare(text, names[slot].name, length) ?
           names[slot].flag : 0u;
}

static bool fmt_colour_prefix(char *prefix, size_t capacity, const fmt_mask_decoration_t *decoration)
{
    static const char style_codes[] = "12349";
    char sequence[48] = "\033[";
    size_t length = 2u;
    /* Five fixed ANSI effect bits are considered once at compilation; Unicode script effects add no SGR codes. */
    for (unsigned bit = 0; bit < sizeof(style_codes) - 1u; ++bit) {
        if (!(decoration->styles & (1u << bit)))
            continue;
        sequence[length++] = style_codes[bit];
        sequence[length++] = ';';
    }
    if (decoration->has_colour) {
        unsigned rgb = decoration->rgb;
        int count = decoration->ansi ?
            snprintf(sequence + length, sizeof(sequence) - length, "%um", decoration->ansi) :
            snprintf(sequence + length, sizeof(sequence) - length, "38;2;%u;%u;%um",
                     rgb >> 16, (rgb >> 8) & 255u, rgb & 255u);
        if (count < 0 || (size_t)count >= sizeof(sequence) - length)
            return false;
        length += (size_t)count;
    } else if (length > 2u) {
        sequence[length - 1u] = 'm';
        sequence[length] = '\0';
    } else {
        length = 0u;
        sequence[0] = '\0';
    }
    if (length >= capacity)
        return false;
    memcpy(prefix, sequence, length + 1u);
    return true;
}

static bool fmt_colour_palette(const char *text, size_t length, unsigned *colour)
{
    static const unsigned rgb[56] = {
        0x000000, 0xffffff, 0xff0000, 0x00ff00, 0x0000ff, 0xffff00, 0xff00ff, 0x00ffff,
        0x800000, 0x008000, 0x000080, 0x808000, 0x800080, 0x008080, 0xc0c0c0, 0x808080,
        0x9999ff, 0x993366, 0xffffcc, 0xccffff, 0x660066, 0xff8080, 0x0066cc, 0xccccff,
        0x000080, 0xff00ff, 0xffff00, 0x00ffff, 0x800080, 0x800000, 0x008080, 0x0000ff,
        0x00ccff, 0xccffff, 0xccffcc, 0xffff99, 0x99ccff, 0xff99cc, 0xcc99ff, 0xffcc99,
        0x3366ff, 0x33cccc, 0x99cc00, 0xffcc00, 0xff9900, 0xff6600, 0x666699, 0x969696,
        0x003366, 0x339966, 0x003300, 0x333300, 0x993300, 0x993366, 0x333399, 0x333333,
    };
    if (length <= 5u || fmt_mask_ascii_compare(text, "Color", 5u))
        return false;
    size_t at = 5u;
    while (at < length && text[at] == ' ')
        ++at;
    unsigned number = 0;
    for (; at < length; ++at) {
        if (!isdigit((unsigned char)text[at]) || number > 56u)
            return false;
        number = number * 10u + (unsigned)(text[at] - '0');
    }
    if (!number || number > 56u)
        return false;
    *colour = rgb[number - 1u];
    return true;
}

/* Compile one borrowed decoration directive, preserving the caller's state on invalid input. */
bool fmt_mask_colour(char *prefix, size_t capacity, fmt_mask_decoration_t *decoration,
                     const char *text, size_t length)
{
    while (length && text[length - 1u] == ' ')
        --length;
    size_t at = 0u;
    while (at < length && text[at] == ' ')
        ++at;
    if (at == length)
        return false;
    fmt_mask_decoration_t resolved = *decoration;
    while (at < length) {
        size_t end = at;
        while (end < length && text[end] != ' ')
            ++end;
        unsigned style = fmt_colour_style(text + at, end - at);
        if (!style) {
            unsigned rgb = 0u, ansi = 0u;
            if (!fmt_mask_colour_named(text + at, length - at, &rgb, &ansi) &&
                !fmt_colour_palette(text + at, length - at, &rgb))
                return false;
            resolved.rgb = rgb;
            resolved.ansi = ansi;
            resolved.has_colour = true;
            break;
        }
        if (style & (FMT_STYLE_SUPERSCRIPT | FMT_STYLE_SUBSCRIPT))
            resolved.styles &= ~(FMT_STYLE_SUPERSCRIPT | FMT_STYLE_SUBSCRIPT);
        resolved.styles |= style;
        at = end;
        while (at < length && text[at] == ' ')
            ++at;
    }
    if (!fmt_colour_prefix(prefix, capacity, &resolved))
        return false;
    *decoration = resolved;
    return true;
}

/* Share compiled effects between mask sections and native presentation prefixes. */
string_t *fmt_colour_apply(string_t *text, const fmt_mask_decoration_t *decoration, const char *prefix)
{
    if (decoration->styles & (FMT_STYLE_SUPERSCRIPT | FMT_STYLE_SUBSCRIPT))
        return fmt_mask_script(text, decoration->styles, prefix);
    if (!text || !*prefix)
        return text;
    string_t *out = string_new_with(prefix);
    if (out && (string_append_string(out, text) != 0 || string_append_cstr(out, "\033[0m") != 0)) {
        string_free(out);
        out = NULL;
    }
    string_free(text);
    return out;
}
