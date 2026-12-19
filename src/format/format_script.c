/**
 * @file format_script.c
 * @brief Substitute portable Unicode subscript and superscript glyphs in rendered mask fields.
 *
 * Directly indexes an explicit ASCII mapping for digits, signs, parentheses and supported Latin letters.
 * Values are checked against UnicodeData 17.0.0 compatibility decompositions; ASCII hyphen-minus follows
 * the corresponding mathematical minus glyph. Other UTF-8 text and terminal control sequences are preserved.
 * This renderer consumes owned strings, fuses Unicode conversion and any ANSI prefix in one output pass and uses
 * no terminal-specific script controls, locale data files or runtime dependencies. Unchanged uncoloured text is
 * returned without allocation. Unicode data licence: see THIRD_PARTY_NOTICES.md.
 * Reference: https://www.unicode.org/Public/17.0.0/ucd/UnicodeData.txt
 */
#include <string.h>

#include "format-t.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

static size_t fmt_script_escape_end(const char *bytes, size_t length, size_t at)
{
    if (at + 1u == length)
        return length;
    unsigned char kind = (unsigned char)bytes[at + 1u];
    size_t end = at + 2u;
    if (kind == '[') {
        while (end < length && (unsigned char)bytes[end] >= 0x20u && (unsigned char)bytes[end] <= 0x3fu)
            ++end;
        return end < length && (unsigned char)bytes[end] >= 0x40u && (unsigned char)bytes[end] <= 0x7eu ?
               end + 1u : length;
    }
    if (kind && strchr("]PX^_", kind)) {
        while (end < length) {
            if (kind == ']' && bytes[end] == '\a')
                return end + 1u;
            if (bytes[end] == '\033' && end + 1u < length && bytes[end + 1u] == '\\')
                return end + 2u;
            ++end;
        }
        return length;
    }
    return end;
}

/* Consume owned text and substitute supported script glyphs, preserving unconverted spans exactly. */
string_t *fmt_mask_script(string_t *text, unsigned styles, const char *prefix)
{
    if (!text || !(styles & (FMT_STYLE_SUPERSCRIPT | FMT_STYLE_SUBSCRIPT)))
        return text;
    static const uint32_t replacements[128][2] = {
        ['('] = {UINT32_C(0x0207d), UINT32_C(0x0208d)},
        [')'] = {UINT32_C(0x0207e), UINT32_C(0x0208e)},
        ['+'] = {UINT32_C(0x0207a), UINT32_C(0x0208a)},
        ['-'] = {UINT32_C(0x0207b), UINT32_C(0x0208b)},
        ['0'] = {UINT32_C(0x02070), UINT32_C(0x02080)},
        ['1'] = {UINT32_C(0x000b9), UINT32_C(0x02081)},
        ['2'] = {UINT32_C(0x000b2), UINT32_C(0x02082)},
        ['3'] = {UINT32_C(0x000b3), UINT32_C(0x02083)},
        ['4'] = {UINT32_C(0x02074), UINT32_C(0x02084)},
        ['5'] = {UINT32_C(0x02075), UINT32_C(0x02085)},
        ['6'] = {UINT32_C(0x02076), UINT32_C(0x02086)},
        ['7'] = {UINT32_C(0x02077), UINT32_C(0x02087)},
        ['8'] = {UINT32_C(0x02078), UINT32_C(0x02088)},
        ['9'] = {UINT32_C(0x02079), UINT32_C(0x02089)},
        ['='] = {UINT32_C(0x0207c), UINT32_C(0x0208c)},
        ['A'] = {UINT32_C(0x01d2c), UINT32_C(0x00000)},
        ['B'] = {UINT32_C(0x01d2e), UINT32_C(0x00000)},
        ['C'] = {UINT32_C(0x0a7f2), UINT32_C(0x00000)},
        ['D'] = {UINT32_C(0x01d30), UINT32_C(0x00000)},
        ['E'] = {UINT32_C(0x01d31), UINT32_C(0x00000)},
        ['F'] = {UINT32_C(0x0a7f3), UINT32_C(0x00000)},
        ['G'] = {UINT32_C(0x01d33), UINT32_C(0x00000)},
        ['H'] = {UINT32_C(0x01d34), UINT32_C(0x00000)},
        ['I'] = {UINT32_C(0x01d35), UINT32_C(0x00000)},
        ['J'] = {UINT32_C(0x01d36), UINT32_C(0x00000)},
        ['K'] = {UINT32_C(0x01d37), UINT32_C(0x00000)},
        ['L'] = {UINT32_C(0x01d38), UINT32_C(0x00000)},
        ['M'] = {UINT32_C(0x01d39), UINT32_C(0x00000)},
        ['N'] = {UINT32_C(0x01d3a), UINT32_C(0x00000)},
        ['O'] = {UINT32_C(0x01d3c), UINT32_C(0x00000)},
        ['P'] = {UINT32_C(0x01d3e), UINT32_C(0x00000)},
        ['Q'] = {UINT32_C(0x0a7f4), UINT32_C(0x00000)},
        ['R'] = {UINT32_C(0x01d3f), UINT32_C(0x00000)},
        ['S'] = {UINT32_C(0x0a7f1), UINT32_C(0x00000)},
        ['T'] = {UINT32_C(0x01d40), UINT32_C(0x00000)},
        ['U'] = {UINT32_C(0x01d41), UINT32_C(0x00000)},
        ['V'] = {UINT32_C(0x02c7d), UINT32_C(0x00000)},
        ['W'] = {UINT32_C(0x01d42), UINT32_C(0x00000)},
        ['a'] = {UINT32_C(0x01d43), UINT32_C(0x02090)},
        ['b'] = {UINT32_C(0x01d47), UINT32_C(0x00000)},
        ['c'] = {UINT32_C(0x01d9c), UINT32_C(0x00000)},
        ['d'] = {UINT32_C(0x01d48), UINT32_C(0x00000)},
        ['e'] = {UINT32_C(0x01d49), UINT32_C(0x02091)},
        ['f'] = {UINT32_C(0x01da0), UINT32_C(0x00000)},
        ['g'] = {UINT32_C(0x01d4d), UINT32_C(0x00000)},
        ['h'] = {UINT32_C(0x002b0), UINT32_C(0x02095)},
        ['i'] = {UINT32_C(0x02071), UINT32_C(0x01d62)},
        ['j'] = {UINT32_C(0x002b2), UINT32_C(0x02c7c)},
        ['k'] = {UINT32_C(0x01d4f), UINT32_C(0x02096)},
        ['l'] = {UINT32_C(0x002e1), UINT32_C(0x02097)},
        ['m'] = {UINT32_C(0x01d50), UINT32_C(0x02098)},
        ['n'] = {UINT32_C(0x0207f), UINT32_C(0x02099)},
        ['o'] = {UINT32_C(0x01d52), UINT32_C(0x02092)},
        ['p'] = {UINT32_C(0x01d56), UINT32_C(0x0209a)},
        ['q'] = {UINT32_C(0x107a5), UINT32_C(0x00000)},
        ['r'] = {UINT32_C(0x002b3), UINT32_C(0x01d63)},
        ['s'] = {UINT32_C(0x002e2), UINT32_C(0x0209b)},
        ['t'] = {UINT32_C(0x01d57), UINT32_C(0x0209c)},
        ['u'] = {UINT32_C(0x01d58), UINT32_C(0x01d64)},
        ['v'] = {UINT32_C(0x01d5b), UINT32_C(0x01d65)},
        ['w'] = {UINT32_C(0x002b7), UINT32_C(0x00000)},
        ['x'] = {UINT32_C(0x002e3), UINT32_C(0x02093)},
        ['y'] = {UINT32_C(0x002b8), UINT32_C(0x00000)},
        ['z'] = {UINT32_C(0x01dbb), UINT32_C(0x00000)},
    };
    unsigned script = (styles & FMT_STYLE_SUBSCRIPT) != 0u;
    const char *bytes = string_c_str(text);
    size_t length = string_byte_length(text), begin = 0u;
    string_t *out = NULL;
    for (size_t at = 0u; at < length; ++at) {
        unsigned char byte = (unsigned char)bytes[at];
        if (byte == '\033') {
            at = fmt_script_escape_end(bytes, length, at) - 1u;
            continue;
        }
        uint32_t replacement = byte < 128u ? replacements[byte][script] : 0u;
        if (!replacement)
            continue;
        if (!out)
            out = string_new_with(prefix);
        if (!out || string_append_utf8_exact(out, bytes + begin, at - begin) != 0 ||
            string_append_rune(out, rune_from_value(replacement)) != 0) {
            string_free(out);
            string_free(text);
            return NULL;
        }
        begin = at + 1u;
    }
    if (!out && !*prefix)
        return text;
    if (!out)
        out = string_new_with(prefix);
    bool ok = out && string_append_utf8_exact(out, bytes + begin, length - begin) == 0 &&
              (!*prefix || string_append_cstr(out, "\033[0m") == 0);
    string_free(text);
    if (!ok) {
        string_free(out);
        return NULL;
    }
    return out;
}

/* Share native mathematical fraction typography without introducing a numerical backend dependency. */
string_t *fmt_fraction_text(const char *numerator, const char *denominator, bool negative)
{
    if (!numerator || !*numerator || !denominator || !*denominator ||
        strspn(numerator, "0123456789") != strlen(numerator) ||
        strspn(denominator, "0123456789") != strlen(denominator) ||
        (numerator[0] == '0' && numerator[1]) || denominator[0] == '0')
        return NULL;
    static const char *const glyphs[11][8] = {
        [2][1]  = "½",
        [3][1]  = "⅓",
        [3][2]  = "⅔",
        [4][1]  = "¼",
        [4][3]  = "¾",
        [5][1]  = "⅕",
        [5][2]  = "⅖",
        [5][3]  = "⅗",
        [5][4]  = "⅘",
        [6][1]  = "⅙",
        [6][5]  = "⅚",
        [7][1]  = "⅐",
        [8][1]  = "⅛",
        [8][3]  = "⅜",
        [8][5]  = "⅝",
        [8][7]  = "⅞",
        [9][1]  = "⅑",
        [10][1] = "⅒",
    };
    unsigned n = numerator[1] ? 8 : (unsigned)(numerator[0] - '0');
    unsigned d = !strcmp(denominator, "10") ? 10 :
                 denominator[1] ? 11 : (unsigned)(denominator[0] - '0');
    const char *glyph = n < 8 && d < 11 ? glyphs[d][n] : NULL;
    if (glyph || !strcmp(denominator, "1")) {
        string_t *out = string_new_with(negative ? "-" : "");
        if (out && string_append_cstr(out, glyph ? glyph : numerator) == 0)
            return out;
        string_free(out);
        return NULL;
    }
    string_t *top = fmt_mask_script(string_new_with(numerator), FMT_STYLE_SUPERSCRIPT, "");
    string_t *bottom = fmt_mask_script(string_new_with(denominator), FMT_STYLE_SUBSCRIPT, "");
    string_t *out = string_new_with(negative ? "-" : "");
    bool ok = top && bottom && out && string_append_string(out, top) == 0 &&
              string_append_cstr(out, "⁄") == 0 && string_append_string(out, bottom) == 0;
    string_free(top);
    string_free(bottom);
    if (!ok) {
        string_free(out);
        return NULL;
    }
    return out;
}
