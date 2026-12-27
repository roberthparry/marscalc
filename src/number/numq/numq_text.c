/**
 * @file numq_text.c
 * @brief Exact Unicode fraction input for the independent rational backend.
 *
 * Fixed Unicode codepoint ranges index fraction and script-digit tables directly.
 * Glyphs and superscript/subscript components become exact canonical integers and
 * fractions through the existing constructors, without floating-point conversion,
 * a runtime Unicode dependency or any change to borrowed input text.
 */
#include <errno.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"

/* Reverse typography indexes use already validated canonical coefficients and never allocate. */
const char *numq_vulgar_glyph(uint64_t numerator, uint64_t denominator)
{
    static const char *const glyphs[11][8] = {
        [2] = {NULL, "½"},
        [3] = {NULL, "⅓", "⅔"},
        [4] = {NULL, "¼", NULL, "¾"},
        [5] = {NULL, "⅕", "⅖", "⅗", "⅘"},
        [6] = {NULL, "⅙", NULL, NULL, NULL, "⅚"},
        [7] = {NULL, "⅐"},
        [8] = {NULL, "⅛", NULL, "⅜", NULL, "⅝", NULL, "⅞"},
        [9] = {NULL, "⅑"},
        [10] = {NULL, "⅒"},
    };
    return numerator < 8 && denominator < 11 ? glyphs[denominator][numerator] : NULL;
}

/* Share Number's exact digit spelling without introducing a string-library dependency into parsing. */
const char *numq_script_glyph(unsigned digit, bool subscript)
{
    static const char glyphs[2][10][4] = {
        [0] = {"⁰", "¹", "²", "³", "⁴", "⁵", "⁶", "⁷", "⁸", "⁹"},
        [1] = {"₀", "₁", "₂", "₃", "₄", "₅", "₆", "₇", "₈", "₉"},
    };
    return digit < 10 ? glyphs[subscript][digit] : NULL;
}

static bool next_codepoint(const unsigned char **cursor, const unsigned char *end, unsigned *codepoint)
{
    const unsigned char *at = *cursor;
    if (at == end)
        return false;
    if (*at < 0x80) {
        *codepoint = *at++;
    } else if (*at >= 0xc2 && *at <= 0xdf && end - at >= 2 && (at[1] & 0xc0) == 0x80) {
        *codepoint = ((unsigned)(at[0] & 0x1f) << 6) | (at[1] & 0x3f);
        at += 2;
    } else if (*at >= 0xe0 && *at <= 0xef && end - at >= 3 &&
               (at[1] & 0xc0) == 0x80 && (at[2] & 0xc0) == 0x80 &&
               (at[0] != 0xe0 || at[1] >= 0xa0) && (at[0] != 0xed || at[1] < 0xa0)) {
        *codepoint = ((unsigned)(at[0] & 15) << 12) | ((unsigned)(at[1] & 0x3f) << 6) | (at[2] & 0x3f);
        at += 3;
    } else
        return false;
    *cursor = at;
    return true;
}

static unsigned script_digit(unsigned codepoint, bool subscript)
{
    if (subscript)
        return codepoint >= 0x2080 && codepoint <= 0x2089 ? codepoint - 0x2080 : 10;
    static const unsigned char ordinary[8] = {2, 3, 10, 10, 10, 10, 10, 1};
    static const unsigned char raised[10] = {0, 10, 10, 10, 4, 5, 6, 7, 8, 9};
    if (codepoint >= 0x00b2 && codepoint <= 0x00b9)
        return ordinary[codepoint - 0x00b2];
    return codepoint >= 0x2070 && codepoint <= 0x2079 ? raised[codepoint - 0x2070] : 10;
}

static bool glyph_parts(unsigned codepoint, unsigned *numerator, unsigned *denominator)
{
    static const unsigned char tops[15] = {1, 1, 1, 1, 2, 1, 2, 3, 4, 1, 5, 1, 3, 5, 7};
    static const unsigned char bottoms[15] = {7, 9, 10, 3, 3, 5, 5, 5, 5, 6, 6, 8, 8, 8, 8};
    if (codepoint >= 0x2150 && codepoint <= 0x215e) {
        *numerator = tops[codepoint - 0x2150];
        *denominator = bottoms[codepoint - 0x2150];
        return true;
    }
    if (codepoint >= 0x00bc && codepoint <= 0x00be) {
        *numerator = codepoint == 0x00be ? 3 : 1;
        *denominator = codepoint == 0x00bd ? 2 : 4;
        return true;
    }
    if (codepoint == 0x2189) {
        *numerator = 0;
        *denominator = 3;
        return true;
    }
    return false;
}

/* Decode only recognised exact fraction notation and reuse canonical arithmetic for its value. */
number_t numq_from_unicode(const char *text)
{
    if (!text) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t length = strlen(text);
    const unsigned char *cursor = (const unsigned char *)text, *end = cursor + length;
    unsigned codepoint, numerator, denominator;
    bool negative = false;
    if (!next_codepoint(&cursor, end, &codepoint))
        goto malformed;
    if (codepoint == '+' || codepoint == '-' || codepoint == 0x2212 || codepoint == 0x207a || codepoint == 0x207b) {
        negative = codepoint == '-' || codepoint == 0x2212 || codepoint == 0x207b;
        if (!next_codepoint(&cursor, end, &codepoint))
            goto malformed;
    }
    if (cursor == end && glyph_parts(codepoint, &numerator, &denominator))
        return num_create_from_frac(negative ? -(long)numerator : (long)numerator, denominator);
    if (length > SIZE_MAX - 2) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    char local[128], *ascii = length + 2 <= sizeof(local) ? local : malloc(length + 2);
    if (!ascii)
        return (number_t){0};
    size_t used = 0, digits = 0;
    if (negative)
        ascii[used++] = '-';
    bool bottom = false, ok = true;
    for (;;) {
        unsigned digit = script_digit(codepoint, bottom);
        if (digit < 10) {
            ascii[used++] = (char)('0' + digit);
            ++digits;
        } else if (!bottom && digits && (codepoint == '/' || codepoint == 0x2044)) {
            ascii[used++] = '/';
            bottom = true;
            digits = 0;
        } else {
            ok = false;
            break;
        }
        if (cursor == end)
            break;
        if (!next_codepoint(&cursor, end, &codepoint)) {
            ok = false;
            break;
        }
    }
    ascii[used] = '\0';
    number_t result = {0};
    if (ok && bottom && digits)
        result = num_create_from_string(ascii);
    else
        errno = EINVAL;
    if (ascii != local)
        free(ascii);
    return result;
malformed:
    errno = EINVAL;
    return (number_t){0};
}
