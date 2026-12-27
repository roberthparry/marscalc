/**
 * @file number_string.c
 * @brief Optional exact native-string input and mathematical fraction output for number.
 *
 * Literal parsing shares the integer and rational constructors; embedded NUL bytes are rejected before parsing.
 * Output uses direct native fraction and script-digit tables with the established Unicode spelling.
 * Linking standalone numerical arithmetic alone
 * does not pull this bridge or its MARS string and formatting dependencies into a programme.
 */
#include <errno.h>
#include <stdlib.h>
#include <string.h>

#include "string-t.h"
#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_PRESENTATION_INTERNAL_ACCESS
#include "number_presentation.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

static const char *literal_bytes(const string_t *text)
{
    const char *bytes = text ? string_c_str(text) : NULL;
    if (!bytes || memchr(bytes, '\0', string_byte_length(text))) {
        errno = EINVAL;
        return NULL;
    }
    return bytes;
}

/* Share constant lookup while rejecting string contents that are not one complete C name. */
bool num_constant_value_text(const string_t *name, number_t *out)
{
    return num_constant_value(literal_bytes(name), out);
}

/* Borrow the string's existing bytes and share exact literal parsing. */
number_t num_create_from_text(const string_t *text)
{
    return num_create_from_string(literal_bytes(text));
}

/* Preserve transactional replacement when the caller already owns a string. */
int num_set_from_text(number_t *number, const string_t *text)
{
    return num_set_from_string(number, literal_bytes(text));
}

static char *coefficient_text(const uint64_t *words, size_t count, char buffer[42])
{
    return count <= 2 ? numz_decimal_buffer(words, count, false, buffer) >= 0 ? buffer : NULL :
                        numz_decimal_text(words, count, false);
}

static string_t *script_fraction(const char *top, const char *bottom, bool negative)
{
    size_t n = strlen(top), d = strlen(bottom);
    if (d > SIZE_MAX - 5 || n > (SIZE_MAX - 5) / 3 || d > (SIZE_MAX - 5) / 3 - n) {
        errno = EOVERFLOW; return NULL;
    }
    size_t capacity = 3 * (n + d) + 5;
    char local[256], *bytes = capacity <= sizeof(local) ? local : malloc(capacity);
    if (!bytes) return NULL;
    char *at = bytes;
    if (negative) *at++ = '-';
    const char *parts[2] = {top, bottom};
    for (unsigned part = 0; part < 2; ++part) {
        if (part) { memcpy(at, "⁄", 3); at += 3; }
        for (const char *digit = parts[part]; *digit; ++digit) {
            const char *glyph = numq_script_glyph((unsigned)(*digit - '0'), part != 0);
            size_t length = glyph[2] ? 3 : 2;
            memcpy(at, glyph, length); at += length;
        }
    }
    *at = '\0';
    string_t *result = string_new_with(bytes);
    if (bytes != local) free(bytes);
    return result;
}

/* Preserve native typography while avoiding intermediate heap buffers for primitive-sized coefficients. */
string_t *num_to_string(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) { errno = EINVAL; return NULL; }
    /* Mathematical text has one zero spelling; C text, explicit formats and DMS retain signed zero. */
    if (num_is_zero(number)) return string_new_with("0");
    if (backend->kind == NUMBER_FLOAT) {
        if (num_is_nan(number)) return string_new_with("NAN");
        size_t bits = num_get_prec_bits(number);
        if (!numf_is_named(num_payload(&number))) {
            if (bits == 106) return qf_sprintf_text("%q", num_to_qfloat(number));
            if (bits == 53) return string_sprintf("%.17g", num_to_double(number));
        }
        return num_format_presentation(number, -1, false);
    }
    if (backend->kind == NUMBER_COMPLEX)
        return num_format_presentation(number, -1, false);
    if (backend->kind == NUMBER_RATIONAL) {
        numq_view_t view;
        if (!numq_borrow(num_payload(&number), &view)) return NULL;
        const char *glyph = view.numerator_count == 1 && view.denominator_count == 1 ?
                            numq_vulgar_glyph(view.numerator[0], view.denominator[0]) : NULL;
        if (glyph) {
            char bytes[5], *at = bytes;
            if (view.negative) *at++ = '-';
            strcpy(at, glyph);
            return string_new_with(bytes);
        }
        char top_buffer[42], bottom_buffer[42];
        char *top = coefficient_text(view.numerator, view.numerator_count, top_buffer);
        char *bottom = coefficient_text(view.denominator, view.denominator_count, bottom_buffer);
        string_t *result = top && bottom ? script_fraction(top, bottom, view.negative) : NULL;
        if (top != top_buffer) free(top);
        if (bottom != bottom_buffer) free(bottom);
        return result;
    }
    if (backend->exact && backend->kind != NUMBER_COMPLEX) {
        number_integer_view_t view;
        if (!num_integer_borrow(&number, &view)) return NULL;
        if (view.count <= 2) {
            char buffer[42];
            return numz_decimal_buffer(view.words, view.count, view.negative, buffer) < 0 ? NULL :
                   string_new_with(buffer);
        }
    }
    char *text = num_to_c_string(number);
    string_t *result = text ? string_new_with(text) : NULL;
    free(text);
    return result;
}
