/**
 * @file calc_annotations.c
 * @brief Native bounds and identity validation for constant ranges retained in calculator entry drafts.
 *
 * Metadata uses bounded decimal code-point offsets and a known constant name per line. This shared decoder
 * keeps session loading independent of GTK and rejects malformed drafts before replacing a live controller.
 */
#include <string.h>

#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_annotations_internal.h"

static bool annotation_offset(const char **cursor, unsigned *value)
{
    const char *at = *cursor;
    unsigned result = 0;
    if (*at < '0' || *at > '9')
        return false;
    do {
        unsigned digit = (unsigned)(*at++ - '0');
        if (result > CALC_INPUT_LIMIT / 10 || (result == CALC_INPUT_LIMIT / 10 && digit > CALC_INPUT_LIMIT % 10))
            return false;
        result = result * 10 + digit;
    } while (*at >= '0' && *at <= '9');
    if (*at++ != ' ')
        return false;
    *cursor = at;
    *value = result;
    return true;
}

bool calc_annotation_next(const char **cursor, calc_annotation_t *annotation)
{
    if (!cursor || !*cursor || !annotation || !annotation_offset(cursor, &annotation->start) ||
        !annotation_offset(cursor, &annotation->end) || annotation->start >= annotation->end)
        return false;
    const char *end = strchr(*cursor, '\n');
    size_t length = end ? (size_t)(end - *cursor) : 0;
    if (!length || length >= sizeof annotation->name)
        return false;
    memcpy(annotation->name, *cursor, length);
    annotation->name[length] = 0;
    number_t value = NUM_NAN;
    bool known = num_constant_value(annotation->name, &value) || !strcmp(annotation->name, "catalan") ||
                 !strcmp(annotation->name, "apery");
    num_destroy(&value);
    *cursor = end + 1;
    return known;
}

bool calc_annotations_valid(const string_t *text, const string_t *annotations)
{
    if (!annotations || !string_byte_length(annotations))
        return true;
    if (!text || string_byte_length(annotations) > CALC_INPUT_LIMIT || !string_is_valid_utf8(text) ||
        memchr(string_c_str(annotations), 0, string_byte_length(annotations)))
        return false;
    size_t characters = 0;
    const unsigned char *bytes = (const unsigned char *)string_c_str(text);
    for (size_t i = 0; i < string_byte_length(text); ++i)
        characters += (bytes[i] & 0xc0) != 0x80;
    unsigned previous = 0, count = 0;
    const char *at = string_c_str(annotations);
    while (*at) {
        calc_annotation_t annotation;
        if (++count > 8192 || !calc_annotation_next(&at, &annotation) ||
            annotation.start < previous || annotation.end > characters)
            return false;
        previous = annotation.end;
    }
    return true;
}
