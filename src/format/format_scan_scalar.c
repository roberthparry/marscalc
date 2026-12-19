/**
 * @file format_scan_scalar.c
 * @brief Native integer limits, direct commit dispatch and checked scalar scanning.
 *
 * Converts ASCII integers without locale state or unchecked strto* narrowing. Fundamental C types have
 * explicit immutable limits and typed commit functions. Conversion stages values; public destinations are
 * written only after the owning scanner verifies the complete input and all destination fields.
 */
#include <limits.h>
#include <string.h>

#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_scan_internal.h"

static void fmt_scan_commit_char(fmt_scan_slot_t *slot)
{
    char value = (char)slot->unsigned_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_schar(fmt_scan_slot_t *slot)
{
    signed char value = (signed char)slot->signed_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_unsigned_char(fmt_scan_slot_t *slot)
{
    unsigned char value = (unsigned char)slot->unsigned_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_short(fmt_scan_slot_t *slot)
{
    short value = (short)slot->signed_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_ushort(fmt_scan_slot_t *slot)
{
    unsigned short value = (unsigned short)slot->unsigned_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_int(fmt_scan_slot_t *slot)
{
    int value = (int)slot->signed_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_unsigned_int(fmt_scan_slot_t *slot)
{
    unsigned int value = (unsigned int)slot->unsigned_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_long(fmt_scan_slot_t *slot)
{
    long value = (long)slot->signed_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_unsigned_long(fmt_scan_slot_t *slot)
{
    unsigned long value = (unsigned long)slot->unsigned_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_long_long(fmt_scan_slot_t *slot)
{
    long long value = (long long)slot->signed_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_ullong(fmt_scan_slot_t *slot)
{
    unsigned long long value = (unsigned long long)slot->unsigned_value;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_bool(fmt_scan_slot_t *slot)
{
    bool value = slot->unsigned_value != 0;
    memcpy(slot->target.destination, &value, sizeof value);
}

static void fmt_scan_commit_buffer(fmt_scan_slot_t *slot)
{
    memcpy(slot->target.destination, string_c_str(slot->text), string_byte_length(slot->text) + 1);
}

static void fmt_scan_commit_string(fmt_scan_slot_t *slot)
{
    string_t *previous;
    memcpy(&previous, slot->target.destination, sizeof previous);
    string_free(previous);
    memcpy(slot->target.destination, &slot->text, sizeof slot->text);
    slot->text = NULL;
}

static void fmt_scan_commit_adapter(fmt_scan_slot_t *slot)
{
    slot->target.adapter->commit(slot->target.destination, slot->prepared);
}

static const fmt_scan_type_info_t fmt_scan_types[FMT_SCAN_TYPE_COUNT] = {
    [FMT_SCAN_INVALID           ] = {0, FMT_SCAN_BUFFER_VALUE, 0, 0, NULL},
    [FMT_SCAN_CHAR              ] = {sizeof(char), FMT_SCAN_CHARACTER_VALUE, 0, 127, fmt_scan_commit_char},
    [FMT_SCAN_SIGNED_CHAR       ] = {sizeof(signed char), FMT_SCAN_SIGNED_VALUE, SCHAR_MIN, SCHAR_MAX, fmt_scan_commit_schar},
    [FMT_SCAN_UNSIGNED_CHAR     ] = {sizeof(unsigned char), FMT_SCAN_UNSIGNED_VALUE, 0, UCHAR_MAX, fmt_scan_commit_unsigned_char},
    [FMT_SCAN_SHORT             ] = {sizeof(short), FMT_SCAN_SIGNED_VALUE, SHRT_MIN, SHRT_MAX, fmt_scan_commit_short},
    [FMT_SCAN_UNSIGNED_SHORT    ] = {sizeof(unsigned short), FMT_SCAN_UNSIGNED_VALUE, 0, USHRT_MAX, fmt_scan_commit_ushort},
    [FMT_SCAN_INT               ] = {sizeof(int), FMT_SCAN_SIGNED_VALUE, INT_MIN, INT_MAX, fmt_scan_commit_int},
    [FMT_SCAN_UNSIGNED_INT      ] = {sizeof(unsigned), FMT_SCAN_UNSIGNED_VALUE, 0, UINT_MAX, fmt_scan_commit_unsigned_int},
    [FMT_SCAN_LONG              ] = {sizeof(long), FMT_SCAN_SIGNED_VALUE, LONG_MIN, LONG_MAX, fmt_scan_commit_long},
    [FMT_SCAN_UNSIGNED_LONG     ] = {sizeof(unsigned long), FMT_SCAN_UNSIGNED_VALUE, 0, ULONG_MAX, fmt_scan_commit_unsigned_long},
    [FMT_SCAN_LONG_LONG         ] = {sizeof(long long), FMT_SCAN_SIGNED_VALUE, LLONG_MIN, LLONG_MAX, fmt_scan_commit_long_long},
    [FMT_SCAN_UNSIGNED_LONG_LONG] = {sizeof(unsigned long long), FMT_SCAN_UNSIGNED_VALUE, 0, ULLONG_MAX, fmt_scan_commit_ullong},
    [FMT_SCAN_BOOL              ] = {sizeof(bool), FMT_SCAN_BOOLEAN_VALUE, 0, 1, fmt_scan_commit_bool},
    [FMT_SCAN_TEXT              ] = {0, FMT_SCAN_BUFFER_VALUE, 0, 0, fmt_scan_commit_buffer},
    [FMT_SCAN_STRING            ] = {sizeof(string_t *), FMT_SCAN_STRING_VALUE, 0, 0, fmt_scan_commit_string},
    [FMT_SCAN_ADAPTER           ] = {0, FMT_SCAN_ADAPTER_VALUE, 0, 0, fmt_scan_commit_adapter}
};

/* Fundamental destination policies have fixed direct indices and never require a lookup scan. */
const fmt_scan_type_info_t *fmt_scan_type_info(fmt_scan_type_t type)
{
    return type > FMT_SCAN_INVALID && type < FMT_SCAN_TYPE_COUNT ? &fmt_scan_types[type] : NULL;
}

static unsigned fmt_scan_digit(unsigned char byte)
{
    if (byte >= '0' && byte <= '9')
        return byte - '0';
    unsigned folded = byte | 32u;
    return folded >= 'a' && folded <= 'f' ? folded - 'a' + 10u : UINT_MAX;
}

/* Parse a scalar into scratch state without touching any caller-owned destination. */
bool fmt_scan_scalar(fmt_scan_slot_t *slot, const fmt_part_t *part, const char **input, fmt_error_t *error)
{
    const fmt_scan_type_info_t *type = fmt_scan_type_info(slot->target.type);
    const char *cursor = *input, *style = part->options.presentation;
    if (type->category == FMT_SCAN_CHARACTER_VALUE) {
        if (!*cursor || (unsigned char)*cursor > 127)
            return fmt_error_set(error, FMT_ERROR_RANGE, part->offset, part->argument, "expected one ASCII character");
        slot->unsigned_value = (unsigned char)*cursor;
        *input = cursor + 1;
        return true;
    }
    if (type->category == FMT_SCAN_BOOLEAN_VALUE) {
        size_t length = !strncmp(cursor, "true", 4) ? 4 : !strncmp(cursor, "false", 5) ? 5 : 0;
        if (length) {
            slot->unsigned_value = length == 4;
            *input = cursor + length;
            return true;
        }
    }
    unsigned base = *style == 'x' || *style == 'X' ? 16 : *style == 'o' ? 8 : *style == 'b' ? 2 : 10;
    bool negative = *cursor == '-';
    if (negative && type->category != FMT_SCAN_SIGNED_VALUE)
        return fmt_error_set(error, FMT_ERROR_RANGE, part->offset, part->argument, "negative input needs a signed destination");
    if (negative || *cursor == '+')
        ++cursor;
    uintmax_t limit = negative ? (uintmax_t)(-(type->minimum + 1)) + 1 : type->maximum;
    if (cursor[0] == '0' && ((base == 16 && (cursor[1] == 'x' || cursor[1] == 'X')) ||
                           (base == 2 && (cursor[1] == 'b' || cursor[1] == 'B')) ||
                           (base == 8 && (cursor[1] == 'o' || cursor[1] == 'O'))))
        cursor += 2;
    const char *start = cursor;
    uintmax_t value = 0;
    unsigned digit;
    while ((digit = fmt_scan_digit((unsigned char)*cursor)) < base) {
        if (digit > limit || value > (limit - digit) / base)
            return fmt_error_set(error, FMT_ERROR_RANGE, part->offset, part->argument, "integer exceeds destination range");
        value = value * base + digit;
        ++cursor;
    }
    if (cursor == start)
        return fmt_error_set(error, FMT_ERROR_SYNTAX, part->offset, part->argument, "expected integer digits");
    if (type->category == FMT_SCAN_SIGNED_VALUE)
        slot->signed_value = negative && value ? -(intmax_t)(value - 1) - 1 : (intmax_t)value;
    else
        slot->unsigned_value = value;
    *input = cursor;
    return true;
}
