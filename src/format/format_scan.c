/**
 * @file format_scan.c
 * @brief Atomic typed scanning through the format module's compiled brace-field plan.
 *
 * Reuses the output compiler's UTF-8 literal handling and indexed binding resolution. Native scalar limits
 * and character-array capacities are validated before reading; all conversions are staged until the entire
 * input matches. No destination changes or ownership transfers occur on failure. Runtime destination regions
 * are sorted to reject overlap, while names use the existing compiled direct argument indices.
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <stdlib.h>
#include <string.h>

#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_scan_internal.h"

typedef struct {
    uintptr_t start, end;
} fmt_scan_region_t;

_Static_assert(sizeof(fmt_scan_impl_t) <= sizeof(((fmt_scan_arg_t *)0)->storage), "scan descriptor storage is too small");

/* Capture a borrowing destination without allocating or writing caller-owned storage. */
fmt_scan_arg_t fmt_scan_target(const char *name, void *destination, fmt_scan_type_t type, size_t size)
{
    fmt_scan_arg_t argument = {0};
    fmt_scan_impl_t value = {.name = name, .destination = destination, .size = size, .type = type};
    memcpy(argument.storage, &value, sizeof value);
    return argument;
}

/* Capture type-owned input conversion without coupling the scanner to that module's storage. */
fmt_scan_arg_t fmt_scan_adapted_target(const char *name, void *destination, const fmt_scan_adapter_t *adapter)
{
    fmt_scan_arg_t argument = {0};
    fmt_scan_impl_t value = {.name = name, .destination = destination, .type = FMT_SCAN_ADAPTER,
                             .size = adapter ? adapter->size : 0, .adapter = adapter};
    memcpy(argument.storage, &value, sizeof(value));
    return argument;
}

static string_t *fmt_scan_layout_render(const void *data, const fmt_options_t *options, fmt_error_t *error)
{
    (void)data;
    (void)options;
    (void)error;
    return NULL;
}

static int fmt_scan_compare_regions(const void *left, const void *right)
{
    const fmt_scan_region_t *a = left, *b = right;
    return (a->start > b->start) - (a->start < b->start);
}

static fmt_arg_t fmt_scan_layout(const fmt_scan_impl_t *target, const fmt_scan_type_info_t *type)
{
    fmt_arg_t value = fmt_arg_signed(0);
    if (type->category == FMT_SCAN_ADAPTER_VALUE) {
        static const fmt_adapter_t adapter = {.render = fmt_scan_layout_render, .numeric = true};
        value = fmt_arg_adapter(&adapter, NULL, 0);
    } else if (type->category == FMT_SCAN_UNSIGNED_VALUE)
        value = fmt_arg_unsigned(0);
    else if (type->category == FMT_SCAN_BOOLEAN_VALUE)
        value = fmt_arg_bool(false);
    else if (type->category == FMT_SCAN_BUFFER_VALUE || type->category == FMT_SCAN_STRING_VALUE)
        value = fmt_arg_cstring("");
    return fmt_named(target->name, value);
}

static bool fmt_scan_options(const fmt_scan_slot_t *slot, const fmt_part_t *part, fmt_error_t *error)
{
    const fmt_options_t *options = &part->options;
    const fmt_scan_type_info_t *type = fmt_scan_type_info(slot->target.type);
    static const char *const presentations[] = {"dboxX", "dboxX", "c", "sd", "s", "s"};
    const char *style = options->presentation;
    bool invalid_style = type->category != FMT_SCAN_ADAPTER_VALUE && *style &&
                         (style[1] || !strchr(presentations[type->category], *style));
    if (options->alignment || options->fill != ' ' || options->sign != '-' || options->alternate ||
        options->zero || options->width || options->precision != -1 || options->mask || options->colours ||
        options->prepared || invalid_style)
        return fmt_error_set(error, FMT_ERROR_TYPE, part->offset, part->argument, "unsupported scanning field options");
    return true;
}

static bool fmt_scan_text(fmt_scan_slot_t *slot, const fmt_t *format, size_t index, const char **input,
                           const char *end, fmt_error_t *error)
{
    const fmt_part_t *part = &format->parts[index];
    const char *stop = end;
    if (index + 1 < format->count) {
        const fmt_part_t *literal = &format->parts[index + 1];
        stop = memmem(*input, (size_t)(end - *input), string_c_str(format->text) + literal->offset, literal->length);
        if (!stop)
            return fmt_error_set(error, FMT_ERROR_SYNTAX, part->offset, part->argument, "text separator was not found");
    }
    size_t length = (size_t)(stop - *input);
    if (slot->target.type == FMT_SCAN_TEXT && length >= slot->target.size)
        return fmt_error_set(error, FMT_ERROR_RANGE, part->offset, part->argument, "text exceeds destination capacity");
    slot->text = string_new();
    if (!slot->text || string_append_bytes(slot->text, *input, length) != 0)
        return fmt_error_set(error, FMT_ERROR_MEMORY, part->offset, part->argument, "cannot stage scanned text");
    if (!string_is_valid_utf8(slot->text))
        return fmt_error_set(error, FMT_ERROR_ARGUMENT, part->offset, part->argument, "scanned text is not valid UTF-8");
    *input = stop;
    return true;
}

static bool fmt_scan_bytes(const char *input, size_t length, const char *pattern, const fmt_scan_arg_t *arguments,
                            size_t count, fmt_error_t *error)
{
    fmt_error_clear(error);
    if (!input || !pattern || (count && !arguments))
        return fmt_error_set(error, FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "scanning requires input, pattern and targets");
    if (count > SIZE_MAX / sizeof(fmt_scan_slot_t) || count > SIZE_MAX / sizeof(fmt_arg_t) ||
        count > SIZE_MAX / sizeof(fmt_scan_region_t))
        return fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, SIZE_MAX, "too many scanning destinations");
    fmt_scan_slot_t *slots = calloc(count ? count : 1, sizeof *slots);
    fmt_arg_t *layout = calloc(count ? count : 1, sizeof *layout);
    fmt_scan_region_t *regions = calloc(count ? count : 1, sizeof *regions);
    fmt_t *format = NULL;
    bool ok = false;
    fmt_error_t diagnostic = {0};
    if (!slots || !layout || !regions) {
        fmt_error_set(error, FMT_ERROR_MEMORY, SIZE_MAX, SIZE_MAX, "cannot stage scanning destinations");
        goto done;
    }
    for (size_t i = 0; i < count; ++i) {
        memcpy(&slots[i].target, arguments[i].storage, sizeof slots[i].target);
        const fmt_scan_impl_t *target = &slots[i].target;
        const fmt_scan_type_info_t *type = fmt_scan_type_info(target->type);
        const fmt_scan_adapter_t *adapter = target->adapter;
        if (!type || !target->destination || !target->size || (type->size && type->size != target->size) ||
            (target->type == FMT_SCAN_ADAPTER && (!adapter || adapter->size != target->size ||
             !adapter->parse || !adapter->commit || !adapter->release))) {
            fmt_error_set(error, FMT_ERROR_TYPE, SIZE_MAX, i, "invalid scanning destination type or capacity");
            goto done;
        }
        uintptr_t address = (uintptr_t)target->destination;
        if (target->size > UINTPTR_MAX - address) {
            fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, i, "destination address range overflows");
            goto done;
        }
        regions[i] = (fmt_scan_region_t){address, address + target->size};
        layout[i] = fmt_scan_layout(target, type);
    }
    qsort(regions, count, sizeof *regions, fmt_scan_compare_regions);
    for (size_t i = 1; i < count; ++i) {
        if (regions[i].start < regions[i - 1].end) {
            fmt_error_set(error, FMT_ERROR_AMBIGUOUS, SIZE_MAX, SIZE_MAX, "scanning destinations overlap");
            goto done;
        }
    }
    format = fmt_compile(pattern, layout, count, error);
    if (!format)
        goto done;
    const char *cursor = input, *end = input + length, *literals = string_c_str(format->text);
    for (size_t i = 0; i < format->count; ++i) {
        const fmt_part_t *part = &format->parts[i];
        if (part->argument == SIZE_MAX) {
            if (part->length > (size_t)(end - cursor) || memcmp(cursor, literals + part->offset, part->length)) {
                fmt_error_set(error, FMT_ERROR_SYNTAX, part->offset, SIZE_MAX, "input does not match a literal separator");
                goto done;
            }
            cursor += part->length;
            continue;
        }
        fmt_scan_slot_t *slot = &slots[part->argument];
        if (slot->assigned) {
            fmt_error_set(error, FMT_ERROR_AMBIGUOUS, part->offset, part->argument, "destination occurs more than once");
            goto done;
        }
        if (!fmt_scan_options(slot, part, error))
            goto done;
        const fmt_scan_type_info_t *type = fmt_scan_type_info(slot->target.type);
        bool text = type->category == FMT_SCAN_BUFFER_VALUE || type->category == FMT_SCAN_STRING_VALUE ||
                    type->category == FMT_SCAN_ADAPTER_VALUE;
        if (type->category != FMT_SCAN_CHARACTER_VALUE && i + 1 < format->count &&
            format->parts[i + 1].argument != SIZE_MAX) {
            fmt_error_set(error, FMT_ERROR_SYNTAX, part->offset, part->argument, "variable-length fields need a separator");
            goto done;
        }
        if (!(text ? fmt_scan_text(slot, format, i, &cursor, end, error) : fmt_scan_scalar(slot, part, &cursor, error)))
            goto done;
        if (type->category == FMT_SCAN_ADAPTER_VALUE) {
            fmt_error_t conversion = {0};
            bool parsed = slot->target.adapter->parse(slot->text, &part->options, &slot->prepared, &conversion);
            if (!parsed || !slot->prepared) {
                fmt_error_set(error, conversion.code ? conversion.code : FMT_ERROR_ARGUMENT, part->offset,
                              part->argument, conversion.message ? conversion.message : "module input conversion failed");
                goto done;
            }
        }
        slot->assigned = true;
    }
    if (cursor != end) {
        fmt_error_set(error, FMT_ERROR_SYNTAX, string_byte_length(format->text), SIZE_MAX, "unmatched trailing input");
        goto done;
    }
    for (size_t i = 0; i < count; ++i) {
        if (!slots[i].assigned) {
            fmt_error_set(error, FMT_ERROR_MISSING, SIZE_MAX, i, "destination is not referenced by the scan template");
            goto done;
        }
    }
    for (size_t i = 0; i < count; ++i)
        fmt_scan_type_info(slots[i].target.type)->commit(&slots[i]);
    ok = true;
done:
    diagnostic = ok ? (fmt_error_t){0} : error ? *error : *fmt_last_error();
    if (slots)
        for (size_t i = 0; i < count; ++i) {
            if (slots[i].prepared)
                slots[i].target.adapter->release(slots[i].prepared);
            string_free(slots[i].text);
        }
    fmt_free(format);
    free(regions);
    free(layout);
    free(slots);
    if (ok)
        fmt_error_clear(error);
    else
        fmt_error_set(error, diagnostic.code, diagnostic.offset, diagnostic.argument, diagnostic.message);
    return ok;
}

/* Match native text by its stored byte length and commit only after the complete input has been checked. */
bool fmt_scan_args(const string_t *input, const char *pattern, const fmt_scan_arg_t *arguments, size_t count,
                    fmt_error_t *error)
{
    const char *bytes = input ? string_c_str(input) : NULL;
    size_t length = input ? string_byte_length(input) : 0;
    if (bytes && memchr(bytes, '\0', length)) {
        fmt_error_clear(error);
        return fmt_error_set(error, FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "scanning input contains an embedded NUL");
    }
    return fmt_scan_bytes(bytes, length, pattern, arguments, count, error);
}

/* C literals share the native scanner after a single byte-length measurement. */
bool fmt_scan_cstr_args(const char *input, const char *pattern, const fmt_scan_arg_t *arguments, size_t count,
                         fmt_error_t *error)
{
    return fmt_scan_bytes(input, input ? strlen(input) : 0, pattern, arguments, count, error);
}
