/**
 * @file format_mask_counts.c
 * @brief Resolve compact placeholder runs from literals, compiled binding indices and the global digit budget.
 *
 * Immutable plans retain one token per authored run. Render-time checks read only referenced integral bindings;
 * no names are reparsed or searched and no expanded placeholder arrays are allocated.
 */
#include <string.h>

#include "format-t.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_precision.h"

bool fmt_mask_repeat(const fmt_options_t *options, const fmt_mask_token_t *token, int point,
                     size_t preceding, size_t *count, fmt_error_t *error)
{
    size_t value = token->repeat;
    if (token->repeat_kind == FX_REPEAT_GLOBAL) {
        size_t precision = options->mask_context ? options->mask_context->precision : fmt_precision_digits();
        if (precision > 10000u)
            return fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, SIZE_MAX,
                                 "global mask precision exceeds 10000 significant digits");
        int64_t remaining = (int64_t)precision - point - (int64_t)preceding;
        value = remaining > 0 ? (size_t)remaining : 0u;
    } else if (token->repeat_kind == FX_REPEAT_BINDING) {
        const fmt_mask_context_t *context = options->mask_context;
        if (!context || value >= context->count)
            return fmt_error_set(error, FMT_ERROR_MISSING, SIZE_MAX, value, "mask count binding is unavailable");
        fmt_arg_impl_t argument = fmt_arg_unpack(&context->arguments[value]);
        const char *name = options->mask->code + token->repeat_name;
        if ((unsigned)argument.kind != token->repeat_type || !argument.name ||
            strlen(argument.name) != token->repeat_name_length ||
            memcmp(argument.name, name, token->repeat_name_length))
            return fmt_error_set(error, FMT_ERROR_TYPE, SIZE_MAX, value, "compiled mask count binding changed");
        bool negative = argument.kind == FMT_KIND_SIGNED && argument.value.signed_value < 0;
        uintmax_t number = argument.kind == FMT_KIND_SIGNED ? (uintmax_t)argument.value.signed_value :
                                                            argument.value.unsigned_value;
        if (negative || number > 10000u)
            return fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, value, "mask count must be from zero through 10000");
        value = (size_t)number;
    }
    if (value > 10000u)
        return fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, SIZE_MAX, "mask repetition exceeds 10000 places");
    *count = value;
    return true;
}

bool fmt_mask_counts(const fmt_options_t *options, const fmt_mask_section_t *section, int point,
                     fmt_mask_section_t *resolved, fmt_error_t *error)
{
    *resolved = *section;
    if (!section->counted)
        return true;
    resolved->whole = resolved->fractional = resolved->minimum_fraction = resolved->exponent_digits = 0u;
    const fmt_mask_t *plan = options->mask;
    size_t global_limit = 0u;
    for (size_t i = section->first; i < section->first + section->count; ++i) {
        const fmt_mask_token_t *token = &plan->tokens[i];
        bool exponent = section->exponent != SIZE_MAX && i > section->exponent &&
                        i < plan->tokens[section->exponent].next;
        if (token->kind != FX_INTEGER_DIGIT && token->kind != FX_FRACTION_DIGIT && !exponent)
            continue;
        size_t count;
        if (!fmt_mask_repeat(options, token, point, resolved->fractional, &count, error))
            return false;
        if (token->repeat_kind == FX_REPEAT_GLOBAL &&
            !fmt_mask_repeat(options, token, point, 0u, &global_limit, error))
            return false;
        unsigned *total = exponent ? &resolved->exponent_digits : token->kind == FX_INTEGER_DIGIT ?
                          &resolved->whole : &resolved->fractional;
        if (exponent && !(token->flags & FX_REQUIRED))
            continue;
        if (count > 10000u - *total)
            return fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, SIZE_MAX, "mask run total exceeds 10000 places");
        *total += (unsigned)count;
        if (token->kind == FX_FRACTION_DIGIT && count && (token->flags & FX_REQUIRED))
            resolved->minimum_fraction = resolved->fractional;
    }
    if (section->global_fraction)
        resolved->fractional = global_limit > resolved->minimum_fraction ?
                               (unsigned)global_limit : resolved->minimum_fraction;
    return true;
}

bool fmt_mask_check_counts(const fmt_options_t *options, fmt_error_t *error)
{
    for (unsigned i = 0u; i < options->mask->sections; ++i) {
        fmt_mask_section_t resolved;
        if (!fmt_mask_counts(options, &options->mask->section[i], 0, &resolved, error))
            return false;
    }
    return true;
}
