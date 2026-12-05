/**
 * @file format_numeric_style.c
 * @brief Compile friendly percentage and jurisdiction currency presentations into exact decimal masks.
 *
 * Monetary policy belongs to jurisdiction; this compiler copies its literal affixes and retains static punctuation.
 * Renderers consume ordinary immutable numeric tokens, preserving arbitrary precision and requiring no SQL,
 * locale parsing, floating-point conversion or jurisdiction lookup on repeated renders.
 * The numerical distribution compiles this unit with MARS_FORMAT_NUMERIC_ONLY: percentage formatting remains
 * identical, while currency requests fail explicitly without linking jurisdiction or database facilities.
 */
#include <stdio.h>
#include <string.h>

#ifndef MARS_FORMAT_NUMERIC_ONLY
#include "jurisdiction-t.h"
#endif
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

#ifndef MARS_FORMAT_NUMERIC_ONLY
static bool style_literal(string_t *out, const char *text, size_t length, const char *symbol)
{
    /* Quote every literal byte for the MARS lexer, while removing CLDR apostrophe quoting. */
    bool ok = true;
    for (size_t i = 0; ok && i < length; ++i) {
        if (text[i] == '\'') {
            if (i + 1u < length && text[i + 1u] == '\'')
                ++i;
            else
                continue;
        }
        if (symbol && (unsigned char)text[i] == 0xc2u && i + 1u < length &&
            (unsigned char)text[i + 1u] == 0xa4u) {
            ok = style_literal(out, symbol, strlen(symbol), NULL);
            ++i;
        } else {
            size_t end = i + 1u;
            while (end < length && ((unsigned char)text[end] & 0xc0u) == 0x80u)
                ++end;
            ok = string_append_char(out, '\\') == 0 && string_append_bytes(out, text + i, end - i) == 0;
            i = end - 1u;
        }
    }
    return ok;
}
#endif

static bool style_places(string_t *out, unsigned places)
{
    if (!places)
        return true;
    char run[32];
    int length = snprintf(run, sizeof(run), ".0(%u)", places);
    return length > 0 && (size_t)length < sizeof(run) && string_append_bytes(out, run, (size_t)length) == 0;
}

#ifndef MARS_FORMAT_NUMERIC_ONLY
static bool style_section(string_t *out, const char *pattern, size_t length, const jurisdict_currency_t *currency,
                          unsigned places, char sign, unsigned *primary, unsigned *secondary)
{
    size_t first = 0, last;
    while (first < length && pattern[first] != '#' && pattern[first] != '0')
        ++first;
    last = first;
    while (last < length && strchr("#0.,", pattern[last]))
        ++last;
    if (first == last)
        return false;
    size_t decimal = first;
    while (decimal < last && pattern[decimal] != '.')
        ++decimal;
    unsigned digits = 0, groups[2] = {0, 0}, count = 0;
    for (size_t at = decimal; at > first;) {
        char byte = pattern[--at];
        if (byte == ',') {
            if (count < 2u)
                groups[count++] = digits;
            digits = 0;
        } else
            ++digits;
    }
    *primary = count ? groups[0] : 0u;
    *secondary = count > 1u ? groups[1] : groups[0];
    bool ok = (sign == '-' || string_append_char(out, sign) == 0) &&
              style_literal(out, pattern, first, currency->symbol) &&
              string_append_cstr(out, count ? "#,##0" : "0") == 0 && style_places(out, places) &&
              style_literal(out, pattern + last, length - last, currency->symbol);
    return ok;
}

static fmt_mask_t *style_currency(const jurisdict_currency_t *currency, const fmt_options_t *options, fmt_error_t *error)
{
    const char *pattern = currency->pattern, *negative = strchr(pattern, ';');
    size_t positive_length = negative ? (size_t)(negative - pattern) : strlen(pattern);
    unsigned places = options->precision < 0 ? currency->digits : (unsigned)options->precision;
    unsigned primary = 0, secondary = 0;
    string_t *code = string_new();
    bool ok = code && style_section(code, pattern, positive_length, currency, places, options->sign,
                                    &primary, &secondary) && string_append_char(code, ';') == 0;
    if (ok && !negative)
        ok = style_literal(code, currency->minus, strlen(currency->minus), NULL);
    if (ok)
        ok = style_section(code, negative ? negative + 1u : pattern,
                           negative ? strlen(negative + 1u) : positive_length, currency, places, '-',
                           &primary, &secondary);
    fmt_mask_t *plan = ok ? fmt_mask_compile(string_c_str(code), error) : NULL;
    string_free(code);
    if (plan) {
        plan->local_decimal = currency->decimal;
        plan->local_group = currency->group;
        plan->primary_group = primary;
        plan->secondary_group = secondary;
    }
    return plan;
}
#endif

bool fmt_numeric_style(fmt_part_t *part, const fmt_layout_t *layout, fmt_error_t *error)
{
    fmt_options_t *options = &part->options;
    const char *style = options->presentation;
    bool percent = !strcmp(style, "percent");
    bool currency = !strcmp(style, "currency") || !strncmp(style, "currency_", 9u);
    if (!percent && !currency)
        return true;
    bool numeric = (layout->kind >= FMT_KIND_SIGNED && layout->kind <= FMT_KIND_LONG_DOUBLE) ||
                   (layout->kind == FMT_KIND_ADAPTER && layout->adapter->numeric);
    if (!numeric)
        return fmt_error_set(error, FMT_ERROR_TYPE, part->offset, part->argument,
                             "percent and currency presentations require a numeric argument");
    if (options->alternate || options->zero || options->alignment == '=')
        return fmt_error_set(error, FMT_ERROR_TYPE, part->offset, part->argument,
                             "percent and currency support space alignment, precision and sign; not numeric zero fill");
    fmt_mask_t *plan = NULL;
    if (percent) {
        unsigned places = options->precision < 0 ? 2u : (unsigned)options->precision;
        string_t *code = string_new();
        bool ok = code && (options->sign == '-' || string_append_char(code, options->sign) == 0) &&
                  string_append_char(code, '0') == 0 && style_places(code, places) &&
                  string_append_cstr(code, "%;-0") == 0 && style_places(code, places) &&
                  string_append_char(code, '%') == 0;
        plan = ok ? fmt_mask_compile(string_c_str(code), error) : NULL;
        string_free(code);
    } else {
#ifdef MARS_FORMAT_NUMERIC_ONLY
        return fmt_error_set(error, FMT_ERROR_TYPE, part->offset, part->argument,
                             "jurisdiction currency formatting requires the full MARS library");
#else
        char jurisdiction[32] = {0};
        const char *requested = NULL;
        if (style[8] == '_') {
            if (!style[9] || strlen(style + 9u) >= sizeof(jurisdiction))
                return fmt_error_set(error, FMT_ERROR_TYPE, part->offset, part->argument, "invalid currency jurisdiction");
            strcpy(jurisdiction, style + 9u);
            for (char *at = jurisdiction; *at; ++at)
                if (*at == '_')
                    *at = '-';
            requested = jurisdiction;
        }
        jurisdiction_t *engine = requested ? NULL : jurisdict_open(NULL);
        jurisdict_currency_t info;
        bool found = jurisdict_currency_info(engine, requested, &info);
        jurisdict_close(engine);
        if (!found)
            return fmt_error_set(error, FMT_ERROR_TYPE, part->offset, part->argument,
                                 "currency presentation requires an available jurisdiction monetary profile");
        plan = style_currency(&info, options, error);
#endif
    }
    if (!plan) {
        if (fmt_last_error()->code == FMT_OK)
            fmt_error_set(error, FMT_ERROR_MEMORY, part->offset, part->argument, "cannot compile numeric presentation");
        return false;
    }
    plan->numeric_style = true;
    options->mask = plan;
    return true;
}
