/**
 * @file format_numeric_style.c
 * @brief Compile percentage masks and dispatch optional jurisdiction currency presentations.
 *
 * This numerical-runtime unit has no jurisdiction or database dependency. Full MARS installs its currency
 * compiler when loaded; static full-MARS builds retain a strong initial provider reference so the archive
 * linker extracts that compiler. Rendering uses immutable masks and never consults the provider again.
 */
#include <stdatomic.h>
#include <stdio.h>
#include <string.h>

#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

#ifdef MARS_FORMAT_NUMERIC_ONLY
static _Atomic(fmt_currency_compiler_fn) currency_compiler;
#else
static _Atomic(fmt_currency_compiler_fn) currency_compiler = fmt_currency_compile;
#endif

void fmt_currency_compiler_install(fmt_currency_compiler_fn compiler)
{
    atomic_store_explicit(&currency_compiler, compiler, memory_order_release);
}

void fmt_currency_compiler_remove(fmt_currency_compiler_fn compiler)
{
    atomic_compare_exchange_strong_explicit(&currency_compiler, &compiler, NULL,
                                            memory_order_acq_rel, memory_order_acquire);
}

bool fmt_numeric_style_places(string_t *output, unsigned places)
{
    if (!places)
        return true;
    char run[32];
    int length = snprintf(run, sizeof(run), ".0(%u)", places);
    return length > 0 && (size_t)length < sizeof(run) && string_append_bytes(output, run, (size_t)length) == 0;
}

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
                  string_append_char(code, '0') == 0 && fmt_numeric_style_places(code, places) &&
                  string_append_cstr(code, "%;-0") == 0 && fmt_numeric_style_places(code, places) &&
                  string_append_char(code, '%') == 0;
        plan = ok ? fmt_mask_compile(string_c_str(code), error) : NULL;
        string_free(code);
    } else {
        fmt_currency_compiler_fn compile = atomic_load_explicit(&currency_compiler, memory_order_acquire);
        if (!compile)
            return fmt_error_set(error, FMT_ERROR_TYPE, part->offset, part->argument,
                                 "jurisdiction currency formatting requires the full MARS library");
        plan = compile(style, options, part->offset, part->argument, error);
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
