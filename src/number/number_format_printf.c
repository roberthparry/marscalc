/**
 * @file number_format_printf.c
 * @brief Native printf-style Number output and shared human numerical presentation.
 *
 * Borrowed exact values retain their fraction spelling. Floating points use exact native decimal
 * rounding; named identities refine decimal endpoints. The existing string parser owns ordinary
 * conversions and this module consumes Number values by value for percent-n and percent-N.
 * This optional string-only object remains separate from typed cell-mask adapters.
 */
#include <errno.h>
#include <limits.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "string-t.h"
#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "number_format_internal.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_PRESENTATION_INTERNAL_ACCESS
#include "number_presentation.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

/* Fixed-point endpoints settle named decimal rounding without truncating an entered ordinary point. */
static char *floating_text(const numf_t *source, int precision, bool scientific)
{
    if (!numf_is_named(source)) return num_float_format_text(source, precision, scientific);
    size_t digits = (size_t)precision;
    if (digits > (SIZE_MAX - 2000u) / 3322u) { errno = EOVERFLOW; return NULL; }
    size_t working = ((digits + 1) * 3322u + 999u) / 1000u + 16;
    uint64_t word = 2;
    while (working < SIZE_MAX / 2 && num_precision_valid(working + 1)) {
        /* Cached constants already carry64 guard bits. Capture an ordinary centre before the
         * perturbations, so interval arithmetic cannot regenerate its named identity at p+1.
         * Two canonical centre units cover both cache and centre rounding, including a cache
         * generation exactly at the requested work budget. */
        const numf_t *cached = numf_named_guarded_borrow(source, working);
        numf_t *snapshot = NULL, *unit = NULL, *lower = NULL, *upper = NULL;
        numf_view_t view;
        if (cached && numf_borrow(cached, &view))
            snapshot = numf_from_words(view.words, view.count, view.scale, view.negative, working);
        if (snapshot && numf_borrow(snapshot, &view)) unit = numf_from_words(&word, 1, view.scale, false, working + 1);
        if (unit) {
            lower = numf_binary(snapshot, unit, NUMF_SUBTRACT, working + 1);
            upper = numf_binary(snapshot, unit, NUMF_ADD, working + 1);
        }
        char *a = lower ? num_float_format_text(lower, precision, scientific) : NULL;
        char *b = upper ? num_float_format_text(upper, precision, scientific) : NULL;
        numf_free(snapshot); numf_free(unit); numf_free(lower); numf_free(upper);
        if (!a || !b) { free(a); free(b); return NULL; }
        bool same = !strcmp(a, b);
        free(b);
        if (same) return a;
        free(a);
        working *= 2;
    }
    errno = EOVERFLOW;
    return NULL;
}

/* Recursive component calls share the same dense representation dispatch as public output. */
static string_t *presentation_part(number_t value, int precision, bool scientific, size_t surrounding_bits);

static string_t *floating_presentation(number_t value, int precision, bool scientific, size_t surrounding_bits)
{
    (void)surrounding_bits;
    if (precision < 0) {
        size_t digits = num_get_prec_digits(value);
        if (digits > INT_MAX - 2) { errno = EOVERFLOW; return NULL; }
        precision = (int)digits;
    }
    char *bytes = floating_text(num_payload(&value), precision, scientific);
    string_t *result = bytes ? string_new_with(bytes) : NULL;
    free(bytes);
    return result;
}

static string_t *exact_presentation(number_t value, int precision, bool scientific, size_t surrounding_bits)
{
    if (num_display_override(value) == NUM_DISPLAY_FLOATING) {
        size_t bits = surrounding_bits ? surrounding_bits : num_get_effective_prec_bits(value);
        char *bytes = num_exact_format_text(value, bits, precision, scientific);
        string_t *result = bytes ? string_new_with(bytes) : NULL;
        free(bytes);
        return result;
    }
    if (!scientific || !surrounding_bits) return num_to_string(value);
    char *bytes = num_exact_format_text(value, surrounding_bits, precision, true);
    string_t *result = bytes ? string_new_with(bytes) : NULL;
    free(bytes);
    return result;
}

/* Complex temporary owners stay in their owning dispatch entry rather than every scalar call frame. */
static string_t *complex_presentation(number_t value, int precision, bool scientific, size_t surrounding_bits)
{
    (void)surrounding_bits;
    if (num_is_zero(value))
        return string_new_with("0");
    number_t real = num_real_part(value), imaginary = num_imag_part(value);
    bool real_zero = num_is_zero(real), imaginary_zero = num_is_zero(imaginary);
    bool negative = num_sign(imaginary) < 0;
    number_t magnitude = num_abs(imaginary);
    bool unit = num_eq(magnitude, NUM_ONE);
    size_t bits = num_get_effective_prec_bits(value);
    string_t *a = presentation_part(real, precision, scientific, imaginary_zero ? 0 : bits);
    string_t *b = NULL, *result = NULL;
    if (!imaginary_zero && !unit) b = presentation_part(magnitude, precision, scientific, bits);
    if (a && (imaginary_zero || unit || b)) {
        if (imaginary_zero) { result = a; a = NULL; }
        else if (real_zero) result = unit ? string_new_with(negative ? "-i" : "i") :
                                             string_sprintf("%s%Si", negative ? "-" : "", b);
        else result = unit ? string_sprintf("%S%si", a, negative ? " - " : " + ") :
                             string_sprintf("%S%s%Si", a, negative ? " - " : " + ", b);
    }
    string_free(a); string_free(b);
    num_destroy(&real); num_destroy(&imaginary); num_destroy(&magnitude);
    return result;
}

typedef string_t *(*presentation_method_t)(number_t, int, bool, size_t);

static const presentation_method_t presentations[NUMBER_KIND_COUNT] = {
    [NUMBER_INTEGER]  = exact_presentation,
    [NUMBER_U16]      = exact_presentation,
    [NUMBER_I16]      = exact_presentation,
    [NUMBER_U32]      = exact_presentation,
    [NUMBER_I32]      = exact_presentation,
    [NUMBER_U64]      = exact_presentation,
    [NUMBER_I64]      = exact_presentation,
    [NUMBER_U128]     = exact_presentation,
    [NUMBER_I128]     = exact_presentation,
    [NUMBER_RATIONAL] = exact_presentation,
    [NUMBER_FLOAT]    = floating_presentation,
    [NUMBER_COMPLEX]  = complex_presentation,
};

static string_t *presentation_part(number_t value, int precision, bool scientific, size_t surrounding_bits)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend) { errno = EINVAL; return NULL; }
    return presentations[backend->kind](value, precision, scientific, surrounding_bits);
}

/* Keep one numerical presentation implementation for typed adapters and retained printf conversions. */
string_t *num_format_presentation(number_t value, int precision, bool scientific)
{
    return presentation_part(value, precision, scientific, 0);
}

/* Share the typed and printf adapters' native precision-preserving presentation. */
string_t *numi_format_value_text(number_t value, char presentation, int precision)
{
    return presentation == 'n' || presentation == 'N' ?
        num_format_presentation(value, precision, presentation == 'N') : NULL;
}

/* Bound enormous display strings without discarding the stored exact integer. */
string_t *numi_format_integer_display_text(number_t value, int digits)
{
    if (digits <= 0 || !num_is_finite(value) || !num_is_real(value) || !num_is_integer(value))
        return NULL;
    size_t limit = num_get_default_prec_bits();
    if (limit < 65536)
        limit = 65536;
    if (num_bit_length(value) <= limit)
        return num_to_string(value);
    number_t rounded = num_as_inexact_real_prec(value, (size_t)digits * 4 + 64);
    string_t *text = num_format_presentation(rounded, digits - 1, true);
    num_destroy(&rounded);
    return text;
}

static int append_padding(string_t *text, size_t count, char fill)
{
    char padding[64];
    memset(padding, fill, sizeof(padding));
    while (count) {
        size_t chunk = count < sizeof(padding) ? count : sizeof(padding);
        if (string_append_chars(text, padding, chunk)) return -1;
        count -= chunk;
    }
    return 0;
}

static string_format_result_t printf_conversion(string_t *output, const string_format_spec_t *spec,
                                                 va_list arguments, void *context)
{
    (void)context;
    if (spec->conversion != 'n' && spec->conversion != 'N') return STRING_FORMAT_UNHANDLED;
    if (spec->length[0]) { errno = EINVAL; return STRING_FORMAT_ERROR; }
    int width = spec->width_from_argument ? va_arg(arguments, int) : spec->width;
    int precision = spec->precision_from_argument ? va_arg(arguments, int) : spec->precision;
    bool left = spec->flag_left || width < 0;
    size_t columns = width < 0 ? (size_t)(-(int64_t)width) : (size_t)width;
    if (columns > INT_MAX) { errno = EOVERFLOW; return STRING_FORMAT_ERROR; }
    number_t value = va_arg(arguments, number_t);
    string_t *core = num_format_presentation(value, precision, spec->conversion == 'N');
    if (!core) return STRING_FORMAT_ERROR;
    if ((spec->flag_sign || spec->flag_space) && string_c_str(core)[0] != '-') {
        string_t *signed_core = string_sprintf("%c%S", spec->flag_sign ? '+' : ' ', core);
        string_free(core); core = signed_core;
        if (!core) return STRING_FORMAT_ERROR;
    }
    size_t bytes = string_byte_length(core), padding = columns > bytes ? columns - bytes : 0;
    const char *characters = string_c_str(core);
    size_t sign = !left && spec->flag_zero && (*characters == '-' || *characters == '+' || *characters == ' ');
    bool ok = (!sign || !string_append_chars(output, characters, sign)) &&
              (left || !append_padding(output, padding, spec->flag_zero ? '0' : ' ')) &&
              !(sign ? string_append_chars(output, characters + sign, bytes - sign) :
                       string_append_string(output, core)) &&
              (!left || !append_padding(output, padding, ' '));
    string_free(core);
    return ok ? STRING_FORMAT_HANDLED : STRING_FORMAT_ERROR;
}

/* Share the string module's parser while consuming borrowed Number arguments by value. */
string_t *num_vsprintf_text(const char *format, va_list arguments)
{
    if (!format) { errno = EINVAL; return NULL; }
    return string_vsprintf_with_callback(format, arguments, printf_conversion, NULL);
}

/* Variadic ownership and error rules are identical to the va_list entry. */
string_t *num_sprintf_text(const char *format, ...)
{
    va_list arguments;
    va_start(arguments, format);
    string_t *result = num_vsprintf_text(format, arguments);
    va_end(arguments);
    return result;
}

/* Preserve the full required byte count even when the caller requests a truncated copy. */
int num_vsprintf(char *output, size_t capacity, const char *format, va_list arguments)
{
    if (capacity && !output) { errno = EINVAL; return -1; }
    string_t *text = num_vsprintf_text(format, arguments);
    if (!text) return -1;
    size_t bytes = string_byte_length(text);
    if (bytes > INT_MAX) { string_free(text); errno = EOVERFLOW; return -1; }
    if (capacity) {
        size_t used = bytes < capacity - 1 ? bytes : capacity - 1;
        memcpy(output, string_c_str(text), used);
        output[used] = '\0';
    }
    string_free(text);
    return (int)bytes;
}

/* Format borrowed scalar arguments into the caller's bounded buffer. */
int num_sprintf(char *output, size_t capacity, const char *format, ...)
{
    va_list arguments;
    va_start(arguments, format);
    int result = num_vsprintf(output, capacity, format, arguments);
    va_end(arguments);
    return result;
}

/* Retain the established printf-style entry without owning any argument or stream. */
int num_printf(const char *format, ...)
{
    va_list arguments;
    va_start(arguments, format);
    string_t *text = num_vsprintf_text(format, arguments);
    va_end(arguments);
    if (!text) return -1;
    size_t bytes = string_byte_length(text);
    int result = bytes <= INT_MAX && fwrite(string_c_str(text), 1, bytes, stdout) == bytes ? (int)bytes : -1;
    if (bytes > INT_MAX) errno = EOVERFLOW;
    string_free(text);
    return result;
}
