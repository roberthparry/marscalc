/**
 * @file number_format.c
 * @brief Numeric string conversion and formatted output.
 *
 * Renders supported number representations and implements printf-style numeric formatting. Exact and complex
 * values retain their appropriate syntax rather than being forced through double conversion.
 * Controlled display consumers can bound exceptionally large integer text through
 * a temporary multiprecision real without changing ordinary exact conversions.
 *
 * This belongs to number_t's shared scalar layer. Preserve exactness, precision policy and the distinction between
 * borrowed aliases and independently owned numeric values.
 */

#include <complex.h>
#include <limits.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "string-t.h"
#include "number-t.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "internal/number_format_internal.h"
#define MARS_SHARED_QFLOAT_FORMAT_INTERNAL_ACCESS
#include "internal/qfloat_format_internal.h"
#define MARS_SHARED_QCOMPLEX_FORMAT_INTERNAL_ACCESS
#include "internal/qcomplex_format_internal.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

/* Formatting reads components directly so a lower working budget cannot reclassify an exact fraction. */
bool numi_format_borrow_parts(number_t value, number_t *real, number_t *imaginary)
{
    if (!real || !imaginary || real == imaginary || !number_is_valid_value(&value))
        return false;
    const number_private_t *implementation = number_impl_const(&value);
    if (implementation->kind == NUMBER_COMPLEX) {
        const complex_t *parts = number_complex_value(&value);
        if (!parts)
            return false;
        *real = parts->real;
        *imaginary = parts->imag;
    } else if (implementation->kind == NUMBER_CDOUBLE) {
        *real = num_create_from_double(creal(implementation->value.cd.value));
        *imaginary = num_create_from_double(cimag(implementation->value.cd.value));
    } else if (implementation->kind == NUMBER_QCOMPLEX) {
        *real = num_create_from_qfloat(implementation->value.qc.re);
        *imaginary = num_create_from_qfloat(implementation->value.qc.im);
    } else {
        *real = value;
        *imaginary = NUM_ZERO;
    }
    *real = number_with_display(*real, num_component_display(value, false));
    *imaginary = number_with_display(*imaginary, num_component_display(value, true));
    return true;
}

char *number_strdup(const char *text)
{
    string_t *wrapped;
    size_t len;
    char *copy;

    if (!text)
        return NULL;
    wrapped = string_new_with(text);
    if (!wrapped)
        return NULL;
    len = string_view_length(string_view_all(wrapped));
    copy = malloc(len + 1u);
    if (!copy) {
        string_free(wrapped);
        return NULL;
    }
    memcpy(copy, string_c_str(wrapped), len + 1u);
    string_free(wrapped);
    return copy;
}

char *number_cstring_from_text(string_t *text)
{
    char *out = text ? number_strdup(string_c_str(text)) : NULL;

    string_free(text);
    return out;
}

string_t *number_format_double_text(const number_t *number, bool scientific, int precision)
{
    double value;

    if (!number)
        return NULL;
    value = number_impl_const(number)->value.d;
    int digits = precision >= 0 ? precision : scientific ? 16 : 17;
    return string_sprintf(scientific ? "%.*E" : "%.*g", digits, value);
}

string_t *number_format_qfloat_text(const number_t *number, bool scientific, int precision)
{
    if (!number)
        return NULL;
    qfi_format_options_t options = {.conversion = scientific ? 'Q' : 'q', .precision = precision};
    return qfi_format_value_text(number_impl_const(number)->value.qf, &options);
}

string_t *number_format_qcomplex_text(const number_t *number, bool scientific, int precision)
{
    if (!number)
        return NULL;
    qfi_format_options_t options = {.conversion = scientific ? 'Z' : 'z', .precision = precision};
    return qci_format_value_text(number_impl_const(number)->value.qc, &options);
}

typedef struct {
    const char *format;
    int digits;
} number_mpfr_text_options_t;

static string_t *number_mpfr_text(mpfr_srcptr value, mpfr_rnd_t rounding, void *context, bool *stable)
{
    const number_mpfr_text_options_t *options = context;
    int needed;
    char *out;
    string_t *text;

    (void)rounding;
    (void)stable;
    needed = mpfr_snprintf(NULL, 0u, options->format, options->digits, value);
    if (needed < 0)
        return NULL;
    out = malloc((size_t)needed + 1u);
    if (!out)
        return NULL;
    mpfr_snprintf(out, (size_t)needed + 1u, options->format, options->digits, value);
    text = string_new_with(out);
    free(out);
    return text;
}

string_t *number_format_mpfr_text(const number_t *number, bool scientific, int precision)
{
    const number_mpfr_t *source = number ? number_impl_const(number)->value.mpfr : NULL;
    mpfr_srcptr value = source ? number_mpfr_value(source) : NULL;
    if (!value)
        return NULL;
    number_mpfr_text_options_t options = {
        .format = scientific ? "%.*RE" : "%.*Rg",
        .digits = precision >= 0 ? precision : (int)num_get_prec_digits(*number),
    };
    if (source->constant_id != NUMBER_CONST_COUNT && mpfr_number_p(value)) {
        /* Decimal precision can exceed the number of digits carried by the binary snapshot. */
        double requested = ((double)options.digits + 2) * 3.321928094887362348;
        if (requested > (double)MPFR_PREC_MAX - 64)
            return NULL;
        mpfr_prec_t bits = requested >= MPFR_PREC_MIN ? (mpfr_prec_t)requested + 1 : MPFR_PREC_MIN;
        return number_constant_format(source->constant_id, bits, number_mpfr_text, &options);
    }
    return number_mpfr_text(value, MPFR_RNDN, &options, NULL);
}

string_t *number_format_complex_text(const number_t *number, bool scientific, int precision)
{
    const complex_t *value = number ? number_impl_const(number)->value.cx : NULL;
    size_t precision_bits = number ? num_get_prec_bits(*number) : 0u;
    mpc_t tmp;
    mpfr_t imag_abs;
    char *real_buffer = NULL;
    char *imag_buffer = NULL;
    string_t *real = NULL;
    string_t *imag = NULL;
    string_t *out = NULL;
    int real_needed;
    int imag_needed;
    int digits;

    if (!value)
        return NULL;
    if (precision_bits == 0u)
        precision_bits = number_default_precision_bits;
    digits = precision >= 0 ? precision : (int)num_get_prec_digits(*number);
    if (digits <= 0)
        digits = (int)num_get_default_prec_digits();
    const char *fmt = scientific ? "%.*RE" : "%.*Rg";
    mpc_init2(tmp, (mpfr_prec_t)precision_bits);
    mpfr_init2(imag_abs, (mpfr_prec_t)precision_bits);
    if (number_complex_get_mpc(tmp, value, precision_bits) != 0) {
        mpfr_clear(imag_abs);
        mpc_clear(tmp);
        return NULL;
    }
    mpfr_abs(imag_abs, mpc_imagref(tmp), MPFR_RNDN);
    real_needed = mpfr_snprintf(NULL, 0u, fmt, digits, mpc_realref(tmp));
    imag_needed = mpfr_snprintf(NULL, 0u, fmt, digits, imag_abs);
    if (real_needed < 0 || imag_needed < 0)
        goto done;
    real_buffer = malloc((size_t)real_needed + 1u);
    imag_buffer = malloc((size_t)imag_needed + 1u);
    if (!real_buffer || !imag_buffer)
        goto done;
    mpfr_snprintf(real_buffer, (size_t)real_needed + 1u, fmt, digits, mpc_realref(tmp));
    mpfr_snprintf(imag_buffer, (size_t)imag_needed + 1u, fmt, digits, imag_abs);
    real = number_impl_const(&value->real)->kind == NUMBER_MPFR ?
               number_format_mpfr_text(&value->real, scientific, digits) : string_new_with(real_buffer);
    if (number_impl_const(&value->imag)->kind == NUMBER_MPFR) {
        string_t *signed_imag = number_format_mpfr_text(&value->imag, scientific, digits);
        if (signed_imag)
            imag = string_new_with(string_c_str(signed_imag) + (string_c_str(signed_imag)[0] == '-'));
        string_free(signed_imag);
    } else {
        imag = string_new_with(imag_buffer);
    }
    if (!real || !imag)
        goto done;
    {
        int imag_sign = mpfr_sgn(mpc_imagref(tmp));
        bool real_zero = mpfr_zero_p(mpc_realref(tmp)) != 0;
        bool imag_is_unit = mpfr_cmpabs_ui(mpc_imagref(tmp), 1u) == 0;
        const char *sep = imag_sign < 0 ? " - " : " + ";

        if (real_zero)
            out = imag_is_unit ? string_sprintf("%si", imag_sign < 0 ? "-" : "")
                               : string_sprintf("%s%Si", imag_sign < 0 ? "-" : "", imag);
        else
            out = imag_is_unit ? string_sprintf("%S%si", real, sep) : string_sprintf("%S%s%Si", real, sep, imag);
    }

done:
    string_free(real);
    string_free(imag);
    free(real_buffer);
    free(imag_buffer);
    mpfr_clear(imag_abs);
    mpc_clear(tmp);
    return out;
}

static string_t *number_format_inexact_text(const number_t *number, bool scientific, int precision)
{
    const number_vtable_t *vt = number ? number_vt(number) : NULL;

    if (vt && vt->format_inexact_text)
        return vt->format_inexact_text(number, scientific, precision);
    return NULL;
}

static bool number_format_text_starts_with_ascii(const string_t *text, char ch)
{
    string_cursor_t *cursor;
    bool found = false;
    unsigned char ascii = 0u;

    if (!text)
        return false;

    cursor = string_cursor_new(text);
    if (!cursor)
        return false;

    found = string_cursor_peek_ascii(cursor, &ascii) && ascii == (unsigned char)ch;
    string_cursor_free(cursor);
    return found;
}

/* Expose the native numeric presentation path to typed format consumers. */
string_t *numi_format_value_text(number_t value, char spec, int precision)
{
    if ((spec != 'n' && spec != 'N') || !number_is_valid_value(&value))
        return NULL;
    /* Exact complex zero has no imaginary component, irrespective of its storage backend. */
    if (number_vt(&value)->is_complex && num_is_zero(value))
        return string_new_with("0");
    if (number_vt(&value)->is_complex && num_is_real(value)) {
        number_t real = num_real_part(value);
        string_t *text = numi_format_value_text(real, spec, precision);
        num_destroy(&real);
        return text;
    }
    if (spec == 'n' && number_vt(&value)->kind == NUMBER_COMPLEX) {
        const complex_t *parts = number_complex_value(&value);
        if (parts && num_is_exact(parts->real) && num_is_exact(parts->imag))
            return num_to_string(value);
    }
    if (num_is_exact(value) && !number_vt(&value)->is_complex)
        return num_to_string(value);
    return number_format_inexact_text(&value, spec == 'N', precision);
}

/* Bound integer presentation without replacing the exact operand or its ordinary string conversion. */
string_t *numi_format_integer_display_text(number_t value, int digits)
{
    if (digits <= 0 || (size_t)digits > (SIZE_MAX - 999u) / 3322u ||
        !num_is_real(value) || !num_is_finite(value) || !num_is_integer(value))
        return NULL;
    size_t bits = num_get_default_prec_bits();
    size_t limit = bits > 65536u ? bits : 65536u;
    if (num_get_exponent2(value) < (long)limit)
        return num_to_string(value);
    size_t guarded = ((size_t)digits * 3322u + 999u) / 1000u + 32u;
    number_t floating = num_as_inexact_real_prec(value, bits > guarded ? bits : guarded);
    string_t *text = num_is_finite(floating) ? num_sprintf_text("%.*N", digits - 1, floating) : NULL;
    num_destroy(&floating);
    return text;
}

static int number_format_append_padding(string_t *out, int count, char fill)
{
    while (count-- > 0) {
        if (string_append_char(out, fill) != 0)
            return -1;
    }
    return 0;
}

static string_format_result_t number_format_callback(string_t *out, const string_format_spec_t *spec, va_list ap,
                                                     void *user)
{
    int width;
    int precision;
    bool left;
    bool zero;
    string_t *core = NULL;
    size_t core_len;
    int pad;
    number_t value;

    (void)user;

    if (!out || !spec || !ap)
        return STRING_FORMAT_ERROR;
    if (spec->conversion != 'n' && spec->conversion != 'N')
        return STRING_FORMAT_UNHANDLED;
    if (spec->length[0] != '\0')
        return STRING_FORMAT_ERROR;

    width = spec->width_from_argument ? va_arg(ap, int) : spec->width;
    precision = spec->precision_from_argument ? va_arg(ap, int) : spec->precision;
    left = spec->flag_left;
    zero = spec->flag_zero;
    if (width < 0) {
        left = true;
        width = -width;
    }
    if (precision < 0)
        precision = -1;

    value = va_arg(ap, number_t);
    core = numi_format_value_text(value, spec->conversion, precision);
    if (!core)
        return STRING_FORMAT_ERROR;

    if ((spec->flag_sign || spec->flag_space) && !number_format_text_starts_with_ascii(core, '-')) {
        string_t *prefixed = string_sprintf("%c%S", spec->flag_sign ? '+' : ' ', core);

        string_free(core);
        core = prefixed;
        if (!core)
            return STRING_FORMAT_ERROR;
    }

    core_len = string_view_length(string_view_all(core));
    pad = width > (int)core_len ? width - (int)core_len : 0;
    if (!left && number_format_append_padding(out, pad, zero ? '0' : ' ') != 0)
        goto fail;
    if (string_append_string(out, core) != 0)
        goto fail;
    if (left && number_format_append_padding(out, pad, ' ') != 0)
        goto fail;

    string_free(core);
    return STRING_FORMAT_HANDLED;

fail:
    string_free(core);
    return STRING_FORMAT_ERROR;
}

string_t *num_vsprintf_text(const char *fmt, va_list ap)
{
    return string_vsprintf_with_callback(fmt, ap, number_format_callback, NULL);
}

static int number_format_write_and_free_text(char *out, size_t out_size, string_t *text)
{
    size_t len;

    if (!text)
        return -1;

    len = string_view_length(string_view_all(text));
    if (out_size > 0u && out) {
        size_t copy_len = len < out_size - 1u ? len : out_size - 1u;

        memcpy(out, string_c_str(text), copy_len);
        out[copy_len] = '\0';
    }

    string_free(text);
    return len <= (size_t)INT_MAX ? (int)len : -1;
}

static bool number_format_plain_number_spec(const char *fmt, char *spec_out)
{
    if (!fmt || fmt[0] != '%' || fmt[2] != '\0' || (fmt[1] != 'n' && fmt[1] != 'N'))
        return false;

    if (spec_out)
        *spec_out = fmt[1];
    return true;
}

int num_vsprintf(char *out, size_t out_size, const char *fmt, va_list ap)
{
    string_t *text;
    char spec;

    if (number_format_plain_number_spec(fmt, &spec)) {
        number_t value = va_arg(ap, number_t);

        return number_format_write_and_free_text(out, out_size, numi_format_value_text(value, spec, -1));
    }

    text = num_vsprintf_text(fmt, ap);
    return number_format_write_and_free_text(out, out_size, text);
}

int num_sprintf(char *out, size_t out_size, const char *fmt, ...)
{
    int n;
    va_list ap;

    va_start(ap, fmt);
    n = num_vsprintf(out, out_size, fmt, ap);
    va_end(ap);
    return n;
}

string_t *num_sprintf_text(const char *fmt, ...)
{
    string_t *text;
    va_list ap;

    va_start(ap, fmt);
    text = num_vsprintf_text(fmt, ap);
    va_end(ap);
    return text;
}

/* Retain the original printf-style numeric formatting and stream semantics. */
int num_printf(const char *fmt, ...)
{
    int written;
    string_t *text;
    va_list ap;

    va_start(ap, fmt);
    text = num_vsprintf_text(fmt, ap);
    va_end(ap);
    if (!text)
        return -1;

    written = string_fprintf(stdout, "%S", text);
    string_free(text);
    return written;
}
