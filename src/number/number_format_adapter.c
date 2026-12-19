/**
 * @file number_format_adapter.c
 * @brief Module-owned native numerical adapters for typed brace output and atomic input.
 *
 * Captures native values in the formatter's bounded opaque payload and validates this module's presentation
 * vocabulary. Rendering delegates directly to the structured native formatter, preserving precision and borrowing
 * rules without generated format strings, a global registry or dependencies on unrelated mathematical adapters.
 */
#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "format-t.h"
#include "number-t.h"
#define MARS_SHARED_FORMAT_RATIONAL_INTERNAL_ACCESS
#include "format_rational_internal.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "number_format_internal.h"
#define MARS_SHARED_QFLOAT_FORMAT_INTERNAL_ACCESS
#include "qfloat_format_internal.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

_Static_assert(sizeof(number_t) <= FMT_ADAPTER_CAPACITY, "Native value exceeds formatting adapter capacity.");

static string_t *numi_mask_integer(number_t value, const fmt_options_t *options, fmt_error_t *error)
{
    mpz_srcptr integer = number_mpz_value(number_impl_const(&value)->value.mpz);
    size_t capacity = mpz_sizeinbase(integer, 10) + 3u;
    char *buffer = malloc(capacity);
    if (!buffer)
        return NULL;
    mpz_get_str(buffer, 10, integer);
    bool negative = buffer[0] == '-';
    const char *digits = buffer + negative;
    string_t *out = fmt_mask_decimal(options, digits, (int)strlen(digits), negative, error);
    free(buffer);
    return out;
}

static string_t *numi_mask_rational(number_t value, const fmt_options_t *options, fmt_error_t *error)
{
    return fmt_mask_rational(options, number_mpq_value(number_impl_const(&value)->value.mpq), error);
}

typedef struct {
    fmt_options_t options;
    fmt_error_t *error;
    size_t digits;
    char *lower;
    int lower_point;
    bool lower_negative;
} numi_constant_mask_t;

static string_t *numi_mask_constant(mpfr_srcptr value, mpfr_rnd_t rounding, void *context, bool *stable)
{
    numi_constant_mask_t *mask = context;
    mpfr_exp_t point;
    size_t digits_needed = (size_t)(mpfr_get_prec(value) * 0.301029995663981195) + 8u;
    if (digits_needed < mask->digits)
        digits_needed = mask->digits;
    char *digits = mpfr_get_str(NULL, &point, 10, digits_needed, value, rounding);
    if (!digits)
        return NULL;
    bool negative = digits[0] == '-';
    string_t *out;
    if (fmt_mask_has_fraction(&mask->options)) {
        mpq_t exact;
        mpq_init(exact);
        mpfr_get_q(exact, value);
        out = fmt_mask_rational(&mask->options, exact, mask->error);
        mpq_clear(exact);
    } else {
        out = fmt_mask_decimal(&mask->options, digits + negative, (int)point, negative, mask->error);
    }
    if (rounding == MPFR_RNDD) {
        if (mask->lower)
            mpfr_free_str(mask->lower);
        mask->lower = digits;
        mask->lower_point = (int)point;
        mask->lower_negative = negative;
    } else {
        *stable = mask->lower && fmt_mask_interval_stable(&mask->options,
            mask->lower + mask->lower_negative, mask->lower_point, mask->lower_negative,
            digits + negative, (int)point, negative);
        mpfr_free_str(digits);
        if (mask->lower)
            mpfr_free_str(mask->lower);
        mask->lower = NULL;
    }
    return out;
}

static string_t *numi_mask_mpfr(number_t value, const fmt_options_t *options, fmt_error_t *error)
{
    const number_mpfr_t *source = number_impl_const(&value)->value.mpfr;
    mpfr_srcptr real = number_mpfr_value(source);
    if (!real)
        return NULL;
    if (!mpfr_number_p(real))
        return fmt_mask_real(options, mpfr_get_ld(real, MPFR_RNDN), error);
    if (mpfr_zero_p(real))
        return fmt_mask_decimal(options, "0", 1, mpfr_signbit(real) != 0, error);
    if (source->constant_id != NUMBER_CONST_COUNT) {
        numi_constant_mask_t mask = {.options = *options, .error = error};
        mask.options.precision = (int)num_get_prec_digits(value);
        mask.digits = fmt_mask_precision(&mask.options);
        if (!mask.digits) {
            if (error)
                *error = *fmt_last_error();
            return NULL;
        }
        if (mask.digits < (size_t)mask.options.precision + 64u)
            mask.digits = (size_t)mask.options.precision + 64u;
        mpfr_prec_t bits = (mpfr_prec_t)(mask.digits * 3.321928094887362348) + 1;
        string_t *out = number_constant_format(source->constant_id, bits, numi_mask_constant, &mask);
        if (mask.lower)
            mpfr_free_str(mask.lower);
        return out;
    }
    if (fmt_mask_has_fraction(options)) {
        mpq_t exact;
        mpq_init(exact);
        mpfr_get_q(exact, real);
        string_t *out = fmt_mask_rational(options, exact, error);
        mpq_clear(exact);
        return out;
    }
    mpz_t coefficient;
    mpz_init(coefficient);
    mpfr_exp_t exponent = mpfr_get_z_2exp(coefficient, real);
    if (exponent < -100000 || exponent > 300000) {
        mpz_clear(coefficient);
        if (error)
            *error = (fmt_error_t){FMT_ERROR_RANGE, SIZE_MAX, SIZE_MAX,
                                  "MPFR exponent exceeds spreadsheet cell format mask rendering range"};
        return NULL;
    }
    bool negative = mpz_sgn(coefficient) < 0;
    mpz_abs(coefficient, coefficient);
    int scale = exponent < 0 ? (int)-exponent : 0;
    if (exponent >= 0) {
        mpz_mul_2exp(coefficient, coefficient, (mp_bitcnt_t)exponent);
    } else {
        mpz_t power;
        mpz_init(power);
        mpz_ui_pow_ui(power, 5u, (unsigned long)scale);
        mpz_mul(coefficient, coefficient, power);
        mpz_clear(power);
    }
    char *digits = malloc(mpz_sizeinbase(coefficient, 10) + 2u);
    string_t *out = NULL;
    if (digits) {
        mpz_get_str(digits, 10, coefficient);
        int point = (int)strlen(digits) - scale;
        fmt_options_t native = *options;
        native.precision = (int)num_get_prec_digits(value);
        out = fmt_mask_decimal(&native, digits, point, negative, error);
    }
    free(digits);
    mpz_clear(coefficient);
    return out;
}

static string_t *numi_mask_double(number_t value, const fmt_options_t *options, fmt_error_t *error)
{
    return fmt_mask_real(options, number_impl_const(&value)->value.d, error);
}

static string_t *numi_mask_qfloat(number_t value, const fmt_options_t *options, fmt_error_t *error)
{
    qfloat_t real = number_impl_const(&value)->value.qf;
    if (!isfinite(real.hi) || !isfinite(real.lo))
        return fmt_mask_real(options, qf_to_double(real), error);
    char digits[1621];
    int point;
    bool negative;
    qfi_decimal_components(real, digits, &point, &negative);
    fmt_options_t native = *options;
    native.precision = 32;
    return fmt_mask_decimal(&native, digits, point, negative, error);
}

static string_t *numi_mask_value(number_t value, const fmt_options_t *options, fmt_error_t *error);

static string_t *numi_mask_complex(number_t value, const fmt_options_t *options, fmt_error_t *error)
{
    if (!num_is_real(value)) {
        if (error)
            *error = (fmt_error_t){FMT_ERROR_TYPE, SIZE_MAX, SIZE_MAX,
                                  "spreadsheet cell format mask numeric codes require a real number"};
        return NULL;
    }
    number_t real = num_real_part(value);
    string_t *out = numi_mask_value(real, options, error);
    num_destroy(&real);
    return out;
}

static string_t *numi_mask_value(number_t value, const fmt_options_t *options, fmt_error_t *error)
{
    typedef string_t *(*render_fn)(number_t, const fmt_options_t *, fmt_error_t *);
    static const render_fn render[NUMBER_COMPLEX + 1] = {
        [NUMBER_DOUBLE]   = numi_mask_double,
        [NUMBER_QFLOAT]   = numi_mask_qfloat,
        [NUMBER_QCOMPLEX] = numi_mask_complex,
        [NUMBER_MPZ]      = numi_mask_integer,
        [NUMBER_MPQ]      = numi_mask_rational,
        [NUMBER_MPFR]     = numi_mask_mpfr,
        [NUMBER_CDOUBLE]  = numi_mask_complex,
        [NUMBER_COMPLEX]  = numi_mask_complex,
    };
    number_kind_t kind = number_impl_const(&value)->kind;
    if (kind <= NUMBER_INVALID || kind > NUMBER_COMPLEX)
        return fmt_mask_real(options, NAN, error);
    return render[kind](value, options, error);
}


static bool numi_fmt_validate(const fmt_options_t *options, fmt_error_t *error)
{
    const char *style = options->presentation;
    if (options->mask)
        return true;
    if ((*style && strcmp(style, "dms") && (style[1] || !strchr("nN", *style))) || options->alternate) {
        if (error)
            *error = (fmt_error_t){FMT_ERROR_TYPE, SIZE_MAX, SIZE_MAX, "unsupported number presentation or flags"};
        return false;
    }
    return true;
}

static string_t *numi_fmt_render(const void *data, const fmt_options_t *options, fmt_error_t *error)
{
    number_t value;
    memcpy(&value, data, sizeof(value));
    if (options->mask)
        return numi_mask_value(value, options, error);
    const char *style = options->presentation;
    if (!strcmp(style, "dms")) {
        string_t *text = num_to_dms(value, true, options->precision);
        if (!text && error)
            *error = (fmt_error_t){FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "DMS requires a finite real angle"};
        return text;
    }
    return numi_format_value_text(value, *style ? *style : 'n', options->precision);
}

static fmt_syntax_t numi_fmt_syntax(const char *text, size_t length)
{
    if (length < 3 || memcmp(text + length - 3, "dms", 3) || memmem(text, length, "mask:", 5))
        return FMT_SYNTAX_DEFAULT;
    if (length > 3) {
        unsigned char before = (unsigned char)text[length - 4];
        if ((before >= 'a' && before <= 'z') || (before >= 'A' && before <= 'Z') || before == '_')
            return FMT_SYNTAX_DEFAULT;
    }
    return FMT_SYNTAX_OPTIONS;
}

static const fmt_adapter_t numi_fmt_adapter = {
    .validate = numi_fmt_validate,
    .render = numi_fmt_render,
    .numeric = true,
    .native_syntax = numi_fmt_syntax,
};

/* Capture native numerical data with this module's immutable formatting adapter. */
fmt_arg_t fmt_arg_number(number_t value)
{
    return fmt_arg_adapter(&numi_fmt_adapter, &value, sizeof(value));
}

static bool numi_scan_parse(const string_t *text, const fmt_options_t *options, void **prepared, fmt_error_t *error)
{
    const char *style = options->presentation;
    if (*style && strcmp(style, "n") && strcmp(style, "N")) {
        *error = (fmt_error_t){FMT_ERROR_TYPE, SIZE_MAX, SIZE_MAX, "unsupported number input presentation"};
        return false;
    }
    number_t *value = malloc(sizeof(*value));
    if (!value) {
        *error = (fmt_error_t){FMT_ERROR_MEMORY, SIZE_MAX, SIZE_MAX, "cannot stage native number input"};
        return false;
    }
    *prepared = value;
    errno = 0;
    *value = num_create_from_text(text);
    if (num_is_finite(*value))
        return true;
    *error = (fmt_error_t){errno == ENOMEM ? FMT_ERROR_MEMORY : FMT_ERROR_ARGUMENT,
                           SIZE_MAX, SIZE_MAX, "invalid finite numerical input"};
    return false;
}

static void numi_scan_commit(void *destination, void *prepared)
{
    number_t previous;
    memcpy(&previous, destination, sizeof(previous));
    num_destroy(&previous);
    memcpy(destination, prepared, sizeof(previous));
    *(number_t *)prepared = (number_t){0};
}

static void numi_scan_release(void *prepared)
{
    num_destroy(prepared);
    free(prepared);
}

/* Register native numerical input without teaching the scanner about concrete numerical backends. */
const fmt_scan_adapter_t *fmt_scan_adapter_number(void)
{
    static const fmt_scan_adapter_t adapter = {.size = sizeof(number_t), .parse = numi_scan_parse,
                                              .commit = numi_scan_commit, .release = numi_scan_release};
    return &adapter;
}
