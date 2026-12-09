/**
 * @file format_mask_number.c
 * @brief Decimal-coefficient rendering for compiled spreadsheet cell format mask numeric and text sections.
 *
 * Keeps exact integer and native real coefficients in decimal storage rather than narrowing them to double.
 * Implements section selection, scaling, decimal and scientific placeholders, fractions and terminal colours.
 * C floating-point values are decomposed directly into their binary digits before decimal conversion.
 */
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "format-t.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

static string_t *fx_failure(fmt_error_t *error, fmt_code_t code, const char *message)
{
    fmt_error_set(error, code, SIZE_MAX, SIZE_MAX, message);
    return NULL;
}

bool fmt_mask_literal(string_t *out, const fmt_mask_t *plan, const fmt_mask_token_t *token, fmt_mask_fill_t *fill)
{
    if (token->kind == FX_SPACE)
        return string_append_char(out, ' ') == 0;
    if (token->kind == FX_FILL) {
        fill->token = token;
        fill->offset = string_byte_length(out);
        return true;
    }
    return string_append_bytes(out, plan->code + token->start, token->length) == 0;
}

string_t *fmt_mask_finish(string_t *text,
    const fmt_mask_t *plan,
    const fmt_mask_section_t *section,
    const fmt_options_t *options,
    fmt_mask_fill_t fill)
{
    if (text && fill.token && options->width > string_length(text)) {
        size_t count = options->width - string_length(text);
        string_t *out = string_new();
        const char *bytes = string_c_str(text);
        bool ok = out && string_append_bytes(out, bytes, fill.offset) == 0;
        for (size_t i = 0u; ok && i < count; ++i)
            ok = string_append_bytes(out, plan->code + fill.token->start, fill.token->length) == 0;
        if (ok)
            ok = string_append_bytes(out, bytes + fill.offset, string_byte_length(text) - fill.offset) == 0;
        string_free(text);
        text = out;
        if (!ok) {
            string_free(out);
            return NULL;
        }
    }
    return fmt_colour_apply(text, &section->decoration, section->colour);
}

static bool fx_zero(const char *digits)
{
    return strspn(digits, "0") == strlen(digits);
}

static int fx_compare(const char *a, int ap, bool an, const char *b, int bp, bool bn)
{
    bool az = fx_zero(a), bz = fx_zero(b);
    if (az && bz)
        return 0;
    an = an && !az;
    bn = bn && !bz;
    if (an != bn)
        return an ? -1 : 1;
    int comparison;
    if (az || bz)
        comparison = az ? -1 : 1;
    else if (ap != bp)
        comparison = ap < bp ? -1 : 1;
    else {
        size_t al = strlen(a), bl = strlen(b), count = al > bl ? al : bl;
        comparison = 0;
        for (size_t i = 0u; i < count; ++i) {
            char ac = i < al ? a[i] : '0', bc = i < bl ? b[i] : '0';
            if (ac != bc) {
                comparison = ac < bc ? -1 : 1;
                break;
            }
        }
    }
    return an ? -comparison : comparison;
}

static bool fx_condition_matches(const fmt_mask_section_t *section, const char *digits, int point, bool negative,
                                 mpq_srcptr exact)
{
    int comparison = exact ? fmt_mask_ratio_compare(exact, section) :
                            fx_compare(digits, point, negative, section->threshold, section->threshold_point,
                                       section->threshold_negative);
    comparison = (comparison > 0) - (comparison < 0);
    static const unsigned mask[7] = {0u, 1u, 3u, 2u, 5u, 6u, 4u};
    return (mask[section->condition] & (1u << (comparison + 1))) != 0u;
}

static const fmt_mask_section_t *fx_select(const fmt_mask_t *plan, const char *digits, int point,
                                           bool negative, mpq_srcptr exact, bool *automatic_sign)
{
    bool zero = exact ? mpq_sgn(exact) == 0 : fx_zero(digits);
    bool conditions = plan->section[0].condition || (plan->sections > 1u && plan->section[1].condition);
    *automatic_sign = false;
    if (conditions) {
        unsigned count = plan->sections > 3u ? 3u : plan->sections;
        for (unsigned i = 0u; i < count; ++i) {
            const fmt_mask_section_t *section = &plan->section[i];
            if (section->condition ? fx_condition_matches(section, digits, point, negative, exact) : true) {
                *automatic_sign = negative && !zero && (i == 0u || plan->sections == 1u);
                return section;
            }
        }
        return NULL;
    }
    unsigned index = zero && plan->sections >= 3u ? 2u :
                     negative && (!zero || plan->numeric_style) && plan->sections >= 2u ? 1u : 0u;
    *automatic_sign = negative && index == 0u && (plan->sections == 1u || !zero);
    return &plan->section[index];
}

static long double fx_approximate(const char *digits, int point)
{
    long double value = 0.0L;
    size_t count = strlen(digits);
    if (count > LDBL_DECIMAL_DIG + 2u)
        count = LDBL_DECIMAL_DIG + 2u;
    for (size_t i = 0u; i < count; ++i)
        value = value * 10.0L + (long double)(digits[i] - '0');
    return value * powl(10.0L, (long double)point - (long double)count);
}

/* Certify conditional sections, calendar conversion and exact fraction choices over a decimal interval. */
bool fmt_mask_interval_stable(const fmt_options_t *options,
                             const char *first_digits, int first_point, bool first_negative,
                             const char *last_digits, int last_point, bool last_negative)
{
    if (!options || !options->mask || !first_digits || !*first_digits || !last_digits || !*last_digits ||
        first_point < -100000 || first_point > 100000 || last_point < -100000 || last_point > 100000 ||
        strlen(first_digits) > 100000u || strlen(last_digits) > 100000u ||
        strspn(first_digits, "0123456789") != strlen(first_digits) ||
        strspn(last_digits, "0123456789") != strlen(last_digits) || first_negative != last_negative ||
        fx_zero(first_digits) != fx_zero(last_digits))
        return false;
    while (first_digits[0] == '0' && first_digits[1]) {
        ++first_digits;
        --first_point;
    }
    while (last_digits[0] == '0' && last_digits[1]) {
        ++last_digits;
        --last_point;
    }
    const fmt_mask_t *plan = options->mask;
    /* At most three numeric sections; every threshold must stay outside the interval, including equality codes. */
    unsigned count = plan->sections > 3u ? 3u : plan->sections;
    for (unsigned i = 0; i < count; ++i) {
        const fmt_mask_section_t *section = &plan->section[i];
        if (section->condition &&
            fx_compare(first_digits, first_point, first_negative, section->threshold,
                       section->threshold_point, section->threshold_negative) !=
                fx_compare(last_digits, last_point, last_negative, section->threshold,
                           section->threshold_point, section->threshold_negative))
            return false;
        if (section->date &&
            fx_approximate(first_digits, first_point) != fx_approximate(last_digits, last_point))
            return false;
        if (section->slash != SIZE_MAX && !fmt_mask_fraction_stable(plan, section,
                first_digits, first_point, last_digits, last_point))
            return false;
    }
    return true;
}

static bool fx_general(string_t *out, const char *digits, int point)
{
    size_t length = strlen(digits);
    while (length > 1u && digits[length - 1u] == '0')
        --length;
    if (point > 11 || point < -8) {
        if (string_append_char(out, digits[0]) != 0)
            return false;
        if (length > 1u && (string_append_char(out, '.') != 0 || string_append_bytes(out, digits + 1u, length - 1u) != 0))
            return false;
        return string_append_cstr(out, point <= 0 ? "E-" : "E+") == 0 &&
               fmt_mask_append_unsigned(out, (uint64_t)(point <= 0 ? 1 - point : point - 1), 2u);
    }
    if (point <= 0) {
        if (string_append_cstr(out, "0.") != 0)
            return false;
        for (int i = 0; i < -point; ++i) {
            if (string_append_char(out, '0') != 0)
                return false;
        }
    }
    int end = point > (int)length ? point : (int)length;
    for (int i = 0; i < end; ++i) {
        if (i > 0 && i == point && string_append_char(out, '.') != 0)
            return false;
        if (string_append_char(out, fmt_mask_digit_at(digits, length, i)) != 0)
            return false;
    }
    return true;
}

/* Render a native or exact decimal coefficient without a numeric string round trip. */
string_t *fmt_mask_decimal(const fmt_options_t *options,
    const char *digits,
    int point,
    bool negative,
    fmt_error_t *error)
{
    return fmt_mask_decimal_value(options, digits, point, negative, NULL, error);
}

/* Exact rational adapters share selection and ordinary rendering with coefficient-based adapters. */
string_t *fmt_mask_decimal_value(const fmt_options_t *options, const char *digits, int point, bool negative,
                                mpq_srcptr exact, fmt_error_t *error)
{
    if (!options || !options->mask || !digits || !*digits || strspn(digits, "0123456789") != strlen(digits))
        return fx_failure(error, FMT_ERROR_ARGUMENT,
                          "spreadsheet cell format mask rendering requires an unsigned decimal coefficient");
    if (point < -100000 || point > 100000 || strlen(digits) > 100000u)
        return fx_failure(error, FMT_ERROR_RANGE, "spreadsheet cell format mask decimal coefficient exceeds the supported range");
    while (digits[0] == '0' && digits[1]) {
        ++digits;
        --point;
    }
    bool automatic_sign;
    const fmt_mask_t *plan = options->mask;
    const fmt_mask_section_t *section = fx_select(plan, digits, point, negative, exact, &automatic_sign);
    if (!section)
        return string_new_with("########");
    if (section->date) {
        long double serial = fx_approximate(digits, point);
        return fmt_mask_calendar(options, section, negative ? -serial : serial, error);
    }
    fmt_mask_fill_t fill = {0};
    string_t *out = string_new();
    char *rounded = strdup(digits);
    if (!out || !rounded)
        goto memory;
    if (automatic_sign && section->first_digit != SIZE_MAX && string_append_char(out, '-') != 0)
        goto memory;
    bool ok;
    if (section->slash != SIZE_MAX) {
        mpq_t value;
        mpq_init(value);
        if (exact)
            mpq_abs(value, exact);
        else
            fmt_mask_decimal_ratio(value, digits, point);
        ok = fmt_mask_fraction(out, plan, section, value, error, &fill);
        mpq_clear(value);
    } else if (section->general) {
        if (automatic_sign && section->first_digit == SIZE_MAX && string_append_char(out, '-') != 0)
            goto memory;
        size_t length = strlen(rounded);
        if (options->precision > 0)
            fmt_mask_round(rounded, &length, &point, options->precision);
        ok = true;
        for (size_t i = section->first; ok && i < section->first + section->count; ++i) {
            const fmt_mask_token_t *token = &plan->tokens[i];
            ok = token->kind == FX_GENERAL ? fx_general(out, rounded, point + section->shift) :
                                            fmt_mask_literal(out, plan, token, &fill);
        }
    } else {
        ok = fmt_mask_fixed(out, options, section, rounded, strlen(rounded), point, &fill, error);
    }
    free(rounded);
    if (!ok) {
        string_free(out);
        if ((error ? error : fmt_last_error())->code == FMT_OK)
            return fx_failure(error, FMT_ERROR_MEMORY, "cannot render spreadsheet cell format mask numeric section");
        return NULL;
    }
    return fmt_mask_finish(out, plan, section, options, fill);

memory:
    string_free(out);
    free(rounded);
    return fx_failure(error, FMT_ERROR_MEMORY, "cannot allocate spreadsheet cell format mask numeric output");
}

string_t *fmt_mask_text(const fmt_options_t *options, const string_t *value)
{
    const fmt_mask_t *plan = options->mask;
    const fmt_mask_section_t *section = plan->sections == 4u ? &plan->section[3] : &plan->section[0];
    if (plan->sections < 4u && !section->text)
        return string_clone(value);
    string_t *out = string_new();
    fmt_mask_fill_t fill = {0};
    for (size_t i = section->first; out && i < section->first + section->count; ++i) {
        const fmt_mask_token_t *token = &plan->tokens[i];
        bool ok = token->kind == FX_TEXT || token->kind == FX_GENERAL ? string_append_string(out, value) == 0 :
                                                                                   fmt_mask_literal(out,
                                                                                       plan,
                                                                                       token,
                                                                                       &fill);
        if (!ok) {
            string_free(out);
            out = NULL;
        }
    }
    return fmt_mask_finish(out, plan, section, options, fill);
}

static bool fx_multiply(uint32_t *limbs, size_t *count, size_t capacity, unsigned multiplier, unsigned add)
{
    uint64_t carry = add;
    for (size_t i = 0u; i < *count; ++i) {
        uint64_t value = (uint64_t)limbs[i] * multiplier + carry;
        limbs[i] = (uint32_t)(value % UINT64_C(1000000000));
        carry = value / UINT64_C(1000000000);
    }
    if (carry) {
        if (*count == capacity)
            return false;
        limbs[(*count)++] = (uint32_t)carry;
    }
    return true;
}

/* Decompose the native long double exactly, preserving its complete binary significand and sign bit. */
string_t *fmt_mask_real(const fmt_options_t *options, long double value, fmt_error_t *error)
{
    if (!options || !options->mask)
        return fx_failure(error, FMT_ERROR_ARGUMENT, "spreadsheet cell format mask rendering requires compiled field options");
    if (!isfinite(value))
        return string_new_with(isnan(value) ? "#NUM!" : signbit(value) ? "-∞" : "∞");
    if (value == 0.0L)
        return fmt_mask_decimal(options, "0", 1, signbit(value) != 0, error);
    int exponent;
    long double fraction = frexpl(fabsl(value), &exponent);
    size_t capacity = (size_t)(LDBL_MANT_DIG + (exponent < 0 ? -exponent : exponent) + 32) / 9u + 4u;
    uint32_t *limbs = calloc(capacity, sizeof(*limbs));
    char *digits = malloc(capacity * 9u + 1u);
    if (!limbs || !digits) {
        free(limbs);
        free(digits);
        return fx_failure(error, FMT_ERROR_MEMORY, "cannot allocate native real coefficient");
    }
    size_t count = 1u;
    for (int i = 0; i < LDBL_MANT_DIG; ++i) {
        fraction *= 2.0L;
        unsigned bit = fraction >= 1.0L;
        fraction -= bit;
        fx_multiply(limbs, &count, capacity, 2u, bit);
    }
    exponent -= LDBL_MANT_DIG;
    int scale = exponent < 0 ? -exponent : 0;
    for (int i = 0; i < (exponent < 0 ? -exponent : exponent); ++i)
        fx_multiply(limbs, &count, capacity, exponent < 0 ? 5u : 2u, 0u);
    size_t length = 0u;
    for (size_t i = count; i > 0u; --i) {
        char chunk[9];
        uint32_t limb = limbs[i - 1u];
        for (int j = 8; j >= 0; --j) {
            chunk[j] = (char)('0' + limb % 10u);
            limb /= 10u;
        }
        size_t first = 0u;
        if (i == count) {
            while (first < 8u && chunk[first] == '0')
                ++first;
        }
        memcpy(digits + length, chunk + first, 9u - first);
        length += 9u - first;
    }
    digits[length] = '\0';
    int point = (int)length - scale;
    while (length > 1u && digits[length - 1u] == '0')
        digits[--length] = '\0';
    fmt_options_t native = *options;
    if (native.precision < 0)
        native.precision = LDBL_DECIMAL_DIG;
    string_t *out = fmt_mask_decimal(&native, digits, point, signbit(value) != 0, error);
    free(digits);
    free(limbs);
    return out;
}
