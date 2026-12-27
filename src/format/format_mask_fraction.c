/**
 * @file format_mask_fraction.c
 * @brief Exact continued-fraction rendering for numerical format masks.
 *
 * Native integer and rational arithmetic supplies convergents, denominator bounds, rounding and exact error
 * comparisons. Mixed and improper masks retain padding, fixed denominators, scaling and section conventions.
 * Every temporary belongs to this synchronous call; mathematical values and precision defaults are unchanged.
 */
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include "format-t.h"
#include "number-t.h"
#define MARS_SHARED_FORMAT_RATIONAL_INTERNAL_ACCESS
#include "format_rational_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

/* Inspect the bounded compiled section list without exporting its representation. */
bool fmt_mask_has_fraction(const fmt_options_t *options)
{
    if (options && options->mask)
        for (unsigned i = 0; i < options->mask->sections; ++i)
            if (!options->mask->section[i].date && options->mask->section[i].slash != SIZE_MAX)
                return true;
    return false;
}

/* Capture a decimal coefficient as an exact rational, independently of working precision. */
number_t fmt_mask_decimal_ratio(const char *digits, int point)
{
    number_t coefficient = num_create_from_string(digits);
    long scale = (long)point - (long)strlen(digits);
    if (scale < INT_MIN || scale > INT_MAX) {
        num_destroy(&coefficient);
        return (number_t){0};
    }
    number_t power = num_pow_int(NUM_TEN, (int)scale);
    number_t result = num_mul(coefficient, power);
    num_destroy(&coefficient);
    num_destroy(&power);
    return result;
}

int fmt_mask_ratio_compare(number_t value, const fmt_mask_section_t *section)
{
    NUM_SCOPE(scope);
    number_t threshold = fmt_mask_decimal_ratio(section->threshold, section->threshold_point);
    if (section->threshold_negative)
        threshold = num_neg(threshold);
    return num_cmp(value, threshold);
}

static bool fx_best_fraction(number_t value, number_t limit, number_t *top, number_t *bottom)
{
    NUM_SCOPE(scope);
    number_t n = {0}, d = {0};
    if (!num_get_fraction_parts(value, &n, &d))
        return false;
    number_t p0 = NUM_ZERO, q0 = NUM_ONE, p1 = NUM_ONE, q1 = NUM_ZERO;
    while (!num_is_zero(d)) {
        number_t a = {0}, remainder = {0};
        if (num_divmod_round(n, d, NUMBER_FLOOR, &a, &remainder))
            return false;
        number_t q2 = num_add(num_mul(a, q1), q0);
        if (!num_is_valid(q2))
            return false;
        if (num_gt(q2, limit))
            break;
        number_t p2 = num_add(num_mul(a, p1), p0);
        if (!num_is_valid(p2))
            return false;
        p0 = p1; p1 = p2;
        q0 = q1; q1 = q2;
        n = d; d = remainder;
    }
    if (!num_is_zero(d)) {
        number_t k = num_floor(num_div(num_sub(limit, q0), q1));
        number_t p2 = num_add(num_mul(k, p1), p0), q2 = num_add(num_mul(k, q1), q0);
        number_t original_n = {0}, original_d = {0};
        if (!num_get_fraction_parts(value, &original_n, &original_d))
            return false;
        number_t left = num_mul(num_abs(num_sub(num_mul(p2, original_d), num_mul(original_n, q2))), q1);
        number_t right = num_mul(num_abs(num_sub(num_mul(p1, original_d), num_mul(original_n, q1))), q2);
        if (!num_is_valid(left) || !num_is_valid(right))
            return false;
        if (!num_is_zero(q2) && num_lt(left, right)) {
            p1 = p2;
            q1 = q2;
        }
    }
    if (!num_is_valid(p1) || !num_is_valid(q1))
        return false;
    *top = num_scope_detach(num_clone(p1));
    *bottom = num_scope_detach(num_clone(q1));
    if (!num_is_valid(*top) || !num_is_valid(*bottom)) {
        num_destroy(top);
        num_destroy(bottom);
        return false;
    }
    return true;
}

static bool fx_fraction_digits(string_t *out, number_t value, const fmt_mask_t *plan, size_t first, size_t end)
{
    char *digits = num_to_c_string(value);
    if (!digits)
        return false;
    size_t count = strlen(digits), slots = end - first;
    bool ok = true;
    for (size_t i = count; ok && i < slots; ++i) {
        unsigned flags = plan->tokens[first + slots - i - 1u].flags;
        if (flags & (FX_REQUIRED | FX_RESERVED))
            ok = string_append_char(out, flags & FX_RESERVED ? ' ' : '0') == 0;
    }
    ok = ok && string_append_cstr(out, digits) == 0;
    free(digits);
    return ok;
}

static bool fx_fraction_render(string_t *out, const fmt_mask_t *plan, const fmt_mask_section_t *section,
                               size_t first, size_t last, unsigned slots, number_t whole, number_t top,
                               number_t bottom, fmt_mask_fill_t *fill)
{
    size_t slash = section->slash, end = section->first + section->count;
    for (size_t i = section->first; i < end; ++i) {
        const fmt_mask_token_t *token = &plan->tokens[i];
        if (i == first) {
            bool mandatory = false;
            for (size_t j = first; j < slash; ++j)
                mandatory |= (plan->tokens[j].flags & FX_REQUIRED) != 0;
            if (num_is_zero(top) && !mandatory) {
                for (size_t j = first; j < last; ++j) {
                    const fmt_mask_token_t *part = &plan->tokens[j];
                    if ((part->kind != FX_DIGIT || (part->flags & (FX_REQUIRED | FX_RESERVED))) &&
                        string_append_char(out, ' ') != 0)
                        return false;
                }
            } else if (!fx_fraction_digits(out, top, plan, first, slash) || string_append_char(out, '/') != 0 ||
                       !fx_fraction_digits(out, bottom, plan, slash + 1u, slots ? last : slash + 1u)) {
                return false;
            }
            i = last - 1u;
        } else if (token->kind == FX_DIGIT) {
            size_t whole_end = i;
            while (whole_end < first && plan->tokens[whole_end].kind == FX_DIGIT)
                ++whole_end;
            if ((!num_is_zero(whole) || (token->flags & FX_REQUIRED)) &&
                !fx_fraction_digits(out, whole, plan, i, whole_end))
                return false;
            i = whole_end - 1u;
        } else if (!fmt_mask_literal(out, plan, token, fill)) {
            return false;
        }
    }
    return true;
}

bool fmt_mask_fraction(string_t *out, const fmt_mask_t *plan, const fmt_mask_section_t *section,
                       number_t value, fmt_error_t *error, fmt_mask_fill_t *fill)
{
    NUM_SCOPE(scope);
    size_t slash = section->slash, end = section->first + section->count;
    size_t first = slash, last = slash + 1u;
    while (first > section->first && plan->tokens[first - 1u].kind == FX_DIGIT)
        --first;
    bool fixed = false, mixed = false;
    for (size_t i = last; i < end; ++i) {
        const fmt_mask_token_t *token = &plan->tokens[i];
        char ch = plan->code[token->start];
        if (token->kind != FX_DIGIT && !(token->kind == FX_LITERAL && ch >= '1' && ch <= '9'))
            break;
        fixed |= ch >= '1' && ch <= '9';
    }
    number_t whole = NUM_ZERO, top = {0}, bottom = NUM_ZERO;
    unsigned slots = 0;
    while (last < end) {
        const fmt_mask_token_t *token = &plan->tokens[last];
        char ch = plan->code[token->start];
        if (token->kind == FX_DIGIT && !fixed)
            ++slots;
        else if ((token->kind == FX_LITERAL || token->kind == FX_DIGIT) && ch >= '0' && ch <= '9')
            bottom = num_add_long(num_mul_long(bottom, 10), ch - '0');
        else
            break;
        ++last;
    }
    if (!(first < slash && last > slash + 1u && last - slash - 1u <= 10000u &&
          (slots || (fixed && num_sign(bottom) > 0)))) {
        fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, SIZE_MAX,
                      "fractions require numerator and one through 10000 denominator places");
        return false;
    }
    for (size_t i = section->first; i < first; ++i)
        mixed |= plan->tokens[i].kind == FX_DIGIT;
    number_t fraction = num_mul(value, num_pow_int(NUM_TEN, section->shift));
    if (mixed) {
        whole = num_floor(fraction);
        fraction = num_sub(fraction, whole);
    }
    if (fixed) {
        top = num_floor(num_add(num_mul(fraction, bottom), NUM_HALF));
    } else {
        number_t limit = num_sub(num_pow_int(NUM_TEN, (int)slots), NUM_ONE);
        if (!fx_best_fraction(fraction, limit, &top, &bottom))
            return false;
    }
    if (mixed && num_ge(top, bottom)) {
        number_t quotient = {0}, remainder = {0};
        if (num_divmod_round(top, bottom, NUMBER_FLOOR, &quotient, &remainder)) {
            if (!fixed) { num_destroy(&top); num_destroy(&bottom); }
            return false;
        }
        whole = num_add(whole, quotient);
        if (!fixed)
            num_destroy(&top);
        top = fixed ? remainder : num_scope_detach(remainder);
    }
    bool ok = num_is_valid(fraction) && num_is_valid(whole) && num_is_valid(top) && num_is_valid(bottom) &&
              fx_fraction_render(out, plan, section, first, last, slots, whole, top, bottom, fill);
    if (!fixed) { num_destroy(&top); num_destroy(&bottom); }
    if (!ok)
        fmt_error_set(error, FMT_ERROR_MEMORY, SIZE_MAX, SIZE_MAX, "cannot allocate fraction output");
    return ok;
}

bool fmt_mask_fraction_stable(const fmt_mask_t *plan, const fmt_mask_section_t *section,
                              const char *first_digits, int first_point, const char *last_digits, int last_point)
{
    NUM_SCOPE(scope);
    number_t first = fmt_mask_decimal_ratio(first_digits, first_point);
    number_t last = fmt_mask_decimal_ratio(last_digits, last_point);
    string_t *a = string_new(), *b = string_new();
    fmt_mask_fill_t fill_a = {0}, fill_b = {0};
    bool stable = a && b && fmt_mask_fraction(a, plan, section, first, NULL, &fill_a) &&
                  fmt_mask_fraction(b, plan, section, last, NULL, &fill_b) &&
                  !strcmp(string_c_str(a), string_c_str(b));
    string_free(a);
    string_free(b);
    return stable;
}

/* Keep exact ratios throughout section selection and fraction rendering. */
string_t *fmt_mask_rational(const fmt_options_t *options, number_t value, fmt_error_t *error)
{
    NUM_SCOPE(scope);
    number_t n = {0}, d = {0};
    if (!options || !options->mask || !num_is_finite(value) || !num_is_real(value) ||
        !num_get_fraction_parts(value, &n, &d)) {
        fmt_error_set(error, FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "mask requires a canonical rational input");
        return NULL;
    }
    number_t magnitude = num_abs(n);
    char *a = num_to_c_string(magnitude), *b = num_to_c_string(d);
    if (!a || !b) { free(a); free(b); return NULL; }
    long point = (long)strlen(a) - (long)strlen(b) + 1;
    free(a); free(b);
    size_t budget = fmt_mask_precision(options);
    if (!budget) {
        if (error) *error = *fmt_last_error();
        return NULL;
    }
    size_t places = budget + (point < 0 ? (size_t)-point : 0u);
    if (places > 100000u || point > 100000 || point < -100000) {
        fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, SIZE_MAX, "rational coefficient exceeds the supported range");
        return NULL;
    }
    number_t scaled = num_mul(num_pow_int(NUM_TEN, (int)places), magnitude), quotient = {0}, remainder = {0};
    if (num_divmod_round(scaled, d, NUMBER_TRUNCATE, &quotient, &remainder))
        return NULL;
    char *digits = num_to_c_string(quotient);
    string_t *coefficient = digits ? string_new_with(digits) : NULL;
    free(digits);
    if (!coefficient)
        return NULL;
    int decimal_point = (int)string_byte_length(coefficient) - (int)places;
    bool ok = num_is_zero(remainder) || !string_append_char(coefficient, '1');
    string_t *out = ok ? fmt_mask_decimal_value(options, string_c_str(coefficient), decimal_point,
                                                num_sign(value) < 0, &value, error) : NULL;
    string_free(coefficient);
    return out;
}

static number_t fx_import_words(const uint64_t *words, size_t count, bool negative)
{
    if (count > SIZE_MAX / 8)
        return (number_t){0};
    size_t bytes = count * 8;
    unsigned char *wire = malloc(bytes ? bytes : 1);
    if (!wire)
        return (number_t){0};
    for (size_t i = 0; i < bytes; ++i)
        wire[bytes - i - 1] = (unsigned char)(words[i / 8] >> ((i % 8) * 8));
    number_t value = num_create_from_bytes(wire, bytes, negative);
    free(wire);
    return value;
}

/* Capture borrowed magnitude words without introducing an external numerical dependency. */
string_t *fmt_mask_ratio_words(const fmt_options_t *options, const uint64_t *numerator, size_t numerator_count,
                               const uint64_t *denominator, size_t denominator_count, bool negative,
                               fmt_error_t *error)
{
    NUM_SCOPE(scope);
    if (!options || !options->mask || (!numerator && numerator_count) || !denominator || !denominator_count ||
        numerator_count > SIZE_MAX / sizeof(*numerator) || denominator_count > SIZE_MAX / sizeof(*denominator)) {
        fmt_error_set(error, FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "mask requires readable integer ratio words");
        return NULL;
    }
    number_t n = fx_import_words(numerator, numerator_count, negative);
    number_t d = fx_import_words(denominator, denominator_count, false);
    if (!num_is_valid(n) || !num_is_valid(d) || num_is_zero(d)) {
        fmt_error_set(error, FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "mask ratio denominator must be non-zero");
        return NULL;
    }
    if (num_is_zero(n))
        return fmt_mask_decimal(options, "0", 1, negative, error);
    return fmt_mask_rational(options, num_div(n, d), error);
}
