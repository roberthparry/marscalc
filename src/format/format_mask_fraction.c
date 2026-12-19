/**
 * @file format_mask_fraction.c
 * @brief Exact continued-fraction rendering for numerical format masks.
 *
 * Uses GMP integers for convergents, denominator bounds, rounding and error comparisons. Decimal coefficients
 * become exact rationals; number adapters can pass existing rationals without a decimal round trip. Mixed and
 * improper masks retain their padding, fixed-denominator, scaling and section conventions. No number-module
 * state or calculator presentation policy is used. All scratch belongs to the current synchronous call.
 */
#include <stdlib.h>
#include <string.h>

#include "format-t.h"
#define MARS_SHARED_FORMAT_RATIONAL_INTERNAL_ACCESS
#include "format_rational_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_internal.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

/* Inspect the bounded compiled section list without exposing its representation to numerical adapters. */
bool fmt_mask_has_fraction(const fmt_options_t *options)
{
    if (options && options->mask)
        for (unsigned i = 0; i < options->mask->sections; ++i)
            if (!options->mask->section[i].date && options->mask->section[i].slash != SIZE_MAX)
                return true;
    return false;
}

void fmt_mask_decimal_ratio(mpq_ptr value, const char *digits, int point)
{
    mpz_set_str(mpq_numref(value), digits, 10);
    mpz_set_ui(mpq_denref(value), 1);
    long scale = (long)point - (long)strlen(digits);
    mpz_t power;
    mpz_init(power);
    mpz_ui_pow_ui(power, 10, (unsigned long)(scale < 0 ? -scale : scale));
    if (scale < 0)
        mpz_set(mpq_denref(value), power);
    else
        mpz_mul(mpq_numref(value), mpq_numref(value), power);
    mpq_canonicalize(value);
    mpz_clear(power);
}

int fmt_mask_ratio_compare(mpq_srcptr value, const fmt_mask_section_t *section)
{
    mpq_t threshold;
    mpq_init(threshold);
    fmt_mask_decimal_ratio(threshold, section->threshold, section->threshold_point);
    if (section->threshold_negative)
        mpq_neg(threshold, threshold);
    int result = mpq_cmp(value, threshold);
    mpq_clear(threshold);
    return result;
}

static void fx_best_fraction(mpq_srcptr value, mpz_srcptr limit, mpz_ptr top, mpz_ptr bottom)
{
    mpz_t n, d, a, remainder, p0, q0, p1, q1, p2, q2, k, left, right;
    mpz_inits(n, d, a, remainder, p0, q0, p1, q1, p2, q2, k, left, right, NULL);
    mpz_set(n, mpq_numref(value));
    mpz_set(d, mpq_denref(value));
    mpz_set_ui(q0, 1);
    mpz_set_ui(p1, 1);
    /* Euclidean division terminates exactly; the denominator bound stops earlier for an approximation. */
    while (mpz_sgn(d)) {
        mpz_fdiv_qr(a, remainder, n, d);
        mpz_mul(q2, a, q1);
        mpz_add(q2, q2, q0);
        if (mpz_cmp(q2, limit) > 0)
            break;
        mpz_mul(p2, a, p1);
        mpz_add(p2, p2, p0);
        mpz_swap(p0, p1);
        mpz_swap(p1, p2);
        mpz_swap(q0, q1);
        mpz_swap(q1, q2);
        mpz_swap(n, d);
        mpz_swap(d, remainder);
    }
    if (mpz_sgn(d)) {
        mpz_sub(k, limit, q0);
        mpz_fdiv_q(k, k, q1);
        mpz_mul(p2, k, p1);
        mpz_add(p2, p2, p0);
        mpz_mul(q2, k, q1);
        mpz_add(q2, q2, q0);
        /* Compare absolute errors by exact cross multiplication; retain the convergent on a tie. */
        mpz_mul(left, p2, mpq_denref(value));
        mpz_submul(left, mpq_numref(value), q2);
        mpz_abs(left, left);
        mpz_mul(left, left, q1);
        mpz_mul(right, p1, mpq_denref(value));
        mpz_submul(right, mpq_numref(value), q1);
        mpz_abs(right, right);
        mpz_mul(right, right, q2);
        if (mpz_sgn(q2) && mpz_cmp(left, right) < 0) {
            mpz_set(p1, p2);
            mpz_set(q1, q2);
        }
    }
    mpz_set(top, p1);
    mpz_set(bottom, q1);
    mpz_clears(n, d, a, remainder, p0, q0, p1, q1, p2, q2, k, left, right, NULL);
}

static bool fx_fraction_digits(string_t *out, mpz_srcptr value, const fmt_mask_t *plan, size_t first, size_t end)
{
    char *digits = malloc(mpz_sizeinbase(value, 10) + 2u);
    if (!digits)
        return false;
    mpz_get_str(digits, 10, value);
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
                               size_t first, size_t last, unsigned slots, mpz_srcptr whole, mpz_srcptr top,
                               mpz_srcptr bottom, fmt_mask_fill_t *fill)
{
    size_t slash = section->slash, end = section->first + section->count;
    for (size_t i = section->first; i < end; ++i) {
        const fmt_mask_token_t *token = &plan->tokens[i];
        if (i == first) {
            bool mandatory = false;
            for (size_t j = first; j < slash; ++j)
                mandatory |= (plan->tokens[j].flags & FX_REQUIRED) != 0;
            if (!mpz_sgn(top) && !mandatory) {
                for (size_t j = first; j < last; ++j) {
                    const fmt_mask_token_t *part = &plan->tokens[j];
                    if ((part->kind != FX_DIGIT || (part->flags & (FX_REQUIRED | FX_RESERVED))) &&
                        string_append_char(out, ' ') != 0)
                        return false;
                }
            } else {
                if (!fx_fraction_digits(out, top, plan, first, slash) || string_append_char(out, '/') != 0 ||
                    !fx_fraction_digits(out, bottom, plan, slash + 1u, slots ? last : slash + 1u))
                    return false;
            }
            i = last - 1u;
        } else if (token->kind == FX_DIGIT) {
            size_t next = i + 1u;
            while (next < first && plan->tokens[next].kind == FX_DIGIT)
                ++next;
            if ((mpz_sgn(whole) || (token->flags & FX_REQUIRED)) &&
                !fx_fraction_digits(out, whole, plan, i, next))
                return false;
            i = next - 1u;
        } else if (!fmt_mask_literal(out, plan, token, fill)) {
            return false;
        }
    }
    return true;
}

bool fmt_mask_fraction(string_t *out, const fmt_mask_t *plan, const fmt_mask_section_t *section,
                       mpq_srcptr value, fmt_error_t *error, fmt_mask_fill_t *fill)
{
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
    mpq_t fraction;
    mpq_init(fraction);
    mpq_set(fraction, value);
    mpz_t whole, top, bottom, limit, power, remainder;
    mpz_inits(whole, top, bottom, limit, power, remainder, NULL);
    unsigned slots = 0;
    while (last < end) {
        const fmt_mask_token_t *token = &plan->tokens[last];
        char ch = plan->code[token->start];
        if (token->kind == FX_DIGIT && !fixed) {
            ++slots;
        } else if ((token->kind == FX_LITERAL || token->kind == FX_DIGIT) && ch >= '0' && ch <= '9') {
            mpz_mul_ui(bottom, bottom, 10);
            mpz_add_ui(bottom, bottom, (unsigned)(ch - '0'));
        } else {
            break;
        }
        ++last;
    }
    bool ok = first < slash && last > slash + 1u && last - slash - 1u <= 10000u &&
              (slots || (fixed && mpz_sgn(bottom) > 0));
    if (!ok) {
        fmt_error_set(error, FMT_ERROR_RANGE, SIZE_MAX, SIZE_MAX,
                      "fractions require numerator and one through 10000 denominator places");
        goto done;
    }
    for (size_t i = section->first; i < first; ++i)
        mixed |= plan->tokens[i].kind == FX_DIGIT;
    int shift = section->shift;
    mpz_ui_pow_ui(power, 10, (unsigned long)(shift < 0 ? -shift : shift));
    mpz_mul(shift < 0 ? mpq_denref(fraction) : mpq_numref(fraction),
            shift < 0 ? mpq_denref(fraction) : mpq_numref(fraction), power);
    mpq_canonicalize(fraction);
    if (mixed) {
        mpz_fdiv_qr(whole, remainder, mpq_numref(fraction), mpq_denref(fraction));
        mpz_set(mpq_numref(fraction), remainder);
        mpq_canonicalize(fraction);
    }
    if (fixed) {
        mpz_mul(top, mpq_numref(fraction), bottom);
        mpz_fdiv_qr(top, remainder, top, mpq_denref(fraction));
        mpz_mul_2exp(remainder, remainder, 1);
        if (mpz_cmp(remainder, mpq_denref(fraction)) >= 0)
            mpz_add_ui(top, top, 1);
    } else {
        mpz_ui_pow_ui(limit, 10, slots);
        mpz_sub_ui(limit, limit, 1);
        fx_best_fraction(fraction, limit, top, bottom);
    }
    if (mixed && mpz_cmp(top, bottom) >= 0) {
        mpz_fdiv_qr(power, top, top, bottom);
        mpz_add(whole, whole, power);
    }
    ok = fx_fraction_render(out, plan, section, first, last, slots, whole, top, bottom, fill);
    if (!ok)
        fmt_error_set(error, FMT_ERROR_MEMORY, SIZE_MAX, SIZE_MAX, "cannot allocate fraction output");
done:
    mpz_clears(whole, top, bottom, limit, power, remainder, NULL);
    mpq_clear(fraction);
    return ok;
}

bool fmt_mask_fraction_stable(const fmt_mask_t *plan, const fmt_mask_section_t *section,
                              const char *first_digits, int first_point, const char *last_digits, int last_point)
{
    mpq_t first, last;
    mpq_inits(first, last, NULL);
    fmt_mask_decimal_ratio(first, first_digits, first_point);
    fmt_mask_decimal_ratio(last, last_digits, last_point);
    string_t *a = string_new(), *b = string_new();
    fmt_mask_fill_t fill_a = {0}, fill_b = {0};
    bool stable = a && b && fmt_mask_fraction(a, plan, section, first, NULL, &fill_a) &&
                  fmt_mask_fraction(b, plan, section, last, NULL, &fill_b) &&
                  !strcmp(string_c_str(a), string_c_str(b));
    string_free(a);
    string_free(b);
    mpq_clears(first, last, NULL);
    return stable;
}

/* Preserve the caller's canonical rational throughout mask selection and fraction rendering. */
string_t *fmt_mask_rational(const fmt_options_t *options, mpq_srcptr value, fmt_error_t *error)
{
    if (!options || !options->mask || !value || mpz_sgn(mpq_denref(value)) <= 0) {
        fmt_error_set(error, FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "mask requires a canonical rational input");
        return NULL;
    }
    long point = (long)mpz_sizeinbase(mpq_numref(value), 10) - (long)mpz_sizeinbase(mpq_denref(value), 10) + 1;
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
    mpz_t scaled, quotient, remainder;
    mpz_inits(scaled, quotient, remainder, NULL);
    mpz_ui_pow_ui(scaled, 10, (unsigned long)places);
    mpz_mul(scaled, scaled, mpq_numref(value));
    mpz_abs(scaled, scaled);
    mpz_tdiv_qr(quotient, remainder, scaled, mpq_denref(value));
    char *digits = malloc(mpz_sizeinbase(quotient, 10) + 4u);
    string_t *out = NULL;
    if (digits) {
        mpz_get_str(digits, 10, quotient);
        size_t length = strlen(digits);
        int decimal_point = (int)length - (int)places;
        if (mpz_sgn(remainder)) {
            digits[length] = '1';
            digits[length + 1u] = '\0';
        }
        out = fmt_mask_decimal_value(options, digits, decimal_point, mpq_sgn(value) < 0, value, error);
    } else {
        fmt_error_set(error, FMT_ERROR_MEMORY, SIZE_MAX, SIZE_MAX, "cannot allocate rational coefficient");
    }
    free(digits);
    mpz_clears(scaled, quotient, remainder, NULL);
    return out;
}

/* Preserve external numerical adapters' exact ratios without parsing a decimal approximation. */
string_t *fmt_mask_ratio_words(const fmt_options_t *options, const uint64_t *numerator, size_t numerator_count,
                               const uint64_t *denominator, size_t denominator_count, bool negative,
                               fmt_error_t *error)
{
    if (!options || !options->mask || (!numerator && numerator_count) || !denominator || !denominator_count ||
        numerator_count > SIZE_MAX / sizeof(*numerator) || denominator_count > SIZE_MAX / sizeof(*denominator)) {
        fmt_error_set(error, FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "mask requires readable integer ratio words");
        return NULL;
    }
    mpq_t value;
    mpq_init(value);
    mpz_import(mpq_numref(value), numerator_count, -1, sizeof(*numerator), 0, 0, numerator);
    mpz_import(mpq_denref(value), denominator_count, -1, sizeof(*denominator), 0, 0, denominator);
    string_t *result = NULL;
    if (!mpz_sgn(mpq_denref(value)))
        fmt_error_set(error, FMT_ERROR_ARGUMENT, SIZE_MAX, SIZE_MAX, "mask ratio denominator must be non-zero");
    else {
        if (negative)
            mpq_neg(value, value);
        mpq_canonicalize(value);
        result = fmt_mask_rational(options, value, error);
    }
    mpq_clear(value);
    return result;
}
