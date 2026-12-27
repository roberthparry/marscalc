/**
 * @file number_fraction_format.c
 * @brief Bounded native rational reconstruction for explicit fraction presentation.
 *
 * Exact values retain their complete numerator and denominator. Inexact values require either a repeated
 * decimal suffix or a strongly separated continued-fraction convergent, checked against every stored bit.
 * Fraction text alone changes; no operand, replay source, default precision or stored numerical value changes.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include "computation-t.h"
#include "number-t.h"
#include "string-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "number_format_internal.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    number_t numerator;
    number_t denominator;
    number_t tolerance_numerator;
    number_t tolerance_denominator;
    number_t bound;
} fraction_check_t;

static bool checkpoint(size_t work)
{
    computation_t *control = computation_current();
    return !control || computation_checkpoint(control, work);
}

static bool fraction_allowed(number_t candidate, const fraction_check_t *check)
{
    NUM_SCOPE(scope);
    number_t n = {0}, d = {0};
    if (!number_real_fraction_parts(candidate, &n, &d) || !num_lt(d, check->bound))
        return false;
    if (num_lt(d, num_create_from_long(10000)))
        return true;
    number_t rest = {0}, remaining = {0};
    size_t twos, fives;
    if (num_remove_factor(d, NUM_TWO, &rest, &twos) ||
        num_remove_factor(rest, num_create_from_long(5), &remaining, &fives))
        return false;
    return !twos || !fives || !num_is_one(remaining);
}

static bool fraction_matches(number_t candidate, const fraction_check_t *check, bool require_margin)
{
    NUM_SCOPE(scope);
    number_t n = {0}, d = {0};
    if (!number_real_fraction_parts(candidate, &n, &d))
        return false;
    number_t difference = num_abs(num_sub(num_mul(check->numerator, d), num_mul(check->denominator, n)));
    number_t left = num_mul_long(num_mul(difference, check->tolerance_denominator), 65536);
    number_t right = num_mul_long(num_mul(num_mul(check->denominator, d), check->tolerance_numerator), 65537);
    if (!num_is_valid(left) || !num_is_valid(right) || num_gt(left, right))
        return false;
    if (!require_margin)
        return true;
    number_t margin = num_mul_long(num_mul(difference, d), 1000000);
    return num_is_valid(margin) && num_le(margin, check->denominator);
}

static number_t fraction_repetition(char *text, long exponent, bool negative, const fraction_check_t *check)
{
    size_t count = strlen(text), trailing_zeroes = 0;
    while (trailing_zeroes < count && text[count - trailing_zeroes - 1] == '0')
        ++trailing_zeroes;
    size_t *matches = count <= SIZE_MAX / sizeof(*matches) ? calloc(count, sizeof(*matches)) : NULL;
    number_t result = {0};
    if (!matches || count < 6)
        goto done;
    size_t left = 0, right = 0;
    for (size_t i = 1; i < count; ++i) {
        if (!(i % 1024) && !checkpoint(0))
            goto done;
        if (i < right)
            matches[i] = matches[i - left] < right - i ? matches[i - left] : right - i;
        while (i + matches[i] < count && text[count - 1 - matches[i]] == text[count - 1 - i - matches[i]])
            ++matches[i];
        if (i + matches[i] > right) { left = i; right = i + matches[i]; }
    }
    for (size_t period = 1; period < count; ++period) {
        if (!(period % 1024) && !checkpoint(0))
            goto done;
        if (matches[period] < 6 || period <= trailing_zeroes)
            continue;
        NUM_SCOPE(scope);
        size_t prefix = count - period - matches[period];
        char saved = text[prefix + period];
        text[prefix + period] = '\0';
        number_t numerator = num_create_from_base(text, 10);
        text[prefix + period] = saved;
        number_t initial = NUM_ZERO;
        if (prefix) {
            saved = text[prefix]; text[prefix] = '\0';
            initial = num_create_from_base(text, 10);
            text[prefix] = saved;
        }
        numerator = num_sub(numerator, initial);
        number_t denominator = num_sub(num_pow_int(NUM_TEN, (int)period), NUM_ONE);
        long scale = exponent - (long)prefix;
        if (scale < INT_MIN || scale > INT_MAX)
            continue;
        number_t candidate = num_mul(num_div(numerator, denominator), num_pow_int(NUM_TEN, (int)scale));
        if (negative)
            candidate = num_neg(candidate);
        if (num_is_valid(candidate) && fraction_allowed(candidate, check) && fraction_matches(candidate, check, false)) {
            result = number_scope_result(&scope, candidate);
            break;
        }
    }
done:
    free(matches);
    return result;
}

static number_t fraction_convergents(const fraction_check_t *check)
{
    NUM_SCOPE(scope);
    number_t n = num_abs(check->numerator), d = num_clone(check->denominator);
    number_t previous_top = NUM_ZERO, top = NUM_ONE, previous_bottom = NUM_ONE, bottom = NUM_ZERO;
    for (unsigned i = 0; i < 8192 && !num_is_zero(d); ++i) {
        if (!checkpoint(1))
            break;
        number_t quotient = {0}, remainder = {0};
        if (num_divmod_round(n, d, NUMBER_FLOOR, &quotient, &remainder))
            break;
        number_t product = num_mul(quotient, bottom), next_bottom = num_add(product, previous_bottom);
        num_destroy(&product);
        if (!num_is_valid(next_bottom) || !num_lt(next_bottom, check->bound))
            break;
        product = num_mul(quotient, top);
        number_t next_top = num_add(product, previous_top);
        num_destroy(&product);
        number_t candidate = num_div(next_top, next_bottom);
        if (num_sign(check->numerator) < 0) {
            number_t signed_candidate = num_neg(candidate);
            num_destroy(&candidate);
            candidate = signed_candidate;
        }
        if (num_is_valid(candidate) && fraction_allowed(candidate, check) && fraction_matches(candidate, check, true))
            return number_scope_result(&scope, candidate);
        num_destroy(&candidate);
        num_destroy(&quotient);
        num_destroy(&n); n = d; d = remainder;
        num_destroy(&previous_top); previous_top = top; top = next_top;
        num_destroy(&previous_bottom); previous_bottom = bottom; bottom = next_bottom;
    }
    return (number_t){0};
}

static string_t *fraction_render(number_t value, bool mixed)
{
    NUM_SCOPE(scope);
    if (!mixed || num_is_integer(value))
        return num_to_string(value);
    number_t n = {0}, d = {0};
    if (!number_real_fraction_parts(value, &n, &d))
        return NULL;
    number_t magnitude = num_abs(n), whole = {0}, remainder = {0};
    if (num_divmod_round(magnitude, d, NUMBER_TRUNCATE, &whole, &remainder))
        return NULL;
    if (num_is_zero(whole))
        return num_to_string(value);
    number_t signed_whole = num_sign(value) < 0 ? num_neg(whole) : num_clone(whole);
    string_t *out = num_to_string(signed_whole);
    string_t *part = num_to_string(num_div(remainder, d));
    if (!out || !part || (!num_is_zero(remainder) && string_append_string(out, part))) {
        string_free(out);
        out = NULL;
    }
    string_free(part);
    return out;
}

static char *fraction_decimal(number_t value, unsigned digits, long *exponent)
{
    numr_t real = num_real_borrow(value);
    const numf_t *point = numr_float_borrow(&real);
    char *text = point ? num_float_format_text(point, (int)digits - 1, true) : NULL;
    char *marker = text ? strchr(text, 'E') : NULL;
    if (!marker) { free(text); return NULL; }
    char *end = NULL;
    errno = 0;
    long power = strtol(marker + 1, &end, 10);
    if (errno || !end || *end || power == LONG_MAX) { free(text); return NULL; }
    *exponent = power + 1;
    *marker = '\0';
    char *out = text;
    for (const char *at = text; *at; ++at)
        if (*at >= '0' && *at <= '9')
            *out++ = *at;
    *out = '\0';
    return text;
}

/* Return text only after exact reconstruction or full-precision independent candidate checks. */
string_t *numi_format_fraction_text(number_t value, unsigned precision, unsigned digits, bool mixed)
{
    NUM_SCOPE(scope);
    if (precision < 53 || precision > 262144 || digits < 17 || digits > 78914 ||
        !num_is_finite(value) || !num_is_real(value))
        return NULL;
    if (num_is_exact(value))
        return fraction_render(value, mixed);
    if (!checkpoint(0))
        return NULL;
    number_t converted = num_as_inexact_real_prec(value, precision + 32);
    if (!num_is_finite(converted))
        return NULL;
    numr_t real = num_real_borrow(converted);
    if (num_is_zero(converted))
        return string_new_with(numr_signbit(&real) ? "-0" : "0");
    long binary_exponent = num_get_exponent2(converted);
    if (binary_exponent > (long)precision || binary_exponent < -(long)precision)
        return NULL;
    long exponent;
    char *buffer = fraction_decimal(converted, digits, &exponent);
    if (!buffer)
        return NULL;
    fraction_check_t check = {0};
    number_t tolerance = num_pow_int(NUM_TEN, (int)(exponent - (long)digits));
    bool ok = number_real_fraction_parts(converted, &check.numerator, &check.denominator) &&
              number_real_fraction_parts(tolerance, &check.tolerance_numerator, &check.tolerance_denominator);
    check.bound = num_pow_int(NUM_TEN, (int)(2 * digits / 3));
    number_t candidate = ok ? fraction_repetition(buffer, exponent, numr_signbit(&real), &check) : (number_t){0};
    if (ok && !num_is_valid(candidate) && checkpoint(0)) {
        int scale = (int)((long)digits - exponent);
        /* Truncate the exact stored ratio, rather than rounding a new floating multiplication. */
        number_t magnitude = num_abs(num_div(check.numerator, check.denominator));
        number_t truncated = num_floor(num_mul(magnitude, num_pow_int(NUM_TEN, scale)));
        char *text = num_to_c_string(truncated);
        if (text) {
            long truncated_exponent = (long)strlen(text) - scale;
            candidate = fraction_repetition(text, truncated_exponent, numr_signbit(&real), &check);
            free(text);
        }
    }
    if (ok && !num_is_valid(candidate) && checkpoint(0))
        candidate = fraction_convergents(&check);
    free(buffer);
    return num_is_valid(candidate) && checkpoint(0) ? fraction_render(candidate, mixed) : NULL;
}
