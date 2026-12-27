/**
 * @file number_numeric_text.c
 * @brief Exact decimal literal capture and round-trip text for finite and complex Number values.
 *
 * Decimal parsing builds an exact coefficient and power of ten before one binary rounding. Binary64
 * conversion borrows the original dyadic and encodes nearest-even normal/subnormal results directly,
 * independently of the host rounding direction. Decimal
 * rendering compares integer ratios and rounds to nearest-even without converting through binary64.
 * Exponent-sized integer workspace is currently required by decimal conversion; allocation/range failures
 * are reported rather than silently shortening the selected precision.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

/* Recover the stored dyadic exactly for integer-ratio consumers. */
bool num_float_ratio(number_t value, number_t *numerator, number_t *denominator)
{
    numf_view_t v;
    if (!numerator || !denominator || numerator == denominator ||
        !num_is_valid(value) || num_backend_of(&value)->kind != NUMBER_FLOAT ||
        !numf_borrow(num_payload(&value), &v)) {
        errno = EINVAL;
        return false;
    }
    number_t n = num_integer_from_words(v.words, v.count, v.negative);
    number_t d = num_create_from_long(1), shifted = {0};
    if (v.count && v.scale) {
        if (v.scale == INT64_MIN) {
            errno = EOVERFLOW;
        } else {
            shifted = number_shl_floor(v.scale > 0 ? n : d, v.scale > 0 ? v.scale : -v.scale);
            if (!num_is_valid(shifted))
                goto failed;
            if (num_is_valid(shifted)) {
                number_t *target = v.scale > 0 ? &n : &d;
                num_destroy(target);
                *target = shifted;
                shifted = (number_t){0};
            }
        }
        if (v.scale == INT64_MIN)
            goto failed;
    }
    if (!num_is_valid(n) || !num_is_valid(d))
        goto failed;
    num_destroy(numerator);
    num_destroy(denominator);
    *numerator = n;
    *denominator = d;
    return true;
failed:
    num_destroy(&n);
    num_destroy(&d);
    num_destroy(&shifted);
    return false;
}

/* Internal numerical algorithms can inspect a captured dyadic without broadening the public exact-only API. */
bool number_real_fraction_parts(number_t value, number_t *numerator, number_t *denominator)
{
    const number_backend_t *backend = num_backend_of(&value);
    return backend && backend->kind == NUMBER_FLOAT ? num_float_ratio(value, numerator, denominator) :
                                                       num_get_fraction_parts(value, numerator, denominator);
}

/* The lexical distinction between integer and decimal literals does not discard entered digits. */
number_t num_float_from_string(const char *text)
{
    if (!text) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t length = strlen(text);
    char *digits = malloc(length + 2);
    if (!digits)
        return (number_t){0};
    const char *at = text;
    size_t used = 0, fraction = 0;
    bool negative = *at == '-', point = false, any = false;
    if (*at == '+' || *at == '-')
        digits[used++] = *at++;
    while (*at) {
        if (*at >= '0' && *at <= '9') {
            digits[used++] = *at++;
            fraction += point;
            any = true;
        } else if (*at == '.' && !point) {
            point = true;
            ++at;
        } else
            break;
    }
    digits[used] = '\0';
    long exponent = 0;
    bool exponent_overflow = false;
    if (any && (*at == 'e' || *at == 'E')) {
        char *end = NULL;
        errno = 0;
        const char *start = at + 1;
        exponent = strtol(start, &end, 10);
        exponent_overflow = errno == ERANGE;
        if ((errno && !exponent_overflow) || end == start)
            any = false;
        at = end ? end : start;
    }
    __int128 scale = (__int128)exponent - fraction;
    number_t n = {0}, factor = {0}, result = {0};
    if (!any || *at) {
        errno = EINVAL;
        goto done;
    }
    n = num_primitive_from_string(digits);
    if (num_is_valid(n) && (exponent_overflow || scale < -INT_MAX || scale > INT_MAX)) {
        /* A complete exponent outside the parser's representable range has an endpoint value;
         * malformed trailing input must still fail before this bounded classification. */
        bool zero = num_is_zero(n) || exponent < 0;
        result = num_float_publish(zero ? numf_from_words(NULL, 0, 0, negative, num_get_default_prec_bits()) :
            numf_special(NUMF_CLASS_INFINITY, negative, num_get_default_prec_bits()));
        goto done;
    }
    factor = num_pow10(scale < 0 ? -(int)scale : (int)scale);
    if (num_is_valid(n) && num_is_valid(factor)) {
        number_t coefficient = scale > 0 ? num_mul(n, factor) : num_clone(n);
        numf_t *floating = NULL;
        if (num_is_valid(coefficient)) {
            if (scale < 0)
                floating = numf_from_fraction(coefficient, factor, num_get_default_prec_bits());
            else {
                number_t one = num_create_from_long(1);
                floating = numf_from_fraction(coefficient, one, num_get_default_prec_bits());
                num_destroy(&one);
            }
        }
        if (floating && num_is_zero(coefficient) && negative) {
            numf_t *signed_zero = numf_scaled(floating, 0, true, numf_precision(floating));
            numf_free(floating);
            floating = signed_zero;
        }
        result = num_float_publish(floating);
        num_destroy(&coefficient);
    }
done:
    free(digits);
    num_destroy(&n);
    num_destroy(&factor);
    return result;
}

static bool decimal_scale(number_t n, number_t d, int scale, number_t *a, number_t *b)
{
    unsigned magnitude = scale < 0 ? 0u - (unsigned)scale : (unsigned)scale;
    number_integer_view_t view;
    if (magnitude >= 64 && num_integer_borrow(scale < 0 ? &n : &d, &view) && view.count) {
        size_t first = 0;
        while (first < view.count && !view.words[first]) ++first;
        size_t zeros = first < view.count ? first * 64 + (unsigned)__builtin_ctzll(view.words[first]) : 0;
        if (zeros >= 64) {
            size_t cancelled = zeros < magnitude ? zeros : magnitude;
            number_t five = num_create_from_long(5), power = num_pow_int(five, magnitude);
            number_t shifted = number_shr_floor(scale < 0 ? n : d, (long)cancelled);
            number_t product = num_mul(scale < 0 ? d : n, power);
            number_t factor = magnitude == cancelled ? num_clone(product) :
                               number_shl_floor(product, (long)(magnitude - cancelled));
            *a = scale < 0 ? shifted : factor;
            *b = scale < 0 ? factor : shifted;
            num_destroy(&five); num_destroy(&power); num_destroy(&product);
            return num_is_valid(*a) && num_is_valid(*b);
        }
    }
    number_t power = num_pow10(scale < 0 ? -scale : scale);
    *a = scale >= 0 ? num_mul(n, power) : num_clone(n);
    *b = scale < 0 ? num_mul(d, power) : num_clone(d);
    num_destroy(&power);
    return num_is_valid(*a) && num_is_valid(*b);
}

static char *zero_decimal_text(bool negative, int digits, bool scientific, bool roundtrip)
{
    static const char *const spelling[2][2] = {
        [0] = {"0", "-0"},
        [1] = {"0.0", "-0.0"},
    };
    if (!scientific) return strdup(spelling[roundtrip][negative]);
    char *zero = malloc((size_t)digits + 8);
    if (!zero) return NULL;
    size_t used = 0;
    if (negative) zero[used++] = '-';
    zero[used++] = '0';
    if (digits > 1) {
        zero[used++] = '.';
        memset(zero + used, '0', (size_t)digits - 1); used += (size_t)digits - 1;
    }
    memcpy(zero + used, "E+00", 5);
    return zero;
}

/* Consume two exact integer owners, retaining decimal halfway decisions before formatting. */
static char *ratio_decimal_text(number_t n, number_t d, size_t bits, int precision,
                                bool scientific, bool roundtrip, bool negative)
{
    number_t a = {0}, b = {0}, q = num_new(), r = num_new();
    char *coefficient = NULL, *result = NULL;
    long double available = (long double)bits * 0.301029995663981195213738894724493027L;
    long double digits_wide = roundtrip ? ceill(available) + 1 : precision >= 0 ? precision : floorl(available);
    if (scientific) ++digits_wide;
    if (digits_wide < 1) digits_wide = 1;
    if (digits_wide > INT_MAX - 2) { errno = EOVERFLOW; goto done; }
    int digits = (int)digits_wide;
    if (num_is_zero(n)) {
        result = zero_decimal_text(negative, digits, scientific, roundtrip);
        goto done;
    }
    if (num_sign(n) < 0) {
        number_t magnitude = num_abs(n);
        num_destroy(&n);
        n = magnitude;
        if (!num_is_valid(n)) goto done;
    }
    long double decimal_top = ((long double)num_bit_length(n) - (long double)num_bit_length(d)) *
                             0.301029995663981195213738894724493027L;
    if (decimal_top < -INT_MAX + 2 || decimal_top > INT_MAX - 2 || digits_wide > INT_MAX - 2) {
        errno = EOVERFLOW;
        goto done;
    }
    int exponent = (int)floorl(decimal_top);
    __int128 scaling = (__int128)digits + 1 - exponent;
    if (scaling < -INT_MAX || scaling > INT_MAX) { errno = EOVERFLOW; goto done; }
    /* The binary-length estimate differs by at most one decimal place. Two extra decimal digits
     * retain the exact halfway decision until the coefficient length settles that estimate. */
    if (!decimal_scale(n, d, (int)scaling, &a, &b) || num_divmod(a, b, &q, &r) != 0) goto done;
    coefficient = num_to_c_string(q);
    if (!coefficient)
        goto done;
    size_t count = strlen(coefficient);
    if (count <= (size_t)digits || count > (size_t)digits + 4) { errno = ERANGE; goto done; }
    exponent += (int)(count - (size_t)digits) - 2;
    bool following = !num_is_zero(r);
    for (size_t i = (size_t)digits + 1; i < count; ++i) following |= coefficient[i] != '0';
    bool up = coefficient[digits] > '5' || (coefficient[digits] == '5' &&
              (following || ((coefficient[digits - 1] - '0') & 1)));
    count = (size_t)digits;
    coefficient[count] = '\0';
    if (up) {
        size_t i = count;
        while (i && coefficient[i - 1] == '9') coefficient[--i] = '0';
        if (i) ++coefficient[i - 1];
        else { coefficient[0] = '1'; ++exponent; }
    }
    while (!scientific && count > 1 && coefficient[count - 1] == '0')
        coefficient[--count] = '\0';
    result = malloc((size_t)digits + 64);
    if (!result)
        goto done;
    size_t used = 0;
    if (negative)
        result[used++] = '-';
    if (!scientific && exponent >= -4 && exponent < digits) {
        if (exponent < 0) {
            result[used++] = '0';
            result[used++] = '.';
            for (int i = -1; i > exponent; --i)
                result[used++] = '0';
            memcpy(result + used, coefficient, count);
            used += count;
        } else {
            for (int i = 0; i <= exponent; ++i)
                result[used++] = (size_t)i < count ? coefficient[i] : '0';
            size_t start = (size_t)exponent + 1;
            if (roundtrip || start < count) result[used++] = '.';
            if (start < count) {
                memcpy(result + used, coefficient + start, count - start);
                used += count - start;
            } else if (roundtrip)
                result[used++] = '0';
        }
        result[used] = '\0';
    } else {
        result[used++] = coefficient[0];
        if (scientific) {
            if (digits > 1) result[used++] = '.';
            for (int i = 1; i < digits; ++i) result[used++] = (size_t)i < count ? coefficient[i] : '0';
        } else if (count > 1) {
            result[used++] = '.';
            memcpy(result + used, coefficient + 1, count - 1);
            used += count - 1;
        } else if (roundtrip) {
            result[used++] = '.';
            result[used++] = '0';
        }
        snprintf(result + used, 32, scientific ? "E%+03d" : roundtrip ? "e%+d" : "e%+03d", exponent);
    }
done:
    free(coefficient);
    num_destroy(&n);
    num_destroy(&d);
    num_destroy(&a);
    num_destroy(&b);
    num_destroy(&q);
    num_destroy(&r);
    return result;
}

static char *float_decimal_text(const numf_t *value, int precision, bool scientific, bool roundtrip)
{
    numf_view_t view;
    if (!numf_borrow(value, &view)) return NULL;
    number_t borrowed = num_wrap((void *)value, &number_numf_backend), n = {0}, d = {0};
    if (!num_float_ratio(borrowed, &n, &d)) return NULL;
    return ratio_decimal_text(n, d, view.precision, precision, scientific, roundtrip, view.negative);
}

static char *special_text(const numf_t *value, bool uppercase)
{
    static const char *const spellings[2][3] = {
        [0] = {"nan", "inf", "-inf"},
        [1] = {"NAN", "INF", "-INF"},
    };
    unsigned kind = numf_classification(value) == NUMF_CLASS_NAN ? 0 : numf_signbit(value) ? 2 : 1;
    const char *text = spellings[uppercase][kind];
    size_t length = strlen(text) + 1;
    char *result = malloc(length);
    if (result) memcpy(result, text, length);
    return result;
}

/* Preserve the established round-trip spelling independently of human presentation precision. */
char *num_float_text(const numf_t *value)
{
    if (value && numf_classification(value) != NUMF_CLASS_FINITE) return special_text(value, false);
    return float_decimal_text(value, -1, false, true);
}

/* Render one fixed finite point with exact decimal nearest-even rounding and no host conversion. */
char *num_float_format_text(const numf_t *value, int precision, bool scientific)
{
    if (value && numf_classification(value) != NUMF_CLASS_FINITE) return special_text(value, scientific);
    return float_decimal_text(value, precision, scientific, false);
}

/* Scientific complex components retain exact rational halfway cases instead of approximating them in binary. */
char *num_exact_format_text(number_t value, size_t bits, int precision, bool scientific)
{
    number_t n = {0}, d = {0};
    if (!num_get_fraction_parts(value, &n, &d)) return NULL;
    return ratio_decimal_text(n, d, bits, precision, scientific, false, num_sign(value) < 0);
}

static char *real_text(const numr_t *value)
{
    numr_t copy = numr_clone(value);
    if (!numr_kind(&copy))
        return NULL;
    number_t public = num_real_export(&copy);
    char *text = num_to_c_string(public);
    num_destroy(&public);
    return text;
}

char *num_complex_text(const numc_t *value)
{
    char *a = real_text(numc_component(value, NUMC_REAL));
    char *b = real_text(numc_component(value, NUMC_IMAGINARY));
    char *result = NULL;
    if (a && b) {
        size_t length = strlen(a) + strlen(b) + 5;
        result = malloc(length);
        if (result)
            snprintf(result, length, "%s %c %si", a, *b == '-' ? '-' : '+', b + (*b == '-'));
    }
    free(a);
    free(b);
    return result;
}

/* Borrow original real storage; conversion never allocates or rounds an intermediate finite owner. */
double num_numeric_double(number_t value)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend) { errno = EINVAL; return NAN; }
    if (backend->kind == NUMBER_COMPLEX) {
        const numc_t *complex = num_payload(&value);
        if (!numc_is_real(complex)) { errno = EDOM; return NAN; }
        return num_to_double(numr_borrow_number(numc_component(complex, NUMC_REAL)));
    }
    if (backend->kind != NUMBER_FLOAT) return num_to_double(value);
    return numf_to_double(num_payload(&value));
}
