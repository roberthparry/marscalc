/**
 * @file number_dms.c
 * @brief Multiprecision sexagesimal angle rendering shared by numeric, quantity and calculator output.
 *
 * Radians convert with a precision-matched pi constant. Total arcseconds round before decomposition so carries
 * remain consistent. Native fixed-point component output never narrows through double or reparses display text.
 * The returned representation is a presentation only; stored values and the caller's numeric context are unchanged.
 */
#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "format-t.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

enum { NUMBER_DMS_PLACES = 100000, NUMBER_DMS_BITS = 1048576 };

static string_t *number_dms_fixed(number_t value, int places, bool seconds)
{
    if (num_is_exact(value) && num_is_integer(value)) {
        string_t *text = num_to_string(value);
        if (seconds && text && string_byte_length(text) < 2) {
            string_t *padded = string_new_with("0");
            if (!padded || string_append_string(padded, text) < 0) {
                string_free(padded);
                padded = NULL;
            }
            string_free(text);
            text = padded;
        }
        return text;
    }
    if (num_is_integer(value))
        places = 0;
    number_t real = num_as_inexact_real_prec(value, num_get_default_prec_bits());
    if (!num_is_finite(real)) {
        num_destroy(&real);
        return NULL;
    }
    mpfr_srcptr scalar = number_mpfr_value(number_impl_const(&real)->value.mpfr);
    if (!mpfr_zero_p(scalar) && mpfr_get_exp(scalar) > NUMBER_DMS_BITS) {
        num_destroy(&real);
        errno = EOVERFLOW;
        return NULL;
    }
    mpz_t coefficient;
    mpz_init(coefficient);
    if (places) {
        mpz_t scale;
        mpfr_t scaled;
        mpz_init(scale);
        mpz_ui_pow_ui(scale, 10, (unsigned)places);
        mpfr_init2(scaled, num_get_default_prec_bits());
        mpfr_mul_z(scaled, scalar, scale, MPFR_RNDN);
        mpfr_get_z(coefficient, scaled, MPFR_RNDN);
        mpfr_clear(scaled);
        mpz_clear(scale);
    } else
        mpfr_get_z(coefficient, scalar, MPFR_RNDN);
    if (mpz_sgn(coefficient) < 0) {
        mpz_clear(coefficient);
        num_destroy(&real);
        errno = EDOM;
        return NULL;
    }
    char *digits = mpz_get_str(NULL, 10, coefficient);
    mpz_clear(coefficient);
    size_t count = digits ? strlen(digits) : 0;
    size_t integer = count > (unsigned)places ? count - (unsigned)places : 1;
    size_t whole = seconds && integer < 2 ? 2 : integer;
    size_t length = whole + (places ? 1 + (unsigned)places : 0);
    char *buffer = digits ? malloc(length + 1) : NULL;
    string_t *text = NULL;
    if (buffer) {
        memset(buffer, '0', length);
        buffer[length] = 0;
        if (places) {
            buffer[whole] = '.';
            if (count > (unsigned)places) {
                memcpy(buffer + whole - integer, digits, integer);
                memcpy(buffer + whole + 1, digits + integer, (unsigned)places);
            } else
                memcpy(buffer + whole + 1 + (unsigned)places - count, digits, count);
        } else
            memcpy(buffer + whole - count, digits, count);
        if (places) {
            while (length && buffer[length - 1] == '0')
                --length;
            if (length && buffer[length - 1] == '.')
                --length;
        }
        text = string_new();
        if (!text || string_append_bytes(text, buffer, length) != 0) {
            string_free(text);
            text = NULL;
        }
    }
    free(buffer);
    free(digits);
    num_destroy(&real);
    return text;
}

static string_t *number_dms_components(number_t angle, bool negative, int places)
{
    NUM_SCOPE(scope);
    number_t sixty = num_create_from_long(60), hour = num_create_from_long(3600);
    number_t total = num_roundn(num_mul(num_abs(angle), hour), places);
    number_t degrees = num_floor(num_div(total, hour));
    number_t remainder = num_sub(total, num_mul(degrees, hour));
    number_t minutes = num_floor(num_div(remainder, sixty));
    number_t seconds = num_sub(remainder, num_mul(minutes, sixty));
    if (!num_is_finite(seconds))
        return NULL;
    string_t *degree_text = number_dms_fixed(degrees, 0, false);
    string_t *minute_text = number_dms_fixed(minutes, 0, true);
    string_t *second_text = number_dms_fixed(seconds, places, true);
    string_t *text = degree_text && minute_text && second_text ? string_new() : NULL;
    bool ok = text && (!negative || string_append_cstr(text, "-") >= 0) &&
              string_append_string(text, degree_text) >= 0 && string_append_cstr(text, "°") >= 0 &&
              string_append_string(text, minute_text) >= 0 && string_append_cstr(text, "′") >= 0 &&
              string_append_string(text, second_text) >= 0 && string_append_cstr(text, "″") >= 0;
    if (!ok) {
        string_free(text);
        text = NULL;
    }
    string_free(second_text);
    string_free(minute_text);
    string_free(degree_text);
    return text;
}

/* Share one precision-preserving representation without changing the numeric input or global angle conventions. */
string_t *num_to_dms(number_t angle, bool radians, int decimal_places)
{
    if (!num_is_finite(angle) || !num_is_real(angle) || decimal_places < -1 || decimal_places > NUMBER_DMS_PLACES) {
        errno = EINVAL;
        return NULL;
    }
    NUM_SCOPE(scope);
    size_t saved = num_get_default_prec_bits(), bits = num_get_effective_prec_bits(angle);
    if (bits < saved)
        bits = saved;
    if (bits > NUMBER_DMS_BITS - 64) {
        errno = EOVERFLOW;
        return NULL;
    }
    int places = decimal_places;
    if (places < 0) {
        size_t digits = (size_t)((double)bits * 0.30102999566398119521);
        places = digits > 6 ? (int)(digits - 6) : 0;
        if (places > NUMBER_DMS_PLACES)
            places = NUMBER_DMS_PLACES;
    }
    size_t output_bits = (size_t)((double)(places + 16) * 3.32192809488736234787) + 1;
    num_set_default_prec_bits((bits > output_bits ? bits : output_bits) + 64);
    bool negative = num_lt(angle, NUM_ZERO) || (num_is_zero(angle) && signbit(num_to_double(angle)));
    number_t converted = num_clone(angle);
    if (radians) {
        number_t pi = num_const_prec(NUM_PI, num_get_default_prec_bits()), turn = num_create_from_long(180);
        number_t degrees = num_mul(num_div(angle, pi), turn);
        num_destroy(&converted);
        converted = degrees;
        num_destroy(&turn);
        num_destroy(&pi);
    }
    string_t *text = num_is_finite(converted) ? number_dms_components(converted, negative, places) : NULL;
    num_destroy(&converted);
    num_set_default_prec_bits(saved);
    if (!text && !errno)
        errno = ENOMEM;
    return text;
}
