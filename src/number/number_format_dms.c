/**
 * @file number_format_dms.c
 * @brief Native exact and enclosed sexagesimal angle output without changing numerical context.
 *
 * Exact integer ratios round total scaled arcseconds before decomposition, so minute/degree carries
 * agree at decimal boundaries. Ordinary finite sources retain every stored bit. Named sources and
 * radian conversion use independent native endpoints until both yield the same final decimal integer.
 * Only presentation text is returned; original values, precision defaults and host rounding are unchanged.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

enum { DMS_MAX_PLACES = 100000, DMS_MAX_BITS = 1048576 };

static void release_values(number_t *values, size_t count)
{
    for (size_t i = 0; i < count; ++i) num_destroy(values + i);
}

/* A positive exact quotient rounds halfway away from zero, matching the established angle contract. */
static number_t rounded_ratio(number_t numerator, number_t denominator)
{
    number_t q = {0}, r = {0}, twice = {0}, result = {0};
    if (!num_divmod(numerator, denominator, &q, &r)) {
        twice = num_mul_long(r, 2);
        if (num_is_valid(twice)) result = num_ge(twice, denominator) ? num_add_long(q, 1) : num_clone(q);
    }
    num_destroy(&q); num_destroy(&r); num_destroy(&twice);
    return result;
}

/* All arithmetic here remains exact; a supplied pi endpoint is itself a captured native dyadic. */
static number_t arcsecond_integer(number_t source, const number_t *pi, number_t decimal_power)
{
    number_t t[9] = {0}, result = {0};
    if (!number_real_fraction_parts(source, t, t + 1)) goto done;
    t[2] = num_abs(t[0]);
    t[3] = num_mul_long(t[2], pi ? 648000 : 3600);
    t[4] = num_mul(t[3], decimal_power);
    if (!num_is_valid(t[4])) goto done;
    if (pi) {
        if (!number_real_fraction_parts(*pi, t + 5, t + 6)) goto done;
        t[7] = num_mul(t[4], t[6]);
        t[8] = num_mul(t[1], t[5]);
        if (num_is_valid(t[7]) && num_is_valid(t[8])) result = rounded_ratio(t[7], t[8]);
    } else result = rounded_ratio(t[4], t[1]);
 done:
    release_values(t, 9);
    return result;
}

/* Fresh outward endpoints contain a named value; two extra bits make the one-ulp additions exact. */
static bool named_bounds(number_t source, size_t working, number_t endpoints[2])
{
    const numf_t *named = num_payload(&source);
    numf_t *snapshot = numf_with_precision(named, working), *unit = NULL, *a = NULL, *b = NULL;
    numf_view_t view;
    uint64_t one = 1;
    if (snapshot && numf_borrow(snapshot, &view)) {
        size_t bits = view.count ? (view.count - 1) * 64 + 64 - (unsigned)__builtin_clzll(view.words[view.count - 1]) : 0;
        __int128 scale = (__int128)view.scale + bits - working;
        if (scale < INT64_MIN || scale > INT64_MAX) errno = EOVERFLOW;
        else unit = numf_from_words(&one, 1, (int64_t)scale, false, working + 2);
    }
    if (unit) {
        a = numf_binary(snapshot, unit, NUMF_SUBTRACT, working + 2);
        b = numf_binary(snapshot, unit, NUMF_ADD, working + 2);
    }
    numf_free(snapshot); numf_free(unit);
    if (!a || !b) { numf_free(a); numf_free(b); return false; }
    endpoints[0] = num_float_publish(a);
    endpoints[1] = num_float_publish(b);
    if (num_is_valid(endpoints[0]) && num_is_valid(endpoints[1])) return true;
    release_values(endpoints, 2);
    return false;
}

static bool absolute_bounds(number_t endpoints[2])
{
    number_t a = num_abs(endpoints[0]), b = num_abs(endpoints[1]);
    if (!num_is_valid(a) || !num_is_valid(b)) { num_destroy(&a); num_destroy(&b); return false; }
    bool crossing = num_sign(endpoints[0]) <= 0 && num_sign(endpoints[1]) >= 0;
    release_values(endpoints, 2);
    if (num_gt(a, b)) { number_t swap = a; a = b; b = swap; }
    if (crossing) { num_destroy(&a); a = num_create_from_long(0); }
    endpoints[0] = a; endpoints[1] = b;
    return true;
}

/* Endpoint agreement certifies the final decimal integer; it is not an unguarded floating conversion. */
static number_t enclosed_arcseconds(number_t source, bool radians, number_t power, size_t working)
{
    const number_backend_t *backend = num_backend_of(&source);
    bool named = backend->kind == NUMBER_FLOAT && numf_is_named(num_payload(&source));
    /* Unit conversion cancels the very same named identity exactly; numerical equality alone
     * must never turn a rounded ordinary point into an exact multiple of a turn. */
    const char *identity = named && radians ? num_constant_name(source) : NULL;
    if (identity && !strcmp(identity, num_constant_name(NUM_PI))) return num_mul_long(power, 648000);
    if (!radians && !named) return arcsecond_integer(source, NULL, power);
    while (working <= DMS_MAX_BITS - 2) {
        number_t bounds[2] = {0}, pi[2] = {0}, q[2] = {0}, result = {0};
        bool ok = named ? named_bounds(source, working, bounds) : true;
        if (!named) { bounds[0] = num_clone(source); bounds[1] = num_clone(source); }
        ok = ok && num_is_valid(bounds[0]) && num_is_valid(bounds[1]) && absolute_bounds(bounds);
        if (radians) ok = ok && named_bounds(NUM_PI, working, pi);
        if (ok) {
            q[0] = arcsecond_integer(bounds[0], radians ? pi + 1 : NULL, power);
            q[1] = arcsecond_integer(bounds[1], radians ? pi : NULL, power);
            ok = num_is_valid(q[0]) && num_is_valid(q[1]);
            if (ok && num_eq(q[0], q[1])) { result = q[0]; q[0] = (number_t){0}; }
        }
        release_values(bounds, 2); release_values(pi, 2); release_values(q, 2);
        if (num_is_valid(result) || !ok) return result;
        if (working > (DMS_MAX_BITS - 2) / 2) break;
        working *= 2;
    }
    errno = EOVERFLOW;
    return (number_t){0};
}

static string_t *second_text(number_t coefficient, int places)
{
    char *digits = num_to_c_string(coefficient);
    if (!digits) return NULL;
    size_t count = strlen(digits), decimals = (size_t)places;
    size_t whole = count > decimals ? count - decimals : 0;
    if (whole < 2) whole = 2;
    size_t length = whole + (decimals ? decimals + 1 : 0);
    char *bytes = malloc(length + 1);
    if (!bytes) { free(digits); return NULL; }
    memset(bytes, '0', length); bytes[length] = '\0';
    if (decimals) {
        bytes[whole] = '.';
        if (count > decimals) {
            memcpy(bytes + whole - (count - decimals), digits, count - decimals);
            memcpy(bytes + whole + 1, digits + count - decimals, decimals);
        } else memcpy(bytes + whole + 1 + decimals - count, digits, count);
        while (length && bytes[length - 1] == '0') --length;
        if (bytes[length - 1] == '.') --length;
        bytes[length] = '\0';
    } else memcpy(bytes + whole - count, digits, count);
    string_t *result = string_new_with(bytes);
    free(bytes); free(digits);
    return result;
}

static string_t *components(number_t total, number_t power, int places, bool negative)
{
    number_t t[8] = {0};
    string_t *result = NULL, *degrees = NULL, *seconds = NULL;
    t[0] = num_mul_long(power, 3600);
    t[1] = num_mul_long(power, 60);
    if (!num_is_valid(t[0]) || !num_is_valid(t[1]) || num_divmod(total, t[0], t + 2, t + 3) ||
        num_divmod(t[3], t[1], t + 4, t + 5)) goto done;
    degrees = num_to_string(t[2]);
    seconds = second_text(t[5], places);
    long minute = 0;
    if (degrees && seconds && num_to_long(t[4], &minute))
        result = string_sprintf("%s%S°%02ld′%S″", negative ? "-" : "", degrees, minute, seconds);
 done:
    string_free(degrees); string_free(seconds); release_values(t, 8);
    return result;
}

/* Render a borrowed real angle with exact decimal carries and native radian enclosures. */
string_t *num_to_dms(number_t angle, bool radians, int decimal_places)
{
    if (!num_is_valid(angle) || !num_is_real(angle) || decimal_places < -1 || decimal_places > DMS_MAX_PLACES) {
        errno = EINVAL; return NULL;
    }
    number_t source = angle;
    if (num_backend_of(&angle)->kind == NUMBER_COMPLEX)
        source = numr_borrow_number(numc_component(num_payload(&angle), NUMC_REAL));
    size_t bits = num_get_effective_prec_bits(source), defaults = num_get_default_prec_bits();
    if (bits < defaults) bits = defaults;
    long exponent = num_get_exponent2(source);
    if (bits > DMS_MAX_BITS - 64 || exponent > DMS_MAX_BITS || exponent < -DMS_MAX_BITS) {
        errno = EOVERFLOW; return NULL;
    }
    int places = decimal_places;
    if (places < 0) {
        size_t digits = (size_t)floorl((long double)bits * 0.301029995663981195213738894724493027L);
        places = digits > 6 ? (int)(digits - 6) : 0;
        if (places > DMS_MAX_PLACES) places = DMS_MAX_PLACES;
    }
    size_t decimal_bits = ((size_t)(places + 16) * 3322 + 999) / 1000;
    size_t absolute_bits = decimal_bits + (exponent > 0 ? (size_t)exponent : 0);
    size_t working = (bits > absolute_bits ? bits : absolute_bits) + 64;
    if (working > DMS_MAX_BITS - 2) { errno = EOVERFLOW; return NULL; }
    bool negative = num_sign(source) < 0 || (num_is_zero(source) && signbit(num_to_double(source)));
    if (num_is_zero(source)) return string_new_with(negative ? "-0°00′00″" : "0°00′00″");
    number_t power = num_pow10(places), total = {0};
    if (num_is_valid(power)) total = enclosed_arcseconds(source, radians, power, working);
    string_t *result = num_is_valid(total) ? components(total, power, places, negative) : NULL;
    num_destroy(&power); num_destroy(&total);
    return result;
}
