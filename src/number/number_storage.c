/**
 * @file number_storage.c
 * @brief Lossless bounded numerical records for application sessions.
 *
 * Exact integers and fractions use hexadecimal magnitudes. Floating records retain their complete dyadic
 * significands, binary scales, signed zeros, selected precision and named identities. Complex coordinates
 * are framed separately. The reader also accepts earlier binary64 and double-double records without changing
 * global precision or evaluating an expression. Display-policy wrappers preserve independent component policies.
 */
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#include "string-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_SHARED_NUMBER_STORAGE_INTERNAL_ACCESS
#include "number_storage_internal.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

enum { NUMBER_STORAGE_LIMIT = 1048576 };

static string_t *storage_integer(number_t value)
{
    char *digits = num_to_base(value, 16);
    string_t *out = digits ? string_sprintf("3|%s", digits) : NULL;
    free(digits);
    return out;
}

static string_t *storage_fraction(number_t value)
{
    NUM_SCOPE(scope);
    number_t n = {0}, d = {0};
    if (!number_real_fraction_parts(value, &n, &d))
        return NULL;
    char *a = num_to_base(n, 16), *b = num_to_base(d, 16);
    string_t *out = a && b ? string_sprintf("4|%s/%s", a, b) : NULL;
    free(a);
    free(b);
    return out;
}

static string_t *storage_float(number_t value)
{
    numf_view_t view;
    if (!numf_borrow(num_payload(&value), &view) || view.precision > NUMBER_STORAGE_LIMIT)
        return NULL;
    number_t coefficient = num_integer_from_words(view.words, view.count, view.negative);
    char *digits = num_is_valid(coefficient) ? num_to_base(coefficient, 16) : NULL;
    const char *name = num_constant_name(value);
    string_t *pi_name = NULL;
    if (!name && numf_is_pi_recipe(num_payload(&value))) {
        number_t factor = {0}, n = {0}, d = {0};
        if (numf_pi_factor(num_payload(&value), &factor) > 0 && num_get_fraction_parts(factor, &n, &d)) {
            char *a = num_to_base(n, 16), *b = num_to_base(d, 16);
            if (a && b) pi_name = string_sprintf("#pi:%s/%s", a, b);
            free(a); free(b);
        }
        num_destroy(&factor); num_destroy(&n); num_destroy(&d);
        if (!pi_name) { free(digits); num_destroy(&coefficient); return NULL; }
        name = string_c_str(pi_name);
    }
    unsigned tag = num_bit_length(coefficient) > view.precision ? 9 : 5;
    string_t *out = digits ? string_sprintf("%u|%zu %" PRId64 " %u %s|%s", tag, view.precision,
                                             view.scale, (unsigned)view.negative, digits, name ? name : "") : NULL;
    free(digits);
    string_free(pi_name);
    num_destroy(&coefficient);
    return out;
}

static string_t *storage_complex(number_t value)
{
    const numc_t *parts = num_payload(&value);
    number_t real = numr_borrow_number(numc_component(parts, NUMC_REAL));
    number_t imaginary = numr_borrow_number(numc_component(parts, NUMC_IMAGINARY));
    real = number_with_display(real, num_component_display(value, false));
    imaginary = number_with_display(imaginary, num_component_display(value, true));
    string_t *a = number_storage_encode(real), *b = number_storage_encode(imaginary);
    string_t *out = a && b ? string_sprintf("7|%zu|%zu|%s%s", num_get_prec_bits(value), string_byte_length(a),
                                            string_c_str(a), string_c_str(b)) : NULL;
    string_free(a);
    string_free(b);
    return out;
}

/* Encode native storage through its concrete category without a numerical round trip. */
string_t *number_storage_encode(number_t value)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend || !num_is_finite(value))
        return NULL;
    static string_t *(*const encoders[NUMBER_KIND_COUNT])(number_t) = {
        [NUMBER_INTEGER]  = storage_integer,
        [NUMBER_U16]      = storage_integer,
        [NUMBER_I16]      = storage_integer,
        [NUMBER_U32]      = storage_integer,
        [NUMBER_I32]      = storage_integer,
        [NUMBER_U64]      = storage_integer,
        [NUMBER_I64]      = storage_integer,
        [NUMBER_U128]     = storage_integer,
        [NUMBER_I128]     = storage_integer,
        [NUMBER_RATIONAL] = storage_fraction,
        [NUMBER_FLOAT]    = storage_float,
        [NUMBER_COMPLEX]  = storage_complex,
    };
    string_t *text = encoders[backend->kind] ? encoders[backend->kind](value) : NULL;
    num_display_t display = num_display_override(value);
    if (text && (display == NUM_DISPLAY_EXACT || display == NUM_DISPLAY_FLOATING)) {
        string_t *wrapped = string_sprintf("8|%u|%s", (unsigned)display, string_c_str(text));
        string_free(text);
        text = wrapped;
    }
    if (text && string_byte_length(text) > NUMBER_STORAGE_LIMIT) {
        string_free(text);
        return NULL;
    }
    return text;
}

static number_t storage_read_scalar(unsigned tag, const char *text)
{
    static const unsigned counts[] = {1, 2, 4, 0, 0, 0, 2};
    unsigned count = counts[tag];
    double words[4];
    for (unsigned i = 0; i < count; ++i) {
        char *end = NULL;
        if (strlen(text) < 16 || strspn(text, "0123456789abcdef") < 16)
            return (number_t){0};
        errno = 0;
        uint64_t bits = strtoull(text, &end, 16);
        if (errno || end != text + 16)
            return (number_t){0};
        memcpy(words + i, &bits, sizeof(bits));
        if (!isfinite(words[i]))
            return (number_t){0};
        text = end;
        if (i + 1 < count && *text++ != ' ')
            return (number_t){0};
    }
    if (*text)
        return (number_t){0};
    if (tag == 0)
        return num_create_from_double(words[0]);
    if (tag == 1)
        return num_create_from_qfloat((qfloat_t){words[0], words[1]});
    if (tag == 2)
        return num_create_from_qcomplex(qc_make((qfloat_t){words[0], words[1]}, (qfloat_t){words[2], words[3]}));
    number_t real = num_create_from_double(words[0]), imaginary = num_create_from_double(words[1]);
    number_t value = num_create_from_parts(real, imaginary);
    num_destroy(&real);
    num_destroy(&imaginary);
    return value;
}

static number_t storage_read_fraction(const char *text)
{
    NUM_SCOPE(scope);
    const char *slash = strchr(text, '/');
    if (!slash || slash == text || !slash[1] || strchr(slash + 1, '/'))
        return (number_t){0};
    string_t *top = string_new();
    if (!top || string_append_bytes(top, text, (size_t)(slash - text))) {
        string_free(top);
        return (number_t){0};
    }
    number_t n = num_create_from_base(string_c_str(top), 16), d = num_create_from_base(slash + 1, 16);
    string_free(top);
    if (!num_is_valid(n) || !num_is_valid(d) || num_sign(d) <= 0)
        return (number_t){0};
    return number_scope_result(&scope, num_div(n, d));
}

static bool storage_constant(const char *key, number_t *constant)
{
    static const number_t *const rationals[] = {
        &NUM_ZERO, &NUM_ONE, &NUM_NEG_ONE, &NUM_HALF, &NUM_ONE_AND_HALF, &NUM_ONE_THIRD,
        &NUM_QUARTER, &NUM_ONE_SIXTH, &NUM_ONE_EIGHTH, &NUM_ONE_TENTH, &NUM_TWO, &NUM_TEN
    };
    if (*key != '#')
        return num_constant_value(key, constant);
    char *end = NULL;
    errno = 0;
    unsigned long index = strtoul(key + 1, &end, 10);
    if (errno || end == key + 1 || *end || index >= sizeof(rationals) / sizeof(*rationals))
        return false;
    *constant = *rationals[index];
    return true;
}

static number_t storage_read_float(const char *text, bool captured)
{
    NUM_SCOPE(scope);
    size_t bits;
    int64_t exponent;
    unsigned negative;
    int used = 0;
    if (sscanf(text, "%zu %" SCNd64 " %u %n", &bits, &exponent, &negative, &used) != 3 || !bits ||
        bits > NUMBER_STORAGE_LIMIT || negative > 1 || !text[used])
        return (number_t){0};
    const char *name = strchr(text + used, '|');
    size_t length = name ? (size_t)(name - text - used) : strlen(text + used);
    string_t *digits = string_new();
    bool ok = digits && !string_append_bytes(digits, text + used, length);
    number_t coefficient = ok ? num_create_from_base(string_c_str(digits), 16) : (number_t){0};
    string_free(digits);
    number_integer_view_t view;
    size_t significant = num_bit_length(coefficient);
    if (!num_integer_borrow(&coefficient, &view) || significant > (captured ? NUMBER_STORAGE_LIMIT : bits) ||
        (captured && (significant <= bits || (name && name[1]))) ||
        (view.count && view.negative != !!negative))
        return (number_t){0};
    numf_t *point = captured ? numf_capture_words(view.words, view.count, exponent, negative, bits) :
                              numf_from_words(view.words, view.count, exponent, negative, bits);
    number_t result = num_float_publish(point);
    if (!num_is_finite(result))
        return (number_t){0};
    if (name && name[1]) {
        number_t reference = {0};
        if (!strncmp(name + 1, "#pi:", 4)) {
            number_t multiple = storage_read_fraction(name + 5);
            reference = num_mul(num_const_prec(NUM_PI, bits), multiple);
        } else {
            number_t constant = {0};
            if (storage_constant(name + 1, &constant))
                reference = num_const_prec(constant, bits);
        }
        if (!num_is_finite(reference) || !num_eq(result, reference))
            return (number_t){0};
        if (num_get_prec_bits(reference))
            result = reference;
    }
    return number_scope_result(&scope, result);
}

static number_t storage_decode(const string_t *text, bool allow_complex, bool allow_policy)
{
    if (!text || string_byte_length(text) < 3 || string_byte_length(text) > NUMBER_STORAGE_LIMIT ||
        memchr(string_c_str(text), 0, string_byte_length(text)))
        return (number_t){0};
    const char *bytes = string_c_str(text);
    if (bytes[1] != '|' || bytes[0] < '0' || bytes[0] > '9')
        return (number_t){0};
    unsigned tag = (unsigned)(bytes[0] - '0');
    if (tag == 8) {
        size_t length = string_byte_length(text);
        if (!allow_policy || length < 7 || (bytes[2] != '1' && bytes[2] != '2') || bytes[3] != '|')
            return (number_t){0};
        string_t *inner = string_substr(text, 4, length - 4);
        number_t value = storage_decode(inner, allow_complex, false);
        string_free(inner);
        return number_with_display(value, (num_display_t)(bytes[2] - '0'));
    }
    if (tag < 3 || tag == 6)
        return storage_read_scalar(tag, bytes + 2);
    if (tag == 3)
        return num_create_from_base(bytes + 2, 16);
    if (tag == 4)
        return storage_read_fraction(bytes + 2);
    if (tag == 5 || tag == 9)
        return storage_read_float(bytes + 2, tag == 9);
    if (!allow_complex)
        return (number_t){0};
    char *end = NULL;
    errno = 0;
    unsigned long precision = strtoul(bytes + 2, &end, 10);
    if (errno || end == bytes + 2 || *end != '|' || precision > NUMBER_STORAGE_LIMIT)
        return (number_t){0};
    const char *length_text = end + 1;
    unsigned long length = strtoul(length_text, &end, 10);
    size_t total = string_byte_length(text);
    if (errno || end == length_text || *end != '|' || length >= total - (size_t)(end + 1 - bytes))
        return (number_t){0};
    size_t offset = (size_t)(end + 1 - bytes);
    string_t *a = string_substr(text, offset, length);
    string_t *b = string_substr(text, offset + length, total - offset - length);
    number_t real = storage_decode(a, false, true), imaginary = storage_decode(b, false, true);
    string_free(a);
    string_free(b);
    number_t result = num_is_finite(real) && num_is_finite(imaginary) && num_is_real(real) && num_is_real(imaginary) ?
        num_create_from_parts(real, imaginary) : (number_t){0};
    if (precision && num_is_valid(result) && num_get_prec_bits(result) != precision &&
        num_set_prec_bits(&result, precision))
        num_destroy(&result);
    num_destroy(&real);
    num_destroy(&imaginary);
    return result;
}

/* Decode bounded records transactionally without changing numerical defaults or evaluating expressions. */
number_t number_storage_decode(const string_t *text)
{
    return storage_decode(text, true, true);
}
