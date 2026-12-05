/**
 * @file number_storage.c
 * @brief Lossless, bounded numeric records for native application session snapshots.
 *
 * Retains backend words, exact integers/fractions, signed zeros and MPFR significands with their original
 * precision. Complex components are framed independently. Decoding never invokes the expression parser,
 * changes global precision or replays a saved calculation. Named real constants retain their identity for
 * subsequent precision changes. Optional display-policy records preserve per-component presentation metadata
 * without changing numeric storage; nested complex or policy records are bounded and validated.
 * The controlled number facade owns this
 * interface; ordinary mathematical text conversion remains in number_format.c.
 */
#include <complex.h>
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "string-t.h"
#define MARS_SHARED_NUMBER_STORAGE_INTERNAL_ACCESS
#include "internal/number_storage_internal.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

enum { NUMBER_STORAGE_LIMIT = 1048576 };

/* Stable wire identifiers for exact small constants without named-constant spellings. */
static const char *const storage_rational_keys[] = {
    [NUMBER_CONST_ZERO]         = "#0",
    [NUMBER_CONST_ONE]          = "#1",
    [NUMBER_CONST_NEG_ONE]      = "#2",
    [NUMBER_CONST_HALF]         = "#3",
    [NUMBER_CONST_ONE_AND_HALF] = "#4",
    [NUMBER_CONST_ONE_THIRD]    = "#5",
    [NUMBER_CONST_QUARTER]      = "#6",
    [NUMBER_CONST_ONE_SIXTH]    = "#7",
    [NUMBER_CONST_ONE_EIGHTH]   = "#8",
    [NUMBER_CONST_ONE_TENTH]    = "#9",
    [NUMBER_CONST_TWO]          = "#10",
    [NUMBER_CONST_TEN]          = "#11",
};

static bool storage_constant_id(const char *key, number_const_id_t *id)
{
    static const number_const_id_t rational_ids[] = {
        NUMBER_CONST_ZERO, NUMBER_CONST_ONE, NUMBER_CONST_NEG_ONE, NUMBER_CONST_HALF,
        NUMBER_CONST_ONE_AND_HALF, NUMBER_CONST_ONE_THIRD, NUMBER_CONST_QUARTER, NUMBER_CONST_ONE_SIXTH,
        NUMBER_CONST_ONE_EIGHTH, NUMBER_CONST_ONE_TENTH, NUMBER_CONST_TWO, NUMBER_CONST_TEN
    };
    if (*key == '#') {
        char *end = NULL;
        errno = 0;
        unsigned long index = strtoul(key + 1, &end, 10);
        if (errno || end == key + 1 || *end || index >= sizeof rational_ids / sizeof *rational_ids)
            return false;
        *id = rational_ids[index];
        return true;
    }
    string_t *name = string_new_with(key);
    number_t constant = NUM_NAN;
    bool ok = name && num_constant_value_text(name, &constant) && number_const_id_from_immortal(&constant, id);
    num_destroy(&constant);
    string_free(name);
    return ok;
}

static string_t *storage_words(unsigned tag, const double *words, unsigned count)
{
    _Static_assert(sizeof(double) == sizeof(uint64_t), "Numeric records require 64-bit floating-point words");
    string_t *out = string_sprintf("%u|", tag);
    for (unsigned i = 0; out && i < count; ++i) {
        uint64_t bits;
        memcpy(&bits, words + i, sizeof bits);
        if (string_append_format(out, "%s%016" PRIx64, i ? " " : "", bits) < 0) {
            string_free(out);
            return NULL;
        }
    }
    return out;
}

static string_t *storage_double(const number_private_t *value)
{
    return storage_words(0, &value->value.d, 1);
}

static string_t *storage_qfloat(const number_private_t *value)
{
    const double words[] = {value->value.qf.hi, value->value.qf.lo};
    return storage_words(1, words, 2);
}

static string_t *storage_qcomplex(const number_private_t *value)
{
    const qcomplex_t z = value->value.qc;
    const double words[] = {z.re.hi, z.re.lo, z.im.hi, z.im.lo};
    return storage_words(2, words, 4);
}

static string_t *storage_integer(const number_private_t *value)
{
    char *digits = mpz_get_str(NULL, 16, number_mpz_value(value->value.mpz));
    string_t *out = digits ? string_sprintf("3|%s", digits) : NULL;
    free(digits);
    return out;
}

static string_t *storage_fraction(const number_private_t *value)
{
    char *digits = mpq_get_str(NULL, 16, number_mpq_value(value->value.mpq));
    string_t *out = digits ? string_sprintf("4|%s", digits) : NULL;
    free(digits);
    return out;
}

static string_t *storage_mpfr(const number_private_t *value)
{
    mpfr_srcptr real = number_mpfr_value(value->value.mpfr);
    if (mpfr_get_prec(real) > NUMBER_STORAGE_LIMIT)
        return NULL;
    mpz_t coefficient;
    mpz_init(coefficient);
    mpfr_exp_t exponent = mpfr_zero_p(real) ? 0 : mpfr_get_z_2exp(coefficient, real);
    char *digits = mpz_get_str(NULL, 16, coefficient);
    /* Reuse the canonical registry only for tagged constants, never infer a name from an ordinary value. */
    number_const_id_t id = value->value.mpfr->constant_id;
    const char *name = id == NUMBER_CONST_COUNT ? "" :
                       (unsigned)id < sizeof storage_rational_keys / sizeof *storage_rational_keys ?
                           storage_rational_keys[id] : num_constant_name(*(const number_t *)value);
    string_t *out = digits && name ? string_sprintf("5|%lu %ld %u %s|%s", (unsigned long)mpfr_get_prec(real),
                                                    (long)exponent, !!mpfr_signbit(real), digits, name) : NULL;
    if (out && value->value.mpfr->pi_multiple) {
        char *multiple = mpq_get_str(NULL, 16, value->value.mpfr->pi_multiple);
        if (!multiple || string_append_format(out, "#pi:%s", multiple) < 0) {
            string_free(out);
            out = NULL;
        }
        free(multiple);
    }
    free(digits);
    mpz_clear(coefficient);
    return out;
}

static string_t *storage_cdouble(const number_private_t *value)
{
    const double words[] = {creal(value->value.cd.value), cimag(value->value.cd.value)};
    return storage_words(6, words, 2);
}

static string_t *storage_complex(const number_private_t *value)
{
    string_t *real = number_storage_encode(*number_complex_real_ref(value->value.cx));
    string_t *imaginary = number_storage_encode(*number_complex_imag_ref(value->value.cx));
    string_t *out = real && imaginary ? string_sprintf("7|%zu|%zu|%s%s", value->value.cx->precision_bits,
                                                       string_byte_length(real),
                                                       string_c_str(real), string_c_str(imaginary)) : NULL;
    string_free(imaginary);
    string_free(real);
    return out;
}

/* Encode the concrete representation through direct backend dispatch, without numerical conversion. */
string_t *number_storage_encode(number_t value)
{
    static string_t *(*const encode[])(const number_private_t *) = {
        [NUMBER_INVALID] = NULL,
        [NUMBER_DOUBLE] = storage_double,
        [NUMBER_QFLOAT] = storage_qfloat,
        [NUMBER_QCOMPLEX] = storage_qcomplex,
        [NUMBER_MPZ] = storage_integer,
        [NUMBER_MPQ] = storage_fraction,
        [NUMBER_MPFR] = storage_mpfr,
        [NUMBER_CDOUBLE] = storage_cdouble,
        [NUMBER_COMPLEX] = storage_complex,
    };
    const number_private_t *native = number_impl_const(&value);
    if (!num_is_finite(value) || (unsigned)native->kind >= sizeof encode / sizeof *encode || !encode[native->kind])
        return NULL;
    string_t *text = encode[native->kind](native);
    if (text && (native->display == NUM_DISPLAY_EXACT || native->display == NUM_DISPLAY_FLOATING)) {
        string_t *record = string_sprintf("8|%u|%s", (unsigned)native->display, string_c_str(text));
        string_free(text);
        text = record;
    }
    if (text && string_byte_length(text) > NUMBER_STORAGE_LIMIT) {
        string_free(text);
        return NULL;
    }
    return text;
}

static bool storage_read_words(const char *text, double *words, unsigned count)
{
    for (unsigned i = 0; i < count; ++i) {
        char *end = NULL;
        if (strlen(text) < 16 || strspn(text, "0123456789abcdef") < 16)
            return false;
        errno = 0;
        uint64_t bits = strtoull(text, &end, 16);
        if (errno || end != text + 16)
            return false;
        memcpy(words + i, &bits, sizeof bits);
        if (!isfinite(words[i]))
            return false;
        text = end;
        if (i + 1 < count && *text++ != ' ')
            return false;
    }
    return !*text;
}

static number_t storage_read_scalar(unsigned tag, const char *text)
{
    static const unsigned counts[] = {1, 2, 4, 0, 0, 0, 2};
    double words[4];
    if (!storage_read_words(text, words, counts[tag]))
        return NUM_NAN;
    if (tag == 0)
        return number_take(number_wrap_double(words[0]));
    if (tag == 1)
        return number_take(number_wrap_qfloat((qfloat_t){words[0], words[1]}));
    if (tag == 2)
        return number_take(number_wrap_qcomplex(qc_make((qfloat_t){words[0], words[1]},
                                                        (qfloat_t){words[2], words[3]})));
    return number_take(number_wrap_cdouble(CMPLX(words[0], words[1])));
}

static number_t storage_read_integer(const char *text)
{
    number_mpz_t *value = number_mpz_new();
    if (!value || mpz_set_str(value->value, text, 16)) {
        number_mpz_free(value);
        return NUM_NAN;
    }
    return number_take(number_wrap_mpz(value));
}

static number_t storage_read_fraction(const char *text)
{
    number_mpq_t *value = number_mpq_new();
    if (!value || mpq_set_str(value->value, text, 16) || !mpz_sgn(mpq_denref(value->value))) {
        number_mpq_free(value);
        return NUM_NAN;
    }
    mpq_canonicalize(value->value);
    /* Restoration preserves the stored exact backend, independently of the arithmetic rational-size budget. */
    number_t result = NUM_NAN;
    result.storage[0] = NUMBER_MPQ;
    number_impl(&result)->value.mpq = value;
    number_scope_register_value(&result);
    return result;
}

static number_t storage_read_mpfr(const char *text)
{
    unsigned long bits;
    long exponent;
    unsigned negative;
    int used = 0;
    if (sscanf(text, "%lu %ld %u %n", &bits, &exponent, &negative, &used) != 3 || bits < MPFR_PREC_MIN ||
        bits > NUMBER_STORAGE_LIMIT || negative > 1 || !text[used])
        return NUM_NAN;
    mpz_t coefficient;
    mpz_init(coefficient);
    const char *name = strchr(text + used, '|');
    size_t length = name ? (size_t)(name - text - used) : strlen(text + used);
    string_t *digits = string_new();
    bool ok = digits && !string_append_bytes(digits, text + used, length) &&
              !mpz_set_str(coefficient, string_c_str(digits), 16) && mpz_sizeinbase(coefficient, 2) <= bits;
    string_free(digits);
    number_mpfr_t *value = ok ? number_mpfr_new_prec(bits) : NULL;
    if (value) {
        ok = !mpfr_set_z_2exp(value->value, coefficient, exponent, MPFR_RNDN) &&
             mpfr_number_p(value->value) && (mpz_sgn(coefficient) == 0 || !mpfr_zero_p(value->value));
        if (!mpz_sgn(coefficient))
            mpfr_set_zero(value->value, negative ? -1 : 1);
    }
    mpz_clear(coefficient);
    if (!value || !ok) {
        number_mpfr_free(value);
        return NUM_NAN;
    }
    number_t result = number_take(number_wrap_mpfr(value));
    if (name && !strncmp(name + 1, "#pi:", 4)) {
        mpq_t multiple;
        mpq_init(multiple);
        ok = !mpq_set_str(multiple, name + 5, 16) && mpz_sgn(mpq_denref(multiple)) > 0;
        if (ok)
            mpq_canonicalize(multiple);
        number_t reference = ok ? number_from_pi_coefficient(multiple, bits) : NUM_NAN;
        ok = num_is_finite(reference) && num_is_real(reference) &&
             number_kind_value(&reference) == NUMBER_MPFR;
        const number_mpfr_t *native = ok ? number_impl_const(&reference)->value.mpfr : NULL;
        mpfr_srcptr real = native ? number_mpfr_value(native) : NULL;
        ok = real && !mpfr_cmp(value->value, real) && !!mpfr_signbit(value->value) == !!mpfr_signbit(real);
        if (ok) {
            value->pi_multiple = malloc(sizeof *value->pi_multiple);
            ok = value->pi_multiple != NULL;
            if (ok) {
                mpq_init(value->pi_multiple);
                mpq_set(value->pi_multiple, multiple);
                value->pi_cache_valid = true;
            }
        }
        num_destroy(&reference);
        mpq_clear(multiple);
        if (!ok) {
            num_destroy(&result);
            return NUM_NAN;
        }
        return result;
    }
    if (name && name[1]) {
        number_const_id_t id = NUMBER_CONST_COUNT;
        ok = storage_constant_id(name + 1, &id);
        number_mpfr_t *reference = ok ? number_mpfr_from_const_id(id, bits) : NULL;
        ok = reference && !mpfr_cmp(value->value, reference->value) &&
             !!mpfr_signbit(value->value) == !!mpfr_signbit(reference->value);
        number_mpfr_free(reference);
        if (!ok) {
            num_destroy(&result);
            return NUM_NAN;
        }
        number_impl(&result)->value.mpfr->constant_id = id;
    }
    return result;
}

/* Decode complete records only; complex nesting is limited to real scalar components. */
number_t number_storage_decode(const string_t *text)
{
    if (!text || string_byte_length(text) < 3 || string_byte_length(text) > NUMBER_STORAGE_LIMIT ||
        memchr(string_c_str(text), 0, string_byte_length(text)))
        return NUM_NAN;
    const char *bytes = string_c_str(text);
    if (bytes[1] != '|' || bytes[0] < '0' || bytes[0] > '8')
        return NUM_NAN;
    unsigned tag = bytes[0] - '0';
    if (tag == 8) {
        size_t length = string_byte_length(text);
        if (length < 7 || (bytes[2] != '1' && bytes[2] != '2') || bytes[3] != '|' ||
            bytes[4] < '0' || bytes[4] > '7' || bytes[5] != '|') return NUM_NAN;
        string_t *inner = string_substr(text, 4, length - 4);
        number_t value = inner ? number_storage_decode(inner) : NUM_NAN;
        string_free(inner);
        return number_with_display(value, (num_display_t)(bytes[2] - '0'));
    }
    if (tag < 3 || tag == 6)
        return storage_read_scalar(tag, bytes + 2);
    if (tag == 3)
        return storage_read_integer(bytes + 2);
    if (tag == 4)
        return storage_read_fraction(bytes + 2);
    if (tag == 5)
        return storage_read_mpfr(bytes + 2);
    char *end = NULL;
    errno = 0;
    unsigned long precision = strtoul(bytes + 2, &end, 10);
    if (errno || end == bytes + 2 || *end != '|' || precision > NUMBER_STORAGE_LIMIT)
        return NUM_NAN;
    const char *length_text = end + 1;
    unsigned long length = strtoul(length_text, &end, 10);
    size_t total = string_byte_length(text);
    if (errno || end == length_text || *end != '|' || length >= total - (size_t)(end + 1 - bytes))
        return NUM_NAN;
    size_t offset = (size_t)(end + 1 - bytes);
    string_t *real_text = string_substr(text, offset, length);
    string_t *imaginary_text = string_substr(text, offset + length, total - offset - length);
    /* Only scalar tags may occur inside a complex record, so decoding cannot recurse without a bound. */
    const char *real_bytes = real_text ? string_c_str(real_text) : "";
    const char *imaginary_bytes = imaginary_text ? string_c_str(imaginary_text) : "";
    bool scalar = real_text && imaginary_text && *real_bytes != '7' && *imaginary_bytes != '7' &&
                  (*real_bytes != '8' || (string_byte_length(real_text) > 5 && real_bytes[4] != '7')) &&
                  (*imaginary_bytes != '8' || (string_byte_length(imaginary_text) > 5 && imaginary_bytes[4] != '7'));
    number_t real = scalar ? number_storage_decode(real_text) : NUM_NAN;
    number_t imaginary = scalar ? number_storage_decode(imaginary_text) : NUM_NAN;
    string_free(imaginary_text);
    string_free(real_text);
    if (!num_is_finite(real) || !num_is_finite(imaginary) || !num_is_real(real) || !num_is_real(imaginary)) {
        num_destroy(&imaginary);
        num_destroy(&real);
        return NUM_NAN;
    }
    number_t out = number_take(number_wrap_complex_parts(real, imaginary));
    if (num_is_finite(out))
        number_impl(&out)->value.cx->precision_bits = precision;
    return out;
}
