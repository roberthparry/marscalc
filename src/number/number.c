/**
 * @file number.c
 * @brief Representation-independent ownership and primitive arithmetic for number.
 *
 * The facade follows number_t's separation of backend operations from value ownership.
 * A single dense primitive table supplies concrete operation rows. Homogeneous arithmetic
 * dispatches through its owning row; mixed integer representations use the tested coercion
 * matrix. No numerical storage layout or arena is exposed here.
 */
#include <errno.h>
#include <ctype.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

/* Index primitive rows directly; the heap backend and unsupported kinds need no pointer registry. */
const number_backend_t *num_backend_for_kind(number_kind_t kind)
{
    unsigned index = (unsigned)kind - NUMBER_U16;
    if (index < NUMBER_I128 - NUMBER_U16 + 1)
        return &number_primitive_backends[index];
    if (kind == NUMBER_INTEGER)
        return &number_numz_backend;
    if (kind == NUMBER_RATIONAL)
        return &number_numq_backend;
    if (kind == NUMBER_FLOAT)
        return &number_numf_backend;
    return kind == NUMBER_COMPLEX ? &number_numc_backend : NULL;
}

/* Construct owning zero through the registered integer representation. */
number_t num_new(void)
{
    return (number_t){{0, 0, (uintptr_t)&number_primitive_backends[NUMBER_U16 - NUMBER_U16]}};
}

/* Construct an independently owned positive floating zero without changing the default policy. */
number_t num_new_with_prec_bits(size_t precision_bits)
{
    if (!num_precision_valid(precision_bits)) {
        errno = EINVAL;
        return (number_t){0};
    }
    return num_float_publish(numf_small(0, precision_bits));
}

/* Capture a native integer through its representation's constructor. */
#if !defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
number_t num_create_from_long(long value)
{
    if ((unsigned long)value <= UINT16_MAX)
        return (number_t){{(uintptr_t)value, 0, (uintptr_t)&number_primitive_backends[NUMBER_U16 - NUMBER_U16]}};
    if (value < 0 && value >= INT16_MIN)
        return (number_t){{(uint16_t)value, 0, (uintptr_t)&number_primitive_backends[NUMBER_I16 - NUMBER_U16]}};
    return num_primitive_from_long(value);
}
#endif

static number_t real_literal_bytes(const char *text)
{
    const unsigned char *first_byte = (const unsigned char *)text;
    if (first_byte && (*first_byte == '+' || *first_byte == '-'))
        ++first_byte;
    if (first_byte && (isalpha(*first_byte) || *first_byte == '@' || *first_byte >= 0x80)) {
        number_t special;
        if (num_constant_value(text, &special))
            return special;
    }
    if (first_byte && *first_byte >= 0x80)
        return numq_from_unicode(text);
    if (text && (strchr(text, '.') || strchr(text, 'e') || strchr(text, 'E')))
        return num_float_from_string(text);
    const char *slash = text ? strchr(text, '/') : NULL;
    if (!slash)
        return num_primitive_from_string(text);
    size_t length = (size_t)(slash - text);
    char local[128], *first = length < sizeof(local) ? local : malloc(length + 1);
    if (!first)
        return (number_t){0};
    memcpy(first, text, length);
    first[length] = '\0';
    number_t n = num_primitive_from_string(first), d = {0}, result = {0};
    if (first != local)
        free(first);
    if (num_is_valid(n))
        d = num_primitive_from_string(slash + 1);
    if (num_is_valid(d))
        result = num_div(n, d);
    num_destroy(&n);
    num_destroy(&d);
    return result;
}

/* Keep ordinary literal input allocation-free while accepting surrounding whitespace consistently. */
static number_t real_literal(const char *text)
{
    if (!text) { errno = EINVAL; return (number_t){0}; }
    while (isspace((unsigned char)*text)) ++text;
    size_t length = strlen(text), used = length;
    while (used && isspace((unsigned char)text[used - 1])) --used;
    if (used == length)
        return real_literal_bytes(text);
    char local[256], *copy = used < sizeof(local) ? local : malloc(used + 1);
    if (!copy) return (number_t){0};
    memcpy(copy, text, used); copy[used] = '\0';
    number_t result = real_literal_bytes(copy);
    if (copy != local) free(copy);
    return result;
}

/* A failed real literal may be the module's canonical Cartesian output. The scan is confined
 * to that cold path; exponent signs remain part of their original scalar component. */
static __attribute__((cold, noinline)) number_t complex_literal(const char *text)
{
    if (!text) { errno = EINVAL; return (number_t){0}; }
    size_t length = strlen(text);
    while (length && isspace((unsigned char)text[length - 1])) --length;
    if (!length || text[length - 1] != 'i') { errno = EINVAL; return (number_t){0}; }
    char local[256], *copy = length < sizeof(local) ? local : malloc(length + 1);
    if (!copy) return (number_t){0};
    memcpy(copy, text, length - 1); copy[length - 1] = '\0';
    char *first = copy;
    while (isspace((unsigned char)*first)) ++first;
    char *separator = NULL;
    for (char *at = first + (*first != '\0'); *at; ++at)
        if ((*at == '+' || *at == '-') && at[-1] != 'e' && at[-1] != 'E') separator = at;
    bool negative = separator && *separator == '-';
    char *imaginary = separator ? separator + 1 : first;
    if (separator) *separator = '\0';
    char *components[2] = {separator ? first : NULL, imaginary};
    for (unsigned k = 0; k < 2; ++k) if (components[k]) {
        while (isspace((unsigned char)*components[k])) ++components[k];
        char *end = components[k] + strlen(components[k]);
        while (end > components[k] && isspace((unsigned char)end[-1])) --end;
        *end = '\0';
        if (*components[k] == '(' && end > components[k] + 1 && end[-1] == ')') {
            ++components[k];
            end[-1] = '\0';
        }
    }
    errno = 0;
    number_t real = separator ? real_literal(components[0]) : NUM_ZERO;
    const char *imaginary_text = components[1];
    number_t ordinate = !*imaginary_text || !strcmp(imaginary_text, "+") ? NUM_ONE :
        !strcmp(imaginary_text, "-") ? NUM_NEG_ONE : real_literal(imaginary_text);
    if (negative && num_is_valid(ordinate)) {
        number_t negated = num_neg(ordinate);
        num_destroy(&ordinate); ordinate = negated;
    }
    number_t result = num_is_valid(real) && num_is_valid(ordinate) ? num_create_from_parts(real, ordinate) :
                                                                 (number_t){0};
    if (num_is_valid(result) && num_set_prec_bits(&result, num_get_default_prec_bits()))
        num_destroy(&result);
    num_destroy(&real); num_destroy(&ordinate);
    if (copy != local) free(copy);
    return result;
}

/* Scalar literals retain their original path; Cartesian output reparses exact components independently. */
number_t num_create_from_string(const char *text)
{
    number_t value = real_literal(text);
    return num_is_valid(value) ? value : complex_literal(text);
}

/* Parse before committing, so malformed literals leave the original value untouched. */
int num_set_from_string(number_t *number, const char *text)
{
    if (!number) {
        errno = EINVAL;
        return -1;
    }
    number_t replacement = num_create_from_string(text);
    if (!num_is_valid(replacement))
        return -1;
    num_destroy(number);
    *number = replacement;
    return 0;
}

/* Release through the payload's representation and clear the entire owning handle. */
void num_destroy(number_t *value)
{
    const number_backend_t *backend = num_backend_of(value);
    if (backend && !backend->primitive && !value->storage[1]) {
        backend->destroy(value);
        return;
    }
    if (value)
        *value = (number_t){0};
}

/* Replace a value through its current representation without changing storage policy. */
bool num_set_long_into(number_t *number, long value)
{
    const number_backend_t *backend = num_backend_of(number);
    if (num_immortal_handle(number)) {
        num_display_t display = num_display_override(*number);
        *number = number_with_display(num_create_from_long(value), display);
        return num_is_valid(*number);
    }
    return backend && backend->set_long(number, value);
}

/* Inspect numerical sign through the owning representation. */
int num_sign_of(const number_t *value)
{
    const number_backend_t *backend = num_backend_of(value);
    return backend ? backend->sign(value) : 0;
}

/* Keep owning clone temporaries out of the ordinary reusable-copy call frame. */
static __attribute__((cold, noinline)) bool copy_mixed(number_t *result, const number_t *value)
{
    const number_backend_t *backend = num_backend_of(value), *destination = num_backend_of(result);
    if (destination->kind == NUMBER_INTEGER && backend->kind <= NUMBER_I128) {
        if (!numz_copy_handle(value, result)) return false;
        if (backend->clone == num_display_clone || destination->clone == num_display_clone)
            *result = number_with_display(*result, num_display_kind(*value));
        return true;
    }
    number_t copy = backend->clone(*value);
    if (!num_is_valid(copy))
        return false;
    num_destroy(result);
    *result = copy;
    return true;
}

/* Copy numerically into compatible reusable storage, preserving its private arena policy. */
bool num_copy(number_t *result, const number_t *value)
{
    const number_backend_t *backend = num_backend_of(value), *destination = num_backend_of(result);
    if (!backend)
        return false;
    if (destination && (num_immortal_handle(result) || num_immortal_handle(value))) {
        number_t copy = num_clone(*value);
        if (!num_is_valid(copy))
            return false;
        num_destroy(result);
        *result = copy;
        return true;
    }
    if (__builtin_expect(backend == destination, 1))
        return backend->copy(result, value);
    return destination && copy_mixed(result, value);
}

/* Publish quotient and remainder only through compatible, distinct destination payloads. */
bool num_divmod_into(const number_t *dividend, const number_t *divisor,
                      number_t *quotient, number_t *remainder)
{
    return num_primitive_divmod(dividend, divisor, quotient, remainder);
}

/* Render through the numerical backend, without converting through a competitor representation. */
char *num_to_c_string(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) {
        errno = EINVAL;
        return NULL;
    }
    return backend->to_text(num_payload(&number));
}

/* Replace a live or cleared destination, using num_set_long()'s zero-success convention. */
int num_set_long(number_t *number, long value)
{
    if (!number)
        return -1;
    if (num_is_valid(*number))
        return num_set_long_into(number, value) ? 0 : -1;
    number_t result = num_create_from_long(value);
    if (!num_is_valid(result))
        return -1;
    *number = result;
    return 0;
}

/* Import private magnitudes through the existing concrete owner, promoting native storage only when needed. */
bool num_set_words(number_t *value, const uint64_t *words, size_t count, bool negative)
{
    const number_backend_t *backend = num_backend_of(value);
    if (!backend || (!words && count) || num_immortal_handle(value))
        return false;
    if (!backend->primitive && backend->kind != NUMBER_INTEGER) {
        errno = EDOM;
        return false;
    }
    if (!backend->primitive)
        return numz_import_words(value, words, count, negative);
    while (count && !words[count - 1])
        --count;
    if (count <= 2) {
        unsigned __int128 magnitude = count ? words[0] : 0;
        if (count == 2)
            magnitude |= (unsigned __int128)words[1] << 64;
        number_kind_t kind = num_primitive_kind(magnitude, negative);
        if (kind != NUMBER_INTEGER) {
            *value = num_primitive_from_bits(kind, negative ? 0 - magnitude : magnitude);
            return true;
        }
    }
    number_t replacement = number_numz_backend.create();
    if (!num_is_valid(replacement) || !numz_import_words(&replacement, words, count, negative)) {
        num_destroy(&replacement);
        return false;
    }
    *value = replacement;
    return true;
}

/* Read significant magnitude length through the concrete integer table. */
size_t num_word_count(const number_t *value)
{
    const number_backend_t *backend = num_backend_of(value);
    return backend ? backend->word_count(value) : 0;
}

/* Read an individual magnitude word without exposing any native union or heap layout. */
uint64_t num_word(const number_t *value, size_t index)
{
    const number_backend_t *backend = num_backend_of(value);
    return backend ? backend->word(value, index) : 0;
}
