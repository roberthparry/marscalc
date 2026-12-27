/**
 * @file number_integer.c
 * @brief Exact real-value queries, comparisons, signed copies and integer construction helpers.
 *
 * Public operations share the representation table and its existing magnitude
 * kernels. Family implementations use declaration-only helpers for ownership
 * and exact word import, without exposing persistent numerical layouts. Narrow
 * imports share the canonical magnitude constructor rather than repeating its
 * signed-width selection and promotion policy. Concrete native integer conversions use exact casts
 * where possible and guarded native rounding otherwise, retaining an environment-independent fallback.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <string.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

/* Cleared destinations are admitted by the shared header; live outputs retain full ownership checks. */
bool num_integer_live_distinct(const number_t *left, const number_t *right)
{
    return !num_payload(left) || num_payload(left) != num_payload(right) || num_immortal_handle(left);
}

/* Capture a borrowed exact magnitude in its canonical native or owning representation. */
number_t num_integer_from_words(const uint64_t *words, size_t count, bool negative)
{
    if (!words && count)
        return (number_t){0};
    while (count && !words[count - 1])
        --count;
    if (count <= 2) {
        unsigned __int128 magnitude = count ? words[0] : 0;
        if (count == 2)
            magnitude |= (unsigned __int128)words[1] << 64;
        return num_integer_from_u128(magnitude, negative);
    }
    return numz_owned_words(words, count, negative);
}

bool num_integer_u128(number_t number, unsigned __int128 *magnitude)
{
    if (!magnitude || !num_integer_storage(number) || num_word_count(&number) > 2)
        return false;
    *magnitude = ((unsigned __int128)num_word(&number, 1) << 64) | num_word(&number, 0);
    return true;
}

bool num_integer_take(number_t *destination, number_t value)
{
    if (!destination || !num_is_valid(value)) {
        num_destroy(&value);
        return false;
    }
    num_destroy(destination);
    *destination = value;
    return true;
}

/* Numerical word kernels require actual integer storage, regardless of mathematical integrality. */
bool num_integer_storage(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    return backend && backend->kind <= NUMBER_I128;
}

/* Reuse exact ratio extraction so integral floating and real-axis values never pass floating owners to bit kernels. */
number_t num_integer_capture(number_t number)
{
    if (num_integer_storage(number)) return num_clone(number);
    NUM_SCOPE(scope);
    if (!num_is_real(number) || !num_is_integer(number)) { errno = EDOM; return (number_t){0}; }
    number_t real = num_real_part(number), numerator = {0}, denominator = {0};
    if (!number_real_fraction_parts(real, &numerator, &denominator) || !num_is_one(denominator)) {
        errno = EDOM;
        return (number_t){0};
    }
    return number_scope_result(&scope, numerator);
}

/* Integral floating values and real-valued complex containers are mathematical integers too. */
bool num_is_integer(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend)
        return false;
    if (backend->kind <= NUMBER_I128)
        return true;
    if (backend->kind == NUMBER_FLOAT)
        return numf_is_integer(num_payload(&number));
    if (backend->kind == NUMBER_COMPLEX) {
        const numc_t *value = num_payload(&number);
        const numr_t *imaginary = numc_component(value, NUMC_IMAGINARY);
        return !numr_is_named(imaginary) && numr_is_zero(imaginary) &&
               numr_is_integer(numc_component(value, NUMC_REAL));
    }
    numr_t real = num_real_borrow(number);
    return numr_is_integer(&real);
}

/* Every currently supported integer or rational has an exact mathematical value. */
bool num_is_exact(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    return backend && (backend->kind == NUMBER_COMPLEX ? numc_is_exact(num_payload(&number)) : backend->exact);
}

/* Both supported exact backends represent real values, including canonical unsigned zero. */
bool num_is_real(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    return backend && (backend->kind != NUMBER_COMPLEX || numc_is_real(num_payload(&number)));
}

/* Component flags combine independently; Numr deliberately prevents recursive complex values. */
static unsigned classification(number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) return NUMF_CLASS_INVALID;
    if (backend->kind == NUMBER_FLOAT) return numf_classification(num_payload(&number));
    if (backend->kind != NUMBER_COMPLEX) return NUMF_CLASS_FINITE;
    const numc_t *value = num_payload(&number);
    return classification(numr_borrow_number(numc_component(value, NUMC_REAL))) |
        classification(numr_borrow_number(numc_component(value, NUMC_IMAGINARY)));
}

/* Valid non-finite values remain distinct from cleared or destroyed handles. */
bool num_is_finite(const number_t number)
{
    return classification(number) == NUMF_CLASS_FINITE;
}

/* Match Number's NaN query for cleared handles while retaining independent Cartesian flags. */
bool num_is_nan(const number_t number)
{
    return (classification(number) & (NUMF_CLASS_NAN | NUMF_CLASS_INVALID)) != 0;
}

/* Both signs of infinity share one classification bit. */
bool num_is_inf(const number_t number)
{
    return (classification(number) & NUMF_CLASS_INFINITY) != 0;
}

/* Test validity separately so a cleared handle is not mistaken for zero. */
bool num_is_zero(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) return false;
    if (backend->primitive) return num_primitive_is_zero(&number);
    if (backend->kind == NUMBER_FLOAT) return numf_is_zero(num_payload(&number));
    if (backend->kind == NUMBER_COMPLEX) {
        const numc_t *z = num_payload(&number);
        return numr_is_zero(numc_component(z, NUMC_REAL)) && numr_is_zero(numc_component(z, NUMC_IMAGINARY));
    }
    return backend->sign(&number) == 0;
}

/* Recognise exact positive one directly from its normalised magnitude. */
bool num_is_one(const number_t number)
{
    if (num_is_valid(number) && num_backend_of(&number)->kind >= NUMBER_FLOAT) {
        int order = 1;
        return num_numeric_compare(number, num_create_from_long(1), &order) && order == 0;
    }
    return num_sign(number) == 1 && num_word_count(&number) == 1 && num_word(&number, 0) == 1;
}

/* Borrow backend comparison rather than constructing an arithmetic difference. */
int num_cmp(const number_t a, const number_t b)
{
    const number_backend_t *backend = num_backend_of(&a);
    if (!backend || !num_is_valid(b)) {
        errno = EINVAL;
        return 0;
    }
    return num_primitive_compare(&a, &b);
}

/* Invalid operands have no numerical equality relation. */
bool num_eq(const number_t a, const number_t b)
{
    if (!num_is_valid(a) || !num_is_valid(b))
        return false;
    if (num_backend_of(&a)->kind == NUMBER_COMPLEX || num_backend_of(&b)->kind == NUMBER_COMPLEX) {
        number_t ar = num_real_part(a), ai = num_imag_part(a);
        number_t br = num_real_part(b), bi = num_imag_part(b);
        bool equal = num_eq(ar, br) && num_eq(ai, bi);
        num_destroy(&ar);
        num_destroy(&ai);
        num_destroy(&br);
        num_destroy(&bi);
        return equal;
    }
    if (num_backend_of(&a)->kind == NUMBER_FLOAT || num_backend_of(&b)->kind == NUMBER_FLOAT) {
        int order;
        return num_numeric_compare(a, b, &order) && order == 0;
    }
    if (num_is_valid(a) && num_is_valid(b) &&
        (num_backend_of(&a)->kind == NUMBER_RATIONAL || num_backend_of(&b)->kind == NUMBER_RATIONAL)) {
        int order;
        return num_rational_compare(a, b, &order) && !order;
    }
    return num_is_valid(a) && num_is_valid(b) && num_cmp(a, b) == 0;
}

/* Test a strict ascending relation with the same invalid-input convention. */
bool num_lt(const number_t a, const number_t b)
{
    if (num_is_valid(a) && num_is_valid(b) &&
        (num_backend_of(&a)->kind >= NUMBER_FLOAT || num_backend_of(&b)->kind >= NUMBER_FLOAT)) {
        int order;
        return num_numeric_compare(a, b, &order) && order < 0;
    }
    if (num_is_valid(a) && num_is_valid(b) &&
        (num_backend_of(&a)->kind == NUMBER_RATIONAL || num_backend_of(&b)->kind == NUMBER_RATIONAL)) {
        int order;
        return num_rational_compare(a, b, &order) && order < 0;
    }
    return num_is_valid(a) && num_is_valid(b) && num_cmp(a, b) < 0;
}

/* Test ascending order including equality without allocating a difference. */
bool num_le(const number_t a, const number_t b)
{
    if (num_is_valid(a) && num_is_valid(b) &&
        (num_backend_of(&a)->kind >= NUMBER_FLOAT || num_backend_of(&b)->kind >= NUMBER_FLOAT)) {
        int order;
        return num_numeric_compare(a, b, &order) && order <= 0;
    }
    if (num_is_valid(a) && num_is_valid(b) &&
        (num_backend_of(&a)->kind == NUMBER_RATIONAL || num_backend_of(&b)->kind == NUMBER_RATIONAL)) {
        int order;
        return num_rational_compare(a, b, &order) && order <= 0;
    }
    return num_is_valid(a) && num_is_valid(b) && num_cmp(a, b) <= 0;
}

/* Reverse the primitive comparison for strict descending order. */
bool num_gt(const number_t a, const number_t b)
{
    return num_lt(b, a);
}

/* Reverse ascending comparison while retaining equality. */
bool num_ge(const number_t a, const number_t b)
{
    return num_le(b, a);
}

/* Integer conjugation preserves the real value and returns independent ownership. */
number_t num_conj(const number_t number)
{
    if (num_is_valid(number) && num_backend_of(&number)->kind == NUMBER_COMPLEX)
        return number_with_display(num_complex_publish(numc_conjugate(num_payload(&number))),
                                num_display_override(number));
    return num_clone(number);
}

/* Return the independently owned real component of an integer. */
number_t num_real_part(const number_t number)
{
    if (num_is_valid(number) && num_backend_of(&number)->kind == NUMBER_COMPLEX) {
        numr_t copy = numr_clone(numc_component(num_payload(&number), NUMC_REAL));
        return numr_kind(&copy) ? number_with_display(num_real_export(&copy),
                                                  num_component_display(number, false)) : (number_t){0};
    }
    return num_clone(number);
}

/* A valid integer has an exact zero imaginary component. */
number_t num_imag_part(const number_t number)
{
    if (num_is_valid(number) && num_backend_of(&number)->kind == NUMBER_COMPLEX) {
        numr_t copy = numr_clone(numc_component(num_payload(&number), NUMC_IMAGINARY));
        return numr_kind(&copy) ? number_with_display(num_real_export(&copy),
                                                  num_component_display(number, true)) : (number_t){0};
    }
    return num_is_valid(number) ? num_new() : (number_t){0};
}

/* Preserve exact real signs and scale finite Cartesian directions before their magnitude. */
number_t num_sgn(const number_t number)
{
    if (!num_is_valid(number)) return (number_t){0};
    if (num_is_nan(number)) return num_clone(NUM_NAN);
    if (num_is_real(number)) return num_create_from_long(num_sign(number));
    if (!num_is_finite(number)) return num_clone(NUM_NAN);
    NUM_SCOPE(scope);
    number_t real = num_real_part(number), imaginary = num_imag_part(number);
    if (num_is_zero(real)) return number_scope_result(&scope, num_mul(NUM_I, num_sgn(imaginary)));
    size_t precision = num_get_effective_prec_bits(number);
    if (precision < 106) precision = 106;
    real = num_const_prec(real, precision);
    imaginary = num_const_prec(imaginary, precision);
    number_t real_size = num_abs(real), imaginary_size = num_abs(imaginary);
    number_t scale = num_gt(real_size, imaginary_size) ? real_size : imaginary_size;
    number_t scaled = num_create_from_parts(num_div(real, scale), num_div(imaginary, scale));
    /* Normalisation uses the exact norm without inheriting abs()'s decimal presentation policy. */
    number_t magnitude = num_hypot(scaled, NUM_ZERO);
    return number_scope_result(&scope, num_div(scaled, magnitude));
}

/* Capture a native addend, then use the same exact arithmetic and promotion route. */
number_t num_add_long(const number_t number, long value)
{
    number_t native = num_create_from_long(value), result = num_add(number, native);
    num_destroy(&native);
    return result;
}

/* Capture a native multiplier without parsing decimal text. */
number_t num_mul_long(const number_t number, long value)
{
    number_t native = num_create_from_long(value), result = num_mul(number, native);
    num_destroy(&native);
    return result;
}

/* Inspect the normalised magnitude; zero needs no leading-zero operation. */
size_t num_bit_length(const number_t number)
{
    size_t count = num_word_count(&number);
    return count ? (count - 1) * 64 + 64u - (unsigned)__builtin_clzll(num_word(&number, count - 1)) : 0;
}

/* Keep exact integer rounding outside the scalar dispatch frame without changing its bit decisions. */
static __attribute__((noinline)) double integer_binary64(const number_t number)
{
    _Static_assert(sizeof(double) == sizeof(uint64_t) && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024,
                   "This conversion requires IEEE binary64");
    uint64_t encoded = num_sign(number) < 0 ? UINT64_C(1) << 63 : 0;
    if (!num_is_valid(number)) {
        errno = EINVAL;
        encoded = UINT64_C(0x7ff8000000000000);
    } else {
        size_t bits = num_bit_length(number);
        if (bits > 1024) {
            encoded |= UINT64_C(0x7ff0000000000000);
        } else if (bits) {
            size_t shift = bits > 53 ? bits - 53 : 0;
            size_t word = shift / 64;
            unsigned offset = (unsigned)(shift % 64);
            uint64_t leading = num_word(&number, word) >> offset;
            if (offset)
                leading |= num_word(&number, word + 1) << (64 - offset);
            if (bits < 53)
                leading <<= 53 - bits;
            if (shift) {
                bool guard = (num_word(&number, (shift - 1) / 64) >> ((shift - 1) % 64)) & 1;
                bool sticky = false;
                size_t lower = (shift - 1) / 64;
                for (size_t i = 0; i < lower; ++i)
                    sticky |= num_word(&number, i) != 0;
                unsigned rest = (unsigned)((shift - 1) % 64);
                if (rest)
                    sticky |= (num_word(&number, lower) & ((UINT64_C(1) << rest) - 1)) != 0;
                if (guard && (sticky || (leading & 1)))
                    ++leading;
                if (leading == (UINT64_C(1) << 53)) {
                    leading >>= 1;
                    ++bits;
                }
            }
            if (bits > 1024)
                encoded |= UINT64_C(0x7ff0000000000000);
            else
                encoded |= ((uint64_t)(bits - 1 + 1023) << 52) | (leading & UINT64_C(0x000fffffffffffff));
        }
    }
    double result;
    memcpy(&result, &encoded, sizeof(result));
    return result;
}

static double unsigned16_binary64(number_t number)
{
    return (double)(uint16_t)number.storage[0];
}

static double signed16_binary64(number_t number)
{
    return (double)(int16_t)number.storage[0];
}

static double unsigned32_binary64(number_t number)
{
    return (double)(uint32_t)number.storage[0];
}

static double signed32_binary64(number_t number)
{
    return (double)(int32_t)number.storage[0];
}

static double unsigned64_binary64(number_t number)
{
    return (double)(uint64_t)number.storage[0];
}

static double signed64_binary64(number_t number)
{
    return (double)(int64_t)number.storage[0];
}

static double unsigned128_binary64(number_t number)
{
    return (double)((unsigned __int128)number.storage[1] << 64 | number.storage[0]);
}

static double signed128_binary64(number_t number)
{
    return (double)(__int128)((unsigned __int128)number.storage[1] << 64 | number.storage[0]);
}

typedef struct {
    double (*convert)(number_t);
    bool exact;
} native_binary64_t;

/* Small casts are always exact; wider casts use the native instruction only in the requested rounding mode. */
static const native_binary64_t native_binary64[] = {
    [0] = {unsigned16_binary64,  true},
    [1] = {signed16_binary64,    true},
    [2] = {unsigned32_binary64,  true},
    [3] = {signed32_binary64,    true},
    [4] = {unsigned64_binary64,  false},
    [5] = {signed64_binary64,    false},
    [6] = {unsigned128_binary64, false},
    [7] = {signed128_binary64,   false},
};

/* Dispatch original storage without borrowing the integer implementation's large scratch frame. */
#if defined(MARS_NUMBER_PRIMITIVE_CONVERSION_NATIVE)
double num_to_double_fallback(const number_t number)
#else
double num_to_double(const number_t number)
#endif
{
    const number_backend_t *backend = num_backend_of(&number);
    if (backend && backend->kind == NUMBER_FLOAT) {
        const numf_t *value = backend->primitive ? NULL : num_payload(&number);
        return numf_to_double(value);
    }
    if (backend && backend->kind == NUMBER_COMPLEX)
        return num_numeric_double(number);
    if (backend && backend->kind == NUMBER_RATIONAL)
        return num_rational_double(number, NULL);
    if (backend) {
        unsigned native = (unsigned)backend->kind - NUMBER_U16;
        if (native < sizeof(native_binary64) / sizeof(*native_binary64)) {
            const native_binary64_t *policy = native_binary64 + native;
            if (policy->exact || fegetround() == FE_TONEAREST) return policy->convert(number);
        }
    }
    return integer_binary64(number);
}
