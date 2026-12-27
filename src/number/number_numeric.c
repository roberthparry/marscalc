/**
 * @file number_numeric.c
 * @brief Public floating/complex ownership rows and mixed real-component arithmetic.
 *
 * These immutable backend rows preserve the existing integer ABI. Persistent complex values contain two
 * real-only numr components. Mixed arithmetic dispatches once at that boundary; exact components retain
 * their storage. Unsupported integer operations reject the new kinds before inspecting integer payloads.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

/* Bounded exact polynomial work shares checked Gaussian products before wider fallback. */
bool num_gaussian128_product(__int128 ar, __int128 ai, __int128 br, __int128 bi,
                              __int128 *real, __int128 *imaginary)
{
    if (!real || !imaginary || real == imaginary) { errno = EINVAL; return false; }
    __int128 ac, bd, ad, bc, r, i;
    bool ok = !__builtin_mul_overflow(ar, br, &ac) && !__builtin_mul_overflow(ai, bi, &bd) &&
              !__builtin_mul_overflow(ar, bi, &ad) && !__builtin_mul_overflow(ai, br, &bc) &&
              !__builtin_sub_overflow(ac, bd, &r) && !__builtin_add_overflow(ad, bc, &i);
    if (ok) { *real = r; *imaginary = i; }
    return ok;
}

/* Integer-valued finite and axial handles share the same checked C-int boundary as native integers. */
bool num_int_argument(number_t source, int *result)
{
    if (!result || !num_is_valid(source)) {
        errno = EINVAL;
        return false;
    }
    if (!num_is_real(source) || !num_is_integer(source)) {
        errno = EDOM;
        return false;
    }
    long integer;
    if (num_to_long(source, &integer)) {
        if (integer >= INT_MIN && integer <= INT_MAX) {
            *result = (int)integer;
            return true;
        }
    } else if (num_backend_of(&source)->kind >= NUMBER_RATIONAL) {
        double value = num_to_double(source);
        if (isfinite(value) && value >= INT_MIN && value <= INT_MAX) {
            *result = (int)value;
            return true;
        }
    }
    errno = EDOM;
    return false;
}

static __attribute__((noinline, cold)) number_t publish_complex_scoped(numc_t *value,
                                                                      const number_backend_t *backend)
{
    number_t result = num_wrap(value, backend);
    if (!num_scope_register(result)) {
        numc_free(value);
        return (number_t){0};
    }
    return result;
}

static number_t publish_complex(numc_t *value, const number_backend_t *backend)
{
    return value && num_scope_current ? publish_complex_scoped(value, backend) : num_wrap(value, backend);
}

/* Embedded component owners remain detached; the scope owns their containing root. */
number_t num_complex_publish(numc_t *value)
{
    return publish_complex(value, &number_numc_backend);
}

/* Integer presentation is known before publishing, without materialising another by-value root handle. */
number_t num_complex_publish_integral(numc_t *value)
{
    return value ? publish_complex(value, num_integral_backend(true)) : (number_t){0};
}

/* Cartesian products round before their sum, with no persistent intermediate root. */
int num_complex_accumulate(const number_t *accumulator, const number_t *left, const number_t *right,
                              bool subtract, number_t *result)
{
    numc_t *owner = NULL;
    int status = numc_accumulate_floats(num_payload(accumulator), num_payload(left), num_payload(right), subtract, &owner);
    if (!status) return 0;
    *result = num_complex_publish(owner);
    return num_is_valid(*result) ? 1 : -1;
}

numc_t *num_complex_copy(number_t value)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend)
        return NULL;
    if (backend->kind == NUMBER_COMPLEX)
        return numc_clone(num_payload(&value));
    numr_t real = num_real_borrow(value), zero = num_real_borrow(num_new());
    return numc_create(&real, &zero);
}

static size_t pair_precision(number_t a, number_t b)
{
    return number_pair_precision(a, b);
}

static number_t inverse_complex(const number_t *source)
{
    const numc_t *value = num_payload(source);
    size_t precision = numc_precision(value);
    return num_complex_publish(numc_inverse(value, precision ? precision : num_get_default_prec_bits()));
}

/* A unary reciprocal inherits its source budget; an exact literal one must not inject a new default. */
number_t num_numeric_inverse(const number_t *source)
{
    typedef number_t (*inverse_t)(const number_t *);
    static const inverse_t operations[NUMBER_KIND_COUNT] = {
        [NUMBER_FLOAT]   = num_float_inverse,
        [NUMBER_COMPLEX] = inverse_complex,
    };
    const number_backend_t *backend = num_backend_of(source);
    if (!backend || (unsigned)backend->kind >= NUMBER_KIND_COUNT || !operations[backend->kind]) {
        errno = EINVAL;
        return (number_t){0};
    }
    return operations[backend->kind](source);
}

/* The owned complex row has already established both representations before entering its callback. */
static number_t complex_binary_owned(const number_t *left, const number_t *right, numr_operation_t operation)
{
    const numc_t *x = num_payload(left), *y = num_payload(right);
    size_t xp = numc_precision(x), yp = numc_precision(y), precision = xp > yp ? xp : yp;
    if (!precision) precision = num_get_default_prec_bits();
    return num_complex_publish(numc_binary(x, y, operation, precision));
}

/* Keep collective and complex conversion owners outside the homogeneous floating call frame. */
static __attribute__((noinline)) number_t mixed_numeric_binary(const number_t *left, const number_t *right,
                                                               numr_operation_t operation,
                                                               const number_backend_t *a,
                                                               const number_backend_t *b)
{
    if (a->kind == NUMBER_COMPLEX && b->kind == NUMBER_COMPLEX)
        return complex_binary_owned(left, right, operation);
    size_t p = pair_precision(*left, *right);
    if (a->kind == NUMBER_COMPLEX || b->kind == NUMBER_COMPLEX) {
        bool scalar_left = b->kind == NUMBER_COMPLEX;
        numr_t scalar = num_real_borrow(scalar_left ? *left : *right);
        const numc_t *value = num_payload(scalar_left ? right : left);
        return num_complex_publish(numc_real_binary(value, &scalar, operation, scalar_left, p));
    }
    numr_t x = num_real_borrow(*left), y = num_real_borrow(*right);
    numr_t result = numr_binary(&x, &y, operation, p);
    return numr_kind(&result) ? num_real_export(&result) : (number_t){0};
}

number_t num_numeric_binary(const number_t *left, const number_t *right, numr_operation_t operation)
{
    const number_backend_t *a = num_backend_of(left), *b = num_backend_of(right);
    if (!a || !b || (unsigned)operation >= NUMR_OPERATION_COUNT) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (a->kind == NUMBER_FLOAT && b->kind == NUMBER_FLOAT &&
        a->clone != num_display_clone && b->clone != num_display_clone) {
        static const numf_operation_t columns[NUMR_OPERATION_COUNT] = {
            [NUMR_ADD]      = NUMF_ADD,
            [NUMR_SUBTRACT] = NUMF_SUBTRACT,
            [NUMR_MULTIPLY] = NUMF_MULTIPLY,
            [NUMR_DIVIDE]   = NUMF_DIVIDE,
        };
        return num_float_binary(left, right, columns[operation]);
    }
    return mixed_numeric_binary(left, right, operation, a, b);
}

bool num_numeric_compare(number_t left, number_t right, int *order)
{
    const number_backend_t *left_backend = num_backend_of(&left), *right_backend = num_backend_of(&right);
    if (!order || !left_backend || !right_backend) {
        errno = EINVAL;
        return false;
    }
    int saved = errno;
    errno = 0;
    if (left_backend->kind == NUMBER_FLOAT && right_backend->kind == NUMBER_FLOAT) {
        int comparison = numf_order(num_payload(&left), num_payload(&right));
        if (errno)
            return false;
        *order = comparison;
        errno = saved;
        return true;
    }
    number_t parts[2] = {0};
    number_t source[2] = {left, right};
    bool ok = order != NULL;
    for (unsigned i = 0; ok && i < 2; ++i) {
        const number_backend_t *backend = num_backend_of(&source[i]);
        ok = backend != NULL;
        if (ok && backend->kind == NUMBER_COMPLEX) {
            const numc_t *z = num_payload(&source[i]);
            ok = numc_is_real(z);
            if (ok) {
                numr_t copy = numr_clone(numc_component(z, NUMC_REAL));
                parts[i] = numr_kind(&copy) ? num_real_export(&copy) : (number_t){0};
                source[i] = parts[i];
                ok = num_is_valid(parts[i]);
            }
        }
    }
    if (ok) {
        const number_backend_t *a_backend = num_backend_of(source), *b_backend = num_backend_of(source + 1);
        if (a_backend->kind == NUMBER_FLOAT || b_backend->kind == NUMBER_FLOAT) {
            /* Mixed exact/finite relations use the same common floating point as arithmetic.
             * Two exact operands still compare without rounding, and no tolerance is introduced. */
            size_t precision = number_pair_precision(source[0], source[1]);
            numr_t a = num_real_borrow(source[0]), b = num_real_borrow(source[1]);
            numf_t *x = numr_float_copy(&a, precision), *y = numr_float_copy(&b, precision);
            errno = 0;
            int comparison = x && y ? numf_order(x, y) : 0;
            bool compared = x && y && !errno;
            numf_free(x);
            numf_free(y);
            if (compared) {
                *order = comparison;
                num_destroy(parts);
                num_destroy(parts + 1);
                errno = saved;
                return true;
            }
        }
        number_t a[2] = {0}, b[2] = {0}, x = {0}, y = {0};
        ok = number_real_fraction_parts(source[0], a, a + 1) &&
             number_real_fraction_parts(source[1], b, b + 1);
        if (ok) {
            x = num_mul(a[0], b[1]);
            y = num_mul(b[0], a[1]);
            ok = num_is_valid(x) && num_is_valid(y);
        }
        if (ok)
            *order = num_cmp(x, y);
        num_destroy(&a[0]);
        num_destroy(&a[1]);
        num_destroy(&b[0]);
        num_destroy(&b[1]);
        num_destroy(&x);
        num_destroy(&y);
    }
    num_destroy(&parts[0]);
    num_destroy(&parts[1]);
    if (!ok) {
        if (num_is_nan(left) || num_is_nan(right)) { errno = EDOM; return false; }
        bool left_infinite = num_is_inf(left), right_infinite = num_is_inf(right);
        if ((left_infinite || right_infinite) && num_is_real(left) && num_is_real(right)) {
            int first = num_sign(left), second = num_sign(right);
            *order = left_infinite && right_infinite ? (first > second) - (first < second) :
                left_infinite ? first : -second;
            errno = saved;
            return true;
        }
        if (!errno)
            errno = EDOM;
    } else
        errno = saved;
    return ok;
}

static number_t add(const number_t *a, const number_t *b)
{
    return complex_binary_owned(a, b, NUMR_ADD);
}

static number_t subtract(const number_t *a, const number_t *b)
{
    return complex_binary_owned(a, b, NUMR_SUBTRACT);
}

static number_t multiply(const number_t *a, const number_t *b)
{
    return complex_binary_owned(a, b, NUMR_MULTIPLY);
}

static number_t complex_clone(number_t value)
{
    return num_complex_publish(numc_clone(num_payload(&value)));
}

static void complex_destroy(number_t *value)
{
    void *payload = num_payload(value);
    if (num_scope_current)
        num_scope_forget(payload);
    numc_free(payload);
    *value = (number_t){0};
}

static number_t complex_sign_copy(number_t value, number_sign_mode_t mode)
{
    if (mode == NUMBER_SIGN_REVERSE)
        return num_complex_publish(numc_neg(num_payload(&value)));
    number_t result = num_hypot(value, NUM_ZERO);
    if (mode == NUMBER_SIGN_NEGATIVE) {
        number_t negative = num_neg(result);
        num_destroy(&result);
        result = negative;
    }
    return number_with_display(result, NUM_DISPLAY_FLOATING);
}

static int float_sign(const number_t *value)
{
    return numf_sign(num_payload(value));
}

static int complex_sign(const number_t *value)
{
    const numc_t *z = num_payload(value);
    if (numc_is_real(z))
        return numr_sign(numc_component(z, NUMC_REAL));
    errno = EDOM;
    return 0;
}

static int float_compare(const void *a, const void *b)
{
    return numf_order(a, b);
}

static int complex_compare(const void *a, const void *b)
{
    number_t x = num_wrap((void *)a, &number_numc_backend);
    number_t y = num_wrap((void *)b, &number_numc_backend);
    int order = 0;
    num_numeric_compare(x, y, &order);
    return order;
}

static bool set_long(number_t *value, long input)
{
    number_t replacement = num_create_from_long(input);
    num_destroy(value);
    *value = replacement;
    return true;
}

static bool copy(number_t *result, const number_t *value)
{
    number_t replacement = num_clone(*value);
    if (!num_is_valid(replacement))
        return false;
    num_destroy(result);
    *result = replacement;
    return true;
}

static char *float_text(const void *value)
{
    return num_float_text(value);
}

static char *complex_text(const void *value)
{
    return num_complex_text(value);
}

static size_t word_count(const number_t *value)
{
    (void)value;
    return 0;
}

static uint64_t word(const number_t *value, size_t index)
{
    (void)value;
    (void)index;
    return 0;
}

static number_t reject_binary(const number_t *a, const number_t *b)
{
    (void)a;
    (void)b;
    errno = EDOM;
    return (number_t){0};
}

static number_t reject_unary(number_t value)
{
    (void)value;
    errno = EDOM;
    return (number_t){0};
}

static number_t reject_shift(number_t value, long bits)
{
    (void)bits;
    return reject_unary(value);
}

static bool reject_reusable(const void *a, const void *b, void *r)
{
    (void)a;
    (void)b;
    (void)r;
    errno = EDOM;
    return false;
}

static bool reject_divmod(const void *a, const void *b, void *q, void *r)
{
    (void)r;
    return reject_reusable(a, b, q);
}

/* A positive finite decimal factor preserves each special coordinate independently. */
static numf_t *decimal_float_result(const numf_t *value, int exponent, size_t precision)
{
    return numf_classification(value) == NUMF_CLASS_FINITE ? numf_scaled_decimal(value, exponent, precision) :
                                                          numf_with_precision(value, precision);
}

/* Retain an ordinary input's exact dyadic and regenerate named inputs throughout decimal scaling. */
static number_t float_decimal_scale(number_t source, int exponent)
{
    const numf_t *value = num_payload(&source);
    return num_float_publish(decimal_float_result(value, exponent, numf_precision(value)));
}

/* Dispatch independent real components at the collective budget while retaining exact components. */
#if !defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
number_t num_complex_decimal_scale(number_t source, int exponent)
{
    return num_complex_publish(numc_scale_decimal((const numc_t *)source.storage[0], exponent));
}
#endif

/* Rows are explicit rather than macro-generated: supported and rejected operations are visible together. */
const number_backend_t number_numf_backend = {
    .owned_binary = {num_float_add, num_float_subtract, num_float_multiply, reject_binary},
    .kind = NUMBER_FLOAT,
    .word_count = word_count,
    .word = word,
    .owned_bitwise = {reject_binary, reject_binary, reject_binary},
    .complement = reject_unary,
    .shift_left = reject_shift,
    .shift_right = reject_shift,
    .compare = float_compare,
    .with_sign = num_float_with_sign,
    .create = num_new,
    .from_long = num_create_from_long,
    .from_string = num_create_from_string,
    .clone = num_float_clone,
    .destroy = num_float_destroy,
    .set_long = set_long,
    .sign = float_sign,
    .to_text = float_text,
    .copy = copy,
    .binary = {reject_reusable, reject_reusable, reject_reusable, reject_reusable},
    .divmod = reject_divmod,
    .multiply_pow10 = float_decimal_scale,
};

static number_backend_t inline_float_backend;
static pthread_once_t inline_float_once = PTHREAD_ONCE_INIT;

static void initialise_inline_float(void)
{
    inline_float_backend = number_numf_backend;
    inline_float_backend.inline_payload = true;
}

/* Inline finite values reuse every numerical operation while keeping their complete payload in the handle. */
const number_backend_t *num_float_inline_dispatch(void)
{
    pthread_once(&inline_float_once, initialise_inline_float);
    return &inline_float_backend;
}

const number_backend_t number_numc_backend = {
    .owned_binary = {add, subtract, multiply, reject_binary},
    .kind = NUMBER_COMPLEX,
    .word_count = word_count,
    .word = word,
    .owned_bitwise = {reject_binary, reject_binary, reject_binary},
    .complement = reject_unary,
    .shift_left = reject_shift,
    .shift_right = reject_shift,
    .compare = complex_compare,
    .with_sign = complex_sign_copy,
    .create = num_new,
    .from_long = num_create_from_long,
    .from_string = num_create_from_string,
    .clone = complex_clone,
    .destroy = complex_destroy,
    .set_long = set_long,
    .sign = complex_sign,
    .to_text = complex_text,
    .copy = copy,
    .binary = {reject_reusable, reject_reusable, reject_reusable, reject_reusable},
    .divmod = reject_divmod,
    .multiply_pow10 = num_complex_decimal_scale,
};
