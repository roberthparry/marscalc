/**
 * @file number_rational.c
 * @brief Exact rational registration, mixed arithmetic and ordinary number ownership.
 *
 * Reduced numq payloads use the same operation row and temporary-scope contract as
 * integers. Arithmetic cancels denominator GCDs or cross factors before products;
 * denominator-one results compact to existing integer representations. All operands
 * remain borrowed. Integer-only operations reject fractions through explicit slots.
 */
#include <errno.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

#if defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
_Static_assert(NUMBER_FLOAT == 11 && offsetof(number_backend_t, kind) == 32 &&
               offsetof(number_backend_t, clone) == 160,
               "Native ordinary floating entries use the registered kind and display callback");
#endif

static __attribute__((noinline)) number_t compact_integer(numq_t *value)
{
    number_t result = numq_numerator(value);
    numq_free(value);
    return result;
}

static __attribute__((noinline)) number_t publish_scoped(numq_t *value)
{
    number_t result = {{(uintptr_t)value, 0, (uintptr_t)&number_numq_backend}};
    if (!num_scope_register(result)) {
        numq_free(value);
        return (number_t){0};
    }
    return result;
}

/* Keep unscoped fractional results out of integer compaction and scope-registration call frames. */
number_t num_rational_publish(numq_t *value)
{
    if (!value)
        return (number_t){0};
    if (numq_is_integer(value))
        return compact_integer(value);
    if (num_scope_current)
        return publish_scoped(value);
    return (number_t){{(uintptr_t)value, 0, (uintptr_t)&number_numq_backend}};
}

/* Extract both parts before replacing either possibly aliased caller-owned output. */
bool num_get_fraction_parts(number_t value, number_t *numerator, number_t *denominator)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!num_integer_distinct_outputs(numerator, denominator) || !backend) {
        errno = EINVAL;
        return false;
    }
    number_t n, d;
    if (backend->kind >= NUMBER_FLOAT) {
        errno = EDOM;
        return false;
    }
    if (backend->kind == NUMBER_RATIONAL) {
        n = numq_numerator(num_payload(&value));
        d = num_is_valid(n) ? numq_denominator(num_payload(&value)) : (number_t){0};
    } else {
        n = num_clone(value);
        d = num_is_valid(n) ? num_create_from_long(1) : (number_t){0};
    }
    if (!num_is_valid(n) || !num_is_valid(d)) {
        num_destroy(&n);
        num_destroy(&d);
        return false;
    }
    if (num_is_valid(*numerator)) num_destroy(numerator);
    if (num_is_valid(*denominator)) num_destroy(denominator);
    *numerator = n;
    *denominator = d;
    return true;
}

/* Native fraction construction follows the same reduction and ownership policy as division. */
number_t num_create_from_frac(long numerator, long denominator)
{
    number_t n = num_create_from_long(numerator), d = num_create_from_long(denominator);
    number_t result = num_rational_publish(numq_create(n, d));
    num_destroy(&n);
    num_destroy(&d);
    return result;
}

/* Publish a replacement only after construction has succeeded. */
int num_set_frac(number_t *number, long numerator, long denominator)
{
    if (!number) {
        errno = EINVAL;
        return -1;
    }
    number_t value = num_create_from_frac(numerator, denominator);
    if (!num_is_valid(value))
        return -1;
    num_destroy(number);
    *number = value;
    return 0;
}

static void release_parts(number_t *values, size_t count)
{
    for (size_t i = 0; i < count; ++i)
        num_destroy(values + i);
}

static number_t quotient(number_t value, number_t common, number_t *owned)
{
    if (num_is_one(common))
        return value;
    *owned = num_divexact(value, common);
    return *owned;
}

static bool fraction_views(const number_t *value, number_integer_view_t *n, number_integer_view_t *d)
{
    const number_backend_t *backend = num_backend_of(value);
    if (!backend)
        return false;
    if (backend->kind == NUMBER_RATIONAL) {
        numq_view_t view;
        numq_borrow(num_payload(value), &view);
        *n = (number_integer_view_t){.words = view.numerator, .count = view.numerator_count,
                                     .negative = view.negative};
        *d = (number_integer_view_t){.words = view.denominator, .count = view.denominator_count};
        return true;
    }
    if (!num_integer_borrow(value, n))
        return false;
    *d = (number_integer_view_t){.count = 1, .native = {1}};
    d->words = d->native;
    return true;
}

static __attribute__((noinline)) number_t sum_wide_common(const number_t p[4], number_t common, bool subtract)
{
    number_t t[9] = {0}, result = {0};
    t[0] = common;
    t[1] = num_divexact(p[3], t[0]);
    t[2] = num_divexact(p[1], t[0]);
    if (!num_is_valid(t[1]) || !num_is_valid(t[2]))
        goto finish;
    t[3] = num_mul(p[0], t[1]);
    t[4] = num_mul(p[2], t[2]);
    if (!num_is_valid(t[3]) || !num_is_valid(t[4]))
        goto finish;
    t[5] = subtract ? num_sub(t[3], t[4]) : num_add(t[3], t[4]);
    if (!num_is_valid(t[5]))
        goto finish;
    t[6] = num_gcd(t[5], t[0]);
    if (!num_is_valid(t[6]))
        goto finish;
    number_t reduced_n = quotient(t[5], t[6], t + 7);
    if (!num_is_valid(reduced_n))
        goto finish;
    number_t owned_d = {0}, reduced_d = quotient(p[3], t[6], &owned_d);
    if (num_is_valid(reduced_d))
        t[8] = num_mul(t[2], reduced_d);
    num_destroy(&owned_d);
    if (num_is_valid(t[8]))
        result = num_rational_publish(numq_capture_canonical(reduced_n, t[8]));
finish:
    release_parts(t + 1, 8);
    return result;
}

static number_t sum_parts(const number_t p[4], const number_integer_view_t views[4], bool subtract)
{
    number_t common = num_integer_gcd_views(views + 1, views + 3), result = {0};
    number_integer_view_t divisor;
    if (!num_integer_borrow(&common, &divisor))
        return result;
    if (divisor.count == 1 && divisor.words[0] == 1)
        result = num_rational_publish(numq_capture_coprime_sum(views, subtract));
    else if (divisor.count == 1)
        result = num_rational_publish(numq_capture_word_sum(views, divisor.words[0], subtract));
    else
        result = sum_wide_common(p, common, subtract);
    num_destroy(&common);
    return result;
}

static __attribute__((noinline)) number_t product_wide_common(const number_t p[4], number_t first,
                                                              number_t second)
{
    number_t t[6] = {first, second}, result = {0};
    number_t a = quotient(p[0], t[0], t + 2), b = quotient(p[3], t[0], t + 3);
    number_t c = quotient(p[2], t[1], t + 4), d = quotient(p[1], t[1], t + 5);
    if (!num_is_valid(a) || !num_is_valid(b) || !num_is_valid(c) || !num_is_valid(d))
        goto finish;
    number_t reduced[4] = {a, d, c, b};
    number_integer_view_t factors[4];
    bool valid = true;
    for (size_t i = 0; i < 4; ++i)
        valid = num_integer_borrow(reduced + i, factors + i) && valid;
    if (valid)
        result = num_rational_publish(numq_capture_products(factors));
finish:
    release_parts(t + 2, 4);
    return result;
}

/* Complete equal magnitudes cancel regardless of their signs; signs stay on the unit factors. */
static bool equal_cross_magnitudes(const number_integer_view_t *left, const number_integer_view_t *right)
{
    return left->count && left->count == right->count && left->words[0] == right->words[0] &&
        left->words[left->count - 1] == right->words[right->count - 1] &&
        !memcmp(left->words, right->words, left->count * sizeof *left->words);
}

static number_t product_components(const number_t p[4], const number_integer_view_t views[4])
{
    bool cancelled[] = {equal_cross_magnitudes(views, views + 3), equal_cross_magnitudes(views + 2, views + 1)};
    number_integer_view_t reduced[4];
    number_t adjusted[4];
    uint64_t unit = 1;
    if (cancelled[0] || cancelled[1]) {
        memcpy(reduced, views, sizeof reduced);
        memcpy(adjusted, p, sizeof adjusted);
        const unsigned pairs[2][2] = {{0, 3}, {2, 1}};
        for (unsigned pair = 0; pair < 2; ++pair) {
            if (!cancelled[pair]) continue;
            for (unsigned part = 0; part < 2; ++part) {
                unsigned index = pairs[pair][part];
                bool negative = views[index].negative;
                reduced[index] = (number_integer_view_t){.words = &unit, .count = 1, .negative = negative};
                adjusted[index] = num_create_from_long(negative ? -1 : 1);
            }
        }
        views = reduced;
        p = adjusted;
    }
    number_t first = num_integer_gcd_views(views, views + 3);
    number_t second = num_integer_gcd_views(views + 2, views + 1), result = {0};
    number_integer_view_t a, b;
    if (!num_integer_borrow(&first, &a) || !num_integer_borrow(&second, &b))
        goto finish;
    if (a.count == 1 && b.count == 1 && a.words[0] == 1 && b.words[0] == 1)
        result = num_rational_publish(numq_capture_products(views));
    else if (a.count == 1 && b.count == 1)
        result = num_rational_publish(numq_capture_word_products(views, a.words[0], b.words[0]));
    else
        result = product_wide_common(p, first, second);
finish:
    num_destroy(&first);
    num_destroy(&second);
    return result;
}

static __attribute__((noinline)) number_t divide_components(const number_t p[4],
                                                             const number_integer_view_t views[4])
{
    if (!views[2].count) {
        errno = EDOM;
        return (number_t){0};
    }
    number_t inverted[4] = {p[0], p[1], p[3], p[2]};
    number_integer_view_t factors[4] = {views[0], views[1], views[3], views[2]};
    return product_components(inverted, factors);
}

static number_t product_parts(const number_t p[4], const number_integer_view_t views[4], bool divide)
{
    return divide ? divide_components(p, views) : product_components(p, views);
}

static number_t fraction_operation(number_t left, number_t right,
                                    number_integer_views_fn operation, bool option)
{
    number_integer_view_t views[4];
    if (!fraction_views(&left, views, views + 1) || !fraction_views(&right, views + 2, views + 3)) {
        errno = EINVAL;
        return (number_t){0};
    }
    return num_integer_apply_views(views, operation, option);
}

static number_t sum(const number_t *left, const number_t *right, bool subtract)
{
    bool matched;
    numq_t *result = numq_add_short(*left, *right, subtract, &matched);
    return matched ? num_rational_publish(result) : fraction_operation(*left, *right, sum_parts, subtract);
}

static number_t product(number_t left, number_t right, bool divide)
{
    /* A reduced owner's square remains reduced; bypass cross-cancellation and temporary integer handles. */
    if (!divide && left.storage[0] == right.storage[0] &&
        num_backend_of(&left)->kind == NUMBER_RATIONAL && num_backend_of(&right)->kind == NUMBER_RATIONAL)
        return num_rational_publish(numq_square(num_payload(&left)));
    bool matched;
    numq_t *result = numq_mul_short(left, right, divide, &matched);
    return matched ? num_rational_publish(result) : fraction_operation(left, right, product_parts, divide);
}

static number_t add(const number_t *left, const number_t *right)
{
    return sum(left, right, false);
}

static number_t subtract(const number_t *left, const number_t *right)
{
    return sum(left, right, true);
}

static number_t multiply(const number_t *left, const number_t *right)
{
    return product(*left, *right, false);
}

/* Exact division promotes integer operands only when their quotient needs a fraction. */
#if defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
number_t num_div_fallback(const number_t left, const number_t right)
#else
number_t num_div(const number_t left, const number_t right)
#endif
{
    const number_backend_t *a = num_backend_of(&left), *b = num_backend_of(&right);
    if (!a || !b) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (a->clone == num_display_clone || b->clone == num_display_clone)
        return num_display_binary(&left, &right, 3);
    if (a->kind == NUMBER_FLOAT && b->kind == NUMBER_FLOAT)
        return num_float_divide(&left, &right);
    if (a->kind <= NUMBER_I128 && b->kind <= NUMBER_I128) {
        if (a->kind == NUMBER_INTEGER && b->primitive)
            return numq_divide_integer_short(&left, &right);
        return num_rational_publish(numq_create(left, right));
    }
    if (a->kind >= NUMBER_FLOAT || b->kind >= NUMBER_FLOAT)
        return num_numeric_binary(&left, &right, NUMR_DIVIDE);
    return product(left, right, true);
}

static __attribute__((noinline)) number_t inverse_integer(number_t number)
{
    number_t one = num_create_from_long(1), result = num_div(one, number);
    num_destroy(&one);
    return result;
}

/* Invert the canonical payload directly when the argument is already a fraction. */
#if defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
number_t num_inv_fallback(const number_t number)
#else
number_t num_inv(const number_t number)
#endif
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    number_t result = backend->kind >= NUMBER_FLOAT ? num_numeric_inverse(&number) :
        backend->kind == NUMBER_RATIONAL ? num_rational_publish(numq_reciprocal(num_payload(&number))) :
                                           inverse_integer(number);
    return backend->clone == num_display_clone ? number_with_display(result, num_display_override(number)) : result;
}

/* Squaring retains exact components and normal integer compaction. */
#if defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
number_t num_sqr_fallback(const number_t number)
#else
number_t num_sqr(const number_t number)
#endif
{
    const number_backend_t *backend = num_backend_of(&number);
    if (backend && backend->kind == NUMBER_FLOAT && backend->clone != num_display_clone)
        return num_float_square(&number);
    return num_mul(number, number);
}

/* Compare by exact cross products, retaining a separate success channel for allocation failure. */
bool num_rational_compare(number_t left, number_t right, int *order)
{
    if (!order || !num_is_valid(left) || !num_is_valid(right)) {
        errno = EINVAL;
        return false;
    }
    int a = num_sign(left), b = num_sign(right);
    if (a != b || !a) {
        *order = (a > b) - (a < b);
        return true;
    }
    number_t p[4] = {0}, x = {0}, y = {0};
    bool ok = num_get_fraction_parts(left, p, p + 1) && num_get_fraction_parts(right, p + 2, p + 3);
    if (ok) {
        x = num_mul(p[0], p[3]);
        y = num_mul(p[2], p[1]);
        ok = num_is_valid(x) && num_is_valid(y);
    }
    if (ok)
        *order = num_cmp(x, y);
    num_destroy(&x);
    num_destroy(&y);
    release_parts(p, 4);
    return ok;
}

static int compare(const void *left, const void *right)
{
    number_t a = {{(uintptr_t)left, 0, (uintptr_t)&number_numq_backend}};
    number_t b = {{(uintptr_t)right, 0, (uintptr_t)&number_numq_backend}};
    int order = 0;
    num_rational_compare(a, b, &order);
    return order;
}

static number_t clone(number_t value)
{
    return num_rational_publish(numq_clone(num_payload(&value)));
}

static number_t with_sign(number_t value, number_sign_mode_t mode)
{
    const numq_t *source = num_payload(&value);
    bool negative = mode == NUMBER_SIGN_NEGATIVE || (mode == NUMBER_SIGN_REVERSE && numq_sign(source) > 0);
    return num_rational_publish(numq_copy_sign(source, negative));
}

static void destroy(number_t *value)
{
    if (!value)
        return;
    numq_t *payload = num_payload(value);
    if (num_scope_current)
        num_scope_forget(payload);
    numq_free(payload);
    *value = (number_t){0};
}

static bool set_long(number_t *value, long input)
{
    number_t replacement = num_create_from_long(input);
    if (!num_is_valid(replacement))
        return false;
    num_destroy(value);
    *value = replacement;
    return true;
}

static bool copy(number_t *result, const number_t *value)
{
    number_t replacement = clone(*value);
    if (!num_is_valid(replacement))
        return false;
    num_destroy(result);
    *result = replacement;
    return true;
}

static int sign(const number_t *value)
{
    return numq_sign(num_payload(value));
}

static char *to_text(const void *value)
{
    return numq_to_c_string(value);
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

static number_t reject_binary(const number_t *left, const number_t *right)
{
    (void)left;
    (void)right;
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

static bool reject_reusable(const void *left, const void *right, void *result)
{
    (void)left;
    (void)right;
    (void)result;
    errno = EDOM;
    return false;
}

static bool reject_divmod(const void *left, const void *right, void *q, void *r)
{
    (void)r;
    return reject_reusable(left, right, q);
}

const number_backend_t number_numq_backend = {
    .owned_binary = {
        [NUMBER_ADD]      = add,
        [NUMBER_SUBTRACT] = subtract,
        [NUMBER_MULTIPLY] = multiply,
        [NUMBER_GCD]      = reject_binary,
    },
    .kind = NUMBER_RATIONAL,
    .exact = true,
    .word_count = word_count,
    .word = word,
    .owned_bitwise = {reject_binary, reject_binary, reject_binary},
    .complement = reject_unary,
    .shift_left = reject_shift,
    .shift_right = reject_shift,
    .compare = compare,
    .with_sign = with_sign,
    .create = num_new,
    .from_long = num_create_from_long,
    .from_string = num_create_from_string,
    .clone = clone,
    .destroy = destroy,
    .set_long = set_long,
    .sign = sign,
    .to_text = to_text,
    .copy = copy,
    .binary = {reject_reusable, reject_reusable, reject_reusable, reject_reusable},
    .divmod = reject_divmod,
    .integer_root = reject_unary,
};
