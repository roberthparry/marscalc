/**
 * @file number_modular.c
 * @brief Exact LCM, Bezout coefficients, modular inverses and modular powers.
 *
 * Extended reduction reuses verified GCD batches and caller-owned word buffers,
 * materialising only final results. Odd-modulus powers reuse scaled residue buffers
 * and cancel low words instead of dividing at every bit. Even moduli retain the
 * exact division-based path without creating unreduced large powers.
 * Multi-result ownership is committed only after all independent results exist.
 */
#include <errno.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_MODULAR_INTERNAL_ACCESS
#include "numz_modular.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"

/* Select bounded concrete products while retaining exact divide-before-multiply behaviour at every width. */
number_t num_lcm(const number_t a, const number_t b)
{
    if (!num_integer_storage(a) || !num_integer_storage(b))
        return (number_t){0};
    return numz_lcm_owned(a, b);
}

/* Borrow integer spans and materialise only the non-negative residue, without an owning quotient. */
number_t num_mod(const number_t number, const number_t modulus)
{
    if (!num_integer_storage(number) || !num_integer_storage(modulus)) {
        errno = EDOM;
        return (number_t){0};
    }
    return numz_mod_owned(number, modulus);
}

static bool reduce_coefficient(number_t a, number_t b, uint64_t *storage, size_t na, size_t nb,
                                number_t *gcd, number_t *coefficient)
{
    size_t count = na > nb ? na : nb, stride = 2 * count + 2;
    number_integer_view_t left, right;
    if (!num_integer_borrow(&a, &left) || !num_integer_borrow(&b, &right)) return false;
    if (na) memcpy(storage, left.words, na * sizeof(*storage));
    if (nb) memcpy(storage + stride, right.words, nb * sizeof(*storage));
    numz_gcdext_view_t view = numz_gcdext_magnitudes(storage, na, nb);
    if (!gcd && (view.gcd_count != 1 || view.gcd[0] != 1)) {
        errno = EDOM;
        return false;
    }
    bool negative = view.negative != left.negative;
    if (gcd) {
        *gcd = num_integer_from_words(view.gcd, view.gcd_count, false);
    } else if (negative && view.coefficient_count) {
        uint64_t *modulus = storage + 9 * stride, *difference = modulus + stride;
        if (nb) memcpy(modulus, right.words, nb * sizeof(*modulus));
        bool sign;
        view.coefficient_count = numz_multiply_difference(difference, modulus, nb,
                                                          view.coefficient, view.coefficient_count, &sign);
        view.coefficient = difference;
        negative = false;
    }
    *coefficient = num_integer_from_words(view.coefficient, view.coefficient_count, negative);
    return (!gcd || num_is_valid(*gcd)) && num_is_valid(*coefficient);
}

/* Small reductions use bounded automatic storage; wider inputs allocate one shared workspace. */
static bool extended_coefficient(number_t a, number_t b, number_t *gcd, number_t *coefficient)
{
    size_t na = num_word_count(&a), nb = num_word_count(&b), count = na > nb ? na : nb;
    if (count <= 1) {
        numz_gcdext_word_t result = numz_gcdext_word(num_word(&a, 0), num_word(&b, 0));
        if (!gcd && result.gcd != 1) {
            errno = EDOM;
            return false;
        }
        if (gcd)
            *gcd = num_integer_from_u128(result.gcd, false);
        *coefficient = num_integer_from_u128(result.coefficient, result.negative != (num_sign(a) < 0));
        return (!gcd || num_is_valid(*gcd)) && num_is_valid(*coefficient);
    }
    size_t required = numz_gcdext_storage_words(count);
    if (required == SIZE_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    bool automatic = required <= 1024;
    uint64_t small[automatic ? required : 1];
    uint64_t *storage = automatic ? small : malloc(required * sizeof(*storage));
    if (!storage)
        return false;
    bool ok = reduce_coefficient(a, b, storage, na, nb, gcd, coefficient);
    if (storage != small)
        free(storage);
    return ok;
}

/* The word-input identity needs only one double-width product and one exact bounded division. */
static number_t word_second_coefficient(number_t a, number_t b, number_t gcd, number_t x)
{
    __uint128_t product = (__uint128_t)num_word(&a, 0) * num_word(&x, 0);
    uint64_t g = num_word(&gcd, 0), divisor = num_word(&b, 0);
    bool negative_product = (num_sign(a) < 0) != (num_sign(x) < 0);
    bool negative = !negative_product && product > g;
    __uint128_t numerator = negative_product ? product + g : (negative ? product - g : g - product);
    uint64_t high = (uint64_t)(numerator >> 64), low = (uint64_t)numerator;
    uint64_t magnitude = high ? numz_divide_digit(high, low, divisor).quotient : low / divisor;
    return num_integer_from_u128(magnitude, negative != (num_sign(b) < 0));
}

/* Compute the complete extended Euclidean transaction before touching caller-owned outputs. */
int num_gcdext(const number_t a, const number_t b,
               number_t *gcd_out, number_t *x_out, number_t *y_out)
{
    if (!gcd_out || !x_out || !y_out || !num_integer_storage(a) || !num_integer_storage(b) ||
        !num_integer_distinct_outputs(gcd_out, x_out) || !num_integer_distinct_outputs(gcd_out, y_out) ||
        !num_integer_distinct_outputs(x_out, y_out)) {
        errno = EINVAL;
        return -1;
    }
    number_t gcd = {0}, x = {0}, y = {0};
    bool ok = extended_coefficient(a, b, &gcd, &x);
    if (ok && num_sign(b) && num_word_count(&a) <= 1 && num_word_count(&b) == 1) {
        y = word_second_coefficient(a, b, gcd, x);
        ok = num_is_valid(y);
    } else if (ok && num_sign(b)) {
        /* The Bezout identity makes this quotient exact; no independent remainder is required. */
        number_t difference = num_submul(gcd, a, x);
        if (num_is_valid(difference)) y = num_divexact(difference, b);
        ok = num_is_valid(y);
        num_destroy(&difference);
    } else if (ok) {
        y = num_new();
        ok = num_is_valid(y);
    }
    if (!ok) {
        num_destroy(&gcd);
        num_destroy(&x);
        num_destroy(&y);
        return -1;
    }
    if (num_is_valid(*gcd_out)) num_destroy(gcd_out);
    if (num_is_valid(*x_out)) num_destroy(x_out);
    if (num_is_valid(*y_out)) num_destroy(y_out);
    *gcd_out = gcd;
    *x_out = x;
    *y_out = y;
    return 0;
}

/* An inverse exists precisely when extended GCD produces one. */
number_t num_modinv(const number_t number, const number_t modulus)
{
    if (!num_integer_storage(number) || !num_integer_storage(modulus) || !num_sign(modulus)) {
        errno = EDOM;
        return (number_t){0};
    }
    if (num_word_count(&number) <= 1 && num_word_count(&modulus) == 1) {
        uint64_t m = num_word(&modulus, 0), inverse;
        if (!numz_modinv_word(num_word(&number, 0), m, &inverse)) {
            errno = EDOM;
            return (number_t){0};
        }
        if (inverse && num_sign(number) < 0)
            inverse = m - inverse;
        return num_integer_from_u128(inverse, false);
    }
    number_t result = {0};
    if (!extended_coefficient(number, modulus, NULL, &result))
        num_destroy(&result);
    return result;
}

static number_t word_powmod(number_t reduced, number_t exponent, uint64_t modulus)
{
    uint64_t base = num_word(&reduced, 0), result = 1 % modulus;
    size_t bits = num_bit_length(exponent);
    for (size_t i = 0; i < bits; ++i) {
        if (num_test_bit(exponent, i))
            result = (uint64_t)((unsigned __int128)result * base % modulus);
        if (i + 1 < bits)
            base = (uint64_t)((unsigned __int128)base * base % modulus);
    }
    return num_integer_from_words(&result, 1, false);
}

static bool multiply_reduce(number_t *result, number_t a, number_t b, number_t modulus)
{
    number_t product = num_mul(a, b), reduced = num_mod(product, modulus);
    num_destroy(&product);
    return num_integer_take(result, reduced);
}

static number_t powmod_division(number_t base, number_t exponent, number_t modulus)
{
    number_t reduced = num_mod(base, modulus);
    if (!num_is_valid(reduced))
        return reduced;
    if (num_word_count(&modulus) == 1) {
        number_t result = word_powmod(reduced, exponent, num_word(&modulus, 0));
        num_destroy(&reduced);
        return result;
    }
    number_t result = num_create_from_long(1);
    size_t bits = num_bit_length(exponent);
    bool ok = num_is_valid(result);
    for (size_t i = 0; ok && i < bits; ++i) {
        if (num_test_bit(exponent, i))
            ok = multiply_reduce(&result, result, reduced, modulus);
        if (ok && i + 1 < bits)
            ok = multiply_reduce(&reduced, reduced, reduced, modulus);
    }
    num_destroy(&reduced);
    if (!ok)
        num_destroy(&result);
    return result;
}

/* Select the reduction family once, retaining exact even-modulus behaviour and arbitrary-width exponents. */
number_t num_powmod(const number_t base, const number_t exponent, const number_t modulus)
{
    static number_t (*const methods[2])(number_t, number_t, number_t) = {
        [0] = powmod_division,
        [1] = numz_powmod_odd_owned,
    };
    if (!num_integer_storage(base) || !num_integer_storage(exponent) || !num_integer_storage(modulus) ||
        num_sign(exponent) < 0 || num_sign(modulus) <= 0) {
        errno = EDOM;
        return (number_t){0};
    }
    return methods[num_word(&modulus, 0) & 1](base, exponent, modulus);
}
