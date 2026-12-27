/**
 * @file numz_modular_word.c
 * @brief Exact word inverses for odd and even moduli.
 *
 * The shared Euclidean reduction keeps unsigned bounded coefficients;
 * even moduli recover their result through the same odd-modulus inverse.
 * No numerical owner or scratch allocation is required.
 */
#include <stdint.h>

#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_MODULAR_INTERNAL_ACCESS
#include "numz_modular.h"

/*
 * Exact native Euclidean inverse with quotient-one steps and a 32-bit division tail.
 *
 * Unsigned coefficient magnitudes alternate in sign and remain bounded by the
 * modulus divided by the GCD. Thus one native product and sum suffice at each
 * step without signed overflow or double-width coefficient arithmetic.
 */
/* Alternate coefficient signs while Euclidean remainders decrease strictly. */
static bool numz_modinv_odd(uint64_t value, uint64_t modulus, uint64_t *result)
{
    uint64_t a = modulus, b = value, previous = 0, current = 1;
    bool negative = true;
    while (a > UINT32_MAX && b) {
        uint64_t difference = a - b, quotient, remainder;
        if (difference < b) {
            quotient = 1;
            remainder = difference;
        } else {
            quotient = a / b;
            remainder = a % b;
        }
        uint64_t next = previous + quotient * current;
        previous = current;
        current = next;
        a = b;
        b = remainder;
        negative = !negative;
    }
    uint32_t small_a = (uint32_t)a, small_b = (uint32_t)b;
    while (small_b) {
        uint32_t difference = small_a - small_b, quotient, remainder;
        if (difference < small_b) {
            quotient = 1;
            remainder = difference;
        } else {
            quotient = small_a / small_b;
            remainder = small_a % small_b;
        }
        uint64_t next = previous + (uint64_t)quotient * current;
        previous = current;
        current = next;
        small_a = small_b;
        small_b = remainder;
        negative = !negative;
    }
    if (a > UINT32_MAX || small_a != 1)
        return false;
    *result = negative ? modulus - previous : previous;
    return true;
}

/*
 * Allocation-free modular inverses for odd and even native-word moduli.
 *
 * Odd moduli use a bounded native Euclidean kernel. An even modulus requires
 * an odd input; exchange the two roles, solve modulo that odd
 * input, then recover the requested inverse with one exactly divisible product.
 * Unsigned coefficient magnitudes and exact products avoid signed overflow.
 */
/* Keep every native input, coefficient and quotient in an exact bounded integer representation. */
bool numz_modinv_word(uint64_t value, uint64_t modulus, uint64_t *result)
{
    if (!modulus || !result)
        return false;
    if (modulus == 1) {
        *result = 0;
        return true;
    }
    value %= modulus;
    if (!value)
        return false;
    if (value == 1) {
        *result = 1;
        return true;
    }
    if (modulus & 1)
        return numz_modinv_odd(value, modulus, result);
    if (!(value & 1))
        return false;
    uint64_t reversed;
    if (!numz_modinv_odd(modulus % value, value, &reversed))
        return false;
    unsigned __int128 numerator = (unsigned __int128)modulus * reversed - 1;
    numz_digit_division_t quotient = numz_divide_digit((uint64_t)(numerator >> 64),
                                                      (uint64_t)numerator, value);
    *result = modulus - quotient.quotient;
    return true;
}
