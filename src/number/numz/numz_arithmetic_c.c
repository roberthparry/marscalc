/**
 * @file numz_arithmetic_c.c
 * @brief Portable owning sums, differences and bounded reusable integer arithmetic.
 *
 * Owning sums, differences and widened native products use shared result construction and
 * scope policy. Reusable entries receive general same/opposite-sign magnitudes,
 * bounded or ordered unequal inputs and
 * their effective signs, or normalised two-word products. These entries retain
 * exact arithmetic and transactional growth without native storage assumptions
 * or numerical dependencies.
 */
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_ARITHMETIC_INTERNAL_ACCESS
#include "numz_arithmetic.h"

/* Select portable capture of a proved wide native product with ordinary temporary-scope ownership. */
number_t numz_product_u128_owned(unsigned __int128 left, unsigned __int128 right, bool negative)
{
    return numz_product_u128_owned_fallback(left, right, negative);
}

/* Select direct portable bounded products and the shared mixed/unbounded ownership policy. */
number_t numz_mul_owned(const number_t *left, const number_t *right)
{
    return numz_mul_owned_fallback(left, right);
}

/* Select direct portable result construction through the concrete owning sum column. */
number_t numz_add_owned(const number_t *left, const number_t *right)
{
    return numz_add_owned_fallback(left, right);
}

/* Select direct portable result construction through the concrete owning difference column. */
number_t numz_sub_owned(const number_t *left, const number_t *right)
{
    return numz_sub_owned_fallback(left, right);
}

/* Keep portable same-effective-sign sums on the owner's exact, transactional path. */
bool numz_add_equal_signs_values(void *result, const void *left, const void *right, int sign)
{
    return numz_add_equal_signs_values_fallback(result, left, right, sign);
}

/* Keep portable magnitude comparison, cancellation and growth on their original owner path. */
bool numz_add_different_signs_values(void *result, const void *left, const void *right, int right_sign)
{
    return numz_add_different_signs_values_fallback(result, left, right, right_sign);
}

/* Keep portable bounded arithmetic on the owner's exact, transactional path. */
bool numz_add_pair_values(void *result, const void *left, const void *right, int right_sign)
{
    return numz_add_pair_values_fallback(result, left, right, right_sign);
}

/* Keep balanced three-word arithmetic on the owner's exact, transactional path. */
bool numz_add_triple_values(void *result, const void *left, const void *right, int right_sign)
{
    return numz_add_triple_values_fallback(result, left, right, right_sign);
}

/* Keep unequal portable combinations on the owner's transactional capacity policy. */
bool numz_combine_short_values(void *result, const void *large, const void *small,
                               int sign, bool add, size_t small_count)
{
    return numz_combine_short_values_fallback(result, large, small, sign, add, small_count);
}

/* Portable short products retain the owner's exact capacity and alias policy. */
bool numz_multiply_pair_values(const void *left, const void *right, void *result)
{
    return numz_multiply_pair_values_fallback(left, right, result);
}
