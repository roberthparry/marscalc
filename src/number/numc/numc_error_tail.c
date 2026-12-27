/**
 * @file numc_error_tail.c
 * @brief Direct complex complementary-error tail with a Stieltjes remainder majorant.
 *
 * The recurrence works96 bits wider than its requested budget. Its finite truncation uses
 * an outward continuant-gap bound; no subtraction from one forms a small complement. An
 * equivalent fraction with real n/2 numerators removes four full products from each backward
 * step. The shared quotient is retained for the one-time planning argument.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMC_ERROR_INTERNAL_ACCESS
#include "numc_error.h"

static __int128 pair_top(numf_t *const value[2])
{
    __int128 a = numf_top(value[0]), b = numf_top(value[1]);
    return a > b ? a : b;
}

static numf_t *magnitude_majorant(const numf_t *real, const numf_t *imaginary, size_t bits)
{
    numf_view_t a, b;
    if (!numf_borrow(real, &a) || !numf_borrow(imaginary, &b))
        return NULL;
    numf_t *parts[2] = {numf_scaled(real, 0, a.negative, bits),
                         numf_scaled(imaginary, 0, b.negative, bits)};
    numf_t *result = parts[0] && parts[1] ? numf_binary(parts[0], parts[1], NUMF_ADD, bits) : NULL;
    numf_clear(parts, 2);
    return result;
}

/* Only the term count is planned at128 bits. Inflated/deflated bounds cover capture and every
 * rounded planning product; a strict extra exponent supplies ample final product headroom. */
static int term_count(numf_t *const reciprocal[2], size_t working, unsigned *result)
{
    const size_t bits = 128;
    numf_t *upper = magnitude_majorant(reciprocal[0], reciprocal[1], bits);
    numf_t *lower = numf_with_precision(reciprocal[0], bits);
    numf_t *one = numf_small(1, bits), *epsilon = one ? numf_scaled(one, -60, false, bits) : NULL;
    numf_t *inflate = epsilon ? numf_binary(one, epsilon, NUMF_ADD, bits) : NULL;
    numf_t *deflate = epsilon ? numf_binary(one, epsilon, NUMF_SUBTRACT, bits) : NULL;
    numf_t *limit = numf_small(13, bits), *bound = numf_small(1, bits);
    int status = -1;
    if (!upper || !lower || !inflate || !deflate || !limit || !bound ||
        !numf_replace(&upper, numf_binary(upper, inflate, NUMF_MULTIPLY, bits)) ||
        !numf_replace(&lower, numf_binary(lower, deflate, NUMF_MULTIPLY, bits)) ||
        !numf_replace(&limit, numf_with_long(limit, 20, NUMF_DIVIDE, bits)))
        goto finish;
    for (unsigned count = 1; count < 100000; ++count) {
        numf_t *numerator = numf_with_long(upper, count, NUMF_MULTIPLY, bits);
        numf_t *denominator = numf_with_long(lower, count, NUMF_MULTIPLY, bits);
        numf_t *factor = NULL;
        if (!numerator || !denominator) {
            numf_free(numerator);
            numf_free(denominator);
            goto finish;
        }
        if (numf_order(numerator, limit) >= 0) {
            numf_free(numerator);
            numf_free(denominator);
            status = 0;
            goto finish;
        }
        bool ok = numf_replace(&denominator, numf_with_long(denominator, 1, NUMF_ADD, bits));
        factor = ok ? numf_binary(numerator, denominator, NUMF_DIVIDE, bits) : NULL;
        ok = factor && numf_replace(&bound, numf_binary(bound, factor, NUMF_MULTIPLY, bits));
        numf_free(numerator);
        numf_free(denominator);
        numf_free(factor);
        if (!ok)
            goto finish;
        if (numf_top(bound) < -(__int128)working - 64) {
            *result = count;
            status = 1;
            goto finish;
        }
    }
    status = 0;
finish:
    numf_free(upper);
    numf_free(lower);
    numf_free(one);
    numf_free(epsilon);
    numf_free(inflate);
    numf_free(deflate);
    numf_free(limit);
    numf_free(bound);
    return status;
}

static bool quotient(numf_t *const left[2], numf_t *const right[2], size_t bits, numf_t **result)
{
    const numf_t *a[2] = {left[0], left[1]}, *b[2] = {right[0], right[1]};
    return numc_quotient_work_parts(a, b, bits, result);
}

static bool product(numf_t *const left[2], numf_t *const right[2], size_t bits, numf_t **result)
{
    const numf_t *a[2] = {left[0], left[1]}, *b[2] = {right[0], right[1]};
    return numc_product_work_parts(a, b, bits, result);
}

static bool real_quotient(numf_t *const denominator[2], unsigned numerator, size_t bits, numf_t **result)
{
    numf_t *parts[3] = {numf_binary(denominator[0], denominator[0], NUMF_MULTIPLY, bits),
                         numf_binary(denominator[1], denominator[1], NUMF_MULTIPLY, bits)};
    parts[2] = parts[0] && parts[1] ? numf_binary(parts[0], parts[1], NUMF_ADD, bits) : NULL;
    numf_t *answer[2] = {0};
    bool ok = parts[2] != NULL;
    for (unsigned c = 0; c < 2 && ok; ++c) {
        answer[c] = numf_binary(denominator[c], parts[2], NUMF_DIVIDE, bits);
        ok = answer[c] && numf_replace(answer + c, numf_with_long(answer[c], numerator, NUMF_MULTIPLY, bits)) &&
             numf_replace(answer + c, numf_scaled(answer[c], -1, c != 0, bits));
    }
    numf_clear(parts, 3);
    if (!ok) {
        numf_clear(answer, 2);
        return false;
    }
    result[0] = answer[0];
    result[1] = answer[1];
    return true;
}

/* Return only an explicitly enclosed direct tail; unsupported arguments retain the existing path. */
int numc_error_tail_work(const numf_t *real, const numf_t *imaginary, size_t working,
                               numf_t **result, __int128 *error)
{
    if (!real || !imaginary || !result || !error || !num_precision_valid(working)) {
        errno = EINVAL;
        return -1;
    }
    if (working < 64 || working > 65400)
        return 0;
    size_t bits = working + 96;
    numf_view_t rv, iv;
    if (!numf_borrow(real, &rv) || !numf_borrow(imaginary, &iv))
        return -1;
    if (!rv.count || rv.negative || numf_top(real) < 3)
        return 0;
    numf_t *five = numf_small(5, bits), *absolute = numf_scaled(imaginary, 2, iv.negative, bits);
    if (!five || !absolute) {
        numf_free(five);
        numf_free(absolute);
        return -1;
    }
    bool eligible = numf_order(real, five) >= 0 && numf_order(absolute, real) <= 0;
    numf_free(five);
    numf_free(absolute);
    if (!eligible)
        return 0;
    numf_t *point[2] = {numf_with_precision(real, bits), numf_with_precision(imaginary, bits)};
    numf_t *square[2] = {0}, *twice[2] = {0}, *reciprocal[2] = {0}, *fraction[2] = {0};
    numf_t *unit[2] = {numf_small(1, bits), numf_small(0, bits)}, *prefactor[2] = {0}, *answer[2] = {0};
    int status = -1;
    if (!point[0] || !point[1] || !unit[0] || !unit[1] || !product(point, point, bits, square))
        goto finish;
    __int128 square_top = pair_top(square);
    for (unsigned c = 0; c < 2; ++c) {
        twice[c] = numf_scaled(square[c], 1, false, bits);
        if (!twice[c])
            goto finish;
    }
    if (!quotient(unit, twice, bits, reciprocal))
        goto finish;
    unsigned terms = 0;
    status = term_count(reciprocal, working, &terms);
    if (status <= 0)
        goto finish;
    status = -1;
    fraction[0] = numf_small(0, bits);
    fraction[1] = numf_small(0, bits);
    if (!fraction[0] || !fraction[1])
        goto finish;
    for (unsigned n = terms; n; --n) {
        numf_t *next[2] = {0};
        bool ok = numf_replace(fraction, numf_binary(fraction[0], point[0], NUMF_ADD, bits)) &&
                  numf_replace(fraction + 1, numf_binary(fraction[1], point[1], NUMF_ADD, bits)) &&
                  real_quotient(fraction, n, bits, next);
        if (!ok) {
            numf_clear(next, 2);
            goto finish;
        }
        numf_clear(fraction, 2);
        fraction[0] = next[0];
        fraction[1] = next[1];
    }
    if (!numf_replace(fraction, numf_binary(fraction[0], point[0], NUMF_ADD, bits)) ||
        !numf_replace(fraction + 1, numf_binary(fraction[1], point[1], NUMF_ADD, bits)) ||
        !real_quotient(fraction, 2, bits, answer))
        goto finish;
    for (unsigned c = 0; c < 2; ++c)
        if (!numf_replace(square + c, numf_scaled(square[c], 0, true, bits)))
            goto finish;
    if (!numc_elementary_work_parts(square[0], square[1], NUMF_EXP, bits, prefactor, prefactor + 1))
        goto finish;
    const numf_t *normaliser = numf_constant_borrow(NUMF_CONST_SQRT1ONPI, bits);
    for (unsigned c = 0; c < 2; ++c)
        if (!normaliser || !numf_replace(prefactor + c,
                                            numf_binary(prefactor[c], normaliser, NUMF_MULTIPLY, bits)))
            goto finish;
    numf_t *joined[2] = {0};
    bool ok = product(answer, prefactor, bits, joined);
    if (!ok) {
        numf_clear(joined, 2);
        goto finish;
    }
    __int128 peak = pair_top(prefactor) - numf_top(real) + 3;
    __int128 budget = peak - bits + 32 + 64u - (unsigned)__builtin_clzll(bits) +
                      2 * (32u - (unsigned)__builtin_clz(terms + 1)) + (square_top > 0 ? square_top : 0);
    __int128 rounding = pair_top(joined) - working + 2;
    if (rounding > budget)
        budget = rounding;
    numf_t *rounded[2] = {numf_with_precision(joined[0], working), numf_with_precision(joined[1], working)};
    numf_clear(joined, 2);
    if (!rounded[0] || !rounded[1]) {
        numf_clear(rounded, 2);
        goto finish;
    }
    result[0] = rounded[0];
    result[1] = rounded[1];
    *error = budget + 1;
    status = 1;
finish:
    numf_clear(point, 2);
    numf_clear(square, 2);
    numf_clear(twice, 2);
    numf_clear(reciprocal, 2);
    numf_clear(fraction, 2);
    numf_clear(unit, 2);
    numf_clear(prefactor, 2);
    numf_clear(answer, 2);
    return status;
}
