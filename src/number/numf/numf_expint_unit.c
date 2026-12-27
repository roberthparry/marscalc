/**
 * @file numf_expint_unit.c
 * @brief Balanced exact summation for wide real Ei at either captured unit argument.
 *
 * The hypergeometric ratio k/(k+1)^2, with an optional negative sign, supplies exact native
 * integer products and sums. Balanced joins replace one full-width quotient per term. Only the
 * final exact ratio is captured into Numf; a factorial lower bound controls the omitted tail,
 * and growing Euler work completes the principal real value. No reference digits enter work.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_EXPINT_INTERNAL_ACCESS
#include "numf_expint.h"

typedef struct {
    number_t product;
    number_t denominator;
    number_t sum;
} block_t;

static void clear(block_t *block)
{
    num_destroy(&block->product);
    num_destroy(&block->denominator);
    num_destroy(&block->sum);
}

static bool split(size_t begin, size_t end, bool negative, block_t *result)
{
    if (end - begin == 1) {
        block_t leaf = {.product = num_create_from_long(negative ? -(long)begin : (long)begin)};
        if (num_is_valid(leaf.product))
            leaf.denominator = num_create_from_long((long)((begin + 1) * (begin + 1)));
        if (num_is_valid(leaf.denominator))
            leaf.sum = num_clone(leaf.product);
        if (!num_is_valid(leaf.product) || !num_is_valid(leaf.denominator) || !num_is_valid(leaf.sum)) {
            clear(&leaf);
            return false;
        }
        *result = leaf;
        return true;
    }
    size_t middle = begin + (end - begin) / 2;
    block_t left = {0}, right = {0}, joined = {0};
    number_t a = {0}, b = {0};
    bool ok = false;
    if (!split(begin, middle, negative, &left) || !split(middle, end, negative, &right))
        goto finish;
    joined.product = num_mul(left.product, right.product);
    if (!num_is_valid(joined.product))
        goto finish;
    joined.denominator = num_mul(left.denominator, right.denominator);
    if (!num_is_valid(joined.denominator))
        goto finish;
    a = num_mul(left.sum, right.denominator);
    if (!num_is_valid(a))
        goto finish;
    b = num_mul(left.product, right.sum);
    if (!num_is_valid(b))
        goto finish;
    joined.sum = num_add(a, b);
    if (!num_is_valid(joined.sum))
        goto finish;
    *result = joined;
    joined = (block_t){0};
    ok = true;
finish:
    clear(&left);
    clear(&right);
    clear(&joined);
    num_destroy(&a);
    num_destroy(&b);
    return ok;
}

/* Exact input identities select this route; ordinary nearby values retain their original bits. */
int numf_expint_unit_work(const numf_t *source, size_t working, numf_t **result, __int128 *error)
{
    if (!source || !result || !error || working < 32 || working > 65504) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t input;
    if (!numf_borrow(source, &input))
        return -1;
    if (working < 2048 || input.count != 1 || input.words[0] != 1 || input.scale)
        return 0;
    size_t precision = working + 32, terms = 32;
    /* n! >= (n/e)^n > (n/4)^n. Together with |tail|<2/(n+1)!,
     * this leaves over thirty fractional guard bits beyond the final ratio capture. */
    while (terms * (64u - (unsigned)__builtin_clzll(terms) - 3) < precision + 32)
        ++terms;
    block_t root = {0};
    number_t numerator = {0};
    numf_t *series = NULL, *answer = NULL;
    int status = -1;
    if (!split(1, terms, input.negative, &root))
        goto finish;
    numerator = num_add(root.denominator, root.sum);
    series = num_is_valid(numerator) ? numf_from_fraction(numerator, root.denominator, precision) : NULL;
    series = numf_scaled_take(series, 0, input.negative);
    const numf_t *euler = series ? numf_constant_borrow(NUMF_CONST_EULER_MASCHERONI, precision) : NULL;
    answer = series && euler ? numf_binary(series, euler, NUMF_ADD, precision) : NULL;
    if (!answer)
        goto finish;
    *result = answer;
    *error = 6 - (__int128)precision;
    answer = NULL;
    status = 1;
finish:
    clear(&root);
    num_destroy(&numerator);
    numf_free(series);
    numf_free(answer);
    return status;
}
