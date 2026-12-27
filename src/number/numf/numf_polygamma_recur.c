/**
 * @file numf_polygamma_recur.c
 * @brief Shared reciprocal-power recurrence and exact rising-polynomial blocks for Gamma derivatives.
 *
 * Positive finite recurrence sums use the Gamma family's exact consecutive-product coefficients.
 * Polynomial derivatives and Newton identities reduce the number of full-width divisions. Small
 * remainders retain direct positive accumulation. Scratch is local to the finite workspace and no
 * external numerical implementation supplies a coefficient or result.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

/* Positive reciprocal powers admit direct accumulation without a growing rational tree.
 * Every shift keeps its guarded source and the family error radius includes accumulated work ulps. */
static numf_t *reciprocal_sum(const numf_t *x, size_t count, unsigned power, size_t precision)
{
    numf_t *at = numf_with_precision(x, precision), *one = numf_small(1, precision);
    numf_t *sum = one ? numf_small(0, precision) : NULL;
    for (size_t i = 0; at && sum && i < count; ++i) {
        numf_t *denominator = numf_with_precision(at, precision);
        bool square_power = power > 3 && !(power & (power - 1));
        for (unsigned p = 1; denominator && p < power; p = square_power ? p * 2 : p + 1) {
            if (!numf_replace(&denominator,
                numf_binary(denominator, square_power ? denominator : at, NUMF_MULTIPLY, precision))) {
                numf_free(denominator);
                denominator = NULL;
            }
        }
        numf_t *term = denominator ? numf_binary(one, denominator, NUMF_DIVIDE, precision) : NULL;
        numf_free(denominator);
        if (!term || !numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, precision))) {
            numf_free(term);
            numf_free(sum);
            sum = NULL;
            break;
        }
        numf_free(term);
        if (i + 1 < count && !numf_replace(&at, numf_with_long(at, 1, NUMF_ADD, precision))) {
            numf_free(sum);
            sum = NULL;
        }
    }
    if (!at) {
        numf_free(sum);
        sum = NULL;
    }
    numf_free(at);
    numf_free(one);
    return sum;
}

/* Differentiate the shared exact rising polynomial before numerical substitution. All
 * polynomial terms are positive; Newton's identities lose at most O(power*log(length)) bits. */
static numf_t *reciprocal_blocks(const numf_t *x, size_t count, unsigned power, size_t precision)
{
    enum { LENGTH = 16 };
    numf_t *powers[LENGTH + 1] = {numf_small(1, precision), numf_with_precision(x, precision)};
    numf_t *total = powers[0] && powers[1] ? numf_small(0, precision) : NULL;
    for (unsigned d = 2; total && d <= LENGTH; ++d) {
        powers[d] = numf_binary(powers[d - 1], x, NUMF_MULTIPLY, precision);
        if (!powers[d]) {
            numf_free(total);
            total = NULL;
        }
    }
    for (size_t block = 0; total && block < count / LENGTH; ++block) {
        const number_t *coefficients = numf_rising_block(LENGTH, block);
        numf_t *derivatives[18] = {0}, *sums[18] = {0}, *inverse = NULL;
        bool valid = coefficients != NULL;
        for (unsigned order = 0; valid && order <= power; ++order) {
            derivatives[order] = numf_small(0, precision);
            valid = derivatives[order] != NULL;
            for (unsigned d = order; valid && d <= LENGTH; ++d) {
                unsigned long factor = 1;
                for (unsigned k = 1; k <= order; ++k)
                    factor = factor * (d - k + 1) / k;
                number_t scaled = factor != 1 ? num_mul_long(coefficients[d], (long)factor) : (number_t){0};
                const number_t *coefficient = factor == 1 ? coefficients + d : &scaled;
                number_integer_view_t integer;
                numf_view_t floating;
                valid = num_integer_borrow(coefficient, &integer) && numf_borrow(powers[d - order], &floating);
                numf_view_t exact = {.words = valid ? integer.words : NULL,
                                     .count = valid ? integer.count : 0, .precision = precision};
                numf_t *term = valid ? numf_binary_views(&floating, &exact, NUMF_MULTIPLY, precision) : NULL;
                valid = term && numf_replace(derivatives + order,
                    numf_binary(derivatives[order], term, NUMF_ADD, precision));
                numf_free(term);
                num_destroy(&scaled);
            }
        }
        numf_t *one = valid ? numf_small(1, precision) : NULL;
        inverse = one ? numf_binary(one, derivatives[0], NUMF_DIVIDE, precision) : NULL;
        numf_free(one);
        valid = inverse != NULL;
        for (unsigned order = 1; valid && order <= power; ++order) {
            valid = numf_replace(derivatives + order,
                numf_binary(derivatives[order], inverse, NUMF_MULTIPLY, precision));
            sums[order] = valid ? numf_with_long(derivatives[order], order, NUMF_MULTIPLY, precision) : NULL;
            if (sums[order] && !(order & 1))
                sums[order] = numf_scaled_take(sums[order], 0, true);
            valid = sums[order] != NULL;
            for (unsigned k = 1; valid && k < order; ++k) {
                numf_t *term = numf_binary(derivatives[k], sums[order - k], NUMF_MULTIPLY, precision);
                valid = term && numf_replace(sums + order,
                    numf_binary(sums[order], term, k & 1 ? NUMF_ADD : NUMF_SUBTRACT, precision));
                numf_free(term);
            }
        }
        if (!valid || !numf_replace(&total, numf_binary(total, sums[power], NUMF_ADD, precision))) {
            numf_free(total);
            total = NULL;
        }
        numf_free(inverse);
        numf_clear(derivatives, power + 1);
        numf_clear(sums, power + 1);
    }
    if (total && count % LENGTH) {
        numf_t *start = numf_with_long(x, (long)(count / LENGTH * LENGTH), NUMF_ADD, precision);
        numf_t *tail = start ? reciprocal_sum(start, count % LENGTH, power, precision) : NULL;
        numf_free(start);
        if (!tail || !numf_replace(&total, numf_binary(total, tail, NUMF_ADD, precision))) {
            numf_free(total);
            total = NULL;
        }
        numf_free(tail);
    }
    numf_clear(powers, LENGTH + 1);
    return total;
}

static unsigned length_bits(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

/* For sixteen positive reciprocals bounded by a, e_k<=binomial(16,k)*a^k and p_j>=a^j.
 * Forward error in the Newton recurrence is bounded by 2^16*64^power work ulps; positivity
 * bounds derivative evaluation and division before that recurrence. Guard bits also cover summing
 * count terms. The wider arithmetic then contributes less than one final working ulp, including
 * final rounding. The enclosing caller separately retains source-capture uncertainty. */
static numf_t *positive_reciprocals(const numf_t *x, size_t count, unsigned power,
                                     size_t precision, bool guarded)
{
    if (precision < 512 || count < 32)
        return reciprocal_sum(x, count, power, precision);
    size_t extra = guarded ? 32 + 8 * power + length_bits(count + 1) : 0;
    if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
        errno = EOVERFLOW;
        return NULL;
    }
    numf_t *value = reciprocal_blocks(x, count, power, precision + extra);
    if (value && extra && !numf_replace(&value, numf_with_precision(value, precision))) {
        numf_free(value);
        return NULL;
    }
    return value;
}

/* A finite negative prefix reverses into positive consecutive magnitudes. Splitting at zero keeps
 * every polynomial evaluation positive, including when the final two sums almost cancel. */
numf_t *numf_polygamma_reciprocals(const numf_t *x, size_t count, unsigned power, size_t precision,
                                    __int128 *error)
{
    if (!count) {
        if (error)
            *error = INT64_MIN;
        return numf_small(0, precision);
    }
    numf_view_t source;
    if (!numf_borrow(x, &source))
        return NULL;
    if (!source.negative) {
        numf_t *value = positive_reciprocals(x, count, power, precision, error != NULL);
        if (value && error)
            *error = numf_top(value) - precision + 8 + length_bits(count) + length_bits(power);
        return value;
    }
    number_t nearest = numf_nearest_integer(x);
    long integer = 0;
    bool valid = num_is_valid(nearest) && num_to_long(nearest, &integer);
    num_destroy(&nearest);
    if (!valid)
        return NULL;
    if (integer == LONG_MIN) {
        errno = EOVERFLOW;
        return NULL;
    }
    numf_t *v[5] = {numf_with_long(x, -integer, NUMF_ADD, precision)};
    numf_t *result = NULL;
    numf_view_t distance;
    if (!v[0] || !numf_borrow(v[0], &distance))
        goto finish;
    size_t prefix = (size_t)-integer + distance.negative;
    if (prefix > count || prefix > LONG_MAX) {
        errno = EINVAL;
        goto finish;
    }
    numf_free(v[0]);
    v[0] = numf_with_long(x, (long)prefix, NUMF_ADD, precision);
    v[1] = v[0] ? numf_scaled(v[0], 0, true, precision) : NULL;
    if (!v[1] || !numf_replace(v + 1, numf_with_long(v[1], 1, NUMF_ADD, precision)))
        goto finish;
    v[2] = positive_reciprocals(v[1], prefix, power, precision, true);
    v[3] = v[2] ? positive_reciprocals(v[0], count - prefix, power, precision, true) : NULL;
    if (!v[3])
        goto finish;
    __int128 peak = numf_top(v[2]) > numf_top(v[3]) ? numf_top(v[2]) : numf_top(v[3]);
    __int128 minimum = numf_top(v[0]) < numf_top(v[1]) ? numf_top(v[0]) : numf_top(v[1]);
    __int128 loss = numf_top(x) - minimum;
    if (loss < 0)
        loss = 0;
    result = numf_binary(v[3], v[2], power & 1 ? NUMF_SUBTRACT : NUMF_ADD, precision);
    if (result && error)
        *error = peak - precision + loss + 10 + length_bits(count) + length_bits(power);
finish:
    numf_clear(v, 5);
    return result;
}
