/**
 * @file numf_expint_short.c
 * @brief Bounded native exponential work and short E1 interpolation over generated Stieltjes moments.
 *
 * H(u)=A*exp(x)*E1(x), x=A*(1+u), has coefficients Dn=A^(n+1)*integral(exp(-t)/(A+t)^(n+1),t=0..infinity).
 * A checked dyadic reduction keeps |u|<1/31. Degree26 leaves less than2^-133 of absolute tail.
 * Coefficient, fixed-product and argument-reduction errors together stay below eight126-bit grid units.
 * H>1/32 throughout the region, giving a relative radius below2^-118. A bounded fixed-grid native
 * exponential and guarded arithmetic finish E1 without importing external numerical digits.
 * Other Numf compositions share the same reduced exponential and its explicit relative radius.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMF_EXPINT_INTERNAL_ACCESS
#include "numf_expint.h"
#define MARS_NUMF_EXPINT_DATA_INTERNAL_ACCESS
#include "numf_expint_data.h"

static unsigned __int128 pair(const uint64_t *words)
{
    return (unsigned __int128)words[0] | (unsigned __int128)words[1] << 64;
}

/* The floating estimate selects an integer only; native ln(2) and a checked residual determine digits.
 * On |r|<1/2 the degree28 exponential tail is below2^-130. Coefficient and product truncations,
 * the126-bit argument and160-bit range reduction fit nine grid units. Since exp(r)>1/2, the
 * relative radius is below2^-121; use2^-120 when combining this approximation with the moments. */
int numf_exponential_pair_value_work(const numf_t *source, bool negate, uint64_t digits[2], int64_t *scale)
{
    if (!source || !digits || !scale) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t input, residual;
    if (!numf_borrow(source, &input))
        return -1;
    if (!input.count) {
        digits[0] = 0;
        digits[1] = UINT64_C(1) << 62;
        *scale = -126;
        return 1;
    }
    if (numf_top(source) > 11 || numf_top(source) < -64)
        return 0;
    long double point = input.words[input.count - 1];
    if (input.count > 1)
        point += ldexpl((long double)input.words[input.count - 2], -64);
    point = ldexpl(point, (int)(input.scale + 64 * (input.count - 1)));
    if (input.negative != negate)
        point = -point;
    long exponent = (long)(point * 1.44269504088896340736L + (point < 0 ? -.5L : .5L));
    const numf_t *ln2 = numf_constant_borrow(NUMF_CONST_LN2, 160);
    numf_t *multiple = ln2 ? numf_with_long(ln2, exponent, NUMF_MULTIPLY, 160) : NULL;
    numf_t *negative = multiple ? numf_scaled(source, 0, negate, 160) : NULL;
    numf_t *reduced = negative ? numf_binary(negative, multiple, NUMF_SUBTRACT, 160) : NULL;
    int status = -1;
    if (!reduced || !numf_borrow(reduced, &residual))
        goto finish;
    if (numf_top(reduced) > -1) {
        status = 0;
        goto finish;
    }
    unsigned __int128 argument;
    if (!numf_grid_magnitude_126(&residual, &argument))
        goto finish;
    unsigned __int128 value = pair(numf_expint_exp_digits[28]);
    for (unsigned degree = 28; degree-- > 0;) {
        unsigned __int128 coefficient = pair(numf_expint_exp_digits[degree]);
        unsigned __int128 product = numf_grid_product_126(value, argument);
        if (residual.negative) {
            if (product > coefficient) {
                status = 0;
                goto finish;
            }
            value = coefficient - product;
        } else
            value = coefficient + product;
    }
    digits[0] = value;
    digits[1] = value >> 64;
    *scale = exponent - 126;
    status = 1;
finish:
    numf_free(multiple);
    numf_free(negative);
    numf_free(reduced);
    return status;
}

/* The final enclosing endpoints, rather than the polynomial midpoint alone, select acceptance. */
int numf_expint_e1_short(const numr_t *original, size_t precision, numf_t **result)
{
    if (!original || !result || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (precision > 106)
        return 0;
    numf_t *owned = NULL, *answer = NULL, *rounded = NULL;
    const numf_t *source = numr_float_operand(original, 160, &owned);
    numf_view_t input;
    int status = -1;
    unsigned row;
    uint64_t anchor_word;
    int64_t anchor_scale;
    if (!source || !numf_borrow(source, &input))
        goto finish;
    status = input.negative ? 0 : numf_expint_grid_select(source, &input, &row, &anchor_word, &anchor_scale);
    if (status <= 0)
        goto finish;
    status = -1;
    unsigned __int128 u;
    bool argument_negative;
    if (!numf_expint_grid_argument(&input, anchor_word, anchor_scale, &u, &argument_negative))
        goto finish;
    if (u > (((unsigned __int128)1 << 121) + 1)) {
        status = 0;
        goto finish;
    }
    const uint64_t (*digits)[2] = numf_expint_e1_digits + row * NUMF_EXPINT_SERIES_TERMS;
    unsigned __int128 value = pair(digits[u ? 26 : 0]);
    for (unsigned degree = u ? 26 : 0; degree-- > 0;) {
        unsigned __int128 coefficient = pair(digits[degree]), product = numf_grid_product_126(value, u);
        if (argument_negative)
            value = coefficient + product;
        else {
            if (product > coefficient) {
                status = 0;
                goto finish;
            }
            value = coefficient - product;
        }
    }
    uint64_t words[2] = {(uint64_t)value, value >> 64}, exponential[2], product[4], quotient[4];
    int64_t exponential_scale;
    size_t working = 192;
    status = numf_exponential_pair_value_work(source, true, exponential, &exponential_scale);
    if (status <= 0)
        goto finish;
    status = -1;
    num_integer_multiply_pair_span(product, words, exponential);
    size_t count = 4;
    while (count && !product[count - 1])
        --count;
    num_integer_divide_word_span(quotient, product, count, anchor_word);
    while (count && !quotient[count - 1])
        --count;
    answer = numf_from_words(quotient, count, exponential_scale - 126 - anchor_scale, false, working);
    if (!answer)
        goto finish;
    status = numf_round_relative(answer, (unsigned)(working - 116), precision, &rounded);
    if (status > 0) {
        *result = rounded;
        rounded = NULL;
    }
finish:
    numf_free(owned);
    numf_free(answer);
    numf_free(rounded);
    return status;
}
