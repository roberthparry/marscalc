/**
 * @file numf_logint_short.c
 * @brief Isolated certified short Li composition using scaled-Ei and Stieltjes interpolation.
 *
 * The original positive argument multiplies exp(-t)*Ei(t) when t=log(x)>0, or the
 * scaled E1 moment when t=-log(x)>0. This removes the intermediate exponential.
 * A126-bit integer grid, original128-bit logarithm enclosure and final endpoint
 * rounding bound every approximation. Ambiguous endpoints decline to the full composition.
 *
 * The128-bit logarithm and exact anchor reduction perturb u by less than1.6 units of2^-126.
 * Stieltjes coefficients have magnitude at most one and |H'(u)|<2 on |u|<1/31. Coefficient,
 * product and omitted-tail errors therefore fit eight grid units. For positive t, the integral
 * representation of exp(-t)*Ei(t) bounds its modulus by16 on the complex circle |u|=1/2;
 * consequently |c[n]|<=16*2^n and |F'(u)|<37. All errors fit64 grid units. When t>=8,
 * 0<F(t)<2/t bounds the derivative by3.2, reducing the combined budget below16 units.
 * The final absolute radii additionally cover capture of the original argument at160 bits,
 * its integer product/division and192-bit conversion, with at least another factor of two.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_EXPINT_INTERNAL_ACCESS
#include "numf_expint.h"
#define MARS_NUMF_LOGINT_DATA_INTERNAL_ACCESS
#include "numf_logint_data.h"
#define MARS_NUMF_EXPINT_DATA_INTERNAL_ACCESS
#include "numf_expint_data.h"

static unsigned __int128 pair(const uint64_t *words)
{
    return (unsigned __int128)words[0] | (unsigned __int128)words[1] << 64;
}

static bool interpolate(const uint64_t (*digits)[2], uint64_t signs, unsigned degree,
                        unsigned __int128 u, bool argument_negative,
                        unsigned __int128 *output, bool *negative)
{
    unsigned __int128 value = pair(digits[degree]);
    bool sign = (signs >> degree) & 1;
    while (degree-- > 0) {
        unsigned __int128 coefficient = pair(digits[degree]), product = numf_grid_product_126(value, u);
        bool coefficient_sign = (signs >> degree) & 1;
        sign ^= argument_negative;
        if (sign == coefficient_sign) {
            if (product > ~(unsigned __int128)0 - coefficient)
                return false;
            value = coefficient + product;
        } else if (coefficient >= product) {
            value = coefficient - product;
            sign = coefficient_sign;
        } else
            value = product - coefficient;
    }
    *output = value;
    *negative = sign;
    return true;
}

/* Li=x*F(log(x)), or -x/A*H(-log(x)); no approximate exponential is needed. */
int numf_logint_short_work(const numf_t *source, const numf_t *logarithm, size_t precision, numf_t **result)
{
    if (!source || !logarithm || !result || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (precision > 106)
        return 0;
    numf_view_t x, t;
    if (!numf_borrow(source, &x) || !numf_borrow(logarithm, &t))
        return -1;
    if (!x.count || x.negative || x.count > 3)
        return 0;
    unsigned row;
    uint64_t anchor_word;
    int64_t anchor_scale;
    int status = numf_expint_grid_select(logarithm, &t, &row, &anchor_word, &anchor_scale);
    if (status <= 0)
        return status;
    unsigned __int128 u, polynomial;
    bool argument_negative, negative;
    if (!numf_expint_grid_argument(&t, anchor_word, anchor_scale, &u, &argument_negative))
        return -1;
    if (u > (((unsigned __int128)1 << 121) + 1))
        return 0;
    const uint64_t (*digits)[2] = t.negative ? numf_expint_e1_digits + row * NUMF_EXPINT_SERIES_TERMS :
        numf_logint_digits + row * NUMF_LOGINT_TERMS;
    uint64_t signs = t.negative ? UINT64_C(0xaaaaaaaaaaaaaaaa) : numf_logint_signs[row];
    unsigned degree = 0;
    if (u) {
        unsigned bits = u >> 64 ? 128u - (unsigned)__builtin_clzll((uint64_t)(u >> 64)) :
                                 64u - (unsigned)__builtin_clzll((uint64_t)u);
        unsigned decay = 126 - bits - !t.negative, needed = t.negative ? 134 : 135;
        degree = (needed + decay - 1) / decay - 1;
        unsigned maximum = t.negative ? 26 : 33;
        if (degree > maximum)
            degree = maximum;
    }
    /* H has coefficients <=1; scaled Ei has |c[n]|<=16*2^n. Integer exponent
     * bounds reduce work while retaining the original2^-133/2^-130 tail budgets. */
    if (!interpolate(digits, signs, degree, u, argument_negative,
            &polynomial, &negative))
        return 0;
    uint64_t words[2] = {(uint64_t)polynomial, polynomial >> 64}, product[5], quotient[5];
    size_t polynomial_count = words[1] ? 2 : words[0] != 0;
    size_t count = num_integer_product_span(product, words, polynomial_count, x.words, x.count);
    if (count == SIZE_MAX)
        return -1;
    int64_t scale = x.scale - 126;
    const uint64_t *answer_words = product;
    if (t.negative) {
        num_integer_divide_word_span(quotient, product, count, anchor_word);
        while (count && !quotient[count - 1])
            --count;
        answer_words = quotient;
        scale -= anchor_scale;
        negative = !negative;
    }
    numf_t *answer = numf_from_words(answer_words, count, scale, negative, 192), *rounded = NULL;
    if (!answer)
        return -1;
    __int128 error = numf_top(source) - (t.negative ? numf_top(logarithm) + 120 :
            numf_top(logarithm) >= 4 ? 121 : 119);
    __int128 top = numf_top(answer), allowance = error - top + numf_precision(answer);
    status = top == INT64_MIN || allowance > UINT_MAX ? 0 :
        numf_round_relative(answer, allowance < 0 ? 0 : (unsigned)allowance, precision, &rounded);
    numf_free(answer);
    if (status > 0)
        *result = rounded;
    else
        numf_free(rounded);
    return status;
}
