/**
 * @file numf_gamma_inc_fixed.c
 * @brief Enclosed 126-bit incomplete-Gamma recurrences and finite positive-integer polynomials.
 *
 * Exact original dyadics enter an unsigned grid. Positive recurrence quotients and factorial Taylor
 * terms use native word arithmetic without per-term owners. Shared growing constants, logarithm,
 * log-Gamma and exponential work finish the composition. Rescaled Horner words avoid per-term
 * owners near large integral-shape transitions. A monotone integral bound also avoids
 * evaluating a negligible upper tail when rounding a complete lower tail. Final error enclosures,
 * rather than agreement of rounded approximations, decide acceptance; wider paths remain available.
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
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMF_EXPINT_DATA_INTERNAL_ACCESS
#include "numf_expint_data.h"

static __int128 larger(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static unsigned length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

/* Add up to four power-of-two radii on a common60-bit grid, rounding each retained weight
 * upwards. INT64_MIN denotes an absent radius in this bounded kernel. The final ceiling is
 * conservative even when a very small term pushes an exact power-of-two sum over its boundary. */
static __int128 error_sum(__int128 a, __int128 b, __int128 c, __int128 d)
{
    __int128 exponents[4] = {a, b, c, d};
    __int128 highest = larger(larger(a, b), larger(c, d));
    uint64_t weight = 0;
    for (unsigned index = 0; index < 4; ++index) {
        if (exponents[index] == INT64_MIN)
            continue;
        __int128 distance = highest - exponents[index];
        weight += distance > 60 ? 1 : UINT64_C(1) << (60 - (unsigned)distance);
    }
    return weight ? highest + (64u - (unsigned)__builtin_clzll(weight - 1)) - 60 : INT64_MIN;
}

static unsigned __int128 pair(const uint64_t words[2])
{
    return (unsigned __int128)words[0] | (unsigned __int128)words[1] << 64;
}

static bool within_power(const numf_t *value, const numf_view_t *view, int power)
{
    return numf_top(value) <= power ||
           (view->count == 1 && view->words[0] == 1 && view->scale == power);
}

static numf_t *capture(unsigned __int128 magnitude, bool negative)
{
    uint64_t words[2] = {(uint64_t)magnitude, (uint64_t)(magnitude >> 64)};
    return numf_from_words(words, words[1] ? 2 : magnitude ? 1 : 0, -126, negative, 128);
}

/* The existing degree28 coefficients and |x|<1/2 leave less than64 grid units of
 * truncation, coefficient and Horner error. Exact original captures need no guessed source radius. */
static int unit(const numf_view_t *source, numf_gamma_inc_kind_t kind, size_t precision, numf_t **result)
{
    unsigned __int128 x;
    if (!numf_grid_magnitude_126(source, &x))
        return -1;
    unsigned __int128 value = pair(numf_expint_exp_digits[28]);
    for (unsigned degree = 28; degree-- > 0;) {
        unsigned __int128 coefficient = pair(numf_expint_exp_digits[degree]);
        unsigned __int128 product = numf_grid_product_126(value, x);
        value = source->negative ? coefficient + product : coefficient - product;
    }
    bool negative = false;
    if (!(kind & 1)) {
        unsigned __int128 one = (unsigned __int128)1 << 126;
        negative = value > one;
        value = negative ? value - one : one - value;
    }
    unsigned __int128 lower = value - 128, upper = value + 128;
    uint64_t low[2] = {(uint64_t)lower, (uint64_t)(lower >> 64)};
    uint64_t high[2] = {(uint64_t)upper, (uint64_t)(upper >> 64)};
    return numf_round_interval_words(low, high, 2, -126, negative, precision, result);
}

/* The alternating integral series has decreasing factorial terms on[1/16,1]. Each
 * floored multiplication/division contributes at most two grid units;4*N+64 covers all
 * accumulated terms and the remaining tail after the power drops below eight units. */
static int half(const numf_t *source, const numf_view_t *view, numf_gamma_inc_kind_t kind,
                   size_t precision, numf_t **result)
{
    unsigned __int128 x, power = (unsigned __int128)1 << 126, sum = power;
    if (!numf_grid_magnitude_126(view, &x))
        return -1;
    unsigned index;
    for (index = 1; index <= 128; ++index) {
        power = numf_grid_product_126(power, x) / index;
        unsigned __int128 term = power / (2 * index + 1);
        sum = index & 1 ? sum - term : sum + term;
        if (index >= 8 && power <= 8)
            break;
    }
    if (index > 128)
        return 0;
    numf_t *polynomial = capture(sum, false), *root = numf_sqrt(source, 160), *value = NULL;
    if (polynomial && root)
        value = numf_binary(polynomial, root, NUMF_MULTIPLY, 192);
    bool regularised = kind >= NUMF_GAMMA_INC_P;
    const numf_t *coefficient = regularised ? numf_constant_borrow(NUMF_CONST_2_SQRTPI, 192) : NULL;
    if (value && regularised) {
        if (!numf_replace(&value, coefficient ? numf_binary(value, coefficient, NUMF_MULTIPLY, 192) : NULL)) {
            numf_free(value);
            value = NULL;
        }
    } else if (value)
        value = numf_scaled_take(value, 1, false);
    __int128 error = -(__int128)126 + length(4 * index + 64) + (root ? numf_top(root) : 0) + 3;
    if (value && regularised)
        error += numf_top(coefficient) + 1;
    if (value && (kind & 1)) {
        const numf_t *constant = regularised ? NULL : numf_constant_borrow(NUMF_CONST_SQRT_PI, 192);
        numf_t *one = regularised ? numf_small(1, 192) : NULL;
        const numf_t *complete = regularised ? one : constant;
        if (!numf_replace(&value, complete ? numf_binary(complete, value, NUMF_SUBTRACT, 192) : NULL)) {
            numf_free(value);
            value = NULL;
        }
        numf_free(one);
        ++error;
    }
    int status = value ? numf_round_absolute(value, error + 2, precision, result) : -1;
    numf_free(polynomial);
    numf_free(root);
    numf_free(value);
    return status;
}

static unsigned __int128 divide_term(const uint64_t product[4], unsigned __int128 denominator)
{
    uint64_t quotient[3] = {0}, remainder[2];
    size_t count = 4;
    while (count && !product[count - 1])
        --count;
    if (count < 2)
        return 0;
    num_integer_divide_pair_words(quotient, remainder, product, count, denominator);
    return (unsigned __int128)quotient[0] | (unsigned __int128)quotient[1] << 64;
}

/* Positive integer floors commute: floor(floor(N/d)/2^k)=floor(floor(N/2^k)/d).
 * Dropping four or six product bits first avoids a third quotient word without changing one digit. */
static unsigned __int128 next_term(unsigned __int128 term, unsigned __int128 x,
                                    unsigned __int128 denominator, unsigned dropped)
{
    uint64_t left[2] = {(uint64_t)term, (uint64_t)(term >> 64)};
    uint64_t right[2] = {(uint64_t)x, (uint64_t)(x >> 64)}, product[4];
    num_integer_multiply_pair_span(product, left, right);
    for (unsigned word = 0; word < 3; ++word)
        product[word] = (product[word] >> dropped) | (product[word + 1] << (64 - dropped));
    product[3] >>= dropped;
    return divide_term(product, denominator);
}

/* A one-word source needs two partial products rather than four. Its exact binary scale places
 * term*x*2^120 directly in four words; admitted coordinates make the shift lie in[53,122]. */
static unsigned __int128 next_short_term(unsigned __int128 term, uint64_t multiplier,
                                          unsigned shift, unsigned __int128 denominator)
{
    unsigned __int128 first = (unsigned __int128)(uint64_t)term * multiplier;
    unsigned __int128 second = (term >> 64) * multiplier + (first >> 64);
    uint64_t low = first, middle = second, high = second >> 64, product[4];
    if (shift >= 64) {
        shift -= 64;
        product[0] = 0;
        product[1] = low << shift;
        product[2] = shift ? (middle << shift) | (low >> (64 - shift)) : middle;
        product[3] = shift ? (high << shift) | (middle >> (64 - shift)) : high;
    } else {
        product[0] = low << shift;
        product[1] = (middle << shift) | (low >> (64 - shift));
        product[2] = (high << shift) | (middle >> (64 - shift));
        product[3] = high >> (64 - shift);
    }
    return divide_term(product, denominator);
}

/* On x<=4, terms stay below16 and their sum below64. The smaller coordinate region has terms
 * below4 and retains126 fractional bits; other coordinates retain124. The sum occupies three words.
 * E_n<=x*E_(n-1)/(a+n)+1 gives 8*N+256 accumulated units including the omitted tail. Decreasing terms
 * have E_n<2 after five steps and admit the tighter 2*N+32 bound. At N>=20, a term below128 units
 * has a remaining tail below (128+8)*4/(N+1-4)<=32 units. Coarse admission leaves slack. */
static int series(const numf_view_t *shape, const numf_view_t *coordinate,
                     numf_t **result, __int128 *error)
{
    numf_view_t reduced = *shape, argument = *coordinate;
    reduced.scale -= 6;
    double trial = numf_trial_value(coordinate), shape_trial = numf_trial_value(shape);
    bool decreasing = trial <= 1 || trial <= .875 * (shape_trial + 1);
    unsigned grid = trial <= 2.5 ? 126 : 124;
    argument.scale -= 126 - grid;
    unsigned __int128 a, x, term = (unsigned __int128)1 << grid, sum = term;
    uint64_t upper = 0;
    bool short_coordinate = coordinate->count == 1;
    uint64_t coordinate_word = short_coordinate ? coordinate->words[0] : 0;
    unsigned coordinate_shift = short_coordinate ? (unsigned)(coordinate->scale + 120) : 0;
    if (!numf_grid_magnitude_126(&reduced, &a) || !numf_grid_magnitude_126(&argument, &x))
        return -1;
    for (unsigned index = 1; index <= 128; ++index) {
        unsigned __int128 denominator = a + ((unsigned __int128)index << 120);
        term = short_coordinate ? next_short_term(term, coordinate_word, coordinate_shift, denominator) :
                                  next_term(term, x, denominator, grid - 120);
        unsigned __int128 previous = sum;
        sum += term;
        upper += sum < previous;
        if ((index >= 8 && term <= 8) || (index >= 20 && term <= 128)) {
            uint64_t words[3] = {(uint64_t)sum, (uint64_t)(sum >> 64), upper};
            *result = numf_from_words(words, upper ? 3 : 2, -(int64_t)grid, false, 192);
            *error = -(__int128)grid + length(decreasing ? 2 * index + 32 : 8 * index + 256);
            return *result ? 1 : -1;
        }
    }
    return 0;
}

/* A bounded exponential is unrounded work; its native radius and logarithmic input
 * radius are combined before a caller subtracts a tail or normalises a probability. */
static int exponential(const numf_t *source, __int128 logarithmic_error,
                         numf_t **result, __int128 *error)
{
    if (logarithmic_error >= -8)
        return 0;
    uint64_t digits[2];
    int64_t scale;
    int status = numf_exponential_pair_value_work(source, false, digits, &scale);
    if (status <= 0)
        return status;
    numf_t *value = numf_from_words(digits, 2, scale, false, 128);
    if (!value)
        return -1;
    *result = value;
    *error = numf_top(value) + error_sum(logarithmic_error, 2 * logarithmic_error + 1,
                                          -120, logarithmic_error - 119);
    return 1;
}

/* For0<a<=1 and x>=1, Gamma(a,x)<=exp(-x) and Gamma(a)>=1. Since e>8/3 and
 * (8/3)^5>2^7, a coarse lower endpoint L gives the binary radius2^-floor(7*L/5).
 * A complete lower probability rounds to one directly; a raw lower result still encloses Gamma. */
static int lower_complete(const numf_t *a, const numf_t *x, numf_gamma_inc_kind_t kind,
                            size_t precision, numf_t **result)
{
    if ((kind & 1) || numf_top(a) > 1)
        return 0;
    numf_view_t shape, coordinate;
    if (!numf_borrow(a, &shape) || !numf_borrow(x, &coordinate))
        return -1;
    if (!within_power(a, &shape, 0))
        return 0;
    double point = numf_trial_value(&coordinate);
    unsigned long lower = point >= 65536 ? 65535 : point >= 2 ? (unsigned long)point - 1 : 0;
    __int128 tail = -(__int128)(7 * lower / 5);
    if (tail >= -(__int128)precision - 8)
        return 0;
    if (kind == NUMF_GAMMA_INC_P) {
        *result = numf_small(1, precision);
        return *result ? 1 : -1;
    }
    bool negative = false;
    __int128 gamma_error = 0, error = 0;
    numf_t *log_gamma = numf_lgamma_value_work(a, 192, &negative, &gamma_error), *value = NULL;
    int status = log_gamma ? exponential(log_gamma, gamma_error, &value, &error) : -1;
    if (status > 0)
        status = numf_round_absolute(value, larger(error, tail) + 2, precision, result);
    numf_free(log_gamma);
    numf_free(value);
    return status;
}

/* Exact positive half-integral shapes use their finite odd product and the growing sqrt(pi) cache. */
static numf_t *half_complete(int twice_shape)
{
    unsigned count = (unsigned)(twice_shape - 1) / 2;
    uint64_t coefficient = 1;
    for (unsigned index = 1; index <= count; ++index)
        coefficient *= 2 * index - 1;
    const numf_t *constant = numf_constant_borrow(NUMF_CONST_SQRT_PI, 192);
    numf_t *result = constant ? numf_with_long(constant, (long)coefficient, NUMF_MULTIPLY, 192) : NULL;
    return numf_scaled_take(result, -(int64_t)count, false);
}

/* Reconstruct 1/Gamma(a+1) from the bounded core and a positive recurrence product. Splitting
 * the exponential avoids taking the logarithm of that product. Every source subtraction/addition
 * is exact at192 bits; fewer than16 rounded products have relative radius below128 working ulps. */
static int inverse_complete(const numf_t *a, const numf_view_t *source, numf_t **result, __int128 *error)
{
    unsigned __int128 magnitude = source->words[0];
    if (source->count == 2)
        magnitude |= (unsigned __int128)source->words[1] << 64;
    unsigned count = source->scale >= 0 ? (unsigned)(magnitude << source->scale) :
                                        (unsigned)(magnitude >> (unsigned)-source->scale);
    numf_t *base = numf_with_long(a, 1 - (long)count, NUMF_ADD, 192), *core = NULL;
    numf_t *factor = NULL, *product = NULL, *value = NULL;
    __int128 core_error = 0, factor_error = 0;
    int status = base ? numf_lgamma_core_fixed(base, 192, &core, &core_error) : -1;
    if (status <= 0)
        goto finish;
    core = numf_scaled_take(core, 0, true);
    status = core ? exponential(core, core_error, &factor, &factor_error) : -1;
    if (status <= 0)
        goto finish;
    const numf_t *denominator = base;
    for (unsigned index = 1; denominator && index < count; ++index) {
        numf_t *owned = index + 1 == count ? NULL : numf_with_long(base, index, NUMF_ADD, 192);
        const numf_t *term = index + 1 == count ? a : owned;
        numf_t *next = term ? numf_binary(denominator, term, NUMF_MULTIPLY, 192) : NULL;
        numf_free(owned);
        numf_free(product);
        product = next;
        denominator = next;
    }
    if (!denominator || !(value = numf_binary(factor, denominator, NUMF_DIVIDE, 192))) {
        status = -1;
        goto finish;
    }
    __int128 product_top = numf_top(denominator), product_error = product_top - 192 + length(4 * count + 16);
    numf_view_t view;
    if (!numf_borrow(denominator, &view)) { status = -1; goto finish; }
    double trial = numf_trial_value(&view);
    __int128 lower = product_top - 2;
    if (trial >= 1.125 * ldexp(1, (int)product_top - 1))
        ++lower;
    *error = error_sum(factor_error - lower, product_error + numf_top(value) + 1 - lower,
                       numf_top(value) - 192, INT64_MIN);
    *result = value;
    value = NULL;
    status = 1;
finish:
    numf_free(base); numf_free(core); numf_free(factor); numf_free(product); numf_free(value);
    return status;
}

static int positive(const numf_t *a, const numf_t *x, const numf_view_t *av, const numf_view_t *xv,
                       int twice_shape, numf_gamma_inc_kind_t kind, size_t precision, numf_t **result)
{
    numf_t *sum = NULL, *log_x = NULL, *exponent = NULL, *log_gamma = NULL, *gamma_source = NULL;
    numf_t *factor = NULL, *value = NULL, *complete = NULL, *inverse = NULL;
    __int128 sum_error = 0, log_error = 0, gamma_error = 0, factor_error = 0, error = 0;
    int status = series(av, xv, &sum, &sum_error);
    if (status <= 0)
        goto finish;
    status = numf_log_wide_value_work(x, &log_x, &log_error);
    if (status <= 0)
        goto finish;
    exponent = numf_binary(a, log_x, NUMF_MULTIPLY, 192);
    if (!exponent || !numf_replace(&exponent, numf_binary(exponent, x, NUMF_SUBTRACT, 192))) {
        status = -1;
        goto finish;
    }
    log_error += numf_top(a) + 3;
    bool regularised = kind >= NUMF_GAMMA_INC_P, complement = (kind & 1) != 0;
    bool half_integral = twice_shape > 0 && (twice_shape & 1), direct_normalisation = regularised && half_integral;
    bool inverse_normalisation = regularised && twice_shape == INT_MIN && numf_top(a) > 0 && precision > 96;
    bool log_normalisation = regularised && !direct_normalisation && !inverse_normalisation;
    __int128 inverse_error = 0;
    __int128 complete_error = -190;
    if (direct_normalisation || (half_integral && complement)) {
        complete = half_complete(twice_shape);
        if (!complete) { status = -1; goto finish; }
        complete_error = numf_top(complete) - 192 + 3;
    } else if (inverse_normalisation) {
        status = inverse_complete(a, av, &inverse, &inverse_error);
        if (status <= 0)
            goto finish;
    } else if (regularised || complement) {
        bool negative = false;
        if (log_normalisation)
            gamma_source = numf_with_long(a, 1, NUMF_ADD, 192);
        log_gamma = log_normalisation && !gamma_source ? NULL :
            numf_lgamma_value_work(log_normalisation ? gamma_source : a, 192, &negative, &gamma_error);
        if (!log_gamma || negative) {
            status = -1;
            goto finish;
        }
        if (log_normalisation) {
            if (!numf_replace(&exponent, numf_binary(exponent, log_gamma, NUMF_SUBTRACT, 192))) {
                status = -1;
                goto finish;
            }
            log_error = error_sum(log_error, gamma_error, numf_top(exponent) - 192, INT64_MIN);
        }
    }
    status = exponential(exponent, log_error, &factor, &factor_error);
    if (status <= 0)
        goto finish;
    if (!log_normalisation && !inverse_normalisation) {
        __int128 shape_top = numf_top(a);
        if (!numf_replace(&factor, numf_binary(factor, a, NUMF_DIVIDE, 192))) {
            status = -1;
            goto finish;
        }
        factor_error = larger(factor_error - shape_top + 1, numf_top(factor) - 192) + 1;
    }
    value = numf_binary(sum, factor, NUMF_MULTIPLY, 192);
    if (!value) {
        status = -1;
        goto finish;
    }
    error = error_sum(sum_error + numf_top(factor), factor_error + numf_top(sum),
                       sum_error + factor_error, numf_top(value) - 192);
    if (inverse_normalisation) {
        __int128 previous_top = numf_top(value);
        if (!numf_replace(&value, numf_binary(value, inverse, NUMF_MULTIPLY, 192))) {
            status = -1;
            goto finish;
        }
        error = error_sum(error + numf_top(inverse), inverse_error + previous_top,
                           error + inverse_error, numf_top(value) - 192);
    }
    if (complement) {
        if (regularised && !direct_normalisation)
            complete = numf_small(1, 192);
        else if (!complete) {
            status = exponential(log_gamma, gamma_error, &complete, &complete_error);
            if (status <= 0)
                goto finish;
        }
        if (!complete || !numf_replace(&value, numf_binary(complete, value, NUMF_SUBTRACT, 192))) {
            status = -1;
            goto finish;
        }
        error = error_sum(error, complete_error, numf_top(value) - 192, INT64_MIN);
    }
    if (direct_normalisation) {
        if (!numf_replace(&value, numf_binary(value, complete, NUMF_DIVIDE, 192))) {
            status = -1;
            goto finish;
        }
        __int128 denominator_top = numf_top(complete), result_top = numf_top(value);
        error = error_sum(error - denominator_top + 2, complete_error + result_top - denominator_top + 3,
                           result_top - 192, INT64_MIN);
    }
    status = numf_round_absolute(value, error, precision, result);
finish:
    numf_free(sum); numf_free(log_x); numf_free(exponent); numf_free(log_gamma);
    numf_free(gamma_source);
    numf_free(factor); numf_free(value); numf_free(complete); numf_free(inverse);
    return status;
}

/* Positive Horner steps retain 126 significant bits without per-term owners. Exact x has at most 106
 * significant bits; normalising its integer significand makes every product at least 251 bits before
 * the word division. The subsequent truncation therefore includes the rational division remainder.
 * Three downward roundings per step give relative error below (8*shape+16)*2^-126 for shape<=256. */
static numf_t *integer_sum(const numf_view_t *coordinate, unsigned shape, __int128 *error)
{
    unsigned bits = coordinate->count == 2 ? 128u - (unsigned)__builtin_clzll(coordinate->words[1]) :
                                              64u - (unsigned)__builtin_clzll(coordinate->words[0]);
    if (bits > 126)
        return NULL;
    unsigned __int128 x = coordinate->words[0];
    if (coordinate->count == 2)
        x |= (unsigned __int128)coordinate->words[1] << 64;
    x <<= 126 - bits;
    int64_t x_scale = coordinate->scale - (126 - bits), scale = -125;
    uint64_t multiplier[2] = {(uint64_t)x, (uint64_t)(x >> 64)};
    unsigned __int128 value = (unsigned __int128)1 << 125;
    for (unsigned index = shape - 1; index; --index) {
        uint64_t left[2] = {(uint64_t)value, (uint64_t)(value >> 64)}, product[4], quotient[4];
        num_integer_multiply_pair_span(product, left, multiplier);
        num_integer_divide_word_span(quotient, product, 4, index);
        unsigned shift = 130u - (unsigned)__builtin_clzll(quotient[3]), remainder = shift - 64;
        uint64_t low = (quotient[1] >> remainder) | (quotient[2] << (64 - remainder));
        uint64_t high = (quotient[2] >> remainder) | (quotient[3] << (64 - remainder));
        value = (unsigned __int128)low | (unsigned __int128)high << 64;
        scale += x_scale + shift;
        if (scale < -126) { errno = ERANGE; return NULL; }
        if (scale <= 0)
            value += (unsigned __int128)1 << (unsigned)-scale;
        if (value >> 126) {
            value >>= 1;
            ++scale;
        }
    }
    uint64_t words[2] = {(uint64_t)value, (uint64_t)(value >> 64)};
    numf_t *sum = numf_from_words(words, 2, scale, false, 128);
    if (sum)
        *error = numf_top(sum) - 126 + length(8 * shape + 16);
    return sum;
}

/* The coarse admission has ample slack inside shape/2<x<2*shape. Q is a positive finite polynomial
 * times exp(-x); P uses its unrounded complement. Raw tails multiply an independently rounded exact
 * factorial. All composing radii reach the final endpoint decision before any public rounding. */
static int integer_transition(const numf_t *x, const numf_view_t *coordinate, unsigned shape,
                                numf_gamma_inc_kind_t kind, size_t precision, numf_t **result)
{
    double trial = numf_trial_value(coordinate);
    if (trial < .75 * shape || trial > 1.5 * shape)
        return 0;
    numf_t *sum = NULL, *negative = NULL, *factor = NULL, *value = NULL, *complete = NULL;
    __int128 sum_error = 0, factor_error = 0, error = 0;
    int status = -1;
    sum = integer_sum(coordinate, shape, &sum_error);
    negative = sum ? numf_scaled(x, 0, true, 192) : NULL;
    if (!negative)
        goto finish;
    status = exponential(negative, -190, &factor, &factor_error);
    if (status <= 0)
        goto finish;
    value = numf_binary(sum, factor, NUMF_MULTIPLY, 192);
    if (!value) { status = -1; goto finish; }
    error = error_sum(sum_error + numf_top(factor), factor_error + numf_top(sum),
                       sum_error + factor_error, numf_top(value) - 192);
    if (!(kind & 1)) {
        if (!numf_replace(&value, numf_with_long(value, -1, NUMF_ADD, 192))) { status = -1; goto finish; }
        value = numf_scaled_take(value, 0, true);
        if (!value) { status = -1; goto finish; }
        error = error_sum(error, numf_top(value) - 192, INT64_MIN, INT64_MIN);
    }
    if (kind < NUMF_GAMMA_INC_P) {
        number_t factorial = num_factorial(shape - 1);
        complete = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, 192) : NULL;
        num_destroy(&factorial);
        __int128 before = numf_top(value);
        if (!complete || !numf_replace(&value, numf_binary(value, complete, NUMF_MULTIPLY, 192))) {
            status = -1;
            goto finish;
        }
        __int128 complete_error = numf_top(complete) - 192;
        error = error_sum(error + numf_top(complete), complete_error + before,
                           error + complete_error, numf_top(value) - 192);
    }
    status = numf_round_absolute(value, error, precision, result);
finish:
    numf_free(sum); numf_free(negative); numf_free(factor); numf_free(value); numf_free(complete);
    return status;
}

/* Admit only complete original dyadics and preserve all wider, named and exact-source fallbacks. */
int numf_gamma_inc_fixed(const numr_t *shape, const numr_t *coordinate, int twice_shape,
                           numf_gamma_inc_kind_t kind, size_t precision, numf_t **result)
{
    if (precision < 53 || precision > 106)
        return 0;
    const numf_t *a = numr_ordinary_float_borrow(shape), *x = numr_ordinary_float_borrow(coordinate);
    numf_view_t av, xv;
    if (!x)
        return 0;
    if (!numf_borrow(x, &xv))
        return -1;
    if (xv.precision > 106 || !xv.count || xv.count > 2)
        return 0;
    if (twice_shape > 128 && twice_shape <= 512 && !(twice_shape & 1) && !xv.negative) {
        int status = integer_transition(x, &xv, (unsigned)twice_shape / 2, kind, precision, result);
        if (status)
            return status;
    }
    __int128 x_top = numf_top(x);
    if (precision > 53 && twice_shape == 2 && x_top >= -16 && x_top <= -1)
        return unit(&xv, kind, precision, result);
    if (!a || xv.negative)
        return 0;
    if (!numf_borrow(a, &av))
        return -1;
    if (av.precision > 106 || !av.count || av.count > 2 || av.negative ||
        numf_top(a) < -3 || numf_top(a) > 5)
        return 0;
    int status = lower_complete(a, x, kind, precision, result);
    if (status)
        return status;
    if (precision <= 53)
        return 0;
    if (x_top < -3 || !within_power(a, &av, 4) || !within_power(x, &xv, 2))
        return 0;
    bool short_coordinate = within_power(x, &xv, 0);
    if (twice_shape == 1)
        return short_coordinate ? half(x, &xv, kind, precision, result) : 0;
    if (!short_coordinate && twice_shape > 0 && !(twice_shape & 1))
        return 0;
    return positive(a, x, &av, &xv, twice_shape, kind, precision, result);
}
