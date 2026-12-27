/**
 * @file numf_beta_density.c
 * @brief Native original-source real beta densities with symmetric endpoint and logarithmic enclosures.
 *
 * The smaller of x and1-x supplies log(u) and log1p(-u), retaining arbitrarily small endpoint
 * distances without subtracting a rounded logarithm from one. An exact rational complement remains
 * exact until each capture. Shape-minus-one errors and shared unrounded log-Beta work contribute
 * absolute radii before cancellation; only the combined density or log density is rounded.
 * Bounded integer-shape polynomials settle exact midpoints and zero log densities. The public family
 * owns support/end-point policies and Cartesian continuation. This finite real kernel retains no
 * caller storage and uses no reference engine.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct {
    const numr_t *sources;
    numr_t complement;
    size_t precision;
    bool logarithmic;
} density_request_t;

enum {
    SOURCE_X, SOURCE_A, SOURCE_B, SMALL_X, SHAPE_SUM, LOG_SMALL, LOG_LARGE,
    ALPHA, BETA, LEFT_TERM, RIGHT_TERM, LOG_BETA, LOG_DENSITY, DENSITY, NEGATIVE_X, VALUE_COUNT
};

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static bool positive(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && view.count && !view.negative;
}

/* Uniform densities are exact. For the arcsine density, all intermediates are normal and
 * each of the six80-bit operations contributes at most2^-64 relatively. The106-bit pi pair
 * adds less than one further such unit. A2^-59 relative interval also contains endpoint
 * arithmetic rounding; matching nearest binary64 endpoints therefore certify all53 output bits. */
int numf_beta_density_short(const numf_t *x, const numf_t *a, const numf_t *b,
                             bool logarithmic, size_t precision, numf_t **result)
{
    if (!x || !a || !b || !result || (precision && !num_precision_valid(precision))) {
        errno = EINVAL;
        return -1;
    }
    if (numf_is_named(x) || numf_is_named(a) || numf_is_named(b))
        return 0;
    numf_view_t coordinate, first, second;
    if (!numf_borrow(x, &coordinate) || !numf_borrow(a, &first) || !numf_borrow(b, &second))
        return -1;
    if (!precision) {
        precision = coordinate.precision > first.precision ? coordinate.precision : first.precision;
        if (second.precision > precision)
            precision = second.precision;
    }
    if (!coordinate.count || coordinate.negative)
        return 0;
    __int128 coordinate_top = (__int128)coordinate.scale + (coordinate.count - 1) * 64 + 64 -
                              __builtin_clzll(coordinate.words[coordinate.count - 1]);
    if (coordinate_top > 0 || first.count != 1 || second.count != 1 || first.negative || second.negative ||
        first.words[0] != 1 || second.words[0] != 1)
        return 0;
    bool central_half = coordinate.count == 1 && coordinate.words[0] == 1 && coordinate.scale == -1;
    bool uniform = !first.scale && !second.scale;
    bool linear_unit = central_half && ((!first.scale && second.scale == 1) ||
                                        (first.scale == 1 && !second.scale));
    if (uniform || linear_unit) {
        numf_t *created = precision <= 53 ? numf_capture_native_rounded(logarithmic ? 0.0 : 1.0, precision) :
                                           numf_small(logarithmic ? 0 : 1, precision);
        if (!created)
            return -1;
        *result = created;
        return 1;
    }
    if (first.scale != -1 || second.scale != -1 || logarithmic || precision != 53 || !coordinate.qfloat ||
        LDBL_MANT_DIG < 64 || FLT_EVAL_METHOD != 0 || fegetround() != FE_TONEAREST)
        return 0;
    double input = numf_trial_value(&coordinate);
    if (!(input >= 0x1p-400 && input < 1))
        return 0;
    long double product = (long double)input * (1 - (long double)input);
    long double pi = (long double)QF_PI.hi + (long double)QF_PI.lo;
    long double value = 1 / (pi * sqrtl(product));
    long double radius = value * 0x1p-59L;
    double lower = (double)(value - radius), upper = (double)(value + radius);
    if (lower != upper)
        return 0;
    numf_t *created = numf_capture_native_rounded(lower, precision);
    if (!created)
        return -1;
    *result = created;
    return 1;
}

/* For u<=1/2, logarithmic source sensitivity is bounded by2. Tiny log1p work uses
 * 2*atanh(-u/(2-u)), so its radius scales with u rather than with one. For larger u,
 * |log1p(-u)|>=1/32 and the ordinary log grid's absolute error is also relative.
 * The existing2^18*q logarithm allowance, source capture and geometric-series errors fit
 * 2^(40+2*bit_length(q)) working ulps throughout both branches, including AGM work. */
static unsigned logarithm_allowance(size_t working)
{
    return 40 + 2 * (64u - (unsigned)__builtin_clzll(working));
}

/* Inspect original integrality before a bounded exact polynomial is considered. */
static int integer_shape(const numr_t *source, unsigned *index)
{
    if (!numr_is_integer(source))
        return 0;
    numf_t *value = numr_float_copy(source, 64);
    if (!value)
        return -1;
    numf_view_t view;
    bool valid = numf_borrow(value, &view) && view.count == 1 && !view.negative &&
        view.scale >= 0 && view.scale <= 6 && view.words[0] <= (64u >> view.scale);
    if (valid)
        *index = (unsigned)(view.words[0] << view.scale);
    numf_free(value);
    return valid;
}

/* Exact rational logarithms near one use their exact difference, retaining every small leading bit. */
static numf_t *exact_logarithm(number_t source, size_t precision)
{
    if (num_eq(source, NUM_ONE))
        return numf_small(0, precision);
    bool one_plus = num_cmp(source, NUM_HALF) >= 0 && num_cmp(source, NUM_TWO) <= 0;
    number_t argument = one_plus ? num_sub(source, NUM_ONE) : num_clone(source);
    numf_t *result = NULL;
    if (!num_is_valid(argument))
        return NULL;
    numr_t original = num_real_borrow(argument);
    for (size_t extra = 96; extra <= 32768; extra *= 2) {
        if (precision > 63936 - extra) {
            errno = ERANGE;
            break;
        }
        size_t working = precision + extra;
        numf_t *input = numr_float_copy(&original, working + 32);
        numf_t *value = input ? numf_eval_work(one_plus ? NUMF_LOG1P : NUMF_LOG, input, working) : NULL;
        int status = value ? numf_round_relative(value, logarithm_allowance(working) + 4,
                                                  precision, &result) : -1;
        numf_free(input);
        numf_free(value);
        if (status)
            break;
    }
    num_destroy(&argument);
    if (!result && !errno)
        errno = ERANGE;
    return result;
}

/* The bounded integer-shape path resolves exact dyadic midpoints and zero log densities.
 * Larger polynomial/source widths decline to the enclosed Gamma composition without constructing powers. */
static int exact_polynomial(const density_request_t *request, numf_t **result)
{
    unsigned first = 0, second = 0;
    int status = integer_shape(request->sources + 1, &first);
    if (status <= 0)
        return status;
    status = integer_shape(request->sources + 2, &second);
    if (status <= 0 || first + second > 64 || numr_is_named(request->sources))
        return status < 0 ? -1 : 0;
    const numf_t *floating = numr_ordinary_float_borrow(request->sources);
    numf_view_t view;
    size_t maximum_bits = 8192 / (first + second);
    number_t v[12] = {0};
    status = -1;
    if (floating) {
        if (!numf_borrow(floating, &view))
            goto finish;
        if (view.scale < -(int64_t)maximum_bits || view.scale > (int64_t)maximum_bits ||
            view.count > maximum_bits / 64 + 1) {
            status = 0;
            goto finish;
        }
        v[0] = num_integer_from_words(view.words, view.count, false);
        v[1] = view.scale < 0 ? number_shl_floor(NUM_ONE, (long)-view.scale) : num_clone(NUM_ONE);
        if (view.scale > 0 && num_is_valid(v[0])) {
            v[2] = number_shl_floor(v[0], (long)view.scale);
            num_destroy(v);
            v[0] = v[2];
            v[2] = (number_t){0};
        }
    } else {
        v[2] = numr_exact_copy(request->sources);
        if (!num_is_valid(v[2]) || !number_real_fraction_parts(v[2], v, v + 1))
            goto finish;
    }
    if (!num_is_valid(v[0]) || !num_is_valid(v[1]))
        goto finish;
    if (num_bit_length(v[0]) > maximum_bits || num_bit_length(v[1]) > maximum_bits) {
        status = 0;
        goto finish;
    }
    v[3] = num_div(v[0], v[1]);
    v[4] = num_is_valid(v[3]) ? num_sub(NUM_ONE, v[3]) : (number_t){0};
    v[5] = num_create_from_long((long)first + second - 2);
    v[6] = num_create_from_long((long)first - 1);
    v[7] = num_is_valid(v[5]) && num_is_valid(v[6]) ? num_binomial(v[5], v[6]) : (number_t){0};
    v[8] = num_is_valid(v[7]) ? num_mul_long(v[7], (long)first + second - 1) : (number_t){0};
    v[9] = num_is_valid(v[4]) ? num_pow_int(v[4], (int)second - 1) : (number_t){0};
    v[10] = num_is_valid(v[3]) ? num_pow_int(v[3], (int)first - 1) : (number_t){0};
    v[11] = num_is_valid(v[8]) && num_is_valid(v[9]) ? num_mul(v[8], v[9]) : (number_t){0};
    if (!num_is_valid(v[10]) || !num_is_valid(v[11]))
        goto finish;
    num_destroy(v + 8);
    v[8] = num_mul(v[10], v[11]);
    if (!num_is_valid(v[8]))
        goto finish;
    if (request->logarithmic)
        *result = exact_logarithm(v[8], request->precision);
    else {
        num_destroy(v);
        num_destroy(v + 1);
        if (number_real_fraction_parts(v[8], v, v + 1))
            *result = numf_from_fraction(v[0], v[1], request->precision);
    }
    status = *result ? 1 : -1;
finish:
    for (unsigned index = 0; index < sizeof(v) / sizeof(*v); ++index)
        num_destroy(v + index);
    return status;
}

/* Each product includes coefficient capture, logarithm work, multiplication and their cross term. */
static __int128 product_error(const numf_t *coefficient, __int128 coefficient_error,
                              const numf_t *logarithm, __int128 logarithm_error,
                              const numf_t *product, size_t working)
{
    __int128 error = maximum(numf_top(coefficient) + logarithm_error,
                             numf_top(logarithm) + coefficient_error);
    return maximum(error, numf_top(product) - (__int128)working + 1) + 4;
}

/* Capture the smaller endpoint distance independently before the logarithms consume it. */
static int endpoint_capture(const density_request_t *request, size_t working,
                             numf_t **values, bool *mirrored)
{
    for (unsigned index = 0; index < 3; ++index) {
        values[index] = numr_float_copy(request->sources + index, working + 32);
        if (!values[index])
            return -1;
    }
    if (numr_kind(&request->complement))
        values[SMALL_X] = numr_float_copy(&request->complement, working + 32);
    else
        values[SMALL_X] = numf_scaled_take(numf_with_long(values[SOURCE_X], -1, NUMF_ADD, working + 32),
                                          0, true);
    if (!values[SMALL_X])
        return -1;
    if (!numr_kind(&request->complement) &&
        numf_top(values[SMALL_X]) <= maximum(0, numf_top(values[SOURCE_X])) - (__int128)working - 24)
        return 0;
    if (!positive(values[SMALL_X])) {
        errno = EDOM;
        return -1;
    }
    numf_t *half = numf_scaled_take(numf_small(1, working), -1, false);
    if (!half)
        return -1;
    *mirrored = numf_order(values[SOURCE_X], half) > 0;
    numf_free(half);
    if (!*mirrored && !numf_replace(values + SMALL_X,
                                     numf_with_precision(values[SOURCE_X], working + 32)))
        return -1;
    return 1;
}

static int density_work(const density_request_t *request, size_t working, numf_t **result)
{
    numf_t *v[VALUE_COUNT] = {0};
    bool mirrored = false;
    int status = endpoint_capture(request, working, v, &mirrored);
    if (status <= 0)
        goto finish;
    status = -1;
    unsigned first = mirrored ? SOURCE_B : SOURCE_A, second = mirrored ? SOURCE_A : SOURCE_B;
    v[ALPHA] = numf_with_long(v[first], -1, NUMF_ADD, working);
    v[BETA] = numf_with_long(v[second], -1, NUMF_ADD, working);
    if (!v[ALPHA] || !v[BETA])
        goto finish;
    if (numr_is_integer(request->sources + 1) && numr_is_integer(request->sources + 2) &&
        numf_top(v[ALPHA]) == INT64_MIN && numf_top(v[BETA]) == INT64_MIN) {
        *result = numf_small(request->logarithmic ? 0 : 1, request->precision);
        status = *result ? 1 : -1;
        goto finish;
    }
    __int128 short_small_error = INT64_MIN, short_large_error = INT64_MIN;
    int small_status = working > 192 && working <= 256 ?
        numf_log_wide_value_work(v[SMALL_X], v + LOG_SMALL, &short_small_error) : 0;
    if (small_status < 0)
        goto finish;
    if (!small_status)
        v[LOG_SMALL] = numf_eval_work(NUMF_LOG, v[SMALL_X], working);
    v[NEGATIVE_X] = numf_scaled(v[SMALL_X], 0, true, working);
    if (!v[NEGATIVE_X])
        goto finish;
    int large_status = 0;
    if (working > 192 && working <= 256 && numf_top(v[SMALL_X]) >= -16) {
        numf_t *complement = numf_with_long(v[NEGATIVE_X], 1, NUMF_ADD, working + 32);
        large_status = complement ? numf_log_wide_value_work(complement, v + LOG_LARGE, &short_large_error) : -1;
        numf_free(complement);
        if (large_status < 0)
            goto finish;
    }
    if (!large_status)
        v[LOG_LARGE] = numf_eval_work(NUMF_LOG1P, v[NEGATIVE_X], working);
    v[SHAPE_SUM] = numf_binary(v[SOURCE_A], v[SOURCE_B], NUMF_ADD, working);
    if (!v[LOG_SMALL] || !v[LOG_LARGE] || !v[SHAPE_SUM])
        goto finish;
    const numf_t *shapes[] = {v[SOURCE_A], v[SOURCE_B], v[SHAPE_SUM]};
    bool negative_beta = false;
    __int128 beta_error = 0;
    v[LOG_BETA] = numf_logbeta_value_work(shapes, working, &negative_beta, &beta_error);
    if (!v[LOG_BETA])
        goto finish;
    if (negative_beta) {
        errno = EDOM;
        goto finish;
    }
    v[LEFT_TERM] = numf_binary(v[ALPHA], v[LOG_SMALL], NUMF_MULTIPLY, working);
    v[RIGHT_TERM] = numf_binary(v[BETA], v[LOG_LARGE], NUMF_MULTIPLY, working);
    v[LOG_DENSITY] = v[LEFT_TERM] && v[RIGHT_TERM] ?
        numf_binary(v[LEFT_TERM], v[RIGHT_TERM], NUMF_ADD, working) : NULL;
    if (!v[LOG_DENSITY] ||
        !numf_replace(v + LOG_DENSITY, numf_binary(v[LOG_DENSITY], v[LOG_BETA], NUMF_SUBTRACT, working)))
        goto finish;
    unsigned allowance = logarithm_allowance(working);
    __int128 log_small_error = maximum(1, numf_top(v[LOG_SMALL])) + allowance - (__int128)working;
    __int128 log_large_error = numf_top(v[SMALL_X]) + allowance - (__int128)working;
    log_small_error = maximum(log_small_error, short_small_error);
    log_large_error = maximum(log_large_error, short_large_error);
    __int128 alpha_error = maximum(0, numf_top(v[first])) - (__int128)working + 3;
    __int128 beta_shape_error = maximum(0, numf_top(v[second])) - (__int128)working + 3;
    __int128 error = maximum(beta_error,
        maximum(product_error(v[ALPHA], alpha_error, v[LOG_SMALL], log_small_error, v[LEFT_TERM], working),
                 product_error(v[BETA], beta_shape_error, v[LOG_LARGE], log_large_error, v[RIGHT_TERM], working)));
    __int128 peak = maximum(numf_top(v[LEFT_TERM]),
                            maximum(numf_top(v[RIGHT_TERM]), numf_top(v[LOG_BETA])));
    error = maximum(error, peak - (__int128)working + 4) + 3;
    if (request->logarithmic) {
        status = numf_round_absolute(v[LOG_DENSITY], error + 1, request->precision, result);
        goto finish;
    }
    if (error >= -3) {
        status = 0;
        goto finish;
    }
    if (request->precision <= 106 && working > 192 && working <= 256) {
        uint64_t digits[2];
        int64_t scale;
        int short_status = numf_exponential_pair_value_work(v[LOG_DENSITY], false, digits, &scale);
        if (short_status < 0)
            goto finish;
        if (short_status) {
            v[DENSITY] = numf_from_words(digits, 2, scale, false, 192);
            if (!v[DENSITY])
                goto finish;
            __int128 radius = maximum(error + 192 + 4, 192 - 120);
            status = radius > UINT_MAX ? 0 :
                numf_round_relative(v[DENSITY], (unsigned)radius, request->precision, result);
            if (status)
                goto finish;
            numf_free(v[DENSITY]);
            v[DENSITY] = NULL;
            status = -1;
        }
    }
    /* The combined logarithmic radius and the exponential's own work radius are separate.
     * A bounded-grid composition can keep32 fewer exponential work bits without discarding its
     * logarithmic certificate; a failed final enclosure still widens both on the next retry. */
    size_t exponential_work = working > 192 && working <= 256 ? working - 32 : working;
    v[DENSITY] = numf_eval_work(NUMF_EXP, v[LOG_DENSITY], exponential_work);
    if (!v[DENSITY])
        goto finish;
    __int128 radius = maximum(error + exponential_work + 4,
                              maximum(0, numf_top(v[LOG_DENSITY])) + logarithm_allowance(exponential_work));
    status = radius > UINT_MAX ? 0 :
        numf_round_relative(v[DENSITY], radius < 0 ? 0 : (unsigned)radius, request->precision, result);
finish:
    numf_clear(v, VALUE_COUNT);
    return status;
}

static void *evaluate(void *context)
{
    const density_request_t *request = context;
    numf_t *polynomial = NULL;
    int exact = exact_polynomial(request, &polynomial);
    if (exact) {
        if (polynomial && !numf_escape(&polynomial)) {
            numf_free(polynomial);
            return NULL;
        }
        return polynomial;
    }
    for (size_t extra = 96; extra <= 32768; extra *= 2) {
        if (request->precision > 63936 - extra) {
            errno = ERANGE;
            return NULL;
        }
        numf_t *result = NULL;
        int status = density_work(request, request->precision + extra, &result);
        if (status < 0)
            return NULL;
        if (status) {
            if (!numf_escape(&result)) {
                numf_free(result);
                return NULL;
            }
            return result;
        }
    }
    errno = ERANGE;
    return NULL;
}

/* Keep original endpoint and shape components live until a single combined enclosure accepts rounding. */
numf_t *numf_beta_density(const numr_t sources[3], bool logarithmic, size_t precision)
{
    if (!sources || !num_precision_valid(precision) || precision > 63680) {
        errno = EINVAL;
        return NULL;
    }
    const numf_t *ordinary[3] = {numr_ordinary_float_borrow(sources), numr_ordinary_float_borrow(sources + 1),
                                numr_ordinary_float_borrow(sources + 2)};
    if (ordinary[0] && ordinary[1] && ordinary[2]) {
        numf_t *result = NULL;
        int status = numf_beta_density_short(ordinary[0], ordinary[1], ordinary[2],
                                               logarithmic, precision, &result);
        if (status) {
            if (result && !numf_escape(&result)) {
                numf_free(result);
                return NULL;
            }
            return result;
        }
    }
    if (!numr_kind(sources) || !numr_kind(sources + 1) || !numr_kind(sources + 2)) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_sign(sources) <= 0 || numr_sign(sources + 1) <= 0 || numr_sign(sources + 2) <= 0) {
        errno = EDOM;
        return NULL;
    }
    if (ordinary[0] && numf_top(ordinary[0]) > 0) {
        errno = EDOM;
        return NULL;
    }
    density_request_t request = {.sources = sources, .precision = precision, .logarithmic = logarithmic};
    if (numr_kind(sources) != NUMR_FLOAT) {
        numr_t one = num_real_borrow(NUM_ONE);
        request.complement = numr_binary(&one, sources, NUMR_SUBTRACT, precision);
        if (!numr_kind(&request.complement))
            return NULL;
        if (numr_sign(&request.complement) <= 0) {
            numr_destroy(&request.complement);
            errno = EDOM;
            return NULL;
        }
    }
    numf_t *result = numf_workspace_run(evaluate, &request);
    numr_destroy(&request.complement);
    return result;
}
