/**
 * @file numf_error.c
 * @brief Native real error-function polynomials, positive Kummer series and complementary tail bounds.
 *
 * Small arguments share exact reciprocal-factorial digits with the circular kernels and require common
 * endpoint rounding before publication. Wider arguments use a positive Kummer series or a directly
 * bounded complementary asymptotic tail. Enclosing callers recapture their original exact or named
 * sources whenever additional working bits are needed. No numerical reference engine supplies digits.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMF_NORMAL_INTERNAL_ACCESS
#include "numf_normal.h"

static uint64_t short_coefficients[16];
static uint64_t pair_coefficients[32][2];
static unsigned __int128 exponential_coefficients[30];
static pthread_once_t short_coefficients_once = PTHREAD_ONCE_INIT;

static uint64_t pair_normalisers[2][2];
static bool pair_normalisers_ready[2];
static pthread_mutex_t pair_normalisers_mutex = PTHREAD_MUTEX_INITIALIZER;

/* Failed native constant generation leaves its slot unpublished and retryable. */
static __attribute__((cold, noinline)) const uint64_t *initialise_pair_normaliser(unsigned index)
{
    int status = pthread_mutex_lock(&pair_normalisers_mutex);
    if (status) {
        errno = status;
        return NULL;
    }
    bool ready = __atomic_load_n(pair_normalisers_ready + index, __ATOMIC_ACQUIRE);
    if (!ready) {
        static const unsigned identifiers[] = {NUMF_CONST_NEG_TWO_OVER_SQRT_PI, NUMF_CONST_INV_SQRT_2PI};
        const numf_t *value = numf_constant_borrow(identifiers[index], 128);
        numf_view_t view;
        ready = value && numf_borrow(value, &view) &&
                numf_series_import_pair124(pair_normalisers[index], &view);
        if (ready)
            __atomic_store_n(pair_normalisers_ready + index, true, __ATOMIC_RELEASE);
    }
    int saved = errno;
    status = pthread_mutex_unlock(&pair_normalisers_mutex);
    if (status) {
        errno = status;
        return NULL;
    }
    errno = saved;
    return ready ? pair_normalisers[index] : NULL;
}

/* Two directly indexed immutable prefixes share the existing 128-bit constant uncertainty bound. */
static const uint64_t *pair_normaliser(bool cumulative)
{
    unsigned index = cumulative;
    return __atomic_load_n(pair_normalisers_ready + index, __ATOMIC_ACQUIRE) ?
        pair_normalisers[index] : initialise_pair_normaliser(index);
}

enum { error_coefficients = 208, error_words = NUMF_SERIES_COEFFICIENT_BITS / 64 };

typedef struct {
    uint64_t words[error_coefficients][error_words];
} error_coefficients_t;

static error_coefficients_t *error_coefficients_cache;

/* The immutable grid is shared until final module teardown and contains no borrowed numerical owners. */
static void __attribute__((destructor(101))) shutdown_coefficients(void)
{
    free(error_coefficients_cache);
    error_coefficients_cache = NULL;
}

/* Exact floor quotients of the existing factorial digits retain every selected coefficient bit. */
static const error_coefficients_t *error_coefficients_borrow(void)
{
    error_coefficients_t *cached = __atomic_load_n(&error_coefficients_cache, __ATOMIC_ACQUIRE);
    if (cached)
        return cached;
    error_coefficients_t *created = calloc(1, sizeof(*created));
    if (!created)
        return NULL;
    uint64_t unit[error_words + 1] = {[error_words] = 1}, third[error_words + 1];
    num_integer_divide_word_span(third, unit, error_words + 1, 3);
    memcpy(created->words[0], third, error_words * sizeof(*third));
    for (unsigned n = 2; n <= error_coefficients; ++n) {
        size_t count;
        const uint64_t *digits = numf_series_coefficient((n - 2) / 2, n & 1, &count);
        num_integer_divide_word_span(created->words[n - 1], digits, count, 2 * n + 1);
    }
    if (__atomic_compare_exchange_n(&error_coefficients_cache, &cached, created, false,
                                      __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE))
        return created;
    free(created);
    return cached;
}

static size_t grid_words(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

static bool grid_product(uint64_t *output, const uint64_t *left, const uint64_t *right,
                           size_t count, size_t fractional, uint64_t *product)
{
    size_t used = num_integer_product_span(product, left, grid_words(left, count), right, grid_words(right, count));
    if (used == SIZE_MAX)
        return false;
    number_integer_view_t value = {.words = product, .count = used};
    used = num_integer_shift_right_words(output, &value, fractional, NULL, NULL);
    if (used == SIZE_MAX || used > count) {
        if (used != SIZE_MAX)
            errno = EOVERFLOW;
        return false;
    }
    memset(output + used, 0, (count - used) * sizeof(*output));
    return true;
}

static bool import_grid(uint64_t *output, size_t count, const numf_view_t *view, size_t fractional)
{
    number_integer_view_t input = {.words = view->words, .count = view->count};
    __int128 shift = (__int128)view->scale + fractional;
    if (shift > SIZE_MAX || -shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    size_t used = shift < 0 ? num_integer_shift_right_words(output, &input, (size_t)-shift, NULL, NULL) :
                             num_integer_shift_left_words(output, &input, (size_t)shift);
    if (used == SIZE_MAX || used > count) {
        if (used != SIZE_MAX)
            errno = EOVERFLOW;
        return false;
    }
    memset(output + used, 0, (count - used) * sizeof(*output));
    return true;
}

static void grid_coefficient(uint64_t *output, size_t count, const error_coefficients_t *cache,
                              unsigned order, size_t fractional)
{
    numf_series_copy_coefficient(output, count, cache->words[order - 1], error_words, fractional);
}

/* An exact coefficient prefix and each bounded product lose less than one grid unit. Horner
 * contracts by at most1/4; square/import perturbations and the normaliser fit the larger16*(N+8)
 * radius. The term-count lookup uses1/n! with twice the argument exponent and therefore bounds
 * the smaller1/(n!*(2n+1)) omitted tail without a source-dependent scan. */
static int grid_error(const numf_t *source, bool complement, size_t precision, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    __int128 top = numf_top(source);
    if (!view.count || top < -16 || top > -1)
        return 0;
    size_t fractional = precision + 32 + 64u - (unsigned)__builtin_clzll(precision) + (size_t)-top;
    if (fractional >= NUMF_SERIES_COEFFICIENT_BITS)
        return 0;
    unsigned exponent = (unsigned)-top * 2;
    if (exponent > 16)
        exponent = 16;
    unsigned terms = 2 * numf_series_polynomial_terms(fractional, exponent) + 2;
    if (terms > error_coefficients)
        return 0;
    const error_coefficients_t *cache = error_coefficients_borrow();
    if (!cache)
        return -1;
    size_t count = (fractional + 2) / 64 + 1;
    uint64_t storage[6 * count];
    memset(storage, 0, sizeof(storage));
    uint64_t *argument = storage, *square = argument + count, *sum = square + count;
    uint64_t *temporary = sum + count, *product = temporary + count;
    if (!import_grid(argument, count, &view, fractional) ||
        !grid_product(square, argument, argument, count, fractional, product))
        return -1;
    grid_coefficient(sum, count, cache, terms, fractional);
    for (unsigned k = terms - 1; k; --k) {
        if (!grid_product(temporary, sum, square, count, fractional, product))
            return -1;
        grid_coefficient(sum, count, cache, k, fractional);
        num_integer_accumulate_words(sum, temporary, count, true);
    }
    if (!grid_product(temporary, sum, square, count, fractional, product))
        return -1;
    memset(sum, 0, count * sizeof(*sum));
    sum[fractional / 64] = UINT64_C(1) << (fractional % 64);
    num_integer_accumulate_words(sum, temporary, count, true);
    if (!grid_product(temporary, sum, argument, count, fractional, product))
        return -1;
    const numf_t *normaliser = numf_constant_borrow(NUMF_CONST_NEG_TWO_OVER_SQRT_PI, fractional + 32);
    numf_view_t constant;
    if (!normaliser || !numf_borrow(normaliser, &constant) || !import_grid(sum, count, &constant, fractional) ||
        !grid_product(argument, temporary, sum, count, fractional, product))
        return -1;
    if (complement) {
        memset(sum, 0, count * sizeof(*sum));
        sum[fractional / 64] = UINT64_C(1) << (fractional % 64);
        num_integer_accumulate_words(sum, argument, count, !view.negative);
    } else
        memcpy(sum, argument, count * sizeof(*sum));
    memset(temporary, 0, count * sizeof(*temporary));
    temporary[0] = 16 * (terms + 8);
    memcpy(product, sum, count * sizeof(*product));
    num_integer_accumulate_words(product, temporary, count, true);
    num_integer_accumulate_words(sum, temporary, count, false);
    return numf_round_interval_words(product, sum, count, -(int64_t)fractional,
                                       view.negative && !complement, precision, result);
}


static void initialise_short_coefficients(void)
{
    short_coefficients[0] = (uint64_t)(((unsigned __int128)1 << 64) / 3);
    size_t high = NUMF_SERIES_COEFFICIENT_BITS / 64 - 1;
    for (unsigned k = 2; k <= 16; ++k) {
        size_t count;
        const uint64_t *digits = numf_series_coefficient((k - 2) / 2, k & 1, &count);
        short_coefficients[k - 1] = count > high ? digits[high] / (2 * k + 1) : 0;
    }
    unsigned __int128 first = ((unsigned __int128)1 << 124) / 3;
    pair_coefficients[0][0] = first;
    pair_coefficients[0][1] = first >> 64;
    for (unsigned k = 2; k <= 32; ++k) {
        size_t count;
        const uint64_t *digits = numf_series_coefficient((k - 2) / 2, k & 1, &count);
        unsigned __int128 value = count > high ? (unsigned __int128)digits[high] << 64 : 0;
        if (count >= high)
            value |= digits[high - 1];
        value = (value >> 4) / (2 * k + 1);
        pair_coefficients[k - 1][0] = value;
        pair_coefficients[k - 1][1] = value >> 64;
    }
    exponential_coefficients[0] = exponential_coefficients[1] = (unsigned __int128)1 << 124;
    for (unsigned n = 2; n < 30; ++n) {
        size_t count;
        const uint64_t *digits = numf_series_coefficient((n - 2) / 2, n & 1, &count);
        unsigned __int128 value = count > high ? (unsigned __int128)digits[high] << 64 : 0;
        if (count >= high)
            value |= digits[high - 1];
        exponential_coefficients[n] = value >> 4;
    }
}

/* Compact products share the finite series' exact grid extraction. */
static unsigned __int128 pair_product(const uint64_t left[2], const uint64_t right[2])
{
    uint64_t product[4];
    num_integer_multiply_pair_span(product, left, right);
    return numf_series_pair_floor(product, 124);
}

/* The same exact coefficients serve erf and the Gaussian integral: the latter uses x*x/2
 * and1/sqrt(2*pi), without first rounding x/sqrt(2). On |x|<=1 its32-term omitted tail
 * is below one124-bit unit. Horner contracts by at most1/2; input, square, coefficient,
 * product and normalisation losses fit256 grid units, including halving the squared grid.
 * Existing erf/complement paths keep their original domain, arithmetic order and radius. */
static int pair_error(const numf_t *source, bool complement, bool cumulative, size_t precision, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    if (!view.count || view.count > 2 ||
        (view.count - 1) * 64 + 64u - (unsigned)__builtin_clzll(view.words[view.count - 1]) > 106)
        return 0;
    __int128 top = (__int128)view.scale + (view.count - 1) * 64 +
                   64u - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    bool unit = view.count == 1 && view.words[0] == 1 && view.scale == 0;
    if (cumulative ? top > 0 && !unit : top < -16 || top > -1)
        return 0;
    pthread_once(&short_coefficients_once, initialise_short_coefficients);
    uint64_t argument[2], squared[2], polynomial[2];
    if (!numf_series_import_pair124(argument, &view))
        return -1;
    unsigned __int128 value = pair_product(argument, argument);
    if (cumulative)
        value >>= 1;
    squared[0] = value;
    squared[1] = value >> 64;
    polynomial[0] = pair_coefficients[31][0];
    polynomial[1] = pair_coefficients[31][1];
    for (unsigned k = 31; k; --k) {
        value = ((unsigned __int128)pair_coefficients[k - 1][1] << 64 | pair_coefficients[k - 1][0]) -
                pair_product(polynomial, squared);
        polynomial[0] = value;
        polynomial[1] = value >> 64;
    }
    unsigned __int128 grid_unit = (unsigned __int128)1 << 124;
    value = grid_unit - pair_product(polynomial, squared);
    polynomial[0] = value;
    polynomial[1] = value >> 64;
    value = pair_product(polynomial, argument);
    polynomial[0] = value;
    polynomial[1] = value >> 64;
    const uint64_t *normaliser = pair_normaliser(cumulative);
    if (!normaliser)
        return -1;
    value = pair_product(polynomial, normaliser);
    bool negative = view.negative && !complement && !cumulative;
    if (cumulative)
        value = view.negative ? grid_unit / 2 - value : grid_unit / 2 + value;
    else if (complement)
        value = view.negative ? grid_unit + value : grid_unit - value;
    if (value <= 256)
        return 0;
    unsigned __int128 lower = value - 256, upper = value + 256;
    uint64_t lower_words[2] = {(uint64_t)lower, lower >> 64};
    uint64_t upper_words[2] = {(uint64_t)upper, upper >> 64};
    return numf_round_interval_words(lower_words, upper_words, 2, -124, negative, precision, result);
}

/* Retain the complete source dyadic while sharing the error family's bounded integer polynomial. */
int numf_normal_cdf_pair(const numf_t *source, size_t precision, numf_t **result)
{
    return precision <= 106 ? pair_error(source, false, true, precision, result) : 0;
}

/* Exact factorial prefixes and contracting even/odd chains enclose the reduced exponential.
 * On |r|<=.36 the omitted degree-thirty tail is below2^-149. Source reduction at160 bits,
 * the124-bit input/square, coefficient prefixes and all polynomial/normaliser products fit
 * 128 grid units. The reduced density is at least exp(-.36)/sqrt(2*pi)>.27, giving a
 * relative allowance below2^-114. Binary exponent reconstruction is exact. */
int numf_normal_density_pair(const numf_t *square, numf_t **result)
{
    numf_view_t input;
    if (!numf_borrow(square, &input))
        return -1;
    if (!input.count || input.negative || input.count > 4 || input.precision < 160 ||
        numf_top(square) < 1 || numf_top(square) > 8)
        return 0;
    long double point = input.words[input.count - 1];
    if (input.count > 1)
        point += ldexpl((long double)input.words[input.count - 2], -64);
    point = ldexpl(point, (int)(input.scale + 64 * (input.count - 1)));
    long exponent = (long)(-point * 1.44269504088896340736L - .5L);
    const numf_t *ln2 = numf_constant_borrow(NUMF_CONST_LN2, 160);
    numf_t *values[3] = {ln2 ? numf_with_long(ln2, exponent, NUMF_MULTIPLY, 160) : NULL,
                           numf_scaled(square, 0, true, 160), NULL};
    int status = -1;
    values[2] = values[0] && values[1] ? numf_binary(values[1], values[0], NUMF_SUBTRACT, 160) : NULL;
    numf_view_t reduced;
    uint64_t argument[2], squared[2], even[2], odd[2], encoded[2];
    if (!values[2] || !numf_borrow(values[2], &reduced) || !numf_series_import_pair124(argument, &reduced))
        goto finish;
    pthread_once(&short_coefficients_once, initialise_short_coefficients);
    unsigned __int128 value = pair_product(argument, argument);
    squared[0] = value;
    squared[1] = value >> 64;
    even[0] = exponential_coefficients[28];
    even[1] = exponential_coefficients[28] >> 64;
    odd[0] = exponential_coefficients[29];
    odd[1] = exponential_coefficients[29] >> 64;
    for (unsigned pair = 14; pair;) {
        unsigned n = 2 * --pair;
        value = exponential_coefficients[n] + pair_product(even, squared);
        even[0] = value;
        even[1] = value >> 64;
        value = exponential_coefficients[n + 1] + pair_product(odd, squared);
        odd[0] = value;
        odd[1] = value >> 64;
    }
    unsigned __int128 term = pair_product(argument, odd);
    value = (unsigned __int128)even[1] << 64 | even[0];
    value = reduced.negative ? value - term : value + term;
    encoded[0] = value;
    encoded[1] = value >> 64;
    const numf_t *normaliser = numf_constant_borrow(NUMF_CONST_INV_SQRT_2PI, 160);
    numf_view_t constant;
    if (!normaliser || !numf_borrow(normaliser, &constant) || !numf_series_import_pair124(argument, &constant))
        goto finish;
    value = pair_product(encoded, argument);
    encoded[0] = value;
    encoded[1] = value >> 64;
    *result = numf_from_words(encoded, encoded[1] ? 2 : 1, exponent - 124, false, 192);
    status = *result ? 1 : -1;
finish:
    numf_clear(values, 3);
    return status;
}

/* Real positive terms avoid four Cartesian products when the cumulative argument is purely imaginary.
 * The admitted squared half-argument is at most two. After n>=8 each remaining contribution contracts
 * by at most1/4; the first zero grid contribution leaves less than two units of tail. Per-operation
 * floor losses propagate through exp(2)<8. For the admitted work budget the complete grid loss stays
 * below2^24 units, with another32 fractional bits beyond the finite work precision. Input capture,
 * the growing normaliser and the final owner fit the larger24-relative-bit allowance returned below. */
int numf_normal_imaginary_work(const numf_t *source, size_t working, numf_t **result, __int128 *error)
{
    if (!source || !result || !error) {
        errno = EINVAL;
        return -1;
    }
    if (working < 32 || working > 1536)
        return 0;
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    __int128 top = numf_top(source);
    bool two = view.count == 1 && view.words[0] == 1 && view.scale == 1;
    if (!view.count || top < -16 || (top > 1 && !two))
        return 0;
    size_t fractional = working + 32, count = (fractional + 3) / 64 + 1;
    uint64_t storage[8 * count];
    memset(storage, 0, sizeof(storage));
    uint64_t *argument = storage, *square = argument + count, *term = square + count;
    uint64_t *sum = term + count, *next = sum + count, *contribution = next + count;
    uint64_t *product = contribution + count;
    if (!import_grid(argument, count, &view, fractional) ||
        !grid_product(square, argument, argument, count, fractional + 1, product))
        return -1;
    term[fractional / 64] = UINT64_C(1) << (fractional % 64);
    memcpy(sum, term, count * sizeof(*sum));
    bool complete = false;
    for (unsigned n = 1; n <= 100000; ++n) {
        if (!grid_product(next, term, square, count, fractional, product))
            return -1;
        num_integer_divide_word_span(term, next, count, n);
        num_integer_divide_word_span(contribution, term, count, 2 * n + 1);
        if (num_integer_accumulate_words(sum, contribution, count, false)) {
            errno = EOVERFLOW;
            return -1;
        }
        if (n >= 8 && !grid_words(contribution, count)) {
            complete = true;
            break;
        }
    }
    if (!complete) {
        errno = ERANGE;
        return -1;
    }
    const numf_t *normaliser = numf_constant_borrow(NUMF_CONST_INV_SQRT_2PI, fractional + 32);
    numf_view_t constant;
    if (!grid_product(next, sum, argument, count, fractional, product) || !normaliser ||
        !numf_borrow(normaliser, &constant) || !import_grid(argument, count, &constant, fractional) ||
        !grid_product(sum, next, argument, count, fractional, product))
        return -1;
    numf_t *value = numf_from_words(sum, grid_words(sum, count), 1 - (int64_t)fractional,
                                      view.negative, working);
    if (!value)
        return -1;
    *error = numf_top(value) - working + 24;
    *result = value;
    return 1;
}

/* Tiny arguments retain either the linear term or a rapidly contracting entire series. Below2^-16
 * the squared ratio is below2^-32, so term/summation error is enclosed by1024*N working ulps.
 * Normalisation and the independently bounded cubic or remaining tail enter one endpoint decision. */
static int tiny_error(const numf_t *source, bool complement, size_t precision, numf_t **result)
{
    __int128 top = numf_top(source);
    if (top == INT64_MIN)
        return 0;
    if (complement && top < -(__int128)precision - 3) {
        *result = numf_small(1, precision);
        return *result ? 1 : -1;
    }
    if (precision > SIZE_MAX - 64)
        return 0;
    size_t working = precision + 64;
    numf_t *sum = numf_with_precision(source, working);
    __int128 truncation = 3 * top + 1;
    size_t terms = 1;
    if (2 * top >= -(__int128)precision - 32) {
        numf_t *square = numf_binary(source, source, NUMF_MULTIPLY, working);
        numf_t *term = numf_with_precision(source, working);
        if (!square || !term || !sum) {
            numf_free(square);
            numf_free(term);
            numf_free(sum);
            return -1;
        }
        for (terms = 1; terms < 100000; ++terms) {
            numf_t *part = NULL;
            bool ok = numf_replace(&term, numf_binary(term, square, NUMF_MULTIPLY, working)) &&
                      numf_replace(&term, numf_with_long(term, (long)terms, NUMF_DIVIDE, working));
            if (ok)
                part = numf_with_long(term, 2 * (long)terms + 1, NUMF_DIVIDE, working);
            ok = part && numf_replace(&sum, numf_binary(sum, part, terms & 1 ? NUMF_SUBTRACT : NUMF_ADD, working));
            __int128 term_top = part ? numf_top(part) : INT64_MIN;
            numf_free(part);
            if (!ok) {
                numf_free(sum);
                sum = NULL;
                break;
            }
            if (term_top < numf_top(sum) - (__int128)working - 8) {
                truncation = term_top;
                break;
            }
        }
        numf_free(square);
        numf_free(term);
        if (terms == 100000) {
            numf_free(sum);
            errno = ERANGE;
            return -1;
        }
    }
    const numf_t *constant = numf_constant_borrow(NUMF_CONST_NEG_TWO_OVER_SQRT_PI, working);
    numf_t *linear = sum && constant ? numf_binary(sum, constant, NUMF_MULTIPLY, working) : NULL;
    numf_free(sum);
    if (!linear || !numf_replace(&linear, numf_scaled(linear, 0, true, working))) {
        numf_free(linear);
        return -1;
    }
    __int128 error = numf_top(linear) - working + 10 + 64u - (unsigned)__builtin_clzll(terms + 1);
    if (truncation > error)
        error = truncation;
    ++error;
    if (complement) {
        if (!numf_replace(&linear, numf_scaled(linear, 0, true, working)) ||
            !numf_replace(&linear, numf_with_long(linear, 1, NUMF_ADD, working))) {
            numf_free(linear);
            return -1;
        }
        __int128 subtraction = 2 - (__int128)working;
        if (subtraction > error)
            error = subtraction;
        ++error;
    }
    __int128 allowance = error - numf_top(linear) + working;
    int status = allowance > UINT_MAX ? 0 : numf_round_relative(linear, allowance < 0 ? 0 : (unsigned)allowance,
                                                               precision, result);
    numf_free(linear);
    return status;
}

/* For |x|<1/2, high-word coefficient truncation contributes below u/3 to the normalised
 * polynomial, u=2^-64. Horner, square and reconstruction roundings contribute below3u.
 * Native capture of the existing106-bit normaliser and two products keep relative erf error
 * below10u. The complementary result is above.47, so its relative error stays below16u.
 * The radius accepted below is at least16u relatively in all four host rounding modes.
 * On1/2<=|x|<=3/4, the omitted alternating tail is below2^-66. Coefficient truncation
 * sums below(16/7)u; directed square/Horner/reconstruction errors remain below32u
 * relatively for erf. Since erfc(3/4)>1/4, reflection and subtraction keep its error
 * below128u. The wider admission uses at least256u, with the same endpoint decision. */
int numf_error_short(const numf_t *source, bool complement, size_t precision, numf_t **result)
{
    if (numf_top(source) < -16)
        return tiny_error(source, complement, precision, result);
    if (precision > 1024)
        return 0;
    if (precision > 106)
        return grid_error(source, complement, precision, result);
    if (precision > 53)
        return pair_error(source, complement, false, precision, result);
    if (LDBL_MANT_DIG != 64)
        return 0;
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    if (view.count != 1 || 64u - (unsigned)__builtin_clzll(view.words[0]) > 53)
        return 0;
    __int128 top = (__int128)view.scale + 64u - (unsigned)__builtin_clzll(view.words[0]);
    if (top < -16 || top > 0)
        return 0;
    bool extended = top == 0;
    unsigned bits = 64u - (unsigned)__builtin_clzll(view.words[0]);
    if (extended && bits > 1 && view.words[0] > (UINT64_C(3) << (bits - 2)))
        return 0;
    pthread_once(&short_coefficients_once, initialise_short_coefficients);
    long double x = ldexpl((long double)view.words[0], (int)view.scale);
    if (view.negative)
        x = -x;
    long double square = x * x, polynomial = (long double)short_coefficients[15] * 0x1p-64L;
    for (unsigned k = 15; k; --k)
        polynomial = (long double)short_coefficients[k - 1] * 0x1p-64L - square * polynomial;
    long double factor = -((long double)QF_NEG_TWO_OVER_SQRT_PI.hi + (long double)QF_NEG_TWO_OVER_SQRT_PI.lo);
    long double value = factor * x * (1 - square * polynomial);
    if (complement)
        value = 1 - value;
    double high = (double)value, low = (double)(value - (long double)high);
    int status = numf_round_qfloat_interval((qfloat_t){high, low}, extended ? 55 : 59, precision, result);
    return status ? status : pair_error(source, complement, false, precision, result);
}

/* On square<64, the positive sum stays below2^94. Sixteen spare fractional bits and
 * shared integer spans bound grid losses below8*(N+2)^2*sum units. The enclosing radius
 * uses the actual term count at every admitted precision. The three high words contain
 * the same precision-independent growth bound through4608 work bits. */
static int positive_kummer_grid(const numf_t *square, size_t precision, numf_t **result, size_t *terms)
{
    if (!square || !result || !terms) {
        errno = EINVAL;
        return -1;
    }
    if (precision < 32 || precision > 4608 || numf_top(square) > 6)
        return 0;
    numf_view_t view;
    if (!numf_borrow(square, &view))
        return -1;
    if (view.negative && view.count)
        return 0;
    size_t fractional = precision + 16, capacity = (fractional + 63) / 64 + 3;
    uint64_t storage[7 * capacity];
    memset(storage, 0, sizeof(storage));
    uint64_t *factor = storage, *term = factor + capacity, *sum = term + capacity;
    uint64_t *next = sum + capacity, *product = next + 2 * capacity;
    number_integer_view_t original = {.words = view.words, .count = view.count};
    __int128 shift = (__int128)view.scale + fractional + 1;
    size_t factor_count = shift < 0 ?
        num_integer_shift_right_words(factor, &original, (size_t)-shift, NULL, NULL) :
        num_integer_shift_left_words(factor, &original, (size_t)shift);
    if (factor_count == SIZE_MAX)
        return -1;
    if (factor_count > capacity) {
        errno = EOVERFLOW;
        return -1;
    }
    size_t whole = (fractional - 1) / 64;
    unsigned part = (fractional - 1) % 64;
    uint64_t bound = whole < factor_count ? factor[whole] >> part : 0;
    if (part && whole + 1 < factor_count)
        bound |= factor[whole + 1] << (64 - part);
    ++bound;
    term[fractional / 64] = UINT64_C(1) << (fractional % 64);
    sum[fractional / 64] = term[fractional / 64];
    size_t term_count = fractional / 64 + 1, sum_count = term_count;
    for (size_t n = 1; n < 100000; ++n) {
        size_t count = num_integer_product_span(product, term, term_count, factor, factor_count);
        if (count == SIZE_MAX)
            return -1;
        number_integer_view_t multiplied = {.words = product, .count = count};
        count = num_integer_shift_right_words(next, &multiplied, fractional, NULL, NULL);
        if (count == SIZE_MAX)
            return -1;
        if (count > capacity) {
            errno = EOVERFLOW;
            return -1;
        }
        if (count) {
            num_integer_divide_word_span(next, next, count, 2 * n + 1);
            if (!next[count - 1])
                --count;
        }
        memset(next + count, 0, (capacity - count) * sizeof(*next));
        if (num_integer_accumulate_words(sum, next, capacity, false)) {
            errno = EOVERFLOW;
            return -1;
        }
        if (count > sum_count)
            sum_count = count;
        if (sum_count < capacity && sum[sum_count])
            ++sum_count;
        size_t sum_bits = 64 * sum_count - (unsigned)__builtin_clzll(sum[sum_count - 1]);
        size_t term_bits = count ? 64 * count - (unsigned)__builtin_clzll(next[count - 1]) : 0;
        bool small = !count || (sum_bits > term_bits && sum_bits - term_bits > precision + 16);
        if (small && 2 * n + 3 > bound) {
            numf_t *owner = numf_from_words(sum, sum_count, -(int64_t)fractional, false, precision);
            if (!owner)
                return -1;
            *result = owner;
            *terms = n;
            return 1;
        }
        memcpy(term, next, count * sizeof(*term));
        term_count = count;
    }
    errno = ERANGE;
    return -1;
}

static numf_t *positive_kummer(const numf_t *square, size_t precision, size_t *terms)
{
    numf_t *grid = NULL;
    int status = positive_kummer_grid(square, precision, &grid, terms);
    if (status)
        return grid;
    numf_t *values[4] = {numf_small(1, precision), numf_small(1, precision),
                         numf_scaled(square, 1, false, precision), NULL};
    numf_t *answer = NULL;
    if (!values[0] || !values[1] || !values[2])
        goto finish;
    for (long k = 1; k < (LONG_MAX - 1) / 2; ++k) {
        if (!numf_replace(values, numf_binary(values[0], values[2], NUMF_MULTIPLY, precision)) ||
            !numf_replace(values, numf_with_long(values[0], 2 * k + 1, NUMF_DIVIDE, precision)) ||
            !numf_replace(values + 1, numf_binary(values[1], values[0], NUMF_ADD, precision)))
            goto finish;
        if (numf_term_done(values[0], values[1], precision)) {
            /* Once the remaining ratios are below1/2, twice this positive term bounds the tail. */
            numf_t *index = numf_small(2 * k + 1, precision);
            numf_t *twice = index ? numf_scaled(values[2], 1, false, precision) : NULL;
            bool valid = index && twice;
            bool bounded = valid && numf_order(index, twice) > 0;
            numf_free(index);
            numf_free(twice);
            if (!valid)
                goto finish;
            if (bounded) {
                *terms = (size_t)k;
                answer = values[1];
                values[1] = NULL;
                goto finish;
            }
        }
    }
    errno = EOVERFLOW;
finish:
    numf_clear(values, 4);
    return answer;
}

/* Decreasing asymptotic terms share one bounded integer grid. Products include their odd factor
 * before truncation, losing less than one unit each. The reciprocal's error and the contracting
 * recurrence fit16*N^2 units; the omitted asymptotic term retains its separate analytic bound. */
static numf_t *complement_grid(const numf_t *square, size_t precision, size_t goal,
                                size_t *terms, __int128 *truncation)
{
    size_t fractional = precision - 8, count = fractional / 64 + 1;
    uint64_t storage[8 * count + 4];
    memset(storage, 0, sizeof(storage));
    uint64_t *term = storage, *sum = term + count, *reciprocal = sum + count;
    uint64_t *product = reciprocal + count, *scaled = product + 2 * count + 1;
    numf_t *one = numf_small(1, precision), *denominator = numf_scaled(square, 1, false, precision);
    numf_t *inverse = one && denominator ? numf_binary(one, denominator, NUMF_DIVIDE, precision) : NULL;
    numf_view_t view;
    bool ok = inverse && numf_borrow(inverse, &view) && import_grid(reciprocal, count, &view, fractional);
    numf_free(one);
    numf_free(denominator);
    numf_free(inverse);
    if (!ok)
        return NULL;
    term[fractional / 64] = UINT64_C(1) << (fractional % 64);
    memcpy(sum, term, count * sizeof(*sum));
    size_t inverse_count = grid_words(reciprocal, count);
    for (size_t n = 1; n < 100000; ++n) {
        uint64_t odd = 2 * n - 1;
        size_t used = num_integer_product_span(product, term, grid_words(term, count),
                                                 reciprocal, inverse_count);
        if (used == SIZE_MAX)
            return NULL;
        used = num_integer_product_span(scaled, product, used, &odd, 1);
        if (used == SIZE_MAX)
            return NULL;
        number_integer_view_t complete = {.words = scaled, .count = used};
        used = num_integer_shift_right_words(term, &complete, fractional, NULL, NULL);
        if (used == SIZE_MAX || used > count) {
            if (used != SIZE_MAX)
                errno = EOVERFLOW;
            return NULL;
        }
        memset(term + used, 0, (count - used) * sizeof(*term));
        num_integer_accumulate_words(sum, term, count, n & 1);
        __int128 top = used ? (__int128)(used - 1) * 64 + 64u -
                                 (unsigned)__builtin_clzll(term[used - 1]) - fractional : INT64_MIN;
        if (!used || top < -(__int128)goal - 2) {
            unsigned length = 64u - (unsigned)__builtin_clzll(n + 1);
            __int128 grid_error = -(__int128)fractional + 4 + 2 * length;
            *truncation = used && top + 1 > grid_error ? top + 2 : grid_error + 1;
            *terms = n;
            return numf_from_words(sum, grid_words(sum, count), -(int64_t)fractional, false, precision);
        }
    }
    errno = ERANGE;
    return NULL;
}

static numf_t *positive_complement_tail(const numf_t *square, size_t precision, size_t goal,
                                        size_t *terms, __int128 *truncation)
{
    if (precision <= 320)
        return complement_grid(square, precision, goal, terms, truncation);
    numf_t *values[3] = {numf_small(1, precision), numf_small(1, precision),
                         numf_scaled(square, 1, false, precision)};
    numf_t *answer = NULL;
    if (!values[0] || !values[1] || !values[2])
        goto finish;
    /* The first omitted term bounds the positive-real remainder. Requested accuracy, rather than
     * the temporary mantissa length, determines truncation; its actual bound is returned separately. */
    for (long k = 1; k < (LONG_MAX - 1) / 2; ++k) {
        if (!numf_replace(values, numf_with_long(values[0], 2 * k - 1, NUMF_MULTIPLY, precision)) ||
            !numf_replace(values, numf_binary(values[0], values[2], NUMF_DIVIDE, precision)) ||
            !numf_replace(values + 1, numf_binary(values[1], values[0], k & 1 ? NUMF_SUBTRACT : NUMF_ADD,
                                                precision)))
            goto finish;
        if (numf_top(values[0]) < -(__int128)goal - 2) {
            *terms = (size_t)k;
            *truncation = numf_top(values[0]) + 1;
            answer = values[1];
            values[1] = NULL;
            goto finish;
        }
    }
    errno = EOVERFLOW;
finish:
    numf_clear(values, 3);
    return answer;
}

/* Keep unrounded work and its absolute error budget separate from the enclosing owner's decision. */
static numf_t *error_work(const numf_t *source, bool complement, size_t precision, size_t target,
                           __int128 *error, numf_t **slope)
{
    if (!source || !error || !target || target > precision || precision < 32 || precision > LONG_MAX ||
        !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return NULL;
    if (!view.count) {
        numf_t *value = complement ? numf_small(1, precision) : numf_scaled(source, 0, false, precision);
        if (value && slope) {
            const numf_t *constant = numf_constant_borrow(NUMF_CONST_2_SQRTPI, precision);
            numf_t *derivative = constant ? numf_scaled(constant, 0, complement, precision) : NULL;
            if (!derivative) {
                numf_free(value);
                return NULL;
            }
            *slope = derivative;
        }
        *error = INT64_MIN;
        return value;
    }
    __int128 input_top = numf_top(source);
    unsigned precision_bits = 64u - (unsigned)__builtin_clzll(precision);
    /* |erfc(x)|<=exp(-x*x) for positive x. A lower bound x*x>=2*precision proves
     * the rounded unit (or reflected complementary two) without forming an enormous square. */
    if (!slope && (!complement || view.negative) && input_top > 0 &&
        2 * (input_top - 1) >= precision_bits + 1) {
        *error = -(__int128)precision;
        return numf_small(complement ? 2 : view.negative ? -1 : 1, precision);
    }
    numf_t *values[7] = {numf_scaled(source, 0, view.negative, precision)};
    numf_t *answer = NULL, *derivative = NULL;
    if (!values[0])
        goto finish;
    values[1] = numf_binary(values[0], values[0], NUMF_MULTIPLY, precision);
    size_t extra = precision > target ? precision - target : 0;
    size_t goal = target + (target < 32 ? 8 : 16) + (extra > 80 ? (extra - 80) / 2 : 0);
    if (goal > precision)
        goal = precision;
    values[2] = values[1] ? numf_small((long)(goal - goal / 4 + 3), precision) : NULL;
    if (!values[2])
        goto finish;
    bool tail = numf_order(values[1], values[2]) >= 0;
    size_t terms = 0;
    __int128 truncation = INT64_MIN;
    values[3] = tail ? positive_complement_tail(values[1], precision, goal, &terms, &truncation) :
                       positive_kummer(values[1], precision, &terms);
    if (!values[3])
        goto finish;
    values[4] = numf_scaled(values[1], 0, true, precision);
    values[5] = values[4] ? numf_eval_work(NUMF_EXP, values[4], precision) : NULL;
    if (!values[5] || !numf_replace(values + 3, numf_binary(values[3], values[5], NUMF_MULTIPLY, precision)))
        goto finish;
    const numf_t *inverse_root_pi = numf_constant_borrow(NUMF_CONST_SQRT1ONPI, precision);
    if (!inverse_root_pi ||
        !numf_replace(values + 3, numf_binary(values[3], inverse_root_pi, NUMF_MULTIPLY, precision)))
        goto finish;
    if (slope) {
        derivative = numf_binary(values[5], inverse_root_pi, NUMF_MULTIPLY, precision);
        if (!derivative || !numf_replace(&derivative, numf_scaled(derivative, 1, complement, precision)))
            goto finish;
    }
    values[6] = numf_binary(values[3], values[0], tail ? NUMF_DIVIDE : NUMF_MULTIPLY, precision);
    if (!values[6])
        goto finish;
    if (!tail && !numf_replace(values + 6, numf_scaled(values[6], 1, false, precision)))
        goto finish;
    __int128 peak = numf_top(values[6]);
    if (tail != complement) {
        if (!numf_replace(values + 6, numf_scaled(values[6], 0, true, precision)) ||
            !numf_replace(values + 6, numf_with_long(values[6], 1, NUMF_ADD, precision)))
            goto finish;
    }
    if (view.negative) {
        if (!numf_replace(values + 6, numf_scaled(values[6], 0, true, precision)))
            goto finish;
        if (complement && !numf_replace(values + 6, numf_with_long(values[6], 2, NUMF_ADD, precision)))
            goto finish;
    }
    __int128 final_top = numf_top(values[6]), square_top = numf_top(values[1]);
    if (final_top > peak)
        peak = final_top;
    if (tail != complement || (view.negative && complement))
        if (peak < 2)
            peak = 2;
    unsigned logarithm = 64u - (unsigned)__builtin_clzll(precision);
    unsigned term_bits = 64u - (unsigned)__builtin_clzll(terms + 1);
    *error = peak - precision + 24 + logarithm + 2 * term_bits + (square_top > 0 ? square_top : 0);
    if (tail) {
        if (square_top <= 13) {
            /* On x*x<8192 the exponential reduction stays in its bounded int64 scale path.
             * Its128*w-ulp seed/reconstruction,16*N^2 grid units, square capture and the
             * final positive products/divisions add as error sources rather than multiply.
             * Three guard powers above their largest bound enclose their sum. */
            unsigned radius = 14 + logarithm, series = 14 + 2 * term_bits;
            if (series > radius)
                radius = series;
            unsigned capture = 8 + (square_top > 0 ? (unsigned)square_top : 0);
            if (capture > radius)
                radius = capture;
            *error = peak - precision + radius + 3;
        }
        __int128 remainder = numf_top(values[6]) + truncation + 3;
        if (remainder > *error)
            *error = remainder;
        ++*error;
    }
    answer = values[6];
    values[6] = NULL;
    if (slope) {
        *slope = derivative;
        derivative = NULL;
    }
finish:
    numf_clear(values, 7);
    numf_free(derivative);
    return answer;
}

/* Keep the ordinary forward family's work and error policy without requesting a derivative owner. */
numf_t *numf_error_work(const numf_t *source, bool complement, size_t precision, size_t target, __int128 *error)
{
    return error_work(source, complement, precision, target, error, NULL);
}

/* Inverse refinement shares the forward exponential instead of computing it a second time. */
numf_t *numf_error_slope_work(const numf_t *source, bool complement, size_t precision, size_t target,
                               __int128 *error, numf_t **slope)
{
    if (!slope) {
        errno = EINVAL;
        return NULL;
    }
    return error_work(source, complement, precision, target, error, slope);
}
