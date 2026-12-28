/**
 * @file numf_constants.c
 * @brief Shared immutable generations for the native mathematical constant catalogue.
 *
 * Machin's formula supplies pi. Exact native integer intervals certify initial binary prefixes for
 * log(2) and a dyadic exponential basis; runtime interval rounding admits only agreeing endpoints.
 * Larger or ambiguous requests retain independent arithmetic, including binary-split log(2).
 * Scalar exponential anchors retain one factor rather than unused paired hyperbolic components. Derived constants
 * use their native owning families. Euler's constant uses a Bessel/harmonic quotient; central-binomial
 * series supply Catalan and Apéry constants. Guarded native arithmetic supplies their finite digits;
 * differential tests do not constitute a universal correct-rounding proof.
 * A mutex protects publication, while expensive computation happens outside the lock. Old immutable
 * generations remain reachable for process lifetime so borrowed views survive concurrent precision growth.
 * Cache hits acquire the published immutable pointer without entering that mutex. Small dyadic paired
 * circular/hyperbolic anchors share that policy; every remaining source bit is evaluated independently.
 * Final module shutdown releases the generations after ordinary consumers have finished.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMF_CONSTANT_SEED_DATA_INTERNAL_ACCESS
#include "numf_constant_seed_data.h"
#define MARS_NUMF_CONSTANT_SEED_DATA_INTERNAL_ACCESS
#include "numf_exponential_basis_data.h"

/* Construction of a catalogue recipe consumes ordinary guarded source digits. Retaining the source's
 * symbolic identity here could recursively request the very derived constant being constructed. */
static numf_t *constant_point(numf_constant_t constant, size_t precision)
{
    const numf_t *source = numf_constant_borrow(constant, precision);
    numf_view_t view;
    return source && numf_borrow(source, &view) ?
        numf_from_words(view.words, view.count, view.scale, view.negative, precision) : NULL;
}

static pthread_mutex_t cache_lock = PTHREAD_MUTEX_INITIALIZER;
typedef struct _constant_generation_t {
    numf_t *values[2];
    struct _constant_generation_t *previous;
    size_t precision;
} constant_generation_t;

static constant_generation_t *cache[NUMF_CONST_COUNT];
static constant_generation_t *atan_cache[17];
static constant_generation_t *atan_quadrant_cache[3 * 17];
static constant_generation_t *log_cache[769];
static constant_generation_t *pair_cache[2 * 19 * (8 + 128)];
static constant_generation_t *exponential_cache[19 * 8];

/* Every predecessor remains valid until module shutdown; none is discarded during precision growth. */
static void clear_generations(constant_generation_t **slots, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        constant_generation_t *generation = slots[i];
        slots[i] = NULL;
        while (generation) {
            constant_generation_t *previous = generation->previous;
            numf_clear(generation->values, 2);
            free(generation);
            generation = previous;
        }
    }
}

/* Run after ordinary finalisers so their numerical work can still borrow every published generation. */
static void __attribute__((destructor(101))) shutdown_constants(void)
{
    clear_generations(cache, NUMF_CONST_COUNT);
    clear_generations(atan_cache, sizeof atan_cache / sizeof *atan_cache);
    clear_generations(atan_quadrant_cache, sizeof atan_quadrant_cache / sizeof *atan_quadrant_cache);
    clear_generations(log_cache, sizeof log_cache / sizeof *log_cache);
    clear_generations(pair_cache, sizeof pair_cache / sizeof *pair_cache);
    clear_generations(exponential_cache, sizeof exponential_cache / sizeof *exponential_cache);
}

static numf_t *pi_constant(size_t p)
{
    numf_t *v[6] = {numf_small(1, p)};
    numf_t *result = NULL;
    if (!v[0] || !numf_replace(&v[1], numf_with_long(v[0], 5, NUMF_DIVIDE, p)) ||
        !numf_replace(&v[2], numf_with_long(v[0], 239, NUMF_DIVIDE, p)) ||
        !numf_replace(&v[3], numf_atan_series(v[1], p)) ||
        !numf_replace(&v[4], numf_atan_series(v[2], p)) ||
        !numf_replace(&v[3], numf_scaled(v[3], 4, false, p)) ||
        !numf_replace(&v[4], numf_scaled(v[4], 2, false, p)))
        goto finish;
    result = numf_binary(v[3], v[4], NUMF_SUBTRACT, p);
finish:
    numf_clear(v, 6);
    return result;
}

/* Both generated families store a certified floor on the same binary grid. The exact
 * upper neighbour is constructed locally; only matching rounded endpoints are admitted. */
static int constant_seed_round(const uint64_t *digits, size_t count, size_t precision, numf_t **result)
{
    if (precision > 16320)
        return 0;
    uint64_t upper[257];
    memcpy(upper, digits, count * sizeof(*digits));
    for (size_t i = 0; i < count && !++upper[i]; ++i) {}
    return numf_round_interval_words(digits, upper, count, -16384, false, precision, result);
}

static numf_t *log_two_constant(size_t p)
{
    numf_t *seed = NULL;
    int status = constant_seed_round(logarithm_two_seed_words, 256, p, &seed);
    if (status)
        return seed;
    if (p >= 512) return numf_series_binary_log_two(p);
    numf_t *one = numf_small(1, p), *third = one ? numf_with_long(one, 3, NUMF_DIVIDE, p) : NULL;
    numf_t *result = third ? numf_log_series(third, p) : NULL;
    numf_free(one);
    numf_free(third);
    return result;
}

static numf_t *log_ten_constant(size_t p)
{
    numf_t *ten = numf_small(10, p), *result = ten ? numf_explog_work(NUMF_LOG, ten, p) : NULL;
    numf_free(ten);
    return result;
}

static numf_t *e_constant(size_t p)
{
    numf_t *one = numf_small(1, p), *result = one ? numf_explog_work(NUMF_EXP, one, p) : NULL;
    numf_free(one);
    return result;
}

/* For an interval of positive k, P/Q is the product of n^2/k^2, T/Q the sum of
 * its partial products, W/Q the final product times sum(1/k), and V/Q the sum
 * of each partial product times its accumulated harmonic number. A common k^3
 * denominator makes the leaf and initial merge formulae integral. Once those integers exceed
 * the guarded budget, positive floating states retain a bounded error without denominator growth. */
typedef struct {
    number_t product;
    number_t denominator;
    number_t sum;
    number_t weighted_product;
    number_t weighted_sum;
} euler_sum_t;

typedef struct {
    void (*leaf)(long, number_t, euler_sum_t *);
    void (*extend)(const euler_sum_t *, const euler_sum_t *, euler_sum_t *);
    void (*parts)(const euler_sum_t *, number_t *, number_t *);
    unsigned fields;
    long first;
    unsigned guard_factor;
} constant_sum_policy_t;

enum { CONSTANT_SUM_EULER, CONSTANT_SUM_APERY, CONSTANT_SUM_CATALAN };

static void constant_sum_clear(euler_sum_t *value)
{
    num_destroy(&value->product);
    num_destroy(&value->denominator);
    num_destroy(&value->sum);
    num_destroy(&value->weighted_product);
    num_destroy(&value->weighted_sum);
}

static number_t constant_sum_products(number_t a, number_t b, number_t c, number_t d)
{
    number_t left = num_mul(a, b), right = num_mul(c, d);
    number_t result = num_is_valid(left) && num_is_valid(right) ? num_add(left, right) : (number_t){0};
    num_destroy(&left);
    num_destroy(&right);
    return result;
}

static void euler_leaf(long first, number_t square, euler_sum_t *value)
{
    number_t index = num_create_from_long(first), squared = num_mul(index, index);
    value->denominator = num_mul(squared, index);
    value->product = num_mul(square, index);
    value->sum = num_clone(value->product);
    value->weighted_product = num_clone(square);
    value->weighted_sum = num_clone(square);
    num_destroy(&index);
    num_destroy(&squared);
}

static void apery_leaf(long k, number_t parameter, euler_sum_t *value)
{
    (void)parameter;
    number_t index = num_create_from_long(k), squared = num_mul(index, index), cube = num_mul(squared, index);
    number_t next = num_create_from_long(k + 1), next_squared = num_mul(next, next);
    number_t odd = num_create_from_long(2 * k + 1), denominator = num_mul(next_squared, odd);
    value->product = num_neg(cube);
    value->denominator = num_mul(denominator, NUM_TWO);
    value->sum = num_clone(value->product);
    num_destroy(&index); num_destroy(&squared); num_destroy(&cube);
    num_destroy(&next); num_destroy(&next_squared); num_destroy(&odd); num_destroy(&denominator);
}

static void catalan_leaf(long k, number_t parameter, euler_sum_t *value)
{
    (void)parameter;
    number_t next = num_create_from_long(k + 1), odd = num_create_from_long(2 * k + 1);
    number_t later = num_create_from_long(2 * k + 3), squared = num_mul(later, later);
    value->product = num_mul(next, odd);
    value->denominator = num_mul(squared, NUM_TWO);
    value->sum = num_clone(value->product);
    num_destroy(&next); num_destroy(&odd); num_destroy(&later); num_destroy(&squared);
}

static void euler_merge(const euler_sum_t *left, const euler_sum_t *right, euler_sum_t *value)
{
    value->weighted_product = constant_sum_products(left->weighted_product, right->product,
                                                     left->product, right->weighted_product);
    number_t partial = constant_sum_products(left->weighted_sum, right->denominator,
                                              left->weighted_product, right->sum);
    number_t final = num_mul(left->product, right->weighted_sum);
    value->weighted_sum = num_is_valid(partial) && num_is_valid(final) ? num_add(partial, final) : (number_t){0};
    num_destroy(&partial);
    num_destroy(&final);
}

static void harmonic_parts(const euler_sum_t *sum, number_t *numerator, number_t *denominator)
{
    *numerator = num_clone(sum->weighted_sum);
    *denominator = num_add(sum->denominator, sum->sum);
}

static void geometric_parts(const euler_sum_t *sum, number_t *numerator, number_t *denominator)
{
    *numerator = num_add(sum->denominator, sum->sum);
    *denominator = num_clone(sum->denominator);
}

static const constant_sum_policy_t constant_sums[] = {
    [CONSTANT_SUM_EULER]   = {euler_leaf,   euler_merge, harmonic_parts,  5, 1, 2},
    [CONSTANT_SUM_APERY]   = {apery_leaf,   NULL,        geometric_parts, 3, 1, 4},
    [CONSTANT_SUM_CATALAN] = {catalan_leaf, NULL,        geometric_parts, 3, 0, 2},
};

/* The three constant families share the product, denominator, partial-sum and guarded-capture work. */
static bool constant_split(long first, long last, number_t parameter, const constant_sum_policy_t *policy,
                           size_t working, euler_sum_t *result)
{
    euler_sum_t value = {0};
    if (last - first == 1) {
        policy->leaf(first, parameter, &value);
    } else {
        long middle = first + (last - first) / 2;
        euler_sum_t left = {0}, right = {0};
        bool ok = constant_split(first, middle, parameter, policy, working, &left) &&
                  constant_split(middle, last, parameter, policy, working, &right);
        if (ok) {
            value.product = num_mul(left.product, right.product);
            value.denominator = num_mul(left.denominator, right.denominator);
            value.sum = constant_sum_products(left.sum, right.denominator, left.product, right.sum);
            if (policy->extend)
                policy->extend(&left, &right, &value);
        }
        constant_sum_clear(&left);
        constant_sum_clear(&right);
    }
    number_t *const parts[] = {&value.product, &value.denominator, &value.sum,
                               &value.weighted_product, &value.weighted_sum};
    for (unsigned i = 0; i < policy->fields; ++i) {
        if (!num_is_valid(*parts[i])) {
            constant_sum_clear(&value);
            return false;
        }
    }
    if (num_is_exact(value.product) &&
        (num_bit_length(value.product) > working || num_bit_length(value.denominator) > working)) {
        for (unsigned i = 0; i < policy->fields; ++i) {
            number_t rounded = num_as_inexact_real_prec(*parts[i], working);
            if (!num_is_valid(rounded)) {
                constant_sum_clear(&value);
                return false;
            }
            num_destroy(parts[i]);
            *parts[i] = rounded;
        }
    }
    *result = value;
    return true;
}

static size_t constant_sum_precision(unsigned kind, size_t precision, long count)
{
    unsigned length = 64u - (unsigned)__builtin_clzll((uint64_t)count);
    return precision + 64 + constant_sums[kind].guard_factor * length;
}

static numf_t *constant_sum_value(unsigned kind, number_t parameter, long count, size_t working)
{
    NUM_SCOPE(scope);
    if (!scope)
        return NULL;
    const constant_sum_policy_t *policy = constant_sums + kind;
    euler_sum_t sums = {0};
    if (!constant_split(policy->first, policy->first + count, parameter, policy, working, &sums))
        return NULL;
    number_t numerator = {0}, denominator = {0};
    policy->parts(&sums, &numerator, &denominator);
    numf_t *result = NULL;
    if (num_is_valid(numerator) && num_is_valid(denominator)) {
        if (num_is_exact(numerator) && num_is_exact(denominator))
            result = numf_from_fraction(numerator, denominator, working);
        else {
            number_t ratio = num_div(numerator, denominator);
            if (num_is_valid(ratio)) {
                numr_t source = num_real_borrow(ratio);
                result = numr_float_copy(&source, working);
            }
        }
    }
    constant_sum_clear(&sums);
    return result;
}

/* Brent-McMillan's two Bessel sums share one product tree. At p>=4096, n>=p/4+48
 * makes the omitted K_0/I_0 quotient smaller than 8*exp(-4n). Truncation after4n terms
 * costs less than2*(2+log(4n))*(e/4)^(8n): k!>=(k/e)^k bounds the first omitted term,
 * and all subsequent ratios are below1/16. Both tails are below2^(-p-128).
 * Every state is positive, and each expanded monomial uses each leaf at most once. Products,
 * positive sums and first floating captures contribute fewer than32N relative working ulps.
 * Sixty-four guard bits plus twice the bit length of N cover that error, the final quotient,
 * logarithm and cancellation before capture at p. */
static numf_t *euler_constant_split(size_t precision)
{
    if (precision > (size_t)LONG_MAX - 256 || precision < 4096) {
        errno = EOVERFLOW;
        return NULL;
    }
    NUM_SCOPE(scope);
    if (!scope)
        return NULL;
    long n = (long)((precision + 195) / 4), count = 4 * n;
    size_t working = constant_sum_precision(CONSTANT_SUM_EULER, precision, count);
    number_t integer = num_create_from_long(n), square = num_mul(integer, integer);
    numf_t *quotient = NULL, *argument = NULL, *logarithm = NULL, *difference = NULL, *result = NULL;
    if (!num_is_valid(square))
        goto finish;
    quotient = constant_sum_value(CONSTANT_SUM_EULER, square, count, working);
    argument = quotient ? numf_small(n, working) : NULL;
    logarithm = argument ? numf_explog_work(NUMF_LOG, argument, working) : NULL;
    difference = logarithm ? numf_binary(quotient, logarithm, NUMF_SUBTRACT, working) : NULL;
    result = difference ? numf_with_precision(difference, precision) : NULL;
finish:
    numf_free(quotient);
    numf_free(argument);
    numf_free(logarithm);
    numf_free(difference);
    return result;
}

/* Both central-binomial tails decrease by at least four per term. The Catalan sum is positive;
 * the alternating Apery merge has cancellation condition below three. Its product-tree depth
 * and positive monomials give a conservative cubic-in-N working-ulp allowance, covered by the
 * extra four bit lengths. N=ceil((p+128)/2) puts either series tail below2^(-p-128). */
static numf_t *geometric_constant_sum(unsigned kind, size_t precision, size_t *working)
{
    if (precision > (size_t)LONG_MAX - 256) { errno = EOVERFLOW; return NULL; }
    long count = (long)((precision + 129) / 2);
    *working = constant_sum_precision(kind, precision, count);
    return constant_sum_value(kind, NUM_ONE, count, *working);
}

static numf_t *catalan_constant_split(size_t precision)
{
    size_t working = 0;
    numf_t *v[6] = {geometric_constant_sum(CONSTANT_SUM_CATALAN, precision, &working)};
    numf_t *result = NULL;
    if (!v[0] || !numf_replace(v, numf_with_long(v[0], 3, NUMF_MULTIPLY, working)) ||
        !numf_replace(v, numf_scaled(v[0], -3, false, working)))
        goto finish;
    v[1] = numf_small(3, working);
    if (!v[1] || !numf_replace(v + 1, numf_sqrt(v[1], working)) ||
        !numf_replace(v + 1, numf_with_long(v[1], 2, NUMF_ADD, working)) ||
        !numf_replace(v + 1, numf_explog_work(NUMF_LOG, v[1], working)))
        goto finish;
    v[2] = constant_point(NUMF_CONST_PI, working);
    v[3] = v[2] ? numf_binary(v[1], v[2], NUMF_MULTIPLY, working) : NULL;
    if (!v[3] || !numf_replace(v + 3, numf_scaled(v[3], -3, false, working)))
        goto finish;
    v[4] = numf_binary(v[0], v[3], NUMF_ADD, working);
    result = v[4] ? numf_with_precision(v[4], precision) : NULL;
finish:
    numf_clear(v, 6);
    return result;
}

static numf_t *apery_constant_split(size_t precision)
{
    size_t working = 0;
    numf_t *value = geometric_constant_sum(CONSTANT_SUM_APERY, precision, &working), *result = NULL;
    if (value && numf_replace(&value, numf_with_long(value, 5, NUMF_MULTIPLY, working)) &&
        numf_replace(&value, numf_scaled(value, -2, false, working)))
        result = numf_with_precision(value, precision);
    numf_free(value);
    return result;
}

/* Brent–McMillan's S/I - ln(n) has a positive omitted K/I of order exp(-4n).
 * n >= (p+64)/4 makes that remainder smaller than the selected guard budget in binary. */
static numf_t *euler_constant(size_t p)
{
    if (p >= 4096)
        return euler_constant_split(p);
    if (p > (size_t)LONG_MAX - 256) {
        errno = EOVERFLOW;
        return NULL;
    }
    long n = (long)((p + 67) / 4), k = 0;
    numf_t *v[8] = {numf_small(1, p), numf_small(1, p), numf_small(0, p), numf_small(0, p)};
    numf_t *result = NULL;
    if (!v[0] || !v[1] || !v[2] || !v[3])
        goto finish;
    for (;;) {
        if (k == LONG_MAX) {
            errno = EOVERFLOW;
            goto finish;
        }
        ++k;
        /* t(k) = t(k-1) (n/k)^2, h(k) = h(k-1)+1/k. */
        if (!numf_replace(&v[0], numf_with_long(v[0], n, NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[0], numf_with_long(v[0], k, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[0], numf_with_long(v[0], n, NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[0], numf_with_long(v[0], k, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[4], numf_small(1, p)) ||
            !numf_replace(&v[4], numf_with_long(v[4], k, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[2], numf_binary(v[2], v[4], NUMF_ADD, p)) ||
            !numf_replace(&v[1], numf_binary(v[1], v[0], NUMF_ADD, p)) ||
            !numf_replace(&v[5], numf_binary(v[0], v[2], NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[3], numf_binary(v[3], v[5], NUMF_ADD, p)))
            goto finish;
        if (k > n && numf_term_done(v[5], v[3], p))
            break;
    }
    if (!numf_replace(&v[6], numf_binary(v[3], v[1], NUMF_DIVIDE, p)) ||
        !numf_replace(&v[7], numf_small(n, p)) ||
        !numf_replace(&v[7], numf_explog_work(NUMF_LOG, v[7], p)))
        goto finish;
    result = numf_binary(v[6], v[7], NUMF_SUBTRACT, p);
finish:
    numf_clear(v, 8);
    return result;
}

/* G = pi*ln(2+sqrt(3))/8 + 3/8 sum(1/((2k+1)^2 binomial(2k,k))). */
static numf_t *catalan_constant(size_t p)
{
    if (p >= 4096)
        return catalan_constant_split(p);
    numf_t *v[6] = {numf_small(1, p), numf_small(1, p)};
    numf_t *result = NULL;
    if (!v[0] || !v[1])
        goto finish;
    for (long k = 0;; ++k) {
        if (k > (LONG_MAX - 3) / 2) {
            errno = EOVERFLOW;
            goto finish;
        }
        long odd = 2 * k + 3;
        if (!numf_replace(&v[0], numf_with_long(v[0], k + 1, NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[0], numf_with_long(v[0], 2 * k + 1, NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[0], numf_with_long(v[0], odd, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[0], numf_with_long(v[0], odd, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[0], numf_scaled(v[0], -1, false, p)) ||
            !numf_replace(&v[1], numf_binary(v[1], v[0], NUMF_ADD, p)))
            goto finish;
        if (numf_term_done(v[0], v[1], p))
            break;
    }
    if (!numf_replace(&v[1], numf_with_long(v[1], 3, NUMF_MULTIPLY, p)) ||
        !numf_replace(&v[1], numf_scaled(v[1], -3, false, p)) ||
        !numf_replace(&v[2], numf_small(3, p)) ||
        !numf_replace(&v[2], numf_sqrt(v[2], p)) ||
        !numf_replace(&v[2], numf_with_long(v[2], 2, NUMF_ADD, p)) ||
        !numf_replace(&v[2], numf_explog_work(NUMF_LOG, v[2], p)) ||
        !numf_replace(&v[3], constant_point(NUMF_CONST_PI, p)) ||
        !numf_replace(&v[4], numf_binary(v[3], v[2], NUMF_MULTIPLY, p)) ||
        !numf_replace(&v[4], numf_scaled(v[4], -3, false, p)))
        goto finish;
    result = numf_binary(v[1], v[4], NUMF_ADD, p);
finish:
    numf_clear(v, 6);
    return result;
}

/* zeta(3) = 5/2 sum(k>=1, (-1)^(k-1)/(k^3 binomial(2k,k))). */
static numf_t *apery_constant(size_t p)
{
    if (p >= 4096)
        return apery_constant_split(p);
    numf_t *term = numf_small(1, p), *sum = NULL, *result = NULL;
    if (!term || !numf_replace(&term, numf_scaled(term, -1, false, p)))
        goto finish;
    sum = numf_with_precision(term, p);
    if (!sum)
        goto finish;
    for (long k = 1;; ++k) {
        if (k > (LONG_MAX - 1) / 2) {
            errno = EOVERFLOW;
            goto finish;
        }
        if (!numf_replace(&term, numf_with_long(term, k, NUMF_MULTIPLY, p)) ||
            !numf_replace(&term, numf_with_long(term, k, NUMF_MULTIPLY, p)) ||
            !numf_replace(&term, numf_with_long(term, k, NUMF_MULTIPLY, p)) ||
            !numf_replace(&term, numf_with_long(term, k + 1, NUMF_DIVIDE, p)) ||
            !numf_replace(&term, numf_with_long(term, k + 1, NUMF_DIVIDE, p)) ||
            !numf_replace(&term, numf_with_long(term, 2 * k + 1, NUMF_DIVIDE, p)) ||
            !numf_replace(&term, numf_scaled(term, -1, true, p)) ||
            !numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, p)))
            goto finish;
        if (numf_term_done(term, sum, p))
            break;
    }
    if (numf_replace(&sum, numf_with_long(sum, 5, NUMF_MULTIPLY, p)))
        result = numf_scaled(sum, -1, false, p);
finish:
    numf_free(term);
    numf_free(sum);
    return result;
}

static numf_t *phi_constant(size_t p)
{
    numf_t *value = numf_small(5, p), *result = NULL;
    if (value && numf_replace(&value, numf_sqrt(value, p)) &&
        numf_replace(&value, numf_with_long(value, 1, NUMF_ADD, p)))
        result = numf_scaled(value, -1, false, p);
    numf_free(value);
    return result;
}

typedef enum { KEEP, ROOT, RECIPROCAL, LOGARITHM, SQUARE, CUBE } constant_operation_t;

typedef struct {
    numf_constant_t source;
    long integer;
    int shift;
    long factor;
    long divisor;
    constant_operation_t operation;
    bool negative;
} constant_recipe_t;

/* Data describes mathematical relationships rather than repeating arithmetic in one wrapper per constant. */
static const constant_recipe_t recipes[NUMF_CONST_COUNT] = {
    [NUMF_CONST_2PI]                  = {NUMF_CONST_PI,        0,  1, 1, 1, KEEP,       false},
    [NUMF_CONST_PI_2]                 = {NUMF_CONST_PI,        0, -1, 1, 1, KEEP,       false},
    [NUMF_CONST_NEG_PI_2]             = {NUMF_CONST_PI,        0, -1, 1, 1, KEEP,       true },
    [NUMF_CONST_PI_4]                 = {NUMF_CONST_PI,        0, -2, 1, 1, KEEP,       false},
    [NUMF_CONST_3PI_4]                = {NUMF_CONST_PI,        0, -2, 3, 1, KEEP,       false},
    [NUMF_CONST_PI_6]                 = {NUMF_CONST_PI,        0,  0, 1, 6, KEEP,       false},
    [NUMF_CONST_PI_3]                 = {NUMF_CONST_PI,        0,  0, 1, 3, KEEP,       false},
    [NUMF_CONST_2_PI]                 = {NUMF_CONST_PI,        0, -1, 1, 1, RECIPROCAL, false},
    [NUMF_CONST_INV_E]                = {NUMF_CONST_E,         0,  0, 1, 1, RECIPROCAL, false},
    [NUMF_CONST_NEG_INV_E]            = {NUMF_CONST_E,         0,  0, 1, 1, RECIPROCAL, true },
    [NUMF_CONST_INVLN2]               = {NUMF_CONST_LN2,       0,  0, 1, 1, RECIPROCAL, false},
    [NUMF_CONST_INVLN10]              = {NUMF_CONST_LN10,      0,  0, 1, 1, RECIPROCAL, false},
    [NUMF_CONST_SQRT_HALF]            = {0,                    1, -1, 1, 1, ROOT,       false},
    [NUMF_CONST_SQRT2]                = {0,                    2,  0, 1, 1, ROOT,       false},
    [NUMF_CONST_SQRT3]                = {0,                    3,  0, 1, 1, ROOT,       false},
    [NUMF_CONST_SQRT2_OVER_TWO]       = {NUMF_CONST_SQRT2,     0, -1, 1, 1, KEEP,       false},
    [NUMF_CONST_SQRT3_OVER_TWO]       = {NUMF_CONST_SQRT3,     0, -1, 1, 1, KEEP,       false},
    [NUMF_CONST_SQRT_2PI]             = {NUMF_CONST_PI,        0,  1, 1, 1, ROOT,       false},
    [NUMF_CONST_SQRT_PI]              = {NUMF_CONST_PI,        0,  0, 1, 1, ROOT,       false},
    [NUMF_CONST_SQRT_PI_OVER_TWO]     = {NUMF_CONST_PI,        0, -1, 1, 1, ROOT,       false},
    [NUMF_CONST_SQRT1ONPI]            = {NUMF_CONST_SQRT_PI,   0,  0, 1, 1, RECIPROCAL, false},
    [NUMF_CONST_2_SQRTPI]             = {NUMF_CONST_SQRT_PI,   0, -1, 1, 1, RECIPROCAL, false},
    [NUMF_CONST_NEG_TWO_OVER_SQRT_PI] = {NUMF_CONST_2_SQRTPI,  0,  0, 1, 1, KEEP,       true },
    [NUMF_CONST_INV_SQRT_2PI]         = {NUMF_CONST_SQRT_2PI,  0,  0, 1, 1, RECIPROCAL, false},
    [NUMF_CONST_LOG_SQRT_2PI]         = {NUMF_CONST_SQRT_2PI,  0,  0, 1, 1, LOGARITHM,  false},
    [NUMF_CONST_LN_2PI]               = {NUMF_CONST_PI,        0,  1, 1, 1, LOGARITHM,  false},
    [NUMF_CONST_PI_SQUARED]           = {NUMF_CONST_PI,        0,  0, 1, 1, SQUARE,     false},
    [NUMF_CONST_2PI_CUBED]            = {NUMF_CONST_PI,        0,  1, 1, 1, CUBE,       false},
    [NUMF_CONST_LN_PI]               = {NUMF_CONST_PI,        0,  0, 1, 1, LOGARITHM,  false},
    [NUMF_CONST_NEG_LOG_SQRT_2PI]     = {NUMF_CONST_LOG_SQRT_2PI, 0, 0, 1, 1, KEEP,    true },
};

/* Follow derivation aliases rather than maintaining another table of signed constant pairs.
 * Recipe dependencies are acyclic; the catalogue bound also rejects accidental metadata cycles. */
static bool constant_alias(numf_constant_t *identity, bool *negative)
{
    *negative = false;
    for (unsigned depth = 0; depth < NUMF_CONST_COUNT; ++depth) {
        const constant_recipe_t *recipe = recipes + *identity;
        if (recipe->integer || recipe->shift || recipe->factor != 1 || recipe->divisor != 1 ||
            recipe->operation != KEEP)
            return true;
        *negative ^= recipe->negative;
        *identity = recipe->source;
    }
    return false;
}

/* Mathematical recipe metadata is shared by every consumer, independently of numerical cache precision. */
bool numf_named_opposites(const numf_t *left, const numf_t *right)
{
    numf_constant_t a, b;
    bool negative_a, negative_b;
    if (!numf_constant_identity(left, &a) || !numf_constant_identity(right, &b) ||
        !constant_alias(&a, &negative_a) || !constant_alias(&b, &negative_b))
        return false;
    const constant_recipe_t *x = recipes + a, *y = recipes + b;
    negative_a ^= x->negative;
    negative_b ^= y->negative;
    if (negative_a == negative_b)
        return false;
    if (!x->divisor || !y->divisor)
        return a == b;
    return x->source == y->source && x->integer == y->integer && x->shift == y->shift &&
           x->factor == y->factor && x->divisor == y->divisor && x->operation == y->operation;
}

/* Catalogue reciprocals preserve their mathematical identity before rounded arithmetic reaches a branch point. */
int numf_named_reciprocal(const numf_t *left, const numf_t *right, size_t precision, numf_t **result)
{
    static const unsigned char reciprocals[NUMF_CONST_COUNT] = {
        [NUMF_CONST_E]            = NUMF_CONST_INV_E + 1,
        [NUMF_CONST_INV_E]        = NUMF_CONST_E + 1,
        [NUMF_CONST_NEG_INV_E]    = NUMF_CONST_E + 1,
        [NUMF_CONST_LN2]          = NUMF_CONST_INVLN2 + 1,
        [NUMF_CONST_INVLN2]       = NUMF_CONST_LN2 + 1,
        [NUMF_CONST_SQRT_PI]      = NUMF_CONST_SQRT1ONPI + 1,
        [NUMF_CONST_SQRT1ONPI]    = NUMF_CONST_SQRT_PI + 1,
        [NUMF_CONST_SQRT_2PI]     = NUMF_CONST_INV_SQRT_2PI + 1,
        [NUMF_CONST_INV_SQRT_2PI] = NUMF_CONST_SQRT_2PI + 1,
        [NUMF_CONST_SQRT2]        = NUMF_CONST_SQRT_HALF + 1,
        [NUMF_CONST_SQRT_HALF]    = NUMF_CONST_SQRT2 + 1,
        [NUMF_CONST_SQRT2_OVER_TWO] = NUMF_CONST_SQRT2 + 1,
    };
    numf_endpoint_t unit = numf_endpoint_kind(left);
    numf_constant_t identity;
    /* A named radical is an exact mathematical source, including in a precision snapshot.
     * Use guarded catalogue digits rather than first rounding its denominator to the result precision. */
    if (numf_constant_identity(right, &identity) && identity == NUMF_CONST_SQRT3) {
        if (precision > SIZE_MAX - 64) { errno = EOVERFLOW; return -1; }
        numf_t *point = constant_point(identity, precision + 64);
        *result = point ? numf_binary(left, point, NUMF_DIVIDE, precision) : NULL;
        numf_free(point);
        return *result ? 1 : -1;
    }
    if ((unit != NUMF_ENDPOINT_ONE && unit != NUMF_ENDPOINT_NEG_ONE) ||
        !numf_constant_identity(right, &identity) || !reciprocals[identity])
        return 0;
    bool negative = (unit == NUMF_ENDPOINT_NEG_ONE) != (identity == NUMF_CONST_NEG_INV_E);
    numf_t *value = numf_constant_work((numf_constant_t)(reciprocals[identity] - 1), precision);
    if (negative) value = numf_scaled_take(value, 0, true);
    if (!value) return -1;
    *result = value;
    return 1;
}

static numf_t *keep_constant(const numf_t *value, size_t p)
{
    return numf_with_precision(value, p);
}

static numf_t *reciprocal_constant(const numf_t *value, size_t p)
{
    numf_t *one = numf_small(1, p);
    numf_t *result = one ? numf_binary(one, value, NUMF_DIVIDE, p) : NULL;
    numf_free(one);
    return result;
}

static numf_t *logarithm_constant(const numf_t *value, size_t p)
{
    return numf_explog_work(NUMF_LOG, value, p);
}

static numf_t *square_constant(const numf_t *value, size_t p)
{
    return numf_binary(value, value, NUMF_MULTIPLY, p);
}

static numf_t *cube_constant(const numf_t *value, size_t p)
{
    numf_t *square = square_constant(value, p);
    numf_t *result = square ? numf_binary(square, value, NUMF_MULTIPLY, p) : NULL;
    numf_free(square);
    return result;
}

static numf_t *compute_constant(numf_constant_t constant, size_t p)
{
    static numf_t *(*const independent[NUMF_CONST_COUNT])(size_t) = {
        [NUMF_CONST_PI]               = pi_constant,
        [NUMF_CONST_LN2]              = log_two_constant,
        [NUMF_CONST_LN10]             = log_ten_constant,
        [NUMF_CONST_E]                = e_constant,
        [NUMF_CONST_EULER_MASCHERONI] = euler_constant,
        [NUMF_CONST_PHI]              = phi_constant,
        [NUMF_CONST_CATALAN]          = catalan_constant,
        [NUMF_CONST_APERY]            = apery_constant,
    };
    static numf_t *(*const operations[])(const numf_t *, size_t) = {
        [KEEP]       = keep_constant,
        [ROOT]       = numf_sqrt_words,
        [RECIPROCAL] = reciprocal_constant,
        [LOGARITHM]  = logarithm_constant,
        [SQUARE]     = square_constant,
        [CUBE]       = cube_constant,
    };
    if (independent[constant])
        return independent[constant](p);
    const constant_recipe_t *recipe = recipes + constant;
    numf_t *value = recipe->integer ? numf_small(recipe->integer, p) : constant_point(recipe->source, p);
    numf_t *result = NULL;
    if (!value || !numf_replace(&value, numf_scaled(value, recipe->shift, recipe->negative, p)))
        goto finish;
    if (recipe->factor != 1 && !numf_replace(&value, numf_with_long(value, recipe->factor, NUMF_MULTIPLY, p)))
        goto finish;
    if (recipe->divisor != 1 && !numf_replace(&value, numf_with_long(value, recipe->divisor, NUMF_DIVIDE, p)))
        goto finish;
    result = operations[recipe->operation](value, p);
finish:
    numf_free(value);
    return result;
}

/* Published generations are immutable. Keeping their predecessor chain avoids invalidating any borrowed
 * view, including a view read on another thread while a higher precision is first materialised. */
static const constant_generation_t *cached_generation(constant_generation_t **slot, unsigned index, size_t p,
                                                      bool (*compute)(unsigned, size_t, numf_t **))
{
    if (!p || p > SIZE_MAX - 64) {
        errno = EINVAL;
        return NULL;
    }
    size_t required = p + 64, target = required;
    constant_generation_t *current = __atomic_load_n(slot, __ATOMIC_ACQUIRE);
    if (current && current->precision >= required)
        return current;
    /* A published generation already proves every smaller non-zero budget is supported. Only a
     * growth request needs the full allocation/exponent arithmetic check. */
    if (!num_precision_valid(required)) {
        errno = EINVAL;
        return NULL;
    }
    pthread_mutex_lock(&cache_lock);
    current = __atomic_load_n(slot, __ATOMIC_RELAXED);
    if (current && current->precision >= required) {
        pthread_mutex_unlock(&cache_lock);
        return current;
    }
    if (current && current->precision <= SIZE_MAX / 2) {
        size_t doubled = 2 * current->precision;
        if (doubled > target && num_precision_valid(doubled))
            target = doubled;
    }
    pthread_mutex_unlock(&cache_lock);
    numf_t *computed[2] = {0};
    if (!compute(index, target, computed) || !computed[0] || !numf_escape(computed) ||
        (computed[1] && !numf_escape(computed + 1))) {
        numf_clear(computed, 2);
        return NULL;
    }
    constant_generation_t *generation = malloc(sizeof(*generation));
    if (!generation) {
        numf_clear(computed, 2);
        return NULL;
    }
    pthread_mutex_lock(&cache_lock);
    current = __atomic_load_n(slot, __ATOMIC_RELAXED);
    if (!current || current->precision < target) {
        *generation = (constant_generation_t){.values = {computed[0], computed[1]}, .previous = current,
                                                .precision = numf_precision(computed[0])};
        __atomic_store_n(slot, generation, __ATOMIC_RELEASE);
        generation = NULL;
        computed[0] = computed[1] = NULL;
    }
    current = __atomic_load_n(slot, __ATOMIC_RELAXED);
    pthread_mutex_unlock(&cache_lock);
    free(generation);
    numf_clear(computed, 2);
    return current;
}

static bool named_constant(unsigned index, size_t precision, numf_t **values)
{
    values[0] = compute_constant((numf_constant_t)index, precision);
    return values[0] != NULL;
}

/* Named constants retain the same immutable, guarded, precision-growing publication policy. */
const numf_t *numf_constant_borrow(numf_constant_t constant, size_t p)
{
    if ((unsigned)constant >= NUMF_CONST_COUNT) {
        errno = EINVAL;
        return NULL;
    }
    const constant_generation_t *generation = cached_generation(cache + constant, constant, p, named_constant);
    return generation ? generation->values[0] : NULL;
}

static bool atan_anchor(unsigned index, size_t precision, numf_t **values)
{
    uint64_t word = index;
    numf_t *input = numf_from_words(&word, word != 0, -4, false, precision);
    values[0] = input ? numf_atan_seed_work(input, precision) : NULL;
    numf_free(input);
    return values[0] != NULL;
}

/* A dense numerical grid reuses constant generations rather than fixed-precision decimal tables. */
const numf_t *numf_atan_anchor_borrow(unsigned index, size_t precision)
{
    if (index >= 17) {
        errno = EINVAL;
        return NULL;
    }
    const constant_generation_t *generation = cached_generation(atan_cache + index, index, precision, atan_anchor);
    return generation ? generation->values[0] : NULL;
}

/* Fold the fixed quadrant offset into the guarded anchor once, retaining the ordinary generation policy. */
static bool atan_quadrant(unsigned encoded, size_t precision, numf_t **values)
{
    unsigned quadrant = encoded / 17 + 1, index = encoded % 17;
    const numf_t *anchor = numf_atan_anchor_borrow(index, precision);
    const numf_t *offset = anchor ? numf_constant_borrow(quadrant == 1 ? NUMF_CONST_PI : NUMF_CONST_PI_2,
                                                        precision) : NULL;
    values[0] = offset ? numf_binary(offset, anchor, quadrant == 3 ? NUMF_ADD : NUMF_SUBTRACT, precision) : NULL;
    return values[0] != NULL;
}

/* Cartesian arguments reuse their fixed angle offset without materialising a second work sum on each call. */
const numf_t *numf_atan_quadrant_borrow(unsigned index, bool inverse, bool negative_abscissa, size_t precision)
{
    if (index >= 17) {
        errno = EINVAL;
        return NULL;
    }
    unsigned quadrant = 2u * inverse + negative_abscissa;
    if (!quadrant) return numf_atan_anchor_borrow(index, precision);
    unsigned encoded = 17 * (quadrant - 1) + index;
    const constant_generation_t *generation = cached_generation(atan_quadrant_cache + encoded, encoded,
                                                                precision, atan_quadrant);
    return generation ? generation->values[0] : NULL;
}

/* Nested dyadic grids use ln(n/b)=2*atanh((n-b)/(n+b)), without recursively consulting the grid. */
static bool log_anchor(unsigned index, size_t precision, numf_t **values)
{
    long base = index >= 768 ? 1024 : index >= 192 ? 256 : 32;
    numf_t *numerator = numf_small((long)index - base, precision);
    numf_t *denominator = numf_small((long)index + base, precision);
    numf_t *ratio = numerator && denominator ? numf_binary(numerator, denominator, NUMF_DIVIDE, precision) : NULL;
    values[0] = ratio ? numf_log_series(ratio, precision) : NULL;
    numf_free(numerator);
    numf_free(denominator);
    numf_free(ratio);
    return values[0] != NULL;
}

/* Reuse the same immutable generation and concurrent growth policy as the named constants. */
const numf_t *numf_log_anchor_borrow(unsigned index, size_t precision)
{
    bool coarse = index >= 24 && index <= 48, fine = index >= 192 && index <= 384;
    bool finest = index >= 768 && index <= 1536;
    if (!coarse && !fine && !finest) {
        errno = EINVAL;
        return NULL;
    }
    /* Coincident points share their original generation. The other three points in a quartet
     * and seven points in an octet occupy consecutive slots, with no duplicate constants. */
    if (finest && !(index & 3)) { index /= 4; finest = false; fine = true; }
    if (fine && !(index & 7)) { index /= 8; coarse = true; }
    unsigned offset = index - (coarse ? 24 : finest ? 768 : 192);
    unsigned slot = coarse ? offset : finest ? 193 + offset - offset / 4 - 1 : 25 + offset - offset / 8 - 1;
    const constant_generation_t *generation = cached_generation(log_cache + slot, index, precision, log_anchor);
    return generation ? generation->values[0] : NULL;
}

/* Four or eight leading source bits select exact dyadics at each supported binary scale. Seed
 * construction has a one-word significand, so it cannot recursively enter the dense-window cache. */
static bool pair_anchor(unsigned index, size_t precision, numf_t **values)
{
    bool octet = index >= 2 * 19 * 8;
    unsigned offset = octet ? index - 2 * 19 * 8 : index;
    unsigned width = octet ? 128 : 8;
    uint64_t numerator = width + offset % width;
    int64_t exponent = (int64_t)(offset / width % 19) - (octet ? 26 : 22);
    bool hyperbolic = offset / (19 * width) != 0;
    numf_t *input = numf_from_words(&numerator, 1, exponent, false, precision);
    bool ok = input && numf_series_pair(input, precision, hyperbolic, values, values + 1);
    numf_free(input);
    return ok;
}

/* Borrow both components from one immutable generation, retaining all earlier precision budgets. */
int numf_pair_anchor_borrow(unsigned numerator, int64_t exponent, bool hyperbolic, size_t precision,
                             const numf_t **sine, const numf_t **cosine)
{
    if (!sine || !cosine || sine == cosine || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    bool octet = numerator >= 128 && numerator <= 255 && exponent >= -26 && exponent <= -8;
    if (!octet && (numerator < 8 || numerator > 15 || exponent < -22 || exponent > -4))
        return 0;
    unsigned width = octet ? 128 : 8;
    unsigned index = (octet ? 2 * 19 * 8 : 0) +
        ((unsigned)hyperbolic * 19 + (unsigned)(exponent + (octet ? 26 : 22))) * width + numerator - width;
    const constant_generation_t *generation = cached_generation(pair_cache + index, index, precision, pair_anchor);
    if (!generation)
        return -1;
    *sine = generation->values[0];
    *cosine = generation->values[1];
    return 1;
}

/* Four exact exponent bits select at most four certified basis intervals. Each rounded
 * factor and product loses less than one working ulp; sixteen ulps enclose the full product. */
static int exponential_basis(unsigned index, size_t precision, numf_t **result)
{
    if (precision > 16296)
        return 0;
    size_t working = precision + 24;
    unsigned numerator = 8 + index % 8, row = index / 8;
    numf_t *product = NULL;
    int status = 1;
    for (unsigned bit = 0; bit < 4 && status > 0; ++bit) {
        if (!(numerator & (1u << bit)))
            continue;
        numf_t *factor = NULL;
        status = constant_seed_round(exponential_basis_words[row + bit], 257, working, &factor);
        if (status > 0) {
            if (product) {
                bool ok = numf_replace(&product, numf_binary(product, factor, NUMF_MULTIPLY, working));
                numf_free(factor);
                if (!ok)
                    status = -1;
            } else
                product = factor;
        }
    }
    if (status > 0)
        status = numf_round_relative(product, 4, precision, result);
    numf_free(product);
    return status;
}

static bool exponential_anchor(unsigned index, size_t precision, numf_t **values)
{
    int seeded = exponential_basis(index, precision, values);
    if (seeded)
        return seeded > 0;
    uint64_t numerator = 8 + index % 8;
    int64_t exponent = (int64_t)(index / 8) - 22;
    numf_t *input = numf_from_words(&numerator, 1, exponent, false, precision);
    /* Constant construction must not consult its own cache. Wider one-word seeds share
     * binary splitting directly; the independently guarded fixed-point series handles declines. */
    int status = input ? numf_series_binary_exponential_uncached(input, precision, values) : -1;
    if (!status)
        values[0] = numf_series_work(NUMF_SERIES_EXP, input, precision);
    numf_free(input);
    return values[0] != NULL;
}

/* Keep scalar seeds in the same immutable precision-growing publication policy. */
int numf_exponential_anchor_borrow(unsigned numerator, int64_t exponent, size_t precision, const numf_t **value)
{
    if (!value || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (numerator < 8 || numerator > 15 || exponent < -22 || exponent > -4)
        return 0;
    unsigned index = (unsigned)(exponent + 22) * 8 + numerator - 8;
    const constant_generation_t *generation = cached_generation(exponential_cache + index, index,
                                                                precision, exponential_anchor);
    if (!generation)
        return -1;
    *value = generation->values[0];
    return 1;
}
