/**
 * @file numf_clausen_order.c
 * @brief Native real integer-order Clausen expansions reusing shared reciprocal sums and coefficients.
 *
 * Positive integer real orders share origin and pi-centred expansions with
 * the existing reduced-angle contract and Bernoulli coefficient generations. Positive zeta values
 * reuse the normalised reciprocal-power kernel without factorial rescaling. All accepted answers
 * require a conservative rounded error interval; no reference engine supplies numerical values.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_ZETA_INTERNAL_ACCESS
#include "number_zeta.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS
#include "number_clausen.h"

typedef struct _clausen_positive_t {
    size_t precision;
    numf_t *value;
    __int128 error;
    struct _clausen_positive_t *previous;
} clausen_positive_t;

enum { POSITIVE_CACHE_LIMIT = 16384, SERIES_ORDER_LIMIT = 4096 };
static clausen_positive_t *positive_cache[POSITIVE_CACHE_LIMIT + 1];
static pthread_mutex_t positive_lock = PTHREAD_MUTEX_INITIALIZER;

typedef struct { numf_t *values[8193]; } clausen_endpoint_cache_t;
static clausen_endpoint_cache_t *endpoint_cache[POSITIVE_CACHE_LIMIT + 1];

typedef struct _clausen_order_rows_t {
    size_t precision, count;
    numf_t **values;
    numf_t **lower;
    numf_t *pole, *harmonic;
    struct _clausen_order_rows_t *previous;
} clausen_order_rows_t;

static clausen_order_rows_t *row_cache[SERIES_ORDER_LIMIT + 1][2];
static clausen_order_rows_t *inversion_cache[SERIES_ORDER_LIMIT + 1];
static pthread_mutex_t row_lock = PTHREAD_MUTEX_INITIALIZER;

/* Distinct generations own their rows, lower polynomial terms and endpoint factors independently. */
static void clear_rows(clausen_order_rows_t *generation, size_t lower_count)
{
    while (generation) {
        clausen_order_rows_t *previous = generation->previous;
        numf_clear(generation->values, generation->count);
        if (generation->lower)
            numf_clear(generation->lower, lower_count);
        free(generation->values);
        free(generation->lower);
        numf_free(generation->pole);
        numf_free(generation->harmonic);
        free(generation);
        generation = previous;
    }
}

/* All shared coefficient views survive normal calls and ordinary finalisers before this late teardown. */
static void __attribute__((destructor(101))) shutdown_coefficients(void)
{
    for (unsigned order = 0; order <= POSITIVE_CACHE_LIMIT; ++order) {
        clausen_positive_t *generation = positive_cache[order];
        positive_cache[order] = NULL;
        while (generation) {
            clausen_positive_t *previous = generation->previous;
            numf_free(generation->value);
            free(generation);
            generation = previous;
        }
        clausen_endpoint_cache_t *endpoint = endpoint_cache[order];
        endpoint_cache[order] = NULL;
        if (endpoint) {
            numf_clear(endpoint->values, sizeof endpoint->values / sizeof *endpoint->values);
            free(endpoint);
        }
    }
    for (unsigned order = 0; order <= SERIES_ORDER_LIMIT; ++order) {
        size_t lower_count = order ? (order - 1) / 2 : 0;
        clear_rows(row_cache[order][0], lower_count);
        clear_rows(row_cache[order][1], lower_count);
        clear_rows(inversion_cache[order], 0);
        row_cache[order][0] = row_cache[order][1] = inversion_cache[order] = NULL;
    }
}

static numf_t *harmonic(unsigned order, size_t working);

typedef struct {
    const numr_t *source;
    unsigned long order;
    size_t precision;
    unsigned named_endpoint;
} clausen_order_request_t;

static unsigned length_bits(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static __int128 larger(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static bool negative(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && view.negative;
}

/* Each cache generation retains the original coefficient and a native absolute radius. */
static const clausen_positive_t *positive_zeta(unsigned order, size_t working)
{
    clausen_positive_t *generation = __atomic_load_n(positive_cache + order, __ATOMIC_ACQUIRE);
    if (generation && generation->precision >= working) return generation;
    pthread_mutex_lock(&positive_lock);
    generation = positive_cache[order];
    if (!generation || generation->precision < working) {
        size_t precision = working + 64;
        if (generation && precision < generation->precision * 2) precision = generation->precision * 2;
        if (precision > 18000) precision = 18000;
        clausen_positive_t *next = calloc(1, sizeof(*next));
        numf_t *one = next ? numf_small(1, precision) : NULL;
        if (one) next->value = numf_hurwitz_integer_work(one, order, precision, &next->error);
        numf_free(one);
        if (!next || !next->value || !numf_escape(&next->value)) {
            if (next) { numf_free(next->value); free(next); }
            generation = NULL;
        } else {
            next->precision = precision; next->previous = generation;
            generation = next;
            __atomic_store_n(positive_cache + order, generation, __ATOMIC_RELEASE);
        }
    }
    pthread_mutex_unlock(&positive_lock);
    return generation;
}

static numf_t *positive_coefficient(unsigned order, bool endpoint, size_t working)
{
    const clausen_positive_t *source = positive_zeta(order, working + 64);
    if (!source) return NULL;
    numf_t *result = numf_with_precision(source->value, working);
    if (result && endpoint) {
        numf_t *scaled = numf_scaled(result, 1 - (int64_t)order, false, working);
        bool ok = scaled && numf_replace(&result, numf_binary(result, scaled, NUMF_SUBTRACT, working));
        numf_free(scaled);
        if (!ok) { numf_free(result); result = NULL; }
    }
    return result;
}

/* Polylogarithm expansions share the existing positive coefficients and their native radii. */
const numf_t *numf_clausen_positive_borrow(unsigned order, size_t working, __int128 *error)
{
    if (order < 2 || order > SERIES_ORDER_LIMIT || !num_precision_valid(working) || working > 16000) {
        errno = EINVAL;
        return NULL;
    }
    const clausen_positive_t *value = positive_zeta(order, working);
    if (value && error) *error = value->error;
    return value ? value->value : NULL;
}

/* A(n,j)=A(2,j)*(n-1)/binomial(n+2j-1,n-2). Consecutive weights need four word operations. */
static const clausen_order_rows_t *weighted_rows(unsigned order, bool endpoint, size_t working, size_t count)
{
    clausen_order_rows_t *generation = __atomic_load_n(&row_cache[order][endpoint], __ATOMIC_ACQUIRE);
    if (generation && generation->precision >= working && generation->count >= count)
        return generation;
    pthread_mutex_lock(&row_lock);
    generation = row_cache[order][endpoint];
    if (!generation || generation->precision < working || generation->count < count) {
        size_t precision = working + 64, required = count;
        if (generation) {
            if (precision < generation->precision) precision = generation->precision;
            if (required < generation->count) required = generation->count;
            if (generation->count < count && required < 2 * generation->count)
                required = 2 * generation->count;
            if (required > 22000) required = 22000;
        }
        clausen_order_rows_t *next = calloc(1, sizeof(*next));
        const numf_t *const *base = next ? numf_clausen_coefficients(precision, required, endpoint) : NULL;
        numf_t *weight = base ? numf_small(6, precision) : NULL;
        bool ok = weight && numf_replace(&weight, numf_with_long(weight, order, NUMF_DIVIDE, precision)) &&
                  numf_replace(&weight, numf_with_long(weight, order + 1, NUMF_DIVIDE, precision));
        if (ok) {
            next->values = calloc(required, sizeof(*next->values));
            next->lower = calloc((order - 1) / 2, sizeof(*next->lower));
            ok = next->values && next->lower;
        }
        for (size_t j = 1; ok && j <= required; ++j) {
            next->values[j - 1] = numf_binary(base[j - 1], weight, NUMF_MULTIPLY, precision);
            ok = next->values[j - 1] && numf_escape(next->values + j - 1);
            if (j < required && ok)
                ok = numf_replace(&weight, numf_with_long(weight, (long)(2 * j + 2), NUMF_MULTIPLY, precision)) &&
                     numf_replace(&weight, numf_with_long(weight, (long)(2 * j + 3), NUMF_MULTIPLY, precision)) &&
                     numf_replace(&weight, numf_with_long(weight, (long)(order + 2 * j), NUMF_DIVIDE, precision)) &&
                     numf_replace(&weight, numf_with_long(weight, (long)(order + 2 * j + 1), NUMF_DIVIDE, precision));
        }
        numf_free(weight);
        numf_t *factor = ok ? numf_small((order & 1) && endpoint ? -1 : 1, precision) : NULL;
        size_t index = 0;
        for (unsigned k = (order - 1) & 1; factor && ok && k < order - 1; k += 2) {
            numf_t *source = positive_coefficient(order - k, endpoint, precision);
            next->lower[index] = source ? numf_binary(factor, source, NUMF_MULTIPLY, precision) : NULL;
            numf_free(source);
            ok = next->lower[index] && numf_escape(next->lower + index) &&
                 numf_replace(&factor, numf_with_long(factor, k + 1, NUMF_DIVIDE, precision)) &&
                 numf_replace(&factor, numf_with_long(factor, k + 2, NUMF_DIVIDE, precision));
            factor = numf_scaled_take(factor, 0, true);
            ++index;
        }
        if (ok && factor) {
            next->pole = factor; factor = NULL;
            const numf_t *log2 = endpoint ? numf_constant_borrow(NUMF_CONST_LN2, precision) : NULL;
            next->harmonic = endpoint ? (log2 ? numf_with_precision(log2, precision) : NULL) : harmonic(order, precision);
            ok = next->harmonic && numf_escape(&next->pole) && numf_escape(&next->harmonic);
        } else ok = false;
        numf_free(factor);
        if (!ok) {
            if (next) {
                if (next->values) { numf_clear(next->values, required); free(next->values); }
                if (next->lower) { numf_clear(next->lower, (order - 1) / 2); free(next->lower); }
                numf_free(next->pole); numf_free(next->harmonic);
                free(next);
            }
            generation = NULL;
        } else {
            next->precision = precision; next->count = required; next->previous = generation;
            generation = next;
            __atomic_store_n(&row_cache[order][endpoint], generation, __ATOMIC_RELEASE);
        }
    }
    pthread_mutex_unlock(&row_lock);
    return generation;
}

static numf_t *harmonic(unsigned order, size_t working)
{
    numf_t *sum = numf_small(0, working), *one = numf_small(1, working);
    for (unsigned k = 1; sum && one && k < order; ++k) {
        numf_t *term = numf_with_long(one, k, NUMF_DIVIDE, working);
        bool ok = term && numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, working));
        numf_free(term);
        if (!ok) { numf_free(sum); sum = NULL; break; }
    }
    numf_free(one);
    return sum;
}

/* Cartesian consumers receive declarations and read-only views rather than the private cache layout. */
bool numf_clausen_expansion_borrow(unsigned order, bool endpoint, size_t working, size_t count,
                                   clausen_expansion_view_t *view)
{
    if (order < 3 || order > SERIES_ORDER_LIMIT || !num_precision_valid(working) || working > 16000 ||
        !count || count > 22000 || !view) { errno = EINVAL; return false; }
    const clausen_order_rows_t *bank = weighted_rows(order, endpoint, working, count);
    if (!bank) return false;
    *view = (clausen_expansion_view_t){(order - 1) / 2, (const numf_t *const *)bank->lower,
                                      (const numf_t *const *)bank->values, bank->pole, bank->harmonic};
    return true;
}

/* Factorial-scaled eta coefficients keep the inversion polynomial centred on its exact symmetry. */
const numf_t *const *numf_clausen_inversion_borrow(unsigned order, size_t working)
{
    if (order < 3 || order > SERIES_ORDER_LIMIT || !num_precision_valid(working) || working > 16000) {
        errno = EINVAL; return NULL;
    }
    clausen_order_rows_t *generation = __atomic_load_n(inversion_cache + order, __ATOMIC_ACQUIRE);
    if (generation && generation->precision >= working) return (const numf_t *const *)generation->values;
    pthread_mutex_lock(&row_lock);
    generation = inversion_cache[order];
    if (!generation || generation->precision < working) {
        size_t precision = working + 64, count = order / 2 + 1;
        if (generation && precision < generation->precision * 2) precision = generation->precision * 2;
        if (precision > 32000) precision = 32000;
        clausen_order_rows_t *next = calloc(1, sizeof(*next));
        if (next) next->values = calloc(count, sizeof(*next->values));
        numf_t *factor = next && next->values ? numf_small(1, precision) : NULL;
        bool ok = factor != NULL;
        for (unsigned k = order & 1, index = 0; ok && k <= order; k += 2, ++index) {
            numf_t *coefficient = k == order ? numf_small(1, precision) : positive_coefficient(order - k, true, precision);
            next->values[index] = coefficient ? numf_binary(factor, coefficient, NUMF_MULTIPLY, precision) : NULL;
            numf_free(coefficient);
            if (k == order) next->values[index] = numf_scaled_take(next->values[index], -1, false);
            ok = next->values[index] && numf_escape(next->values + index);
            if (ok && k < order)
                ok = numf_replace(&factor, numf_with_long(factor, k + 1, NUMF_DIVIDE, precision)) &&
                     numf_replace(&factor, numf_with_long(factor, k + 2, NUMF_DIVIDE, precision));
        }
        numf_free(factor);
        if (!ok) {
            if (next) { if (next->values) { numf_clear(next->values, count); free(next->values); } free(next); }
            generation = NULL;
        } else {
            next->count = count; next->precision = precision; next->previous = generation;
            generation = next;
            __atomic_store_n(inversion_cache + order, generation, __ATOMIC_RELEASE);
        }
    }
    pthread_mutex_unlock(&row_lock);
    return generation ? (const numf_t *const *)generation->values : NULL;
}

/* Every tail term has the same sign; on either selected half interval its next-term ratio is below1/4. */
static numf_t *series_value(const numf_t *x, unsigned order, bool endpoint, size_t working,
                            __int128 *peak, __int128 *tail)
{
    numf_t *v[8] = {0}, *result = NULL;
    v[0] = numf_binary(x, x, NUMF_MULTIPLY, working);
    if (!v[0]) goto done;
    __int128 argument_top = numf_top(x);
    __int128 decay_bound = (endpoint ? 2 : 3);
    __int128 local_decay = (endpoint ? 2 : 5) - 2 * argument_top;
    if (local_decay > decay_bound) decay_bound = local_decay;
    size_t decay = 4 * (size_t)decay_bound;
    if (argument_top >= 0) {
        /* 38<(2*pi)^2 and9<pi^2 leave a gap far wider than64-bit work error.
         * Four powers certify quarter-bit contraction without logarithms or host rounding. */
        v[6] = numf_with_long(v[0], endpoint ? 9 : 38, NUMF_DIVIDE, 64);
        for (unsigned i = 0; v[6] && i < 2; ++i)
            if (!numf_replace(v + 6, numf_binary(v[6], v[6], NUMF_MULTIPLY, 64))) goto done;
        if (!v[6]) goto done;
        __int128 top = numf_top(v[6]);
        if (top < 0 && -top > (__int128)decay) decay = (size_t)-top;
    }
    size_t count = (4 * (working + 32) + decay - 1) / decay;
    if (!count) count = 1;
    const clausen_order_rows_t *bank = weighted_rows(order, endpoint, working, count);
    if (!bank) goto done;
    const numf_t *const *rows = (const numf_t *const *)bank->values;
    v[5] = numf_with_precision(rows[count - 1], 64);
    for (size_t j = count - 1; v[5] && j; --j)
    {
        size_t discarded = decay * (j - 1) / 4;
        size_t local = discarded >= working + 32 ? 64 : working + 32 - discarded;
        if (local < 64) local = 64;
        if (local > working) local = working;
        if (!numf_replace(v + 5, numf_binary(v[5], v[0], NUMF_MULTIPLY, local)) ||
            !numf_replace(v + 5, numf_binary(v[5], rows[j - 1], NUMF_ADD, local))) goto done;
    }
    if (!v[5]) goto done;
    if (!numf_replace(v + 5, numf_binary(v[5], v[0], NUMF_MULTIPLY, working))) goto done;
    if (endpoint) v[5] = numf_scaled_take(v[5], 0, true);
    if (endpoint) v[3] = numf_with_precision(bank->harmonic, working);
    else {
        v[4] = numf_eval_work(NUMF_LOG, x, working);
        v[3] = v[4] ? numf_binary(bank->harmonic, v[4], NUMF_SUBTRACT, working) : NULL;
    }
    if (!v[3] || !numf_replace(v + 5, numf_binary(v[5], v[3], NUMF_ADD, working))) goto done;
    v[2] = numf_binary(v[5], bank->pole, NUMF_MULTIPLY, working);
    if (!v[2]) goto done;
    *peak = larger(*peak, numf_top(v[2]));
    size_t lower = (order - 1) / 2;
    for (size_t j = lower; j; --j) {
        if (!numf_replace(v + 2, numf_binary(v[2], v[0], NUMF_MULTIPLY, working)) ||
            !numf_replace(v + 2, numf_binary(v[2], bank->lower[j - 1], NUMF_ADD, working))) goto done;
        *peak = larger(*peak, numf_top(v[2]));
    }
    if (!(order & 1) && !numf_replace(v + 2, numf_binary(v[2], x, NUMF_MULTIPLY, working))) goto done;
    if (!(order & 1) && argument_top < 0) *peak += argument_top;
    *peak = larger(*peak, numf_top(v[2]));
    /* Normalising each row by its period leaves magnitude below one, also after its
     * order weight. The omitted geometric tail is therefore below twice its first power.
     * Four safety bits cover the stored pole coefficient and rounded source boundary. */
    *tail = 4 + numf_top(bank->pole) + (__int128)(order - 1) * argument_top -
            (__int128)(decay * (count + 1) / 4);
    result = v[2]; v[2] = NULL;
 done:
    numf_clear(v, 8);
    return result;
}

static void *evaluate(void *context)
{
    const clausen_order_request_t *request = context;
    size_t working = request->precision + (request->precision <= 512 ? 112 : 128);
    while (working <= 16000) {
        bool reduced = false;
        numf_t *angle = NULL, *x = NULL, *value = NULL, *rounded = NULL;
        int status = -1;
        __int128 peak = INT64_MIN, tail = INT64_MIN, radius = 80 + 2 * length_bits(working) - (__int128)working;
        bool endpoint = false;
        if (request->named_endpoint == 1) {
            const clausen_positive_t *coefficient = positive_zeta((unsigned)request->order, working);
            if (!coefficient) goto done;
            __int128 allowance = coefficient->error - numf_top(coefficient->value) + numf_precision(coefficient->value);
            status = allowance > UINT_MAX ? 0 :
                     numf_round_relative(coefficient->value, allowance < 0 ? 0 : (unsigned)allowance,
                                          request->precision, &rounded);
            goto done;
        }
        if (request->named_endpoint) {
            value = positive_coefficient((unsigned)request->order, request->named_endpoint != 1, working);
            if (request->named_endpoint == 3) {
                if (value) value = numf_scaled_take(value, -(int64_t)request->order, true);
            }
            if (!value) goto done;
            if (request->named_endpoint == 2) value = numf_scaled_take(value, 0, true);
            radius += numf_top(value);
            goto rounding;
        }
        angle = numf_clausen_reduce(request->source, working, &reduced);
        if (!angle) return NULL;
        bool sign = negative(angle);
        x = numf_scaled(angle, 0, sign, working);
        if (!x) goto done;
        if (numf_top(x) == INT64_MIN) { status = 0; goto done; }
        if (request->order > 64) {
            __int128 fourier_error;
            int attempted = numf_clausen_fourier_work(request->order, x, working, &value, &fourier_error);
            if (attempted < 0) goto done;
            if (attempted > 0) {
                radius = larger(fourier_error, (reduced ? 0 : numf_top(x)) + 8 - (__int128)working);
                if (sign && !(request->order & 1)) value = numf_scaled_take(value, 0, true);
                goto rounding;
            }
            if (request->order > SERIES_ORDER_LIMIT) { status = 0; goto done; }
        }
        numf_t *difference = numf_with_long(x, 2, NUMF_SUBTRACT, working);
        if (!difference) goto done;
        endpoint = !negative(difference); numf_free(difference);
        if (endpoint) {
            const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
            if (!pi || !numf_replace(&x, numf_binary(pi, x, NUMF_SUBTRACT, working))) goto done;
            if (numf_top(x) == INT64_MIN) { status = 0; goto done; }
        }
        value = series_value(x, (unsigned)request->order, endpoint, working, &peak, &tail);
        if (!value) goto done;
        radius += peak;
        if (reduced || endpoint) radius = larger(radius, 80 + 2 * length_bits(working) - (__int128)working);
        radius = larger(radius, tail);
        if (sign && !(request->order & 1)) value = numf_scaled_take(value, 0, true);
 rounding:
        {
            __int128 allowance = radius - numf_top(value) + numf_precision(value);
            status = allowance > UINT_MAX ? 0 : numf_round_relative(value, allowance < 0 ? 0 : (unsigned)allowance,
                                                                    request->precision, &rounded);
        }
 done:
        numf_free(angle); numf_free(x); numf_free(value);
        if (status > 0) {
            if (numf_escape(&rounded)) return rounded;
            numf_free(rounded); return NULL;
        }
        if (status < 0) return NULL;
        working += working < 512 ? 64 : working / 2;
    }
    errno = ERANGE;
    return NULL;
}

static void *evaluate_first(void *context)
{
    const clausen_order_request_t *request = context;
    size_t working = request->precision + 128;
    while (working <= 16000) {
        bool reduced = false;
        numf_t *angle = numf_clausen_reduce(request->source, working, &reduced), *half = NULL;
        numf_t *sine = NULL, *value = NULL, *rounded = NULL;
        int status = -1;
        if (!angle) return NULL;
        half = numf_scaled(angle, -1, negative(angle), working);
        if (!half) goto done;
        if (numf_top(half) == INT64_MIN) { status = 0; goto done; }
        sine = numf_eval_work(NUMF_SIN, half, working);
        if (!sine) goto done;
        unsigned sine_error = numf_pair_error_bits(numf_top(half), numf_top(sine), false, working);
        /* The unscaled tiny-angle recurrence retains relative rounding; its terms contract
         * by at least2^-32 below the bounded paired-polynomial interval. */
        if (!sine_error && numf_top(half) < -16) sine_error = 32 + 2 * length_bits(working);
        if (!sine_error) { status = 0; goto done; }
        sine = numf_scaled_take(sine, 1, false);
        value = numf_eval_work(NUMF_LOG, sine, working);
        value = numf_scaled_take(value, 0, true);
        if (!value) goto done;
        __int128 radius = 64 + 2 * length_bits(working) +
                          2 * larger(1, numf_top(value)) - (__int128)working;
        radius = larger(radius, (__int128)sine_error + 4 - (__int128)working);
        if (reduced) radius = larger(radius, 8 - numf_top(half) - (__int128)working);
        __int128 allowance = radius - numf_top(value) + numf_precision(value);
        status = allowance > UINT_MAX ? 0 : numf_round_relative(value, allowance < 0 ? 0 : (unsigned)allowance,
                                                                request->precision, &rounded);
 done:
        numf_free(angle); numf_free(half); numf_free(sine); numf_free(value);
        if (status > 0) {
            if (numf_escape(&rounded)) return rounded;
            numf_free(rounded); return NULL;
        }
        if (status < 0) return NULL;
        working += working < 512 ? 64 : working / 2;
    }
    errno = ERANGE; return NULL;
}

/* Retain exact named endpoint identities before selecting finite work or large-order Fourier sums. */
numf_t *numf_clausen_order(unsigned long order, const numr_t *source, size_t precision)
{
    if (order == 2) return numf_clausen2(source, precision);
    if (!source || !order || !num_precision_valid(precision) || precision > 8192) {
        errno = EINVAL; return NULL;
    }
    unsigned endpoint = numr_is_zero(source) ? 1 : 0;
    if (!endpoint && numr_is_named(source)) {
        numf_t *owned = NULL;
        const numf_t *value = numr_float_operand(source, 64, &owned);
        numf_constant_t identity;
        if (value && numf_constant_identity(value, &identity))
            endpoint = identity == NUMF_CONST_PI ? 2 : identity == NUMF_CONST_2PI ? 1 :
                       (identity == NUMF_CONST_PI_2 || identity == NUMF_CONST_NEG_PI_2) && (order & 1) ? 3 :
                       identity == NUMF_CONST_PI_3 && order == 1 ? 4 : 0;
        numf_free(owned);
    }
    if (order == 1) {
        if (endpoint == 1) return numf_special(NUMF_CLASS_INFINITY, false, precision);
        if (endpoint == 4) return numf_small(0, precision);
        clausen_order_request_t request = {source, order, precision, 0};
        return numf_workspace_run(evaluate_first, &request);
    }
    if (endpoint && !(order & 1))
        return numf_scaled_take(numf_small(0, precision), 0, numr_signbit(source));
    if (endpoint && order > precision + 8) {
        if (endpoint == 3 && order > INT64_MAX) { errno = EOVERFLOW; return NULL; }
        return numf_scaled_take(numf_small(1, precision), endpoint == 3 ? -(int64_t)order : 0, endpoint != 1);
    }
    clausen_order_request_t request = {source, order, precision, endpoint};
    if (endpoint == 1) {
        clausen_endpoint_cache_t *bank = __atomic_load_n(endpoint_cache + order, __ATOMIC_ACQUIRE);
        numf_t *cached = bank ? __atomic_load_n(bank->values + precision, __ATOMIC_ACQUIRE) : NULL;
        if (cached) return numf_with_precision(cached, precision);
        numf_t *computed = numf_workspace_run(evaluate, &request);
        if (!computed) return NULL;
        pthread_mutex_lock(&positive_lock);
        bank = endpoint_cache[order];
        if (!bank) {
            bank = calloc(1, sizeof(*bank));
            if (bank) __atomic_store_n(endpoint_cache + order, bank, __ATOMIC_RELEASE);
        }
        cached = bank ? __atomic_load_n(bank->values + precision, __ATOMIC_ACQUIRE) : NULL;
        if (bank && !cached) {
            cached = computed; computed = NULL;
            __atomic_store_n(bank->values + precision, cached, __ATOMIC_RELEASE);
        }
        pthread_mutex_unlock(&positive_lock);
        numf_free(computed);
        return cached ? numf_with_precision(cached, precision) : NULL;
    }
    return numf_workspace_run(evaluate, &request);
}
