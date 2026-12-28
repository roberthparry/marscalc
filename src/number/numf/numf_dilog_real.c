/**
 * @file numf_dilog_real.c
 * @brief Native reflection and inversion for the real projection of the principal dilogarithm.
 *
 * The existing logarithmic germ supplies [-1,1/2]. Reflection retains the original one-minus-source
 * offset before capture; inversion reduces outer arguments through a bounded reciprocal. Native
 * logarithms and pi-squared generations complete the identities. Source, reduction and arithmetic
 * errors join an absolute enclosure before nearest-even endpoint agreement. For real sources above
 * one this file supplies only the real part; the complex facade owns the imaginary cut contribution.
 * No external numerical implementation supplies values, coefficients or acceptance decisions.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stddef.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct {
    const numr_t *source;
    size_t precision;
    bool *cut;
} request_t;

typedef struct _endpoint_generation_t {
    numf_t *value;
    size_t precision;
    struct _endpoint_generation_t *previous;
} endpoint_generation_t;

static endpoint_generation_t *endpoint_cache;
static pthread_mutex_t endpoint_lock = PTHREAD_MUTEX_INITIALIZER;

/* Endpoint snapshots remain valid throughout normal use; final teardown owns their complete chain. */
static void __attribute__((destructor(101))) shutdown_endpoint(void)
{
    while (endpoint_cache) {
        endpoint_generation_t *generation = endpoint_cache;
        endpoint_cache = generation->previous;
        numf_free(generation->value);
        free(generation);
    }
}

static unsigned length(size_t value)
{
    return 64u - (unsigned)__builtin_clzll(value);
}

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static numf_t *constant_term(long denominator, size_t precision)
{
    const numf_t *square = numf_constant_borrow(NUMF_CONST_PI_SQUARED, precision);
    return square ? numf_with_long(square, denominator, NUMF_DIVIDE, precision) : NULL;
}

static bool unit_source(const numr_t *source)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (ordinary) {
        numf_view_t view;
        return numf_borrow(ordinary, &view) && !view.negative && view.count == 1 &&
               view.words[0] == 1 && !view.scale;
    }
    if (numr_kind(source) != NUMR_INTEGER)
        return false;
    number_t exact = numr_exact_copy(source);
    bool unit = num_is_valid(exact) && num_is_one(exact);
    num_destroy(&exact);
    return unit;
}

/* The exact endpoint shares one growing immutable work generation. Lower precision requests
 * round with the same explicit error enclosure, rather than double-rounding an old answer.
 * Cache hits are lock-free; publication retains old borrowed generations for process lifetime. */
static numf_t *unit_value(size_t precision)
{
    size_t required = precision > 63920 ? 64001 : precision + 80;
    for (;;) {
        endpoint_generation_t *current = __atomic_load_n(&endpoint_cache, __ATOMIC_ACQUIRE);
        if (current && current->precision >= required) {
            numf_t *rounded = NULL;
            int status = numf_round_relative(current->value, 8, precision, &rounded);
            if (status < 0)
                return NULL;
            if (status > 0) {
                if (!numf_escape(&rounded)) {
                    numf_free(rounded);
                    return NULL;
                }
                return rounded;
            }
            required = current->precision <= 32000 ? 2 * current->precision : 64001;
        }
        if (required > 64000) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = current && current->precision <= 32000 && 2 * current->precision > required ?
            2 * current->precision : required;
        numf_t *value = constant_term(6, working + 32);
        if (value)
            numf_replace(&value, numf_with_precision(value, working));
        if (!value || !numf_escape(&value)) {
            numf_free(value);
            return NULL;
        }
        endpoint_generation_t *generation = malloc(sizeof(*generation));
        if (!generation) {
            numf_free(value);
            return NULL;
        }
        pthread_mutex_lock(&endpoint_lock);
        current = __atomic_load_n(&endpoint_cache, __ATOMIC_RELAXED);
        if (!current || current->precision < working) {
            *generation = (endpoint_generation_t){value, working, current};
            __atomic_store_n(&endpoint_cache, generation, __ATOMIC_RELEASE);
            generation = NULL;
            value = NULL;
        }
        pthread_mutex_unlock(&endpoint_lock);
        free(generation);
        numf_free(value);
    }
}

/* Reduced sources retain their own exact/floating policy. Capture and inner output precision
 * are separate: the latter's absolute rounding error is carried by the outer enclosure. */
static numf_t *reciprocal_germ(const numf_t *source, size_t capture, size_t precision)
{
    numf_t *one = numf_small(1, capture);
    numf_t *inverse = one ? numf_binary(one, source, NUMF_DIVIDE, capture) : NULL;
    numf_free(one);
    numr_t reduced = inverse ? numr_take_float(&inverse) : (numr_t){0};
    numf_t *result = numr_kind(&reduced) != NUMR_INVALID ? numf_dilog_germ(&reduced, precision) : NULL;
    numr_destroy(&reduced);
    numf_free(inverse);
    return result;
}

/* Outer real branches have reduced |r|<=1 and a bounded Li2 derivative. The original capture
 * and reciprocal contribute relative errors below2^(-q-32). Stable logarithms at q+64 have
 * at most2^(18+bit_length(q+64)) work ulps; allowing every logarithmic magnitude twice and
 * a2^(48+2*bit_length(q)) margin contains products, constants, subtraction and inner rounding.
 * On this reduced interval |Li2(r)|<1, so an inner q-48-bit result adds below2^(48-q),
 * less than 1/q^2 of that margin; full capture precision is retained before inner rounding. */
static int certify(const numf_t *value, numf_t *const logarithms[2], size_t working,
                   size_t precision, numf_t **result)
{
    __int128 logarithmic_top = 1;
    for (unsigned index = 0; index < 2; ++index)
        if (logarithms[index])
            logarithmic_top = maximum(logarithmic_top, numf_top(logarithms[index]));
    __int128 radius = 48 + 2 * length(working) + 2 * logarithmic_top - (__int128)working;
    /* Intermediate values can retain capture bits; convert the absolute radius using their actual precision. */
    __int128 allowance = radius - numf_top(value) + numf_precision(value);
    return allowance > UINT_MAX ? 0 :
        numf_round_relative(value, allowance < 0 ? 0 : (unsigned)allowance, precision, result);
}

/* Enclosed126-grid logarithms and a short reduced germ avoid wider reflection work.
 * The reduced operand is captured at192 bits before either log. Its magnitude lies between
 * 2^-16 and1/2 (or below1/128 for results above64 bits), so named capture changes the inner
 * value by less than2^-188 and its logarithm by less than2^-170. The explicit final radius
 * contains both logarithmic enclosures, the reduced-germ rounding, constant capture and126-grid
 * truncation. Borrowing the immutable endpoint and keeping enclosed logarithms as word records
 * avoids publishing temporary floating owners solely to multiply and subtract them. */
static int short_reflection(const request_t *request, numf_t **result)
{
    if (request->precision > 106)
        return 0;
    numf_t *owned[2] = {0}, *inner = NULL, *value = NULL, *rounded = NULL;
    numf_log_grid_t logs[2];
    numr_t offset = {0}, absolute = {0};
    int status = -1;
    const numf_t *source = numr_float_operand(request->source, 192, owned);
    numf_view_t view;
    if (!source || !numf_borrow(source, &view))
        goto finish;
    if (view.negative || numf_top(source) > 1) {
        status = 0;
        goto finish;
    }
    numr_t one = num_real_borrow(NUM_ONE);
    const numf_t *ordinary = numr_ordinary_float_borrow(request->source);
    if (ordinary) {
        numf_t *difference = numf_with_long(ordinary, -1, NUMF_ADD, 192);
        difference = numf_scaled_take(difference, 0, true);
        if (difference)
            offset = numr_take_float(&difference);
    } else
        offset = numr_binary(&one, request->source, NUMR_SUBTRACT, 192);
    const numf_t *delta = numr_kind(&offset) != NUMR_INVALID ? numr_float_operand(&offset, 192, owned + 1) : NULL;
    if (!delta)
        goto finish;
    __int128 top = numf_top(delta);
    if (top < -15 || top > (request->precision <= 64 ? -1 : -7)) {
        status = 0;
        goto finish;
    }
    bool cut = numr_sign(&offset) < 0;
    if (cut) {
        absolute = numr_neg(&offset);
        if (numr_kind(&absolute) == NUMR_INVALID)
            goto finish;
    }
    status = numf_log_short_grid(request->source, logs);
    if (status <= 0)
        goto finish;
    status = numf_log_short_grid(cut ? &absolute : &offset, logs + 1);
    if (status <= 0)
        goto finish;
    status = -1;
    __int128 inner_radius;
    status = numf_dilog_short_work(delta, &inner, &inner_radius);
    if (status <= 0)
        goto finish;
    status = -1;
    endpoint_generation_t *endpoint = __atomic_load_n(&endpoint_cache, __ATOMIC_ACQUIRE);
    if (!endpoint || endpoint->precision < 192) {
        numf_t *initial = unit_value(160);
        if (!initial)
            goto finish;
        numf_free(initial);
        endpoint = __atomic_load_n(&endpoint_cache, __ATOMIC_ACQUIRE);
    }
    unsigned __int128 constant, reduced;
    numf_view_t inner_view, endpoint_view;
    if (!numf_borrow(inner, &inner_view) || !numf_grid_magnitude_126(&inner_view, &reduced) ||
        !numf_borrow(endpoint->value, &endpoint_view) || !numf_grid_magnitude_126(&endpoint_view, &constant))
        goto finish;
    uint64_t product[6] = {0}, shifted[6] = {0};
    size_t count = num_integer_product_span(product, logs[0].words, logs[0].count, logs[1].words, logs[1].count);
    if (count == SIZE_MAX)
        goto finish;
    number_integer_view_t product_view = {.words = product, .count = count};
    count = num_integer_shift_right_words(shifted, &product_view, 126, NULL, NULL);
    if (count == SIZE_MAX)
        goto finish;
    if (count > 2) {
        status = 0;
        goto finish;
    }
    unsigned __int128 multiplied = (unsigned __int128)shifted[1] << 64 | shifted[0];
    unsigned __int128 magnitude = inner_view.negative ? constant + reduced : constant - reduced;
    magnitude = logs[0].negative == logs[1].negative ? magnitude - multiplied : magnitude + multiplied;
    uint64_t words[2] = {magnitude, magnitude >> 64};
    value = numf_from_words(words, words[1] ? 2 : !!words[0], -126, false, 128);
    if (!value)
        goto finish;
    __int128 logarithmic_top[2];
    for (unsigned index = 0; index < 2; ++index)
        logarithmic_top[index] = logs[index].count ? logs[index].scale + 64 * (__int128)logs[index].count -
            __builtin_clzll(logs[index].words[logs[index].count - 1]) : -126;
    __int128 radius = maximum(-122, inner_radius);
    radius = maximum(radius, logs[0].radius + logarithmic_top[1]);
    radius = maximum(radius, logs[1].radius + logarithmic_top[0]) + 4;
    __int128 allowance = radius - numf_top(value) + numf_precision(value);
    status = allowance > UINT_MAX ? 0 :
        numf_round_relative(value, allowance < 0 ? 0 : (unsigned)allowance, request->precision, &rounded);
    if (status > 0) {
        if (!numf_escape(&rounded)) {
            status = -1;
            goto finish;
        }
        *result = rounded;
        rounded = NULL;
        if (request->cut)
            *request->cut = cut;
    }
finish:
    numf_clear(owned, 2);
    numf_free(inner);
    numf_free(value);
    numf_free(rounded);
    numr_destroy(&offset);
    numr_destroy(&absolute);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    numf_t *short_result = NULL;
    int short_status = short_reflection(request, &short_result);
    if (short_status)
        return short_result;
    for (size_t extra = 80; extra <= 10240; extra *= 2) {
        if (request->precision > 64000 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = request->precision + extra, capture = working + 64;
        numf_t *owned = NULL, *values[5] = {0}, *logs[2] = {0}, *rounded = NULL;
        numr_t offset = {0};
        const numf_t *source = numr_float_operand(request->source, capture, &owned);
        numf_view_t view;
        int status = -1;
        bool cut = false;
        if (!source || !numf_borrow(source, &view))
            goto finish;
        values[0] = numf_small(2, capture);
        if (!values[0])
            goto finish;
        bool invert = view.negative || numf_order(source, values[0]) >= 0;
        if (invert) {
            cut = !view.negative;
            values[1] = reciprocal_germ(source, capture, working - 48);
            values[2] = numf_scaled(source, 0, view.negative, capture);
            logs[0] = values[2] ? numf_eval_work(NUMF_LOG, values[2], capture) : NULL;
            values[3] = logs[0] ? numf_binary(logs[0], logs[0], NUMF_MULTIPLY, capture) : NULL;
            values[3] = numf_scaled_take(values[3], -1, false);
            values[4] = values[1] && values[3] ? constant_term(view.negative ? -6 : 3, capture) : NULL;
            if (!values[4] || !numf_replace(values + 4, numf_binary(values[4], values[3], NUMF_SUBTRACT, capture)) ||
                !numf_replace(values + 4, numf_binary(values[4], values[1], NUMF_SUBTRACT, capture)))
                goto finish;
        } else {
            numr_t one = num_real_borrow(NUM_ONE);
            offset = numr_binary(&one, request->source, NUMR_SUBTRACT, capture);
            if (numr_kind(&offset) == NUMR_INVALID)
                goto finish;
            cut = numr_sign(&offset) < 0;
            if (request->cut && numr_is_named(request->source) && numr_is_zero(&offset)) {
                status = 0;
                goto finish;
            }
            if (numr_is_zero(&offset))
                values[4] = constant_term(6, capture);
            else {
                numf_t *delta_owned = NULL;
                const numf_t *delta = numr_float_operand(&offset, capture, &delta_owned);
                if (request->cut && delta && numr_is_named(request->source) &&
                    numf_top(delta) <= numf_top(source) - (__int128)capture + 8) {
                    numf_free(delta_owned);
                    status = 0;
                    goto finish;
                }
                values[1] = delta ? numf_dilog_germ(&offset, working - 48) : NULL;
                numf_view_t delta_view;
                bool captured = delta && numf_borrow(delta, &delta_view);
                values[2] = captured ? numf_scaled(delta, 0, true, capture) : NULL;
                logs[0] = values[2] ? numf_eval_work(NUMF_LOG1P, values[2], capture) : NULL;
                numf_free(values[2]);
                values[2] = captured ? numf_scaled(delta, 0, delta_view.negative, capture) : NULL;
                logs[1] = values[2] ? numf_eval_work(NUMF_LOG, values[2], capture) : NULL;
                numf_free(delta_owned);
                values[3] = logs[0] && logs[1] ? numf_binary(logs[0], logs[1], NUMF_MULTIPLY, capture) : NULL;
                values[4] = values[1] && values[3] ? constant_term(6, capture) : NULL;
                if (!values[4] || !numf_replace(values + 4, numf_binary(values[4], values[1], NUMF_SUBTRACT, capture)) ||
                    !numf_replace(values + 4, numf_binary(values[4], values[3], NUMF_SUBTRACT, capture)))
                    goto finish;
            }
        }
        if (values[4])
            status = certify(values[4], logs, working, request->precision, &rounded);
finish:
        numf_free(owned);
        numf_clear(values, 5);
        numf_clear(logs, 2);
        numr_destroy(&offset);
        if (status < 0)
            return NULL;
        if (status > 0) {
            if (!numf_escape(&rounded)) {
                numf_free(rounded);
                return NULL;
            }
            if (request->cut)
                *request->cut = cut;
            return rounded;
        }
    }
    errno = ERANGE;
    return NULL;
}

/* Real projection is a Numf facility; the containing numerical facade owns complex branch sides. */
static numf_t *real_apply(const numr_t *source, size_t precision, bool *cut)
{
    if (num_precision_valid(precision) && unit_source(source)) {
        numf_t *result = unit_value(precision);
        if (result && cut)
            *cut = false;
        return result;
    }
    numf_t *germ = numf_dilog_germ(source, precision);
    if (germ || errno != EDOM) {
        if (germ && cut)
            *cut = false;
        return germ;
    }
    request_t request = {source, precision, cut};
    return numf_workspace_run(evaluate, &request);
}

/* Retain the existing real projection without imposing a branch-classification request. */
numf_t *numf_dilog_real(const numr_t *source, size_t precision)
{
    return real_apply(source, precision, NULL);
}

/* Reuse the same projection work and classify the original source only after separating its uncertainty. */
numf_t *numf_dilog_real_with_cut(const numr_t *source, size_t precision, bool *cut)
{
    if (!cut) {
        errno = EINVAL;
        return NULL;
    }
    return real_apply(source, precision, cut);
}
