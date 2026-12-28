/**
 * @file numf_clausen.c
 * @brief Native real order-two Clausen work with original-source reduction and endpoint enclosures.
 *
 * The origin expansion integrates the Bernoulli logarithmic sine series. A separate expansion in
 * pi minus the reduced angle avoids cancellation near the real endpoint. Both use the existing
 * immutable Bernoulli source, never reference digits. Range reduction spends extra bits on large
 * original angles; tiny unreduced sources retain relative capture errors. Every accepted result
 * requires agreement of rounded enclosure endpoints. This finite family is private to Number;
 * public dispatch and non-real continuation belong to the containing numerical and complex layers.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct {
    const numr_t *source;
    size_t precision;
} clausen_request_t;

enum { GRID_COUNT = 72 };
static unsigned __int128 grid_coefficients[2][GRID_COUNT];
static uint64_t wide_coefficients[2][GRID_COUNT][3];
static bool grid_ready;
static pthread_mutex_t grid_lock = PTHREAD_MUTEX_INITIALIZER;

typedef struct _clausen_generation_t {
    size_t precision;
    size_t count;
    numf_t **values;
    struct _clausen_generation_t *previous;
} clausen_generation_t;

static clausen_generation_t *coefficient_banks[2][16];
static pthread_mutex_t coefficient_lock = PTHREAD_MUTEX_INITIALIZER;

/* Published rows and their predecessors remain immutable until the module's final teardown. */
static void __attribute__((destructor(101))) shutdown_coefficients(void)
{
    for (unsigned endpoint = 0; endpoint < 2; ++endpoint) {
        for (unsigned bank = 0; bank < 16; ++bank) {
            clausen_generation_t *generation = coefficient_banks[endpoint][bank];
            coefficient_banks[endpoint][bank] = NULL;
            while (generation) {
                clausen_generation_t *previous = generation->previous;
                numf_clear(generation->values, generation->count);
                free(generation->values);
                free(generation);
                generation = previous;
            }
        }
    }
}

static unsigned bit_length(size_t value)
{
    return 64u - (unsigned)__builtin_clzll(value);
}

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static bool negative(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && view.negative;
}

/* These two named identities are exact zeros, unlike ordinary rounded snapshots of pi. */
static bool named_zero(const numr_t *source)
{
    if (!numr_is_named(source))
        return false;
    numf_t *owned = NULL;
    const numf_t *value = numr_float_operand(source, 64, &owned);
    numf_constant_t identity;
    bool zero = value && numf_constant_identity(value, &identity) &&
                (identity == NUMF_CONST_PI || identity == NUMF_CONST_2PI);
    numf_free(owned);
    return zero;
}

/* At capture q+max(0,E)+16, source and period/product errors are each below2^(-q-10).
 * A neighbouring integer turn is harmless: both representations describe the same periodic value. */
numf_t *numf_clausen_reduce(const numr_t *source, size_t working, bool *reduced)
{
    numf_t *owned = NULL;
    const numf_t *input = numr_float_operand(source, working, &owned);
    if (!input)
        return NULL;
    __int128 top = numf_top(input);
    /* |x|<3 already lies strictly inside the centred period. Avoid constructing a quotient,
     * zero turn and zero period product merely to recover that unchanged original angle. */
    *reduced = top > 1;
    if (top == 2) {
        numf_view_t view;
        if (!numf_borrow(input, &view)) { numf_free(owned); return NULL; }
        uint64_t leading = view.words[view.count - 1];
        unsigned position = 63u - (unsigned)__builtin_clzll(leading);
        bool second = position ? ((leading >> (position - 1)) & 1) != 0 :
                      view.count > 1 && (view.words[view.count - 2] >> 63) != 0;
        *reduced = second;
    }
    if (!*reduced) {
        numf_t *result = numf_with_precision(input, working);
        numf_free(owned);
        return result;
    }
    numf_free(owned);
    if (top > 64000 - (__int128)working - 16) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t capture = working + (size_t)top + 16;
    owned = NULL;
    input = numr_float_operand(source, capture, &owned);
    const numf_t *period = input ? numf_constant_borrow(NUMF_CONST_2PI, capture) : NULL;
    numf_t *quotient = period ? numf_binary(input, period, NUMF_DIVIDE, capture) : NULL;
    number_t turns = quotient ? numf_nearest_integer(quotient) : (number_t){0};
    numf_t *multiple = num_is_valid(turns) ? numf_from_fraction(turns, NUM_ONE, capture) : NULL;
    numf_t *product = multiple ? numf_binary(multiple, period, NUMF_MULTIPLY, capture) : NULL;
    numf_t *result = product ? numf_binary(input, product, NUMF_SUBTRACT, capture) : NULL;
    numf_free(product);
    numf_free(multiple);
    numf_free(quotient);
    numf_free(owned);
    num_destroy(&turns);
    return result;
}

/* a_n=abs(B_(2n)/(2n+1)!)/(2n). Near pi the coefficient is a_n*(4^n-1).
 * The exact binary scaling and subtraction retain the small coefficient's significant digits. */
static numf_t *coefficient(const numf_t *source, size_t index, bool endpoint, size_t working)
{
    numf_t *value = numf_scaled(source, 0, !(index & 1), working);
    if (value && !numf_replace(&value, numf_with_long(value, (long)(2 * index), NUMF_DIVIDE, working)))
        return NULL;
    if (!value || !endpoint)
        return value;
    numf_t *scaled = numf_scaled(value, (int64_t)(2 * index), false, working);
    numf_t *result = scaled ? numf_binary(scaled, value, NUMF_SUBTRACT, working) : NULL;
    numf_free(value);
    numf_free(scaled);
    return result;
}

/* Degree banks keep a high-precision tiny-input request separate from a long ordinary series.
 * Each family/degree bank grows precision geometrically and retains old immutable borrowed rows. */
const numf_t *const *numf_clausen_coefficients(size_t precision, size_t count, bool endpoint)
{
    unsigned bank = count > 1 ? bit_length(count - 1) : 0;
    if (bank >= 16 || count > 22000) {
        errno = EOVERFLOW;
        return NULL;
    }
    clausen_generation_t *current = __atomic_load_n(&coefficient_banks[endpoint][bank], __ATOMIC_ACQUIRE);
    if (current && current->precision >= precision && current->count >= count)
        return (const numf_t *const *)current->values;
    pthread_mutex_lock(&coefficient_lock);
    current = coefficient_banks[endpoint][bank];
    if (!current || current->precision < precision || current->count < count) {
        size_t working = current && current->precision <= 32000 && 2 * current->precision > precision ?
                         2 * current->precision : precision;
        size_t required = current && current->count > count ? current->count : count;
        if (current && current->count < count)
            required = (size_t)1 << bank;
        if (required > 22000)
            required = 22000;
        const numf_t *const *rows = numf_dilog_coefficients(working, required);
        clausen_generation_t *next = rows ? calloc(1, sizeof(*next)) : NULL;
        if (next)
            next->values = calloc(required, sizeof(*next->values));
        bool valid = next && next->values;
        for (size_t index = 0; valid && index < required; ++index) {
            next->values[index] = coefficient(rows[index], index + 1, endpoint, working);
            valid = next->values[index] && numf_escape(next->values + index);
        }
        if (valid) {
            next->precision = working;
            next->count = required;
            next->previous = current;
            current = next;
            __atomic_store_n(&coefficient_banks[endpoint][bank], current, __ATOMIC_RELEASE);
        } else {
            if (next) {
                if (next->values)
                    numf_clear(next->values, required);
                free(next->values);
                free(next);
            }
            current = NULL;
        }
    }
    pthread_mutex_unlock(&coefficient_lock);
    return current ? (const numf_t *const *)current->values : NULL;
}

/* Normalising by2*pi (origin) or pi (endpoint) makes the Horner multiplier less than1/4.
 * Both coefficient families are at most1. Their224-bit native construction has less than2^-210
 * error, so flooring to126 or160 fractional bits costs fewer than two grid units per coefficient.
 * No owner escapes this cache: publication exposes only immutable native-generated integer words. */
static bool prepare_grid(void)
{
    if (__atomic_load_n(&grid_ready, __ATOMIC_ACQUIRE))
        return true;
    pthread_mutex_lock(&grid_lock);
    bool valid = grid_ready;
    if (!valid) {
        const size_t working = 224;
        const numf_t *const *rows = numf_dilog_coefficients(working, GRID_COUNT);
        const numf_t *period = rows ? numf_constant_borrow(NUMF_CONST_2PI, working) : NULL;
        numf_t *square = period ? numf_binary(period, period, NUMF_MULTIPLY, working) : NULL;
        numf_t *power = square ? numf_clone(square) : NULL;
        valid = power != NULL;
        for (size_t index = 1; valid && index <= GRID_COUNT; ++index) {
            numf_t *base = coefficient(rows[index - 1], index, false, working);
            numf_t *value = base ? numf_binary(base, power, NUMF_MULTIPLY, working) : NULL;
            numf_t *small = value ? numf_scaled(value, -(int64_t)(2 * index), false, working) : NULL;
            numf_t *endpoint = small ? numf_binary(value, small, NUMF_SUBTRACT, working) : NULL;
            numf_view_t view;
            valid = value && endpoint && numf_borrow(value, &view) &&
                    numf_grid_magnitude_126(&view, &grid_coefficients[0][index - 1]) &&
                    numf_grid_magnitude_160(&view, wide_coefficients[0][index - 1]) &&
                    numf_borrow(endpoint, &view) &&
                    numf_grid_magnitude_126(&view, &grid_coefficients[1][index - 1]) &&
                    numf_grid_magnitude_160(&view, wide_coefficients[1][index - 1]);
            numf_free(base);
            numf_free(value);
            numf_free(small);
            numf_free(endpoint);
            if (valid && index < GRID_COUNT)
                valid = numf_replace(&power, numf_binary(power, square, NUMF_MULTIPLY, working));
        }
        numf_free(square);
        numf_free(power);
        if (valid)
            __atomic_store_n(&grid_ready, true, __ATOMIC_RELEASE);
    }
    pthread_mutex_unlock(&grid_lock);
    return valid;
}

/* Both scalar squared ratios are below1/6, so72 terms leave a tail below2^-180.
 * Smaller binary norms shorten the degree while retaining at least176 tail bits. Coefficient and
 * product floors fit2^14 units of the160-bit grid; one final finite owner replaces per-term owners. */
static numf_t *wide_grid_series(const uint64_t coordinate[3], bool endpoint, size_t working)
{
    uint64_t square[3], value[3];
    if (!numf_grid_product_160(square, coordinate, coordinate))
        return NULL;
    size_t count = square[2] ? 3 : square[1] ? 2 : square[0] != 0;
    unsigned length = count ? 64u * (unsigned)(count - 1) +
                      64u - (unsigned)__builtin_clzll(square[count - 1]) : 0;
    unsigned decay = length < 160 ? 160 - length : 1;
    count = (176 + decay - 1) / decay;
    if (count > GRID_COUNT)
        count = GRID_COUNT;
    memcpy(value, wide_coefficients[endpoint][count - 1], sizeof(value));
    for (size_t index = count - 1; index; --index) {
        if (!numf_grid_product_160(value, value, square))
            return NULL;
        unsigned __int128 carry = 0;
        for (unsigned word = 0; word < 3; ++word) {
            carry += (unsigned __int128)value[word] + wide_coefficients[endpoint][index - 1][word];
            value[word] = carry;
            carry >>= 64;
        }
    }
    if (!numf_grid_product_160(value, value, square))
        return NULL;
    size_t used = value[2] ? 3 : value[1] ? 2 : value[0] != 0;
    return numf_from_words(value, used, -160, false, working);
}

/* Normalisation and cache publication are shared by both grid widths. The shorter recurrence's
 * coefficient/product/source floors fit64 units; its1024-unit margin also contains the72-row tail.
 * The consumer separately contains logarithmic work, reduction and the final product. */
static numf_t *grid_series(const numf_t *argument, bool endpoint, size_t working)
{
    const numf_t *period = numf_constant_borrow(endpoint ? NUMF_CONST_PI : NUMF_CONST_2PI, working);
    numf_t *normalised = period ? numf_binary(argument, period, NUMF_DIVIDE, working) : NULL;
    numf_view_t view;
    unsigned __int128 coordinate;
    uint64_t wide_coordinate[3];
    bool wide = working != 192;
    bool valid = normalised && numf_borrow(normalised, &view) &&
                 (wide ? numf_grid_magnitude_160(&view, wide_coordinate) :
                         numf_grid_magnitude_126(&view, &coordinate)) && prepare_grid();
    numf_free(normalised);
    if (!valid)
        return NULL;
    if (wide)
        return wide_grid_series(wide_coordinate, endpoint, working);
    unsigned __int128 square = numf_grid_product_126(coordinate, coordinate);
    unsigned __int128 value = grid_coefficients[endpoint][GRID_COUNT - 1];
    for (size_t index = GRID_COUNT - 1; index; --index)
        value = numf_grid_product_126(value, square) + grid_coefficients[endpoint][index - 1];
    value = numf_grid_product_126(value, square);
    uint64_t words[2] = {(uint64_t)value, (uint64_t)(value >> 64)};
    return numf_from_words(words, words[1] ? 2 : words[0] != 0, -126, false, working);
}

/* Real and complex fixed grids share exactly the same native-generated normalised rows. */
const unsigned __int128 *numf_clausen_grid_coefficients(bool endpoint, size_t *count)
{
    if (!count) {
        errno = EINVAL;
        return NULL;
    }
    if (!prepare_grid())
        return NULL;
    *count = GRID_COUNT;
    return grid_coefficients[endpoint];
}

/* Both fixed grids publish the same coefficient construction under one immutable cache generation. */
const uint64_t (*numf_clausen_wide_coefficients(bool endpoint, size_t *count))[3]
{
    if (!count) {
        errno = EINVAL;
        return NULL;
    }
    if (!prepare_grid())
        return NULL;
    *count = GRID_COUNT;
    return wide_coefficients[endpoint];
}

/* For t<=2, (t/(2*pi))^2<1/8. At the endpoint d<=pi-2<pi/2, (d/pi)^2<1/4.
 * At smaller binary scales the degree drops accordingly. The first omitted geometric majorant
 * is below2^(top(t)+3-decay*(N+1)), hence below2^(top(t)-q-12) at this degree. */
static numf_t *series(const numf_t *argument, bool endpoint, size_t working)
{
    __int128 top = numf_top(argument);
    if (!endpoint && 2 * top < -(__int128)working - 16)
        return numf_small(0, working);
    __int128 decay = endpoint ? maximum(2, 2 - 2 * top) : maximum(3, 5 - 2 * top);
    size_t count = (size_t)((working + 16 + decay - 1) / decay);
    if (!count)
        count = 1;
    const numf_t *const *rows = numf_clausen_coefficients(working, count, endpoint);
    numf_t *square = rows ? numf_binary(argument, argument, NUMF_MULTIPLY, working) : NULL;
    numf_t *value = square ? numf_with_precision(rows[count - 1], 64) : NULL;
    for (size_t index = count - 1; value && index; --index) {
        __int128 budget = (__int128)working + 32 - decay * (index - 1);
        size_t local = budget < 64 ? 64 : budget > working ? working : (size_t)budget;
        bool valid = numf_replace(&value, numf_binary(value, square, NUMF_MULTIPLY, local)) &&
                     numf_replace(&value, numf_binary(value, rows[index - 1], NUMF_ADD, local));
        if (!valid) {
            numf_free(value);
            value = NULL;
        }
    }
    if (value)
        numf_replace(&value, numf_binary(value, square, NUMF_MULTIPLY, working));
    numf_free(square);
    return value;
}

/* The log work error is bounded by2^(18+bit_length(q)) ulps. Positive Horner tails contract;
 * allowing q operations, coefficient rounding, source capture and final products inside
 * 2^(48+2*bit_length(q)+2*max(1,top(log(t)))-q) is conservative throughout the reduced interval.
 * An unreduced tiny source contributes its relative scale; reduced sources keep an absolute radius. */
static void *evaluate(void *context)
{
    const clausen_request_t *request = context;
    size_t working = request->precision + 112;
    if (working < 160)
        working = 160;
    if (request->precision <= 106)
        working = 192;
    while (working <= 63920) {
        bool reduced = false;
        numf_t *angle = numf_clausen_reduce(request->source, working, &reduced);
        numf_t *v[7] = {0};
        numf_t *rounded = NULL;
        int status = -1;
        bool sign = angle && negative(angle);
        __int128 radius = 48 + 2 * bit_length(working) - (__int128)working;
        if (!angle)
            goto finish;
        if (!numf_replace(v, numf_scaled(angle, 0, sign, working)))
            goto finish;
        if (reduced && numf_top(v[0]) < 16 - (__int128)working) {
            status = 0;
            goto finish;
        }
        numf_t *two = numf_small(2, working);
        numf_t *difference = two ? numf_binary(v[0], two, NUMF_SUBTRACT, working) : NULL;
        bool endpoint = difference && !negative(difference);
        numf_free(two);
        if (!difference)
            goto finish;
        numf_free(difference);
        if (endpoint) {
            const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 16);
            if (!pi || !numf_replace(v, numf_binary(pi, v[0], NUMF_SUBTRACT, working)))
                goto finish;
            if (numf_top(v[0]) == INT64_MIN) {
                status = 0;
                goto finish;
            }
        }
        bool fixed = working <= 256 && request->precision <= 128 && numf_top(v[0]) >= -16;
        v[1] = fixed ? grid_series(v[0], endpoint, working) : series(v[0], endpoint, working);
        if (!v[1])
            goto finish;
        if (endpoint) {
            const numf_t *log2 = numf_constant_borrow(NUMF_CONST_LN2, working);
            v[3] = log2 ? numf_binary(log2, v[1], NUMF_SUBTRACT, working) : NULL;
        } else {
            v[2] = numf_eval_work(NUMF_LOG, v[0], working);
            v[3] = v[2] ? numf_with_long(v[2], -1, NUMF_ADD, working) : NULL;
            if (v[3])
                v[3] = numf_scaled_take(v[3], 0, true);
            if (v[3])
                numf_replace(v + 3, numf_binary(v[3], v[1], NUMF_ADD, working));
            if (v[2])
                radius += 2 * maximum(1, numf_top(v[2]));
            if (!reduced)
                radius += numf_top(v[0]);
        }
        v[4] = v[3] ? numf_binary(v[0], v[3], NUMF_MULTIPLY, working) : NULL;
        if (!v[4])
            goto finish;
        if (sign)
            v[4] = numf_scaled_take(v[4], 0, true);
        if (fixed) {
            __int128 grid_radius = working == 192 ? 110 : 144;
            __int128 reduction_radius = working == 192 ? -144 : 4 - (__int128)working;
            radius = maximum(numf_top(v[0]) - grid_radius, reduced ? reduction_radius : INT64_MIN);
        }
        __int128 allowance = radius - numf_top(v[4]) + numf_precision(v[4]);
        status = allowance > UINT_MAX ? 0 :
                 numf_round_relative(v[4], allowance < 0 ? 0 : (unsigned)allowance,
                                     request->precision, &rounded);
finish:
        numf_free(angle);
        numf_clear(v, 7);
        if (status > 0) {
            if (!numf_escape(&rounded)) {
                numf_free(rounded);
                return NULL;
            }
            return rounded;
        }
        if (status < 0)
            return NULL;
        working += working < 512 ? 64 : working / 2;
    }
    errno = ERANGE;
    return NULL;
}

/* Retain original sources until an enclosed real Clausen result is independently rounded. */
numf_t *numf_clausen2(const numr_t *source, size_t precision)
{
    if (!source || !num_precision_valid(precision) || precision > 63808) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(source) || named_zero(source))
        return numf_scaled_take(numf_small(0, precision), 0, numr_signbit(source));
    clausen_request_t request = {source, precision};
    return numf_workspace_run(evaluate, &request);
}
