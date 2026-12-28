/**
 * @file numf_polylog_integer.c
 * @brief Immutable native reciprocal-power coefficients shared by contracting integer polylogarithms.
 *
 * Degree banks separate short and long series, while precision growth retains all previously borrowed
 * generations. Native binary powering supplies every coefficient; powers of two use exact scaling.
 * This private real-coefficient module contains no complex storage or numerical reference dependency.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS
#include "number_clausen.h"
#define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS
#include "number_polylog.h"

typedef struct _polylog_coefficients_t {
    size_t precision, count;
    numf_t **values;
    struct _polylog_coefficients_t *previous;
} polylog_coefficients_t;

static polylog_coefficients_t *banks[4097][16];
static pthread_mutex_t bank_lock = PTHREAD_MUTEX_INITIALIZER;
static polylog_coefficients_t *lower_banks[4097];
static pthread_mutex_t lower_lock = PTHREAD_MUTEX_INITIALIZER;

/* Every row owns its values independently of older borrowed generations. */
static void clear_generations(polylog_coefficients_t *generation)
{
    while (generation) {
        polylog_coefficients_t *previous = generation->previous;
        numf_clear(generation->values, generation->count);
        free(generation->values);
        free(generation);
        generation = previous;
    }
}

/* End shared coefficient lifetimes only after ordinary consumers and their finalisers finish. */
static void __attribute__((destructor(101))) shutdown_coefficients(void)
{
    for (size_t order = 0; order < sizeof lower_banks / sizeof *lower_banks; ++order) {
        clear_generations(lower_banks[order]);
        lower_banks[order] = NULL;
        for (unsigned bank = 0; bank < 16; ++bank) {
            clear_generations(banks[order][bank]);
            banks[order][bank] = NULL;
        }
    }
}

/* Coefficients are borrowed immutably; every persistent owner escapes any enclosing work region. */
const numf_t *const *numf_polylog_integer_coefficients(unsigned order, size_t working, size_t count)
{
    if (!order || order > 4096 || !num_precision_valid(working) || working > 16000 || !count || count > 22000) {
        errno = EINVAL; return NULL;
    }
    unsigned degree = count > 1 ? 64u - (unsigned)__builtin_clzll(count - 1) : 0;
    polylog_coefficients_t *generation = __atomic_load_n(&banks[order][degree], __ATOMIC_ACQUIRE);
    size_t minimum = working + 64;
    if (generation && generation->precision >= minimum && generation->count >= count)
        return (const numf_t *const *)generation->values;
    pthread_mutex_lock(&bank_lock);
    generation = banks[order][degree];
    if (!generation || generation->precision < minimum || generation->count < count) {
        size_t precision = minimum, required = count;
        if (generation) {
            if (generation->precision >= minimum) precision = generation->precision;
            else if (precision < 2 * generation->precision) precision = 2 * generation->precision;
            if (required < generation->count) required = generation->count;
            if (generation->count < count) {
                size_t capacity = (size_t)1 << degree;
                if (capacity > 22000) capacity = 22000;
                if (required < capacity) required = capacity;
            }
        }
        if (precision > 32000) precision = 32000;
        polylog_coefficients_t *next = calloc(1, sizeof(*next));
        if (next) next->values = calloc(required, sizeof(*next->values));
        numf_t *one = next && next->values ? numf_small(1, precision) : NULL;
        bool ok = one != NULL;
        for (size_t k = 1; ok && k <= required; ++k) {
            if (!(k & (k - 1)))
                next->values[k - 1] = numf_scaled(one, -(int64_t)order * __builtin_ctzll(k), false, precision);
            else {
                numf_t *base = numf_small((long)k, precision);
                numf_t *power = base ? numf_integer_power_work(base, order, precision) : NULL;
                next->values[k - 1] = power ? numf_binary(one, power, NUMF_DIVIDE, precision) : NULL;
                numf_free(base); numf_free(power);
            }
            ok = next->values[k - 1] && numf_escape(next->values + k - 1);
        }
        numf_free(one);
        if (!ok) {
            if (next) { if (next->values) { numf_clear(next->values, required); free(next->values); } free(next); }
            generation = NULL;
        } else {
            next->precision = precision; next->count = required; next->previous = generation;
            generation = next;
            __atomic_store_n(&banks[order][degree], generation, __ATOMIC_RELEASE);
        }
    }
    pthread_mutex_unlock(&bank_lock);
    return generation ? (const numf_t *const *)generation->values : NULL;
}

/* Lower coefficients share the native positive zeta generations, without repeated public calls. */
const numf_t *const *numf_polylog_lower_borrow(unsigned order, size_t working)
{
    if (order < 3 || order > 4096 || !num_precision_valid(working) || working > 15936) {
        errno = EINVAL; return NULL;
    }
    size_t minimum = working + 64;
    polylog_coefficients_t *generation = __atomic_load_n(lower_banks + order, __ATOMIC_ACQUIRE);
    if (generation && generation->precision >= minimum) return (const numf_t *const *)generation->values;
    pthread_mutex_lock(&lower_lock);
    generation = lower_banks[order];
    if (!generation || generation->precision < minimum) {
        size_t precision = minimum, count = order - 1;
        if (generation && precision < 2 * generation->precision) precision = 2 * generation->precision;
        if (precision > 16000) precision = 16000;
        polylog_coefficients_t *next = calloc(1, sizeof(*next));
        if (next) next->values = calloc(count, sizeof(*next->values));
        numf_t *factor = next && next->values ? numf_small(1, precision) : NULL;
        bool ok = factor != NULL;
        for (unsigned k = 0; ok && k < order - 1; ++k) {
            const numf_t *zeta = numf_clausen_positive_borrow(order - k, precision, NULL);
            next->values[k] = zeta ? numf_binary(zeta, factor, NUMF_MULTIPLY, precision) : NULL;
            ok = next->values[k] && numf_escape(next->values + k);
            if (ok && k + 1 < order - 1)
                ok = numf_replace(&factor, numf_with_long(factor, k + 1, NUMF_DIVIDE, precision));
        }
        numf_free(factor);
        if (!ok) {
            if (next) { if (next->values) { numf_clear(next->values, count); free(next->values); } free(next); }
            generation = NULL;
        } else {
            next->precision = precision; next->count = count; next->previous = generation;
            generation = next;
            __atomic_store_n(lower_banks + order, generation, __ATOMIC_RELEASE);
        }
    }
    pthread_mutex_unlock(&lower_lock);
    return generation ? (const numf_t *const *)generation->values : NULL;
}
