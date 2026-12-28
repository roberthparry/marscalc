/**
 * @file numf_zeta_data.c
 * @brief Immutable native logarithms and Euler--Maclaurin coefficients shared by zeta work.
 *
 * Generations grow with significant precision and retain earlier borrowed views. Exact factorials
 * scale the existing Bernoulli/Stirling source. Cache construction occurs outside the publication
 * lock, allowing nested native constant work without sharing mutable numerical owners.
 * Logarithms share word-rounded precision buckets throughout each factorisation tree, preventing
 * recursive guard requests from repeatedly doubling a prime logarithm's stored significand.
 * Final module shutdown releases all retained generations after ordinary borrowers finish.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stddef.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_ZETA_INTERNAL_ACCESS
#include "number_zeta.h"

typedef struct _zeta_generation_t {
    numf_t *value;
    size_t precision;
    struct _zeta_generation_t *previous;
} zeta_generation_t;

enum { ZETA_CACHE_SLOTS = 8193, ZETA_LOG_GUARD = 64 };
static zeta_generation_t *logarithms[ZETA_CACHE_SLOTS];
static zeta_generation_t *coefficients[ZETA_CACHE_SLOTS];
static pthread_mutex_t cache_lock = PTHREAD_MUTEX_INITIALIZER;
static unsigned factors[ZETA_CACHE_SLOTS];
static pthread_once_t factors_once = PTHREAD_ONCE_INIT;

/* Precision growth never invalidates a borrowed value; only final shutdown drains these chains. */
static void clear_generations(zeta_generation_t **slots, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        zeta_generation_t *generation = slots[i];
        slots[i] = NULL;
        while (generation) {
            zeta_generation_t *previous = generation->previous;
            numf_free(generation->value);
            free(generation);
            generation = previous;
        }
    }
}

/* Ordinary finalisers retain numerical access before this late module teardown. */
static void __attribute__((destructor(101))) shutdown_generations(void)
{
    clear_generations(logarithms, ZETA_CACHE_SLOTS);
    clear_generations(coefficients, ZETA_CACHE_SLOTS);
}

static void prepare_factors(void)
{
    factors[1] = 1;
    for (unsigned prime = 2; prime < ZETA_CACHE_SLOTS; ++prime) {
        if (factors[prime]) continue;
        factors[prime] = prime;
        if (prime > (ZETA_CACHE_SLOTS - 1u) / prime) continue;
        for (unsigned composite = prime * prime; composite < ZETA_CACHE_SLOTS; composite += prime)
            if (!factors[composite]) factors[composite] = prime;
    }
}

/* One immutable direct index serves both factorised powers and cached composite logarithms. */
const unsigned *numf_zeta_factor_view(size_t *count)
{
    if (!count) { errno = EINVAL; return NULL; }
    int status = pthread_once(&factors_once, prepare_factors);
    if (status) { errno = status; return NULL; }
    *count = ZETA_CACHE_SLOTS;
    return factors;
}

static const numf_t *generation(unsigned index, size_t precision, bool coefficient)
{
    if (!index || index > 8192 || !num_precision_valid(precision) || precision > SIZE_MAX - 128) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t required = precision;
    if (!coefficient) {
        unsigned exponent = sizeof(unsigned long long) * CHAR_BIT -
                            (unsigned)__builtin_clzll(precision + ZETA_LOG_GUARD - 1);
        if (exponent >= sizeof(size_t) * CHAR_BIT) { errno = EOVERFLOW; return NULL; }
        required = (size_t)1 << exponent;
    }
    zeta_generation_t **slot = coefficient ? coefficients + index : logarithms + index;
    pthread_mutex_lock(&cache_lock);
    zeta_generation_t *old = *slot;
    if (old && old->precision >= required) {
        pthread_mutex_unlock(&cache_lock);
        return old->value;
    }
    size_t working = coefficient ? precision + 32 : required;
    if (old && old->precision <= SIZE_MAX / 2 && 2 * old->precision > working)
        working = 2 * old->precision;
    pthread_mutex_unlock(&cache_lock);
    numf_t *value = NULL;
    if (coefficient) {
        const numf_t *bernoulli = numf_stirling_borrow(index, working + 32);
        number_t factorial = bernoulli ? num_factorial(2 * index - 2) : (number_t){0};
        numf_t *denominator = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, working + 32) : NULL;
        if (denominator)
            value = numf_binary(bernoulli, denominator, NUMF_DIVIDE, working);
        numf_free(denominator);
        num_destroy(&factorial);
    } else {
        size_t count;
        const unsigned *index_factors = numf_zeta_factor_view(&count);
        if (!index_factors || index >= count) return NULL;
        unsigned prime = index_factors[index];
        if (prime != index) {
            /* Children regenerate on this same guarded bucket, never one wider bucket per level.
             * At most13 factors through8192 accumulate far fewer than the64 spare source bits. */
            const numf_t *left = generation(prime, working - ZETA_LOG_GUARD, false);
            const numf_t *right = left ? generation(index / prime, working - ZETA_LOG_GUARD, false) : NULL;
            value = right ? numf_binary(left, right, NUMF_ADD, working) : NULL;
        } else {
            numf_t *integer = numf_small(index, working + 32);
            value = integer ? numf_eval_work(NUMF_LOG, integer, working) : NULL;
            numf_free(integer);
        }
    }
    if (!value)
        return NULL;
    if (!numf_escape(&value)) {
        numf_free(value);
        return NULL;
    }
    zeta_generation_t *next = malloc(sizeof(*next));
    if (!next) {
        numf_free(value);
        return NULL;
    }
    pthread_mutex_lock(&cache_lock);
    if (*slot && (*slot)->precision >= required) {
        const numf_t *existing = (*slot)->value;
        pthread_mutex_unlock(&cache_lock);
        numf_free(value);
        free(next);
        return existing;
    }
    *next = (zeta_generation_t){value, working, *slot};
    *slot = next;
    pthread_mutex_unlock(&cache_lock);
    return value;
}

/* Share positive-integer logarithm generations across all source points and root iterations. */
const numf_t *numf_zeta_logarithm(unsigned integer, size_t precision)
{
    return generation(integer, precision, false);
}

/* Scale a shared Bernoulli source by the exact native factorial required by Euler--Maclaurin. */
const numf_t *numf_zeta_coefficient(unsigned index, size_t precision)
{
    return generation(index, precision, true);
}
