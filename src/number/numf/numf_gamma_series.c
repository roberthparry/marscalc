/**
 * @file numf_gamma_series.c
 * @brief Immutable native zeta-over-order coefficients for convergent log-Gamma expansions.
 *
 * Positive reciprocal-power sums provide explicit coefficient enclosures. Each retained generation
 * is rounded from fresh wider work, detached from its temporary workspace and kept alive for every
 * existing borrower. The bounded series consumers use orders two through 128; their original
 * arguments and truncation policy remain the responsibility of the owning complex family.
 * Module shutdown releases the complete predecessor chains once normal borrowing has ended.
 */
#include <errno.h>
#include <pthread.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_ZETA_INTERNAL_ACCESS
#include "number_zeta.h"

typedef struct _gamma_series_generation_t {
    numf_t *value;
    size_t precision;
    struct _gamma_series_generation_t *previous;
} gamma_series_generation_t;

static pthread_mutex_t coefficient_lock = PTHREAD_MUTEX_INITIALIZER;
static gamma_series_generation_t *coefficients[NUMF_LOGGAMMA_SERIES_MAX_ORDER + 1];

/* Keep all borrowed generations during use, then release their independent owners at final shutdown. */
static void __attribute__((destructor(101))) shutdown_coefficients(void)
{
    for (size_t i = 0; i < sizeof coefficients / sizeof *coefficients; ++i) {
        gamma_series_generation_t *generation = coefficients[i];
        coefficients[i] = NULL;
        while (generation) {
            gamma_series_generation_t *previous = generation->previous;
            numf_free(generation->value);
            free(generation);
            generation = previous;
        }
    }
}

static numf_t *coefficient_construct(unsigned order, size_t precision)
{
    for (size_t extra = 96; extra <= 1536 && precision <= 65000 - extra; extra *= 2) {
        size_t working = precision + extra;
        numf_t *one = numf_small(1, working), *coefficient = NULL;
        __int128 error = 0;
        numf_t *sum = one ? numf_hurwitz_integer_work(one, order, working, &error) : NULL;
        numf_t *divided = sum ? numf_with_long(sum, order, NUMF_DIVIDE, working) : NULL;
        numf_free(one); numf_free(sum);
        if (!divided) return NULL;
        __int128 rounding = numf_top(divided) - working + 3;
        int status = numf_round_absolute(divided, (error > rounding ? error : rounding) + 2,
                                          precision, &coefficient);
        numf_free(divided);
        if (status < 0) return NULL;
        if (status) {
            if (numf_escape(&coefficient)) return coefficient;
            numf_free(coefficient);
            return NULL;
        }
    }
    errno = ERANGE;
    return NULL;
}

/* Cache locks run from this family towards reciprocal sums and Bernoulli data, never in reverse. */
const numf_t *numf_loggamma_series_coefficient(unsigned order, size_t precision)
{
    if (order < 2 || order > NUMF_LOGGAMMA_SERIES_MAX_ORDER || !num_precision_valid(precision) || precision > 64904) {
        errno = EINVAL;
        return NULL;
    }
    int locked = pthread_mutex_lock(&coefficient_lock);
    if (locked) { errno = locked; return NULL; }
    gamma_series_generation_t *old = coefficients[order];
    const numf_t *result = old ? old->value : NULL;
    if (!old || old->precision < precision) {
        size_t working = old && old->precision <= 32452 && old->precision * 2 > precision ?
                             old->precision * 2 : precision;
        numf_t *value = coefficient_construct(order, working);
        gamma_series_generation_t *next = value ? malloc(sizeof(*next)) : NULL;
        if (next) {
            *next = (gamma_series_generation_t){value, working, old};
            coefficients[order] = next;
            result = value;
        } else { numf_free(value); result = NULL; }
    }
    pthread_mutex_unlock(&coefficient_lock);
    return result;
}
