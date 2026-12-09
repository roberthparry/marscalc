/**
 * @file number_partition.c
 * @brief Exact integer partitions with cancellable recurrence and certified Rademacher summation.
 *
 * Small arguments use Euler's pentagonal recurrence. Larger individual values use
 * the Hardy–Ramanujan–Rademacher series with Selberg's finite cosine sum. Every
 * floating operation has outward rounding; a proved tail bound is included before
 * accepting a unique integer. No approximate partition value is published.
 *
 * Let D=24n-1, mu=pi*sqrt(D)/6 and C_k denote Selberg's cosine sum. The k-th term
 * is 4*C_k*(cosh(mu/k)-sinh(mu/k)/(mu/k))/D. For k>N>=mu, |A_k|<=k and
 * cosh(x)-sinh(x)/x <= x*x/2 (0<=x<=1) give a tail less than
 * pi*pi*sqrt(3)/(9*sqrt(N)) < 2/sqrt(N). We choose N>=3*ceil(sqrt(n)).
 * The finite formula is equation (2.1) in Johansson, LMS J. Comput. Math. 15
 * (2012), 341–359, https://fredrikj.net/math/hrr.html. The implementation is
 * independent, uses the existing MPFR/GMP dependencies and polls computation_t
 * throughout coefficient enumeration, term evaluation and the small recurrence.
 */
#include <limits.h>
#include <stdlib.h>

#include "computation-t.h"
#include "number-t.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

typedef struct {
    mpfr_t pi_lo, pi_hi, mu_lo, mu_hi, sum_lo, sum_hi, denominator;
} partition_series_t;

typedef struct {
    mpfr_t cosine_lo, cosine_hi, x_lo, x_hi, function_lo, function_hi;
    mpfr_t argument_lo, argument_hi, scratch_lo, scratch_hi;
} partition_term_t;

static bool partition_checkpoint(computation_t *control, uint64_t work)
{
    return !control || computation_checkpoint(control, work);
}

/* Tiny tables are cheaper than transcendental setup, and their cleanup is bounded. */
static bool partition_recurrence(mpz_ptr out, unsigned long n, computation_t *control)
{
    mpz_t *values = calloc(n + 1, sizeof(*values));
    if (!values)
        return false;
    for (unsigned long i = 0; i <= n; ++i)
        mpz_init(values[i]);
    mpz_set_ui(values[0], 1);
    bool ok = true;
    for (unsigned long total = 1; ok && total <= n; ++total) {
        unsigned long first = 1;
        for (unsigned long k = 1; first <= total; first += 3 * k + 1, ++k) {
            if (!partition_checkpoint(control, 1)) {
                ok = false;
                break;
            }
            if (k & 1) {
                mpz_add(values[total], values[total], values[total - first]);
                if (k <= total - first)
                    mpz_add(values[total], values[total], values[total - first - k]);
            } else {
                mpz_sub(values[total], values[total], values[total - first]);
                if (k <= total - first)
                    mpz_sub(values[total], values[total], values[total - first - k]);
            }
        }
    }
    if (ok)
        mpz_set(out, values[n]);
    for (unsigned long i = 0; i <= n; ++i)
        mpz_clear(values[i]);
    free(values);
    return ok;
}

static void partition_term_precision(partition_term_t *term, mpfr_prec_t precision)
{
    mpfr_set_prec(term->cosine_lo, precision);
    mpfr_set_prec(term->cosine_hi, precision);
    mpfr_set_prec(term->x_lo, precision);
    mpfr_set_prec(term->x_hi, precision);
    mpfr_set_prec(term->function_lo, precision);
    mpfr_set_prec(term->function_hi, precision);
    mpfr_set_prec(term->argument_lo, precision);
    mpfr_set_prec(term->argument_hi, precision);
    mpfr_set_prec(term->scratch_lo, precision);
    mpfr_set_prec(term->scratch_hi, precision);
}

/* Reflection keeps every cosine argument in [0,pi/2], where cosine is decreasing. */
static void partition_cosine(partition_term_t *term, const partition_series_t *series,
                             unsigned long k, unsigned long l)
{
    unsigned long numerator = 6 * l + 1;
    if (numerator > 6 * k)
        numerator = 12 * k - numerator;
    bool negative = (l & 1) != 0;
    if (numerator > 3 * k) {
        numerator = 6 * k - numerator;
        negative = !negative;
    }
    mpfr_mul_ui(term->argument_lo, series->pi_lo, numerator, MPFR_RNDD);
    mpfr_div_ui(term->argument_lo, term->argument_lo, 6 * k, MPFR_RNDD);
    mpfr_mul_ui(term->argument_hi, series->pi_hi, numerator, MPFR_RNDU);
    mpfr_div_ui(term->argument_hi, term->argument_hi, 6 * k, MPFR_RNDU);
    mpfr_cos(term->scratch_lo, term->argument_hi, MPFR_RNDD);
    mpfr_cos(term->scratch_hi, term->argument_lo, MPFR_RNDU);
    if (negative) {
        mpfr_sub(term->cosine_lo, term->cosine_lo, term->scratch_hi, MPFR_RNDD);
        mpfr_sub(term->cosine_hi, term->cosine_hi, term->scratch_lo, MPFR_RNDU);
    } else {
        mpfr_add(term->cosine_lo, term->cosine_lo, term->scratch_lo, MPFR_RNDD);
        mpfr_add(term->cosine_hi, term->cosine_hi, term->scratch_hi, MPFR_RNDU);
    }
}

/* The quadratic residue advances by 3*l+2; only actual roots need transcendental evaluation. */
static bool partition_coefficient(partition_term_t *term, const partition_series_t *series,
                                  unsigned long n, unsigned long k, computation_t *control)
{
    unsigned long residue = n % k, target = residue ? k - residue : 0, pentagonal = 0, step = 2;
    mpfr_set_zero(term->cosine_lo, 1);
    mpfr_set_zero(term->cosine_hi, 1);
    for (unsigned long l = 0; l < 2 * k; ++l) {
        if (!(l & 63) && !partition_checkpoint(control, 2 * k - l < 64 ? 2 * k - l : 64))
            return false;
        if (pentagonal == target)
            partition_cosine(term, series, k, l);
        pentagonal = (pentagonal + step) % k;
        step += 3;
    }
    return true;
}

/* Positive Taylor coefficients make cosh(x)-sinh(x)/x increasing for x>0. */
static void partition_function(partition_term_t *term, const partition_series_t *series, unsigned long k)
{
    mpfr_div_ui(term->x_lo, series->mu_lo, k, MPFR_RNDD);
    mpfr_div_ui(term->x_hi, series->mu_hi, k, MPFR_RNDU);
    mpfr_cosh(term->function_lo, term->x_lo, MPFR_RNDD);
    mpfr_sinh(term->scratch_hi, term->x_lo, MPFR_RNDU);
    mpfr_div(term->scratch_hi, term->scratch_hi, term->x_lo, MPFR_RNDU);
    mpfr_sub(term->function_lo, term->function_lo, term->scratch_hi, MPFR_RNDD);
    mpfr_cosh(term->function_hi, term->x_hi, MPFR_RNDU);
    mpfr_sinh(term->scratch_lo, term->x_hi, MPFR_RNDD);
    mpfr_div(term->scratch_lo, term->scratch_lo, term->x_hi, MPFR_RNDD);
    mpfr_sub(term->function_hi, term->function_hi, term->scratch_lo, MPFR_RNDU);
    if (mpfr_sgn(term->function_lo) < 0)
        mpfr_set_zero(term->function_lo, 1);
}

/* Multiply a signed cosine enclosure by a positive function enclosure. */
static void partition_accumulate(partition_series_t *series, partition_term_t *term)
{
    mpfr_mul(term->argument_lo, term->cosine_lo,
             mpfr_sgn(term->cosine_lo) >= 0 ? term->function_lo : term->function_hi, MPFR_RNDD);
    mpfr_mul(term->argument_hi, term->cosine_hi,
             mpfr_sgn(term->cosine_hi) >= 0 ? term->function_hi : term->function_lo, MPFR_RNDU);
    mpfr_add(series->sum_lo, series->sum_lo, term->argument_lo, MPFR_RNDD);
    mpfr_add(series->sum_hi, series->sum_hi, term->argument_hi, MPFR_RNDU);
}

static bool partition_rademacher(mpz_ptr out, unsigned long n, unsigned long root, computation_t *control)
{
    unsigned long count = root * 3;
    if (count < 256)
        count = 256;
    mpfr_prec_t precision = (mpfr_prec_t)(5 * root + 96);
    if (!partition_checkpoint(control, (uint64_t)precision))
        return false;
    partition_series_t series;
    partition_term_t term;
    mpfr_inits2(precision, series.pi_lo, series.pi_hi, series.mu_lo, series.mu_hi,
                series.sum_lo, series.sum_hi, series.denominator, (mpfr_ptr)0);
    mpfr_inits2(precision, term.cosine_lo, term.cosine_hi, term.x_lo, term.x_hi,
                term.function_lo, term.function_hi, term.argument_lo, term.argument_hi,
                term.scratch_lo, term.scratch_hi, (mpfr_ptr)0);
    mpfr_set_ui(series.denominator, n, MPFR_RNDN);
    mpfr_mul_ui(series.denominator, series.denominator, 24, MPFR_RNDN);
    mpfr_sub_ui(series.denominator, series.denominator, 1, MPFR_RNDN);
    mpfr_const_pi(series.pi_lo, MPFR_RNDD);
    mpfr_const_pi(series.pi_hi, MPFR_RNDU);
    mpfr_sqrt(series.mu_lo, series.denominator, MPFR_RNDD);
    mpfr_mul(series.mu_lo, series.mu_lo, series.pi_lo, MPFR_RNDD);
    mpfr_div_ui(series.mu_lo, series.mu_lo, 6, MPFR_RNDD);
    mpfr_sqrt(series.mu_hi, series.denominator, MPFR_RNDU);
    mpfr_mul(series.mu_hi, series.mu_hi, series.pi_hi, MPFR_RNDU);
    mpfr_div_ui(series.mu_hi, series.mu_hi, 6, MPFR_RNDU);
    mpfr_set_zero(series.sum_lo, 1);
    mpfr_set_zero(series.sum_hi, 1);
    bool ok = true;
    for (unsigned long k = 1; ok && k <= count; ++k) {
        /* Precision affects efficiency only: the enclosure must still prove a unique final integer. */
        partition_term_precision(&term, (mpfr_prec_t)(5 * root / k + 96));
        ok = partition_coefficient(&term, &series, n, k, control);
        if (ok) {
            partition_function(&term, &series, k);
            partition_accumulate(&series, &term);
            ok = !control || computation_report(control, "Partition series", k, count);
        }
    }
    if (ok) {
        mpfr_mul_ui(series.sum_lo, series.sum_lo, 4, MPFR_RNDD);
        mpfr_div(series.sum_lo, series.sum_lo, series.denominator, MPFR_RNDD);
        mpfr_mul_ui(series.sum_hi, series.sum_hi, 4, MPFR_RNDU);
        mpfr_div(series.sum_hi, series.sum_hi, series.denominator, MPFR_RNDU);
        mpfr_set_ui(term.scratch_lo, count, MPFR_RNDD);
        mpfr_sqrt(term.scratch_lo, term.scratch_lo, MPFR_RNDD);
        mpfr_ui_div(term.scratch_hi, 2, term.scratch_lo, MPFR_RNDU);
        mpfr_sub(series.sum_lo, series.sum_lo, term.scratch_hi, MPFR_RNDD);
        mpfr_add(series.sum_hi, series.sum_hi, term.scratch_hi, MPFR_RNDU);
        mpz_t upper;
        mpz_init(upper);
        mpfr_get_z(out, series.sum_lo, MPFR_RNDU);
        mpfr_get_z(upper, series.sum_hi, MPFR_RNDD);
        ok = mpz_cmp(out, upper) == 0 && partition_checkpoint(control, 0);
        mpz_clear(upper);
    }
    mpfr_clears(term.cosine_lo, term.cosine_hi, term.x_lo, term.x_hi,
                term.function_lo, term.function_hi, term.argument_lo, term.argument_hi,
                term.scratch_lo, term.scratch_hi, (mpfr_ptr)0);
    mpfr_clears(series.pi_lo, series.pi_hi, series.mu_lo, series.mu_hi,
                series.sum_lo, series.sum_hi, series.denominator, (mpfr_ptr)0);
    return ok;
}

/* Publish an exact integer only after successful completion and, for the series, integer certification. */
number_t num_partition(const number_t number)
{
    computation_t *control = computation_current();
    if (!partition_checkpoint(control, 0))
        return NUM_NAN;
    mpz_t input, value;
    mpz_inits(input, value, NULL);
    number_t result = NUM_NAN;
    if (number_get_exact_integer_mpz(number, input)) {
        if (mpz_sgn(input) < 0)
            result = num_create_from_long(0);
        else if (mpz_fits_ulong_p(input)) {
            unsigned long n = mpz_get_ui(input);
            bool ok;
            if (n < 4096)
                ok = partition_recurrence(value, n, control);
            else {
                mpz_sqrt(value, input);
                unsigned long root = mpz_get_ui(value);
                root += root * root != n;
                ok = root <= (ULONG_MAX - 96) / 36 && partition_rademacher(value, n, root, control);
            }
            if (ok)
                result = number_from_mpz_value(value);
        }
    }
    mpz_clears(input, value, NULL);
    return result;
}
