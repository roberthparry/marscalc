/**
 * @file number_partition.c
 * @brief Exact partition counts with integer-enclosed Rademacher summation and cooperative cancellation.
 *
 * Small inputs use the packed Euler recurrence. Larger inputs use the convergent Rademacher formula in
 * Selberg's cosine form. Every endpoint is an exact signed integer on an explicit binary grid: arithmetic
 * rounds outwards by integer division, Machin's formula encloses pi, and Taylor remainders enclose cosine
 * and cosh(x)-sinh(x)/x. Neither a floating approximation nor agreement between repeated approximations
 * constitutes an integer certificate. A result is published only when the complete enclosure, including
 * the omitted-series bound, contains one integer. Inputs, precision defaults and partial results stay private.
 *
 * The formula and tail estimate follow Johansson, LMS Journal of Computation and Mathematics 15 (2012),
 * 341-359, also described at https://fredrikj.net/math/hrr.html. For D=24n-1 and mu=pi*sqrt(D)/6 the kth
 * term is 4*C_k*(cosh(mu/k)-sinh(mu/k)/(mu/k))/D. For N>=mu the remaining tail is below 2/sqrt(N).
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"
#define MARS_NUMZ_SEQUENCES_INTERNAL_ACCESS
#include "numz_sequences.h"

/* Both endpoints are owned exact integers; their common binary grid is supplied by the caller. */
typedef struct _partition_interval_t {
    number_t lower, upper;
} partition_interval_t;

static void interval_clear(partition_interval_t *value)
{
    num_destroy(&value->lower);
    num_destroy(&value->upper);
}

/* Transfer two completed endpoints without letting a helper's temporary scope reclaim them. */
static bool interval_take(partition_interval_t *out, number_t lower, number_t upper)
{
    if (!num_is_valid(lower) || !num_is_valid(upper)) {
        num_destroy(&lower); num_destroy(&upper);
        return false;
    }
    lower = num_scope_detach(lower);
    upper = num_scope_detach(upper);
    interval_clear(out);
    *out = (partition_interval_t){lower, upper};
    return true;
}

static number_t integer_divide(number_t value, number_t divisor, number_round_t rounding)
{
    NUM_SCOPE(scope);
    number_t quotient = {0}, remainder = {0};
    if (num_divmod_round(value, divisor, rounding, &quotient, &remainder))
        return (number_t){0};
    return number_scope_result(&scope, quotient);
}

static number_t ceiling_shift(number_t value, long bits)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_neg(number_shr_floor(num_neg(value), bits)));
}

static bool interval_copy_grid(partition_interval_t *out, const partition_interval_t *value, long shift)
{
    NUM_SCOPE(scope);
    return interval_take(out, number_shl_floor(value->lower, shift),
                         shift >= 0 ? number_shl_floor(value->upper, shift) : ceiling_shift(value->upper, -shift));
}

static bool interval_add(partition_interval_t *out, const partition_interval_t *a,
                         const partition_interval_t *b, bool subtract)
{
    NUM_SCOPE(scope);
    return interval_take(out, subtract ? num_sub(a->lower, b->upper) : num_add(a->lower, b->lower),
                         subtract ? num_sub(a->upper, b->lower) : num_add(a->upper, b->upper));
}

static bool interval_divide(partition_interval_t *out, const partition_interval_t *a, number_t divisor)
{
    NUM_SCOPE(scope);
    return interval_take(out, integer_divide(a->lower, divisor, NUMBER_FLOOR),
                         integer_divide(a->upper, divisor, NUMBER_CEILING));
}

static bool interval_divide_long(partition_interval_t *out, const partition_interval_t *a, long divisor)
{
    return interval_divide(out, a, num_create_from_long(divisor));
}

/* The right interval is non-negative; the left may be a signed Selberg coefficient. */
static bool interval_multiply(partition_interval_t *out, const partition_interval_t *a,
                              const partition_interval_t *b, size_t bits)
{
    NUM_SCOPE(scope);
    number_t lower = num_mul(a->lower, num_sign(a->lower) < 0 ? b->upper : b->lower);
    number_t upper = num_mul(a->upper, num_sign(a->upper) < 0 ? b->lower : b->upper);
    return interval_take(out, number_shr_floor(lower, (long)bits), ceiling_shift(upper, (long)bits));
}

static bool interval_scale(partition_interval_t *out, const partition_interval_t *a, long multiplier)
{
    NUM_SCOPE(scope);
    return interval_take(out, num_mul_long(a->lower, multiplier), num_mul_long(a->upper, multiplier));
}

/* An alternating arctangent series on a fixed integer grid, with its first omitted term enclosed. */
static bool arctangent_reciprocal(partition_interval_t *out, unsigned divisor, size_t bits)
{
    NUM_SCOPE(scope);
    number_t unit = number_shl_floor(NUM_ONE, (long)bits);
    partition_interval_t power = {0}, term = {0}, sum = {0};
    bool ok = interval_take(&power, num_clone(unit), num_clone(unit)) &&
              interval_divide_long(&power, &power, divisor) &&
              interval_take(&sum, num_new(), num_new());
    bool enclosed = false;
    for (size_t j = 0; ok && j <= bits + 32; ++j) {
        ok = number_work_step("Partition pi enclosure") &&
             interval_divide_long(&term, &power, (long)(2 * j + 1)) &&
             interval_add(&sum, &sum, &term, (j & 1) != 0);
        if (!ok) break;
        if (num_le(power.upper, NUM_TWO)) {
            ok = interval_take(out, num_sub(sum.lower, power.upper), num_add(sum.upper, power.upper));
            enclosed = ok;
            break;
        }
        ok = interval_divide_long(&power, &power, (long)divisor * divisor);
    }
    interval_clear(&power); interval_clear(&term); interval_clear(&sum);
    return ok && enclosed;
}

static bool pi_enclosure(partition_interval_t *out, size_t bits)
{
    partition_interval_t a = {0}, b = {0};
    bool ok = arctangent_reciprocal(&a, 5, bits) && arctangent_reciprocal(&b, 239, bits) &&
              interval_scale(&a, &a, 16) && interval_scale(&b, &b, 4) && interval_add(out, &a, &b, true);
    interval_clear(&a); interval_clear(&b);
    return ok;
}

/* Arguments are reflected into [0,pi/2]; alternating cosine tails are bounded by the last term. */
static bool cosine_enclosure(partition_interval_t *out, const partition_interval_t *argument, size_t bits)
{
    NUM_SCOPE(scope);
    number_t unit = number_shl_floor(NUM_ONE, (long)bits);
    partition_interval_t square = {0}, term = {0}, sum = {0};
    bool ok = interval_multiply(&square, argument, argument, bits) &&
              interval_take(&term, num_clone(unit), num_clone(unit)) &&
              interval_take(&sum, num_clone(unit), num_clone(unit));
    bool enclosed = false;
    for (size_t j = 1; ok && j <= bits + 32; ++j) {
        ok = number_work_step("Partition cosine enclosure") && interval_multiply(&term, &term, &square, bits) &&
             interval_divide_long(&term, &term, (long)(2 * j - 1) * (long)(2 * j)) &&
             interval_add(&sum, &sum, &term, (j & 1) != 0);
        if (ok && num_le(term.upper, NUM_TWO)) {
            ok = interval_take(out, num_sub(sum.lower, term.upper), num_add(sum.upper, term.upper));
            enclosed = ok;
            break;
        }
    }
    interval_clear(&square); interval_clear(&term); interval_clear(&sum);
    return ok && enclosed;
}

/* F(x)=sum_{j>=1} 2j*x^(2j)/(2j+1)! has positive terms and ratio x^2/(2j(2j+3)). */
static bool hyperbolic_enclosure(partition_interval_t *out, const partition_interval_t *argument, size_t bits)
{
    NUM_SCOPE(scope);
    number_t unit = number_shl_floor(NUM_ONE, (long)bits);
    partition_interval_t square = {0}, term = {0}, sum = {0};
    bool ok = interval_multiply(&square, argument, argument, bits) &&
              interval_divide_long(&term, &square, 3) && interval_copy_grid(&sum, &term, 0);
    bool enclosed = false;
    for (size_t j = 1; ok && j <= 8 * bits + 8192; ++j) {
        if (num_le(term.upper, NUM_TWO)) {
            NUM_SCOPE(tail_scope);
            number_t threshold = num_mul_long(unit, (long)j * (long)(2 * j + 3));
            if (num_le(square.upper, threshold)) {
                ok = interval_take(out, num_clone(sum.lower), num_add(sum.upper, num_mul_long(term.upper, 2)));
                enclosed = ok;
                break;
            }
        }
        ok = number_work_step("Partition hyperbolic enclosure") &&
             interval_multiply(&term, &term, &square, bits) &&
             interval_divide_long(&term, &term, (long)(2 * j) * (long)(2 * j + 3)) &&
             interval_add(&sum, &sum, &term, false);
    }
    interval_clear(&square); interval_clear(&term); interval_clear(&sum);
    return ok && enclosed;
}

/* The modular quadratic advances by 3*l+2; only its roots require a cosine evaluation. */
static bool coefficient_enclosure(partition_interval_t *out, const partition_interval_t *pi,
                                   unsigned long n, unsigned long k, size_t bits)
{
    NUM_SCOPE(scope);
    partition_interval_t argument = {0}, cosine = {0}, sum = {0};
    bool ok = interval_take(&sum, num_new(), num_new());
    unsigned long residue = n % k, target = residue ? k - residue : 0, pentagonal = 0, step = 2;
    for (unsigned long l = 0; ok && l < 2 * k; ++l) {
        if (!(l & 63)) ok = number_work_step("Partition coefficients");
        if (ok && pentagonal == target) {
            unsigned long numerator = 6 * l + 1;
            if (numerator > 6 * k) numerator = 12 * k - numerator;
            bool negative = (l & 1) != 0;
            if (numerator > 3 * k) { numerator = 6 * k - numerator; negative = !negative; }
            ok = interval_scale(&argument, pi, (long)numerator) &&
                 interval_divide_long(&argument, &argument, (long)(6 * k)) &&
                 cosine_enclosure(&cosine, &argument, bits) && interval_add(&sum, &sum, &cosine, negative);
        }
        pentagonal = (pentagonal + step) % k;
        step += 3;
    }
    if (ok) ok = interval_copy_grid(out, &sum, 0);
    interval_clear(&argument); interval_clear(&cosine); interval_clear(&sum);
    return ok;
}

static number_t partition_rademacher(unsigned long n, unsigned long root)
{
    NUM_SCOPE(scope);
    size_t bits = 5 * root + 96;
    unsigned long count = 3 * root < 256 ? 256 : 3 * root;
    partition_interval_t pi = {0}, mu = {0}, square_root = {0}, sum = {0};
    partition_interval_t local_pi = {0}, x = {0}, coefficient = {0}, function = {0}, term = {0};
    uint64_t input_word = n;
    number_t denominator = num_sub(num_mul_long(num_integer_from_words(&input_word, 1, false), 24), NUM_ONE);
    number_t radicand = number_shl_floor(denominator, (long)(2 * bits)), lower_root = {0}, remainder = {0};
    number_t result = {0};
    bool ok = num_is_valid(radicand) && !num_irootrem(radicand, 2, &lower_root, &remainder) &&
              interval_take(&square_root, num_clone(lower_root),
                            num_is_zero(remainder) ? num_clone(lower_root) : num_add_long(lower_root, 1)) &&
              pi_enclosure(&pi, bits) && interval_multiply(&mu, &pi, &square_root, bits) &&
              interval_divide_long(&mu, &mu, 6) && interval_take(&sum, num_new(), num_new());
    for (unsigned long k = 1; ok && k <= count; ++k) {
        size_t working = 5 * root / k + 96;
        ok = number_work_step("Partition series") && interval_copy_grid(&local_pi, &pi, (long)working - (long)bits) &&
             interval_copy_grid(&x, &mu, (long)working - (long)bits) && interval_divide_long(&x, &x, (long)k) &&
             coefficient_enclosure(&coefficient, &local_pi, n, k, working) &&
             hyperbolic_enclosure(&function, &x, working) &&
             interval_multiply(&term, &coefficient, &function, working) &&
             interval_copy_grid(&term, &term, (long)bits - (long)working) && interval_add(&sum, &sum, &term, false);
    }
    if (ok) {
        /* N>=3*ceil(sqrt(n))>mu and N>=256 prove 2/sqrt(N)<=1/8. */
        number_t tail = number_shl_floor(NUM_ONE, (long)bits - 3);
        ok = interval_scale(&sum, &sum, 4) && interval_divide(&sum, &sum, denominator) &&
             interval_take(&sum, num_sub(sum.lower, tail), num_add(sum.upper, tail));
        if (ok) {
            number_t lower = ceiling_shift(sum.lower, (long)bits), upper = number_shr_floor(sum.upper, (long)bits);
            if (num_is_valid(lower) && num_eq(lower, upper) && number_work_poll())
                result = num_clone(lower);
            else if (number_work_poll())
                errno = ERANGE;
        }
    }
    interval_clear(&pi); interval_clear(&mu); interval_clear(&square_root); interval_clear(&sum);
    interval_clear(&local_pi); interval_clear(&x); interval_clear(&coefficient); interval_clear(&function);
    interval_clear(&term);
    return number_scope_result(&scope, result);
}

/* Publish an exact count only after completing the recurrence or certifying the complete series enclosure. */
number_t num_partition(const number_t number)
{
    if (!number_work_poll()) return (number_t){0};
    if (!num_integer_storage(number)) { errno = EDOM; return (number_t){0}; }
    if (num_sign(number) < 0) return num_new();
    unsigned long n;
    if (!num_to_ulong(number, &n)) { errno = EOVERFLOW; return (number_t){0}; }
    if (n < 4096) return numz_partition(n);
    unsigned long root = numz_isqrt_pair(n, 0);
    root += root * root != n;
    if (root > (unsigned long)(LONG_MAX - 8192) / 40) { errno = EOVERFLOW; return (number_t){0}; }
    return partition_rademacher(n, root);
}
