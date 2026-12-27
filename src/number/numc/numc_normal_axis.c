/**
 * @file numc_normal_axis.c
 * @brief Enclosed Gaussian continuation from a real anchor using a scalar Hermite recurrence.
 *
 * The real forward error work shares its exponential with the transverse derivative. Integrating
 * exp(t*t/2-i*a*t) along the imaginary segment keeps the correction at its natural small scale.
 * A two-term real recurrence and directly indexed phase policy avoid Cartesian series products.
 * Cauchy circles bound the omitted integral; independent component radii decide final rounding in
 * the owning coordinator. No external numerical backend or public intermediate supplies digits.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"

static long double native_magnitude(const numf_view_t *view)
{
    long double value = view->words[view->count - 1];
    if (view->count > 1)
        value += ldexpl((long double)view->words[view->count - 2], -64);
    return ldexpl(value, (int)(view->scale + 64 * (view->count - 1)));
}

static __int128 larger(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static int plan(const numf_t *real, const numf_t *imaginary, const numf_t *phase, const numf_t *square,
                  size_t working, unsigned *radix, unsigned *bound, unsigned *terms)
{
    numf_view_t a, b, ab, bb;
    if (!numf_borrow(real, &a) || !numf_borrow(imaginary, &b) ||
        !numf_borrow(phase, &ab) || !numf_borrow(square, &bb))
        return -1;
    if (!a.count || !b.count)
        return 0;
    __int128 a_top = numf_top(real), b_top = numf_top(imaginary), phase_top = numf_top(phase);
    bool sixteen = a.count == 1 && a.words[0] == 1 && a.scale == 4;
    bool half = b.count == 1 && b.words[0] == 1 && b.scale == -1;
    bool four = ab.count == 1 && ab.words[0] == 1 && ab.scale == 2;
    if ((a_top > 4 && !sixteen) || (b_top > -1 && !half) || (phase_top > 2 && !four))
        return 0;
    *radix = 3;
    if (b_top < -8 && phase_top < -8) {
        __int128 available = -larger(b_top, phase_top) - 2;
        *radix = available < 32 ? (unsigned)available : 32;
        /* Both |ab|*R and |b|*R are below1/2, so exp(|ab|*R+|b|^2*R^2/2)<2. */
        *bound = 2;
    } else {
        if (a_top < 3 || working > 1024)
            return 0;
        long double ceiling = 8 * native_magnitude(&ab) + 32 * native_magnitude(&bb);
        /* exp(h)<2^(1.5*h); four spare powers exceed all bounded native planning error. */
        *bound = (unsigned)(1.5L * ceiling) + 4;
    }
    *terms = (unsigned)((working + *bound + 16 + *radix - 1) / *radix);
    return *terms < 100000 ? 1 : 0;
}

/* Original-source captures and separate radii avoid resolving a tiny imaginary answer at unit scale. */
int numc_normal_axis_work(const numf_t *real, const numf_t *imaginary,
                                      const numf_t *transformed_real, const numf_t *root_half,
                                      size_t working, size_t target, numf_t **result, __int128 *errors)
{
    if (!real || !imaginary || !transformed_real || !root_half || !result || !errors || target >= working) {
        errno = EINVAL;
        return -1;
    }
    numf_t *values[12] = {numf_binary(real, imaginary, NUMF_MULTIPLY, working),
                            numf_binary(imaginary, imaginary, NUMF_MULTIPLY, working)};
    numf_t *sums[2] = {0}, *answer[2] = {0};
    unsigned radix, bound, terms;
    int status = values[0] && values[1] ? plan(real, imaginary, values[0], values[1], working,
                                                &radix, &bound, &terms) : -1;
    if (status <= 0)
        goto finish;
    status = -1;
    values[2] = numf_small(1, working);
    values[3] = numf_with_precision(values[0], working);
    sums[0] = numf_small(1, working);
    sums[1] = numf_scaled(values[0], -1, true, working);
    if (!values[2] || !values[3] || !sums[0] || !sums[1])
        goto finish;
    static const struct { unsigned component; bool subtract; } phase[4] = {
        [0] = {0, false},
        [1] = {1, true },
        [2] = {0, true },
        [3] = {1, false}
    };
    for (unsigned n = 2; n <= terms; ++n) {
        values[4] = numf_binary(values[0], values[3], NUMF_MULTIPLY, working);
        values[5] = numf_binary(values[1], values[2], NUMF_MULTIPLY, working);
        values[6] = values[4] && values[5] ? numf_binary(values[4], values[5], NUMF_SUBTRACT, working) : NULL;
        bool ok = values[6] && numf_replace(values + 6,
            numf_with_long(values[6], n, NUMF_DIVIDE, working));
        if (ok) {
            values[7] = numf_with_long(values[6], n + 1, NUMF_DIVIDE, working);
            unsigned component = phase[n & 3].component;
            ok = values[7] && numf_replace(sums + component, numf_binary(sums[component], values[7],
                phase[n & 3].subtract ? NUMF_SUBTRACT : NUMF_ADD, working));
        }
        if (!ok)
            goto finish;
        numf_clear(values + 4, 2);
        numf_free(values[7]);
        values[7] = NULL;
        numf_free(values[2]);
        values[2] = values[3];
        values[3] = values[6];
        values[6] = NULL;
    }
    __int128 base_error;
    values[8] = numf_error_slope_work(transformed_real, true, working, target, &base_error, values + 9);
    if (!values[8] || !values[9])
        goto finish;
    values[10] = numf_binary(values[9], imaginary, NUMF_MULTIPLY, working);
    values[11] = values[10] ? numf_binary(values[10], root_half, NUMF_MULTIPLY, working) : NULL;
    if (!values[11] || !numf_replace(values + 11, numf_take_scaled(values + 11, 0, true)))
        goto finish;
    answer[0] = numf_binary(values[11], sums[1], NUMF_MULTIPLY, working);
    answer[1] = numf_binary(values[11], sums[0], NUMF_MULTIPLY, working);
    if (!answer[0] || !answer[1] || !numf_replace(answer, numf_take_scaled(answer, 0, true)) ||
        !numf_replace(answer, numf_binary(values[8], answer[0], NUMF_ADD, working)))
        goto finish;
    /* The bounded recurrence's finite fundamental solution is below exp(5). Source capture,
     * slope/normaliser work and N^2 arithmetic losses fit32+2*ceil(log2(N+1)) guard powers.
     * Cauchy's circle contributes a separate absolute tail, without comparing cancelled iterates. */
    unsigned logarithm = 32u - (unsigned)__builtin_clz(terms + 1);
    __int128 peak = numf_top(values[11]);
    __int128 arithmetic = peak - working + 32 + 2 * logarithm;
    __int128 truncation = peak + bound - (__int128)radix * (terms + 1) + 2;
    __int128 correction = larger(arithmetic, truncation) + 1;
    errors[0] = larger(base_error, correction) + 1;
    errors[1] = correction;
    result[0] = answer[0];
    result[1] = answer[1];
    answer[0] = answer[1] = NULL;
    status = 1;
finish:
    numf_clear(answer, 2);
    numf_clear(sums, 2);
    numf_clear(values, 12);
    return status;
}
