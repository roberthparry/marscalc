/**
 * @file numc_zeta.c
 * @brief Guarded Cartesian zeta and analytic slope over private finite work pairs.
 *
 * Prime-indexed Dirichlet powers share native elementary work. Scaled Euler--Maclaurin products advance
 * the value and requested derivative together; value-only requests omit differentiated state. Binary
 * magnitude majorants bound the requested omitted tails without
 * evaluating square roots for convergence tests. The public coordinator captures original endpoint
 * distances and retains its successive-precision agreement policy; no reference engine supplies digits.
 * Private real work omits its known zero imaginary coordinate until final publication. Real and
 * Cartesian inputs therefore share one recurrence without redundant zero arithmetic or owners.
 * Cached owners are released during late module teardown, after ordinary finalisers finish.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stddef.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_ZETA_INTERNAL_ACCESS
#include "number_zeta.h"
#define MARS_NUMC_ZETA_INTERNAL_ACCESS
#include "numc_zeta.h"
#define MARS_NUMC_DIRICHLET_INTERNAL_ACCESS
#include "numc_dirichlet.h"

typedef struct {
    numc_zeta_pair_t power;
} zeta_term_t;

typedef struct {
    zeta_term_t *terms;
    size_t capacity;
    size_t used;
} zeta_cache_t;

typedef struct {
    int64_t real;
    int64_t imaginary;
    uint64_t denominator;
} zeta_grid_t;

typedef struct {
    const numf_t *const *source;
    const numf_t *const *offset;
    const numf_t *shift;
    bool value_only;
    size_t working;
    size_t pole_working;
    zeta_cache_t *cache;
    numc_zeta_pair_t value;
    numc_zeta_pair_t slope;
} zeta_request_t;

void numc_zeta_pair_clear(numc_zeta_pair_t *value)
{
    numf_clear(value->part, 2);
}

static bool valid(const numc_zeta_pair_t *value)
{
    return value->part[0] != NULL;
}

/* An absent imaginary coordinate denotes an exact zero, never a failed required allocation. */
static numc_zeta_pair_t pair(numf_t *real, numf_t *imaginary, bool imaginary_required)
{
    if (real && (!imaginary_required || imaginary)) {
        if (imaginary && numf_top(imaginary) == INT64_MIN) { numf_free(imaginary); imaginary = NULL; }
        return (numc_zeta_pair_t){{real, imaginary}};
    }
    numf_free(real); numf_free(imaginary);
    return (numc_zeta_pair_t){0};
}

static bool replace(numc_zeta_pair_t *value, numc_zeta_pair_t next)
{
    if (!valid(&next)) { numc_zeta_pair_clear(&next); return false; }
    numc_zeta_pair_clear(value);
    *value = next;
    return true;
}

numc_zeta_pair_t numc_zeta_pair_small(long value, size_t working)
{
    return pair(numf_small(value, working), NULL, false);
}

numc_zeta_pair_t numc_zeta_pair_binary(const numc_zeta_pair_t *a, const numc_zeta_pair_t *b,
                           numf_operation_t operation, size_t working)
{
    numf_t *real = numf_binary(a->part[0], b->part[0], operation, working), *imaginary = NULL;
    if (a->part[1] && b->part[1]) imaginary = numf_binary(a->part[1], b->part[1], operation, working);
    else if (a->part[1]) imaginary = numf_with_precision(a->part[1], working);
    else if (b->part[1]) imaginary = numf_scaled(b->part[1], 0, operation == NUMF_SUBTRACT, working);
    return pair(real, imaginary, a->part[1] || b->part[1]);
}

numc_zeta_pair_t numc_zeta_pair_scale(const numc_zeta_pair_t *value, const numf_t *factor, size_t working)
{
    return pair(numf_binary(value->part[0], factor, NUMF_MULTIPLY, working),
        value->part[1] ? numf_binary(value->part[1], factor, NUMF_MULTIPLY, working) : NULL, value->part[1] != NULL);
}

numc_zeta_pair_t numc_zeta_pair_product(const numc_zeta_pair_t *a, const numc_zeta_pair_t *b, size_t working)
{
    if (!a->part[1]) return numc_zeta_pair_scale(b, a->part[0], working);
    if (!b->part[1]) return numc_zeta_pair_scale(a, b->part[0], working);
    numc_zeta_pair_t result = {0};
    const numf_t *left[] = {a->part[0], a->part[1]}, *right[] = {b->part[0], b->part[1]};
    if (!numc_product_work_parts(left, right, working, result.part)) { numc_zeta_pair_clear(&result); return result; }
    return pair(result.part[0], result.part[1], true);
}

numc_zeta_pair_t numc_zeta_pair_quotient(const numc_zeta_pair_t *a, const numc_zeta_pair_t *b, size_t working)
{
    if (!b->part[1]) return pair(numf_binary(a->part[0], b->part[0], NUMF_DIVIDE, working),
        a->part[1] ? numf_binary(a->part[1], b->part[0], NUMF_DIVIDE, working) : NULL, a->part[1] != NULL);
    numc_zeta_pair_t result = {0};
    numf_t *zero = a->part[1] ? NULL : numf_small(0, working);
    if (!a->part[1] && !zero) return result;
    const numf_t *left[] = {a->part[0], a->part[1] ? a->part[1] : zero};
    const numf_t *right[] = {b->part[0], b->part[1]};
    bool ok = numc_quotient_work_parts(left, right, working, result.part);
    numf_free(zero);
    if (!ok) { numc_zeta_pair_clear(&result); return result; }
    return pair(result.part[0], result.part[1], true);
}

static numc_zeta_pair_t shift(const numc_zeta_pair_t *value, long amount, size_t working)
{
    return pair(numf_with_long(value->part[0], amount, NUMF_ADD, working),
        value->part[1] ? numf_with_precision(value->part[1], working) : NULL, value->part[1] != NULL);
}

/* Share the existing real-integer shift without changing its hot internal callers. */
numc_zeta_pair_t numc_zeta_pair_shift(const numc_zeta_pair_t *value, long amount, size_t working)
{
    return shift(value, amount, working);
}

/* Anonymous snapshots retain complete ordinary sources and explicit named regeneration boundaries. */
numc_zeta_pair_t numc_zeta_pair_capture(const numr_t *const sources[2], size_t working)
{
    numc_zeta_pair_t result = {0};
    if (!sources || !sources[0] || !sources[1]) { errno = EINVAL; return result; }
    for (unsigned c = 0; c < 2; ++c) {
        numf_t *owned = NULL;
        const numf_t *source = numr_float_operand(sources[c], working + 32, &owned);
        numf_view_t view;
        bool captured = source && numf_borrow(source, &view);
        if (captured && (!c || view.count))
            result.part[c] = numf_from_words(view.words, view.count, view.scale, view.negative, working);
        bool ok = captured && ((c && !view.count) || result.part[c]);
        numf_free(owned);
        if (!ok) { numc_zeta_pair_clear(&result); return (numc_zeta_pair_t){0}; }
    }
    return result;
}

numc_zeta_pair_t numc_zeta_pair_with_long(const numc_zeta_pair_t *value, long factor, numf_operation_t operation, size_t working)
{
    return pair(numf_with_long(value->part[0], factor, operation, working), value->part[1] ?
        numf_with_long(value->part[1], factor, operation, working) : NULL, value->part[1] != NULL);
}

static bool add_real(numc_zeta_pair_t *value, const numf_t *amount, size_t working)
{
    return numf_replace(value->part, numf_binary(value->part[0], amount, NUMF_ADD, working));
}

static bool word_grid(const numf_view_t *real, const numf_view_t *imaginary, zeta_grid_t *grid)
{
    if (!imaginary->count || real->count > 1 || imaginary->count > 1) return false;
    const numf_view_t *parts[] = {real, imaginary};
    int64_t lowest = imaginary->scale < 0 ? imaginary->scale : 0;
    if (real->count && real->scale < lowest) lowest = real->scale;
    if (lowest < -48) return false;
    int64_t coordinates[2] = {0};
    for (unsigned part = 0; part < 2; ++part) {
        if (!parts[part]->count) continue;
        int64_t shift = parts[part]->scale - lowest;
        if (shift < 0 || shift >= 64) return false;
        unsigned __int128 magnitude = (unsigned __int128)parts[part]->words[0] << shift;
        if (magnitude > INT64_MAX) return false;
        coordinates[part] = parts[part]->negative ? -(int64_t)magnitude : (int64_t)magnitude;
    }
    *grid = (zeta_grid_t){coordinates[0], coordinates[1], UINT64_C(1) << -lowest};
    return true;
}

static bool word_sized(__int128 numerator)
{
    return (unsigned __int128)(numerator < 0 ? -numerator : numerator) <= UINT64_MAX;
}

static numf_t *signed_ratio(__int128 numerator, unsigned __int128 denominator, size_t working)
{
    unsigned __int128 magnitude = (unsigned __int128)(numerator < 0 ? -numerator : numerator);
    if (denominator <= UINT64_MAX && magnitude <= UINT64_MAX)
        return numf_scaled_take(numf_word_quotient((uint64_t)magnitude, (uint64_t)denominator, working),
                                0, numerator < 0);
    uint64_t upper[] = {(uint64_t)magnitude, (uint64_t)(magnitude >> 64)};
    uint64_t lower[] = {(uint64_t)denominator, (uint64_t)(denominator >> 64)};
    numf_t *a = numf_from_words(upper, upper[1] ? 2 : upper[0] != 0, 0, numerator < 0, working);
    numf_t *b = numf_from_words(lower, lower[1] ? 2 : lower[0] != 0, 0, false, working);
    numf_t *result = a && b ? numf_binary(a, b, NUMF_DIVIDE, working) : NULL;
    numf_free(a); numf_free(b);
    return result;
}

/* The admitted rectangle, denominator<=2^48 and degree<=16384 keep coordinates signed64 and norms signed128. */
static numc_zeta_pair_t grid_inverse(const zeta_grid_t *grid, unsigned degree, size_t working)
{
    int64_t real = grid->real + (int64_t)degree * (int64_t)grid->denominator, imaginary = grid->imaginary;
    unsigned __int128 norm = (__int128)real * real + (__int128)imaginary * imaginary;
    return pair(signed_ratio((__int128)real * grid->denominator, norm, working),
        signed_ratio(-(__int128)imaginary * grid->denominator, norm, working), true);
}

/* Combine adjacent reciprocal factors before division whenever their exact common denominator fits.
 * This advances dlog(A_k)/ds with two word quotients instead of two wide Cartesian products. */
static numc_zeta_pair_t grid_increment(const zeta_grid_t *grid, unsigned order, size_t working)
{
    int64_t a = grid->real + (int64_t)(2 * order - 1) * (int64_t)grid->denominator;
    int64_t b = a + (int64_t)grid->denominator, y = grid->imaginary;
    unsigned __int128 first = (__int128)a * a + (__int128)y * y;
    unsigned __int128 second = (__int128)b * b + (__int128)y * y;
    if (first <= UINT64_MAX && second <= UINT64_MAX) {
        unsigned __int128 denominator = first * second;
        if (denominator <= UINT64_MAX) {
            /* A word-sized product bounds these combined numerators well inside signed128. */
            __int128 real = (__int128)grid->denominator * ((__int128)a * (uint64_t)second +
                                                          (__int128)b * (uint64_t)first);
            __int128 imaginary = -(__int128)grid->denominator * y * ((__int128)first + second);
            if (word_sized(real) && word_sized(imaginary))
                return pair(signed_ratio(real, denominator, working), signed_ratio(imaginary, denominator, working), true);
        }
    }
    numc_zeta_pair_t left = grid_inverse(grid, 2 * order - 1, working), right = grid_inverse(grid, 2 * order, working);
    numc_zeta_pair_t result = valid(&left) && valid(&right) ?
        numc_zeta_pair_binary(&left, &right, NUMF_ADD, working) : (numc_zeta_pair_t){0};
    numc_zeta_pair_clear(&left); numc_zeta_pair_clear(&right);
    return result;
}

/* Canonical local coefficient views keep exact word factors out of finite-owner allocation. */
static numf_view_t grid_integer(__int128 value, uint64_t words[2])
{
    unsigned __int128 magnitude = (unsigned __int128)(value < 0 ? -value : value);
    unsigned zeros = (uint64_t)magnitude ? (unsigned)__builtin_ctzll((uint64_t)magnitude) :
                     magnitude ? 64 + (unsigned)__builtin_ctzll((uint64_t)(magnitude >> 64)) : 0;
    magnitude >>= zeros;
    words[0] = (uint64_t)magnitude; words[1] = (uint64_t)(magnitude >> 64);
    return (numf_view_t){.words = words, .count = words[1] ? 2 : words[0] != 0, .precision = 128,
                         .scale = zeros, .negative = value < 0};
}

/* Q_k=(s+2k-1)(s+2k)/N^2 has two exact at-most128-bit numerators. Fuse each numerator,
 * apply the exact dyadic denominator by binary scaling, then divide by the word N^2.
 * With -64<=Re(s)<=4096, |Im(s)|<=1024, d<=2^48, N<=6000 and k<=8192, coordinates
 * fit signed64 and their quadratic coefficients fit signed128. Full work and wider checks remain. */
static numc_zeta_pair_t grid_product(const numc_zeta_pair_t *source, const zeta_grid_t *grid,
                               unsigned order, unsigned endpoint, size_t working)
{
    int64_t d = (int64_t)grid->denominator;
    int64_t x = grid->real + (int64_t)(2 * order - 1) * d, y = grid->imaginary;
    __int128 real = (__int128)x * (x + d) - (__int128)y * y;
    __int128 imaginary = (__int128)y * (2 * (__int128)x + d);
    uint64_t words[4];
    numf_view_t factors[] = {grid_integer(real, words), grid_integer(imaginary, words + 2)};
    numf_view_t a, b = {.precision = working};
    if (!numf_borrow(source->part[0], &a) ||
        (source->part[1] && !numf_borrow(source->part[1], &b))) return (numc_zeta_pair_t){0};
    numc_zeta_pair_t result = pair(numf_product_sum_views(&a, factors, &b, factors + 1, true, working),
                              numf_product_sum_views(&a, factors + 1, &b, factors, false, working), true);
    for (unsigned part = 0; valid(&result) && part < 2; ++part) {
        if (!result.part[part]) continue;
        result.part[part] = numf_scaled_take(result.part[part],
            -2 * (int64_t)__builtin_ctzll(grid->denominator), false);
        if (!numf_replace(result.part + part,
            numf_with_long(result.part[part], (long)endpoint * endpoint, NUMF_DIVIDE, working))) {
            numc_zeta_pair_clear(&result);
            break;
        }
    }
    return result;
}

static bool word_power(unsigned base, unsigned exponent, uint64_t *result)
{
    uint64_t value = 1, factor = base;
    while (exponent) {
        if ((exponent & 1u) && __builtin_mul_overflow(value, factor, &value)) return false;
        exponent >>= 1;
        if (exponent && __builtin_mul_overflow(factor, factor, &factor)) return false;
    }
    *result = value;
    return true;
}

/* Positive integer bases need no logarithm/exponential round trip for an integral exponent. */
static numc_zeta_pair_t integer_power(unsigned base, int exponent, size_t working)
{
    unsigned remaining = exponent < 0 ? (unsigned)-exponent : (unsigned)exponent;
    uint64_t word;
    numf_t *factor = NULL, *value = NULL;
    if (word_power(base, remaining, &word)) {
        if (exponent > 0) return pair(numf_word_quotient(1, word, working), NULL, false);
        value = numf_from_words(&word, 1, 0, false, working);
        if (!value) return (numc_zeta_pair_t){0};
        goto reciprocal;
    }
    factor = numf_small(base, working);
    while (factor && remaining) {
        if (remaining & 1u) {
            numf_t *next = value ? numf_binary(value, factor, NUMF_MULTIPLY, working) :
                                  numf_with_precision(factor, working);
            if (!numf_replace(&value, next)) goto failure;
        }
        remaining >>= 1;
        if (remaining && !numf_replace(&factor, numf_binary(factor, factor, NUMF_MULTIPLY, working))) goto failure;
    }
    if (!factor || !value) goto failure;
    numf_free(factor);
    factor = NULL;
reciprocal:
    if (exponent > 0) {
        factor = numf_small(1, working);
        if (!factor || !numf_replace(&value, numf_binary(factor, value, NUMF_DIVIDE, working))) goto failure;
    }
    numf_free(factor);
    return pair(value, NULL, false);
failure:
    numf_free(factor); numf_free(value);
    return (numc_zeta_pair_t){0};
}

static bool integral_source(const numc_zeta_pair_t *source, int *exponent)
{
    numf_view_t real;
    if (source->part[1] || !numf_borrow(source->part[0], &real) ||
        (real.count && real.scale < 0) || numf_top(source->part[0]) > 7) return false;
    *exponent = (int)numf_to_double(source->part[0]);
    return true;
}

static numc_zeta_pair_t power(const numc_zeta_pair_t *source, unsigned base, const numf_t *logarithm, size_t working)
{
    numf_view_t real;
    if (!numf_borrow(source->part[0], &real)) return (numc_zeta_pair_t){0};
    if (source->part[1]) {
        /* Positive bases separate n^-Re(s) from their phase. The scalar magnitude can
         * retain its integer/square-root route without an exponential of a rounded log. */
        numc_zeta_pair_t real_source = {{source->part[0], NULL}}, magnitude = {0}, result = {0};
        if (real.count) magnitude = power(&real_source, base, logarithm, working);
        numf_t *angle = numf_binary(source->part[1], logarithm, NUMF_MULTIPLY, working), *sine = NULL, *cosine = NULL;
        angle = numf_scaled_take(angle, 0, true);
        if (angle && (!real.count || valid(&magnitude)) && numf_sincos_work(angle, working, &sine, &cosine)) {
            if (!real.count) { result = pair(cosine, sine, true); cosine = NULL; sine = NULL; }
            else result = pair(numf_binary(magnitude.part[0], cosine, NUMF_MULTIPLY, working),
                               numf_binary(magnitude.part[0], sine, NUMF_MULTIPLY, working), true);
        }
        numf_free(angle); numf_free(sine); numf_free(cosine); numc_zeta_pair_clear(&magnitude);
        return result;
    }
    int exponent;
    if (integral_source(source, &exponent)) return integer_power(base, exponent, working);
    if (real.count == 1 && real.words[0] <= 127 && real.scale < 0 &&
        (real.scale == -1 || (working < 2048 && real.scale >= -3 && real.words[0] <= 7))) {
        /* One square root or a short tiny-numerator chain beats a wider exponential. */
        numc_zeta_pair_t result = integer_power(base, -(int)real.words[0], working);
        for (int64_t i = 0; valid(&result) && i < -real.scale; ++i) {
            if (!numf_replace(result.part, numf_sqrt(result.part[0], working))) { numc_zeta_pair_clear(&result); return result; }
        }
        if (valid(&result) && !real.negative) {
            numf_t *one = numf_small(1, working);
            bool ok = one && numf_replace(result.part, numf_binary(one, result.part[0], NUMF_DIVIDE, working));
            numf_free(one);
            if (!ok) numc_zeta_pair_clear(&result);
        }
        return result;
    }
    /* n^-s = n^-k exp(-(s-k) log(n)). A nearby real integer leaves small real
     * exponentials near poles and removes them altogether on integer vertical lines. */
    int centre = (int)round(numf_to_double(source->part[0]));
    numc_zeta_pair_t residual = centre ? shift(source, -centre, working) : (numc_zeta_pair_t){0};
    if (centre && !valid(&residual)) return residual;
    numc_zeta_pair_t argument = numc_zeta_pair_scale(centre ? &residual : source, logarithm, working), result = {0};
    numc_zeta_pair_clear(&residual);
    for (unsigned part = 0; part < 2; ++part)
        if (argument.part[part]) argument.part[part] = numf_scaled_take(argument.part[part], 0, true);
    if (valid(&argument)) result = pair(numf_eval_work(NUMF_EXP, argument.part[0], working), NULL, false);
    numc_zeta_pair_clear(&argument);
    if (centre && valid(&result)) {
        numc_zeta_pair_t factor = integer_power(base, centre, working);
        if (!valid(&factor) || !replace(&result, numc_zeta_pair_scale(&result, factor.part[0], working)))
            numc_zeta_pair_clear(&result);
        numc_zeta_pair_clear(&factor);
    }
    return result;
}

/* Shifted zeta and Lerch coefficients share both integer and principal Cartesian powers. */
numc_zeta_pair_t numc_dirichlet_power(const numc_zeta_pair_t *source, const numc_zeta_pair_t *base,
                                      const numc_zeta_pair_t *logarithm, size_t working)
{
    int exponent;
    if (integral_source(source, &exponent)) {
        numc_zeta_pair_t value = {0};
        uint64_t degree = exponent < 0 ? 0u - (uint64_t)exponent : (uint64_t)exponent;
        if (!base->part[1]) value.part[0] = numf_integer_power_work(base->part[0], degree, working);
        else {
            value = numc_zeta_pair_small(1, working);
            numc_zeta_pair_t factor = numc_zeta_pair_with_long(base, 1, NUMF_MULTIPLY, working);
            if (degree && !valid(&factor)) numc_zeta_pair_clear(&value);
            for (; degree && valid(&value) && valid(&factor); degree >>= 1) {
                if ((degree & 1) && !replace(&value, numc_zeta_pair_product(&value, &factor, working))) break;
                if (degree > 1 && !replace(&factor, numc_zeta_pair_product(&factor, &factor, working))) {
                    numc_zeta_pair_clear(&value); break;
                }
            }
            numc_zeta_pair_clear(&factor);
        }
        if (exponent > 0 && valid(&value)) {
            numf_t *one = numf_small(1, working), *zero = value.part[1] ? numf_small(0, working) : NULL;
            numc_zeta_pair_t quotient = {0};
            if (one && (!value.part[1] || zero)) {
                if (!value.part[1]) quotient.part[0] = numf_binary(one, value.part[0], NUMF_DIVIDE, working);
                else {
                    const numf_t *numerator[2] = {one, zero}, *denominator[2] = {value.part[0], value.part[1]};
                    numc_quotient_work_parts(numerator, denominator, working, quotient.part);
                }
            }
            numf_free(one); numf_free(zero); numc_zeta_pair_clear(&value); value = quotient;
        }
        return value;
    }
    numc_zeta_pair_t owned_log = {0};
    if (!logarithm) {
        if (!base->part[1]) owned_log.part[0] = numf_eval_work(NUMF_LOG, base->part[0], working + 32);
        else numc_elementary_work_parts(base->part[0], base->part[1], NUMF_LOG, working + 32,
                                        owned_log.part, owned_log.part + 1);
        logarithm = &owned_log;
    }
    numc_zeta_pair_t argument = valid(logarithm) ?
        numc_zeta_pair_product(source, logarithm, working) : (numc_zeta_pair_t){0}, result = {0};
    for (unsigned c = 0; c < 2; ++c)
        if (argument.part[c]) argument.part[c] = numf_scaled_take(argument.part[c], 0, true);
    if (valid(&argument)) {
        if (!argument.part[1]) result = pair(numf_eval_work(NUMF_EXP, argument.part[0], working), NULL, false);
        else {
            bool ok = numc_elementary_work_parts(argument.part[0], argument.part[1], NUMF_EXP,
                                                 working, result.part, result.part + 1);
            if (!ok) numc_zeta_pair_clear(&result);
        }
    }
    numc_zeta_pair_clear(&argument); numc_zeta_pair_clear(&owned_log);
    return result;
}

static numc_zeta_pair_t shifted_power(const numc_zeta_pair_t *source, const numf_t *base,
                                       const numf_t *logarithm, size_t working)
{
    const numc_zeta_pair_t point = {{(numf_t *)base, NULL}}, known_log = {{(numf_t *)logarithm, NULL}};
    return numc_dirichlet_power(source, &point, &known_log, working);
}

struct _numc_dirichlet_t {
    _Atomic unsigned references;
    size_t working;
    unsigned count;
    numf_t *key[4];
    numf_t *last_logarithm;
    numc_zeta_pair_t *powers, *slopes;
};

/* Two precision buckets with two source ways retain at most sixteen MiB of term significands. Active callers
 * retain a reference independently, so changing inputs never invalidates borrowed terms. Complete
 * Hurwitz values and finite sums are deliberately recomputed rather than memoised. */
static numc_dirichlet_t *shifted_banks[2][2];
static unsigned shifted_next[2];
static pthread_mutex_t shifted_lock = PTHREAD_MUTEX_INITIALIZER;

void numc_dirichlet_release(numc_dirichlet_t *bank)
{
    if (!bank || atomic_fetch_sub_explicit(&bank->references, 1, memory_order_acq_rel) != 1) return;
    for (unsigned k = 0; k < bank->count; ++k) { numc_zeta_pair_clear(bank->powers + k); numc_zeta_pair_clear(bank->slopes + k); }
    numf_clear(bank->key, 4); numf_free(bank->last_logarithm);
    free(bank->powers); free(bank->slopes); free(bank);
}

static bool shifted_same(const numc_dirichlet_t *bank, const numc_zeta_pair_t *source,
                          const numc_zeta_pair_t *point, unsigned count, size_t working)
{
    return bank && bank->working == working && bank->count >= count &&
           !numf_order(bank->key[0], source->part[0]) &&
           ((!bank->key[1] && !source->part[1]) || (bank->key[1] && source->part[1] &&
             !numf_order(bank->key[1], source->part[1]))) && !numf_order(bank->key[2], point->part[0]) &&
           ((!bank->key[3] && !point->part[1]) || (bank->key[3] && point->part[1] &&
             !numf_order(bank->key[3], point->part[1])));
}

static bool pair_escape(numc_zeta_pair_t *value)
{
    return numf_escape(value->part) && (!value->part[1] || numf_escape(value->part + 1));
}

static numc_dirichlet_t *shifted_create(const numc_zeta_pair_t *source, const numc_zeta_pair_t *shift,
                                       unsigned count, size_t working)
{
    numc_dirichlet_t *bank = calloc(1, sizeof(*bank));
    if (!bank) return NULL;
    atomic_init(&bank->references, 1);
    bank->working = working;
    bank->powers = calloc(count, sizeof(*bank->powers));
    bank->slopes = calloc(count, sizeof(*bank->slopes));
    bank->key[0] = numf_with_precision(source->part[0], numf_precision(source->part[0]));
    if (source->part[1]) bank->key[1] = numf_with_precision(source->part[1], numf_precision(source->part[1]));
    bank->key[2] = numf_with_precision(shift->part[0], numf_precision(shift->part[0]));
    if (shift->part[1]) bank->key[3] = numf_with_precision(shift->part[1], numf_precision(shift->part[1]));
    bool ok = bank->powers && bank->slopes && bank->key[0] && bank->key[2] &&
              (!source->part[1] || bank->key[1]) && (!shift->part[1] || bank->key[3]);
    for (unsigned c = 0; ok && c < 4; ++c) if (bank->key[c]) ok = numf_escape(bank->key + c);
    for (unsigned k = 0; ok && k < count; ++k) {
        numc_zeta_pair_t base = pair(numf_with_long(shift->part[0], k, NUMF_ADD, working + 32),
            shift->part[1] ? numf_with_precision(shift->part[1], working + 32) : NULL,
            shift->part[1] != NULL), logarithm = {0};
        if (valid(&base)) {
            if (!base.part[1]) logarithm.part[0] = numf_eval_work(NUMF_LOG, base.part[0], working + 32);
            else numc_elementary_work_parts(base.part[0], base.part[1], NUMF_LOG, working + 32,
                                            logarithm.part, logarithm.part + 1);
        }
        bank->count = k + 1;
        if (valid(&logarithm)) bank->powers[k] = numc_dirichlet_power(source, &base, &logarithm, working);
        if (valid(bank->powers + k)) bank->slopes[k] = numc_zeta_pair_product(bank->powers + k, &logarithm, working);
        ok = valid(bank->powers + k) && valid(bank->slopes + k) &&
             pair_escape(bank->powers + k) && pair_escape(bank->slopes + k);
        if (ok && k + 1 == count) {
            bank->last_logarithm = logarithm.part[0]; logarithm.part[0] = NULL;
            ok = numf_escape(&bank->last_logarithm);
        }
        numc_zeta_pair_clear(&base); numc_zeta_pair_clear(&logarithm);
    }
    if (!ok) { numc_dirichlet_release(bank); return NULL; }
    return bank;
}

/* Only two source ways are inspected within the directly indexed precision bucket. */
static unsigned shifted_match(unsigned slot, const numc_zeta_pair_t *source, const numc_zeta_pair_t *shift,
                                unsigned count, size_t working)
{
    for (unsigned way = 0; way < 2; ++way)
        if (shifted_same(shifted_banks[slot][way], source, shift, count, working)) return way;
    return 2;
}

/* Share immutable coefficients, never a complete Hurwitz or Lerch result. */
numc_dirichlet_t *numc_dirichlet_acquire(const numc_zeta_pair_t *source, const numc_zeta_pair_t *shift,
                                         unsigned count, size_t working)
{
    if (!source || !shift || !count || !valid(source) || !valid(shift)) { errno = EINVAL; return NULL; }
    if (count > 4096 || working > 16384) return NULL;
    size_t bytes = ((working + 63) / 64 + 2) * sizeof(uint64_t);
    if (bytes > 4 * 1024 * 1024 / (4 * (size_t)count)) return NULL;
    unsigned slot = (unsigned)(working >> 5) & 1u;
    int status = pthread_mutex_lock(&shifted_lock);
    if (status) { errno = status; return NULL; }
    unsigned way = shifted_match(slot, source, shift, count, working);
    numc_dirichlet_t *old = way < 2 ? shifted_banks[slot][way] : NULL;
    if (old) {
        atomic_fetch_add_explicit(&old->references, 1, memory_order_relaxed);
        pthread_mutex_unlock(&shifted_lock);
        return old;
    }
    pthread_mutex_unlock(&shifted_lock);
    numc_dirichlet_t *next = shifted_create(source, shift, count, working);
    if (!next) return NULL;
    status = pthread_mutex_lock(&shifted_lock);
    if (status) { numc_dirichlet_release(next); errno = status; return NULL; }
    way = shifted_match(slot, source, shift, count, working);
    old = way < 2 ? shifted_banks[slot][way] : NULL;
    if (old) {
        atomic_fetch_add_explicit(&old->references, 1, memory_order_relaxed);
        pthread_mutex_unlock(&shifted_lock); numc_dirichlet_release(next);
        return old;
    }
    way = shifted_next[slot]++ & 1u;
    old = shifted_banks[slot][way];
    shifted_banks[slot][way] = next;
    atomic_fetch_add_explicit(&next->references, 1, memory_order_relaxed);
    pthread_mutex_unlock(&shifted_lock); numc_dirichlet_release(old);
    return next;
}

/* The borrowed view remains valid until its acquired generation is released. */
const numc_zeta_pair_t *numc_dirichlet_term(const numc_dirichlet_t *bank, unsigned index)
{
    return bank && index < bank->count ? bank->powers + index : NULL;
}

static numc_dirichlet_t *shifted_acquire(const numc_zeta_pair_t *source, const numf_t *shift,
                                         unsigned count, size_t working)
{
    const numc_zeta_pair_t point = {{(numf_t *)shift, NULL}};
    return numc_dirichlet_acquire(source, &point, count, working);
}

static void __attribute__((destructor(101))) shifted_shutdown(void)
{
    for (unsigned slot = 0; slot < 2; ++slot)
        for (unsigned way = 0; way < 2; ++way) numc_dirichlet_release(shifted_banks[slot][way]);
}

static bool shifted_endpoint(const numc_zeta_pair_t *source, const numf_t *shift, const numf_t *base,
                              unsigned endpoint, size_t working, numf_t **logarithm, numc_zeta_pair_t *power)
{
    numc_dirichlet_t *bank = shifted_acquire(source, shift, endpoint + 1, working);
    numf_t *owned_log = bank && bank->count == endpoint + 1 ?
        numf_with_precision(bank->last_logarithm, working + 32) :
                              numf_eval_work(NUMF_LOG, base, working + 32);
    numc_zeta_pair_t value = owned_log ? (bank ?
        numc_zeta_pair_with_long(bank->powers + endpoint, 1, NUMF_MULTIPLY, working) :
        shifted_power(source, base, owned_log, working)) : (numc_zeta_pair_t){0};
    numc_dirichlet_release(bank);
    if (!valid(&value)) { numf_free(owned_log); return false; }
    *logarithm = owned_log; *power = value;
    return true;
}

static int shifted_sum_pairs(const numc_zeta_pair_t *terms, unsigned count, size_t working,
                              numc_zeta_pair_t *result)
{
    const numf_t *local[256], **sources = count <= 256 ? local : malloc(count * sizeof(*sources));
    if (!sources) return -1;
    numc_zeta_pair_t sum = {0};
    int status = 1;
    for (unsigned c = 0; status > 0 && c < 2; ++c) {
        for (unsigned k = 0; k < count; ++k) sources[k] = terms[k].part[c];
        status = numf_sum_work(sources, count, working, sum.part + c);
    }
    if (sources != local) free(sources);
    if (status > 0) *result = sum;
    else numc_zeta_pair_clear(&sum);
    return status;
}

static bool shifted_finite_sum(const numc_zeta_pair_t *source, const numf_t *shift, unsigned endpoint,
                                size_t working, bool differentiated, numc_zeta_pair_t *value, numc_zeta_pair_t *slope)
{
    numc_zeta_pair_t sum = numc_zeta_pair_small(0, working), derivative = numc_zeta_pair_small(0, working);
    bool ok = valid(&sum) && valid(&derivative);
    numc_dirichlet_t *bank = ok ? shifted_acquire(source, shift, endpoint + 1, working) : NULL;
    if (bank) {
        numc_zeta_pair_t exact_sum = {0}, exact_slope = {0};
        int status = shifted_sum_pairs(bank->powers, endpoint, working, &exact_sum);
        if (status > 0 && differentiated) status = shifted_sum_pairs(bank->slopes, endpoint, working, &exact_slope);
        if (status > 0) {
            ok = replace(&sum, exact_sum);
            exact_sum = (numc_zeta_pair_t){0};
            if (ok && differentiated) {
                for (unsigned c = 0; c < 2; ++c)
                    if (exact_slope.part[c]) exact_slope.part[c] = numf_scaled_take(exact_slope.part[c], 0, true);
                ok = replace(&derivative, exact_slope); exact_slope = (numc_zeta_pair_t){0};
            }
            numc_zeta_pair_clear(&exact_sum); numc_zeta_pair_clear(&exact_slope); numc_dirichlet_release(bank);
            if (ok) { *value = sum; *slope = derivative; }
            else { numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&derivative); }
            return ok;
        }
        numc_zeta_pair_clear(&exact_sum); numc_zeta_pair_clear(&exact_slope);
        if (status < 0) {
            numc_dirichlet_release(bank); numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&derivative); return false;
        }
    }
    for (unsigned k = 0; ok && k < endpoint; ++k) {
        if (bank) {
            ok = replace(&sum, numc_zeta_pair_binary(&sum, bank->powers + k, NUMF_ADD, working)) &&
                 (!differentiated || replace(&derivative,
                                             numc_zeta_pair_binary(&derivative, bank->slopes + k, NUMF_SUBTRACT, working)));
            continue;
        }
        numf_t *base = numf_with_long(shift, k, NUMF_ADD, working + 32);
        numf_t *logarithm = base ? numf_eval_work(NUMF_LOG, base, working + 32) : NULL;
        numc_zeta_pair_t term = logarithm ? shifted_power(source, base, logarithm, working) : (numc_zeta_pair_t){0};
        numc_zeta_pair_t correction = valid(&term) && differentiated ?
            numc_zeta_pair_scale(&term, logarithm, working) : (numc_zeta_pair_t){0};
        ok = valid(&term) && replace(&sum, numc_zeta_pair_binary(&sum, &term, NUMF_ADD, working)) &&
             (!differentiated || (valid(&correction) &&
               replace(&derivative, numc_zeta_pair_binary(&derivative, &correction, NUMF_SUBTRACT, working))));
        numc_zeta_pair_clear(&term); numc_zeta_pair_clear(&correction); numf_free(base); numf_free(logarithm);
    }
    numc_dirichlet_release(bank);
    if (ok) { *value = sum; *slope = derivative; }
    else { numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&derivative); }
    return ok;
}

/* Each non-zero Cartesian magnitude is strictly below the returned power of two. */
static __int128 magnitude(const numc_zeta_pair_t *value)
{
    __int128 a = numf_top(value->part[0]), b = value->part[1] ? numf_top(value->part[1]) : INT64_MIN;
    __int128 top = a > b ? a : b;
    return top == INT64_MIN ? INT64_MIN : top + 1;
}

static __int128 product_bound(__int128 a, __int128 b)
{
    return a == INT64_MIN || b == INT64_MIN ? INT64_MIN : a + b;
}

static __int128 sum_bound(__int128 a, __int128 b)
{
    if (a == INT64_MIN) return b;
    if (b == INT64_MIN) return a;
    return (a > b ? a : b) + 1;
}

static __int128 divide_bound(__int128 numerator, unsigned power)
{
    return numerator == INT64_MIN ? INT64_MIN : numerator - power;
}

static unsigned length(unsigned value)
{
    return value ? (unsigned)(sizeof(unsigned) * CHAR_BIT) - (unsigned)__builtin_clz(value) : 0;
}

/* Deflate the simple pole before forming endpoint products. With z=-(s-1)*log(N),
 * I = 1/(s-1) - log(N)*F(z), I' = -1/(s-1)^2 + log(N)^2*F'(z),
 * F(z)=sum z^j/(j+1)!. This avoids subtracting inverse-sized terms to recover a
 * tiny derivative coordinate. For |z|<1/8 the next-term majorant is geometric;
 * the stopping budget uses the smallest non-zero component of both regular sums. */
static bool regular_integral(const numc_zeta_pair_t *offset, const numf_t *logarithm, size_t working,
                              numc_zeta_pair_t *value, numc_zeta_pair_t *slope)
{
    bool differentiated = slope != NULL;
    numc_zeta_pair_t argument = numc_zeta_pair_scale(offset, logarithm, working);
    numc_zeta_pair_t sum = numc_zeta_pair_small(1, working), term = numc_zeta_pair_small(1, working);
    numf_t *one = differentiated ? numf_small(1, working) : NULL;
    numf_t *half = one ? numf_scaled(one, -1, false, working) : NULL;
    numc_zeta_pair_t derivative = differentiated ? pair(half, NULL, false) : (numc_zeta_pair_t){0};
    bool ok = valid(&argument) && valid(&sum) && valid(&term) && (!differentiated || valid(&derivative));
    bool bounded = false;
    for (unsigned part = 0; part < 2; ++part)
        if (argument.part[part]) argument.part[part] = numf_scaled_take(argument.part[part], 0, true);
    for (long order = 1; ok && order <= 16384; ++order) {
        ok = replace(&term, numc_zeta_pair_product(&term, &argument, working)) &&
             replace(&term, numc_zeta_pair_with_long(&term, order + 1, NUMF_DIVIDE, working));
        numc_zeta_pair_t correction = ok && differentiated ?
            numc_zeta_pair_with_long(&term, order + 1, NUMF_MULTIPLY, working) : (numc_zeta_pair_t){0};
        ok = ok && (!differentiated || (valid(&correction) &&
             replace(&correction, numc_zeta_pair_with_long(&correction, order + 2, NUMF_DIVIDE, working)))) &&
             replace(&sum, numc_zeta_pair_binary(&sum, &term, NUMF_ADD, working)) &&
             (!differentiated || replace(&derivative,
                 numc_zeta_pair_binary(&derivative, &correction, NUMF_ADD, working)));
        numc_zeta_pair_clear(&correction);
        __int128 smallest = INT64_MAX;
        for (unsigned part = 0; ok && part < 2; ++part) {
            __int128 a = sum.part[part] ? numf_top(sum.part[part]) : INT64_MIN;
            __int128 b = derivative.part[part] ? numf_top(derivative.part[part]) : INT64_MIN;
            if (a != INT64_MIN && a < smallest) smallest = a;
            if (b != INT64_MIN && b < smallest) smallest = b;
        }
        bounded = ok && order >= 2 && magnitude(&term) < smallest - (__int128)working - 16;
        if (bounded) break;
    }
    numf_t *log_square = ok && bounded && differentiated ?
        numf_binary(logarithm, logarithm, NUMF_MULTIPLY, working) : NULL;
    numc_zeta_pair_t result = ok && bounded ? numc_zeta_pair_scale(&sum, logarithm, working) : (numc_zeta_pair_t){0};
    numc_zeta_pair_t result_slope = log_square ? numc_zeta_pair_scale(&derivative, log_square, working) : (numc_zeta_pair_t){0};
    for (unsigned part = 0; part < 2; ++part)
        if (result.part[part]) result.part[part] = numf_scaled_take(result.part[part], 0, true);
    ok = ok && bounded && valid(&result) && (!differentiated || valid(&result_slope));
    numf_free(log_square); numf_free(one);
    numc_zeta_pair_clear(&argument); numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&term); numc_zeta_pair_clear(&derivative);
    if (ok) { *value = result; if (slope) *slope = result_slope; }
    else { numc_zeta_pair_clear(&result); numc_zeta_pair_clear(&result_slope); }
    return ok;
}

static bool integral_terms(const numc_zeta_pair_t *power, const numc_zeta_pair_t *offset,
                           const numf_t *logarithm, unsigned endpoint, const numf_t *base,
                           size_t working, bool regular,
                           numc_zeta_pair_t *value, numc_zeta_pair_t *slope)
{
    bool differentiated = slope != NULL;
    numc_zeta_pair_t unit = numc_zeta_pair_small(1, working), inverse = {0}, result = {0}, derivative = {0};
    bool ok = valid(&unit);
    if (ok) inverse = numc_zeta_pair_quotient(&unit, offset, working);
    ok = ok && valid(&inverse);
    if (ok && product_bound(magnitude(offset), numf_top(logarithm)) <= -3) {
        ok = regular_integral(offset, logarithm, working, &result, differentiated ? &derivative : NULL);
        if (ok && !regular) {
            numc_zeta_pair_t pole_slope = differentiated ?
                numc_zeta_pair_product(&inverse, &inverse, working) : (numc_zeta_pair_t){0};
            ok = (!differentiated || valid(&pole_slope)) &&
                 replace(&result, numc_zeta_pair_binary(&result, &inverse, NUMF_ADD, working)) &&
                 (!differentiated || replace(&derivative,
                     numc_zeta_pair_binary(&derivative, &pole_slope, NUMF_SUBTRACT, working)));
            numc_zeta_pair_clear(&pole_slope);
        }
    } else if (ok) {
        if (regular) { numc_zeta_pair_clear(&unit); numc_zeta_pair_clear(&inverse); errno = ERANGE; return false; }
        result = numc_zeta_pair_product(power, &inverse, working);
        ok = valid(&result) && replace(&result, base ? numc_zeta_pair_scale(&result, base, working) :
                                       numc_zeta_pair_with_long(&result, endpoint, NUMF_MULTIPLY, working));
        numc_zeta_pair_t logarithmic = ok && differentiated ? shift(&inverse, 0, working) : (numc_zeta_pair_t){0};
        ok = ok && (!differentiated || (valid(&logarithmic) && add_real(&logarithmic, logarithm, working)));
        if (ok && differentiated) derivative = numc_zeta_pair_product(&result, &logarithmic, working);
        for (unsigned part = 0; part < 2; ++part)
            if (derivative.part[part]) derivative.part[part] = numf_scaled_take(derivative.part[part], 0, true);
        ok = ok && (!differentiated || valid(&derivative));
        numc_zeta_pair_clear(&logarithmic);
    }
    numc_zeta_pair_clear(&unit); numc_zeta_pair_clear(&inverse);
    if (ok) { *value = result; if (slope) *slope = derivative; }
    else { numc_zeta_pair_clear(&result); numc_zeta_pair_clear(&derivative); }
    return ok;
}

static bool tail_done(const numc_zeta_pair_t *term, const numc_zeta_pair_t *slope,
                      const numc_zeta_pair_t *last, long denominator, unsigned logarithm_bound, size_t working)
{
    if (denominator <= 0) return false;
    unsigned divisor = length((unsigned)denominator) - 1u;
    __int128 remainder = divide_bound(product_bound(magnitude(term), magnitude(last)), divisor);
    if (!slope) return remainder < 24 - (__int128)working;
    __int128 differentiated = divide_bound(sum_bound(
        product_bound(magnitude(slope), magnitude(last)), magnitude(term)), divisor);
    /* P R' = (P R)' + log(N) P R; both logarithmic contributions enter this majorant. */
    __int128 logarithmic = product_bound(remainder, logarithm_bound);
    __int128 derivative = sum_bound(differentiated, logarithmic), limit = 24 - (__int128)working;
    return remainder < limit && derivative < limit;
}

/* |B_(2k)/(2k)!| < 4/32^k. Only coefficient products shorten: all coupled state
 * and accumulators retain full work. The extra34 bits keep each shortened product's
 * absolute rounding below2^(-working-32), before the bounded8192-term accumulation.
 * The larger of both pair majorants protects small coordinates as well as large ones. */
static size_t tail_precision(const numc_zeta_pair_t *scaled, const numc_zeta_pair_t *slope,
                             bool logarithmic, unsigned order, size_t working)
{
    if (working < 256) return working;
    __int128 a = magnitude(scaled), b = slope ? magnitude(slope) : INT64_MIN;
    if (logarithmic) b = product_bound(a, b);
    __int128 exponent = a > b ? a : b;
    __int128 adjustment = exponent - 5 * (__int128)order + 34;
    if (adjustment >= 0) return working;
    __int128 bits = (__int128)working + adjustment;
    return bits < 64 ? 64 : (size_t)bits;
}

static bool finite_sum(const numc_zeta_pair_t *source, unsigned endpoint, size_t working,
                        numc_zeta_pair_t *value, numc_zeta_pair_t *slope, zeta_cache_t *cache)
{
    bool differentiated = slope != NULL;
    size_t factor_count;
    const unsigned *factors = numf_zeta_factor_view(&factor_count);
    if (!factors) return false;
    if (endpoint > factor_count) { errno = ERANGE; return false; }
    if (cache && endpoint > cache->capacity) { errno = ERANGE; return false; }
    zeta_term_t *terms = cache ? cache->terms : calloc(endpoint, sizeof(*terms));
    if (!terms) return false;
    if (cache && endpoint > cache->used) cache->used = endpoint;
    numc_zeta_pair_t sum = numc_zeta_pair_small(1, working);
    numc_zeta_pair_t derivative = differentiated ? numc_zeta_pair_small(0, working) : (numc_zeta_pair_t){0};
    int exponent = 0;
    bool integral = integral_source(source, &exponent);
    bool ok = valid(&sum) && (!differentiated || valid(&derivative));
    for (unsigned k = 2; ok && k < endpoint; ++k) {
        zeta_term_t *term = terms + k;
        unsigned prime = factors[k];
        bool needs_log = differentiated || (!integral && prime == k && !valid(&term->power));
        const numf_t *cached_log = needs_log ? numf_zeta_logarithm(k, working) : NULL;
        numf_t *logarithm = cached_log ? numf_with_precision(cached_log, working + 32) : NULL;
        if ((!needs_log || logarithm) && !valid(&term->power)) term->power = integral ? integer_power(k, exponent, working) :
            prime == k ? power(source, k, logarithm, working) :
                         numc_zeta_pair_product(&terms[prime].power, &terms[k / prime].power, working);
        numc_zeta_pair_t correction = differentiated && valid(&term->power) && logarithm ?
            numc_zeta_pair_scale(&term->power, logarithm, working) : (numc_zeta_pair_t){0};
        ok = valid(&term->power) && (!differentiated || valid(&correction)) &&
             replace(&sum, numc_zeta_pair_binary(&sum, &term->power, NUMF_ADD, working)) &&
             (!differentiated || replace(&derivative,
                 numc_zeta_pair_binary(&derivative, &correction, NUMF_SUBTRACT, working)));
        numc_zeta_pair_clear(&correction);
        numf_free(logarithm);
        if (integral && !cache) numc_zeta_pair_clear(&term->power);
    }
    if (!cache) {
        for (unsigned k = 2; k < endpoint; ++k) numc_zeta_pair_clear(&terms[k].power);
        free(terms);
    }
    if (ok) { *value = sum; if (slope) *slope = derivative; }
    else { numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&derivative); }
    return ok;
}

static void *evaluate(void *context)
{
    zeta_request_t *request = context;
    size_t working = request->working;
    bool differentiated = !request->value_only;
    /* These borrowed views are never passed to numc_zeta_pair_clear() or replace(). */
    numc_zeta_pair_t source = {{(numf_t *)request->source[0], (numf_t *)request->source[1]}};
    numc_zeta_pair_t offset = {{(numf_t *)request->offset[0], (numf_t *)request->offset[1]}};
    numf_view_t real_view, imaginary_view;
    if (!numf_borrow(source.part[0], &real_view) || !numf_borrow(source.part[1], &imaginary_view)) return NULL;
    if (!imaginary_view.count) source.part[1] = NULL;
    numf_view_t offset_imaginary;
    if (!numf_borrow(offset.part[1], &offset_imaginary)) return NULL;
    if (!offset_imaginary.count) offset.part[1] = NULL;
    double real = numf_trial_value(&real_view), imaginary = numf_trial_value(&imaginary_view);
    double real_limit = real > 1 ? 4096 : 64;
    if (!isfinite(real) || !isfinite(imaginary) || fabs(real) > real_limit || fabs(imaginary) > 1024) {
        errno = ERANGE;
        return NULL;
    }
    if (magnitude(&offset) == INT64_MIN) { errno = EDOM; return NULL; }
    if (request->pole_working && (offset.part[1] || magnitude(&offset) >= -16)) { errno = ERANGE; return NULL; }
    zeta_grid_t grid;
    bool logarithmic_slope = !request->shift && working >= 768 && word_grid(&real_view, &imaginary_view, &grid);
    /* The quadratic tail is cheaper than extra logarithm/exponential terms. Its least-term
     * region grows as pi*N; retain extra endpoint room for left-half-plane polynomial growth.
     * The unchanged analytic majorants must still accept both omitted tails before publication. */
    unsigned divisor = logarithmic_slope ? 9 : 8;
    if (logarithmic_slope && !real_view.count && numf_top(source.part[1]) <= -8) divisor = 6;
    unsigned endpoint = 8 + (unsigned)working / divisor + (unsigned)ceil(fabs(imaginary) / 2) +
                        (unsigned)ceil(fmax(0, -real));
    if (real > 64) endpoint += (unsigned)ceil(real / 4);
    numc_zeta_pair_t sum = {0}, derivative = {0}, endpoint_power = {0}, integral = {0};
    numc_zeta_pair_t scaled = {0}, scaled_slope = {0};
    numc_zeta_pair_t log_derivative = {0};
    numc_zeta_pair_t factor = {0}, factor_slope = {0}, increment = {0};
    numf_t *base_point = request->shift ? numf_with_long(request->shift, endpoint, NUMF_ADD, working + 32) : NULL;
    numf_t *tail_endpoint = NULL;
    numf_t *one = numf_small(1, working);
    numf_t *reciprocal = one ? (request->shift ? (base_point ?
        numf_binary(one, base_point, NUMF_DIVIDE, working) : NULL) :
        numf_with_long(one, endpoint, NUMF_DIVIDE, working)) : NULL;
    numf_t *inverse_square = NULL, *second_difference = NULL, *slope_increment = NULL;
    numf_t *owned_log = NULL;
    bool endpoint_ready = !request->shift || (base_point &&
        shifted_endpoint(&source, request->shift, base_point, endpoint, working, &owned_log, &endpoint_power));
    const numf_t *logarithm = request->shift ? owned_log : numf_zeta_logarithm(endpoint, working);
    unsigned logarithm_bound = length(2u * length(endpoint) + 1u);
    if (base_point) {
        __int128 exponent = numf_top(base_point);
        if (exponent > UINT_MAX / 2 - 2) { errno = ERANGE; }
        else logarithm_bound = length(2u * (unsigned)(exponent > 0 ? exponent : 1) + 3u);
    }
    bool ok = endpoint_ready && one && reciprocal && logarithm && (request->shift ?
        shifted_finite_sum(&source, request->shift, endpoint, working, differentiated, &sum, &derivative) :
        finite_sum(&source, endpoint, working, &sum, differentiated ? &derivative : NULL, request->cache));
    if (ok) {
        if (!request->shift) endpoint_power = power(&source, endpoint, logarithm, working);
        numc_zeta_pair_t integral_slope = {0};
        ok = valid(&endpoint_power) &&
             integral_terms(&endpoint_power, &offset, logarithm, endpoint, base_point,
                            working, request->pole_working != 0,
                            &integral, differentiated ? &integral_slope : NULL);
        numf_t *half = numf_scaled(one, -1, false, working);
        numc_zeta_pair_t endpoint_half = ok && half ?
            numc_zeta_pair_scale(&endpoint_power, half, working) : (numc_zeta_pair_t){0};
        numc_zeta_pair_t half_slope = differentiated && valid(&endpoint_half) ?
            numc_zeta_pair_scale(&endpoint_half, logarithm, working) : (numc_zeta_pair_t){0};
        ok = ok && valid(&endpoint_half) && (!differentiated || valid(&half_slope)) &&
             replace(&sum, numc_zeta_pair_binary(&sum, &endpoint_half, NUMF_ADD, working)) &&
             replace(&sum, numc_zeta_pair_binary(&sum, &integral, NUMF_ADD, working)) &&
             (!differentiated || (replace(&derivative,
                 numc_zeta_pair_binary(&derivative, &integral_slope, NUMF_ADD, working)) &&
                 replace(&derivative, numc_zeta_pair_binary(&derivative, &half_slope, NUMF_SUBTRACT, working))));
        numc_zeta_pair_clear(&endpoint_half); numc_zeta_pair_clear(&integral_slope); numc_zeta_pair_clear(&half_slope);
        numf_free(half);
    }
    bool bounded = false;
    if (ok && !request->shift && working >= 512) {
        tail_endpoint = numf_small(endpoint, working);
        ok = tail_endpoint != NULL;
    }
    const numf_t *polynomial_endpoint = request->shift ? base_point : tail_endpoint;
    if (ok && polynomial_endpoint) {
        numc_zeta_pair_t tail = {0}, tail_slope = {0};
        int status = numc_zeta_polynomial_tail(&source, polynomial_endpoint, &endpoint_power, logarithm,
                                                working, differentiated, &tail, &tail_slope);
        ok = status >= 0;
        if (status > 0) {
            ok = replace(&sum, numc_zeta_pair_binary(&sum, &tail, NUMF_ADD, working)) &&
                 (!differentiated || replace(&derivative,
                     numc_zeta_pair_binary(&derivative, &tail_slope, NUMF_ADD, working)));
            bounded = ok;
        }
        numc_zeta_pair_clear(&tail); numc_zeta_pair_clear(&tail_slope);
    }
    if (ok && !bounded) {
        /* A_k = N^-s (s)_(2k-1)/N^(2k-1), B_k = dA_k/ds. */
        numc_zeta_pair_t base = numc_zeta_pair_scale(&endpoint_power, reciprocal, working);
        if (valid(&base)) scaled = numc_zeta_pair_product(&base, &source, working);
        ok = valid(&scaled);
        if (ok && logarithmic_slope) {
            if (differentiated) {
                log_derivative = grid_inverse(&grid, 0, working);
                ok = valid(&log_derivative) && numf_replace(log_derivative.part,
                    numf_binary(log_derivative.part[0], logarithm, NUMF_SUBTRACT, working));
            }
        } else if (ok) {
            if (differentiated) {
                numc_zeta_pair_t logarithmic = numc_zeta_pair_scale(&source, logarithm, working);
                numc_zeta_pair_t unit = numc_zeta_pair_small(1, working);
                numc_zeta_pair_t difference = valid(&logarithmic) && valid(&unit) ?
                    numc_zeta_pair_binary(&unit, &logarithmic, NUMF_SUBTRACT, working) : (numc_zeta_pair_t){0};
                if (valid(&difference)) scaled_slope = numc_zeta_pair_product(&base, &difference, working);
                numc_zeta_pair_clear(&logarithmic); numc_zeta_pair_clear(&unit); numc_zeta_pair_clear(&difference);
            }
            inverse_square = numf_binary(reciprocal, reciprocal, NUMF_MULTIPLY, working);
            second_difference = inverse_square ? numf_scaled(inverse_square, 3, false, working) : NULL;
            slope_increment = differentiated && inverse_square ? numf_scaled(inverse_square, 2, false, working) : NULL;
            numc_zeta_pair_t first = shift(&source, 1, working), second = shift(&source, 2, working);
            factor = valid(&first) && valid(&second) ? numc_zeta_pair_product(&first, &second, working) : (numc_zeta_pair_t){0};
            numf_t *two = differentiated ? numf_scaled(one, 1, false, working) : NULL;
            numf_t *four = numf_scaled(one, 2, false, working);
            factor_slope = two ? numc_zeta_pair_scale(&source, two, working) : (numc_zeta_pair_t){0};
            increment = four ? numc_zeta_pair_scale(&source, four, working) : (numc_zeta_pair_t){0};
            ok = (!differentiated || (valid(&scaled_slope) && slope_increment && valid(&factor_slope))) &&
                 inverse_square && second_difference && valid(&factor) && valid(&increment) &&
                 replace(&factor, numc_zeta_pair_scale(&factor, inverse_square, working)) &&
                 (!differentiated || (replace(&factor_slope, shift(&factor_slope, 3, working)) &&
                 replace(&factor_slope, numc_zeta_pair_scale(&factor_slope, inverse_square, working)))) &&
                 replace(&increment, shift(&increment, 10, working)) &&
                 replace(&increment, numc_zeta_pair_scale(&increment, inverse_square, working));
            numc_zeta_pair_clear(&first); numc_zeta_pair_clear(&second); numf_free(two); numf_free(four);
        }
        numc_zeta_pair_clear(&base);
    }
    for (unsigned order = 1; ok && !bounded && order <= 8192; ++order) {
        const numc_zeta_pair_t *slope_state = !differentiated ? NULL :
                                         logarithmic_slope ? &log_derivative : &scaled_slope;
        size_t term_bits = tail_precision(&scaled, slope_state, logarithmic_slope, order, working);
        const numf_t *coefficient = numf_zeta_coefficient(order, term_bits);
        numc_zeta_pair_t term = coefficient ? numc_zeta_pair_scale(&scaled, coefficient, term_bits) : (numc_zeta_pair_t){0};
        numc_zeta_pair_t slope = coefficient && differentiated ?
                                         (logarithmic_slope ? numc_zeta_pair_product(&term, &log_derivative, term_bits) :
                                                               numc_zeta_pair_scale(&scaled_slope, coefficient, term_bits)) :
                                          (numc_zeta_pair_t){0};
        numc_zeta_pair_t last = shift(&source, 2 * order - 1, working);
        ok = ok && valid(&term) && (!differentiated || valid(&slope)) && valid(&last) &&
             replace(&sum, numc_zeta_pair_binary(&sum, &term, NUMF_ADD, working)) &&
             (!differentiated || replace(&derivative, numc_zeta_pair_binary(&derivative, &slope, NUMF_ADD, working)));
        /* The native real trial differs by far less than one throughout the admitted rectangle. */
        long denominator = (long)floor(real) + (long)(2 * order) - 2;
        bounded = ok && order >= 2 && tail_done(&term, differentiated ? &slope : NULL,
                                               &last, denominator, logarithm_bound, working);
        numc_zeta_pair_clear(&term); numc_zeta_pair_clear(&slope); numc_zeta_pair_clear(&last);
        if (bounded) break;
        if (ok) {
            if (logarithmic_slope) {
                numc_zeta_pair_t change = differentiated ? grid_increment(&grid, order, working) : (numc_zeta_pair_t){0};
                ok = (!differentiated || (valid(&change) &&
                     replace(&log_derivative, numc_zeta_pair_binary(&log_derivative, &change, NUMF_ADD, working)))) &&
                     replace(&scaled, grid_product(&scaled, &grid, order, endpoint, working));
                numc_zeta_pair_clear(&change);
            } else {
                /* Advance the derivative with the same quadratic factor, using the old A_k. */
                if (differentiated) {
                    numc_zeta_pair_t derivative_step = numc_zeta_pair_product(&scaled_slope, &factor, working);
                    numc_zeta_pair_t extra = numc_zeta_pair_product(&scaled, &factor_slope, working);
                    ok = valid(&derivative_step) && valid(&extra) &&
                         replace(&scaled_slope, numc_zeta_pair_binary(&derivative_step, &extra, NUMF_ADD, working)) &&
                         add_real(&factor_slope, slope_increment, working);
                    numc_zeta_pair_clear(&derivative_step); numc_zeta_pair_clear(&extra);
                }
                ok = ok && replace(&scaled, numc_zeta_pair_product(&scaled, &factor, working)) &&
                     replace(&factor, numc_zeta_pair_binary(&factor, &increment, NUMF_ADD, working)) &&
                     add_real(&increment, second_difference, working);
            }
        }
    }
    ok = ok && bounded;
    if (ok && request->pole_working) {
        size_t full = request->pole_working;
        numc_zeta_pair_t unit = numc_zeta_pair_small(1, full), inverse = {0}, inverse_square = {0};
        if (valid(&unit)) inverse = numc_zeta_pair_quotient(&unit, &offset, full);
        if (differentiated && valid(&inverse)) inverse_square = numc_zeta_pair_product(&inverse, &inverse, full);
        ok = valid(&inverse) && (!differentiated || valid(&inverse_square)) &&
             replace(&sum, numc_zeta_pair_binary(&sum, &inverse, NUMF_ADD, full)) &&
             (!differentiated || replace(&derivative,
                 numc_zeta_pair_binary(&derivative, &inverse_square, NUMF_SUBTRACT, full)));
        numc_zeta_pair_clear(&unit); numc_zeta_pair_clear(&inverse); numc_zeta_pair_clear(&inverse_square);
    }
    size_t output_working = request->pole_working ? request->pole_working : working;
    if (ok && !sum.part[1]) sum.part[1] = numf_small(0, output_working);
    if (ok && differentiated && !derivative.part[1]) derivative.part[1] = numf_small(0, output_working);
    ok = ok && sum.part[1] && (!differentiated || derivative.part[1]);
    if (ok) {
        for (unsigned part = 0; part < 2; ++part)
            ok = numf_escape(sum.part + part) &&
                 (!differentiated || numf_escape(derivative.part + part)) && ok;
    } else if (!errno) errno = ERANGE;
    numc_zeta_pair_clear(&endpoint_power); numc_zeta_pair_clear(&integral);
    numc_zeta_pair_clear(&scaled); numc_zeta_pair_clear(&scaled_slope);
    numc_zeta_pair_clear(&factor); numc_zeta_pair_clear(&factor_slope); numc_zeta_pair_clear(&increment);
    numc_zeta_pair_clear(&log_derivative);
    numf_free(inverse_square); numf_free(second_difference); numf_free(slope_increment);
    numf_free(one); numf_free(reciprocal); numf_free(base_point); numf_free(tail_endpoint); numf_free(owned_log);
    if (!ok) { numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&derivative); return NULL; }
    if (!differentiated) numc_zeta_pair_clear(&derivative);
    request->value = sum;
    request->slope = derivative;
    return request;
}

/* Validate guarded inputs before either owning work entry allocates numerical storage. */
static bool work_valid(const numf_t *const source[2], const numf_t *const offset[2], size_t working, size_t pole_working)
{
    if (!source || !offset || !source[0] || !source[1] || !offset[0] || !offset[1] ||
        working < 64 || working > 32768 ||
        (pole_working && (pole_working < working || pole_working > 32768))) {
        errno = EINVAL;
        return false;
    }
    return true;
}

/* Evaluate one independent guarded expansion for inverse callbacks and ordinary private consumers. */
bool numc_zeta_work_parts(const numf_t *const source[2], const numf_t *const offset[2], size_t working, size_t pole_working,
                          numf_t *value[2], numf_t *slope[2])
{
    if (!value || !slope || value == slope) { errno = EINVAL; return false; }
    if (!work_valid(source, offset, working, pole_working)) return false;
    zeta_request_t request = {.source = source, .offset = offset, .working = working, .pole_working = pole_working};
    if (!numf_workspace_run(evaluate, &request)) return false;
    for (unsigned part = 0; part < 2; ++part) {
        value[part] = request.value.part[part];
        slope[part] = request.slope.part[part];
    }
    return true;
}

/* Integer and half-integer shifts reduce to a Riemann sum and at most sixteen exact-base
 * corrections. In the bounded strip, 64 extra bits cover the finite positive-base powers,
 * their logarithmic derivatives and the 2^s multiplier before the ordinary final capture.
 * Pole neighbourhoods retain the original shifted expansion and its offset-aware budgeting. */
static int lattice_hurwitz(const numf_t *const inputs[2], const numf_t *const offsets[2],
                            const numf_view_t *shift, size_t working, numf_t *value[2], numf_t *slope[2],
                            zeta_cache_t *cache)
{
    if (working < 512 || working > 32768 - 64 || shift->count != 1)
        return 0;
    bool half = shift->scale == -1 && shift->words[0] <= 33;
    bool integer = shift->scale >= 0 && shift->scale <= 4 &&
                   shift->words[0] <= (UINT64_C(16) >> shift->scale);
    if (!half && !integer)
        return 0;
    double real = numf_to_double(inputs[0]), imaginary = numf_to_double(inputs[1]);
    __int128 offset_top = numf_top(offsets[0]), imaginary_top = numf_top(offsets[1]);
    if (!isfinite(real) || !isfinite(imaginary) || real < -4 || real > 8 || fabs(imaginary) > 16 ||
        (offset_top < -4 && imaginary_top < -4))
        return 0;
    unsigned terms = half ? (unsigned)(shift->words[0] / 2) :
                            (unsigned)(shift->words[0] << shift->scale) - 1;
    size_t precision = working + 64;
    zeta_request_t riemann = {.source = inputs, .offset = offsets, .working = precision,
                              .value_only = slope == NULL, .cache = cache};
    if (!numf_workspace_run(evaluate, &riemann))
        return -1;
    numc_zeta_pair_t source = {{(numf_t *)inputs[0], (numf_t *)inputs[1]}};
    if (numf_top(source.part[1]) == INT64_MIN) source.part[1] = NULL;
    numc_zeta_pair_t sum = numc_zeta_pair_with_long(&riemann.value, 1, NUMF_MULTIPLY, precision);
    numc_zeta_pair_t derivative = slope ?
        numc_zeta_pair_with_long(&riemann.slope, 1, NUMF_MULTIPLY, precision) : (numc_zeta_pair_t){0};
    bool ok = valid(&sum) && (!slope || valid(&derivative));
    for (unsigned k = 0; ok && k < terms; ++k) {
        unsigned base = half ? 2 * k + 1 : k + 1;
        const numf_t *logarithm = base == 1 ? NULL : numf_zeta_logarithm(base, precision);
        numc_zeta_pair_t term = base == 1 ? numc_zeta_pair_small(1, precision) :
            logarithm ? power(&source, base, logarithm, precision) : (numc_zeta_pair_t){0};
        numc_zeta_pair_t change = slope && logarithm && valid(&term) ?
            numc_zeta_pair_scale(&term, logarithm, precision) : (numc_zeta_pair_t){0};
        ok = valid(&term) && replace(&sum, numc_zeta_pair_binary(&sum, &term, NUMF_SUBTRACT, precision)) &&
             (!slope || !logarithm || (valid(&change) && replace(&derivative,
                 numc_zeta_pair_binary(&derivative, &change, NUMF_ADD, precision))));
        numc_zeta_pair_clear(&term); numc_zeta_pair_clear(&change);
    }
    if (ok && half) {
        const numf_t *ln2 = numf_zeta_logarithm(2, precision);
        numc_zeta_pair_t base = numc_zeta_pair_small(1, precision);
        if (base.part[0]) base.part[0] = numf_scaled_take(base.part[0], -1, false);
        numc_zeta_pair_t factor = valid(&base) ?
            numc_dirichlet_power(&source, &base, NULL, precision) : (numc_zeta_pair_t){0};
        if (slope && ln2 && valid(&factor)) {
            numc_zeta_pair_t change = numc_zeta_pair_scale(&sum, ln2, precision);
            ok = valid(&change) && replace(&derivative,
                numc_zeta_pair_binary(&derivative, &change, NUMF_ADD, precision)) &&
                replace(&derivative, numc_zeta_pair_product(&factor, &derivative, precision)) &&
                replace(&derivative, numc_zeta_pair_binary(&derivative, &riemann.slope, NUMF_SUBTRACT, precision));
            numc_zeta_pair_clear(&change);
        } else if (slope) ok = false;
        ok = ok && valid(&factor) && replace(&sum, numc_zeta_pair_product(&factor, &sum, precision)) &&
             replace(&sum, numc_zeta_pair_binary(&sum, &riemann.value, NUMF_SUBTRACT, precision));
        numc_zeta_pair_clear(&base); numc_zeta_pair_clear(&factor);
    }
    numf_t *rounded[2][2] = {{0}};
    if (ok && !sum.part[1]) sum.part[1] = numf_small(0, precision);
    if (ok && slope && !derivative.part[1]) derivative.part[1] = numf_small(0, precision);
    ok = ok && sum.part[1] && (!slope || derivative.part[1]);
    for (unsigned c = 0; ok && c < 2; ++c) {
        rounded[0][c] = numf_with_precision(sum.part[c], working);
        if (slope) rounded[1][c] = numf_with_precision(derivative.part[c], working);
        ok = rounded[0][c] && (!slope || rounded[1][c]) && numf_escape(rounded[0] + c) &&
             (!slope || numf_escape(rounded[1] + c));
    }
    numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&derivative);
    numc_zeta_pair_clear(&riemann.value); numc_zeta_pair_clear(&riemann.slope);
    if (ok) for (unsigned c = 0; c < 2; ++c) {
        value[c] = rounded[0][c]; rounded[0][c] = NULL;
        if (slope) { slope[c] = rounded[1][c]; rounded[1][c] = NULL; }
    }
    numf_clear(rounded[0], 2); numf_clear(rounded[1], 2);
    return ok ? 1 : -1;
}

/* Positive lattice shifts use finite identities; other shifts retain their ordinary bounded recurrence. */
bool numc_hurwitz_work_parts(const numf_t *const source[2], const numf_t *const offset[2], const numf_t *shift,
                             size_t working, numf_t *value[2], numf_t *slope[2])
{
    if (!shift || !value || value == slope) { errno = EINVAL; return false; }
    if (!work_valid(source, offset, working, 0)) return false;
    numf_view_t view;
    if (!numf_borrow(shift, &view)) return false;
    if (!view.count || view.negative) { errno = EDOM; return false; }
    if (numf_top(shift) > 128) { errno = ERANGE; return false; }
    int lattice = lattice_hurwitz(source, offset, &view, working, value, slope, NULL);
    if (lattice) return lattice > 0;
    zeta_request_t request = {.source = source, .offset = offset, .shift = shift, .working = working,
                              .value_only = slope == NULL};
    if (!numf_workspace_run(evaluate, &request)) return false;
    for (unsigned c = 0; c < 2; ++c) {
        value[c] = request.value.part[c];
        if (slope) slope[c] = request.slope.part[c];
        else numf_free(request.slope.part[c]);
    }
    return true;
}

typedef struct {
    zeta_request_t work[2];
} zeta_refinement_t;

static void *refinement_work(void *context)
{
    zeta_refinement_t *request = context;
    zeta_cache_t cache = {0};
    zeta_request_t *low = request->work, *high = low + 1;
    bool share = !numf_order(low->source[0], high->source[0]) &&
                 !numf_order(low->source[1], high->source[1]);
    if (share) {
        /* The non-real rectangle needs at most working/6+584 terms. The extended positive
         * real interval adds at most4096/4 to working/8+8, below working/6+1100. */
        cache.capacity = (high->working + 64) / 6 + 1100;
        cache.terms = calloc(cache.capacity, sizeof(*cache.terms));
        if (!cache.terms) return NULL;
        low->cache = high->cache = &cache;
    }
    bool ok = true;
    for (unsigned i = 2; ok && i-- > 0;) {
        zeta_request_t *part = request->work + i;
        int lattice = 0;
        if (part->shift) {
            numf_view_t shift;
            if (!numf_borrow(part->shift, &shift)) { ok = false; break; }
            lattice = lattice_hurwitz(part->source, part->offset, &shift, part->working,
                                        part->value.part, part->value_only ? NULL : part->slope.part, part->cache);
        }
        ok = lattice > 0 || (!lattice && evaluate(part));
    }
    for (size_t k = 2; k < cache.used; ++k) numc_zeta_pair_clear(&cache.terms[k].power);
    free(cache.terms);
    if (!ok) {
        for (unsigned i = 0; i < 2; ++i) {
            numc_zeta_pair_clear(&request->work[i].value); numc_zeta_pair_clear(&request->work[i].slope);
        }
    }
    return ok ? request : NULL;
}

/* Both zeta families retain the same validation, temporary ownership and all-or-nothing publication. */
static bool work_pair(const number_zeta_work_t inputs[2], const numf_t *const shifts[2],
                        numf_t *values[2][2], numf_t *slopes[2][2])
{
    if (!inputs || !values || values == slopes || inputs[1].working < inputs[0].working) {
        errno = EINVAL;
        return false;
    }
    zeta_refinement_t request = {0};
    for (unsigned i = 0; i < 2; ++i) {
        const number_zeta_work_t *input = inputs + i;
        if (!work_valid(input->source, input->offset, input->working, shifts ? 0 : input->pole_working))
            return false;
        if (shifts) {
            numf_view_t shift;
            if (!shifts[i] || !numf_borrow(shifts[i], &shift)) { errno = EINVAL; return false; }
            if (!shift.count || shift.negative) { errno = EDOM; return false; }
            if (numf_top(shifts[i]) > 128) { errno = ERANGE; return false; }
        }
        request.work[i] = (zeta_request_t){.source = input->source, .offset = input->offset,
            .working = input->working, .pole_working = shifts ? 0 : input->pole_working,
            .shift = shifts ? shifts[i] : NULL, .value_only = slopes == NULL};
    }
    if (!numf_workspace_run(refinement_work, &request)) return false;
    for (unsigned i = 0; i < 2; ++i) {
        for (unsigned part = 0; part < 2; ++part) {
            values[i][part] = request.work[i].value.part[part];
            if (slopes) slopes[i][part] = request.work[i].slope.part[part];
        }
    }
    return true;
}

/* Hurwitz lattice identities share original-point powers just as the Riemann refinement does. */
bool numc_hurwitz_work_pair(const number_zeta_work_t inputs[2], const numf_t *const shifts[2],
                             numf_t *values[2][2], numf_t *slopes[2][2])
{
    if (!shifts) { errno = EINVAL; return false; }
    return work_pair(inputs, shifts, values, slopes);
}

/* Share transient original-point powers while retaining two separately rounded expansions and outputs. */
bool numc_zeta_work_pair(const number_zeta_work_t inputs[2], numf_t *values[2][2], numf_t *slopes[2][2])
{
    return work_pair(inputs, NULL, values, slopes);
}
