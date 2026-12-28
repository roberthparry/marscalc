/**
 * @file numc_lerch.c
 * @brief Native finite Lerch defining-series work sharing shifted zeta coefficients.
 *
 * Scalar and Cartesian recurrences use the same private finite-pair arithmetic and immutable
 * shifted-power banks as zeta. A bounded high-precision work cache retains checked sums and their radii;
 * original captures and the coordinator's final wider decisions remain required. Analytic tail majorants feed
 * final component rounding and independent wider agreement. Selected qualification is recorded separately.
 * Cached owners are released during late module teardown, after ordinary finalisers finish.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_LERCH_INTERNAL_ACCESS
#include "number_lerch.h"
#define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS
#include "number_polylog.h"
#define MARS_NUMC_DIRICHLET_INTERNAL_ACCESS
#include "numc_dirichlet.h"

typedef struct {
    numf_t *sources[3][2], *value[2];
    bool real, named[3][2];
    size_t working;
    __int128 error;
} lerch_cache_t;

static lerch_cache_t work_cache[2];
static pthread_mutex_t work_cache_lock = PTHREAD_MUTEX_INITIALIZER;

static void cache_clear(lerch_cache_t *entry)
{
    for (unsigned k = 0; k < 3; ++k) numf_clear(entry->sources[k], 2);
    numf_clear(entry->value, 2); entry->working = 0;
}

/* Canonical finite digits and zero signs form the key; named captures remain distinct
 * from anonymous snapshots with coincident digits. Exactly six coordinates are inspected. */
static bool cache_matches(const lerch_cache_t *entry, const numf_t *const sources[3][2],
                            bool real, size_t working)
{
    if (entry->working != working || entry->real != real) return false;
    for (unsigned k = 0; k < 3; ++k) {
        for (unsigned c = 0; c < 2; ++c) {
            numf_view_t a, b;
            if (entry->named[k][c] != numf_is_named(sources[k][c]) ||
                !numf_borrow(entry->sources[k][c], &a) || !numf_borrow(sources[k][c], &b) ||
                a.count != b.count || a.scale != b.scale || a.negative != b.negative ||
                (a.count && memcmp(a.words, b.words, a.count * sizeof(*a.words)))) return false;
        }
    }
    return true;
}

static int cache_load(const numf_t *const sources[3][2], bool real, size_t working,
                       numf_t *result[2], __int128 *error)
{
    if (working < 512) return 0;
    if (pthread_mutex_lock(&work_cache_lock)) return 0;
    const lerch_cache_t *entry = work_cache + ((working >> 5) & 1u);
    bool found = cache_matches(entry, sources, real, working);
    numf_t *copy[2] = {0};
    if (found) { copy[0] = numf_clone(entry->value[0]); copy[1] = copy[0] ? numf_clone(entry->value[1]) : NULL; }
    __int128 radius = entry->error;
    pthread_mutex_unlock(&work_cache_lock);
    if (!found) return 0;
    if (!copy[0] || !copy[1]) { numf_clear(copy, 2); return -1; }
    result[0] = copy[0]; result[1] = copy[1]; *error = radius;
    return 1;
}

/* Two guarded precision points retain at most32 KiB of significands. Snapshot keys
 * discard regenerating identities; separate flags preserve their original interpretation. */
static void cache_save(const numf_t *const sources[3][2], bool real, size_t working,
                       numf_t *const result[2], __int128 error)
{
    if (working < 512) return;
    int saved = errno;
    lerch_cache_t next = {.real = real, .working = working, .error = error};
    bool ok = true;
    for (unsigned k = 0; ok && k < 3; ++k) {
        for (unsigned c = 0; ok && c < 2; ++c) {
            numf_view_t view;
            ok = numf_borrow(sources[k][c], &view) && view.count <= 256;
            if (ok) next.sources[k][c] =
                numf_from_words(view.words, view.count, view.scale, view.negative, view.precision);
            next.named[k][c] = numf_is_named(sources[k][c]);
            ok = ok && next.sources[k][c] && numf_escape(next.sources[k] + c);
        }
    }
    for (unsigned c = 0; ok && c < 2; ++c) {
        next.value[c] = numf_clone(result[c]);
        ok = next.value[c] && numf_escape(next.value + c);
    }
    if (ok && !pthread_mutex_lock(&work_cache_lock)) {
        unsigned slot = (unsigned)(working >> 5) & 1u;
        lerch_cache_t old = work_cache[slot]; work_cache[slot] = next; next = old;
        pthread_mutex_unlock(&work_cache_lock);
    }
    cache_clear(&next); errno = saved;
}

static void __attribute__((destructor(101))) cache_shutdown(void)
{
    cache_clear(work_cache); cache_clear(work_cache + 1);
}

static bool valid(const numc_zeta_pair_t *value)
{
    return value->part[0] != NULL;
}

static __int128 top(const numc_zeta_pair_t *value)
{
    __int128 a = numf_top(value->part[0]), b = value->part[1] ? numf_top(value->part[1]) : INT64_MIN;
    return a > b ? a : b;
}

static numc_zeta_pair_t copy(const numf_t *const source[2], size_t working)
{
    return (numc_zeta_pair_t){{numf_with_precision(source[0], working),
        numf_top(source[1]) != INT64_MIN ? numf_with_precision(source[1], working) : NULL}};
}

static bool replace(numc_zeta_pair_t *value, numc_zeta_pair_t next)
{
    if (!valid(&next)) { numc_zeta_pair_clear(&next); return false; }
    numc_zeta_pair_clear(value); *value = next; return true;
}

/* Four binary64 ulps exceed the native64-bit norm's rounding error and its input-capture
 * allowance. This pilot chooses only admission and a tail bound, never numerical result digits. */
static double radius(const numc_zeta_pair_t *value)
{
    const numf_t *coordinates[2] = {value->part[0], value->part[1]};
    numf_t *norm = numf_norm(coordinates, value->part[1] ? 2 : 1, 64);
    if (!norm) return NAN;
    bool zero = numf_top(norm) == INT64_MIN;
    double result = numf_to_double(norm);
    numf_free(norm);
    if (!zero) for (unsigned k = 0; k < 4; ++k) result = nextafter(result, INFINITY);
    return result;
}

/* Principal logarithm increments give exp(t)<=1+2*t once t<=1/2. A positive real
 * exponent and shift instead have non-increasing coefficient magnitudes from the outset. */
static double tail_factor(double argument, double order, double offset, unsigned n, bool decreasing)
{
    double ratio = argument;
    if (!decreasing) {
        double distance = nextafter((double)n - offset, -INFINITY);
        distance = nextafter(distance - 1, -INFINITY);
        if (!(distance > 0)) return INFINITY;
        double growth = nextafter(order / distance, INFINITY);
        if (!(growth <= .5)) return INFINITY;
        double factor = nextafter(1 + nextafter(2 * growth, INFINITY), INFINITY);
        ratio = nextafter(argument * factor, INFINITY);
    }
    if (!(ratio >= 0 && ratio < 1)) return INFINITY;
    return nextafter(ratio / nextafter(1 - ratio, -INFINITY), INFINITY);
}

typedef struct { uint64_t *words; size_t count; bool negative; } grid_span_t;
typedef struct {
    grid_span_t value[2], product[2], next[2], coefficient;
    grid_span_t multiplier[2];
    size_t capacity, drop;
    unsigned parts;
} grid_t;

static number_integer_view_t grid_view(const grid_span_t *value)
{
    return (number_integer_view_t){.words = value->words, .count = value->count, .negative = value->negative};
}

static bool grid_product(grid_span_t *result, const grid_span_t *value, const grid_span_t *multiplier,
                           size_t capacity)
{
    if (!value->count || !multiplier->count) { result->count = 0; result->negative = false; return true; }
    if (value->count + multiplier->count > capacity) { errno = EOVERFLOW; return false; }
    if (multiplier->count == 1 && multiplier->words[0] == 1) {
        memcpy(result->words, value->words, value->count * sizeof(*value->words));
        result->count = value->count;
    } else result->count = num_integer_product_span(result->words, value->words, value->count,
                                                     multiplier->words, multiplier->count);
    result->negative = value->negative != multiplier->negative;
    return result->count != SIZE_MAX;
}

static bool grid_add(grid_span_t *result, const grid_span_t *a, const grid_span_t *b,
                       bool subtract, size_t capacity)
{
    if (a->count >= capacity || b->count >= capacity) { errno = EOVERFLOW; return false; }
    number_integer_view_t left = grid_view(a), right = grid_view(b);
    result->count = num_integer_sum_words(result->words, &left, &right, subtract, &result->negative);
    return result->count != SIZE_MAX;
}

static void grid_right(grid_span_t *result, const grid_span_t *source, size_t bits)
{
    size_t skipped = bits / 64;
    result->count = skipped < source->count ? source->count - skipped : 0;
    result->negative = source->negative;
    if (result->count) {
        if (bits % 64)
            num_integer_shift_right_span(result->words, source->words + skipped, result->count, bits % 64);
        else memcpy(result->words, source->words + skipped, result->count * sizeof(*result->words));
        while (result->count && !result->words[result->count - 1]) --result->count;
    }
    if (!result->count) result->negative = false;
}

static bool grid_real_step(grid_t *grid)
{
    for (unsigned c = 0; c < grid->parts; ++c) {
        if (!grid_product(grid->product, grid->value + c, grid->multiplier, grid->capacity))
            return false;
        grid_right(grid->next + c, grid->product, grid->drop);
        grid_span_t temporary = grid->value[c]; grid->value[c] = grid->next[c]; grid->next[c] = temporary;
    }
    return true;
}

static bool grid_complex_step(grid_t *grid)
{
    if (!grid_product(grid->product, grid->value, grid->multiplier, grid->capacity) ||
        !grid_product(grid->product + 1, grid->value + 1, grid->multiplier + 1, grid->capacity) ||
        !grid_add(grid->next, grid->product, grid->product + 1, true, grid->capacity) ||
        !grid_product(grid->product, grid->value, grid->multiplier + 1, grid->capacity) ||
        !grid_product(grid->product + 1, grid->value + 1, grid->multiplier, grid->capacity) ||
        !grid_add(grid->next + 1, grid->product, grid->product + 1, false, grid->capacity)) return false;
    for (unsigned c = 0; c < 2; ++c) grid_right(grid->value + c, grid->next + c, grid->drop);
    return true;
}

static bool grid_import(grid_span_t *result, const numf_t *source, int64_t scale, size_t capacity)
{
    result->count = 0; result->negative = false;
    if (!source) return true;
    numf_view_t view;
    if (!numf_borrow(source, &view)) return false;
    if (!view.count) return true;
    __int128 distance = (__int128)view.scale - scale;
    if (distance >= 0) {
        if (distance + (__int128)view.count * 64 > (__int128)(capacity - 1) * 64) {
            errno = EOVERFLOW; return false;
        }
        result->count = num_integer_shift_left_span(result->words, view.words, view.count, (size_t)distance);
        result->negative = view.negative;
    } else if (-distance < (__int128)view.count * 64) {
        grid_span_t borrowed = {.words = (uint64_t *)view.words, .count = view.count, .negative = view.negative};
        grid_right(result, &borrowed, (size_t)-distance);
    }
    return true;
}

/* A dyadic argument with bounded Gaussian word spans permits exact integer products
 * and fixed-grid truncation. Each imported coefficient or shifted product loses less
 * than one grid unit per coordinate. The geometric amplification therefore stays below
 * 2^(scale+G+4), separately retained alongside coefficient and final-rounding allowances. */
static int grid_sum(const numc_dirichlet_t *bank, const numc_zeta_pair_t *argument, unsigned count,
                      bool real, __int128 maximum, __int128 peak, int geometric, size_t working,
                      numc_zeta_pair_t *result, __int128 *error)
{
    numf_view_t views[2] = {{0}};
    enum { MULTIPLIER_WORDS = 16 };
    uint64_t multiplier_words[2][MULTIPLIER_WORDS];
    size_t multiplier_count = 0;
    int64_t common = 0;
    for (unsigned c = 0; c < 2; ++c) {
        if (!argument->part[c]) continue;
        if (!numf_borrow(argument->part[c], views + c)) return -1;
        if (views[c].count > MULTIPLIER_WORDS) return 0;
        if (views[c].count && views[c].scale < common) common = views[c].scale;
    }
    if (common >= 0 || -(__int128)common > SIZE_MAX) return 0;
    grid_t grid = {.drop = (size_t)-(__int128)common, .parts = real ? 1 : 2};
    for (unsigned c = 0; c < 2; ++c) {
        if (!views[c].count) continue;
        __int128 shift = (__int128)views[c].scale - common;
        if (shift < 0 || shift > MULTIPLIER_WORDS * 64 ||
            views[c].count + (size_t)shift / 64 + (shift % 64 != 0) > MULTIPLIER_WORDS) return 0;
        grid.multiplier[c].words = multiplier_words[c];
        grid.multiplier[c].count = num_integer_shift_left_span(multiplier_words[c], views[c].words,
                                                                 views[c].count, (size_t)shift);
        grid.multiplier[c].negative = views[c].negative;
        if (grid.multiplier[c].count > multiplier_count) multiplier_count = grid.multiplier[c].count;
    }
    __int128 selected_scale = peak - (__int128)working - 64;
    __int128 extent = maximum + geometric - selected_scale + 4;
    if (selected_scale < INT64_MIN || selected_scale > INT64_MAX || extent <= 0 || extent > 65536) return 0;
    int64_t scale = (int64_t)selected_scale;
    grid.capacity = (size_t)((extent + 63) / 64) + multiplier_count + 2;
    uint64_t *storage = malloc(7 * grid.capacity * sizeof(*storage));
    if (!storage) return -1;
    grid.value[0].words = storage; grid.value[1].words = storage + grid.capacity;
    grid.product[0].words = storage + 2 * grid.capacity; grid.product[1].words = storage + 3 * grid.capacity;
    grid.next[0].words = storage + 4 * grid.capacity; grid.next[1].words = storage + 5 * grid.capacity;
    grid.coefficient.words = storage + 6 * grid.capacity;
    static bool (*const steps[2])(grid_t *) = {
        [0] = grid_real_step,
        [1] = grid_complex_step,
    };
    bool (*step)(grid_t *) = steps[grid.multiplier[1].count != 0];
    bool ok = true;
    for (unsigned remaining = count; ok && remaining; --remaining) {
        const numc_zeta_pair_t *coefficient = numc_dirichlet_term(bank, remaining - 1);
        ok = step(&grid);
        for (unsigned c = 0; ok && c < grid.parts; ++c) {
            ok = grid_import(&grid.coefficient, coefficient->part[c], scale, grid.capacity) &&
                 grid_add(grid.next + c, grid.value + c, &grid.coefficient, false, grid.capacity);
            if (ok) { grid_span_t temporary = grid.value[c]; grid.value[c] = grid.next[c]; grid.next[c] = temporary; }
        }
    }
    numc_zeta_pair_t sum = {0};
    for (unsigned c = 0; ok && c < grid.parts; ++c) {
        sum.part[c] = numf_from_words(grid.value[c].words, grid.value[c].count, scale,
                                       grid.value[c].negative, working);
        ok = sum.part[c] != NULL;
    }
    free(storage);
    if (!ok) { numc_zeta_pair_clear(&sum); return -1; }
    *result = sum; *error = selected_scale + geometric + 4;
    return 1;
}

/* If |z|^256<2^-d, a rounding made at Horner index k is weighted by at most
 * 2^-floor(k*d/256). With coefficient norm below2^M and geometric sum below2^G,
 * its unweighted suffix has norm below2^(M+G). Shortened budgets therefore keep
 * weighted errors below the common peak-relative allowance; the existing quadratic
 * operation-count margin and analytic last-term tail remain explicit. */
static int horner(const numc_dirichlet_t *bank, const numc_zeta_pair_t *argument, unsigned count,
                    double rho, double order, double offset, bool real, bool decreasing, size_t working,
                    numc_zeta_pair_t *result, __int128 *error)
{
    if (!bank || count < 2 || !numc_dirichlet_term(bank, count - 1)) return 0;
    double factor = tail_factor(rho, order, offset, count - 1, decreasing);
    if (!isfinite(factor)) return 0;
    const numf_t *coordinates[2] = {argument->part[0], argument->part[1]};
    numf_t *norm = numf_norm(coordinates, argument->part[1] ? 2 : 1, 64);
    size_t decay = 0;
    bool ok = norm && numf_polylog_decay_work(norm, true, &decay);
    numf_free(norm);
    if (!ok) return -1;
    if (!decay) return 0;
    int geometric = 0, tail_scale = 0;
    frexp(nextafter(1 / nextafter(1 - rho, -INFINITY), INFINITY), &geometric);
    frexp(factor, &tail_scale);
    __int128 maximum = INT64_MIN, peak = INT64_MIN;
    for (unsigned k = 0; k < count; ++k) {
        const numc_zeta_pair_t *coefficient = numc_dirichlet_term(bank, k);
        __int128 magnitude = top(coefficient) + 1;
        if (magnitude > maximum) maximum = magnitude;
        __int128 weighted = magnitude + 2 - (__int128)k * decay / 256;
        if (weighted > peak) peak = weighted;
    }
    numc_zeta_pair_t sum = {0};
    __int128 grid_error = INT64_MIN;
    int fixed = grid_sum(bank, argument, count, real, maximum, peak, geometric, working, &sum, &grid_error);
    if (fixed < 0) return -1;
    for (unsigned remaining = fixed ? 0 : count; ok && remaining; --remaining) {
        unsigned k = remaining - 1;
        __int128 needed = (__int128)working + maximum + geometric - peak - (__int128)k * decay / 256 + 16;
        size_t local = needed < 64 ? 64 : needed > (__int128)working + 32 ? working + 32 : (size_t)needed;
        const numc_zeta_pair_t *coefficient = numc_dirichlet_term(bank, k);
        if (!valid(&sum)) sum = numc_zeta_pair_with_long(coefficient, 1, NUMF_MULTIPLY, local);
        else {
            numc_zeta_pair_t product = numc_zeta_pair_product(&sum, argument, local);
            ok = valid(&product) && replace(&sum, numc_zeta_pair_binary(&product, coefficient, NUMF_ADD, local));
            numc_zeta_pair_clear(&product);
        }
        ok = ok && valid(&sum);
    }
    if (!ok) { numc_zeta_pair_clear(&sum); return -1; }
    const numc_zeta_pair_t *last = numc_dirichlet_term(bank, count - 1);
    __int128 tail = top(last) + tail_scale + 3 - (__int128)(count - 1) * decay / 256;
    unsigned length = 32u - (unsigned)__builtin_clz(count);
    __int128 arithmetic = peak + 2 * length + 48 - (__int128)working;
    if (grid_error > arithmetic) arithmetic = grid_error;
    *result = sum; *error = tail > arithmetic ? tail : arithmetic;
    return 1;
}

/* Return guarded work and an absolute radius, retaining no source or temporary-region address. */
static bool lerch_work(const numf_t *const sources[3][2], bool real, size_t working,
                        numf_t *result[2], __int128 *error)
{
    if (!sources || !result || !error || working < 64 || working > 15936) { errno = EINVAL; return false; }
    for (unsigned k = 0; k < 3; ++k)
        if (!sources[k][0] || !sources[k][1]) { errno = EINVAL; return false; }
    numc_zeta_pair_t argument = copy(sources[0], working + 32), order = copy(sources[1], working + 32);
    numc_zeta_pair_t offset = copy(sources[2], working + 32);
    numc_zeta_pair_t power = numc_zeta_pair_small(1, working), sum = numc_zeta_pair_small(0, working);
    numc_zeta_pair_t base = {0}, value = {0}, term = {0};
    bool ok = valid(&argument) && valid(&order) && valid(&offset) && valid(&power) && valid(&sum);
    double rho = ok ? radius(&argument) : NAN, order_bound = ok ? radius(&order) : NAN;
    double offset_bound = ok ? radius(&offset) : NAN;
    if (!(rho > 0 && rho < .99 && order_bound <= 128 && offset_bound <= 128)) {
        if (ok) errno = ERANGE;
        ok = false;
    }
    unsigned capacity = 16, count = 0;
    if (ok) {
        double demand = ((double)working - 32) / -log2(rho);
        while (capacity < 4096 && capacity < demand) capacity *= 2;
        if (demand <= 4096) count = demand > 2 ? (unsigned)ceil(demand) : 2;
    }
    numc_dirichlet_t *bank = ok ? numc_dirichlet_acquire(&order, &offset, capacity, working) : NULL;
    bool decreasing = ok && real && numf_to_double(order.part[0]) >= 0;
    __int128 peak = INT64_MIN, bound = 0;
    int fast = ok ? horner(bank, &argument, count, rho, order_bound, offset_bound,
                           real, decreasing, working, &term, &bound) : -1;
    bool complete = fast > 0;
    if (complete) { numc_zeta_pair_clear(&sum); sum = term; term = (numc_zeta_pair_t){0}; }
    if (fast < 0) ok = false;
    for (unsigned n = 0; ok && !complete && n < 65536; ++n) {
        const numc_zeta_pair_t *coefficient = numc_dirichlet_term(bank, n);
        if (!coefficient) {
            base = numc_zeta_pair_with_long(&offset, 1, NUMF_MULTIPLY, working + 32);
            if (!valid(&base) || !numf_replace(base.part,
                numf_with_long(offset.part[0], n, NUMF_ADD, working + 32))) { ok = false; break; }
            value = numc_dirichlet_power(&order, &base, NULL, working);
            coefficient = &value;
        }
        if (!valid(coefficient)) { ok = false; break; }
        term = numc_zeta_pair_product(&power, coefficient, working);
        if (!valid(&term)) { ok = false; break; }
        __int128 magnitude = top(&term);
        if (magnitude > peak) peak = magnitude;
        if (!replace(&sum, numc_zeta_pair_binary(&sum, &term, NUMF_ADD, working))) { ok = false; break; }
        double factor = tail_factor(rho, order_bound, offset_bound, n, decreasing);
        if (n && isfinite(factor)) {
            int scale = 0;
            frexp(factor, &scale);
            __int128 tail = magnitude + scale + 2;
            unsigned length = 32u - (unsigned)__builtin_clz(n + 1);
            __int128 arithmetic = peak + 2 * length + 48 - (__int128)working;
            bound = tail > arithmetic ? tail : arithmetic;
            if (tail < top(&sum) - (__int128)working + 32) { complete = true; break; }
        }
        if (!replace(&power, numc_zeta_pair_product(&power, &argument, working))) ok = false;
        numc_zeta_pair_clear(&base); numc_zeta_pair_clear(&value); numc_zeta_pair_clear(&term);
    }
    if (ok && complete && !sum.part[1]) {
        sum.part[1] = numf_small(0, working);
        ok = sum.part[1] != NULL;
    }
    numc_dirichlet_release(bank);
    numc_zeta_pair_clear(&argument); numc_zeta_pair_clear(&order); numc_zeta_pair_clear(&offset);
    numc_zeta_pair_clear(&power); numc_zeta_pair_clear(&base);
    numc_zeta_pair_clear(&value); numc_zeta_pair_clear(&term);
    if (ok && complete) {
        result[0] = sum.part[0]; result[1] = sum.part[1]; *error = bound;
        return true;
    }
    numc_zeta_pair_clear(&sum);
    if (ok) errno = ERANGE;
    return false;
}

/* Reuse checked guarded work while preserving the enclosing family's fresh final decisions. */
bool numc_lerch_work_parts(const numf_t *const sources[3][2], bool real, size_t working,
                           numf_t *result[2], __int128 *error)
{
    if (!sources || !result || !error || working < 64 || working > 15936) { errno = EINVAL; return false; }
    for (unsigned k = 0; k < 3; ++k)
        if (!sources[k][0] || !sources[k][1]) { errno = EINVAL; return false; }
    int cached = cache_load(sources, real, working, result, error);
    if (cached) return cached > 0;
    if (!lerch_work(sources, real, working, result, error)) return false;
    cache_save(sources, real, working, result, *error);
    return true;
}
