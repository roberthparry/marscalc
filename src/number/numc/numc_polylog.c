/**
 * @file numc_polylog.c
 * @brief Native integer polylogarithm work using contracting, logarithmic and reciprocal expansions.
 *
 * Cartesian work retains two finite coordinates and uses the shared real reciprocal-power, zeta,
 * harmonic and Bernoulli generations. The logarithmic expansion is centred at one; reciprocal
 * inversion is centred on the negative real logarithm. No external numerical engine supplies values.
 * This private work module returns arithmetic and omitted-tail radii for its enclosing coordinator.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS
#include "number_clausen.h"
#define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS
#include "number_polylog.h"

typedef struct {
    numf_t *part[2];
} pair_t;

static __int128 maximum(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static unsigned bit_length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static bool zero(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && !view.count;
}

static bool valid(const pair_t *value)
{
    return value->part[0] && value->part[1];
}

static void clear(pair_t *value)
{
    numf_clear(value->part, 2);
}

static __int128 top(const pair_t *value)
{
    return maximum(numf_top(value->part[0]), numf_top(value->part[1]));
}

static bool product(pair_t *result, const pair_t *a, const pair_t *b, size_t working)
{
    pair_t next = {0};
    bool ok;
    if (zero(a->part[1]) && zero(b->part[1])) {
        next.part[0] = numf_binary(a->part[0], b->part[0], NUMF_MULTIPLY, working);
        next.part[1] = next.part[0] ? numf_small(0, working) : NULL;
        ok = valid(&next);
    } else {
        const numf_t *left[2] = {a->part[0], a->part[1]}, *right[2] = {b->part[0], b->part[1]};
        ok = numc_product_work_parts(left, right, working, next.part);
    }
    clear(result); *result = next;
    return ok;
}

static bool add_real(pair_t *value, const numf_t *scalar, size_t working)
{
    return numf_replace(value->part, numf_binary(value->part[0], scalar, NUMF_ADD, working));
}

/* The shared fractional contraction retains the squared norm's three rounded arithmetic errors. */
static bool norm_decay(const pair_t *value, size_t *decay)
{
    numf_t *v[3] = {numf_binary(value->part[0], value->part[0], NUMF_MULTIPLY, 64), NULL, NULL};
    v[1] = v[0] ? numf_binary(value->part[1], value->part[1], NUMF_MULTIPLY, 64) : NULL;
    v[2] = v[1] ? numf_binary(v[0], v[1], NUMF_ADD, 64) : NULL;
    bool ok = v[2] && numf_polylog_decay_work(v[2], true, decay);
    numf_clear(v, 3);
    return ok;
}

static size_t disk_count(unsigned order, size_t working, size_t decay)
{
    size_t low = 1, high = (512 * (working + 48) + decay - 1) / decay;
    if (!high) high = 1;
    while (low < high) {
        size_t middle = low + (high - low) / 2;
        size_t exponent = decay * middle + (size_t)512 * order * (bit_length(middle + 1) - 1);
        if (exponent >= 512 * (working + 48)) high = middle;
        else low = middle + 1;
    }
    return low;
}

/* At |z|<1/sqrt(2), every partial polynomial has norm below four. A full-width
 * Cartesian product/add contributes fewer than64 working ulps; the contracted sum is below256.
 * Reduced-width steps have32 extra bits after their outer-power attenuation, so all22000
 * possible steps add less than one further working ulp. Reciprocal coefficients have64 extra
 * bits; even4096-fold relative powering error leaves them below2^-working-50. Source capture
 * and the squared variable have at least64 and32 extra bits respectively. The generous
 * 2^(32+2*bit_length(working)) working-ulp radius encloses these errors and the proved tail.
 * This permits a smaller actual work budget without changing the final rounding criterion. */
static bool disk(unsigned order, const pair_t *z, bool odd, size_t working, size_t decay,
                   pair_t *result, __int128 *error)
{
    /* A wider seed retains sixteen more guard bits: an ambiguous component otherwise triggers
     * a substantially more expensive half-size refinement of both coordinates. */
    if (working >= 128) working -= working >= 512 ? 48 : 64;
    if (decay > 512 * (working + 48)) decay = 512 * (working + 48);
    size_t count = disk_count(order, working, odd ? 2 * decay : decay);
    size_t stride = odd ? 2 : 1;
    const numf_t *const *rows = numf_polylog_integer_coefficients(order, working, stride * (count - 1) + 1);
    pair_t square = {0};
    if (odd && !product(&square, z, z, working + 32)) { clear(&square); return false; }
    const pair_t *variable = odd ? &square : z;
    pair_t polynomial = {{rows ? numf_with_precision(rows[stride * (count - 1)], 64) : NULL, NULL}};
    polynomial.part[1] = polynomial.part[0] ? numf_small(0, 64) : NULL;
    bool ok = false;
    for (size_t j = count - 1; valid(&polynomial) && j; --j) {
        size_t discarded = stride * decay * (j - 1) / 512;
        size_t local = discarded >= working + 32 ? 64 : working + 32 - discarded;
        if (local < 64) local = 64;
        if (local > working) local = working;
        if (!product(&polynomial, &polynomial, variable, local) ||
            !add_real(&polynomial, rows[stride * (j - 1)], local)) goto done;
    }
    if (!valid(&polynomial) || !product(&polynomial, &polynomial, z, working)) goto done;
    *error = top(z) + 32 + 2 * bit_length(working) - (__int128)working;
    *result = polynomial; polynomial = (pair_t){0}; ok = true;
 done:
    clear(&polynomial); clear(&square);
    return ok;
}

/* Odd and full series share coefficient ownership, variable-precision Horner work and tail bounds. */
int numc_polylog_disk_work(unsigned order, const numf_t *const source[2], bool odd, size_t working,
                           numf_t **result, __int128 *error)
{
    if (!order || order > 4096 || !source || !source[0] || !source[1] || !result || !error ||
        working < 64 || working > 15936) { errno = EINVAL; return -1; }
    pair_t input = {{(numf_t *)source[0], (numf_t *)source[1]}}, answer = {0};
    if (zero(source[0]) && zero(source[1])) {
        answer.part[0] = numf_with_precision(source[0], working);
        answer.part[1] = answer.part[0] ? numf_with_precision(source[1], working) : NULL;
        if (!valid(&answer)) { clear(&answer); return -1; }
        result[0] = answer.part[0]; result[1] = answer.part[1]; *error = INT64_MIN; return 1;
    }
    if (zero(source[1])) {
        int scalar = numf_polylog_series_work(order, source[0], odd, working, answer.part, error);
        if (scalar < 0) return -1;
        if (scalar > 0) {
            answer.part[1] = numf_with_precision(source[1], numf_precision(answer.part[0]));
            if (!answer.part[1]) { clear(&answer); return -1; }
            result[0] = answer.part[0]; result[1] = answer.part[1]; return 1;
        }
    }
    if (top(&input) > 0) return 0;
    size_t decay;
    if (!norm_decay(&input, &decay)) return -1;
    if (decay < 256) return 0;
    if (!disk(order, &input, odd, working, decay, &answer, error)) return -1;
    result[0] = answer.part[0]; result[1] = answer.part[1];
    return 1;
}

/* The selected annulus maps into |log(z)|<3.4<2*pi. Bernoulli tails share the Clausen weights. */
static bool logarithmic(unsigned order, const pair_t *z, const numf_t *const offset[2], size_t working,
                         pair_t *result, __int128 *error)
{
    pair_t u = {0}, square = {0}, polynomial = {0}, logarithm = {0}, negative = {0};
    numf_t *norm[4] = {0}, *factor = NULL;
    bool ok = false;
    if (!numc_elementary_work_parts(offset ? offset[0] : z->part[0], offset ? offset[1] : z->part[1],
                                    offset ? NUMF_LOG1P : NUMF_LOG, working + 32, u.part, u.part + 1)) goto done;
    if (!product(&square, &u, &u, working)) goto done;
    for (unsigned c = 0; c < 2; ++c) square.part[c] = numf_scaled_take(square.part[c], 0, true);
    norm[0] = numf_binary(u.part[0], u.part[0], NUMF_MULTIPLY, 64);
    norm[1] = norm[0] ? numf_binary(u.part[1], u.part[1], NUMF_MULTIPLY, 64) : NULL;
    norm[2] = norm[1] ? numf_binary(norm[0], norm[1], NUMF_ADD, 64) : NULL;
    norm[3] = norm[2] ? numf_with_long(norm[2], 38, NUMF_DIVIDE, 64) : NULL;
    for (unsigned k = 0; norm[3] && k < 2; ++k)
        if (!numf_replace(norm + 3, numf_binary(norm[3], norm[3], NUMF_MULTIPLY, 64))) goto done;
    if (!norm[3]) goto done;
    __int128 contraction = numf_top(norm[3]);
    if (contraction >= 0) { errno = ERANGE; goto done; }
    size_t decay = (size_t)-contraction;
    if (decay > 4 * (working + 64)) decay = 4 * (working + 64);
    size_t count = (4 * (working + 64) + decay - 1) / decay;
    if (!count) count = 1;
    clausen_expansion_view_t rows;
    if (!numf_clausen_expansion_borrow(order, false, working, count, &rows)) goto done;
    const numf_t *const *lower = numf_polylog_lower_borrow(order, working);
    if (!lower) goto done;
    polynomial.part[0] = numf_with_precision(rows.tail[count - 1], 64);
    polynomial.part[1] = polynomial.part[0] ? numf_small(0, 64) : NULL;
    for (size_t j = count - 1; valid(&polynomial) && j; --j) {
        size_t discarded = decay * (j - 1) / 4;
        size_t local = discarded >= working + 32 ? 64 : working + 32 - discarded;
        if (local < 64) local = 64;
        if (local > working) local = working;
        if (!product(&polynomial, &polynomial, &square, local) ||
            !add_real(&polynomial, rows.tail[j - 1], local)) goto done;
    }
    if (!valid(&polynomial) || !product(&polynomial, &polynomial, &square, working)) goto done;
    for (unsigned c = 0; c < 2; ++c) negative.part[c] = numf_scaled(u.part[c], 0, true, working + 32);
    if (!valid(&negative) || !numc_elementary_work_parts(negative.part[0], negative.part[1], NUMF_LOG,
                                                        working + 32, logarithm.part, logarithm.part + 1)) goto done;
    for (unsigned c = 0; c < 2; ++c) {
        if (!numf_replace(polynomial.part + c,
                          numf_binary(polynomial.part[c], logarithm.part[c], NUMF_SUBTRACT, working))) goto done;
        numf_t *linear = numf_with_long(u.part[c], 2 * (long)order, NUMF_DIVIDE, working);
        bool added = linear && numf_replace(polynomial.part + c,
                                            numf_binary(polynomial.part[c], linear, NUMF_SUBTRACT, working));
        numf_free(linear);
        if (!added) goto done;
    }
    if (!add_real(&polynomial, rows.harmonic, working)) goto done;
    numf_view_t pole;
    if (!numf_borrow(rows.pole, &pole)) goto done;
    factor = numf_scaled(rows.pole, 0, pole.negative, working);
    if (!factor) goto done;
    for (unsigned c = 0; c < 2; ++c)
        if (!numf_replace(polynomial.part + c,
                          numf_binary(polynomial.part[c], factor, NUMF_MULTIPLY, working))) goto done;
    __int128 peak = maximum(0, top(&polynomial));
    for (size_t j = order - 1; j; --j) {
        if (!product(&polynomial, &polynomial, &u, working) || !add_real(&polynomial, lower[j - 1], working))
            goto done;
        peak = maximum(peak, top(&polynomial));
    }
    *error = maximum(peak + 80 + 2 * bit_length(working) - (__int128)working,
                      10 - (__int128)(decay * (count + 1) / 4));
    *result = polynomial; polynomial = (pair_t){0}; ok = true;
 done:
    clear(&u); clear(&square); clear(&polynomial); clear(&logarithm); clear(&negative);
    numf_clear(norm, 4); numf_free(factor);
    return ok;
}

/* Li_n(z)+(-1)^n*Li_n(1/z)=-2*P_n(log(-z)); P_n is the shared eta polynomial. */
static bool reciprocal(unsigned order, const pair_t *z, size_t working, pair_t *result, __int128 *error)
{
    pair_t one = {{numf_small(1, working + 32), numf_small(0, working + 32)}};
    pair_t inverse = {0}, li = {0}, negative = {0}, logarithm = {0}, square = {0}, polynomial = {0};
    bool ok = false;
    const numf_t *a[2] = {one.part[0], one.part[1]}, *b[2] = {z->part[0], z->part[1]};
    if (!valid(&one) || !numc_quotient_work_parts(a, b, working + 32, inverse.part) ||
        numc_polylog_disk_work(order, (const numf_t *const *)inverse.part, false, working, li.part, error) != 1)
        goto done;
    for (unsigned c = 0; c < 2; ++c) negative.part[c] = numf_scaled(z->part[c], 0, true, working + 32);
    if (!valid(&negative) || !numc_elementary_work_parts(negative.part[0], negative.part[1], NUMF_LOG,
                                                        working + 32, logarithm.part, logarithm.part + 1) ||
        !product(&square, &logarithm, &logarithm, working)) goto done;
    const numf_t *const *rows = numf_clausen_inversion_borrow(order, working);
    size_t count = order / 2 + 1;
    polynomial.part[0] = rows ? numf_with_precision(rows[count - 1], working) : NULL;
    polynomial.part[1] = polynomial.part[0] ? numf_small(0, working) : NULL;
    __int128 peak = valid(&polynomial) ? maximum(0, top(&polynomial)) : 0;
    for (size_t j = count - 1; valid(&polynomial) && j; --j) {
        if (!product(&polynomial, &polynomial, &square, working) || !add_real(&polynomial, rows[j - 1], working))
            goto done;
        peak = maximum(peak, top(&polynomial));
    }
    if (!valid(&polynomial) || ((order & 1) && !product(&polynomial, &polynomial, &logarithm, working))) goto done;
    for (unsigned c = 0; c < 2; ++c) {
        polynomial.part[c] = numf_scaled_take(polynomial.part[c], 1, true);
        if (!(order & 1)) li.part[c] = numf_scaled_take(li.part[c], 0, true);
        if (!numf_replace(polynomial.part + c,
                          numf_binary(polynomial.part[c], li.part[c], NUMF_ADD, working))) goto done;
    }
    peak = maximum(peak, top(&polynomial));
    *error = maximum(*error + 4, peak + 80 + 2 * bit_length(working) - (__int128)working);
    *result = polynomial; polynomial = (pair_t){0}; ok = true;
 done:
    clear(&one); clear(&inverse); clear(&li); clear(&negative); clear(&logarithm); clear(&square); clear(&polynomial);
    return ok;
}

static bool general(unsigned order, const pair_t *z, const numf_t *const offset[2], size_t working,
                     pair_t *result, __int128 *error)
{
    const numf_t *source[2] = {z->part[0], z->part[1]};
    int attempt = numc_polylog_disk_work(order, source, false, working, result->part, error);
    if (attempt) return attempt > 0;
    return top(z) >= 2 ? reciprocal(order, z, working, result, error) :
                        logarithmic(order, z, offset, working, result, error);
}

/* Original-source capture and final rounding remain outside this shared finite work kernel. */
bool numc_polylog_integer_work(unsigned order, const numf_t *const source[2], const numf_t *const offset[2],
                                size_t working, numf_t **result, __int128 *error)
{
    if (order < 3 || order > 4096 || !source || !source[0] || !source[1] || !result || !error ||
        working < 64 || working > 15936) { errno = EINVAL; return false; }
    pair_t z = {{(numf_t *)source[0], (numf_t *)source[1]}}, value = {0};
    bool ok;
    if (zero(source[0]) && zero(source[1])) {
        value.part[0] = numf_with_precision(source[0], working);
        value.part[1] = value.part[0] ? numf_with_precision(source[1], working) : NULL;
        *error = INT64_MIN; ok = valid(&value);
    } else if (zero(source[1])) {
        numf_view_t axis;
        if (!numf_borrow(source[0], &axis)) return false;
        if (axis.count == 1 && axis.words[0] == 1 && !axis.scale &&
            (axis.negative || !offset || (zero(offset[0]) && zero(offset[1])))) {
            __int128 radius = 0;
            const numf_t *zeta = numf_clausen_positive_borrow(order, working + 64, &radius);
            value.part[0] = zeta ? numf_with_precision(zeta, working) : NULL;
            if (value.part[0] && axis.negative) {
                numf_t *scaled = numf_scaled(zeta, 1 - (int64_t)order, false, working);
                ok = scaled && numf_replace(value.part, numf_binary(value.part[0], scaled, NUMF_SUBTRACT, working));
                numf_free(scaled);
                if (!ok) { clear(&value); return false; }
                value.part[0] = numf_scaled_take(value.part[0], 0, true);
            }
            value.part[1] = value.part[0] ? numf_with_precision(source[1], working) : NULL;
            if (!zeta) { clear(&value); return false; }
            *error = maximum(radius + 4, numf_top(zeta) + 8 - (__int128)working);
            ok = valid(&value);
        } else ok = general(order, &z, offset, working, &value, error);
    } else ok = general(order, &z, offset, working, &value, error);
    if (ok) { result[0] = value.part[0]; result[1] = value.part[1]; }
    else clear(&value);
    return ok;
}
