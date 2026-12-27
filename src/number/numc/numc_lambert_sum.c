/**
 * @file numc_lambert_sum.c
 * @brief Native finite-pair Lambert sections and positive bounds for contracting omitted tails.
 *
 * The owning public coordinator supplies original-source captures and performs final independently
 * widened agreement. This implementation reuses native Cartesian products, logarithms and integer
 * polylogarithms inside one temporary frame. Non-positive orders share one Eulerian coefficient bank
 * per call. Positive geometric/polynomial majorants decide infinite termination independently of any
 * cancellation in the computed sum. No reference numerical engine or process precision change is used.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS
#include "number_polylog.h"
#define MARS_NUMBER_LAMBERT_SUM_INTERNAL_ACCESS
#include "number_lambert_sum.h"
#define MARS_NUMC_ZETA_INTERNAL_ACCESS
#include "numc_zeta.h"

typedef numc_zeta_pair_t pair_t;

static bool valid(const pair_t *value)
{
    return value->part[0] != NULL;
}

static bool replace(pair_t *value, pair_t next)
{
    if (!valid(&next)) { numc_zeta_pair_clear(&next); return false; }
    numc_zeta_pair_clear(value); *value = next; return true;
}

static __int128 top(const pair_t *value)
{
    __int128 real = numf_top(value->part[0]);
    __int128 imaginary = value->part[1] ? numf_top(value->part[1]) : INT64_MIN;
    return real > imaginary ? real : imaginary;
}

static pair_t copy(const numf_t *const source[2], size_t working)
{
    pair_t result = {{numf_with_precision(source[0], working), NULL}};
    if (result.part[0] && numf_top(source[1]) != INT64_MIN)
        result.part[1] = numf_with_precision(source[1], working);
    if (numf_top(source[1]) != INT64_MIN && !result.part[1]) numc_zeta_pair_clear(&result);
    return result;
}

static pair_t power(const pair_t *base, unsigned exponent, size_t working)
{
    if (!base->part[1]) return (pair_t){{numf_integer_power_work(base->part[0], exponent, working), NULL}};
    if (!exponent) return numc_zeta_pair_small(1, working);
    if (exponent == 1) {
        pair_t result = {{numf_with_precision(base->part[0], working), NULL}};
        if (result.part[0] && base->part[1]) result.part[1] = numf_with_precision(base->part[1], working);
        if (base->part[1] && !result.part[1]) numc_zeta_pair_clear(&result);
        return result;
    }
    if (exponent == 2) return numc_zeta_pair_product(base, base, working);
    if (exponent == 3) {
        pair_t square = numc_zeta_pair_product(base, base, working), result = {0};
        if (valid(&square)) result = numc_zeta_pair_product(&square, base, working);
        numc_zeta_pair_clear(&square); return result;
    }
    pair_t result = {{numf_with_precision(base->part[0], working), numf_with_precision(base->part[1], working)}};
    bool ok = valid(&result) && result.part[1];
    for (int bit = 30 - (int)__builtin_clz(exponent); ok && bit >= 0; --bit) {
        ok = replace(&result, numc_zeta_pair_product(&result, &result, working));
        if (ok && ((exponent >> bit) & 1u)) ok = replace(&result, numc_zeta_pair_product(&result, base, working));
    }
    if (!ok) numc_zeta_pair_clear(&result);
    return result;
}

/* All positive Eulerian coefficients through32! fit unsigned128 bits. Build the complete
 * exact row without floating temporaries, then capture each coefficient once at working>=128. */
static bool coefficients(unsigned degree, size_t working, numf_t **values)
{
    unsigned __int128 row[32];
    num_lambert_coefficients(degree, row);
    unsigned count = degree ? degree : 1;
    for (unsigned j = 0; j < count; ++j) {
        uint64_t words[2] = {(uint64_t)row[j], (uint64_t)(row[j] >> 64)};
        values[j] = numf_from_words(words, words[1] ? 2 : 1, 0, false, working);
        if (!values[j]) return false;
    }
    return true;
}

/* For an exact binary power v=2^-m,1/(1-v) has a repeating bit every m positions.
 * Retaining p+3 significand bits leaves a positive omitted tail smaller than one grid unit
 * (m>=2). Every non-zero distance to a p-bit rounding boundary is at least one grid unit;
 * a proved positive infinitesimal therefore resolves exact midpoint cases. The m=1 value is
 * exactly2. A64-bit period quotient fills entire words, including periods not dividing64. */
static int binary_geometric(const numf_t *source, bool multiply_source, size_t working, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(source, &view)) return -1;
    if (view.negative || view.count != 1 || view.words[0] != 1 || view.scale >= 0) return 0;
    uint64_t step = -(uint64_t)view.scale;
    numf_t *value;
    if (step == 1) value = numf_small(2, working);
    else {
        size_t grid = working + 2, count = (grid + 64) / 64;
        uint64_t words[count];
        if (step < 64) {
            uint64_t period = UINT64_MAX / ((UINT64_C(1) << step) - 1);
            unsigned residue = 64u % (unsigned)step, phase = (unsigned)(grid % step);
            for (size_t j = 0; j < count; ++j) {
                words[j] = phase >= residue ? period << (phase - residue) :
                    (period >> (residue - phase)) | (UINT64_C(1) << (64 - residue + phase));
                phase = phase >= residue ? phase - residue : phase + (unsigned)step - residue;
            }
            if (grid % 64 != 63) words[count - 1] &= (UINT64_C(1) << (grid % 64 + 1)) - 1;
        } else {
            memset(words, 0, sizeof(words));
            for (size_t bit = grid;;) {
                words[bit / 64] |= UINT64_C(1) << (bit % 64);
                if (bit < step) break;
                bit -= step;
            }
        }
        value = numf_round_tail(words, count, -(int64_t)grid, false, working, 1);
    }
    if (value && multiply_source) value = numf_scaled_take(value, view.scale, false);
    if (!value) return -1;
    *result = value; return 1;
}

static pair_t rational_polylog(const pair_t *source, unsigned degree, numf_t *const *bank, size_t working)
{
    pair_t one = {{bank[0], NULL}};
    if (degree <= 1) {
        if (!degree && !source->part[1]) {
            pair_t binary = {0};
            int status = binary_geometric(source->part[0], true, working, binary.part);
            if (status < 0) return binary;
            if (status > 0) return binary;
        }
        pair_t denominator = numc_zeta_pair_binary(&one, source, NUMF_SUBTRACT, working), divisor = {0}, result = {0};
        if (valid(&denominator) && top(&denominator) == INT64_MIN) errno = EDOM;
        else if (valid(&denominator)) {
            if (degree) divisor = numc_zeta_pair_product(&denominator, &denominator, working);
            const pair_t *bottom = degree ? &divisor : &denominator;
            if (valid(bottom)) result = numc_zeta_pair_quotient(source, bottom, working);
        }
        numc_zeta_pair_clear(&denominator); numc_zeta_pair_clear(&divisor);
        return result;
    }
    unsigned highest = degree ? degree - 1 : 0;
    pair_t value = {{numf_with_precision(bank[highest], working), NULL}};
    bool ok = valid(&value);
    for (unsigned j = highest; ok && j; --j) {
        if (!source->part[1]) {
            pair_t next = {{numf_product_sum(value.part[0], source->part[0], bank[j - 1], bank[0],
                false, working), NULL}};
            ok = replace(&value, next);
            continue;
        }
        pair_t coefficient = {{bank[j - 1], NULL}};
        ok = replace(&value, numc_zeta_pair_product(&value, source, working)) &&
             replace(&value, numc_zeta_pair_binary(&value, &coefficient, NUMF_ADD, working));
    }
    pair_t denominator = {0}, divisor = {0}, result = {0};
    if (ok && valid(&one)) denominator = numc_zeta_pair_binary(&one, source, NUMF_SUBTRACT, working);
    if (valid(&denominator) && top(&denominator) == INT64_MIN) { errno = EDOM; ok = false; }
    if (ok && valid(&denominator)) divisor = power(&denominator, degree + 1, working);
    if (valid(&divisor) && replace(&value, numc_zeta_pair_product(&value, source, working)))
        result = numc_zeta_pair_quotient(&value, &divisor, working);
    numc_zeta_pair_clear(&denominator);
    numc_zeta_pair_clear(&divisor); numc_zeta_pair_clear(&value);
    return result;
}

static pair_t elementary(const pair_t *source, numf_math_t operation, const numf_t *zero, size_t working)
{
    pair_t result = {0};
    if (!source->part[1] && (operation != NUMF_LOG || !numf_signbit(source->part[0]))) {
        result.part[0] = numf_eval_work(operation, source->part[0], working);
        return result;
    }
    bool ok = numc_elementary_work_parts(source->part[0], source->part[1] ? source->part[1] : zero,
        operation, working, result.part, result.part + 1);
    if (!ok) numc_zeta_pair_clear(&result);
    return result;
}

/* Analytic continuation is shared with the existing original-source polylogarithm controllers. */
static pair_t positive_polylog(const pair_t *source, unsigned order, bool cartesian,
                                numf_t *zero, numf_t *negative_zero, size_t working, bool enclosed)
{
    const numf_t *parts[2] = {source->part[0], source->part[1] ? source->part[1] :
        cartesian ? zero : negative_zero};
    pair_t result = {0};
    if (order == 1) {
        pair_t negative = {{numf_scaled(parts[0], 0, true, working),
                            numf_scaled(parts[1], 0, true, working)}};
        if (negative.part[0] && negative.part[1]) result = elementary(&negative, NUMF_LOG1P, zero, working);
        for (unsigned c = 0; c < 2; ++c)
            if (result.part[c]) result.part[c] = numf_scaled_take(result.part[c], 0, true);
        numc_zeta_pair_clear(&negative);
        return result;
    }
    /* On the real interval (1/2,1), reflection reduces Li_2 to a much shorter germ.
     * The established real controller encloses its own reduction and logarithms. This
     * dispatch is outside the separately bounded disk policy and retains wider retries. */
    if (order == 2 && !source->part[1]) {
        double point = numf_to_double(source->part[0]);
        if (point > .5 && point < 1) {
            numr_t original = numr_from_float(source->part[0]);
            if (numr_kind(&original) != NUMR_INVALID)
                result.part[0] = numf_dilog_real(&original, working + (enclosed ? 64 : 0));
            numr_destroy(&original);
            return result;
        }
    }
    __int128 error;
    numf_t *captured[2] = {0};
    const numf_t *arguments[2] = {parts[0], parts[1]};
    if (enclosed) {
        for (unsigned c = 0; c < 2; ++c) {
            captured[c] = numf_with_precision(parts[c], working + 96);
            if (!captured[c]) { numf_clear(captured, 2); return result; }
            arguments[c] = captured[c];
        }
    }
    int disk = numc_polylog_disk_work(order, arguments, false, working + (enclosed ? 64 : 0), result.part, &error);
    numf_clear(captured, 2);
    if (disk < 0 || disk > 0) return result;
    if (enclosed) { errno = ERANGE; return result; }
    if (order >= 3) {
        if (!numc_polylog_integer_work(order, parts, NULL, working, result.part, &error))
            numc_zeta_pair_clear(&result);
        return result;
    }
    numc_t *argument = numc_capture_floats(parts[0], parts[1]);
    number_t input = num_complex_publish(argument);
    number_t value = num_is_valid(input) ? num_dilog_precision(input, working) : (number_t){0};
    if (num_is_valid(value)) {
        const numc_t *answer = num_payload(&value);
        result.part[0] = numr_float_copy(numc_component(answer, NUMC_REAL), working);
        result.part[1] = result.part[0] ? numr_float_copy(numc_component(answer, NUMC_IMAGINARY), working) : NULL;
        if (!result.part[1]) numc_zeta_pair_clear(&result);
    }
    num_destroy(&input); num_destroy(&value);
    return result;
}

/* Integer and half-integer powers retain exact structural information and original cut-bank zeros. */
static pair_t initial_power(const pair_t *base, const pair_t *coordinate, const numf_t *const source[2],
                            const numf_t *zero, size_t working, unsigned enclosure)
{
    pair_t initial = {0};
    double integer = !coordinate->part[1] && numf_is_integer(coordinate->part[0]) ?
        numf_to_double(coordinate->part[0]) : INFINITY;
    double exponent = integer;
    if (fabs(integer) <= 100000) initial = power(base, (unsigned)fabs(integer), working);
    else {
        numf_t *twice = !coordinate->part[1] ? numf_scaled(coordinate->part[0], 1, false, working) : NULL;
        double half = twice && numf_is_integer(twice) ? numf_to_double(twice) : INFINITY;
        numf_free(twice);
        pair_t source_base = {{(numf_t *)source[0], (numf_t *)source[1]}};
        if (fabs(half) <= 100000) {
            pair_t root = elementary(&source_base, NUMF_MATH_SQRT, zero, working);
            if (valid(&root)) initial = power(&root, (unsigned)fabs(half), working);
            numc_zeta_pair_clear(&root);
            exponent = half;
        } else if ((enclosure == 5 || enclosure == 6) && !coordinate->part[1]) {
            numf_t *scaled = numf_scaled(coordinate->part[0], 4, false, working);
            unsigned sixteenths = scaled ? (unsigned)numf_to_double(scaled) : 0;
            numf_free(scaled);
            pair_t root = copy(source, working);
            bool ok = valid(&root);
            for (unsigned j = 0; ok && j < 4; ++j)
                ok = replace(&root, elementary(&root, NUMF_MATH_SQRT, zero, working));
            if (ok) initial = power(&root, sixteenths, working);
            numc_zeta_pair_clear(&root);
            exponent = 0;
        } else if (enclosure == 1 && !coordinate->part[1] && numf_top(source[1]) == INT64_MIN) {
            int status = numf_lambert_binary_power_work(source[0], coordinate->part[0], working, initial.part);
            if (!status) errno = ERANGE;
            exponent = 0;
        } else {
            pair_t logarithm = elementary(&source_base, NUMF_LOG, zero, working), product = {0};
            if (valid(&logarithm)) product = numc_zeta_pair_product(coordinate, &logarithm, working);
            if (valid(&product)) initial = elementary(&product, NUMF_EXP, zero, working);
            numc_zeta_pair_clear(&logarithm); numc_zeta_pair_clear(&product);
            exponent = 0;
        }
    }
    if (valid(&initial) && exponent < 0) {
        pair_t one = numc_zeta_pair_small(1, working);
        if (!valid(&one) || !replace(&initial, numc_zeta_pair_quotient(&one, &initial, working)))
            numc_zeta_pair_clear(&initial);
        numc_zeta_pair_clear(&one);
    }
    return initial;
}

/* q^(h/2+delta)=q^(h/2)*exp(delta*log(q)) retains a tiny original phase before any
 * subtraction of pi-sized quantities. The anchor's exact axis and original base bank survive. */
static pair_t offset_initial_power(const pair_t *base, const numf_t *const offset[2], int twice_anchor,
                                    const numf_t *const source[2], const numf_t *zero, size_t working)
{
    pair_t anchor = {{numf_small(twice_anchor, working), NULL}}, delta = copy(offset, working);
    if (anchor.part[0]) anchor.part[0] = numf_scaled_take(anchor.part[0], -1, false);
    pair_t initial = valid(&anchor) ? initial_power(base, &anchor, source, zero, working, 0) : (pair_t){0};
    pair_t original_base = {{(numf_t *)source[0], (numf_t *)source[1]}};
    pair_t logarithm = elementary(&original_base, NUMF_LOG, zero, working), product = {0}, correction = {0};
    if (valid(&delta) && valid(&logarithm)) product = numc_zeta_pair_product(&delta, &logarithm, working);
    if (valid(&product)) correction = elementary(&product, NUMF_EXP, zero, working);
    if (!valid(&correction) || !valid(&initial) ||
        !replace(&initial, numc_zeta_pair_product(&initial, &correction, working))) numc_zeta_pair_clear(&initial);
    numc_zeta_pair_clear(&anchor); numc_zeta_pair_clear(&delta); numc_zeta_pair_clear(&logarithm);
    numc_zeta_pair_clear(&product); numc_zeta_pair_clear(&correction);
    return initial;
}

/* Four nextafter steps cover the64-bit norm and its conversion. The pilot never supplies result digits. */
static double radius(const pair_t *value)
{
    if (!value->part[1] || numf_top(value->part[1]) == INT64_MIN) {
        double result = fabs(numf_to_double(value->part[0]));
        if (numf_top(value->part[0]) != INT64_MIN)
            for (unsigned j = 0; j < 4; ++j) result = nextafter(result, INFINITY);
        return result;
    }
    const numf_t *parts[2] = {value->part[0], value->part[1]};
    numf_t *norm = numf_norm(parts, parts[1] ? 2 : 1, 64);
    if (!norm) return NAN;
    bool nonzero = numf_top(norm) != INT64_MIN;
    double result = numf_to_double(norm);
    numf_free(norm);
    if (nonzero) for (unsigned j = 0; j < 4; ++j) result = nextafter(result, INFINITY);
    return result;
}

/* For d=n+|z| and n>=2*r, the polynomial growth is at most1+2*r/n.
 * Li_(-m)(w)<=m!*|w|/(1-|w|)^(m+1); non-negative orders use the m=0 bound.
 * Therefore every omitted term is bounded by the current positive envelope times R/(1-R).
 * The16-bit allowance covers the few binary64 bound operations and logarithmic evaluations. */
static bool tail_small(const pair_t *w, const pair_t *sum, double q_size, double z_size,
                       size_t n, unsigned weight, int order, size_t working)
{
    if (!n || n < 2 * weight || !(q_size < 1) || !isfinite(z_size)) return false;
    double rho = radius(w);
    if (!(rho < 1)) return false;
    double growth = nextafter(1 + nextafter(2.0 * weight / (double)n, INFINITY), INFINITY);
    double ratio = nextafter(q_size * growth, INFINITY);
    if (!(ratio < 1)) return false;
    __int128 source_top = top(w), sum_top = top(sum);
    if (source_top == INT64_MIN) return true;
    if (sum_top == INT64_MIN) return false;
    unsigned degree = order < 0 ? (unsigned)-order : 0;
    double distance = nextafter((double)n + z_size, INFINITY);
    double bound = (double)(source_top - sum_top) + weight * log2(distance) -
        (degree + 1) * log2(nextafter(1 - rho, -INFINITY)) +
        log2(nextafter(ratio / nextafter(1 - ratio, -INFINITY), INFINITY)) + 16;
    for (unsigned j = 2; j <= degree; ++j) bound += log2((double)j);
    return bound < -(double)working - 32;
}

/* The finite identity subtracts v^N*Phi(v,-r,z+N) before multiplication by u^k.
 * Admission keeps the base away from one and finite sections longer than32 terms; independently
 * wider coordinator passes retain any cancellation in the complex polynomial or finite difference. */
static pair_t geometric_moment(const pair_t *v, const pair_t *z, unsigned weight, size_t working)
{
    if (!weight && !v->part[1]) {
        pair_t binary = {0};
        int status = binary_geometric(v->part[0], false, working, binary.part);
        if (status) return binary;
    }
    pair_t one = numc_zeta_pair_small(1, working);
    pair_t denominator = valid(&one) ? numc_zeta_pair_binary(&one, v, NUMF_SUBTRACT, working) : (pair_t){0};
    pair_t numerator = {0}, bottom = {0}, result = {0};
    if (!weight) {
        if (valid(&denominator)) result = numc_zeta_pair_quotient(&one, &denominator, working);
    } else if (valid(&denominator)) {
        numerator = numc_zeta_pair_product(z, &denominator, working);
        if (valid(&numerator) && replace(&numerator, numc_zeta_pair_binary(&numerator, v, NUMF_ADD, working))) {
            if (weight == 1) bottom = numc_zeta_pair_product(&denominator, &denominator, working);
            else {
                /* (z*d+v)^2+v is the shifted-square numerator, d=1-v. */
                pair_t square = numc_zeta_pair_product(&numerator, &numerator, working);
                if (valid(&square)) {
                    if (!replace(&numerator, numc_zeta_pair_binary(&square, v, NUMF_ADD, working)))
                        numc_zeta_pair_clear(&numerator);
                }
                else numc_zeta_pair_clear(&numerator);
                numc_zeta_pair_clear(&square);
                bottom = valid(&numerator) ? power(&denominator, 3, working) : (pair_t){0};
            }
            if (valid(&bottom) && valid(&numerator)) result = numc_zeta_pair_quotient(&numerator, &bottom, working);
        }
    }
    numc_zeta_pair_clear(&one); numc_zeta_pair_clear(&denominator);
    numc_zeta_pair_clear(&numerator); numc_zeta_pair_clear(&bottom);
    return result;
}

/* Beyond a remote finite endpoint, Li_(-d) is bounded by d!*|w|*2^(d+1).
 * For N>=2*r, the following terms grow by at most |q|*(1+2*r/N).
 * A positive bound below2^(-working-32) of the existing prefix permits the
 * infinite geometric moment and shorter coefficients without forming q^(k*N).
 * Sixteen spare bits cover bound arithmetic; no pilot digits enter output. */
static bool remote_endpoint_small(const pair_t *u, const pair_t *prefix, double q, double z,
                                    unsigned weight, unsigned degree, size_t count, size_t working)
{
    if (top(prefix) == INT64_MIN || count < 2 * weight || !(q < 1) || !isfinite(z)) return false;
    double ratio = q * (1 + 2.0 * weight / count);
    if (!(ratio < .95)) return false;
    double bound = (double)(top(u) - top(prefix)) + count * log2(q) + degree + 1 +
        weight * log2(count + z + 1) - log2(1 - ratio) + 16;
    for (unsigned j = 2; j <= degree; ++j) bound += log2(j);
    return bound < -(double)working - 32;
}

static int transposed_tail(const pair_t *q, const pair_t *u, const pair_t *z, const pair_t *prefix,
                            unsigned weight, int order, size_t count, bool bounded_positive,
                            size_t working, pair_t *out)
{
    if (weight > 2) return 0;
    double q_size = radius(q), u_size = radius(u), z_size = radius(z);
    if (!(q_size < .9375) || !(u_size < .5) || !isfinite(z_size)) return 0;
    double moment_bound = weight * log2(fmax(1, z_size)) - (weight + 1) * log2(1 - q_size) + 16;
    if (weight == 2) moment_bound += 1;
    pair_t base = {0}, factor = {0}, sum = numc_zeta_pair_small(0, working);
    pair_t step = {0}, endpoint = {0}, shifted = {0};
    const numf_t *q_parts[2] = {q->part[0], q->part[1]}, *u_parts[2] = {u->part[0], u->part[1]};
    base.part[0] = numf_with_precision(q_parts[0], working);
    if (base.part[0] && q_parts[1]) base.part[1] = numf_with_precision(q_parts[1], working);
    factor.part[0] = numf_with_precision(u_parts[0], working);
    if (factor.part[0] && u_parts[1]) factor.part[1] = numf_with_precision(u_parts[1], working);
    unsigned degree = order < 0 ? (unsigned)-order : 0;
    bool finite = count != SIZE_MAX, finished = false;
    if (finite && remote_endpoint_small(u, prefix, q_size, z_size, weight, degree, count, working)) finite = false;
    bool ok = valid(&base) && valid(&factor) && valid(&sum) && (!q_parts[1] || base.part[1]) &&
              (!u_parts[1] || factor.part[1]);
    if (ok && finite) {
        step = power(q, (unsigned)count, working);
        if (valid(&step)) {
            const numf_t *parts[2] = {step.part[0], step.part[1]};
            endpoint.part[0] = numf_with_precision(parts[0], working);
            if (endpoint.part[0] && parts[1]) endpoint.part[1] = numf_with_precision(parts[1], working);
        }
        shifted = numc_zeta_pair_shift(z, (long)count, working);
        ok = valid(&step) && valid(&endpoint) && valid(&shifted) && (!step.part[1] || endpoint.part[1]);
    }
    for (unsigned k = 1; ok && k <= 4096; ++k) {
        if (!number_work_step("Lambert transposed terms")) { ok = false; break; }
        size_t coefficient_work = working;
        if (bounded_positive && !finite) {
            __int128 reference_top = top(prefix);
            if (top(&sum) > reference_top) reference_top = top(&sum);
            unsigned integer_bits = 32u - (unsigned)__builtin_clz(k);
            __int128 required = (__int128)working + top(&factor) - reference_top + degree * integer_bits + 32;
            if (reference_top != INT64_MIN && required < (__int128)working)
                coefficient_work = required < 64 ? 64 : (size_t)required;
        }
        /* In the bounded positive region, |Phi(v,-r,z)|<2^18 and its local
         * arithmetic uses fewer than2^6 relative ulps. The32-bit allowance plus the
         * explicit u^k*k^degree factor keeps all4096 shortened contributions within
         * 2^4 full-working relative ulps, far inside the coordinator's2^48 radius. */
        pair_t moment = geometric_moment(&base, z, weight, coefficient_work), term = {0};
        if (valid(&moment) && finite) {
            pair_t beyond = geometric_moment(&base, &shifted, weight, working), product = {0};
            if (valid(&beyond)) product = numc_zeta_pair_product(&beyond, &endpoint, working);
            ok = valid(&product) && replace(&moment, numc_zeta_pair_binary(&moment, &product, NUMF_SUBTRACT, working));
            numc_zeta_pair_clear(&beyond); numc_zeta_pair_clear(&product);
        }
        if (ok && valid(&moment)) term = numc_zeta_pair_product(&moment, &factor, working);
        numf_t *integer = order ? numf_small((long)k, working) : NULL;
        numf_t *scale = integer ? numf_integer_power_work(integer, (unsigned)abs(order), working) : NULL;
        if (valid(&term) && (!order || scale)) {
            if (order < 0) ok = replace(&term, numc_zeta_pair_scale(&term, scale, working));
            else if (order > 0) {
                pair_t denominator = {{scale, NULL}};
                ok = replace(&term, numc_zeta_pair_quotient(&term, &denominator, working));
            }
            if (ok) ok = replace(&sum, numc_zeta_pair_binary(&sum, &term, NUMF_ADD, working));
        } else ok = false;
        numf_free(integer); numf_free(scale); numc_zeta_pair_clear(&moment); numc_zeta_pair_clear(&term);
        __int128 target_top = top(prefix);
        if (top(&sum) > target_top) target_top = top(&sum);
        if (ok && k >= 2 * degree && target_top != INT64_MIN) {
            double growth = nextafter(1 + nextafter(2.0 * degree / k, INFINITY), INFINITY);
            double ratio = nextafter(u_size * growth, INFINITY);
            double bound = (double)(top(&factor) - target_top) + degree * log2(k) + moment_bound +
                log2(nextafter(ratio / nextafter(1 - ratio, -INFINITY), INFINITY));
            if (ratio < 1 && bound < -(double)working - 32) { finished = true; break; }
        }
        if (ok) ok = replace(&base, numc_zeta_pair_product(&base, q, working)) &&
                      replace(&factor, numc_zeta_pair_product(&factor, u, working));
        if (ok && finite) ok = replace(&endpoint, numc_zeta_pair_product(&endpoint, &step, working));
    }
    if (ok && finished) { *out = sum; sum = (pair_t){0}; }
    numc_zeta_pair_clear(&base); numc_zeta_pair_clear(&factor); numc_zeta_pair_clear(&sum);
    numc_zeta_pair_clear(&step); numc_zeta_pair_clear(&endpoint); numc_zeta_pair_clear(&shifted);
    if (!ok) return -1;
    if (!finished) { errno = ERANGE; return -1; }
    return 1;
}

/* For a binary base of magnitude two or one half, a three-term Li_0 section is
 * -a*P'(a)/P(a),P(a)=(1-a)*(1-b*a)*(1-b*b*a). Reversing a half-base
 * section makes b=+/-2 and scales a by1/4. Small exact integer coefficients
 * and fused Horner work avoid constructing all three separate quotients. */
static int three_binary_terms(const pair_t *initial, const pair_t *base, size_t working, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(base->part[0], &view)) return -1;
    if (view.count != 1 || view.words[0] != 1 || (view.scale != -1 && view.scale != 1)) return 0;
    static const long coefficients[2][3] = {{7, 14, 8}, {3, -6, -8}};
    const long *row = coefficients[view.negative];
    numf_t *a = numf_scaled(initial->part[0], view.scale < 0 ? -2 : 0, false, working);
    numf_t *one = numf_small(1, working), *first = numf_small(row[0], working);
    numf_t *negative_first = numf_small(-row[0], working);
    numf_t *polynomial = a ? numf_with_long(a, -row[2], NUMF_MULTIPLY, working) : NULL;
    bool ok = one && first && negative_first && polynomial &&
        numf_replace(&polynomial, numf_with_long(polynomial, row[1], NUMF_ADD, working)) &&
        numf_replace(&polynomial, numf_product_sum(a, polynomial, negative_first, one, false, working)) &&
        numf_replace(&polynomial, numf_product_sum(a, polynomial, one, one, false, working));
    numf_t *numerator = ok ? numf_with_long(a, 3 * row[2], NUMF_MULTIPLY, working) : NULL;
    ok = numerator && numf_replace(&numerator, numf_with_long(numerator, -2 * row[1], NUMF_ADD, working)) &&
        numf_replace(&numerator, numf_product_sum(a, numerator, first, one, false, working)) &&
        numf_replace(&numerator, numf_binary(a, numerator, NUMF_MULTIPLY, working));
    if (ok) *result = numf_binary(numerator, polynomial, NUMF_DIVIDE, working);
    numf_free(a); numf_free(one); numf_free(first); numf_free(negative_first);
    numf_free(polynomial); numf_free(numerator);
    return ok && *result ? 1 : -1;
}

/* For at most eight separated real Li_0 terms, accumulate their common numerator
 * and denominator before the sole division. With |w|<=16 and |1-w|>=1/8, the
 * exact partial sums have modulus at most1024. Propagating the product/quotient
 * relative errors bounds the final absolute error by2^(24-working), inside the
 * finite coordinator's2^(30-working) radius. The positive policies have no
 * numerator cancellation and retain their wider relative allowances. */
static pair_t finite_real_rational(const pair_t *initial, const pair_t *base, size_t count, size_t working)
{
    if (count == 3) {
        pair_t result = {0};
        if (three_binary_terms(initial, base, working, result.part)) return result;
    }
    numf_t *one = numf_small(1, working), *w = numf_with_precision(initial->part[0], working);
    numf_t *numerator = w ? numf_with_precision(w, working) : NULL;
    numf_t *denominator = one && w ? numf_binary(one, w, NUMF_SUBTRACT, working) : NULL;
    bool ok = numerator && denominator && numf_top(denominator) != INT64_MIN;
    if (denominator && numf_top(denominator) == INT64_MIN) errno = EDOM;
    for (size_t n = 1; ok && n < count; ++n) {
        ok = numf_replace(&w, numf_binary(w, base->part[0], NUMF_MULTIPLY, working));
        numf_t *difference = ok ? numf_binary(one, w, NUMF_SUBTRACT, working) : NULL;
        if (difference && numf_top(difference) == INT64_MIN) { errno = EDOM; ok = false; }
        numf_t *left = ok && difference ? numf_binary(numerator, difference, NUMF_MULTIPLY, working) : NULL;
        numf_t *right = left ? numf_binary(w, denominator, NUMF_MULTIPLY, working) : NULL;
        ok = right && numf_replace(&numerator, numf_binary(left, right, NUMF_ADD, working)) &&
            numf_replace(&denominator, numf_binary(denominator, difference, NUMF_MULTIPLY, working));
        numf_free(difference); numf_free(left); numf_free(right);
    }
    pair_t result = {{ok ? numf_binary(numerator, denominator, NUMF_DIVIDE, working) : NULL, NULL}};
    numf_free(one); numf_free(w); numf_free(numerator); numf_free(denominator);
    return result;
}

/* Original-source capture and independently widened final rounding belong to the public coordinator. */
int numc_lambert_sum_work(const numf_t *const sources[3][2], const numf_t *const coordinate_offset[2],
                            int twice_anchor, unsigned weight, int order, size_t count,
                            bool cartesian, unsigned enclosure, size_t working, numf_t *result[2])
{
    if (!sources || !result || weight > 64 || order < -32 || order > 32 || working < 128 || working > 15936 ||
        (count != SIZE_MAX && count > 100000)) { errno = EINVAL; return -1; }
    for (unsigned k = 0; k < 3; ++k)
        if (!sources[k][0] || !sources[k][1]) { errno = EINVAL; return -1; }
    pair_t amplitude = copy(sources[0], working), base = copy(sources[1], working);
    pair_t coordinate = copy(sources[2], working), w = {0}, sum = numc_zeta_pair_small(0, working);
    pair_t initial = {0};
    numf_t *zero = numf_small(0, working);
    numf_t *negative_zero = zero && order > 0 ? numf_scaled(zero, 0, true, working) : NULL;
    numf_t *bank[33] = {0};
    bool ok = valid(&amplitude) && valid(&base) && valid(&coordinate) && valid(&sum) && zero &&
        (order <= 0 || negative_zero);
    double q_size = ok ? radius(&base) : NAN, z_size = ok ? radius(&coordinate) : NAN;
    bool infinite = count == SIZE_MAX, finished = false;
    if (ok && infinite && !(q_size < 1)) { errno = ERANGE; ok = false; }
    if (ok && order <= 0) ok = coefficients((unsigned)-order, working, bank);
    if (ok) initial = coordinate_offset ?
        offset_initial_power(&base, coordinate_offset, twice_anchor, sources[1], zero, working) :
        initial_power(&base, &coordinate, sources[1], zero, working, enclosure);
    if (ok && valid(&initial)) w = numc_zeta_pair_product(&amplitude, &initial, working);
    ok = ok && valid(&w);
    bool declined = ok && enclosure == 7 && !(radius(&w) <= .5);
    if (declined) ok = false;
    size_t limit = infinite ? 100000 : count;
    if (ok && !weight && !order && count >= 2 && count <= 8 && !w.part[1] && !base.part[1] &&
        (enclosure == 1 || enclosure == 2 || enclosure == 4 || enclosure == 5)) {
        ok = replace(&sum, finite_real_rational(&w, &base, count, working));
        finished = ok;
    }
    for (size_t n = 0; ok && !finished && n < limit; ++n) {
        if (!number_work_step("Lambert terms")) { ok = false; break; }
        pair_t li = order <= 0 ? rational_polylog(&w, (unsigned)-order, bank, working) :
            positive_polylog(&w, (unsigned)order, cartesian, zero, negative_zero, working,
                enclosure == 3 || enclosure == 6 || enclosure == 7);
        if (valid(&li) && (numf_classification(li.part[0]) != NUMF_CLASS_FINITE ||
            (li.part[1] && numf_classification(li.part[1]) != NUMF_CLASS_FINITE))) {
            errno = EDOM; numc_zeta_pair_clear(&li);
        }
        pair_t polynomial = valid(&li) && weight > 1 ? power(&coordinate, weight, working) : (pair_t){0};
        pair_t term = {0};
        if (valid(&li)) {
            if (!weight) { term = li; li = (pair_t){0}; }
            else if (weight == 1 || valid(&polynomial))
                term = numc_zeta_pair_product(weight == 1 ? &coordinate : &polynomial, &li, working);
        }
        if (valid(&term) && !n) {
            numc_zeta_pair_clear(&sum); sum = term; term = (pair_t){0};
        } else ok = valid(&term) && replace(&sum, numc_zeta_pair_binary(&sum, &term, NUMF_ADD, working));
        numc_zeta_pair_clear(&li); numc_zeta_pair_clear(&polynomial); numc_zeta_pair_clear(&term);
        if (ok && ((!infinite && n + 1 == count) ||
            ((n & 15u) == 15u && tail_small(&w, &sum, q_size, z_size, n, weight, order, working)))) {
            finished = true; break;
        }
        if (ok) ok = replace(&w, numc_zeta_pair_product(&w, &base, working)) &&
                      (!weight || replace(&coordinate, numc_zeta_pair_shift(&coordinate, 1, working)));
        if (ok && weight <= 2 && q_size < .9375 && (n & 7u) == 7u &&
            (infinite || count - n - 1 > 32) && top(&w) < -(int64_t)sqrt((double)working)) {
            pair_t tail = {0};
            int status = transposed_tail(&base, &w, &coordinate, &sum, weight, order,
                infinite ? SIZE_MAX : count - n - 1, enclosure == 1 || enclosure == 5, working, &tail);
            if (status > 0) {
                ok = replace(&sum, numc_zeta_pair_binary(&sum, &tail, NUMF_ADD, working));
                finished = ok;
            }
            numc_zeta_pair_clear(&tail);
            if (status < 0) ok = false;
            if (status || !ok) break;
        }
    }
    if (ok && !finished) { errno = ERANGE; ok = false; }
    if (ok && !sum.part[1]) sum.part[1] = numf_small(0, working);
    ok = ok && sum.part[1];
    if (ok) { result[0] = sum.part[0]; result[1] = sum.part[1]; sum = (pair_t){0}; }
    numc_zeta_pair_clear(&amplitude); numc_zeta_pair_clear(&base); numc_zeta_pair_clear(&coordinate);
    numc_zeta_pair_clear(&w); numc_zeta_pair_clear(&sum); numc_zeta_pair_clear(&initial);
    numf_clear(bank, 33); numf_free(zero); numf_free(negative_zero);
    return declined ? 0 : ok ? 1 : -1;
}

typedef struct {
    qfloat_t real, imaginary;
} short_pair_t;

typedef struct {
    const numr_t *const (*sources)[2];
    unsigned weight;
    int order, status;
    size_t count, precision;
} short_request_t;

static short_pair_t short_add(short_pair_t a, short_pair_t b)
{
    return (short_pair_t){qf_add(a.real, b.real), qf_add(a.imaginary, b.imaginary)};
}

static short_pair_t short_product(short_pair_t a, short_pair_t b)
{
    return (short_pair_t){qf_sub(qf_mul(a.real, b.real), qf_mul(a.imaginary, b.imaginary)),
        qf_add(qf_mul(a.real, b.imaginary), qf_mul(a.imaginary, b.real))};
}

static short_pair_t short_quotient(short_pair_t a, short_pair_t b)
{
    qfloat_t norm = qf_add(qf_mul(b.real, b.real), qf_mul(b.imaginary, b.imaginary));
    qfloat_t real = qf_add(qf_mul(a.real, b.real), qf_mul(a.imaginary, b.imaginary));
    qfloat_t imaginary = qf_sub(qf_mul(a.imaginary, b.real), qf_mul(a.real, b.imaginary));
    return (short_pair_t){qf_div(real, norm), qf_div(imaginary, norm)};
}

static short_pair_t short_power(short_pair_t base, unsigned exponent)
{
    if (exponent == 1) return base;
    if (exponent == 2) return short_product(base, base);
    if (exponent == 3) return short_product(short_product(base, base), base);
    short_pair_t result = {{1, 0}, {0, 0}};
    while (exponent) {
        if (exponent & 1u) result = short_product(result, base);
        exponent >>= 1;
        if (exponent) base = short_product(base, base);
    }
    return result;
}

static double short_radius(short_pair_t value)
{
    return hypot(value.real.hi, value.imaginary.hi) * (1 + 0x1p-48);
}

/* Source norm at most one half gives a positive tail smaller than twice the last term.
 * The inner stop is below2^-99 of its positive majorant, independently of cancellation. */
static bool short_positive_polylog(short_pair_t w, unsigned order, short_pair_t *result)
{
    short_pair_t factor = w, sum = w;
    double magnitude = short_radius(w);
    for (unsigned k = 2; k <= 512; ++k) {
        factor = short_product(factor, w);
        qfloat_t denominator;
        if (order <= 3) {
            double integer = order == 1 ? k : (double)k * k;
            if (order == 3) integer *= k;
            denominator = (qfloat_t){integer, 0};
        } else denominator = short_power((short_pair_t){{k, 0}, {0, 0}}, order).real;
        short_pair_t term = {qf_div(factor.real, denominator), qf_div(factor.imaginary, denominator)};
        sum = short_add(sum, term);
        if (short_radius(term) < magnitude * 0x1p-100) { *result = sum; return true; }
    }
    return false;
}

static short_pair_t short_rational_polylog(short_pair_t w, const qfloat_t *row, unsigned degree)
{
    short_pair_t denominator = {qf_sub(QF_ONE, w.real), {-w.imaginary.hi, -w.imaginary.lo}};
    if (!degree) return short_quotient(w, denominator);
    if (degree == 1) return short_quotient(w, short_product(denominator, denominator));
    short_pair_t numerator = {row[degree - 1], {0, 0}};
    for (unsigned j = degree - 1; j; --j)
        numerator = short_add(short_product(numerator, w), (short_pair_t){row[j - 1], {0, 0}});
    return short_quotient(short_product(w, numerator), short_power(denominator, degree + 1));
}

/* A complete cycle needs one short rational evaluation. With |a|<=5/8, the reduced
 * argument has norm at most25/64 and its denominator is separated by39/64. At most
 *128 normal qfloat operations and argument conditioning below2^6 fit a2^-80 norm
 * enclosure, including160-bit original captures and the exact native integer scale. */
int numc_lambert_periodic_short(const numr_t *const source[2], unsigned period, unsigned degree,
                                size_t count, size_t precision, numc_t **result)
{
    if (precision > 53 || degree > 4 || fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 0;
    numf_t *owned[2] = {0}, *rounded[2] = {0};
    const numf_t *input[2] = {numr_float_operand(source[0], 160, owned),
        numr_float_operand(source[1], 160, owned + 1)};
    int status = input[0] && input[1] ? 0 : -1;
    if (status) goto finish;
    short_pair_t a = {numf_to_qfloat(input[0]), numf_to_qfloat(input[1])};
    if (!(short_radius(a) > 0 && short_radius(a) <= .625)) goto finish;
    short_pair_t w = short_power(a, period);
    unsigned __int128 integers[32];
    qfloat_t row[4];
    num_lambert_coefficients(degree, integers);
    for (unsigned j = 0; j < (degree ? degree : 1); ++j) row[j] = (qfloat_t){(double)integers[j], 0};
    short_pair_t value = short_rational_polylog(w, row, degree);
    double scale = ldexp((double)count, (int)((period == 2 ? 1 : 2) * degree));
    qfloat_t factor = {scale, 0}, parts[2] = {qf_mul(value.real, factor), qf_mul(value.imaginary, factor)};
    double magnitude = short_radius(w), numerator = 1;
    if (degree > 1) {
        numerator = row[degree - 1].hi;
        for (unsigned j = degree - 1; j; --j) numerator = numerator * magnitude + row[j - 1].hi;
    }
    double bound = 2 * magnitude * numerator * scale / pow(1 - magnitude, degree + 1);
    if (!(bound > 0 && isfinite(bound))) goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        if (c && (numr_is_zero(source[0]) || numr_is_zero(source[1]))) {
            rounded[c] = numf_small(0, precision);
            if (!rounded[c]) { status = -1; goto finish; }
            continue;
        }
        if (!parts[c].hi) goto finish;
        int leading, envelope;
        frexp(fabs(parts[c].hi), &leading); frexp(bound, &envelope);
        int accurate = leading - envelope + 77;
        if (accurate < 2) goto finish;
        int accepted = numf_round_qfloat_interval(parts[c], accurate > 100 ? 100 : (unsigned)accurate,
            precision, rounded + c);
        if (accepted <= 0) { status = accepted; goto finish; }
    }
    *result = numc_capture_floats(rounded[0], rounded[1]);
    status = *result ? 1 : -1;
finish:
    numf_clear(owned, 2); numf_clear(rounded, 2);
    return status;
}

/* The128-bit initial power is evaluated only for bounded separated inputs: 2^-9<=|q|<=3/4,
 * |Re(z)|<=32 and |Im(z)|<=1/2. Logarithmic, circular and exponential source propagation stay
 * below2^-94 of the positive initial-power majorant, including the paired kernel's bounded
 * moderate-angle allowance. Subsequent normal qfloat products and
 * sums, at most2048 outer and512 inner terms, fit2^-70 times the positive arithmetic majorant.
 * Both output coordinates use this absolute bound, so a small or cancelled coordinate never
 * inherits an unjustified relative accuracy. Exact zero is accepted only for proved real algebra. */
static void *short_work(void *context)
{
    short_request_t *request = context;
    numf_t *owned[3][2] = {{0}}, *rounded[2] = {0};
    const numf_t *sources[3][2] = {{0}};
    pair_t captured[3] = {0}, initial = {0}, argument = {0};
    numf_t *zero = NULL;
    numc_t *result = NULL;
    short_pair_t values[3];
    request->status = -1;
    for (unsigned k = 0; k < 3; ++k) {
        for (unsigned c = 0; c < 2; ++c) {
            sources[k][c] = numr_float_operand(request->sources[k][c], 192, owned[k] + c);
            if (!sources[k][c]) goto finish;
            __int128 top = numf_top(sources[k][c]);
            if (top != INT64_MIN && (top < -100 || top > 6)) { request->status = 0; goto finish; }
        }
        values[k] = (short_pair_t){numf_to_qfloat(sources[k][0]), numf_to_qfloat(sources[k][1])};
    }
    double q = short_radius(values[1]), z = short_radius(values[2]);
    request->status = 0;
    if (!(q >= 1.0 / 512 && q <= .75 && fabs(values[2].real.hi) <= 32 &&
        fabs(values[2].imaginary.hi) <= .5)) goto finish;
    request->status = -1;
    for (unsigned k = 0; k < 3; ++k) {
        captured[k] = copy(sources[k], 128);
        if (!valid(captured + k)) goto finish;
    }
    zero = numf_small(0, 128);
    if (!zero) goto finish;
    initial = initial_power(captured + 1, captured + 2, sources[1], zero, 128, 0);
    if (!valid(&initial)) goto finish;
    argument = numc_zeta_pair_product(captured, &initial, 128);
    if (!valid(&argument)) goto finish;
    short_pair_t w = {numf_to_qfloat(argument.part[0]),
        argument.part[1] ? numf_to_qfloat(argument.part[1]) : QF_ZERO};
    request->status = 0;
    if (!(short_radius(w) <= .5) || !short_radius(w)) goto finish;
    unsigned degree = request->order < 0 ? (unsigned)-request->order : 0;
    unsigned __int128 integers[32];
    qfloat_t row[4];
    num_lambert_coefficients(degree, integers);
    for (unsigned j = 0; j < (degree ? degree : 1); ++j) row[j] = (qfloat_t){(double)integers[j], 0};
    short_pair_t sum = {0};
    double bound = 0, factorial_log = 0;
    for (unsigned j = 2; j <= degree; ++j) factorial_log += log2(j);
    bool done = false;
    size_t iterations = 0;
    for (size_t n = 0; n < request->count && n < 2048; ++n) {
        if (!number_work_step("Lambert terms")) { request->status = -1; goto finish; }
        iterations = n + 1;
        double magnitude = short_radius(w);
        if (!(magnitude > 0x1p-900 && magnitude <= .5)) goto finish;
        short_pair_t li;
        if (request->order > 0) {
            if (!short_positive_polylog(w, (unsigned)request->order, &li)) goto finish;
        } else li = short_rational_polylog(w, row, degree);
        short_pair_t location = values[2];
        location.real = qf_add(location.real, (qfloat_t){n, 0});
        short_pair_t polynomial = short_power(location, request->weight);
        sum = short_add(sum, request->weight ? short_product(polynomial, li) : li);
        double numerator = 1;
        if (degree > 1) {
            numerator = row[degree - 1].hi;
            for (unsigned j = degree - 1; j; --j) numerator = numerator * magnitude + row[j - 1].hi;
        }
        double majorant = 2 * magnitude * numerator / pow(1 - magnitude, degree + 1);
        bound += 2 * pow((double)n + z + 1, request->weight) * majorant;
        if (!isfinite(bound) || !isfinite(sum.real.hi) || !isfinite(sum.imaginary.hi)) goto finish;
        if (n + 1 == request->count || ((n & 7u) == 7u && num_lambert_short_tail(magnitude, q, z, request->weight,
            degree, n, bound, factorial_log))) { done = true; break; }
        w = short_product(w, values[1]);
    }
    if (!done || !(bound > 0)) goto finish;
    bool real = true;
    for (unsigned k = 0; k < 3; ++k) real = real && numr_is_zero(request->sources[k][1]);
    real = real && (values[1].real.hi > 0 || numr_is_integer(request->sources[2][0]));
    qfloat_t parts[2] = {sum.real, sum.imaginary};
    for (unsigned c = 0; c < 2; ++c) {
        int leading, envelope;
        if (c && real) {
            rounded[c] = numf_small(0, request->precision);
            if (!rounded[c]) { request->status = -1; goto finish; }
            continue;
        }
        if (!parts[c].hi) goto finish;
        frexp(fabs(parts[c].hi), &leading); frexp(bound, &envelope);
        /* On the bounded rational subregion, |Re(z)|<=2 and |q|>=1/8 keep the
         * initial angle below eight. The paired initial-power error is below2^-98;
         * degree<=2 gives argument conditioning below16. At most512 outer steps
         * amplify normal qfloat errors by fewer than2^16. Thus2^-80 of the
         * positive norm majorant encloses this subregion, with four spare bits. */
        bool tight = request->order <= 0 && degree <= 2 && fabs(values[2].real.hi) <= 2 &&
            q >= .125 && iterations <= 512;
        int accurate = leading - envelope + (tight ? 77 : 67);
        if (accurate < 2) goto finish;
        int status = numf_round_qfloat_interval(parts[c], accurate > 100 ? 100 : (unsigned)accurate,
            request->precision, rounded + c);
        if (status <= 0) { request->status = status; goto finish; }
    }
    result = numc_capture_floats(rounded[0], rounded[1]);
    request->status = result ? 1 : -1;
finish:
    for (unsigned k = 0; k < 3; ++k) { numf_clear(owned[k], 2); numc_zeta_pair_clear(captured + k); }
    numf_clear(rounded, 2); numf_free(zero);
    numc_zeta_pair_clear(&initial); numc_zeta_pair_clear(&argument);
    return result;
}

/* Ordinary real components remain separate; accepted output owns both final rounded coordinates. */
int numc_lambert_sum_short(const numr_t *const sources[3][2], unsigned weight, int order, size_t count,
                            size_t precision, numc_t **result)
{
    if (precision > 53 || weight > 2 || order < -4 || fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 0;
    for (unsigned k = 0; k < 3; ++k)
        for (unsigned c = 0; c < 2; ++c) if (numr_is_named(sources[k][c])) return 0;
    short_request_t request = {.sources = sources, .weight = weight, .order = order, .count = count,
        .precision = precision};
    numc_t *value = numf_workspace_run_sized(short_work, &request, 16384);
    if (value) *result = value;
    return request.status;
}
