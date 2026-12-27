/**
 * @file numc_clausen.c
 * @brief Native holomorphic order-two Clausen continuation over independent real coordinates.
 *
 * Original real angles share the finite family's guarded periodic reduction. Reflection selects
 * the positive real strip and conjugation selects the upper half-plane. Small ordinates use the
 * common Bernoulli expansion; larger ordinates use an exponentially contracting dilogarithm and
 * an explicit quadratic reconstruction. Vertical cuts remain excluded. Component enclosures,
 * including source capture and reduction, decide final rounding without an external numerical engine.
 * Persistent complex storage consists of two independent Numr values, never nested complex values.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numr_t *part[2];
    size_t precision;
} request_t;

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static bool valid(numf_t *const value[2])
{
    return value[0] && value[1];
}

static bool negative(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && view.negative;
}

static bool product(numf_t *result[2], numf_t *const left[2], numf_t *const right[2], size_t precision)
{
    const numf_t *a[2] = {left[0], left[1]}, *b[2] = {right[0], right[1]};
    numf_t *next[2] = {0};
    bool ok = valid(left) && valid(right) && numc_product_work_parts(a, b, precision, next);
    numf_clear(result, 2);
    result[0] = next[0];
    result[1] = next[1];
    return ok;
}

static bool named_identity(const numr_t *source, numf_constant_t identity)
{
    if (!numr_is_named(source))
        return false;
    numf_t *owned = NULL;
    const numf_t *value = numr_float_operand(source, 64, &owned);
    numf_constant_t actual;
    bool result = value && numf_constant_identity(value, &actual) && actual == identity;
    numf_free(owned);
    return result;
}

static __int128 grid_product(__int128 left, __int128 right)
{
    unsigned __int128 a = left < 0 ? 0 - (unsigned __int128)left : (unsigned __int128)left;
    unsigned __int128 b = right < 0 ? 0 - (unsigned __int128)right : (unsigned __int128)right;
    unsigned __int128 value = numf_grid_product_126(a, b);
    return (left < 0) != (right < 0) ? -(__int128)value : (__int128)value;
}

/* Three bounded integer products share the cross term. Polynomial partial1-norms stay below one;
 * the final endpoint factor and argument keep every signed product below two.
 * coordinate/coefficient floors and72 contracted recurrences fit2^14 grid units. Squared complex
 * norm is below1/4, leaving a separate omitted tail below2^-140. Inputs never enter host floating work. */
static void grid_pair(__int128 result[2], const __int128 left[2], const __int128 right[2])
{
    __int128 real = grid_product(left[0], right[0]), imaginary = grid_product(left[1], right[1]);
    __int128 cross = grid_product(left[0] + left[1], right[0] + right[1]);
    result[0] = real - imaginary;
    result[1] = cross - real - imaginary;
}

static bool import_grid(const numf_t *source, __int128 *output)
{
    numf_view_t view;
    unsigned __int128 magnitude;
    if (!numf_borrow(source, &view) || !numf_grid_magnitude_126(&view, &magnitude))
        return false;
    *output = view.negative ? -(__int128)magnitude : (__int128)magnitude;
    return true;
}

static bool grid_series(numf_t *argument[2], bool endpoint, size_t working, numf_t *value[2])
{
    size_t count = 0;
    const unsigned __int128 *rows = numf_clausen_grid_coefficients(endpoint, &count);
    const numf_t *period = rows ? numf_constant_borrow(endpoint ? NUMF_CONST_PI : NUMF_CONST_2PI, working) : NULL;
    __int128 z[2], square[2], polynomial[2];
    for (unsigned component = 0; component < 2; ++component) {
        numf_t *normalised = period ? numf_binary(argument[component], period, NUMF_DIVIDE, working) : NULL;
        bool ok = normalised && import_grid(normalised, z + component);
        numf_free(normalised);
        if (!ok)
            return false;
    }
    unsigned __int128 norm = (unsigned __int128)grid_product(z[0], z[0]) +
                             (unsigned __int128)grid_product(z[1], z[1]) + 8;
    unsigned length = norm >> 64 ? 128u - (unsigned)__builtin_clzll((uint64_t)(norm >> 64)) :
                                  64u - (unsigned)__builtin_clzll((uint64_t)norm);
    unsigned decay = length < 126 ? 126 - length : 1;
    size_t required = (144 + decay - 1) / decay;
    if (required < count)
        count = required;
    grid_pair(square, z, z);
    polynomial[0] = (__int128)rows[count - 1];
    polynomial[1] = 0;
    for (size_t index = count - 1; index; --index) {
        grid_pair(polynomial, polynomial, square);
        polynomial[0] += (__int128)rows[index - 1];
    }
    grid_pair(polynomial, polynomial, square);
    if (endpoint) {
        const numf_t *log2 = numf_constant_borrow(NUMF_CONST_LN2, working);
        __int128 logarithm;
        if (!log2 || !import_grid(log2, &logarithm) ||
            !import_grid(argument[0], z) || !import_grid(argument[1], z + 1))
            return false;
        polynomial[0] = logarithm - polynomial[0];
        polynomial[1] = -polynomial[1];
        grid_pair(polynomial, z, polynomial);
    }
    for (unsigned component = 0; component < 2; ++component) {
        unsigned __int128 magnitude = polynomial[component] < 0 ?
                                      0 - (unsigned __int128)polynomial[component] : (unsigned __int128)polynomial[component];
        uint64_t words[2] = {(uint64_t)magnitude, (uint64_t)(magnitude >> 64)};
        value[component] = numf_from_words(words, words[1] ? 2 : words[0] != 0, -126,
                                          polynomial[component] < 0, working);
        if (!value[component])
            return false;
    }
    return true;
}

typedef struct {
    uint64_t words[3];
    bool negative;
} wide_grid_t;

static size_t wide_count(const wide_grid_t *value)
{
    return value->words[2] ? 3 : value->words[1] ? 2 : value->words[0] != 0;
}

/* Bounded coefficients never need general integer normalisation or promotion. Two-word low parts
 * and one high word retain every carry, including cancellation and all source/output aliases. */
static bool wide_sum(wide_grid_t *result, const wide_grid_t *left, const wide_grid_t *right, bool subtract)
{
    unsigned __int128 a = (unsigned __int128)left->words[1] << 64 | left->words[0];
    unsigned __int128 b = (unsigned __int128)right->words[1] << 64 | right->words[0];
    uint64_t ah = left->words[2], bh = right->words[2], high;
    unsigned __int128 low;
    bool sign = left->negative, other = right->negative != subtract;
    if (sign == other) {
        low = a + b;
        high = ah + bh + (low < a);
    } else if (ah > bh || (ah == bh && a >= b)) {
        low = a - b;
        high = ah - bh - (a < b);
    } else {
        low = b - a;
        high = bh - ah - (b < a);
        sign = other;
    }
    result->words[0] = low;
    result->words[1] = low >> 64;
    result->words[2] = high;
    result->negative = (low || high) && sign;
    return true;
}

static bool wide_product(wide_grid_t *result, const wide_grid_t *left, const wide_grid_t *right)
{
    bool negative = left->negative != right->negative;
    if (!numf_grid_product_160(result->words, left->words, right->words))
        return false;
    result->negative = wide_count(result) && negative;
    return true;
}

/* Cartesian scratch never owns heap storage, and all input/output aliases remain valid. */
static bool wide_pair(wide_grid_t result[2], const wide_grid_t left[2], const wide_grid_t right[2])
{
    wide_grid_t real, imaginary, first, second, next[2];
    if (!wide_product(&real, left, right) || !wide_product(&imaginary, left + 1, right + 1) ||
        !wide_product(&first, left, right + 1) || !wide_product(&second, left + 1, right) ||
        !wide_sum(next, &real, &imaginary, true) || !wide_sum(next + 1, &first, &second, false))
        return false;
    result[0] = next[0];
    result[1] = next[1];
    return true;
}

static bool wide_import(const numf_t *source, wide_grid_t *result)
{
    numf_view_t view;
    if (!numf_borrow(source, &view) || !numf_grid_magnitude_160(&view, result->words))
        return false;
    result->negative = wide_count(result) && view.negative;
    return true;
}

/* The same reduced disks and72-row tail bound apply to both grids. Three-word products retain
 *160 fractional bits: coordinate/coefficient floors and signed Horner errors use fewer than2^14
 * grid units, below2^-146. The separate omitted tail below2^-140 dominates the final2^-136 radius. */
static bool wide_series(numf_t *argument[2], bool endpoint, size_t working, numf_t *value[2])
{
    size_t count;
    const uint64_t (*rows)[3] = numf_clausen_wide_coefficients(endpoint, &count);
    const numf_t *period = rows ? numf_constant_borrow(endpoint ? NUMF_CONST_PI : NUMF_CONST_2PI, working) : NULL;
    wide_grid_t z[2], square[2], polynomial[2] = {0}, norm[2], bound, margin = {.words = {8}};
    for (unsigned component = 0; component < 2; ++component) {
        numf_t *normalised = period ? numf_binary(argument[component], period, NUMF_DIVIDE, working) : NULL;
        bool ok = normalised && wide_import(normalised, z + component);
        numf_free(normalised);
        if (!ok)
            return false;
    }
    if (!wide_product(norm, z, z) || !wide_product(norm + 1, z + 1, z + 1) ||
        !wide_sum(&bound, norm, norm + 1, false) || !wide_sum(&bound, &bound, &margin, false))
        return false;
    size_t words = wide_count(&bound);
    unsigned length = words ? 64u * (unsigned)(words - 1) +
                      64u - (unsigned)__builtin_clzll(bound.words[words - 1]) : 0;
    unsigned decay = length < 160 ? 160 - length : 1;
    size_t required = (144 + decay - 1) / decay;
    if (required < count)
        count = required;
    if (!wide_pair(square, z, z))
        return false;
    memcpy(polynomial[0].words, rows[count - 1], sizeof(polynomial[0].words));
    for (size_t index = count - 1; index; --index) {
        wide_grid_t coefficient = {0};
        memcpy(coefficient.words, rows[index - 1], sizeof(coefficient.words));
        if (!wide_pair(polynomial, polynomial, square) ||
            !wide_sum(polynomial, polynomial, &coefficient, false))
            return false;
    }
    if (!wide_pair(polynomial, polynomial, square))
        return false;
    if (endpoint) {
        const numf_t *log2 = numf_constant_borrow(NUMF_CONST_LN2, working);
        wide_grid_t logarithm;
        if (!log2 || !wide_import(log2, &logarithm) || !wide_import(argument[0], z) ||
            !wide_import(argument[1], z + 1) || !wide_sum(polynomial, &logarithm, polynomial, true))
            return false;
        polynomial[1].negative = wide_count(polynomial + 1) && !polynomial[1].negative;
        if (!wide_pair(polynomial, z, polynomial))
            return false;
    }
    for (unsigned component = 0; component < 2; ++component) {
        value[component] = numf_from_words(polynomial[component].words, wide_count(polynomial + component), -160,
                                          polynomial[component].negative, working);
        if (!value[component])
            return false;
    }
    return true;
}

/* The reduced small-ordinate disks have |z/(2*pi)|<1/2 or |(pi-z)/pi|<1/2.
 * Thus the common coefficient tails contract by at least1/4. The finite family's degree/precision
 * banks retain immutable rows; each local q-decay*(n-1)+32 budget contributes less than2^(-q-16)
 * after its remaining multiplications. Coefficient, capture and Cartesian work join the outer radius. */
static bool series(numf_t *argument[2], bool endpoint, size_t working, numf_t *result[2], __int128 *log_top)
{
    bool fixed = working <= 256 && maximum(numf_top(argument[0]), numf_top(argument[1])) >= -8;
    size_t count = 0, decay = 2;
    if (!fixed) {
        numf_t *norm[3] = {numf_binary(argument[0], argument[0], NUMF_MULTIPLY, 64)};
        norm[1] = norm[0] ? numf_binary(argument[1], argument[1], NUMF_MULTIPLY, 64) : NULL;
        norm[2] = norm[1] ? numf_binary(norm[0], norm[1], NUMF_ADD, 64) : NULL;
        if (!norm[2]) {
            numf_clear(norm, 3);
            return false;
        }
        /* (2*pi)^2>36 and pi^2>9 leave more than12% beyond the binary denominator bound.
         * The64-bit norm's three rounding errors fit inside that gap. Global disk bounds retain
         * at least two decay bits even where a binary norm bound would be unnecessarily loose. */
        __int128 candidate = (endpoint ? 3 : 5) - numf_top(norm[2]);
        if (candidate > 2)
            decay = candidate > working + 64 ? working + 64 : (size_t)candidate;
        numf_clear(norm, 3);
        count = (working + 64 + decay - 1) / decay;
    }
    const numf_t *const *rows = fixed ? NULL : numf_clausen_coefficients(working, count, endpoint);
    numf_t *square[2] = {0}, *value[2] = {0}, *logarithm[2] = {0}, *factor[2] = {0};
    bool ok = fixed ? (working == 192 ? grid_series(argument, endpoint, working, value) :
                                       wide_series(argument, endpoint, working, value)) :
                     rows && product(square, argument, argument, working);
    if (!ok)
        goto finish;
    if (fixed && endpoint) {
        result[0] = value[0];
        result[1] = value[1];
        value[0] = value[1] = NULL;
        goto finish;
    }
    if (fixed)
        goto factor_work;
    value[0] = numf_with_precision(rows[count - 1], 64);
    value[1] = value[0] ? numf_small(0, 64) : NULL;
    for (size_t index = count - 1; valid(value) && index; --index) {
        size_t discarded = decay * (index - 1);
        size_t local = discarded >= working + 32 ? 64 : working + 32 - discarded;
        if (local < 64)
            local = 64;
        if (local > working)
            local = working;
        if (!product(value, value, square, local) ||
            !numf_replace(value, numf_binary(value[0], rows[index - 1], NUMF_ADD, local)))
            goto finish;
    }
    if (!product(value, value, square, working))
        goto finish;
factor_work:
    if (endpoint) {
        const numf_t *log2 = numf_constant_borrow(NUMF_CONST_LN2, working);
        factor[0] = log2 ? numf_binary(log2, value[0], NUMF_SUBTRACT, working) : NULL;
        factor[1] = factor[0] ? numf_scaled(value[1], 0, true, working) : NULL;
    } else {
        if (!numc_elementary_work_parts(argument[0], argument[1], NUMF_LOG, working,
                                        logarithm, logarithm + 1))
            goto finish;
        *log_top = maximum(*log_top, maximum(numf_top(logarithm[0]), numf_top(logarithm[1])));
        factor[0] = numf_with_long(logarithm[0], -1, NUMF_ADD, working);
        factor[0] = numf_scaled_take(factor[0], 0, true);
        factor[1] = factor[0] ? numf_scaled(logarithm[1], 0, true, working) : NULL;
        for (unsigned component = 0; valid(factor) && component < 2; ++component)
            if (!numf_replace(factor + component,
                              numf_binary(factor[component], value[component], NUMF_ADD, working)))
                goto finish;
    }
    ok = product(result, argument, factor, working);
finish:
    numf_clear(square, 2);
    numf_clear(value, 2);
    numf_clear(logarithm, 2);
    numf_clear(factor, 2);
    return ok && valid(result);
}

/* Correctly rounded106-bit factors suffice when exp(-y)<2^-11 suppresses their absolute errors.
 * The reduced pair returns no digits on decline. Its exact unit endpoint shares the same factorial
 * bounds; ordinary nearby angles remain distinct sources.128-bit radial work keeps a smaller error. */
static int damped_exponential(const numf_t *radial, const numf_t *angle, numf_t *result[2])
{
    numf_t *s = NULL, *c = NULL, *factor = NULL;
    int status = numf_reduced_pair(angle, false, 106, &s, &c);
    if (status > 0) {
        factor = numf_eval_work(NUMF_EXP, radial, 128);
        result[0] = factor ? numf_binary(factor, c, NUMF_MULTIPLY, 128) : NULL;
        result[1] = result[0] ? numf_binary(factor, s, NUMF_MULTIPLY, 128) : NULL;
        status = valid(result) ? 1 : -1;
    }
    numf_free(s);
    numf_free(c);
    numf_free(factor);
    return status;
}

/* For x in(0,pi], y>=1, w=exp(-y+i*x) has squared norm below9/32.
 * Cl2(z)=-i*Li2(w)+i*(pi-z)^2/4-i*pi^2/12. Cartesian reconstruction avoids a complex
 * public intermediate and retains the small pi-x gap. Above y>2*q the entire inner germ is
 * below2^(-2*q), so a proved omitted tail avoids an unrepresentable tiny exponential. */
static bool outer(numf_t *z[2], const numf_t *gap, bool exact_pi, size_t working,
                   numf_t *result[2], __int128 *inner_radius)
{
    numf_t *w[2] = {0}, *inner[2] = {0}, *v[5] = {0};
    bool ok = false;
    unsigned length = 64u - (unsigned)__builtin_clzll(working);
    bool short_germ = working <= 106 + 128;
    size_t reconstruction = short_germ && numf_top(z[1]) <= length + 1 ?
                            (working == 192 ? 106 : 128) : working;
    if (numf_top(z[1]) > length + 1) {
        inner[0] = numf_small(0, working);
        inner[1] = inner[0] ? numf_small(0, working) : NULL;
        *inner_radius = -(__int128)working - 16;
    } else {
        size_t exponential_work = working == 192 ? (numf_top(z[1]) >= 4 ? 85 : 106) :
                                  short_germ ? (numf_top(z[1]) >= 4 ? 136 : 160) : working + 32;
        v[0] = numf_scaled(z[1], 0, true, working);
        int damped = v[0] && !exact_pi && short_germ && working > 192 && numf_top(z[1]) >= 4 ?
                     damped_exponential(v[0], z[0], w) : 0;
        if (damped < 0)
            goto finish;
        if (exact_pi) {
            w[0] = v[0] ? numf_eval_work(NUMF_EXP, v[0], exponential_work) : NULL;
            w[0] = numf_scaled_take(w[0], 0, true);
            w[1] = w[0] ? numf_small(0, exponential_work) : NULL;
        } else if (!damped && (!v[0] || !numc_elementary_work_parts(v[0], z[0], NUMF_EXP,
                                                                  exponential_work, w, w + 1)))
            goto finish;
        if (!valid(w))
            goto finish;
        int status = short_germ ? numc_dilog_work_parts(w[0], w[1], 106, inner, inner + 1, inner_radius) : 0;
        if (!status)
            status = numc_dilog_work_parts(w[0], w[1], working, inner, inner + 1, inner_radius);
        if (status <= 0)
            goto finish;
        /* The bounded angle gives absolute circular work error below2^(28-p). For y>=8,
         * exp(-y)<2^-11 suppresses85-bit circular errors below2^-68. Other ordinates use106
         * bits, with a wider absolute safety gap. Exponential and source errors are smaller,
         * including y*exp(-y)<1 amplification. Li2's derivative has norm below two in this disk.
         * A2^-64 margin contains both components and the
         * shared short-germ radius; ambiguous final rounding retries ordinary wider work. */
        if (working == 192)
            *inner_radius = maximum(*inner_radius, -64);
        else if (short_germ) {
            /* Moderate160-bit work contributes below2^-130 per coordinate. For y>=8,
             * exp(-y)<2^-11 suppresses136-bit circular work below2^-119. Exponential/source
             * work is smaller; Li2's derivative is below two. The wider2^-115 allowance
             * contains both cases. Adding it to the independently certified germ costs one bit. */
            /* Certified106-bit circular factors instead contribute below2^-116 per w coordinate.
             * Their1-norm image under Li2 is below2^-114;2^-113 also contains radial/source work. */
            __int128 exponential_radius = damped ? -113 : numf_top(z[1]) >= 4 ? -115 : -128;
            *inner_radius = maximum(*inner_radius, exponential_radius) + 1;
        }
    }
    if (!valid(inner))
        goto finish;
    /* Six bounded quadratic operations contribute less than2^(2*top(y)+4-p). This source-independent
     * allowance includes short reconstruction instead of treating its128-bit output as full work.
     * Omitted-exponential large ordinates retain their ordinary full working precision. */
    *inner_radius = maximum(*inner_radius, 2 * maximum(1, numf_top(z[1])) + 4 - (__int128)reconstruction);
    v[1] = numf_binary(gap, z[1], NUMF_MULTIPLY, reconstruction);
    v[1] = numf_scaled_take(v[1], -1, false);
    result[0] = v[1] ? numf_binary(v[1], inner[1], NUMF_ADD, reconstruction) : NULL;
    v[2] = result[0] ? numf_binary(gap, gap, NUMF_MULTIPLY, reconstruction) : NULL;
    v[3] = v[2] ? numf_binary(z[1], z[1], NUMF_MULTIPLY, reconstruction) : NULL;
    if (!v[3] || !numf_replace(v + 2, numf_binary(v[2], v[3], NUMF_SUBTRACT, reconstruction)))
        goto finish;
    v[2] = numf_scaled_take(v[2], -2, false);
    const numf_t *square_pi = numf_constant_borrow(NUMF_CONST_PI_SQUARED, reconstruction);
    v[4] = square_pi ? numf_with_long(square_pi, 12, NUMF_DIVIDE, reconstruction) : NULL;
    if (!v[4] || !numf_replace(v + 2, numf_binary(v[2], v[4], NUMF_SUBTRACT, reconstruction)))
        goto finish;
    result[1] = numf_binary(v[2], inner[0], NUMF_SUBTRACT, reconstruction);
    ok = valid(result);
finish:
    numf_clear(w, 2);
    numf_clear(inner, 2);
    numf_clear(v, 5);
    return ok;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    bool exact_pi = named_identity(request->part[0], NUMF_CONST_PI);
    if (numr_is_zero(request->part[0]) || named_identity(request->part[0], NUMF_CONST_2PI)) {
        errno = EDOM;
        return NULL;
    }
    size_t working = request->precision + 128;
    if (working < 192)
        working = 192;
    while (working <= 63920) {
        numf_t *z[2] = {0}, *argument[2] = {0}, *value[2] = {0}, *rounded[2] = {0}, *owned = NULL;
        numf_t *gap = NULL, *two = NULL, *difference = NULL;
        numc_t *answer = NULL;
        bool reduced = false, reflected = false, conjugated = false;
        int status = -1;
        __int128 log_top = 1, inner_radius = -(__int128)working;
        z[0] = numf_clausen_reduce(request->part[0], working + 16, &reduced);
        const numf_t *ordinate = z[0] ? numr_float_operand(request->part[1], working + 32, &owned) : NULL;
        z[1] = ordinate ? numf_with_precision(ordinate, working + 16) : NULL;
        if (!valid(z))
            goto finish;
        if (numf_top(z[0]) < 24 - (__int128)working && reduced && !exact_pi) {
            status = 0;
            goto finish;
        }
        reflected = negative(z[0]);
        if (reflected)
            for (unsigned component = 0; component < 2; ++component)
                z[component] = numf_scaled_take(z[component], 0, true);
        conjugated = negative(z[1]);
        if (conjugated)
            z[1] = numf_scaled_take(z[1], 0, true);
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 16);
        gap = exact_pi ? numf_small(0, working) :
              pi ? numf_binary(pi, z[0], NUMF_SUBTRACT, working) : NULL;
        if (!gap)
            goto finish;
        __int128 radius = 64 + 2 * (64u - (unsigned)__builtin_clzll(working)) - (__int128)working;
        numf_view_t ordinate_view;
        bool small_ordinate = numf_top(z[1]) <= 0 ||
                              (numf_borrow(z[1], &ordinate_view) && ordinate_view.count == 1 &&
                               ordinate_view.words[0] == 1 && !ordinate_view.scale);
        if (!small_ordinate) {
            if (!outer(z, gap, exact_pi, working, value, &inner_radius))
                goto finish;
            radius = maximum(radius + 2 * maximum(1, numf_top(z[1])), inner_radius + 4);
        } else {
            two = numf_small(2, working);
            difference = two ? numf_binary(z[0], two, NUMF_SUBTRACT, working) : NULL;
            if (!difference)
                goto finish;
            bool endpoint = !negative(difference);
            argument[0] = numf_with_precision(endpoint ? gap : z[0], working);
            argument[1] = numf_scaled(z[1], 0, endpoint, working);
            if (!valid(argument) || !series(argument, endpoint, working, value, &log_top))
                goto finish;
            radius += 2 * maximum(1, log_top);
            if (working <= 256 && maximum(numf_top(argument[0]), numf_top(argument[1])) >= -8)
                radius = working == 192 ? -104 : -136;
            __int128 source_top = maximum(numf_top(z[0]), numf_top(z[1]));
            if (!reduced && !endpoint && source_top < 0)
                radius += source_top;
        }
        status = 1;
        for (unsigned component = 0; status > 0 && component < 2; ++component) {
            if (!component && exact_pi) {
                rounded[0] = numf_small(0, request->precision);
                status = rounded[0] ? 1 : -1;
                continue;
            }
            if (reflected != (component && conjugated))
                value[component] = numf_scaled_take(value[component], 0, true);
            __int128 allowance = radius - numf_top(value[component]) + numf_precision(value[component]);
            status = allowance > UINT_MAX ? 0 :
                     numf_round_relative(value[component], allowance < 0 ? 0 : (unsigned)allowance,
                                         request->precision, rounded + component);
        }
        if (status > 0) {
            answer = numc_capture_floats(rounded[0], rounded[1]);
            status = answer ? 1 : -1;
        }
finish:
        numf_clear(z, 2);
        numf_clear(argument, 2);
        numf_clear(value, 2);
        numf_clear(rounded, 2);
        numf_free(owned);
        numf_free(gap);
        numf_free(two);
        numf_free(difference);
        if (status > 0)
            return answer;
        if (status < 0)
            return NULL;
        working += working < 512 ? 64 : working / 2;
    }
    errno = ERANGE;
    return NULL;
}

/* Preserve original independent real components throughout principal holomorphic continuation. */
numc_t *numc_clausen2(const numc_t *source, size_t precision)
{
    if (!source || numc_is_real(source) || !num_precision_valid(precision) || precision > 63792) {
        errno = EINVAL;
        return NULL;
    }
    request_t request = {{numc_component(source, NUMC_REAL), numc_component(source, NUMC_IMAGINARY)}, precision};
    return numf_workspace_run(evaluate, &request);
}
