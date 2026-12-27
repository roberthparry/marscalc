/**
 * @file numc_clausen_order.c
 * @brief Native principal integer-order Clausen continuation over two independent real coordinates.
 *
 * Small ordinates reuse the real family's immutable origin and pi-centred coefficients. Large
 * ordinates select a contracting integer polylogarithm and an inversion polynomial centred on pi.
 * Reflection, conjugation and exact named symmetry retain branch and component-rounding policies.
 * No external numerical engine supplies values, and no concrete real representation crosses modules.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS
#include "number_clausen.h"
#define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS
#include "number_polylog.h"

typedef struct {
    unsigned order;
    const numr_t *parts[2];
    size_t precision;
} request_t;

static unsigned bit_length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static __int128 maximum(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static bool pair_valid(numf_t *const value[2])
{
    return value[0] && value[1];
}

static bool negative(const numf_t *value)
{
    numf_view_t view;
    return numf_borrow(value, &view) && view.negative;
}

static __int128 pair_top(numf_t *const value[2])
{
    return maximum(numf_top(value[0]), numf_top(value[1]));
}

static bool product(numf_t *result[2], numf_t *const a[2], numf_t *const b[2], size_t working)
{
    const numf_t *left[2] = {a[0], a[1]}, *right[2] = {b[0], b[1]};
    numf_t *next[2] = {0};
    bool ok = pair_valid(a) && pair_valid(b) && numc_product_work_parts(left, right, working, next);
    numf_clear(result, 2); result[0] = next[0]; result[1] = next[1];
    return ok;
}

static bool scalar_product(numf_t *value[2], const numf_t *scalar, size_t working)
{
    for (unsigned c = 0; c < 2; ++c)
        if (!numf_replace(value + c, numf_binary(value[c], scalar, NUMF_MULTIPLY, working))) return false;
    return true;
}

static bool add_real(numf_t *value[2], const numf_t *scalar, size_t working)
{
    return numf_replace(value, numf_binary(value[0], scalar, NUMF_ADD, working));
}

static bool named_identity(const numr_t *source, numf_constant_t identity)
{
    if (!numr_is_named(source)) return false;
    numf_t *owned = NULL;
    const numf_t *value = numr_float_operand(source, 64, &owned);
    numf_constant_t actual;
    bool result = value && numf_constant_identity(value, &actual) && actual == identity;
    numf_free(owned);
    return result;
}

/* In both selected disks the squared normalised norm is below1/4. Coefficient norms are below one. */
static bool expansion(unsigned order, numf_t *argument[2], bool endpoint, size_t working,
                        numf_t *result[2], __int128 *peak, __int128 *tail)
{
    numf_t *square[2] = {0}, *polynomial[2] = {0}, *factor[2] = {0}, *norm[3] = {0};
    bool ok = false;
    norm[0] = numf_binary(argument[0], argument[0], NUMF_MULTIPLY, 64);
    norm[1] = norm[0] ? numf_binary(argument[1], argument[1], NUMF_MULTIPLY, 64) : NULL;
    norm[2] = norm[1] ? numf_binary(norm[0], norm[1], NUMF_ADD, 64) : NULL;
    if (!norm[2] || !product(square, argument, argument, working)) goto done;
    __int128 local_decay = (endpoint ? 3 : 5) - numf_top(norm[2]);
    size_t decay = local_decay > 2 ? (size_t)local_decay : 2;
    size_t count = (working + 48 + decay - 1) / decay;
    clausen_expansion_view_t coefficients;
    if (!numf_clausen_expansion_borrow(order, endpoint, working, count, &coefficients)) goto done;
    polynomial[0] = numf_with_precision(coefficients.tail[count - 1], working);
    polynomial[1] = polynomial[0] ? numf_small(0, working) : NULL;
    for (size_t j = count - 1; pair_valid(polynomial) && j; --j)
        if (!product(polynomial, polynomial, square, working) ||
            !add_real(polynomial, coefficients.tail[j - 1], working)) goto done;
    if (!pair_valid(polynomial) || !product(polynomial, polynomial, square, working)) goto done;
    if (endpoint) {
        for (unsigned c = 0; c < 2; ++c) polynomial[c] = numf_scaled_take(polynomial[c], 0, true);
        factor[0] = numf_with_precision(coefficients.harmonic, working);
        factor[1] = factor[0] ? numf_small(0, working) : NULL;
    } else {
        if (!numc_elementary_work_parts(argument[0], argument[1], NUMF_LOG, working, factor, factor + 1)) goto done;
        factor[0] = numf_scaled_take(factor[0], 0, true);
        factor[1] = numf_scaled_take(factor[1], 0, true);
        if (!add_real(factor, coefficients.harmonic, working)) goto done;
    }
    for (unsigned c = 0; pair_valid(factor) && c < 2; ++c)
        if (!numf_replace(polynomial + c, numf_binary(polynomial[c], factor[c], NUMF_ADD, working))) goto done;
    if (!pair_valid(factor) || !scalar_product(polynomial, coefficients.pole, working)) goto done;
    *peak = maximum(*peak, pair_top(polynomial));
    for (size_t j = coefficients.lower_count; j; --j) {
        if (!product(polynomial, polynomial, square, working) ||
            !add_real(polynomial, coefficients.lower[j - 1], working)) goto done;
        *peak = maximum(*peak, pair_top(polynomial));
    }
    if (!(order & 1) && !product(polynomial, polynomial, argument, working)) goto done;
    *peak = maximum(*peak, pair_top(polynomial));
    /* |argument|<3 bounds its reciprocal-factorial monomial by exp(3)<32. */
    *tail = 6 - (__int128)decay * (count + 1);
    result[0] = polynomial[0]; result[1] = polynomial[1]; polynomial[0] = polynomial[1] = NULL;
    ok = true;
 done:
    numf_clear(square, 2); numf_clear(polynomial, 2); numf_clear(factor, 2); numf_clear(norm, 3);
    return ok;
}

/* For |Im(z)|<1/16 and1/8<=|Re(z)|<=pi, the intervening strip excludes every vertical cut.
 * Cl1 is bounded there by8 and its derivative by128. Integrating the order recurrence gives
 * the same second/third derivative bounds for all higher orders. Taylor's real remainder is
 * below4*y^2; its imaginary remainder is below32*|y|^3. Separate radii preserve tiny ordinates. */
static int near_axis(const request_t *request, const numf_t *imaginary, bool exact_pi, size_t working,
                       numc_t **result)
{
    size_t local = working - 64;
    if (local > 8192) return 0;
    numf_t *value[2] = {numf_clausen_order(request->order, request->parts[0], local), NULL};
    numf_t *derivative = value[0] ? numf_clausen_order(request->order - 1, request->parts[0], local) : NULL;
    value[1] = derivative ? numf_binary(derivative, imaginary, NUMF_MULTIPLY, local) : NULL;
    numf_free(derivative);
    if (value[1] && (request->order & 1)) value[1] = numf_scaled_take(value[1], 0, true);
    if (!pair_valid(value)) { numf_clear(value, 2); return -1; }
    numf_t *rounded[2] = {0};
    __int128 y_top = numf_top(imaginary);
    __int128 errors[2] = {maximum(numf_top(value[0]) - (__int128)local + 3, 2 * y_top + 3),
                          maximum(numf_top(value[1]) - (__int128)local + 4, 3 * y_top + 5)};
    int status = 1;
    for (unsigned c = 0; status > 0 && c < 2; ++c) {
        if (exact_pi && c == (request->order & 1 ? 1u : 0u)) {
            rounded[c] = numf_small(0, request->precision); status = rounded[c] ? 1 : -1;
        } else status = numf_round_absolute(value[c], errors[c], request->precision, rounded + c);
    }
    if (status > 0) { *result = numc_capture_floats(rounded[0], rounded[1]); status = *result ? 1 : -1; }
    numf_clear(value, 2); numf_clear(rounded, 2);
    return status;
}

/* Centring C/2 on pi gives eta(n-k)*[i*(z-pi)]^k/k!, followed by [i*(z-pi)]^n/(2*n!). */
static bool outer(unsigned order, numf_t *z[2], const numf_t *gap, size_t working,
                   numf_t *result[2], __int128 *peak, __int128 *inner_error)
{
    numf_t *t[2] = {0}, *square[2] = {0}, *polynomial[2] = {0}, *w[2] = {0}, *li[2] = {0};
    numf_t *radial = numf_scaled(z[1], 0, true, working);
    bool ok = false;
    if (!radial || !numc_elementary_work_parts(radial, z[0], NUMF_EXP, working + 32, w, w + 1)) goto done;
    const numf_t *disk_source[2] = {w[0], w[1]};
    if (numc_polylog_disk_work(order, disk_source, false, working, li, inner_error) != 1) goto done;
    t[0] = numf_scaled(z[1], 0, true, working);
    t[1] = t[0] ? numf_scaled(gap, 0, true, working) : NULL;
    const numf_t *const *rows = pair_valid(t) ? numf_clausen_inversion_borrow(order, working) : NULL;
    if (!rows || !product(square, t, t, working)) goto done;
    size_t count = order / 2 + 1;
    polynomial[0] = numf_with_precision(rows[count - 1], working);
    polynomial[1] = polynomial[0] ? numf_small(0, working) : NULL;
    for (size_t j = count - 1; pair_valid(polynomial) && j; --j) {
        if (!product(polynomial, polynomial, square, working) || !add_real(polynomial, rows[j - 1], working)) goto done;
        *peak = maximum(*peak, pair_top(polynomial));
    }
    if (!pair_valid(polynomial) || ((order & 1) && !product(polynomial, polynomial, t, working))) goto done;
    for (unsigned c = 0; c < 2; ++c)
        if (!numf_replace(polynomial + c, numf_binary(polynomial[c], li[c], NUMF_ADD, working))) goto done;
    *peak = maximum(*peak, pair_top(polynomial));
    if (order & 1) {
        result[0] = polynomial[0]; result[1] = polynomial[1];
    } else {
        result[0] = polynomial[1]; result[1] = numf_scaled_take(polynomial[0], 0, true);
    }
    polynomial[0] = polynomial[1] = NULL; ok = true;
 done:
    numf_clear(t, 2); numf_clear(square, 2); numf_clear(polynomial, 2); numf_clear(w, 2); numf_clear(li, 2);
    numf_free(radial);
    return ok;
}

static bool first(numf_t *z[2], const numf_t *gap, bool small, size_t working, numf_t *result[2])
{
    numf_t *argument[2] = {0}, *value[2] = {0}, *w[2] = {0};
    bool ok = false;
    if (small) {
        for (unsigned c = 0; c < 2; ++c) argument[c] = numf_scaled(z[c], -1, false, working);
        if (!pair_valid(argument) || !numc_elementary_work_parts(argument[0], argument[1], NUMF_SIN,
                                                                working, value, value + 1)) goto done;
        for (unsigned c = 0; c < 2; ++c) value[c] = numf_scaled_take(value[c], 1, false);
        if (!numc_elementary_work_parts(value[0], value[1], NUMF_LOG, working, result, result + 1)) goto done;
        for (unsigned c = 0; c < 2; ++c) result[c] = numf_scaled_take(result[c], 0, true);
    } else {
        argument[0] = numf_scaled(z[1], 0, true, working);
        if (!argument[0] || !numc_elementary_work_parts(argument[0], z[0], NUMF_EXP, working, w, w + 1)) goto done;
        w[0] = numf_scaled_take(w[0], 0, true); w[1] = numf_scaled_take(w[1], 0, true);
        if (!numf_replace(w, numf_with_long(w[0], 1, NUMF_ADD, working)) ||
            !numc_elementary_work_parts(w[0], w[1], NUMF_LOG, working, value, value + 1)) goto done;
        argument[1] = numf_scaled(z[1], -1, false, working);
        result[0] = argument[1] ? numf_binary(value[0], argument[1], NUMF_ADD, working) : NULL;
        numf_free(argument[1]); argument[1] = numf_scaled(gap, -1, false, working);
        result[1] = argument[1] ? numf_binary(value[1], argument[1], NUMF_ADD, working) : NULL;
        for (unsigned c = 0; c < 2; ++c) result[c] = numf_scaled_take(result[c], 0, true);
    }
    ok = pair_valid(result);
 done:
    numf_clear(argument, 2); numf_clear(value, 2); numf_clear(w, 2);
    return ok;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    bool exact_pi = named_identity(request->parts[0], NUMF_CONST_PI);
    if (numr_is_zero(request->parts[0]) || named_identity(request->parts[0], NUMF_CONST_2PI)) {
        errno = EDOM; return NULL;
    }
    size_t working = request->precision + 160;
    while (working <= 16000) {
        numf_t *z[2] = {0}, *argument[2] = {0}, *value[2] = {0}, *rounded[2] = {0};
        numf_t *owned = NULL, *gap = NULL, *difference = NULL;
        numc_t *answer = NULL;
        bool reduced = false, reflected = false, conjugated = false;
        int status = -1;
        __int128 peak = 0, tail = INT64_MIN, inner_error = INT64_MIN;
        z[0] = numf_clausen_reduce(request->parts[0], working + 16, &reduced);
        const numf_t *ordinate = z[0] ? numr_float_operand(request->parts[1], working + 32, &owned) : NULL;
        z[1] = ordinate ? numf_with_precision(ordinate, working + 16) : NULL;
        if (!pair_valid(z)) goto done;
        if (reduced && !exact_pi && numf_top(z[0]) < 24 - (__int128)working) { status = 0; goto done; }
        if (request->order >= 3 && numf_top(z[0]) >= -2 &&
            2 * numf_top(z[1]) < -(__int128)request->precision - 48) {
            int axis = near_axis(request, ordinate, exact_pi, working, &answer);
            if (axis < 0) goto done;
            if (axis > 0) { status = 1; goto done; }
        }
        reflected = negative(z[0]);
        if (reflected)
            for (unsigned c = 0; c < 2; ++c) z[c] = numf_scaled_take(z[c], 0, true);
        conjugated = negative(z[1]);
        if (conjugated) z[1] = numf_scaled_take(z[1], 0, true);
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working + 32);
        gap = exact_pi ? numf_small(0, working) : pi ? numf_binary(pi, z[0], NUMF_SUBTRACT, working) : NULL;
        if (!gap) goto done;
        numf_view_t y;
        bool small = numf_top(z[1]) <= 0 || (numf_borrow(z[1], &y) && y.count == 1 && y.words[0] == 1 && !y.scale);
        if (request->order == 1) {
            if (!first(z, gap, small, working, value)) goto done;
            peak = maximum(pair_top(value), -maximum(numf_top(z[0]), numf_top(z[1])));
        } else if (small) {
            difference = numf_with_long(z[0], 2, NUMF_SUBTRACT, working);
            if (!difference) goto done;
            bool endpoint = !negative(difference);
            argument[0] = numf_with_precision(endpoint ? gap : z[0], working);
            argument[1] = numf_scaled(z[1], 0, endpoint, working);
            if (!pair_valid(argument) || !expansion(request->order, argument, endpoint, working, value, &peak, &tail))
                goto done;
        } else if (!outer(request->order, z, gap, working, value, &peak, &inner_error)) goto done;
        __int128 radius = 80 + 2 * bit_length(working) - (__int128)working + peak;
        radius = maximum(radius, maximum(tail, inner_error + 4));
        status = 1;
        for (unsigned c = 0; status > 0 && c < 2; ++c) {
            if (exact_pi && c == (request->order & 1 ? 1u : 0u)) {
                rounded[c] = numf_small(0, request->precision);
                status = rounded[c] ? 1 : -1; continue;
            }
            if ((reflected && !(request->order & 1)) != (c && conjugated))
                value[c] = numf_scaled_take(value[c], 0, true);
            __int128 allowance = radius - numf_top(value[c]) + numf_precision(value[c]);
            status = allowance > UINT_MAX ? 0 : numf_round_relative(value[c], allowance < 0 ? 0 : (unsigned)allowance,
                                                                    request->precision, rounded + c);
        }
        if (status > 0) { answer = numc_capture_floats(rounded[0], rounded[1]); status = answer ? 1 : -1; }
 done:
        numf_clear(z, 2); numf_clear(argument, 2); numf_clear(value, 2); numf_clear(rounded, 2);
        numf_free(owned); numf_free(gap); numf_free(difference);
        if (status > 0) return answer;
        if (status < 0) return NULL;
        working += working < 512 ? 64 : working / 2;
    }
    errno = ERANGE; return NULL;
}

/* Keep the original two real components intact until final independently rounded publication. */
numc_t *numc_clausen_order(unsigned long order, const numc_t *source, size_t precision)
{
    if (order == 2) return numc_clausen2(source, precision);
    if (!source || numc_is_real(source) || !order || order > 4096 || !num_precision_valid(precision) || precision > 8192) {
        errno = EINVAL; return NULL;
    }
    request_t request = {(unsigned)order, {numc_component(source, NUMC_REAL), numc_component(source, NUMC_IMAGINARY)},
                         precision};
    return numf_workspace_run(evaluate, &request);
}
