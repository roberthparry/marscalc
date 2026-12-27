/**
 * @file numc_power.c
 * @brief Enclosed principal Cartesian powers composed from certified logarithms and exponentials.
 *
 * Ordinary finite inputs retain their original dyadic coordinates. The logarithm and exponential
 * use the same endpoint-certified elementary entries as their public families. Exact product-sums
 * form the intervening complex product. A propagated absolute error enclosure, rather than agreement
 * between approximations, decides each final coordinate. Unsupported domains and ambiguous component
 * roundings decline to the existing general power path without changing source values or precision.
 */
#include <errno.h>
#include <limits.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_REAL_INTERNAL_ACCESS
#include "number_real.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numc_t *base;
    numf_view_t exponent[2];
    __int128 exponent_top;
    size_t precision;
    int status;
} power_request_t;

static __int128 view_top(const numf_view_t *value)
{
    return value->count ? (__int128)value->scale + (__int128)value->count * 64 -
        __builtin_clzll(value->words[value->count - 1]) : INT64_MIN;
}

typedef struct {
    const numr_t *imaginary;
    bool half;
    bool negative;
} axis_growth_t;

/* The non-zero radial factor refines independently of a structurally zero Cartesian coordinate. */
static number_t axis_growth_work(const void *context, size_t working)
{
    const axis_growth_t *request = context;
    NUM_SCOPE(scope);
    number_t angle = num_const_prec(NUM_PI, working);
    if (request->half) angle = num_mul(angle, NUM_HALF);
    number_t coefficient = num_const_prec(numr_borrow_number(request->imaginary), working);
    number_t argument = num_mul(angle, coefficient);
    if (!request->negative) argument = num_neg(argument);
    return num_scope_detach(num_exp(argument));
}

/* Capture only exact quarter turns. Stored dyadics use their canonical low bits, while
 * exact integer/fraction components retain their own reduction before the bounded residue. */
static bool quarter_turn(const numr_t *real, bool half, bool angle_negative, unsigned *index, bool *negative)
{
    if (numr_is_named(real)) return false;
    if (numr_kind(real) == NUMR_FLOAT) {
        numf_view_t view;
        if (!numf_borrow(numr_float_borrow(real), &view)) return false;
        __int128 scale = (__int128)view.scale + !half;
        if (view.count && scale < 0) return false;
        *index = !view.count || scale >= 2 ? 0 : (unsigned)((view.words[0] << (unsigned)scale) & 3);
        *negative = view.negative != angle_negative;
    } else {
        number_t value = numr_exact_copy(real), doubled = half ? num_clone(value) : num_mul_long(value, 2);
        if (!num_is_valid(doubled) || !num_is_integer(doubled)) {
            num_destroy(&value); num_destroy(&doubled);
            return false;
        }
        number_t integer = num_integer_capture(doubled), magnitude = num_abs(integer);
        number_t four = num_create_from_long(4), residue = num_mod(magnitude, four);
        long reduced;
        bool ok = num_to_long(residue, &reduced);
        if (ok) {
            *index = (unsigned)reduced;
            *negative = (num_sign(doubled) < 0) != angle_negative;
        }
        num_destroy(&residue); num_destroy(&four); num_destroy(&magnitude);
        num_destroy(&integer); num_destroy(&doubled); num_destroy(&value);
        if (!ok) return false;
    }
    if (*negative) *index = (4 - *index) & 3;
    return true;
}

/* Principal unit-axis powers can have an exact zero even with a genuinely complex exponent.
 * Preserve that algebra before logarithm capture: (exp(i*theta))^(a+i*b) has radial factor
 * exp(-theta*b) and an exact quarter-turn direction whenever theta*a is such a turn. */
static int axis_power(const numc_t *base, const numc_t *exponent, size_t precision, numc_t **result)
{
    const numr_t *r = numc_component(base, NUMC_REAL), *i = numc_component(base, NUMC_IMAGINARY);
    const numr_t *a = numc_component(exponent, NUMC_REAL), *b = numc_component(exponent, NUMC_IMAGINARY);
    if (numr_is_zero(b) || numr_classification(a) || numr_classification(b)) return 0;
    bool half = numr_is_zero(r), negative = numr_signbit(i);
    number_t axis = numr_borrow_number(half ? i : r);
    bool unit = half ? num_eq(axis, NUM_ONE) || num_eq(axis, NUM_NEG_ONE) :
        numr_is_zero(i) && num_eq(axis, NUM_NEG_ONE);
    if (!unit) return 0;
    NUM_SCOPE(scope);
    unsigned turn;
    bool backwards;
    if (!quarter_turn(a, half, negative, &turn, &backwards)) return 0;
    long reduced = turn ? backwards ? -(long)((4 - turn) & 3) : (long)turn : backwards ? -4 : 4;
    number_t pi = num_const_prec(NUM_PI, precision), numerator = num_create_from_long(reduced);
    number_t coefficient = num_div(numerator, NUM_TWO), phase = num_mul(pi, coefficient);
    number_t sine = {0}, cosine = {0};
    if (!num_is_valid(phase) || num_sincos(phase, &sine, &cosine)) return -1;
    axis_growth_t request = {b, half, negative};
    number_t growth = num_refine_math(&request, precision, axis_growth_work);
    if (!num_is_valid(growth)) return -1;
    numr_t real_growth = num_real_borrow(growth);
    numf_t *owned = NULL, *parts[2] = {0};
    const numf_t *factor = numr_float_operand(&real_growth, precision, &owned);
    const number_t directions[] = {cosine, sine};
    for (unsigned part = 0; factor && part < 2; ++part) {
        bool zero = num_is_zero(directions[part]);
        /* Exact sin(k*pi) retains the sign of its argument; exact cosine zeros are positive. */
        parts[part] = zero ? numf_from_words(NULL, 0, 0, part && backwards, precision) :
            numf_scaled(factor, 0, num_sign(directions[part]) < 0, precision);
        if (!parts[part]) break;
    }
    numc_t *answer = parts[0] && parts[1] ? numc_capture_floats(parts[0], parts[1]) : NULL;
    numf_clear(parts, 2); numf_free(owned);
    if (!answer) return -1;
    *result = answer;
    return 1;
}

/* If L and Y bound the largest logarithm/exponent coordinates, captured logarithm error
 * and one correctly rounded product give a product L1 error below 2^(Y+L-w+4).
 * With that radius below1/4, |exp(t+d)-exp(t)| <= 2*|exp(t)|*|d|. The largest
 * rounded exponential coordinate bounds |exp(t)| within a further factor eight.
 * The larger 2^(E-w+max(4,Y+L+10)) radius also contains its final coordinate rounding. */
static void *power_workspace(void *context)
{
    power_request_t *request = context;
    for (size_t extra = 64; extra <= 192; extra += 64) {
        size_t working = request->precision + extra;
        numf_t *logarithm[2] = {0}, *product[2] = {0}, *exponential[2] = {0}, *rounded[2] = {0};
        numc_t *argument = NULL;
        int status = numc_elementary_enclosed_parts(request->base, NUMF_LOG, working, logarithm);
        if (status <= 0) { request->status = status; return NULL; }
        numf_view_t log_views[2];
        if (!numf_borrow(logarithm[0], log_views) || !numf_borrow(logarithm[1], log_views + 1)) {
            request->status = -1;
            numf_clear(logarithm, 2);
            return NULL;
        }
        __int128 real_top = view_top(log_views), imaginary_top = view_top(log_views + 1);
        __int128 logarithm_top = real_top > imaginary_top ? real_top : imaginary_top;
        if (logarithm_top < -16 || logarithm_top > 16) {
            numf_clear(logarithm, 2);
            return NULL;
        }
        product[0] = numf_product_sum_views(log_views, request->exponent, log_views + 1,
                                           request->exponent + 1, true, working);
        if (product[0]) product[1] = numf_product_sum_views(log_views, request->exponent + 1, log_views + 1,
                                                           request->exponent, false, working);
        numf_clear(logarithm, 2);
        argument = product[1] ? numc_capture_floats(product[0], product[1]) : NULL;
        numf_clear(product, 2);
        status = argument ? numc_elementary_enclosed_parts(argument, NUMF_EXP, working, exponential) : -1;
        numc_free(argument);
        if (status <= 0) { request->status = status; return NULL; }
        real_top = numf_top(exponential[0]); imaginary_top = numf_top(exponential[1]);
        __int128 largest = real_top > imaginary_top ? real_top : imaginary_top;
        __int128 allowance = request->exponent_top + logarithm_top + 10;
        if (allowance < 4) allowance = 4;
        __int128 error = largest - working + allowance;
        status = 1;
        for (unsigned part = 0; part < 2 && status > 0; ++part)
            status = numf_round_absolute(exponential[part], error, request->precision, rounded + part);
        numf_clear(exponential, 2);
        numc_t *result = status > 0 ? numc_capture_floats(rounded[0], rounded[1]) : NULL;
        numf_clear(rounded, 2);
        if (status) {
            request->status = result ? 1 : -1;
            return result;
        }
    }
    return NULL;
}

/* Bounded admission preserves every original operand bit and leaves other power domains to their owner. */
int numc_power_bounded(const numc_t *base, const numc_t *exponent, size_t precision, numc_t **result)
{
    if (!base || !exponent || !result || !num_precision_valid(precision)) { errno = EINVAL; return -1; }
    if (precision > 65504 - 192) return 0;
    int axis = axis_power(base, exponent, precision, result);
    if (axis) return axis;
    numf_view_t views[4];
    if (!numc_borrow_binary_views(base, exponent, views) || !(views[0].count || views[1].count) ||
        !(views[2].count || views[3].count)) return 0;
    __int128 real_top = view_top(views + 2), imaginary_top = view_top(views + 3);
    __int128 top = real_top > imaginary_top ? real_top : imaginary_top;
    if (top < -16 || top > 16) return 0;
    power_request_t request = {.base = base, .exponent = {views[2], views[3]}, .exponent_top = top,
                              .precision = precision};
    numc_t *answer = numf_workspace_run(power_workspace, &request);
    if (request.status > 0) *result = answer;
    return request.status;
}
