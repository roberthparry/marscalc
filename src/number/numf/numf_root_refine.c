/**
 * @file numf_root_refine.c
 * @brief Positive real roots with bounded square-root chains and precision-growing Newton refinement.
 *
 * Only finite arithmetic supplies the answer. A binary64 estimate guides convergence but never decides
 * acceptance. Each source is recaptured from its original dyadic words or exact ratio. Rounded powers
 * enclose the Newton quotient, and the residual exponent bounds the curvature remainder. An
 * explicit final interval settles rounding; doubtful halfways return to the exact integer-root kernel.
 * Temporary owners share the ordinary finite workspace. No numerical library or coefficient table
 * supplies result digits, no scratch escapes, and the process precision is never changed.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct _root_refinement_t root_refinement_t;
struct _root_refinement_t {
    const numf_view_t *dyadic;
    number_t numerator, denominator;
    numf_t *(*capture)(const root_refinement_t *, size_t);
    unsigned long degree;
    size_t precision;
    int64_t exponent;
    int status;
};

static size_t source_bits(const numf_view_t *source)
{
    return (source->count - 1) * 64 + 64 - (unsigned)__builtin_clzll(source->words[source->count - 1]);
}

static int64_t root_exponent(const numf_view_t *source, unsigned long degree)
{
    __int128 top = (__int128)source->scale + source_bits(source) - 1, residue = top % degree;
    if (residue < 0)
        residue += degree;
    return (int64_t)((top - residue) / degree);
}

static numf_t *capture_dyadic(const root_refinement_t *request, size_t precision)
{
    const numf_view_t *source = request->dyadic;
    __int128 scale = (__int128)source->scale - (__int128)request->degree * request->exponent;
    return numf_round_scaled_words(source->words, source->count, scale, false, precision, 0);
}

static numf_t *capture_fraction(const root_refinement_t *request, size_t precision)
{
    numf_t *source = numf_from_fraction(request->numerator, request->denominator, precision), *result = NULL;
    numf_view_t view;
    if (source && numf_borrow(source, &view)) {
        __int128 scale = (__int128)view.scale - (__int128)request->degree * request->exponent;
        result = numf_round_scaled_words(view.words, view.count, scale, false, precision, 0);
    }
    numf_free(source);
    return result;
}

/* The seed need only be positive: every accepted answer has an independent curvature and rounding proof. */
static numf_t *root_seed(const numf_t *source, unsigned long degree)
{
    numf_view_t view;
    if (!numf_borrow(source, &view) || !view.count || view.negative)
        return NULL;
    unsigned shift = (unsigned)__builtin_clzll(view.words[view.count - 1]);
    uint64_t head = view.words[view.count - 1] << shift;
    if (shift && view.count > 1)
        head |= view.words[view.count - 2] >> (64 - shift);
    __int128 top = (__int128)view.scale + source_bits(&view) - 1;
    double logarithm = log2(ldexp((double)head, -63)) + (double)top;
    double seed = exp2(logarithm / (double)degree);
    if (!(seed > 0 && seed < 4))
        seed = 1.5;
    return numf_from_qfloat((qfloat_t){seed, 0.0}, 96);
}

/* Squaring propagates earlier product errors with their exact polynomial weights, at most degree-2 in total. */
static numf_t *root_power(const numf_t *value, unsigned long degree, size_t precision)
{
    unsigned bits = 64u - (unsigned)__builtin_clzl(degree);
    numf_t *result = NULL;
    const numf_t *previous = value;
    for (unsigned long mask = 1ul << (bits - 2); mask; mask >>= 1) {
        numf_t *next = numf_binary(previous, previous, NUMF_MULTIPLY, precision);
        numf_free(result);
        result = next;
        if (!result)
            return NULL;
        if (degree & mask) {
            next = numf_binary(result, value, NUMF_MULTIPLY, precision);
            numf_free(result);
            result = next;
            if (!result)
                return NULL;
        }
        previous = result;
    }
    return result;
}

/* Exact binary scaling follows the certificate and transfers only the independent final owner. */
static numf_t *escape_root(root_refinement_t *request, numf_t *rounded)
{
    rounded = numf_scaled_take(rounded, request->exponent, false);
    if (rounded && numf_escape(&rounded)) {
        request->status = 1;
        return rounded;
    }
    numf_free(rounded);
    return NULL;
}

/* For u=2^(1-w), source capture has relative error <=u. Each rounded square root contracts
 * the preceding relative error by at least 0.501 and adds at most u, for w>=64. At most six
 * roots therefore retain relative error <4u. The final radius allows another factor four
 * for the result binade and strict endpoint comparison; exact ties use the integer fallback. */
static numf_t *square_root_chain(root_refinement_t *request)
{
    for (size_t guard = 16; guard <= 64; guard *= 2) {
        if (request->precision > SIZE_MAX - guard || !num_precision_valid(request->precision + guard)) {
            errno = EOVERFLOW;
            return NULL;
        }
        size_t working = request->precision + guard;
        numf_t *root = request->capture(request, working), *rounded = NULL;
        for (unsigned long remaining = request->degree; root && remaining > 1; remaining >>= 1) {
            numf_t *next = numf_sqrt(root, working);
            numf_free(root);
            root = next;
        }
        int status = root ? numf_round_relative(root, 4, request->precision, &rounded) : -1;
        numf_free(root);
        if (status < 0)
            return NULL;
        if (status)
            return escape_root(request, rounded);
    }
    request->status = 0;
    return NULL;
}

/* With u=2^(1-w), source capture and the rounded power contribute <4*n*u relative error.
 * Measure b by the residual exponent, capped at w-bits(n)-8: |a-r^n|<2^(top(a)-b+2).
 * For b>=16, n<=100 this implies |root(a)-r|<2^(top(r)-b+3). Taylor curvature then
 * bounds the exact Newton error by n*2^(top(r)-2b+7). Quotient and denominator precision
 * need only retain w-b+bits(n)+12 bits: their errors multiply the small residual. Rounded
 * products, residual and correction together add <64*u*r. Two further radius bits cover
 * summing both bounds and a changed binade. Neither the seed nor agreement of retries
 * determines acceptance: only this original-source error interval settles final rounding. */
static void *refine_workspace(void *context)
{
    root_refinement_t *request = context;
    if (!(request->degree & (request->degree - 1)))
        return square_root_chain(request);
    unsigned order_bits = 64u - (unsigned)__builtin_clzl(request->degree);
    size_t guard = 32 + order_bits;
    if (request->precision > SIZE_MAX - guard || !num_precision_valid(request->precision + guard)) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t limit = request->precision + guard, working = 96, full_attempts = 0;
    if (limit < working)
        limit = working;
    /* Plan backwards to avoid a near-final step wider than convergence requires. This schedule
     * only chooses work: measured residuals and the unchanged error interval still decide acceptance. */
    size_t levels[64], remaining = 0, level = limit;
    while (level > working) {
        levels[remaining++] = level;
        level = (level + order_bits + 25) / 2;
    }
    unsigned attempts = 2 * (64u - (unsigned)__builtin_clzl(limit)) + 8;
    numf_t *initial = request->capture(request, working);
    numf_t *root = initial ? root_seed(initial, request->degree) : NULL, *rounded = NULL;
    numf_free(initial);
    unsigned step = 0;
    for (; root && step < attempts; ++step) {
        numf_t *values[7] = {request->capture(request, working)};
        if (values[0])
            values[1] = root_power(root, request->degree - 1, working);
        if (values[1])
            values[2] = numf_binary(values[1], root, NUMF_MULTIPLY, working);
        if (!values[2]) {
            numf_clear(values, 7);
            break;
        }
        size_t maximum_prefix = working - order_bits - 8;
        values[3] = numf_binary(values[0], values[2], NUMF_SUBTRACT, working);
        if (!values[3]) {
            numf_clear(values, 7);
            break;
        }
        __int128 residual_top = numf_top(values[3]), gap = numf_top(values[0]) - residual_top;
        size_t prefix = residual_top == INT64_MIN || gap > maximum_prefix ? maximum_prefix : gap > 0 ? (size_t)gap : 0;
        size_t correction_bits = working - prefix + order_bits + 12;
        values[4] = numf_with_long(values[1], (long)request->degree, NUMF_MULTIPLY, correction_bits);
        if (values[4])
            values[5] = numf_binary(values[3], values[4], NUMF_DIVIDE, correction_bits);
        if (values[5])
            values[6] = numf_binary(root, values[5], NUMF_ADD, working);
        if (!values[6]) {
            numf_clear(values, 7);
            break;
        }
        int status = 0;
        if (prefix >= 16 && working > request->precision) {
            int64_t curvature = (int64_t)working - 2 * (int64_t)prefix + order_bits + 7;
            unsigned radius = (unsigned)(curvature > 7 ? curvature : 7) + 2;
            status = numf_round_relative(values[6], radius, request->precision, &rounded);
        }
        numf_free(root);
        root = values[6];
        values[6] = NULL;
        numf_clear(values, 7);
        if (status < 0)
            break;
        if (status) {
            rounded = escape_root(request, rounded);
            break;
        }
        if (working == limit && ++full_attempts == 3) {
            request->status = 0;
            break;
        }
        working = remaining ? levels[--remaining] : limit;
    }
    if (step == attempts)
        request->status = 0;
    numf_free(root);
    if (request->status != 1) {
        numf_free(rounded);
        return NULL;
    }
    return rounded;
}

/* Borrow the original dyadic for every precision step, returning to exact rooting on an ambiguous interval. */
int numf_root_refine_view(const numf_view_t *source, unsigned long degree, size_t precision, numf_t **result)
{
    if (!source || !source->count || !source->words || source->negative || degree < 4 || degree > 100 ||
        !result || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    root_refinement_t request = {.dyadic = source, .capture = capture_dyadic, .degree = degree,
        .precision = precision, .exponent = root_exponent(source, degree), .status = -1};
    numf_t *value = numf_workspace_run(refine_workspace, &request);
    if (request.status == 1)
        *result = value;
    return request.status;
}

/* The first coarse capture chooses only a power-of-two normalisation; every numerical retry uses the exact ratio. */
int numf_root_refine_fraction(number_t numerator, number_t denominator, unsigned long degree,
                              size_t precision, numf_t **result)
{
    if (degree < 4 || degree > 100 || !result || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    numf_t *initial = numf_from_fraction(numerator, denominator, 64);
    numf_view_t view;
    if (!initial || !numf_borrow(initial, &view)) {
        numf_free(initial);
        return -1;
    }
    if (!view.count || view.negative) {
        numf_free(initial);
        errno = EDOM;
        return -1;
    }
    root_refinement_t request = {.numerator = numerator, .denominator = denominator, .capture = capture_fraction,
        .degree = degree, .precision = precision, .exponent = root_exponent(&view, degree), .status = -1};
    numf_free(initial);
    numf_t *value = numf_workspace_run(refine_workspace, &request);
    if (request.status == 1)
        *result = value;
    return request.status;
}
