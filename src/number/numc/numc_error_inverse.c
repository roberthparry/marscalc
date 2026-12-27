/**
 * @file numc_error_inverse.c
 * @brief Principal complex inverse-error work with exact source profiles and explicit residual bounds.
 *
 * For |y| <= 3/4, Rouche's theorem gives one zero of erf(w)-y inside |w|<1. Pure imaginary
 * targets of magnitude below3/2 also have their unique imaginary inverse there by monotonicity. On that disc,
 * Re(erf'(w)) > 1/6, so the root is within six times the complex residual of any trial point
 * in the disc. Iterations only find trial points: this independent residual bound and exact
 * endpoint rounding decide acceptance. The extension uses an independent local Rouche enclosure
 * and the first-quadrant principal region described in the module guide. Small complementary
 * probabilities are preserved before coercion. No external numerical implementation supplies digits.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMC_ERROR_INTERNAL_ACCESS
#include "numc_error.h"

/* Cover bounded-series, term-length and root-enclosure powers before resorting to a wider retry. */
enum { inverse_guard_bits = 112 };

typedef struct {
    const numr_t *source[2];
    size_t precision;
    bool complement;
    bool axis[2];
    size_t work_precision;
    __int128 *work_error;
    bool general;
} inverse_request_t;

static __int128 maximum(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static bool product(numf_t *const a[2], numf_t *const b[2], size_t bits, numf_t **result)
{
    const numf_t *left[2] = {a[0], a[1]}, *right[2] = {b[0], b[1]};
    return numc_product_work_parts(left, right, bits, result);
}

/* A positive clearance exceeding the explicit norm-rounding budget certifies the open disc. */
static int inside(numf_t *const point[2], unsigned numerator, int64_t shift, size_t bits,
                    __int128 coordinate_error)
{
    numf_t *work[6] = {numf_binary(point[0], point[0], NUMF_MULTIPLY, bits),
                       numf_binary(point[1], point[1], NUMF_MULTIPLY, bits)};
    work[2] = work[0] && work[1] ? numf_binary(work[0], work[1], NUMF_ADD, bits) : NULL;
    work[3] = work[2] ? numf_small(numerator, bits) : NULL;
    work[4] = work[3] ? numf_scaled(work[3], shift, false, bits) : NULL;
    work[5] = work[4] ? numf_binary(work[4], work[2], NUMF_SUBTRACT, bits) : NULL;
    int status = -1;
    if (work[5]) {
        numf_view_t gap;
        if (numf_borrow(work[5], &gap)) {
            __int128 budget = maximum(8 - (__int128)bits, coordinate_error + 6);
            status = gap.count && numf_top(work[5]) > budget ? (gap.negative ? 2 : 1) : 0;
        }
    }
    numf_clear(work, 6);
    return status;
}

static __int128 pair_top(numf_t *const pair[2])
{
    return maximum(numf_top(pair[0]), numf_top(pair[1]));
}

static bool exact_unit(const numr_t *source)
{
    if (numr_kind(source) == NUMR_FLOAT) {
        numf_view_t view;
        return !numr_is_named(source) && numr_borrow_float(source, &view) && !view.negative &&
               view.count == 1 && view.words[0] == 1 && view.scale == 0;
    }
    number_t copy = numr_exact_copy(source);
    bool unit = num_is_valid(copy) && num_eq(copy, NUM_ONE);
    num_destroy(&copy);
    return unit;
}

static int round_pair(numf_t *const point[2], numf_t *const target[2], const inverse_request_t *request,
                       __int128 radius, numf_t **rounded)
{
    for (unsigned component = 0; component < 2; ++component) {
        if (request->axis[component]) {
            rounded[component] = request->general || (!component && request->complement) ?
                                   numf_small(0, request->precision) :
                                   numf_with_precision(target[component], request->precision);
            if (!rounded[component])
                return -1;
            continue;
        }
        numf_view_t view;
        if (!numf_borrow(point[component], &view))
            return -1;
        if (!view.count)
            return 0;
        __int128 allowance = radius - numf_top(point[component]) + view.precision;
        if (allowance > UINT_MAX)
            return 0;
        int status = numf_round_relative(point[component], allowance < 0 ? 0 : (unsigned)allowance,
                                          request->precision, rounded + component);
        if (status <= 0)
            return status;
    }
    return 1;
}

/* Chebyshev is cubic locally; bounded Halley corrections first bring endpoint seeds into that region. */
static bool update(numf_t **point, numf_t *const residual[2], size_t bits, bool complement, bool bounded)
{
    numf_t *square[2] = {0}, *inverse[2] = {0}, *correction[2] = {0};
    numf_t *quadratic[2] = {0}, *cubic[2] = {0}, *next[2] = {0};
    numf_t *norm = NULL, *part = NULL;
    bool ok = false;
    if (!product(point, point, bits, square) ||
        !numc_elementary_work_parts(square[0], square[1], NUMF_EXP, bits, inverse, inverse + 1))
        goto finish;
    const numf_t *root_pi = numf_constant_borrow(NUMF_CONST_SQRT_PI, bits);
    if (!root_pi)
        goto finish;
    for (unsigned c = 0; c < 2; ++c)
        if (!numf_replace(inverse + c, numf_binary(inverse[c], root_pi, NUMF_MULTIPLY, bits)) ||
            !numf_replace(inverse + c, numf_scaled(inverse[c], -1, complement, bits)))
            goto finish;
    if (!product(residual, inverse, bits, correction))
        goto finish;
    bool halley = !bounded && pair_top(point) + pair_top(correction) > -4;
    if (halley) {
        if (!product(point, correction, bits, quadratic) ||
            !numf_replace(quadratic, numf_with_long(quadratic[0], 1, NUMF_ADD, bits)) ||
            !numf_replace(quadratic + 1, numf_scaled(quadratic[1], 0, true, bits)))
            goto finish;
        norm = numf_binary(quadratic[0], quadratic[0], NUMF_MULTIPLY, bits);
        part = numf_binary(quadratic[1], quadratic[1], NUMF_MULTIPLY, bits);
        if (!norm || !part || !numf_replace(&norm, numf_binary(norm, part, NUMF_ADD, bits)) ||
            !product(correction, quadratic, bits, cubic))
            goto finish;
        for (unsigned c = 0; c < 2; ++c)
            if (!numf_replace(correction + c, numf_binary(cubic[c], norm, NUMF_DIVIDE, bits)))
                goto finish;
        __int128 shift = pair_top(correction) + 2;
        if (shift > INT64_MAX) {
            errno = ERANGE;
            goto finish;
        }
        if (shift > 0)
            for (unsigned c = 0; c < 2; ++c)
                if (!numf_replace(correction + c, numf_scaled(correction[c], -(int64_t)shift, false, bits)))
                    goto finish;
    } else if (!product(correction, correction, bits, quadratic) || !product(point, quadratic, bits, cubic))
        goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        next[c] = numf_binary(point[c], correction[c], NUMF_SUBTRACT, bits);
        if (!next[c] || (!halley && !numf_replace(next + c, numf_binary(next[c], cubic[c], NUMF_ADD, bits))))
            goto finish;
    }
    if (bounded && inside(next, 1, 0, bits, INT64_MIN) != 1) {
        errno = ERANGE;
        goto finish;
    }
    numf_clear(point, 2);
    point[0] = next[0];
    point[1] = next[1];
    next[0] = next[1] = NULL;
    ok = true;
finish:
    numf_clear(square, 2);
    numf_clear(inverse, 2);
    numf_clear(correction, 2);
    numf_clear(quadratic, 2);
    numf_clear(cubic, 2);
    numf_clear(next, 2);
    numf_free(norm);
    numf_free(part);
    return ok;
}

/* Seed only: neither this approximation nor agreement between iterates certifies a returned digit. */
static bool general_seed(numf_t *const target[2], bool complement, size_t bits, numf_t **point)
{
    numf_t *q[2] = {0}, *other[2] = {0}, *logarithm[2] = {0}, *second[2] = {0};
    numf_t *centre[2] = {0}, *square[2] = {0}, *radical[2] = {0};
    numf_t *coefficient = NULL, *offset = NULL;
    bool ok = false;
    q[0] = complement ? numf_with_precision(target[0], bits) :
                         numf_with_long(target[0], 1, NUMF_SUBTRACT, bits);
    if (!q[0] || (!complement && !numf_replace(q, numf_scaled(q[0], 0, true, bits))))
        goto finish;
    q[1] = numf_scaled(target[1], 0, !complement, bits);
    other[0] = q[1] ? numf_with_long(q[0], 2, NUMF_SUBTRACT, bits) : NULL;
    if (!other[0] || !numf_replace(other, numf_scaled(other[0], 0, true, bits)))
        goto finish;
    other[1] = numf_scaled(q[1], 0, true, bits);
    if (!other[1] || !numc_elementary_work_parts(q[0], q[1], NUMF_LOG, bits, logarithm, logarithm + 1) ||
        !numc_elementary_work_parts(other[0], other[1], NUMF_LOG, bits, second, second + 1))
        goto finish;
    coefficient = numf_small(147, bits);
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, bits);
    if (!coefficient || !pi ||
        !numf_replace(&coefficient, numf_with_long(coefficient, 1000, NUMF_DIVIDE, bits)))
        goto finish;
    offset = numf_binary(pi, coefficient, NUMF_MULTIPLY, bits);
    numf_t *two = offset ? numf_small(2, bits) : NULL;
    bool inverted = two && numf_replace(&offset, numf_binary(two, offset, NUMF_DIVIDE, bits));
    numf_free(two);
    if (!inverted)
        goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        if (!numf_replace(logarithm + c, numf_binary(logarithm[c], second[c], NUMF_ADD, bits)))
            goto finish;
        centre[c] = numf_scaled(logarithm[c], -1, false, bits);
        if (!centre[c] || (!c && !numf_replace(centre, numf_binary(centre[0], offset, NUMF_ADD, bits))))
            goto finish;
    }
    if (!product(centre, centre, bits, square))
        goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        if (!numf_replace(logarithm + c, numf_binary(logarithm[c], coefficient, NUMF_DIVIDE, bits)) ||
            !numf_replace(square + c, numf_binary(square[c], logarithm[c], NUMF_SUBTRACT, bits)))
            goto finish;
    }
    if (!numc_elementary_work_parts(square[0], square[1], NUMF_MATH_SQRT, bits, radical, radical + 1))
        goto finish;
    for (unsigned c = 0; c < 2; ++c)
        if (!numf_replace(radical + c, numf_binary(radical[c], centre[c], NUMF_SUBTRACT, bits)))
            goto finish;
    ok = numc_elementary_work_parts(radical[0], radical[1], NUMF_MATH_SQRT, bits, point, point + 1);
    for (unsigned c = 0; c < 2 && ok; ++c) {
        numf_view_t view;
        ok = numf_borrow(point[c], &view) &&
             numf_replace(point + c, numf_scaled(point[c], 0, view.negative, bits));
    }
finish:
    numf_clear(q, 2);
    numf_clear(other, 2);
    numf_clear(logarithm, 2);
    numf_clear(second, 2);
    numf_clear(centre, 2);
    numf_clear(square, 2);
    numf_clear(radical, 2);
    numf_free(coefficient);
    numf_free(offset);
    return ok;
}

/* A strict integer ceiling for bounded work arguments; this never supplies numerical result digits. */
static bool coordinate_bound(const numf_t *coordinate, unsigned *result)
{
    numf_view_t view;
    if (!numf_borrow(coordinate, &view))
        return false;
    __int128 top = numf_top(coordinate);
    if (top > 16) {
        errno = ERANGE;
        return false;
    }
    if (top <= 0) {
        *result = view.count ? 1 : 0;
        return true;
    }
    if (view.scale >= 0) {
        *result = (unsigned)(view.words[0] << view.scale) + 1;
        return true;
    }
    size_t dropped = (size_t)-(__int128)view.scale, whole = dropped / 64;
    unsigned part = dropped % 64;
    uint64_t low = whole < view.count ? view.words[whole] : 0;
    uint64_t high = whole + 1 < view.count ? view.words[whole + 1] : 0;
    *result = (unsigned)(low >> part | (part ? high << (64 - part) : 0)) + 1;
    return true;
}

/* A local Rouche disc has radius at least four residuals divided by |erf'(point)|. On the
 * stated small disc the derivative varies by less than1/4. The first-quadrant principal
 * region is then identified by the enclosed signs and the phase2*x*y<pi. */
static int general_radius(numf_t *const point[2], const inverse_request_t *request,
                            __int128 residual, size_t bits, __int128 *radius)
{
    if (pair_top(point) > 8)
        return 0;
    numf_t *square[2] = {0};
    if (!product(point, point, bits, square))
        return -1;
    numf_t *norm = numf_elementary(NUMF_EXP, square[0], 64);
    bool ok = norm != NULL;
    /* At these bounded coordinates, the work square has absolute error below1. Multiplying
     * its correctly rounded exponential by8 strictly covers that error and the normaliser. */
    __int128 inverse_top = norm ? numf_top(norm) + 3 : 0;
    numf_free(norm);
    __int128 proposed = residual + inverse_top + 5;
    __int128 norm_top = maximum(0, pair_top(point) + 1);
    int status = 0;
    if (!ok) {
        status = -1;
        goto finish;
    }
    if (proposed + norm_top > -5)
        goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        numf_view_t coordinate;
        if (!numf_borrow(point[c], &coordinate)) {
            status = -1;
            goto finish;
        }
        if (!request->axis[c] && (!coordinate.count || coordinate.negative ||
                                  numf_top(point[c]) <= proposed + 1))
            goto finish;
    }
    if (!request->axis[0] && !request->axis[1]) {
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, bits);
        numf_t *gap = pi ? numf_binary(pi, square[1], NUMF_SUBTRACT, bits) : NULL;
        numf_view_t clearance;
        bool valid = gap && numf_borrow(gap, &clearance);
        __int128 error = maximum(proposed + pair_top(point) + 4, 2 * pair_top(point) - bits + 5);
        bool enclosed = valid && clearance.count && !clearance.negative && numf_top(gap) > error + 1;
        numf_free(gap);
        if (!valid) {
            status = -1;
            goto finish;
        }
        if (!enclosed)
            goto finish;
    }
    *radius = proposed;
    status = 1;
finish:
    numf_clear(square, 2);
    return status;
}

static int inverse_at_budget(const inverse_request_t *request, size_t working, numf_t **rounded,
                               size_t *suggested_working)
{
    numf_t *owned[2] = {0}, *target[2] = {0}, *point[2] = {0};
    const numf_t *source[2] = {numr_float_operand(request->source[0], working, owned),
                               numr_float_operand(request->source[1], working, owned + 1)};
    int status = -1;
    if (!source[0] || !source[1])
        goto finish;
    target[0] = request->complement && !request->general ? numf_with_long(source[0], 1, NUMF_SUBTRACT, working) :
                                      numf_with_precision(source[0], working);
    if (request->complement && !request->general && target[0] &&
        !numf_replace(target, numf_scaled(target[0], 0, true, working)))
        goto finish;
    target[1] = numf_scaled(source[1], 0, request->complement && !request->general, working);
    __int128 capture = maximum(numf_top(source[0]), numf_top(source[1]));
    if (request->complement && !request->general)
        capture = maximum(capture, 1);
    capture += 4 - (__int128)working;
    if (!target[0] || !target[1])
        goto finish;
    if (request->axis[0] && request->axis[1]) {
        size_t precision = request->work_precision ? working : request->precision;
        rounded[0] = request->complement ? numf_small(0, precision) : numf_with_precision(target[0], precision);
        rounded[1] = numf_with_precision(target[1], precision);
        status = rounded[0] && rounded[1] ? 1 : -1;
        if (status > 0 && request->work_precision)
            *request->work_error = -(__int128)working;
        goto finish;
    }
    status = request->general ? 1 : inside(target, 9, -4, working, capture);
    if (!request->general && status >= 0 && status != 1 && request->axis[0])
        status = inside(target, 9, -2, working, capture);
    if (status != 1) {
        if (status == 2) {
            errno = ENOTSUP;
            status = -1;
        }
        goto finish;
    }
    status = -1;
    if (!request->work_precision && !request->general) {
        __int128 a = numf_top(target[0]), b = numf_top(target[1]);
        if ((!request->axis[0] && a == INT64_MIN) || (!request->axis[1] && b == INT64_MIN)) {
            status = 0;
            goto finish;
        }
        if (a != INT64_MIN && b != INT64_MIN) {
            __int128 gap = a > b ? a - b : b - a;
            if (gap > 16) {
                if (gap > 65500 - request->precision - inverse_guard_bits) {
                    errno = ERANGE;
                    goto finish;
                }
                size_t proposed = request->precision + inverse_guard_bits + (size_t)gap;
                if (proposed > working) {
                    *suggested_working = proposed;
                    status = 0;
                    goto finish;
                }
            }
        }
    }
    size_t stages[16], level = 0;
    bool planned = working >= 1024;
    if (planned) {
        size_t stage = working;
        for (;;) {
            stages[level++] = stage;
            if (stage <= 128)
                break;
            stage = (stage + 2) / 3;
        }
    }
    size_t bits = planned ? stages[--level] : working > 128 ? 128 : working;
    const numf_t *normaliser = request->general ? NULL : numf_constant_borrow(NUMF_CONST_SQRT_PI, bits);
    if (request->general && !general_seed(target, request->complement, bits, point))
        goto finish;
    for (unsigned c = 0; c < 2; ++c) {
        if (!request->general) {
            point[c] = normaliser ? numf_binary(target[c], normaliser, NUMF_MULTIPLY, bits) : NULL;
            if (!point[c] || !numf_replace(point + c, numf_scaled(point[c], -1, false, bits)))
                goto finish;
        } else if (request->axis[c] && !numf_replace(point + c, numf_small(0, bits)))
            goto finish;
    }
    if (!request->general && request->axis[0]) {
        int bounded = inside(point, 1, 0, bits, INT64_MIN);
        if (bounded < 0)
            goto finish;
        if (bounded != 1) {
            numf_view_t sign;
            if (!numf_borrow(target[1], &sign) || !numf_replace(point + 1, numf_small(3, bits)) ||
                !numf_replace(point + 1, numf_scaled(point[1], -2, sign.negative, bits)))
                goto finish;
        }
    }
    for (;;) {
        for (unsigned iteration = 0; iteration < 32; ++iteration) {
            numf_t *forward[2] = {0}, *residual[2] = {0};
            __int128 forward_error;
            size_t forward_bits = bits;
            int tail = request->general && request->complement ?
                numc_error_tail_work(point[0], point[1], bits, forward, &forward_error) : 0;
            if (tail < 0)
                goto finish;
            if (!tail && request->general) {
                unsigned a, b;
                if (!coordinate_bound(point[0], &a) || !coordinate_bound(point[1], &b))
                    goto finish;
                size_t guard = 64 + 3 * ((size_t)a * a + (size_t)b * b);
                if (guard > 65500 - bits) {
                    errno = ERANGE;
                    goto finish;
                }
                forward_bits += guard;
            }
            bool ok = tail || numc_error_work_parts(point[0], point[1], request->general && request->complement,
                                             forward_bits, forward, &forward_error);
            for (unsigned c = 0; c < 2 && ok; ++c) {
                residual[c] = numf_binary(forward[c], target[c], NUMF_SUBTRACT, bits);
                ok = residual[c] != NULL;
            }
            if (!ok) {
                numf_clear(forward, 2);
                numf_clear(residual, 2);
                goto finish;
            }
            __int128 uncertainty = maximum(forward_error, capture);
            uncertainty = maximum(uncertainty, maximum(pair_top(forward), pair_top(target)) - bits + 2) + 2;
            __int128 radius = maximum(uncertainty, pair_top(residual)) + 5;
            bool close = pair_top(residual) <= uncertainty + 1;
            int certified = request->general ?
                general_radius(point, request, maximum(uncertainty, pair_top(residual)), bits, &radius) : 1;
            if (request->general && certified > 0)
                close = radius <= pair_top(point) - bits + 16;
            if (certified < 0) {
                numf_clear(forward, 2);
                numf_clear(residual, 2);
                goto finish;
            }
            if (certified && (!request->work_precision || bits == working)) {
                if (request->work_precision && close) {
                    rounded[0] = numf_with_precision(point[0], working);
                    rounded[1] = numf_with_precision(point[1], working);
                    status = rounded[0] && rounded[1] ? 1 : -1;
                    if (status > 0)
                        *request->work_error = radius;
                } else
                    status = request->work_precision ? 0 : round_pair(point, target, request, radius, rounded);
                if (status) {
                    numf_clear(forward, 2);
                    numf_clear(residual, 2);
                    goto finish;
                }
                numf_clear(rounded, 2);
            }
            if (!close)
                ok = update(point, residual, bits, request->general && request->complement, !request->general);
            numf_clear(forward, 2);
            numf_clear(residual, 2);
            if (!ok) {
                status = -1;
                goto finish;
            }
            if (close) {
                if (bits == working) {
                    status = 0;
                    goto finish;
                }
                bits = planned ? stages[--level] : bits > working / 3 ? working : bits * 3;
                break;
            }
            if (iteration == 31) {
                errno = ERANGE;
                status = -1;
                goto finish;
            }
        }
    }
finish:
    numf_clear(owned, 2);
    numf_clear(target, 2);
    numf_clear(point, 2);
    return status;
}

static void *inverse_workspace(void *context)
{
    const inverse_request_t *request = context;
    for (size_t extra = inverse_guard_bits; extra <= 32768;) {
        if (!request->work_precision && request->precision > 65500 - extra)
            break;
        numf_t *rounded[2] = {0};
        size_t suggested = 0;
        int status = inverse_at_budget(request, request->work_precision ? request->work_precision :
                                                           request->precision + extra, rounded, &suggested);
        numc_t *answer = status > 0 ? numc_capture_floats(rounded[0], rounded[1]) : NULL;
        numf_clear(rounded, 2);
        if (status)
            return answer;
        if (request->work_precision)
            break;
        extra = suggested > request->precision + extra ? suggested - request->precision : extra * 2;
    }
    errno = ERANGE;
    return NULL;
}

/* Capture one independent pair only after both coordinate enclosures settle. */
static numc_t *central_entry(const numr_t *real, const numr_t *imaginary, bool complement,
                               size_t precision, size_t working, __int128 *error)
{
    __int128 proposed = 0;
    inverse_request_t request = {.source = {real, imaginary}, .precision = precision, .complement = complement,
                                  .work_precision = working, .work_error = &proposed};
    request.axis[0] = complement ? exact_unit(request.source[0]) : numr_is_zero(request.source[0]);
    request.axis[1] = numr_is_zero(request.source[1]);
    numc_t *answer = numf_workspace_run(inverse_workspace, &request);
    if (answer && error)
        *error = proposed;
    return answer;
}

typedef struct {
    const numr_t *source[2];
    size_t precision;
    bool complement;
    size_t work_precision;
    __int128 *work_error;
} general_request_t;

/* Form the distance to the nearer real unit endpoint before any cancellation-prone capture. */
static numr_t source_complement(const numr_t *real, bool complement, bool negative, size_t working)
{
    if (complement && !negative)
        return numr_clone(real);
    numr_t bound = numr_from_exact(complement ? NUM_TWO : NUM_ONE);
    numr_t result = numr_kind(&bound) ? numr_binary(&bound, real, !complement && negative ?
                                                    NUMR_ADD : NUMR_SUBTRACT, working) : (numr_t){0};
    numr_destroy(&bound);
    return result;
}

/* Preserve small complements in their original exact/dyadic representation before any coercion. */
static int general_at_budget(const general_request_t *request, size_t working, numf_t **rounded,
                               size_t *suggested)
{
    numr_t one = numr_from_exact(NUM_ONE);
    numr_t canonical = {0}, folded[2] = {0}, q = {0}, imaginary = {0};
    numf_t *owned = NULL, *threshold = NULL;
    int status = -1;
    bool negative[2] = {0};
    if (!numr_kind(&one))
        goto finish;
    canonical = request->complement ? numr_binary(&one, request->source[0], NUMR_SUBTRACT, working) :
                                       numr_clone(request->source[0]);
    if (!numr_kind(&canonical))
        goto finish;
    negative[0] = numr_signbit(&canonical);
    negative[1] = numr_signbit(request->source[1]) != request->complement;
    folded[0] = negative[0] ? numr_neg(&canonical) : numr_clone(&canonical);
    folded[1] = numr_signbit(request->source[1]) ? numr_neg(request->source[1]) :
                                                                 numr_clone(request->source[1]);
    if (!numr_kind(folded) || !numr_kind(folded + 1))
        goto finish;
    q = source_complement(request->source[0], request->complement, negative[0], working);
    if (!numr_kind(&q))
        goto finish;
    if (numr_is_zero(&q) && numr_is_zero(folded + 1)) {
        errno = ERANGE;
        goto finish;
    }
    const numf_t *real = numr_float_operand(folded, working, &owned);
    threshold = real ? numf_small(3, working) : NULL;
    if (!threshold || !numf_replace(&threshold, numf_scaled(threshold, -2, false, working)))
        goto finish;
    bool complement = numf_order(real, threshold) > 0;
    imaginary = complement ? numr_neg(folded + 1) : numr_clone(folded + 1);
    if (!numr_kind(&imaginary))
        goto finish;
    inverse_request_t inverse = {.source = {complement ? &q : folded, &imaginary},
                                  .precision = request->precision, .complement = complement,
                                  .axis = {numr_is_zero(folded), numr_is_zero(folded + 1) && numr_sign(&q) > 0},
                                  .work_precision = request->work_precision, .work_error = request->work_error,
                                  .general = true};
    status = inverse_at_budget(&inverse, working, rounded, suggested);
    for (unsigned c = 0; status > 0 && c < 2; ++c) {
        if (!numf_replace(rounded + c, numf_scaled(rounded[c], 0, negative[c],
                                                     request->work_precision ? working : request->precision)))
            status = -1;
    }
finish:
    numr_destroy(&one);
    numr_destroy(&canonical);
    numr_destroy(folded);
    numr_destroy(folded + 1);
    numr_destroy(&q);
    numr_destroy(&imaginary);
    numf_free(owned);
    numf_free(threshold);
    return status;
}

static void *general_workspace(void *context)
{
    const general_request_t *request = context;
    for (size_t extra = inverse_guard_bits; extra <= 32768;) {
        if (!request->work_precision && request->precision > 65500 - extra)
            break;
        numf_t *rounded[2] = {0};
        size_t suggested = 0;
        int status = general_at_budget(request, request->work_precision ? request->work_precision :
                                                     request->precision + extra, rounded, &suggested);
        numc_t *result = status > 0 ? numc_capture_floats(rounded[0], rounded[1]) : NULL;
        numf_clear(rounded, 2);
        if (status)
            return result;
        if (request->work_precision)
            break;
        extra = suggested > request->precision + extra ? suggested - request->precision : extra * 2;
    }
    errno = ERANGE;
    return NULL;
}

static numc_t *general_entry(const numr_t *real, const numr_t *imaginary, bool complement,
                               size_t precision, size_t working, __int128 *error)
{
    __int128 proposed = 0;
    general_request_t request = {.source = {real, imaginary}, .precision = precision, .complement = complement,
                                  .work_precision = working, .work_error = &proposed};
    numc_t *result = numf_workspace_run(general_workspace, &request);
    if (result && error)
        *error = proposed;
    return result;
}

typedef struct {
    const numr_t *real;
    const numr_t *imaginary;
    size_t precision;
    bool complement;
    bool imaginary_axis;
    int status;
} axis_request_t;

/* H'=A, H''/2=c*A^2 and H'''/6=(1+4*c*c)*A^3/3 for H=inverse erf.
 * An imaginary displacement reverses the even correction and the cubic imaginary term.
 * If R=2^(-8-max(0,top(c))), variation of erf' on the root disc is below1/4.
 * With A<2^(top(A)+1), Rouche supplies an inverse source disc rho=R/(8*2^top(A)).
 * Cauchy's coefficient bound gives remainder <=2*R*(abs(delta)/rho)^4 after degree three.
 * Base-root uncertainty belongs to its own component; derivative and product uncertainty
 * scale with the tiny displacement. A common absolute radius would erase that distinction.
 */
static int axis_at_budget(const axis_request_t *request, size_t bits, numf_t **rounded)
{
    numf_t *centre = NULL, *owned = NULL, *delta_owned = NULL, *values[9] = {0}, *proposal[2] = {0};
    numr_t one = {0}, canonical = {0};
    int status = -1;
    if (request->imaginary_axis) {
        numr_t real = numr_from_exact(request->complement ? NUM_ONE : NUM_ZERO);
        numc_t *base = numr_kind(&real) ? central_entry(&real, request->imaginary, request->complement,
                                                        bits, 0, NULL) : NULL;
        if (!base && errno == ENOTSUP)
            base = general_entry(&real, request->imaginary, request->complement, bits, 0, NULL);
        centre = base ? numr_float_copy(numc_component(base, NUMC_IMAGINARY), bits) : NULL;
        numc_free(base);
        numr_destroy(&real);
        if (!centre)
            goto finish;
    } else {
        const numf_t *target = numr_float_operand(request->real, bits + 80, &owned);
        bool exact = numr_kind(request->real) == NUMR_FLOAT && !numr_is_named(request->real);
        status = target ? numf_error_inverse_work(target, request->complement, exact, bits + 80, bits, &centre) : -1;
        if (status <= 0) {
            if (status < 0 && (errno == EDOM || errno == ERANGE))
                status = 0;
            goto finish;
        }
    }
    status = -1;
    const numr_t *displacement = request->imaginary_axis ? request->real : request->imaginary;
    if (request->imaginary_axis && request->complement) {
        one = numr_from_exact(NUM_ONE);
        canonical = numr_kind(&one) ? numr_binary(&one, request->real, NUMR_SUBTRACT, bits + 80) : (numr_t){0};
        if (!numr_kind(&canonical))
            goto finish;
        displacement = &canonical;
    }
    const numf_t *delta = numr_float_operand(displacement, bits + 80, &delta_owned);
    if (!delta)
        goto finish;
    __int128 centre_top = numf_top(centre), delta_top = numf_top(delta);
    __int128 magnitude = maximum(0, centre_top);
    if (magnitude > 8 || delta_top == INT64_MIN) {
        status = 0;
        goto finish;
    }
    values[0] = numf_binary(centre, centre, NUMF_MULTIPLY, bits);
    values[1] = values[0] ? numf_scaled(values[0], 0, request->imaginary_axis, bits) : NULL;
    values[2] = values[1] ? numf_elementary(NUMF_EXP, values[1], bits) : NULL;
    const numf_t *root_pi = values[2] ? numf_constant_borrow(NUMF_CONST_SQRT_PI, bits) : NULL;
    if (!root_pi || !numf_replace(values + 2, numf_binary(values[2], root_pi, NUMF_MULTIPLY, bits)) ||
        !numf_replace(values + 2, numf_scaled(values[2], -1, false, bits)))
        goto finish;
    __int128 root_disc = -8 - magnitude, source_disc = root_disc - numf_top(values[2]) - 3;
    __int128 relative_displacement = delta_top + 1 - source_disc;
    if (relative_displacement >= -2) {
        status = 0;
        goto finish;
    }
    values[3] = numf_binary(values[2], delta, NUMF_MULTIPLY, bits);
    if (!values[3] || (!request->imaginary_axis && request->complement &&
                       !numf_replace(values + 3, numf_scaled(values[3], 0, true, bits))))
        goto finish;
    values[4] = numf_binary(values[3], values[3], NUMF_MULTIPLY, bits);
    values[5] = values[4] ? numf_binary(centre, values[4], NUMF_MULTIPLY, bits) : NULL;
    values[6] = numf_scaled(values[0], 2, request->imaginary_axis, bits);
    if (!values[5] || !values[6] || !numf_replace(values + 6, numf_with_long(values[6], 1, NUMF_ADD, bits)) ||
        !numf_replace(values + 6, numf_with_long(values[6], 3, NUMF_DIVIDE, bits)))
        goto finish;
    values[7] = numf_binary(values[4], values[3], NUMF_MULTIPLY, bits);
    values[8] = values[7] ? numf_binary(values[6], values[7], NUMF_MULTIPLY, bits) : NULL;
    unsigned major = request->imaginary_axis ? 1 : 0, minor = 1 - major;
    proposal[major] = numf_binary(centre, values[5], request->imaginary_axis ? NUMF_ADD : NUMF_SUBTRACT, bits);
    proposal[minor] = values[8] ? numf_binary(values[3], values[8], request->imaginary_axis ?
                                            NUMF_ADD : NUMF_SUBTRACT, bits) : NULL;
    if (!proposal[0] || !proposal[1])
        goto finish;
    __int128 tail = root_disc + 4 * relative_displacement + 1;
    __int128 displacement_top = numf_top(values[3]), arithmetic = 4 * magnitude + 32 - bits;
    __int128 radius[2];
    radius[major] = maximum(tail, maximum(centre_top, centre_top + 2 * displacement_top + 4) + arithmetic + 4);
    radius[minor] = maximum(tail, maximum(displacement_top, 3 * displacement_top + 2 * magnitude + 4) +
                                    arithmetic + 4);
    status = 1;
    for (unsigned c = 0; status > 0 && c < 2; ++c) {
        __int128 allowance = radius[c] - numf_top(proposal[c]) + bits;
        status = allowance > UINT_MAX ? 0 : numf_round_relative(proposal[c], allowance < 0 ? 0 :
                                                                (unsigned)allowance, request->precision, rounded + c);
    }
finish:
    if (status <= 0)
        numf_clear(rounded, 2);
    numf_free(centre);
    numf_free(owned);
    numf_free(delta_owned);
    numf_clear(values, 9);
    numf_clear(proposal, 2);
    numr_destroy(&one);
    numr_destroy(&canonical);
    return status;
}

static void *axis_workspace(void *context)
{
    axis_request_t *request = context;
    numf_t *rounded[2] = {0};
    request->status = axis_at_budget(request, request->precision + 128, rounded);
    numc_t *result = request->status > 0 ? numc_capture_floats(rounded[0], rounded[1]) : NULL;
    if (request->status > 0 && !result)
        request->status = -1;
    numf_clear(rounded, 2);
    return result;
}

/* Plan from original component magnitudes only; accepted digits come from separate endpoint bounds. */
static int axis_inverse(const numr_t *real, const numr_t *imaginary, bool complement,
                           size_t precision, numc_t **result)
{
    if (precision > 65000)
        return 0;
    int saved = errno, status = -1;
    size_t separation = (precision + 96) / 3 + 16;
    numr_t one = {0}, canonical = {0};
    const numr_t *r = real;
    if (complement) {
        one = numr_from_exact(NUM_ONE);
        canonical = numr_kind(&one) ? numr_binary(&one, real, NUMR_SUBTRACT, 64) : (numr_t){0};
        if (!numr_kind(&canonical))
            goto finish;
        r = &canonical;
    }
    numf_t *owned[2] = {0};
    const numf_t *parts[2] = {numr_float_operand(r, 64, owned), numr_float_operand(imaginary, 64, owned + 1)};
    if (parts[0] && parts[1]) {
        __int128 a = numf_top(parts[0]), b = numf_top(parts[1]);
        status = 0;
        if (a != INT64_MIN && b != INT64_MIN &&
            (a < b ? a - b : b - a) < -(__int128)separation) {
            bool eligible = true;
            if (a >= b && a >= 0) {
                numf_view_t sign;
                numr_t distance = numf_borrow(parts[0], &sign) ?
                    source_complement(real, complement, sign.negative, 64) : (numr_t){0};
                numf_t *distance_owned = NULL;
                const numf_t *clearance = numr_kind(&distance) ?
                    numr_float_operand(&distance, 64, &distance_owned) : NULL;
                numf_view_t boundary;
                if (!clearance || !numf_borrow(clearance, &boundary))
                    status = -1;
                eligible = status >= 0 && boundary.count && !boundary.negative &&
                    b - numf_top(clearance) < -(__int128)separation;
                numf_free(distance_owned);
                numr_destroy(&distance);
            }
            if (eligible) {
                axis_request_t request = {real, imaginary, precision, complement, a < b, 0};
                *result = numf_workspace_run(axis_workspace, &request);
                status = request.status;
            }
        }
    }
    numf_clear(owned, 2);
finish:
    numr_destroy(&one);
    numr_destroy(&canonical);
    if (!status)
        errno = saved;
    return status;
}

/* Retain the proven central fast path and extend only its explicitly unsupported finite domain. */
numc_t *numc_error_inverse(const numr_t *real, const numr_t *imaginary, bool complement, size_t precision)
{
    if (!numr_kind(real) || !numr_kind(imaginary) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    numc_t *near_axis = NULL;
    int axis_status = axis_inverse(real, imaginary, complement, precision, &near_axis);
    if (axis_status)
        return near_axis;
    numc_t *result = central_entry(real, imaginary, complement, precision, 0, NULL);
    if (result || errno != ENOTSUP)
        return result;
    return general_entry(real, imaginary, complement, precision, 0, NULL);
}

/* The general raw entry exposes the same independent residual enclosure for developer probes. */
numc_t *numc_error_inverse_work(const numr_t *real, const numr_t *imaginary, bool complement,
                                 size_t precision, size_t working, __int128 *error)
{
    if (!numr_kind(real) || !numr_kind(imaginary) || !num_precision_valid(precision) ||
        !error || working < 96 || working > 65500) {
        errno = EINVAL;
        return NULL;
    }
    numc_t *result = central_entry(real, imaginary, complement, precision, working, error);
    if (result || errno != ENOTSUP)
        return result;
    return general_entry(real, imaginary, complement, precision, working, error);
}
