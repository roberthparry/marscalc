/**
 * @file number_maths.c
 * @brief Public elementary functions and real-to-complex branch dispatch.
 *
 * Family identities select native finite kernels and their principal complex continuations. Exact square
 * roots retain integer/rational storage. Domain promotion never conceals allocation or exponent failure.
 * The public value layer keeps mathematical names together rather than hiding inverses in an add-on.
 */
#include <complex.h>
#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"
#define MARS_NUMBER_CONSTANTS_INTERNAL_ACCESS
#include "number_constants.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

/* Both ordinary domain promotion and the direct root row share one complex ownership path. */
static number_t principal_complex(number_t value, numf_math_t operation, size_t precision)
{
    numr_t real = num_real_borrow(value);
    return num_complex_publish(numc_elementary_real(&real, operation, precision));
}

static number_t floating_copy(number_t value, size_t precision)
{
    if (num_backend_of(&value)->kind == NUMBER_COMPLEX)
        return num_complex_publish(numc_with_precision(num_payload(&value), precision));
    numr_t source = num_real_borrow(value);
    return num_float_publish(numr_float_copy(&source, precision));
}

/* A mixed exact/dyadic Cartesian source is rational in both coordinates. Keep that captured argument
 * exact throughout the polynomial, then round components once; intermediate floating products can
 * otherwise erase an arbitrarily small exact distance from a component's zero curve. */
number_t num_exact_mixed_polynomial(number_t source_value, unsigned long degree,
                                      number_t (*evaluate)(unsigned long, number_t),
                                      size_t precision, bool *handled)
{
    *handled = false;
    if (num_backend_of(&source_value)->kind != NUMBER_COMPLEX)
        return (number_t){0};
    const numc_t *source = num_payload(&source_value);
    const numr_t *parts[2] = {numc_component(source, NUMC_REAL), numc_component(source, NUMC_IMAGINARY)};
    bool real_float = numr_kind(parts[0]) == NUMR_FLOAT, imaginary_float = numr_kind(parts[1]) == NUMR_FLOAT;
    unsigned floating = real_float ? 0 : 1;
    if (real_float == imaginary_float || numr_is_named(parts[floating]))
        return (number_t){0};
    *handled = true;
    numr_t zero = num_real_borrow(NUM_ZERO);
    number_t component = floating ? num_imag_part(source_value) : num_real_part(source_value);
    number_t numerator = {0}, denominator = {0}, rational = {0};
    if (num_is_valid(component) && number_real_fraction_parts(component, &numerator, &denominator))
        rational = num_div(numerator, denominator);
    numr_t captured = num_is_valid(rational) ? num_real_borrow(rational) : (numr_t){0};
    parts[floating] = &captured;
    number_t input = numr_kind(&captured) ? num_complex_publish(numc_create(parts[0], parts[1])) :
                                           (number_t){0};
    number_t exact = num_is_valid(input) ? evaluate(degree, input) : (number_t){0};
    number_t result = {0};
    numr_t rounded[2] = {0};
    if (num_is_valid(exact)) {
        bool cartesian = num_backend_of(&exact)->kind == NUMBER_COMPLEX;
        numr_t real_value = cartesian ? (numr_t){0} : num_real_borrow(exact);
        const numr_t *r = cartesian ? numc_component(num_payload(&exact), NUMC_REAL) : &real_value;
        const numr_t *i = cartesian ? numc_component(num_payload(&exact), NUMC_IMAGINARY) : &zero;
        numf_t *real = numr_float_copy(r, precision);
        numf_t *imaginary = real ? numr_float_copy(i, precision) : NULL;
        if (real && imaginary) {
            rounded[0] = numr_take_float(&real);
            if (numr_kind(rounded))
                rounded[1] = numr_take_float(&imaginary);
            if (numr_kind(rounded + 1))
                result = num_complex_publish(numc_take(rounded, rounded + 1));
        }
        numf_free(real);
        numf_free(imaginary);
    }
    numr_destroy(rounded);
    numr_destroy(rounded + 1);
    num_destroy(&exact);
    num_destroy(&input);
    num_destroy(&component);
    num_destroy(&numerator);
    num_destroy(&denominator);
    num_destroy(&rational);
    return result;
}

/* Mathematical families retain their original inputs for every guarded evaluation. */
number_t num_refine_math(const void *context, size_t precision, num_math_work_t evaluate)
{
    return num_refine_math_guarded(context, precision, 64, evaluate);
}

/* NaNs compare unordered publicly. Only refinement may recognise two NaN coordinates as stable;
 * every remaining finite coordinate must still agree after the requested rounding. */
static bool refinement_same(number_t previous, number_t result)
{
    if (num_eq(previous, result))
        return true;
    if ((errno && errno != EDOM) || !num_is_nan(previous) || !num_is_nan(result))
        return false;
    errno = 0;
    number_t left[2] = {num_real_part(previous), num_imag_part(previous)};
    number_t right[2] = {num_real_part(result), num_imag_part(result)};
    bool same = true;
    for (unsigned part = 0; part < 2; ++part) {
        if (!num_is_valid(left[part]) || !num_is_valid(right[part])) {
            same = false;
            break;
        }
        bool nan_left = num_is_nan(left[part]), nan_right = num_is_nan(right[part]);
        if (nan_left || nan_right) {
            if (nan_left != nan_right)
                same = false;
        } else if (!num_eq(left[part], right[part]))
            same = false;
    }
    int error = errno;
    for (unsigned part = 0; part < 2; ++part) {
        num_destroy(left + part);
        num_destroy(right + part);
    }
    errno = error;
    return same;
}

/* Select an initial work budget while preserving the shared widened-agreement acceptance policy. */
number_t num_refine_math_guarded(const void *context, size_t precision, size_t extra, num_math_work_t evaluate)
{
    if (!evaluate || !extra || !num_precision_valid(precision)) {
        errno = EINVAL;
        return (number_t){0};
    }
    number_t previous = {0};
    for (;;) {
        if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
            errno = EOVERFLOW;
            break;
        }
        number_t result = evaluate(context, precision + extra);
        if (!num_is_valid(result))
            break;
        if (num_is_immortal(result)) {
            number_t snapshot = num_const_prec(result, precision);
            num_destroy(&result);
            result = snapshot;
        } else if (num_set_prec_bits(&result, precision)) {
            num_destroy(&result);
            break;
        }
        if (!num_is_valid(result))
            break;
        if (num_is_valid(previous)) {
            int saved = errno;
            errno = 0;
            bool same = refinement_same(previous, result);
            int comparison_error = errno;
            if (comparison_error) {
                num_destroy(&result);
                errno = comparison_error;
                break;
            }
            errno = saved;
            if (same) {
                num_destroy(&previous);
                return result;
            }
        }
        num_destroy(&previous);
        previous = result;
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            break;
        }
        extra *= 2;
    }
    num_destroy(&previous);
    return (number_t){0};
}

typedef struct {
    number_t left, right;
    number_t (*evaluate)(number_t, number_t, size_t);
} binary_refinement_t;

static number_t binary_refinement_work(const void *context, size_t precision)
{
    const binary_refinement_t *request = context;
    return request->evaluate(request->left, request->right, precision);
}

/* Binary powers and Cartesian arguments use the same owning refinement as other mathematical families. */
static number_t refine_binary_result(number_t left, number_t right, size_t precision,
                                       number_t (*evaluate)(number_t, number_t, size_t))
{
    binary_refinement_t request = {left, right, evaluate};
    return num_refine_math(&request, precision, binary_refinement_work);
}

/* Exact complex components carry no finite budget; guarded compositions supply their working budget explicitly. */
static number_t unary_work(number_t value, numf_math_t operation, size_t precision)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend || !num_precision_valid(precision) || (unsigned)operation >= NUMF_MATH_COUNT) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (backend->kind == NUMBER_COMPLEX)
        return num_complex_publish(numc_elementary(num_payload(&value), operation, precision));
    if (backend->kind == NUMBER_FLOAT && numf_precision(num_payload(&value)) == precision)
        return num_numeric_unary(value, operation);
    numr_t source = num_real_borrow(value);
    numf_t *owned = NULL;
    const numf_t *input = num_math_operand(&source, operation, false, precision, &owned);
    errno = input ? 0 : errno;
    numf_t *result = input ? numf_elementary(operation, input, precision) : NULL;
    numf_free(owned);
    return !result && errno == EDOM ? principal_complex(value, operation, precision) : num_float_publish(result);
}

/* Guarded compositions retain their requested budget even when an intermediate remains exact. */
number_t num_unary_math_work(number_t value, numf_math_t operation, size_t precision)
{
    return unary_work(value, operation, precision);
}

static number_t complex_argument_work(number_t ordinate, number_t abscissa, size_t precision)
{
    number_t y = floating_copy(ordinate, precision), x = floating_copy(abscissa, precision);
    number_t ratio = num_is_valid(y) && num_is_valid(x) ? num_div(y, x) : (number_t){0};
    number_t result = num_is_valid(ratio) ? unary_work(ratio, NUMF_ATAN, precision) : (number_t){0};
    num_destroy(&y);
    num_destroy(&x);
    num_destroy(&ratio);
    return result;
}

typedef struct {
    numr_t ordinate;
    numr_t abscissa;
    size_t precision;
    number_t result;
} argument_request_t;

static void *argument_workspace(void *context)
{
    argument_request_t *request = context;
    size_t extra = 32 + 64u - (unsigned)__builtin_clzll(request->precision);
    for (;;) {
        if (extra > SIZE_MAX - request->precision || !num_precision_valid(request->precision + extra)) {
            errno = EOVERFLOW;
            return NULL;
        }
        size_t working = request->precision + extra;
        numf_t *owned_y = NULL, *owned_x = NULL, *result = NULL;
        const numf_t *y = numr_float_operand(&request->ordinate, working, &owned_y);
        const numf_t *x = y ? numr_float_operand(&request->abscissa, working, &owned_x) : NULL;
        int status = x ? numf_atan2_enclosed(y, x, working, request->precision, &result) : -1;
        numf_free(owned_y);
        numf_free(owned_x);
        if (status < 0)
            return NULL;
        if (status) {
            request->result = num_float_publish(result);
            return num_is_valid(request->result) ? request : NULL;
        }
        if (extra > SIZE_MAX - 32) {
            errno = EOVERFLOW;
            return NULL;
        }
        extra += 32;
    }
}

static number_t argument_of_components(numr_t y, numr_t x, size_t precision)
{
    numf_view_t ordinate, abscissa;
    if (numr_borrow_ordinary_view(&y, &ordinate) && numr_borrow_ordinary_view(&x, &abscissa) &&
        ordinate.count && ordinate.count == abscissa.count && ordinate.scale == abscissa.scale &&
        (ordinate.words == abscissa.words || !memcmp(ordinate.words, abscissa.words,
                                                    ordinate.count * sizeof(*ordinate.words)))) {
        number_t angle = num_const_prec(abscissa.negative ? NUM_3PI_4 : NUM_PI_4, precision);
        if (ordinate.negative) {
            number_t negative = num_neg(angle);
            num_destroy(&angle);
            angle = negative;
        }
        return angle;
    }
    argument_request_t request = {.ordinate = y, .abscissa = x, .precision = precision};
    numf_workspace_run(argument_workspace, &request);
    return request.result;
}

static numr_t real_coordinate(number_t value)
{
    if (num_backend_of(&value)->kind == NUMBER_COMPLEX)
        return *numc_component(num_payload(&value), NUMC_REAL);
    return num_real_borrow(value);
}

typedef struct {
    numr_t source;
    size_t precision;
    bool hyperbolic;
    numf_t *results[2];
} real_pair_request_t;

/* Each retry recaptures the original exact source; neither answer can escape on its own. */
static void *real_pair_workspace(void *context)
{
    static bool (*const evaluate[])(const numf_t *, size_t, numf_t **, numf_t **) = {
        numf_sincos_work, numf_sinhcosh_work
    };
    real_pair_request_t *request = context;
    size_t precision = request->precision;
    size_t extra = 32 + 64u - (unsigned)__builtin_clzll(precision);
    numf_t *previous[2] = {0}, *rounded[2] = {0};
    for (;;) {
        if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
            errno = EOVERFLOW;
            break;
        }
        size_t working = precision + extra;
        numf_t *owned = NULL, *values[2] = {0};
        const numf_t *input = numr_float_operand(&request->source, working, &owned);
        if (!input)
            break;
        int direct = numf_reduced_pair(input, request->hyperbolic, precision, rounded, rounded + 1);
        if (direct) {
            numf_free(owned);
            if (direct < 0 || !numf_escape(rounded) || !numf_escape(rounded + 1))
                break;
            numf_clear(previous, 2);
            request->results[0] = rounded[0];
            request->results[1] = rounded[1];
            return request;
        }
        __int128 top = numf_top(input);
        bool binary_reduction = working >= 64 && top > 0 && top <= 8;
        bool moderate = (working >= 512 && top > 0 && top <= 8) ||
                        (precision >= 32 && top > 0 && top <= 3);
        /* Moderate paired kernels scale by an exact power of two. Only the pi-reduced route
         * needs the separate range-reduction guards; its final enclosure remains unchanged. */
        if (!request->hyperbolic && top > 0 && !binary_reduction && (__int128)extra < top + 64) {
            numf_free(owned);
            if (top > SIZE_MAX - 64) {
                errno = EOVERFLOW;
                break;
            }
            extra = (size_t)top + 64;
            continue;
        }
        bool evaluated = evaluate[request->hyperbolic](input, working, values, values + 1);
        numf_free(owned);
        if (!evaluated)
            break;
        bool accepted = top == INT64_MIN || (top >= -16 && top <= 0) || moderate;
        int status = 1;
        for (unsigned i = 0; i < 2 && accepted; ++i) {
            __int128 output_top = numf_top(values[i]);
            unsigned allowance = numf_pair_error_bits(top, output_top, request->hyperbolic, working);
            if (top == INT64_MIN && output_top == INT64_MIN) {
                rounded[i] = numf_with_precision(values[i], precision);
                status = rounded[i] ? 1 : -1;
            } else if (allowance)
                status = numf_round_relative(values[i], allowance, precision, rounded + i);
            else
                status = 0;
            accepted = status > 0;
        }
        if (status < 0) {
            numf_clear(values, 2);
            break;
        }
        if (!accepted) {
            numf_clear(rounded, 2);
            for (unsigned i = 0; i < 2; ++i)
                rounded[i] = numf_with_precision(values[i], precision);
            accepted = rounded[0] && rounded[1] && numf_same_rounding(previous[0], rounded[0]) &&
                       numf_same_rounding(previous[1], rounded[1]);
        }
        numf_clear(values, 2);
        if (!rounded[0] || !rounded[1])
            break;
        if (accepted) {
            if (!numf_escape(rounded) || !numf_escape(rounded + 1))
                break;
            numf_clear(previous, 2);
            request->results[0] = rounded[0];
            request->results[1] = rounded[1];
            return request;
        }
        numf_clear(previous, 2);
        previous[0] = rounded[0];
        previous[1] = rounded[1];
        rounded[0] = rounded[1] = NULL;
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            break;
        }
        extra *= 2;
    }
    numf_clear(previous, 2);
    numf_clear(rounded, 2);
    return NULL;
}

/* Named results publish together; a failed second owner cannot leave half a pair behind. */
static int named_circular_pair(number_t number, size_t precision, number_t *sine, number_t *cosine)
{
    bool handled = false;
    number_t first = numf_named_circular(num_payload(&number), NUMF_SIN, precision, &handled);
    if (!handled)
        return 0;
    if (!num_is_valid(first))
        return -1;
    number_t second = numf_named_circular(num_payload(&number), NUMF_COS, precision, &handled);
    if (!num_is_valid(second)) {
        num_destroy(&first);
        return -1;
    }
    *sine = first;
    *cosine = second;
    return 1;
}

/* Share structural special-angle recognition with symbolic consumers, without guessing numerical identities. */
bool number_sincos_identity(number_t angle, number_t *sine, number_t *cosine)
{
    const number_backend_t *backend = num_backend_of(&angle);
    if (!backend || !num_is_real(angle) || (sine && sine == cosine))
        return false;
    number_t s = {0}, c = {0};
    if (num_is_zero(angle)) {
        s = num_clone(NUM_ZERO);
        c = num_clone(NUM_ONE);
    } else if (backend->kind != NUMBER_FLOAT || !numf_is_named(num_payload(&angle)) ||
               named_circular_pair(angle, num_get_effective_prec_bits(angle), &s, &c) <= 0) {
        return false;
    }
    if (sine) *sine = s; else num_destroy(&s);
    if (cosine) *cosine = c; else num_destroy(&c);
    return true;
}

static int elementary_pair(number_t number, bool hyperbolic, number_t *sine, number_t *cosine)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend || !sine || !cosine || sine == cosine) {
        errno = EINVAL;
        return -1;
    }
    size_t precision = num_get_effective_prec_bits(number);
    if (!hyperbolic && backend->kind == NUMBER_FLOAT && numf_is_named(num_payload(&number))) {
        int named = named_circular_pair(number, precision, sine, cosine);
        if (named)
            return named > 0 ? 0 : -1;
    }
    number_t results[2] = {0};
    if (backend->kind == NUMBER_COMPLEX) {
        numc_t *s = NULL, *c = NULL;
        if (!numc_elementary_pair(num_payload(&number), hyperbolic, precision, &s, &c))
            return -1;
        results[0] = num_complex_publish(s);
        results[1] = num_complex_publish(c);
    } else {
        real_pair_request_t request = {.source = num_real_borrow(number), .precision = precision,
                                         .hyperbolic = hyperbolic};
        size_t capacity = precision < 512 * 1024 / 8 ? precision * 8 : 512 * 1024;
        if (capacity < 16 * 1024) capacity = 16 * 1024;
        if (!numf_workspace_run_sized(real_pair_workspace, &request, capacity))
            return -1;
        results[0] = num_float_publish(request.results[0]);
        results[1] = num_float_publish(request.results[1]);
    }
    if (!num_is_valid(results[0]) || !num_is_valid(results[1])) {
        num_destroy(results);
        num_destroy(results + 1);
        return -1;
    }
    *sine = results[0];
    *cosine = results[1];
    return 0;
}

/* Publish two independently owned circular answers only after the complete pair succeeds. */
int num_sincos(const number_t number, number_t *sin_out, number_t *cos_out)
{
    return elementary_pair(number, false, sin_out, cos_out);
}

/* The hyperbolic pair uses the same ownership, precision and failure boundary. */
int num_sinhcosh(const number_t number, number_t *sinh_out, number_t *cosh_out)
{
    return elementary_pair(number, true, sinh_out, cosh_out);
}

static bool has_unit_endpoints(numf_math_t operation, bool imaginary)
{
    static const unsigned char endpoints[NUMF_MATH_COUNT] = {
        [NUMF_LOG]     = 1,
        [NUMF_LOG1P]   = 1,
        [NUMF_LOG2]    = 1,
        [NUMF_LOG10]   = 1,
        [NUMF_ASIN]    = 1,
        [NUMF_ACOS]    = 1,
        [NUMF_ATAN]    = 2,
        [NUMF_ASINH]   = 2,
        [NUMF_ACOSH]   = 1,
        [NUMF_ATANH]   = 1,
        [NUMF_ASEC]    = 1,
        [NUMF_ACOSEC]  = 1,
        [NUMF_ACOT]    = 2,
        [NUMF_ASECH]   = 1,
        [NUMF_ACOSECH] = 2,
        [NUMF_ACOTH]   = 1,
    };
    return (endpoints[operation] & (imaginary ? 2 : 1)) != 0;
}

/* A rational endpoint offset is (|numerator|-denominator)/denominator. Count its exact cancellation
 * without allocating a difference, so conversion retains the offset's relative working precision. */
static size_t endpoint_capture_precision(number_t value, number_kind_t kind,
                                         numf_math_t operation, bool imaginary, size_t working)
{
    if (kind != NUMBER_RATIONAL || !has_unit_endpoints(operation, imaginary))
        return working;
    numq_view_t fraction;
    if (!numq_borrow(num_payload(&value), &fraction)) {
        errno = EINVAL;
        return 0;
    }
    if (!fraction.numerator_count || (operation == NUMF_LOG1P && !fraction.negative))
        return working;
    size_t n = fraction.numerator_count, d = fraction.denominator_count;
    __int128 numerator_bits = (__int128)n * 64 - __builtin_clzll(fraction.numerator[n - 1]);
    __int128 denominator_bits = (__int128)d * 64 - __builtin_clzll(fraction.denominator[d - 1]);
    if (numerator_bits > denominator_bits + 1 || denominator_bits > numerator_bits + 1)
        return working;
    int order = (n > d) - (n < d);
    if (!order) {
        for (size_t i = n; i--;) {
            if (fraction.numerator[i] != fraction.denominator[i]) {
                order = fraction.numerator[i] > fraction.denominator[i] ? 1 : -1;
                break;
            }
        }
    }
    if (!order)
        return working;
    const uint64_t *large = order > 0 ? fraction.numerator : fraction.denominator;
    const uint64_t *small = order > 0 ? fraction.denominator : fraction.numerator;
    size_t count = order > 0 ? n : d, smaller = order > 0 ? d : n;
    uint64_t borrow = 0;
    uint64_t denominator_low = 0;
    __int128 difference_bits = 0;
    for (size_t i = 0; i < count; ++i) {
        if (i + 1 < d)
            denominator_low |= fraction.denominator[i];
        uint64_t a = large[i], b = i < smaller ? small[i] : 0;
        uint64_t difference = a - b, word = difference - borrow;
        borrow = (a < b) | (difference < borrow);
        if (word)
            difference_bits = (__int128)i * 64 + 64 - __builtin_clzll(word);
    }
    __int128 loss = numerator_bits > difference_bits ? numerator_bits - difference_bits : 0;
    __int128 required = (__int128)working + loss + 2;
    uint64_t denominator_top = fraction.denominator[d - 1];
    if (!denominator_low && !(denominator_top & (denominator_top - 1)))
        required = numerator_bits > working ? numerator_bits : working;
    if (required > SIZE_MAX || !num_precision_valid((size_t)required)) {
        errno = EOVERFLOW;
        return 0;
    }
    return (size_t)required;
}

/* Share periodic coordinate selection between original-source capture and Cartesian range guards. */
unsigned num_math_phase_coordinates(numf_math_t operation)
{
    static const unsigned char coordinates[NUMF_MATH_COUNT] = {
        [NUMF_EXP]    = 2,
        [NUMF_EXPM1]  = 2,
        [NUMF_EXP2]   = 2,
        [NUMF_EXP10]  = 2,
        [NUMF_SIN]    = 1,
        [NUMF_COS]    = 1,
        [NUMF_TAN]    = 1,
        [NUMF_SEC]    = 1,
        [NUMF_COSEC]  = 1,
        [NUMF_COT]    = 1,
        [NUMF_SINH]   = 2,
        [NUMF_COSH]   = 2,
        [NUMF_TANH]   = 2,
        [NUMF_SECH]   = 2,
        [NUMF_COSECH] = 2,
        [NUMF_COTH]   = 2,
    };
    return coordinates[operation];
}

/* Periodic coordinates need absolute phase digits, independently of their large integer part.
 * Exact dyadics retain their complete odd significand; other fractions compensate for their
 * positive binary exponent before capture. Ordinary floating sources already have fixed digits. */
static size_t phase_capture_precision(const numr_t *source, numf_math_t operation, bool imaginary, size_t working)
{
    if (!(num_math_phase_coordinates(operation) & (imaginary ? 2 : 1)))
        return working;
    numr_kind_t kind = numr_kind(source);
    if (kind != NUMR_INTEGER && kind != NUMR_RATIONAL)
        return working;
    number_t original = numr_borrow_number(source);
    number_integer_view_t integer;
    numq_view_t fraction;
    const uint64_t *words;
    size_t count;
    bool dyadic = true;
    __int128 denominator_bits = 1;
    if (kind == NUMR_INTEGER) {
        if (!num_integer_borrow(&original, &integer))
            return 0;
        words = integer.words;
        count = integer.count;
    } else {
        if (!numq_borrow(num_payload(&original), &fraction))
            return 0;
        words = fraction.numerator;
        count = fraction.numerator_count;
        size_t denominator_count = fraction.denominator_count, low = 0;
        denominator_bits = (__int128)(denominator_count - 1) * 64 + 64 -
                           __builtin_clzll(fraction.denominator[denominator_count - 1]);
        while (!fraction.denominator[low])
            ++low;
        __int128 zeros = (__int128)low * 64 + __builtin_ctzll(fraction.denominator[low]);
        dyadic = denominator_bits == zeros + 1;
    }
    if (!count)
        return working;
    __int128 bits = (__int128)(count - 1) * 64 + 64 - __builtin_clzll(words[count - 1]);
    __int128 required = working;
    if (dyadic) {
        size_t low = 0;
        while (!words[low])
            ++low;
        __int128 span = bits - ((__int128)low * 64 + __builtin_ctzll(words[low]));
        if (span > required)
            required = span;
    } else if (bits >= denominator_bits) {
        required += bits - denominator_bits + 1;
    }
    if (required > SIZE_MAX || !num_precision_valid((size_t)required)) {
        errno = EOVERFLOW;
        return 0;
    }
    return (size_t)required;
}

/* Real and complex mathematical families share the same exact-source capture policy. */
const numf_t *num_math_operand(const numr_t *value, numf_math_t operation, bool imaginary,
                               size_t precision, numf_t **owned)
{
    if (!owned || numr_kind(value) == NUMR_INVALID || !num_precision_valid(precision) ||
        (unsigned)operation >= NUMF_MATH_COUNT) {
        errno = EINVAL;
        return NULL;
    }
    *owned = NULL;
    if (numr_kind(value) == NUMR_RATIONAL && has_unit_endpoints(operation, imaginary)) {
        number_t exact = numr_exact_copy(value);
        if (!num_is_valid(exact))
            return NULL;
        precision = endpoint_capture_precision(exact, NUMBER_RATIONAL, operation, imaginary, precision);
        num_destroy(&exact);
        if (!precision)
            return NULL;
    }
    precision = phase_capture_precision(value, operation, imaginary, precision);
    return precision ? numr_float_operand(value, precision, owned) : NULL;
}

/* Exact and named real paths capture the original source only after selecting its numerical budget. */
number_t num_numeric_real_unary(number_t value, numf_math_t operation, size_t precision)
{
    const number_backend_t *backend = num_backend_of(&value);
    numr_t source = num_real_borrow(value);
    if (numr_kind(&source) == NUMR_INVALID)
        return (number_t){0};
    if (operation == NUMF_MATH_SQRT) {
        if (numr_sign(&source) < 0)
            return num_complex_publish(numc_sqrt_real(&source, precision));
        numr_t result = numr_sqrt(&source, precision);
        return numr_kind(&result) != NUMR_INVALID ? num_real_export(&result) : (number_t){0};
    }
    bool principal_cube = operation == NUMF_CUBRT && numr_sign(&source) < 0;
    if (operation == NUMF_CUBRT && !principal_cube && num_is_exact(value)) {
        numr_t result = numr_root(&source, 3, precision);
        return numr_kind(&result) != NUMR_INVALID ? num_real_export(&result) : (number_t){0};
    }
    if (!principal_cube) {
        size_t working = numr_precision(&source);
        if (working < precision + 64)
            working = precision + 64;
        working = endpoint_capture_precision(value, backend->kind, operation, false, working);
        if (!working)
            return (number_t){0};
        working = phase_capture_precision(&source, operation, false, working);
        if (!working)
            return (number_t){0};
        errno = 0;
        numf_t *input = numr_float_copy(&source, working);
        if (!input)
            return (number_t){0};
        numf_t *result = numf_elementary(operation, input, precision);
        numf_free(input);
        if (result || errno != EDOM)
            return num_float_publish(result);
    }
    return principal_complex(value, operation, precision);
}

static number_t exact_unary(number_t value, numf_math_t operation)
{
    return num_numeric_real_unary(value, operation, num_get_effective_prec_bits(value));
}

/* Validated Cartesian callers retain component precision without repeating general representation dispatch. */
number_t num_complex_unary(number_t value, numf_math_t operation)
{
    size_t precision = numc_precision(num_payload(&value));
    if (!precision)
        precision = num_get_default_prec_bits();
    return num_complex_publish(numc_elementary(num_payload(&value), operation, precision));
}

/* A proven exact endpoint can return its mathematical identity before any rounded numerical work.
 * Nearby floats and named approximations never enter these rows. A negative floating zero retains
 * its sign when an odd function returns zero, rather than becoming an unsigned exact integer. */
static bool elementary_identity(number_t value, const number_backend_t *backend,
                                  numf_math_t operation, number_t *result)
{
    static const short identities[NUMF_MATH_COUNT][4] = {
        [NUMF_EXP]   = {NUM_CONST_ONE},
        [NUMF_EXPM1] = {NUM_CONST_ZERO},
        [NUMF_EXP2]  = {NUM_CONST_ONE},
        [NUMF_EXP10] = {NUM_CONST_ONE},
        [NUMF_LOG]   = {[NUMF_ENDPOINT_ONE] = NUM_CONST_ZERO},
        [NUMF_LOG1P] = {NUM_CONST_ZERO},
        [NUMF_LOG2]  = {[NUMF_ENDPOINT_ONE] = NUM_CONST_ZERO},
        [NUMF_LOG10] = {[NUMF_ENDPOINT_ONE] = NUM_CONST_ZERO},
        [NUMF_SIN]   = {NUM_CONST_ZERO},
        [NUMF_COS]   = {NUM_CONST_ONE},
        [NUMF_TAN]   = {NUM_CONST_ZERO},
        [NUMF_SEC]   = {NUM_CONST_ONE},
        [NUMF_ASIN]  = {NUM_CONST_ZERO, NUM_CONST_NEG_PI_2, NUM_CONST_PI_2},
        [NUMF_ACOS]  = {NUM_CONST_PI_2, NUM_CONST_PI, NUM_CONST_ZERO},
        [NUMF_ATAN]  = {NUM_CONST_ZERO, -NUM_CONST_PI_4, NUM_CONST_PI_4},
        [NUMF_SINH]  = {NUM_CONST_ZERO},
        [NUMF_COSH]  = {NUM_CONST_ONE},
        [NUMF_TANH]  = {NUM_CONST_ZERO},
        [NUMF_SECH]  = {NUM_CONST_ONE},
        [NUMF_ASINH] = {NUM_CONST_ZERO},
        [NUMF_ACOSH] = {[NUMF_ENDPOINT_ONE] = NUM_CONST_ZERO},
        [NUMF_ATANH] = {NUM_CONST_ZERO},
    };
    if (backend->kind == NUMBER_COMPLEX) return false;
    numf_endpoint_t endpoint = NUMF_ENDPOINT_COUNT;
    if (backend->kind == NUMBER_FLOAT)
        endpoint = numf_endpoint_kind(num_payload(&value));
    else if (backend->kind <= NUMBER_I128 && num_bit_length(value) <= 1) {
        int sign = num_sign(value);
        endpoint = sign > 0 ? NUMF_ENDPOINT_ONE : sign < 0 ? NUMF_ENDPOINT_NEG_ONE : NUMF_ENDPOINT_ZERO;
    }
    short identity = endpoint < 4 ? identities[operation][endpoint] : 0;
    if (!identity) return false;
    size_t precision = num_get_effective_prec_bits(value);
    if (identity == NUM_CONST_ZERO && backend->kind == NUMBER_FLOAT && endpoint == NUMF_ENDPOINT_ZERO &&
        numf_signbit(num_payload(&value))) {
        *result = num_clone(value);
        return true;
    }
    bool negative = identity < 0;
    number_t constant = num_constant_handle((num_constant_id_t)(negative ? -identity : identity));
    *result = num_is_exact(constant) || precision == num_get_default_prec_bits() ?
        num_clone(constant) : num_const_prec(constant, precision);
    if (negative && num_is_valid(*result)) {
        number_t negated = num_neg(*result);
        num_destroy(result);
        *result = negated;
    }
    return true;
}

/* Representation dispatch precedes concrete metadata, exact capture and workspaces. */
number_t num_numeric_unary(number_t value, numf_math_t operation)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend || (unsigned)operation >= NUMF_MATH_COUNT) {
        errno = EINVAL;
        return (number_t){0};
    }
    static number_t (*const dispatch[NUMBER_KIND_COUNT])(number_t, numf_math_t) = {
        [NUMBER_INTEGER]  = exact_unary,
        [NUMBER_U16]      = exact_unary,
        [NUMBER_I16]      = exact_unary,
        [NUMBER_U32]      = exact_unary,
        [NUMBER_I32]      = exact_unary,
        [NUMBER_U64]      = exact_unary,
        [NUMBER_I64]      = exact_unary,
        [NUMBER_U128]     = exact_unary,
        [NUMBER_I128]     = exact_unary,
        [NUMBER_RATIONAL] = exact_unary,
        [NUMBER_FLOAT]    = num_float_unary,
        [NUMBER_COMPLEX]  = num_complex_unary,
    };
    number_t result = {0};
    if (!elementary_identity(value, backend, operation, &result))
        result = dispatch[backend->kind](value, operation);
    const number_backend_t *output = num_backend_of(&result);
    return output && (output->exact || (output->kind == NUMBER_COMPLEX && operation != NUMF_MATH_SQRT)) ?
        number_with_display(result, NUM_DISPLAY_FLOATING) : result;
}

/* Preserve the established qfloat constructor's 106-bit working policy. */
number_t num_create_from_qfloat(qfloat_t value)
{
    return num_float_publish(numf_from_qfloat(value, 0));
}

/* A native binary64 constructor retains its own precision independently of the default. */
number_t num_create_from_double(double value)
{
    return num_float_publish(numf_from_qfloat((qfloat_t){value, 0.0}, 53));
}

/* Complex values own independent real-only components; nested complex components are rejected. */
number_t num_create_from_parts(number_t real, number_t imaginary)
{
    if (!num_is_valid(real) || !num_is_valid(imaginary) ||
        num_backend_of(&real)->kind == NUMBER_COMPLEX || num_backend_of(&imaginary)->kind == NUMBER_COMPLEX) {
        errno = EDOM;
        return (number_t){0};
    }
    numr_t r = num_real_borrow(real), i = num_real_borrow(imaginary);
    return num_complex_publish(numc_create(&r, &i));
}

static number_t capture_native_complex(qcomplex_t value, size_t precision)
{
    numf_t *real = numf_from_qfloat(value.re, precision), *imaginary = NULL;
    if (real)
        imaginary = numf_from_qfloat(value.im, precision);
    numc_t *owner = NULL;
    if (real && imaginary && !precision) {
        numr_t r = numr_take_float(&real), i = numr_take_float(&imaginary);
        if (numr_kind(&r) && numr_kind(&i)) owner = numc_take(&r, &i);
        numr_destroy(&r);
        numr_destroy(&i);
    } else if (real && imaginary)
        owner = numc_capture_floats(real, imaginary);
    number_t result = num_complex_publish(owner);
    numf_free(real);
    numf_free(imaginary);
    return result;
}

/* Capture each finite qfloat Cartesian component without an intermediate public handle. */
number_t num_create_from_qcomplex(qcomplex_t value)
{
    return capture_native_complex(value, 0);
}

/* Capture each finite Cartesian binary64 component without a text round trip. */
number_t num_create_from_cdouble(double _Complex value)
{
    return capture_native_complex((qcomplex_t){{creal(value), 0.0}, {cimag(value), 0.0}}, 53);
}

/* Build the complete replacement at the destination's precision before releasing any previous storage. */
static int replace_native(number_t *number, qcomplex_t value, bool complex_input)
{
    if (!number || num_is_immortal(*number)) {
        errno = EINVAL;
        return -1;
    }
    const number_backend_t *backend = num_backend_of(number);
    size_t precision = num_get_prec_bits(*number);
    if (!precision)
        precision = num_get_default_prec_bits();
    if (precision == 106)
        precision = 0;
    bool complex_result = complex_input || (backend && backend->kind == NUMBER_COMPLEX);
    number_t replacement = complex_result ? capture_native_complex(value, precision) :
        num_float_publish(numf_from_qfloat(value.re, precision));
    if (!num_is_valid(replacement))
        return -1;
    num_destroy(number);
    *number = replacement;
    return 0;
}

/* Preserve the owning destination's precision and commit a finite native real input once. */
int num_set_double(number_t *number, double value)
{
    return replace_native(number, (qcomplex_t){{value, 0.0}, {0.0, 0.0}}, false);
}

/* Preserve the owning destination's precision and commit both finite binary64 components once. */
int num_set_cdouble(number_t *number, double _Complex value)
{
    return replace_native(number, (qcomplex_t){{creal(value), 0.0}, {cimag(value), 0.0}}, true);
}

/* Capture both real significands before the transaction's single rounding and commit. */
int num_set_qfloat(number_t *number, qfloat_t value)
{
    return replace_native(number, (qcomplex_t){value, {0.0, 0.0}}, false);
}

/* Capture both Cartesian pairs before committing the independent complex owner. */
int num_set_qcomplex(number_t *number, qcomplex_t value)
{
    return replace_native(number, value, true);
}

/* Natural-logarithm alias follows the existing Number API. */
number_t num_ln(const number_t number)
{
    return num_log(number);
}

/* Common-logarithm alias follows the existing Number API. */
number_t num_lg(const number_t number)
{
    return num_log10(number);
}

/* Return the same immortal identity at every precision; numerical digits materialise lazily. */
number_t num_pi(void)
{
    return NUM_PI;
}

/* Shared e has the same lifetime policy as the named pi constant. */
number_t num_e(void)
{
    return NUM_E;
}

/* Return the exponential through representation and family dispatch. */
number_t num_exp(const number_t number)
{
    return num_numeric_unary(number, NUMF_EXP);
}

/* Return the exponential minus one, avoiding cancellation near zero through representation and family dispatch. */
number_t num_expm1(const number_t number)
{
    return num_numeric_unary(number, NUMF_EXPM1);
}

/* Return the base-two exponential through representation and family dispatch. */
number_t num_exp2(const number_t number)
{
    return num_numeric_unary(number, NUMF_EXP2);
}

/* Return the base-ten exponential through representation and family dispatch. */
number_t num_exp10(const number_t number)
{
    return num_numeric_unary(number, NUMF_EXP10);
}

/* Return the principal natural logarithm through representation and family dispatch. */
number_t num_log(const number_t number)
{
    return num_numeric_unary(number, NUMF_LOG);
}

/* Return the principal logarithm of one plus the input through representation and family dispatch. */
number_t num_log1p(const number_t number)
{
    return num_numeric_unary(number, NUMF_LOG1P);
}

/* Return the principal base-two logarithm through representation and family dispatch. */
number_t num_log2(const number_t number)
{
    return num_numeric_unary(number, NUMF_LOG2);
}

/* Return the principal base-ten logarithm through representation and family dispatch. */
number_t num_log10(const number_t number)
{
    return num_numeric_unary(number, NUMF_LOG10);
}

/* Return the circular sine in radians through representation and family dispatch. */
number_t num_sin(const number_t number)
{
    return num_numeric_unary(number, NUMF_SIN);
}

/* Return the circular cosine in radians through representation and family dispatch. */
number_t num_cos(const number_t number)
{
    return num_numeric_unary(number, NUMF_COS);
}

/* Return the circular tangent in radians through representation and family dispatch. */
number_t num_tan(const number_t number)
{
    return num_numeric_unary(number, NUMF_TAN);
}

/* Return the principal inverse sine in radians through representation and family dispatch. */
number_t num_asin(const number_t number)
{
    return num_numeric_unary(number, NUMF_ASIN);
}

/* Return the principal inverse cosine in radians through representation and family dispatch. */
number_t num_acos(const number_t number)
{
    return num_numeric_unary(number, NUMF_ACOS);
}

/* Return the principal inverse tangent in radians through representation and family dispatch. */
number_t num_atan(const number_t number)
{
    return num_numeric_unary(number, NUMF_ATAN);
}

/* Real pairs share circular reduction; non-real inputs retain Number's atan(y/x) convention. */
number_t num_atan2(const number_t y, const number_t x)
{
    if (!num_is_valid(y) || !num_is_valid(x)) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t precision = number_pair_precision(y, x);
    if (!num_is_real(y) || !num_is_real(x))
        return refine_binary_result(y, x, precision, complex_argument_work);
    return argument_of_components(real_coordinate(y), real_coordinate(x), precision);
}

/* Borrow both real-only components without cloning either numerical owner. */
number_t num_arg(const number_t number)
{
    if (!num_is_valid(number)) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t precision = num_get_effective_prec_bits(number);
    if (num_backend_of(&number)->kind == NUMBER_COMPLEX) {
        const numc_t *value = num_payload(&number);
        return argument_of_components(*numc_component(value, NUMC_IMAGINARY),
                                      *numc_component(value, NUMC_REAL), precision);
    }
    return argument_of_components(num_real_borrow(NUM_ZERO), num_real_borrow(number), precision);
}

/* Return the principal inverse secant through the ordinary real/complex family dispatcher. */
number_t num_asec(const number_t number)
{
    return num_numeric_unary(number, NUMF_ASEC);
}

/* Return the principal inverse cosecant through the ordinary real/complex family dispatcher. */
number_t num_acosec(const number_t number)
{
    return num_numeric_unary(number, NUMF_ACOSEC);
}

/* Return the principal inverse cotangent through the ordinary real/complex family dispatcher. */
number_t num_acot(const number_t number)
{
    return num_numeric_unary(number, NUMF_ACOT);
}

/* Return the reciprocal cosine through representation and family dispatch. */
number_t num_sec(const number_t number)
{
    return num_numeric_unary(number, NUMF_SEC);
}

/* Return the reciprocal sine through representation and family dispatch. */
number_t num_cosec(const number_t number)
{
    return num_numeric_unary(number, NUMF_COSEC);
}

/* Return the reciprocal tangent through representation and family dispatch. */
number_t num_cot(const number_t number)
{
    return num_numeric_unary(number, NUMF_COT);
}

/* Return the hyperbolic sine through representation and family dispatch. */
number_t num_sinh(const number_t number)
{
    return num_numeric_unary(number, NUMF_SINH);
}

/* Return the hyperbolic cosine through representation and family dispatch. */
number_t num_cosh(const number_t number)
{
    return num_numeric_unary(number, NUMF_COSH);
}

/* Return the hyperbolic tangent through representation and family dispatch. */
number_t num_tanh(const number_t number)
{
    return num_numeric_unary(number, NUMF_TANH);
}

/* Return the principal inverse hyperbolic sine through representation and family dispatch. */
number_t num_asinh(const number_t number)
{
    return num_numeric_unary(number, NUMF_ASINH);
}

/* Return the principal inverse hyperbolic cosine through representation and family dispatch. */
number_t num_acosh(const number_t number)
{
    return num_numeric_unary(number, NUMF_ACOSH);
}

/* Return the principal inverse hyperbolic tangent through representation and family dispatch. */
number_t num_atanh(const number_t number)
{
    return num_numeric_unary(number, NUMF_ATANH);
}

/* Return the principal inverse hyperbolic secant through the ordinary real/complex family dispatcher. */
number_t num_asech(const number_t number)
{
    return num_numeric_unary(number, NUMF_ASECH);
}

/* Return the principal inverse hyperbolic cosecant through the ordinary real/complex family dispatcher. */
number_t num_acosech(const number_t number)
{
    return num_numeric_unary(number, NUMF_ACOSECH);
}

/* Return the principal inverse hyperbolic cotangent through the ordinary real/complex family dispatcher. */
number_t num_acoth(const number_t number)
{
    return num_numeric_unary(number, NUMF_ACOTH);
}

/* Return the reciprocal hyperbolic cosine through representation and family dispatch. */
number_t num_sech(const number_t number)
{
    return num_numeric_unary(number, NUMF_SECH);
}

/* Return the reciprocal hyperbolic sine through representation and family dispatch. */
number_t num_cosech(const number_t number)
{
    return num_numeric_unary(number, NUMF_COSECH);
}

/* Return the reciprocal hyperbolic tangent through representation and family dispatch. */
number_t num_coth(const number_t number)
{
    return num_numeric_unary(number, NUMF_COTH);
}

/* Return the principal square root, preserving exact real roots through representation and family dispatch. */
#if !defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
number_t num_sqrt(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (backend && backend->kind == NUMBER_FLOAT)
        return num_float_square_root(number);
    if (backend && backend->kind == NUMBER_COMPLEX)
        return num_complex_unary(number, NUMF_MATH_SQRT);
    return num_numeric_unary(number, NUMF_MATH_SQRT);
}
#else
_Static_assert(NUMF_MATH_SQRT == 26, "native square-root family identity must match its dispatch column");
_Static_assert(NUMBER_FLOAT == 11 && NUMBER_COMPLEX == 12 && offsetof(number_backend_t, kind) == 32,
               "native square-root dispatch recognises every finite floating row");
#endif

/* Return the principal cube root through representation and family dispatch. */
#if !defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
number_t num_cubrt(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (backend && backend->kind == NUMBER_FLOAT)
        return num_float_cube_root(number);
    return num_numeric_unary(number, NUMF_CUBRT);
}
#else
_Static_assert(NUMF_CUBRT == 27, "native cube-root family identity must match its dispatch column");
#endif


/* Half-integral exponents use a principal square root followed by an exact integer power. This
 * preserves structural zero coordinates on the negative-real cut, where exp(exponent*log(base))
 * would otherwise produce a shrinking non-zero residual at every refinement precision. */
static number_t half_integer_index(number_t exponent)
{
    if (!num_is_real(exponent)) return (number_t){0};
    number_t real = num_real_part(exponent), twice = {0}, result = {0};
    const number_backend_t *backend = num_backend_of(&real);
    if (backend && !(backend->kind == NUMBER_FLOAT && numf_is_named(num_payload(&real)))) {
        twice = num_ldexp(real, 1);
        if (num_is_valid(twice) && num_is_integer(twice)) result = num_integer_capture(twice);
    }
    num_destroy(&real); num_destroy(&twice);
    return result;
}

static number_t power_work(number_t base, number_t exponent, size_t precision)
{
    number_t source = num_integer_storage(exponent) && num_is_exact(base) ? num_clone(base) :
        floating_copy(base, precision);
    number_t result = {0}, index = {0};
    if (!num_is_valid(source))
        return result;
    bool integral = num_integer_storage(exponent);
    if (!integral && num_is_real(exponent) && num_is_integer(exponent)) {
        index = num_integer_capture(exponent);
        if (!num_is_valid(index)) { num_destroy(&source); return result; }
        integral = true;
    }
    if (!integral) {
        index = half_integer_index(exponent);
        if (num_is_valid(index)) {
            number_t root = unary_work(source, NUMF_MATH_SQRT, precision);
            num_destroy(&source);
            source = root;
            if (!num_is_valid(source)) { num_destroy(&index); return result; }
            integral = true;
        }
    }
    if (integral) {
        number_t integer = num_is_valid(index) ? index : exponent;
        number_t magnitude = num_abs(integer);
        if (!num_is_valid(magnitude)) {
            num_destroy(&source);
            num_destroy(&index);
            return result;
        }
        result = num_create_from_long(1);
        size_t bits = num_bit_length(magnitude);
        for (size_t i = 0; i < bits && num_is_valid(result); ++i) {
            if (num_test_bit(magnitude, i)) {
                number_t product = num_mul(result, source);
                num_destroy(&result);
                result = product;
            }
            if (i + 1 < bits) {
                number_t square = num_sqr(source);
                num_destroy(&source);
                source = square;
            }
        }
        if (num_sign(integer) < 0) {
            number_t reciprocal = num_inv(result);
            num_destroy(&result);
            result = reciprocal;
        }
        num_destroy(&magnitude);
    } else {
        number_t logarithm = unary_work(source, NUMF_LOG, precision);
        number_t e = num_is_valid(logarithm) ? floating_copy(exponent, precision) : (number_t){0};
        number_t product = num_is_valid(e) ? num_mul(logarithm, e) : (number_t){0};
        if (num_is_valid(product))
            result = unary_work(product, NUMF_EXP, precision);
        num_destroy(&logarithm);
        num_destroy(&e);
        num_destroy(&product);
    }
    num_destroy(&source);
    num_destroy(&index);
    if (num_is_valid(result) && num_backend_of(&exponent)->kind == NUMBER_COMPLEX &&
        num_backend_of(&result)->kind != NUMBER_COMPLEX) {
        number_t combined = num_create_from_parts(result, NUM_ZERO);
        num_destroy(&result);
        result = combined;
    }
    return result;
}

/* Integer powers preserve their branch; non-integral powers select the principal logarithm. */
number_t num_numeric_power(number_t base, number_t exponent)
{
    size_t p = number_pair_precision(base, exponent);
    const number_backend_t *base_backend = num_backend_of(&base), *exponent_backend = num_backend_of(&exponent);
    bool ordinary_integral_exponent = false;
    if (base_backend->kind == NUMBER_COMPLEX && exponent_backend->kind == NUMBER_COMPLEX) {
        numc_t *result = NULL;
        int status = numc_power_bounded(num_payload(&base), num_payload(&exponent), p, &result);
        if (status) return num_complex_publish(result);
    }
    if ((base_backend->kind == NUMBER_FLOAT || base_backend->kind == NUMBER_COMPLEX) &&
        exponent_backend->kind != NUMBER_COMPLEX) {
        unsigned long order = 0;
        if (num_integer_storage(exponent)) {
            long integer;
            if (num_to_long(exponent, &integer) && integer >= 2 && integer <= 64)
                order = (unsigned long)integer;
        } else if (exponent_backend->kind == NUMBER_FLOAT) {
            const numf_t *floating = num_payload(&exponent);
            numf_view_t view;
            if (!numf_is_named(floating) && numf_classification(floating) == NUMF_CLASS_FINITE &&
                numf_borrow(floating, &view)) {
                ordinary_integral_exponent = !view.count || view.scale >= 0;
                if (!view.negative && view.count == 1 && view.scale >= 0 && view.scale < 7 &&
                    view.words[0] <= (64u >> view.scale)) order = (unsigned long)(view.words[0] << view.scale);
            }
        }
        if (order >= 2) {
            if (base_backend->kind == NUMBER_FLOAT) {
                numf_t *result = NULL;
                int status = numf_integer_power_bounded(num_payload(&base), order, p, &result);
                if (status)
                    return num_float_publish(result);
            } else {
                numc_t *result = NULL;
                int status = numc_integer_power_bounded(num_payload(&base), order, p, &result);
                if (status)
                    return num_complex_publish(result);
            }
        }
    }
    if (!num_integer_storage(exponent) && num_is_real(exponent)) {
        const number_backend_t *e = num_backend_of(&exponent), *b = num_backend_of(&base);
        bool named = e->kind == NUMBER_FLOAT && numf_is_named(num_payload(&exponent));
        if (!named && num_eq(exponent, NUM_HALF)) {
            number_t result = b->kind == NUMBER_COMPLEX ?
                num_complex_publish(numc_elementary(num_payload(&base), NUMF_MATH_SQRT, p)) :
                num_numeric_real_unary(base, NUMF_MATH_SQRT, p);
            if (!num_is_exact(base) || !num_is_exact(exponent))
                result = number_with_display(result, NUM_DISPLAY_FLOATING);
            if (num_is_valid(result) && e->kind == NUMBER_COMPLEX &&
                num_backend_of(&result)->kind != NUMBER_COMPLEX) {
                number_t combined = num_create_from_parts(result, NUM_ZERO);
                num_destroy(&result);
                result = combined;
            }
            return result;
        }
    }
    if (num_integer_storage(exponent) && num_is_exact(base))
        return power_work(base, exponent, p);
    if (base_backend->kind == NUMBER_FLOAT && exponent_backend->kind == NUMBER_FLOAT && !ordinary_integral_exponent) {
        numf_t *result = NULL;
        int status = numf_power_bounded(num_payload(&base), num_payload(&exponent), p, &result);
        if (status) return num_float_publish(result);
    }
    return refine_binary_result(base, exponent, p, power_work);
}

typedef struct {
    numr_t source;
    unsigned long degree;
} root_request_t;

static number_t root_work(const void *context, size_t precision)
{
    const root_request_t *request = context;
    numf_t *owned = NULL;
    const numf_t *value = numr_float_operand(&request->source, precision, &owned);
    numf_t *root = value ? numf_root(value, request->degree, precision) : NULL;
    numf_free(owned);
    return num_float_publish(root);
}

/* Root indices are exact real integers, even when carried by an ordinary finite or real-valued complex handle. */
static bool root_order(number_t order, long *degree)
{
    bool valid = false;
    if (num_integer_storage(order)) {
        valid = num_to_long(order, degree);
    } else if (num_is_integer(order)) {
        /* Bound the magnitude before capturing an integer from a potentially enormous floating exponent. */
        double candidate = num_to_double(order);
        if (candidate >= 2 && candidate <= INT_MAX) {
            number_t integer = num_integer_capture(order);
            if (!num_is_valid(integer))
                return false;
            valid = num_to_long(integer, degree);
            num_destroy(&integer);
        } else if (isnan(candidate) && errno == ENOMEM) {
            return false;
        }
    }
    valid = valid && *degree > 1 && *degree <= INT_MAX;
    if (!valid)
        errno = EDOM;
    return valid;
}

static number_t general_root_work(number_t value, number_t order, size_t precision)
{
    number_t denominator = num_is_exact(order) ? num_clone(order) : floating_copy(order, precision);
    number_t exponent = num_is_valid(denominator) ? num_inv(denominator) : (number_t){0};
    number_t result = num_is_valid(exponent) ? power_work(value, exponent, precision) : (number_t){0};
    num_destroy(&exponent);
    num_destroy(&denominator);
    return result;
}

static number_t zero_root_result(number_t value, size_t precision)
{
    number_t zero = num_float_publish(numf_small(0, precision));
    if (num_backend_of(&value)->kind != NUMBER_COMPLEX || !num_is_valid(zero))
        return zero;
    number_t result = num_create_from_parts(zero, NUM_ZERO);
    num_destroy(&zero);
    return result;
}

/* Preserve integer-root kernels and use the principal logarithm for general non-zero orders. */
number_t num_root(const number_t number, const number_t order)
{
    long degree;
    if (!num_is_valid(number)) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (!root_order(order, &degree)) {
        if (errno == ENOMEM)
            return (number_t){0};
        if (!num_is_valid(order) || !num_is_finite(order) || num_is_zero(order)) {
            errno = EDOM;
            return (number_t){0};
        }
        errno = 0;
        if (num_is_one(order))
            return num_clone(number);
        size_t precision = number_pair_precision(number, order);
        if (num_is_zero(number)) {
            number_t real = num_real_part(order);
            if (!num_is_valid(real))
                return (number_t){0};
            bool positive = num_sign(real) > 0;
            num_destroy(&real);
            if (!positive) {
                errno = EDOM;
                return (number_t){0};
            }
            return zero_root_result(number, precision);
        }
        return refine_binary_result(number, order, precision, general_root_work);
    }
    if (degree == 2)
        return num_sqrt(number);
    if (degree == 3)
        return num_cubrt(number);
    size_t precision = num_get_effective_prec_bits(number);
    const number_backend_t *backend = num_backend_of(&number);
    if (backend->kind == NUMBER_COMPLEX && degree <= 100 && num_is_real(number)) {
        const numc_t *value = num_payload(&number);
        const numr_t *real = numc_component(value, NUMC_REAL);
        if (numr_sign(real) >= 0 && !numr_is_named(real)) {
            numr_t root = numr_root(real, (unsigned long)degree, precision), zero = {0};
            if (numr_kind(&root) == NUMR_INVALID)
                return (number_t){0};
            zero = numr_with_precision(numc_component(value, NUMC_IMAGINARY), precision);
            numc_t *result = numr_kind(&zero) != NUMR_INVALID ? numc_take(&root, &zero) : NULL;
            numr_destroy(&root);
            numr_destroy(&zero);
            return num_complex_publish(result);
        }
    }
    if (backend->kind != NUMBER_COMPLEX && num_sign(number) >= 0 && degree <= 100) {
        if (backend->kind == NUMBER_FLOAT && !numf_is_named(num_payload(&number)))
            return num_float_publish(numf_root(num_payload(&number), (unsigned long)degree, precision));
        if (num_is_exact(number)) {
            numr_t source = num_real_borrow(number);
            numr_t root = numr_root(&source, (unsigned long)degree, precision);
            return numr_kind(&root) != NUMR_INVALID ? num_real_export(&root) : (number_t){0};
        }
        root_request_t request = {num_real_borrow(number), (unsigned long)degree};
        return num_refine_math(&request, precision, root_work);
    }
    if (num_is_zero(number)) {
        return zero_root_result(number, precision);
    }
    number_t exponent = num_create_from_frac(1, degree);
    number_t result = num_is_valid(exponent) ?
        refine_binary_result(number, exponent, precision, power_work) : (number_t){0};
    num_destroy(&exponent);
    return result;
}
