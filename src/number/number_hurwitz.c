/**
 * @file number_hurwitz.c
 * @brief Original-source dispatch for Hurwitz zeta and its analytic exponent derivative.
 *
 * Positive real shifts reuse the native zeta Euler--Maclaurin family, including its coupled derivative
 * and Bernoulli caches. Complex shifts use an angularly bounded native expansion; integral orders also
 * share polygamma continuation. Integer exponents use the normalised reciprocal-power kernel when only
 * the value is required. Original exponent distances from one are captured before finite conversion. Successive
 * guarded expansions must agree; this experimental policy is not universal correct-rounding certification.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_ZETA_INTERNAL_ACCESS
#include "number_zeta.h"
#define MARS_NUMBER_INVERSE_INTERNAL_ACCESS
#include "number_inverse.h"

typedef struct {
    numr_t scalar, zero;
    const numr_t *parts[2];
} original_t;

typedef struct {
    number_t exponent, shift;
    size_t precision;
    bool derivative, cartesian, paired;
    unsigned integral;
    void *paired_result;
} request_t;

static void original(number_t source, original_t *view)
{
    if (num_backend_of(&source)->kind == NUMBER_COMPLEX) {
        const numc_t *value = num_payload(&source);
        view->parts[0] = numc_component(value, NUMC_REAL);
        view->parts[1] = numc_component(value, NUMC_IMAGINARY);
    } else {
        view->scalar = num_real_borrow(source);
        view->zero = num_real_borrow(NUM_ZERO);
        view->parts[0] = &view->scalar;
        view->parts[1] = &view->zero;
    }
}

static bool capture(const original_t *exponent, const original_t *shift, size_t working, numf_t *values[6])
{
    numr_t one = num_real_borrow(NUM_ONE);
    numr_t offset = numr_binary(exponent->parts[0], &one, NUMR_SUBTRACT, working + 64);
    if (numr_kind(&offset) == NUMR_INVALID) return false;
    const numr_t *sources[] = {exponent->parts[0], exponent->parts[1], &offset, exponent->parts[1],
                             shift->parts[0], shift->parts[1]};
    bool ok = true;
    for (unsigned c = 0; ok && c < 6; ++c) {
        values[c] = numr_float_copy(sources[c], working + 32);
        ok = values[c] != NULL;
    }
    numr_destroy(&offset);
    return ok;
}

static bool expansions(const request_t *request, const original_t *exponent, const original_t *shift,
                        size_t working, numf_t *result[2][2], numf_t *derivative[2][2])
{
    numf_t *input[2][6] = {{0}}, *value[2][2] = {{0}}, *slope[2][2] = {{0}};
    bool differentiated = request->derivative || derivative;
    bool ok = capture(exponent, shift, working, input[0]) &&
              capture(exponent, shift, working + 32, input[1]);
    if (ok) {
        number_zeta_work_t views[2];
        for (unsigned i = 0; i < 2; ++i)
            views[i] = (number_zeta_work_t){.source = {input[i][0], input[i][1]},
                .offset = {input[i][2], input[i][3]}, .working = working + 32 * i};
        if (numf_top(input[0][5]) == INT64_MIN && numf_sign(input[0][4]) > 0 &&
            numf_top(input[1][5]) == INT64_MIN && numf_sign(input[1][4]) > 0) {
            const numf_t *shifts[] = {input[0][4], input[1][4]};
            ok = numc_hurwitz_work_pair(views, shifts, value, differentiated ? slope : NULL);
        } else {
            for (unsigned i = 0; ok && i < 2; ++i) {
                const numf_t *point[] = {input[i][4], input[i][5]};
                ok = numc_hurwitz_complex_work_parts(views[i].source, views[i].offset, point,
                                                     views[i].working, value[i], differentiated ? slope[i] : NULL);
            }
        }
    }
    for (unsigned i = 0; i < 2; ++i) {
        numf_t **chosen = request->derivative ? slope[i] : value[i];
        for (unsigned c = 0; ok && c < 2; ++c) {
            result[i][c] = numf_with_precision(chosen[c], request->precision);
            ok = result[i][c] != NULL;
            if (ok && derivative) {
                derivative[i][c] = numf_with_precision(slope[i][c], request->precision);
                ok = derivative[i][c] != NULL;
            }
        }
        numf_clear(input[i], 6); numf_clear(value[i], 2); numf_clear(slope[i], 2);
    }
    return ok;
}

/* Original exact distances choose work before a short capture can turn a nearby zero into an identity. */
static bool offset_guard(const numr_t *source, number_t anchor, size_t precision, bool cartesian, size_t *working)
{
    numr_t centre = num_real_borrow(anchor);
    numr_t distance = numr_binary(source, &centre, NUMR_SUBTRACT, 64);
    if (numr_kind(&distance) == NUMR_INVALID) return false;
    numf_t *point = numr_float_copy(&distance, 64);
    numr_destroy(&distance);
    if (!point) return false;
    __int128 exponent = numf_top(point);
    numf_free(point);
    if (exponent != INT64_MIN && exponent < -24) {
        __int128 required = (__int128)precision + 96 - exponent * (cartesian ? 2 : 1);
        if (required + 64 > 32768) { errno = ERANGE; return false; }
        if (required > (__int128)*working) *working = (size_t)required;
    }
    return true;
}

static bool initial_work(const request_t *request, const original_t *source, const numr_t *shift, size_t *working)
{
    numf_t *trial = numr_float_copy(source->parts[0], 64);
    if (!trial) return false;
    double real = numf_to_double(trial); numf_free(trial);
    if (isfinite(real) && real < 0 && real >= -64) {
        /* Finite powers grow like N^(-Re(s)) on the left strip. Budget their cancellation
         * before attempting short work, rather than accepting an accidentally rounded zero. */
        size_t growth = (size_t)ceil(-real * (log2((double)request->precision + 128) + 2));
        size_t surplus = growth + 32;
        if (surplus < 64) surplus = 64;
        size_t required = request->precision + surplus;
        if (required > *working) *working = required;
    }
    if (isfinite(real) && real < 0 && real >= -64 && fabs(real - round(real)) < .125) {
        number_t anchor = num_create_from_long((long)round(real));
        bool ok = num_is_valid(anchor) &&
                  offset_guard(source->parts[0], anchor, request->precision, request->cartesian, working);
        num_destroy(&anchor);
        if (!ok) return false;
        trial = numr_float_copy(shift, 64);
        if (!trial) return false;
        double a = numf_to_double(trial); numf_free(trial);
        if (fabs(a - .5) < .125 && !offset_guard(shift, NUM_HALF, request->precision, request->cartesian, working))
            return false;
        if (fabs(a - 1) < .125 && !offset_guard(shift, NUM_ONE, request->precision, request->cartesian, working))
            return false;
    }
    return true;
}

static void *evaluate(void *context)
{
    request_t *request = context;
    original_t source = {0};
    original(request->exponent, &source);
    original_t shift_source = {0};
    original(request->shift, &shift_source);
    const numr_t *shift = shift_source.parts[0];
    /* The analytic tail radius is below2^(24-working). A48-bit surplus leaves24 target
     * guards before independent32-bit-wider agreement; retries retain the same acceptance.
     * Reciprocal-power work starts with64 surplus bits; its absolute-radius enclosure
     * still decides acceptance and unresolved roundings retain the ordinary wider retry. */
    size_t working = request->precision + (request->integral ? 64 : 48);
    if (!request->integral && !initial_work(request, &source, shift, &working)) return NULL;
    while (working + 32 <= 32768) {
        numf_t *lower[2] = {0}, *higher[2] = {0}, *lower_slope[2] = {0}, *higher_slope[2] = {0};
        bool ok = true, accepted = false;
        void *result = NULL;
        if (request->integral) {
            numf_t *point = numr_float_copy(shift, working + 32);
            if (point && numf_top(point) > 128) {
                numf_free(point); errno = ERANGE; return NULL;
            }
            __int128 error;
            numf_t *sum = point ? numf_hurwitz_integer_work(point, request->integral, working, &error) : NULL;
            int status = sum ? numf_round_absolute(sum, error + 2, request->precision, higher) : -1;
            numf_free(point); numf_free(sum);
            ok = status >= 0;
            accepted = status > 0;
            if (accepted && request->cartesian) {
                higher[1] = numf_small(0, request->precision);
                ok = higher[1] != NULL;
            }
        } else {
            numf_t *values[2][2] = {{0}}, *slopes[2][2] = {{0}};
            ok = expansions(request, &source, &shift_source, working, values, request->paired ? slopes : NULL);
            for (unsigned c = 0; c < 2; ++c) {
                lower[c] = values[0][c]; higher[c] = values[1][c];
                lower_slope[c] = slopes[0][c]; higher_slope[c] = slopes[1][c];
            }
            accepted = ok && !numf_order(lower[0], higher[0]) && !numf_order(lower[1], higher[1]);
            if (accepted && request->paired)
                accepted = !numf_order(lower_slope[0], higher_slope[0]) &&
                           !numf_order(lower_slope[1], higher_slope[1]) &&
                           (numf_top(higher_slope[0]) != INT64_MIN || numf_top(higher_slope[1]) != INT64_MIN);
            /* Exact zero identities are settled before this worker. Agreement of two zero
             * residues alone cannot establish a zero for original non-identity inputs. */
            if (accepted && numf_top(higher[0]) == INT64_MIN && numf_top(higher[1]) == INT64_MIN) accepted = false;
        }
        if (ok && accepted) {
            if (!request->cartesian) {
                if (numf_escape(higher) && (!request->paired || numf_escape(higher_slope))) {
                    result = higher[0]; higher[0] = NULL;
                    if (request->paired) { request->paired_result = higher_slope[0]; higher_slope[0] = NULL; }
                }
                else ok = false;
            } else {
                result = numc_capture_floats(higher[0], higher[1]);
                if (result && request->paired) {
                    request->paired_result = numc_capture_floats(higher_slope[0], higher_slope[1]);
                    if (!request->paired_result) { numc_free(result); result = NULL; }
                }
                ok = result != NULL;
            }
        }
        numf_clear(lower, 2); numf_clear(higher, 2);
        numf_clear(lower_slope, 2); numf_clear(higher_slope, 2);
        if (!ok) return NULL;
        if (accepted) return result;
        working += working < 512 ? 64 : working / 2;
    }
    errno = ERANGE;
    return NULL;
}

/* Discrete limits retain the callers' precision and Cartesian containers without entering finite sums. */
static number_t limit_value(uint64_t magnitude, numf_class_t classification, bool negative,
                             size_t precision, bool cartesian)
{
    numf_literal_t literals[] = {{magnitude, classification, negative}, {0, NUMF_CLASS_FINITE, false}};
    return cartesian ? num_complex_publish(numc_literal_pair(literals, precision)) :
                       num_float_literal(literals, precision);
}

/* zeta(n,a)=(-1)^n psi^(n-1)(a)/(n-1)! continues integral orders across complex shifts.
 * An exact Cartesian precision envelope retains complete rational coordinates when another argument
 * selects a wider budget; converting those coordinates to short floats could erase a pole distance. */
static number_t integral_continuation(number_t shift, unsigned order, size_t precision, bool cartesian)
{
    NUM_SCOPE(scope);
    number_t source = num_clone(shift);
    if (num_get_effective_prec_bits(source) != precision) {
        if (num_is_exact(source) && num_backend_of(&source)->kind != NUMBER_COMPLEX)
            source = num_create_from_parts(source, NUM_ZERO);
        if (num_set_prec_bits(&source, precision)) return (number_t){0};
    }
    number_t value = num_polygamma(order - 1, source), factorial = num_factorial(order - 1);
    number_t result = num_is_valid(value) && num_is_valid(factorial) ? num_div(value, factorial) : (number_t){0};
    if (order & 1u) result = num_neg(result);
    if (num_is_valid(result) && !cartesian && num_backend_of(&result)->kind == NUMBER_COMPLEX) {
        if (!num_is_real(result)) { errno = EDOM; return (number_t){0}; }
        result = num_real_part(result);
    }
    return number_scope_result(&scope, result);
}

static number_t forward(number_t exponent, number_t shift, bool derivative)
{
    if (!num_is_valid(exponent) || !num_is_valid(shift)) { errno = EINVAL; return (number_t){0}; }
    size_t precision = num_get_prec_bits(exponent), other = num_get_prec_bits(shift);
    if (other > precision) precision = other;
    if (!precision) precision = num_get_default_prec_bits();
    if (precision > 8192) { errno = ERANGE; return (number_t){0}; }
    request_t request = {.exponent = exponent, .shift = shift, .precision = precision, .derivative = derivative,
        .cartesian = num_backend_of(&exponent)->kind == NUMBER_COMPLEX ||
                     num_backend_of(&shift)->kind == NUMBER_COMPLEX};
    if (num_is_nan(exponent) || num_is_nan(shift))
        return limit_value(0, NUMF_CLASS_NAN, false, precision, request.cartesian);
    if (num_is_inf(shift)) {
        bool zero = num_is_real(shift) && num_sign(shift) > 0 && num_is_real(exponent) && num_gt(exponent, NUM_ONE);
        return limit_value(0, zero ? NUMF_CLASS_FINITE : NUMF_CLASS_NAN, false, precision, request.cartesian);
    }
    if (num_is_inf(exponent)) {
        bool positive = num_is_real(exponent) && num_sign(exponent) > 0 && num_is_real(shift) && num_ge(shift, NUM_ONE);
        return limit_value(positive && !derivative && num_eq(shift, NUM_ONE),
                            positive ? NUMF_CLASS_FINITE : NUMF_CLASS_NAN, false, precision, request.cartesian);
    }
    if (num_eq(exponent, NUM_ONE))
        return limit_value(0, NUMF_CLASS_INFINITY, derivative, precision, request.cartesian);
    bool positive_shift = num_is_real(shift) && num_sign(shift) > 0;
    if (!positive_shift && !derivative && num_is_real(exponent) && num_is_integer(exponent)) {
        int order = 0;
        if (num_int_argument(exponent, &order) && order >= 2 && order <= 4096 &&
            !(num_is_real(shift) && num_is_integer(shift)))
            return integral_continuation(shift, (unsigned)order, precision, request.cartesian);
    }
    if (!positive_shift && num_is_real(shift) && num_is_integer(shift)) {
        errno = EDOM; return (number_t){0};
    }
    if (!positive_shift && (derivative || !num_is_integer(exponent))) request.cartesian = true;
    if (!derivative && num_is_real(exponent)) {
        bool zero = false;
        if (num_is_integer(exponent)) {
            double n = num_to_double(exponent);
            zero = n < 0 && n >= -64 && !((long)n % 2) &&
                   (num_eq(shift, NUM_ONE) || num_eq(shift, NUM_HALF));
        }
        if (zero || num_is_zero(exponent)) {
            original_t point = {0};
            original(shift, &point);
            numr_t half = num_real_borrow(NUM_HALF);
            numr_t difference = {0};
            numf_t *value = NULL;
            if (zero) value = numf_small(0, precision);
            else {
                difference = numr_binary(&half, point.parts[0], NUMR_SUBTRACT, precision + 64);
                if (numr_kind(&difference) != NUMR_INVALID) value = numr_float_copy(&difference, precision);
            }
            numr_destroy(&difference);
            if (!request.cartesian || !value) return num_float_publish(value);
            numf_t *imaginary = zero ? numf_small(0, precision) : numr_float_copy(point.parts[1], precision);
            if (!zero) imaginary = numf_scaled_take(imaginary, 0, true);
            numc_t *joined = imaginary ? numc_capture_floats(value, imaginary) : NULL;
            numf_free(value); numf_free(imaginary);
            return num_complex_publish(joined);
        }
    }
    if (positive_shift && !derivative && num_is_real(exponent) && num_is_integer(exponent)) {
        double n = num_to_double(exponent);
        if (n >= 2 && n <= 4096) request.integral = (unsigned)n;
    }
    void *result = numf_workspace_run(evaluate, &request);
    return request.cartesian ? num_complex_publish(result) : num_float_publish(result);
}

/* Evaluate the principal Hurwitz value for real or complex shifts without changing either operand. */
number_t num_zetah(const number_t exponent, const number_t shift)
{
    return forward(exponent, shift, false);
}

/* Differentiate the same shifted recurrence analytically with respect to its exponent. */
number_t num_zatahp(const number_t exponent, const number_t shift)
{
    return forward(exponent, shift, true);
}

/* Inverse corrections retain both independently verified outputs of the same finite expansion. */
number_t number_inverse_hurwitz_pair(number_t exponent, number_t shift, number_t *slope)
{
    if (!slope || !num_is_valid(exponent) || !num_is_valid(shift)) { errno = EINVAL; return (number_t){0}; }
    bool ordinary = num_is_finite(exponent) && num_is_finite(shift) && num_is_real(shift) &&
                    num_sign(shift) > 0 && !num_eq(exponent, NUM_ONE) &&
                    !(num_is_real(exponent) && num_is_integer(exponent) && num_le(exponent, NUM_ZERO));
    if (!ordinary) {
        number_t value = forward(exponent, shift, false);
        number_t derivative = num_is_valid(value) ? forward(exponent, shift, true) : (number_t){0};
        if (!num_is_valid(derivative)) { num_destroy(&value); return (number_t){0}; }
        *slope = derivative;
        return value;
    }
    size_t precision = num_get_prec_bits(exponent), other = num_get_prec_bits(shift);
    if (other > precision) precision = other;
    if (!precision) precision = num_get_default_prec_bits();
    if (precision > 8192) { errno = ERANGE; return (number_t){0}; }
    request_t request = {.exponent = exponent, .shift = shift, .precision = precision, .paired = true,
        .cartesian = num_backend_of(&exponent)->kind == NUMBER_COMPLEX ||
                     num_backend_of(&shift)->kind == NUMBER_COMPLEX};
    void *raw = numf_workspace_run(evaluate, &request);
    number_t value = request.cartesian ? num_complex_publish(raw) : num_float_publish(raw);
    number_t derivative = request.cartesian ? num_complex_publish(request.paired_result) :
                                             num_float_publish(request.paired_result);
    if (!num_is_valid(value) || !num_is_valid(derivative)) {
        num_destroy(&value); num_destroy(&derivative); return (number_t){0};
    }
    *slope = derivative;
    return value;
}
