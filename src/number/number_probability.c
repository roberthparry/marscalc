/**
 * @file number_probability.c
 * @brief Owning Gaussian-family dispatch over native real and principal complex kernels.
 *
 * The density, analytic log density and their non-negative real inverses share one closed
 * operation policy. Real evaluations recapture original exact or named sources for every
 * enclosure retry. Principal complex continuations retain the existing guarded-agreement
 * policy. Proved normalisation endpoints retain their immortal constant identity.
 */
#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

#if defined(MARS_NUMBER_NORMAL_ENTRY_NATIVE)
_Static_assert(sizeof(number_t) == 24 && sizeof(uintptr_t) == 8,
               "Native Gaussian entries require the three-word x86-64 owning handle");
_Static_assert(offsetof(number_backend_t, kind) == 32 && NUMBER_FLOAT == 11,
               "Native Gaussian dispatch must match the private representation table");
#endif

typedef struct {
    numr_t source;
    size_t precision;
    unsigned operation;
} normal_request_t;

static void *normal_real_workspace(void *context)
{
    const normal_request_t *request = context;
    size_t extra = 64;
    for (;;) {
        if (extra > SIZE_MAX - request->precision || !num_precision_valid(request->precision + extra)) {
            errno = EOVERFLOW;
            return NULL;
        }
        size_t working = request->precision + extra;
        numf_t *owned = NULL, *result = NULL;
        const numf_t *input = numr_float_operand(&request->source, working, &owned);
        int status = input ? numf_normal_enclosed(input, request->operation, working,
                                                   request->precision, &result) : -1;
        numf_free(owned);
        if (status < 0)
            return NULL;
        if (status) {
            if (!numf_escape(&result)) {
                numf_free(result);
                return NULL;
            }
            return result;
        }
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            return NULL;
        }
        extra *= 2;
    }
}

/* Original real components enter one native complex-family workspace without intermediate public owners. */
static number_t normal_complex(number_t original, unsigned operation, size_t precision)
{
    bool cartesian = num_backend_of(&original)->kind == NUMBER_COMPLEX;
    numr_t real = cartesian ? *numc_component(num_payload(&original), NUMC_REAL) : num_real_borrow(original);
    numr_t imaginary = cartesian ? *numc_component(num_payload(&original), NUMC_IMAGINARY) :
                                     num_real_borrow(NUM_ZERO);
    return num_complex_publish(numc_normal(&real, &imaginary, operation, precision));
}

static number_t normal_identity(number_t source, unsigned operation, size_t precision, bool *handled)
{
    const number_backend_t *backend = num_backend_of(&source);
    *handled = false;
    if (operation < 2 && num_is_zero(source)) {
        *handled = true;
        return num_float_publish(numf_constant_work(operation == 0 ? NUMF_CONST_INV_SQRT_2PI :
                                                       NUMF_CONST_NEG_LOG_SQRT_2PI, precision));
    }
    numf_constant_t identity;
    if (operation >= 2 && backend->kind == NUMBER_FLOAT &&
        numf_constant_identity(num_payload(&source), &identity) &&
        identity == (operation == 2 ? NUMF_CONST_INV_SQRT_2PI : NUMF_CONST_NEG_LOG_SQRT_2PI)) {
        *handled = true;
        return num_float_publish(numf_small(0, precision));
    }
    if (operation >= 2 && backend->kind == NUMBER_FLOAT) {
        numr_t real = num_real_borrow(source);
        if (!numr_is_named(&real)) {
            numf_constant_t peak_id = operation == 2 ? NUMF_CONST_INV_SQRT_2PI : NUMF_CONST_NEG_LOG_SQRT_2PI;
            const numf_t *peak = numf_constant_borrow(peak_id, precision + 32);
            numf_t *rounded = peak ? numf_with_precision(peak, precision) : NULL;
            const numf_t *point = numr_ordinary_float_borrow(&real);
            bool endpoint = rounded && point && !numf_order(point, rounded);
            numf_free(rounded);
            if (endpoint) {
                *handled = true;
                return num_float_publish(numf_small(0, precision));
            }
        }
    }
    return (number_t){0};
}

/* Keep Cartesian construction, identities and refinement frames out of successful short calls. */
static __attribute__((noinline)) number_t normal_general(number_t source, unsigned operation,
                                                         const number_backend_t *backend)
{
    static const num_limit_family_t limit_families[] = {
        [0] = NUM_LIMIT_NORMAL_PDF,
        [1] = NUM_LIMIT_NORMAL_LOGPDF,
        [2] = NUM_LIMIT_NORMAL_PDFINV,
        [3] = NUM_LIMIT_NORMAL_LOGPDFINV,
    };
    size_t precision = num_get_effective_prec_bits(source);
    number_t limit = {0};
    int limited = num_special_limit(source, limit_families[operation], precision, &limit);
    if (limited)
        return limited > 0 ? limit : (number_t){0};
    normal_request_t request = {.precision = precision, .operation = operation};
    bool handled = false;
    if (backend->kind == NUMBER_COMPLEX) {
        if (numc_is_real(num_payload(&source))) {
            number_t component = num_real_part(source);
            if (!num_is_valid(component))
                return (number_t){0};
            number_t result = normal_identity(component, operation, request.precision, &handled);
            num_destroy(&component);
            if (handled) {
                number_t complete = num_is_valid(result) ? num_create_from_parts(result, NUM_ZERO) :
                                                            (number_t){0};
                num_destroy(&result);
                return complete;
            }
        }
        return normal_complex(source, operation, request.precision);
    }
    request.source = num_real_borrow(source);
    number_t result = normal_identity(source, operation, request.precision, &handled);
    if (handled)
        return result;
    errno = 0;
    numf_t *real = numf_workspace_run(normal_real_workspace, &request);
    return num_float_publish(real);
}

#if !defined(MARS_NUMBER_NORMAL_ENTRY_NATIVE)
static number_t normal_family(const number_t *source, unsigned operation)
{
    const number_backend_t *backend = num_backend_of(source);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (backend->kind == NUMBER_FLOAT)
        return num_float_normal(*source, operation);
    return normal_general(*source, operation, backend);
}

/* Evaluate the entire Gaussian density while retaining original source components. */
number_t num_normal_pdf(const number_t number)
{
    return normal_family(&number, 0);
}

/* Evaluate the analytic quadratic log density without constructing an exponential. */
number_t num_normal_logpdf(const number_t number)
{
    return normal_family(&number, 1);
}

/* Select the non-negative real density inverse or its principal complex continuation. */
number_t num_normal_pdfinv(number_t target)
{
    return normal_family(&target, 2);
}

/* Select the non-negative real log-density inverse or its principal complex continuation. */
number_t num_normal_logpdfinv(number_t target)
{
    return normal_family(&target, 3);
}
#endif

typedef struct {
    numr_t source[2];
    size_t precision;
    bool cartesian;
} cdf_request_t;

static int rounded_component(const numf_t *work, bool exact, __int128 error,
                              size_t precision, numf_t **rounded)
{
    if (exact || error == INT64_MIN) {
        *rounded = numf_with_precision(work, precision);
        return *rounded ? 1 : -1;
    }
    __int128 top = numf_top(work), allowance = error - top + numf_precision(work);
    return top == INT64_MIN || allowance > UINT_MAX ? 0 :
        numf_round_relative(work, allowance < 0 ? 0 : (unsigned)allowance, precision, rounded);
}

static void *cdf_workspace(void *context)
{
    const cdf_request_t *request = context;
    unsigned count = request->cartesian ? 2 : 1;
    for (size_t extra = 96; extra <= 32768; extra *= 2) {
        if (request->precision > 65504 - extra)
            break;
        size_t working = request->precision + extra, capture = working + 32;
        const numf_t *constant = numf_constant_borrow(NUMF_CONST_SQRT_HALF, capture);
        numf_t *captured[2] = {0}, *argument[2] = {0}, *work[2] = {0}, *rounded[2] = {0};
        const numf_t *original[2] = {0};
        bool ok = constant != NULL;
        for (unsigned k = 0; k < count && ok; ++k) {
            original[k] = numr_float_operand(request->source + k, capture, captured + k);
            argument[k] = original[k] ? numf_binary(original[k], constant, NUMF_MULTIPLY, working) : NULL;
            ok = argument[k] && numf_replace(argument + k, numf_take_scaled(argument + k, 0, true));
        }
        bool real_axis = !request->cartesian || (ok && numr_is_zero(request->source + 1));
        bool imaginary_axis = ok && numr_is_zero(request->source);
        if (ok && !real_axis && (numf_top(argument[0]) > 8 || numf_top(argument[1]) > 8)) {
            errno = ERANGE;
            numf_clear(captured, 2);
            numf_clear(argument, 2);
            return NULL;
        }
        __int128 error = 0, component_errors[2] = {0};
        bool separate_errors = false;
        if (ok && real_axis) {
            size_t short_bits = request->precision + 32 + (extra - 96) / 2;
            if (short_bits < 107)
                short_bits = 107;
            int short_status = numf_error_short(argument[0], true, short_bits, work);
            if (short_status < 0) {
                numf_clear(captured, 2);
                numf_clear(argument, 2);
                return NULL;
            }
            if (short_status > 0) {
                __int128 capture_error = numf_top(argument[0]) - working + 1;
                __int128 rounding_error = numf_top(work[0]) - short_bits;
                error = (capture_error > rounding_error ? capture_error : rounding_error) + 1;
            } else
                work[0] = numf_error_work(argument[0], true, working, request->precision, &error);
            if (request->cartesian)
                work[1] = numf_scaled(original[1], 0, false, working);
            ok = work[0] && (!request->cartesian || work[1]);
        } else if (ok) {
            int axis_status = imaginary_axis ?
                numf_normal_imaginary_work(original[1], working, work + 1, &error) : 0;
            if (!imaginary_axis) {
                axis_status = numc_normal_axis_work(original[0], original[1], argument[0], constant,
                    working, request->precision, work, component_errors);
                separate_errors = axis_status > 0;
            }
            if (axis_status > 0) {
                if (imaginary_axis)
                    work[0] = numf_small(1, working);
                ok = work[0] && work[1];
            } else
                ok = !axis_status && numc_error_work_parts(argument[0], argument[1], true, working, work, &error);
        }
        numf_clear(captured, 2);
        numf_clear(argument, 2);
        for (unsigned k = 0; k < count && ok; ++k)
            ok = numf_replace(work + k, numf_take_scaled(work + k, -1, false)) != 0;
        if (ok && imaginary_axis) {
            numf_t *half = numf_small(1, working);
            ok = half && numf_replace(&half, numf_take_scaled(&half, -1, false));
            if (ok)
                ok = numf_replace(work, half);
            else
                numf_free(half);
        }
        if (error != INT64_MIN)
            --error;
        if (separate_errors)
            for (unsigned k = 0; k < 2; ++k)
                if (component_errors[k] != INT64_MIN)
                    --component_errors[k];
        if (!ok) {
            numf_clear(work, 2);
            return NULL;
        }
        int status = 1;
        for (unsigned k = 0; k < count && status > 0; ++k)
            status = rounded_component(work[k], k ? real_axis : imaginary_axis,
                                         separate_errors ? component_errors[k] : error,
                                         request->precision, rounded + k);
        numf_clear(work, 2);
        if (status > 0 && request->cartesian) {
            numc_t *result = numc_capture_floats(rounded[0], rounded[1]);
            numf_clear(rounded, 2);
            return result;
        }
        if (status > 0) {
            if (!numf_escape(rounded)) {
                numf_clear(rounded, 2);
                return NULL;
            }
            return rounded[0];
        }
        numf_clear(rounded, 2);
        if (status < 0)
            return NULL;
    }
    errno = ERANGE;
    return NULL;
}

/* Preserve source ownership and apply the analytic transformation before the family's final rounding. */
static __attribute__((noinline)) number_t cdf_general(number_t source, const number_backend_t *backend)
{
    cdf_request_t request = {.precision = num_get_effective_prec_bits(source),
                              .cartesian = backend->kind == NUMBER_COMPLEX};
    if (request.cartesian) {
        const numc_t *value = num_payload(&source);
        request.source[0] = *numc_component(value, NUMC_REAL);
        request.source[1] = *numc_component(value, NUMC_IMAGINARY);
        return num_complex_publish(numf_workspace_run(cdf_workspace, &request));
    }
    request.source[0] = num_real_borrow(source);
    return num_float_publish(numf_workspace_run(cdf_workspace, &request));
}

/* Resolve mathematical limits and original-source refinement after concrete bounded work declines. */
number_t num_normal_fallback(number_t source, unsigned operation)
{
    const number_backend_t *backend = num_backend_of(&source);
    if (operation != 4)
        return normal_general(source, operation, backend);
    if (backend->kind == NUMBER_FLOAT || backend->kind == NUMBER_COMPLEX) {
        number_t limit = {0};
        int limited = num_special_limit(source, NUM_LIMIT_NORMAL_CDF,
                                         num_get_effective_prec_bits(source), &limit);
        if (limited)
            return limited > 0 ? limit : (number_t){0};
    }
    return cdf_general(source, backend);
}

/* Validate once and return through the concrete Gaussian entry without a disposable public handle. */
#if !defined(MARS_NUMBER_NORMAL_ENTRY_NATIVE)
number_t num_normal_cdf(number_t source)
{
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    return backend->kind == NUMBER_FLOAT ? num_float_normal(source, 4) : num_normal_fallback(source, 4);
}
#endif
