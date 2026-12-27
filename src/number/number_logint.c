/**
 * @file number_logint.c
 * @brief Owning native logarithmic integral with original-source real/complex logarithms and Ei enclosures.
 *
 * Every wider attempt regenerates log(x) from the original exact, named or stored finite source.
 * The rounded intermediate has another 32 significant bits beyond the raw Ei work budget; the Ei
 * source-capture radius includes this input uncertainty. Absolute final enclosures, rather than
 * agreement of successive midpoints, decide final rounding.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"

typedef struct {
    number_t source;
    size_t precision;
    bool complex_result;
} request_t;

/* The scalar log enclosure allows 2^(18+bit_length(q)) relative work ulps when log(x)
 * stays at least 2^-9 from zero and top(x)<=16. Another 24+bit_length(F) bits leave this
 * error below 1/16 of an F-ulp; rounding to F adds at most 1/2. Raw Ei's existing one-ulp
 * input-capture allowance therefore includes the complete logarithmic composition. */
static int logarithm_capture(number_t source, size_t precision, numf_t **result)
{
    unsigned length = 64u - (unsigned)__builtin_clzll(precision);
    size_t guard = 24 + length;
    if (precision > 65536 - guard) {
        errno = ERANGE;
        return -1;
    }
    size_t working = precision + guard;
    numr_t original = num_real_borrow(source);
    numf_t *owned = NULL, *work = NULL;
    const numf_t *input = num_math_operand(&original, NUMF_LOG, false, working, &owned);
    int status = -1;
    if (!input)
        goto finish;
    if (numf_top(input) > 16) {
        status = 0;
        goto finish;
    }
    work = numf_eval_work(NUMF_LOG, input, working);
    if (!work)
        goto finish;
    if (numf_top(work) < -8) {
        status = 0;
        goto finish;
    }
    *result = numf_with_precision(work, precision);
    status = *result ? 1 : -1;
finish:
    numf_free(owned);
    numf_free(work);
    return status;
}

static int rounded_component(const numf_t *value, __int128 error, size_t precision, numf_t **result)
{
    __int128 top = numf_top(value), allowance = error - top + numf_precision(value);
    return top == INT64_MIN || allowance > UINT_MAX ? 0 :
        numf_round_relative(value, allowance < 0 ? 0 : (unsigned)allowance, precision, result);
}

static void *evaluate(void *context)
{
    request_t *request = context;
    const number_backend_t *source_backend = num_backend_of(&request->source);
    bool real_source = source_backend->kind != NUMBER_COMPLEX && num_sign(request->source) > 0;
    const numc_t *source_pair = source_backend->kind == NUMBER_COMPLEX ? num_payload(&request->source) : NULL;
    if (real_source && request->precision <= 106) {
        numf_t *logarithm = NULL, *owned = NULL, *rounded = NULL;
        numr_t original = num_real_borrow(request->source);
        int status = numf_log_short_capture(&original, &logarithm);
        if (!status)
            status = logarithm_capture(request->source, 128, &logarithm);
        if (status > 0) {
            numr_t scalar = num_real_borrow(request->source);
            const numf_t *source = numr_float_operand(&scalar, 160, &owned);
            status = source ? numf_logint_short_work(source, logarithm, request->precision, &rounded) : -1;
        }
        numf_free(logarithm);
        numf_free(owned);
        if (status > 0) {
            if (!numf_escape(&rounded)) {
                numf_free(rounded);
                return NULL;
            }
            return rounded;
        }
        if (status < 0)
            return NULL;
    }
    size_t extra = 64;
    if (request->precision + extra < 32)
        extra = 32 - request->precision;
    while (extra <= 32768) {
        if (request->precision > 65504 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = request->precision + extra;
        numf_t *short_log = NULL;
        int log_status = real_source ? logarithm_capture(request->source, working + 32, &short_log) : 0;
        if (log_status < 0)
            return NULL;
        /* A known Cartesian source retains a private Numc logarithm owner until work is complete. */
        numc_t *pair_owner = source_pair ? numc_elementary(source_pair, NUMF_LOG, working + 32) : NULL;
        number_t logarithm = !log_status && !source_pair ?
            num_unary_math_work(request->source, NUMF_LOG, working + 32) : (number_t){0};
        const number_backend_t *backend = log_status || source_pair ? NULL : num_backend_of(&logarithm);
        bool cartesian = source_pair || (backend && backend->kind == NUMBER_COMPLEX), axis = false;
        numr_t scalar = backend && !cartesian ? num_real_borrow(logarithm) : (numr_t){0};
        const numc_t *pair = source_pair ? pair_owner : cartesian ? num_payload(&logarithm) : NULL;
        const numr_t *real = pair ? numc_component(pair, NUMC_REAL) : &scalar;
        const numr_t *imaginary = pair ? numc_component(pair, NUMC_IMAGINARY) : NULL;
        numf_t *owned[2] = {0}, *work[2] = {0}, *rounded[2] = {0};
        const numf_t *a = short_log ? short_log : (pair || backend) ? numr_float_operand(real, working + 32, owned) : NULL;
        const numf_t *b = a && cartesian ? numr_float_operand(imaginary, working + 32, owned + 1) : NULL;
        numf_view_t r, i;
        __int128 errors[2] = {0};
        int status = -1;
        if (a && (!cartesian || b)) {
            if (cartesian) {
                if (!numf_borrow(a, &r) || !numf_borrow(b, &i))
                    goto cleanup;
                axis = !i.count;
            }
            if (!cartesian || axis) {
                status = numf_expint_work(a, working, work, errors);
                if (status > 0 && cartesian) {
                    work[1] = numf_from_words(NULL, 0, 0, r.negative != i.negative, working + 32);
                    if (!work[1])
                        status = -1;
                }
            } else
                status = numc_expint_work_parts(a, b, working, work, errors);
        }
cleanup:
        numf_clear(owned, 2);
        numf_free(short_log);
        numc_free(pair_owner);
        num_destroy(&logarithm);
        if (status <= 0) {
            numf_clear(work, 2);
            if (!status)
                errno = ERANGE;
            return NULL;
        }
        __int128 top = numf_top(work[0]), error = errors[0];
        status = rounded_component(work[0], errors[0], request->precision, rounded);
        if (status > 0 && cartesian) {
            if (axis) {
                rounded[1] = numf_with_precision(work[1], request->precision);
                status = rounded[1] ? 1 : -1;
            } else {
                __int128 imaginary_need = errors[1] - numf_top(work[1]);
                if (imaginary_need > error - top) {
                    error = errors[1];
                    top = numf_top(work[1]);
                }
                status = rounded_component(work[1], errors[1], request->precision, rounded + 1);
            }
        }
        numf_clear(work, 2);
        if (status > 0) {
            request->complex_result = cartesian;
            if (cartesian) {
                numc_t *result = numc_capture_floats(rounded[0], rounded[1]);
                numf_clear(rounded, 2);
                return result;
            }
            if (!numf_escape(rounded)) {
                numf_clear(rounded, 2);
                return NULL;
            }
            return rounded[0];
        }
        numf_clear(rounded, 2);
        if (status < 0)
            return NULL;
        size_t next = extra * 2;
        __int128 needed = error - top + request->precision + 32;
        if (top != INT64_MIN && needed > 0 && needed <= 32768 &&
            extra + (size_t)needed > next)
            next = extra + (size_t)needed;
        extra = next;
    }
    errno = ERANGE;
    return NULL;
}

/* Regenerate original-source logarithms and certify both final components before publishing one owner. */
number_t num_Li(number_t source)
{
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t precision = num_get_effective_prec_bits(source);
    number_t limit = {0};
    int limited = num_special_limit(source, NUM_LIMIT_LI, precision, &limit);
    if (limited)
        return limited > 0 ? limit : (number_t){0};
    request_t request = {.source = source, .precision = precision};
    void *result = numf_workspace_run(evaluate, &request);
    return request.complex_result ? num_complex_publish(result) : num_float_publish(result);
}
