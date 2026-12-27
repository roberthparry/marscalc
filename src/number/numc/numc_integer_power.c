/**
 * @file numc_integer_power.c
 * @brief Enclosed Cartesian integer powers without intermediate public numerical owners.
 *
 * Ordinary finite components share the native factored-square and Cartesian product kernels.
 * Binary powering starts with the first square, avoiding a multiplication by one. An explicit
 * absolute error majorant covers intermediate rounding and cancellation in either coordinate;
 * only agreeing enclosure endpoints determine the final result. Exact, named and axial inputs
 * retain their original public family paths. A persistent parent captures accepted temporary work.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_REAL_INTERNAL_ACCESS
#include "number_real.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numf_t *source[2];
    unsigned long exponent;
    size_t precision;
    int status;
} power_request_t;

/* Complete the replacement before releasing either coordinate; a NULL factor selects a square. */
static bool multiply_take(numf_t *value[2], const numf_t *const factor[2], size_t working)
{
    const numf_t *left[2] = {value[0], value[1]};
    numf_t *next[2] = {0};
    if (!numc_product_work_parts(left, factor ? factor : left, working, next))
        return false;
    numf_clear(value, 2);
    value[0] = next[0]; value[1] = next[1];
    return true;
}

/* Each product has L1 error below 128*u*|a|1*|b|1, including the factored square and
 * three-product identities. Binary powering weights at most n-1 such errors. For n<=64
 * and w>=30, (1+128*2^-w)^(n-1)-1 <256*n*2^-w. Since |z|1<2^(top+1),
 * 2^(n*(top+1)-w+ceil(log2(n))+10) conservatively bounds both coordinate errors.
 * This absolute bound remains valid when one coordinate suffers severe cancellation. */
static int power_parts(const power_request_t *request, size_t working, numf_t *rounded[2])
{
    numf_t *value[2] = {0};
    if (!numc_product_work_parts(request->source, request->source, working, value))
        return -1;
    unsigned top_bit = sizeof(request->exponent) * CHAR_BIT - 1 - (unsigned)__builtin_clzl(request->exponent);
    int status = -1;
    for (int bit = (int)top_bit - 1; bit >= 0; --bit) {
        if ((unsigned)bit + 1 < top_bit && !multiply_take(value, NULL, working))
            goto finish;
        if (((request->exponent >> bit) & 1u) && !multiply_take(value, request->source, working))
            goto finish;
    }
    __int128 real_top = numf_top(request->source[0]), imaginary_top = numf_top(request->source[1]);
    __int128 source_top = real_top > imaginary_top ? real_top : imaginary_top;
    unsigned order_bits = sizeof(request->exponent) * CHAR_BIT - (unsigned)__builtin_clzl(request->exponent - 1);
    __int128 error = (__int128)request->exponent * (source_top + 1) - working + order_bits + 10;
    if (error < INT64_MIN || error > INT64_MAX) {
        status = 0;
        goto finish;
    }
    status = 1;
    for (unsigned part = 0; part < 2 && status > 0; ++part)
        status = numf_round_absolute(value[part], error, request->precision, rounded + part);
finish:
    numf_clear(value, 2);
    if (status < 1)
        numf_clear(rounded, 2);
    return status;
}

/* The final complex parent embeds copies of both accepted components before the region expires. */
static void *power_workspace(void *context)
{
    power_request_t *request = context;
    unsigned order_bits = sizeof(request->exponent) * CHAR_BIT - (unsigned)__builtin_clzl(request->exponent - 1);
    size_t extra = 2 * request->exponent + order_bits + 24;
    request->status = 0;
    for (unsigned attempt = 0; attempt < 2 && extra <= 65504 && request->precision <= 65504 - extra; ++attempt) {
        numf_t *rounded[2] = {0};
        request->status = power_parts(request, request->precision + extra, rounded);
        if (request->status > 0) {
            numc_t *answer = numc_capture_floats(rounded[0], rounded[1]);
            numf_clear(rounded, 2);
            request->status = answer ? 1 : -1;
            return answer;
        }
        if (request->status < 0)
            break;
        extra += request->precision + 32;
    }
    return NULL;
}

/* Named and exact components retain their own regeneration and exact-result rules. */
int numc_integer_power_bounded(const numc_t *value, unsigned long exponent, size_t precision, numc_t **result)
{
    if (!value || !result || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (exponent < 2 || exponent > 64 || precision > 65504)
        return 0;
    power_request_t request = {.exponent = exponent, .precision = precision};
    for (unsigned part = 0; part < 2; ++part) {
        request.source[part] = numr_ordinary_float_borrow(numc_component(value, part));
        if (!request.source[part] || numf_classification(request.source[part]) != NUMF_CLASS_FINITE ||
            numf_is_zero(request.source[part]))
            return 0;
    }
    size_t capacity = 4096 + (precision + 255) / 8 * 32;
    numc_t *answer = numf_workspace_run_sized(power_workspace, &request, capacity);
    if (request.status > 0)
        *result = answer;
    return request.status;
}
