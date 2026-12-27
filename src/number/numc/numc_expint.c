/**
 * @file numc_expint.c
 * @brief Shared native complex Ei/E1 series and original-component refinement on signed integer grids.
 *
 * The principal logarithm supplies the cut while an entire Cartesian recurrence supplies the
 * analytic remainder. The real and imaginary parts keep distinct signs and numerical owners.
 * Four products use source canonical mantissas; shared integer multiplication, shifts, quotients
 * and signed sums avoid public temporaries. Original captures and an absolute majorant bound
 * cancellation; narrow transverse components may require wider work before final rounding.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"

typedef struct {
    uint64_t *words;
    size_t count;
    bool negative;
} grid_t;

static __int128 larger(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static unsigned length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static size_t significant(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

static bool import(grid_t *output, const numf_view_t *source, size_t fractional)
{
    number_integer_view_t view = {.words = source->words, .count = source->count};
    __int128 shift = (__int128)source->scale + fractional;
    if (shift > SIZE_MAX || -shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    output->count = shift < 0 ?
        num_integer_shift_right_words(output->words, &view, (size_t)-shift, NULL, NULL) :
        num_integer_shift_left_words(output->words, &view, (size_t)shift);
    output->negative = source->negative && output->count;
    return output->count != SIZE_MAX;
}

static bool product(grid_t *output, const grid_t *input, const numf_view_t *factor, uint64_t *scratch)
{
    if (!input->count || !factor->count) {
        output->count = 0;
        output->negative = false;
        return true;
    }
    size_t multiplied = input->count;
    const uint64_t *words = input->words;
    if (factor->count != 1 || factor->words[0] != 1) {
        multiplied = num_integer_product_span(scratch, input->words, input->count, factor->words, factor->count);
        if (multiplied == SIZE_MAX)
            return false;
        words = scratch;
    }
    number_integer_view_t view = {.words = words, .count = multiplied};
    if (!factor->scale) {
        memcpy(output->words, words, multiplied * sizeof(*words));
        output->count = multiplied;
    } else
        output->count = factor->scale < 0 ?
            num_integer_shift_right_words(output->words, &view, (size_t)-factor->scale, NULL, NULL) :
            num_integer_shift_left_words(output->words, &view, (size_t)factor->scale);
    output->negative = output->count && (input->negative != factor->negative);
    return output->count != SIZE_MAX;
}

static bool combine(grid_t *output, const grid_t *left, const grid_t *right, bool subtract)
{
    number_integer_view_t a = {.words = left->words, .count = left->count, .negative = left->negative};
    number_integer_view_t b = {.words = right->words, .count = right->count, .negative = right->negative};
    output->count = num_integer_sum_words(output->words, &a, &b, subtract, &output->negative);
    return output->count != SIZE_MAX;
}

static void divide(grid_t *output, const grid_t *input, size_t divisor)
{
    num_integer_divide_word_span(output->words, input->words, input->count, divisor);
    output->count = significant(output->words, input->count);
    output->negative = input->negative && output->count;
}

static bool series_parts(const numf_view_t input[2], size_t precision, unsigned radius,
                            numf_t **result, size_t *iterations)
{
    size_t capacity = (precision + 2 * radius + 95) / 64, span = capacity + 1;
    uint64_t digits[12 * capacity + 10];
    grid_t term[2] = {{.words = digits}, {.words = digits + span}};
    grid_t sum[2] = {{.words = digits + 2 * span}, {.words = digits + 3 * span}};
    grid_t temporary[2] = {{.words = digits + 4 * span}, {.words = digits + 5 * span}};
    grid_t next[2] = {{.words = digits + 6 * span}, {.words = digits + 7 * span}};
    grid_t joined[2] = {{.words = digits + 8 * span}, {.words = digits + 9 * span}};
    uint64_t *scratch = digits + 10 * span;
    for (unsigned component = 0; component < 2; ++component) {
        if (!import(term + component, input + component, precision))
            return false;
        sum[component].count = term[component].count;
        sum[component].negative = term[component].negative;
        memcpy(sum[component].words, term[component].words, term[component].count * sizeof(*digits));
    }
    for (size_t index = 2; index <= 100000; ++index) {
        if (!product(temporary, term, input, scratch) ||
            !product(temporary + 1, term + 1, input + 1, scratch) ||
            !combine(next, temporary, temporary + 1, true) ||
            !product(temporary, term, input + 1, scratch) ||
            !product(temporary + 1, term + 1, input, scratch) ||
            !combine(next + 1, temporary, temporary + 1, false))
            return false;
        for (unsigned component = 0; component < 2; ++component) {
            divide(next + component, next + component, index);
            divide(temporary + component, next + component, index);
            if (!combine(joined + component, sum + component, temporary + component, false))
                return false;
            grid_t swap = sum[component];
            sum[component] = joined[component];
            joined[component] = swap;
            swap = term[component];
            term[component] = next[component];
            next[component] = swap;
        }
        if (!term[0].count && !term[1].count && index >= 2 * radius) {
            numf_t *real = numf_from_words(sum[0].words, sum[0].count, -(int64_t)precision,
                                          sum[0].negative, precision);
            numf_t *imaginary = real ? numf_from_words(sum[1].words, sum[1].count, -(int64_t)precision,
                                                       sum[1].negative, precision) : NULL;
            if (!real || !imaginary) {
                numf_free(real);
                numf_free(imaginary);
                return false;
            }
            result[0] = real;
            result[1] = imaginary;
            *iterations = index;
            return true;
        }
    }
    errno = ERANGE;
    return false;
}

/* Both coordinate work owners and radii are assigned only after the complete pair succeeds. */
static int family_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                            numf_t **result, __int128 *errors, bool complement)
{
    if (!real || !imaginary || !result || !errors || working < 32 || working > 65504) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t inputs[2];
    if (!numf_borrow(real, inputs) || !numf_borrow(imaginary, inputs + 1))
        return -1;
    if (!inputs[1].count)
        return 0;
    __int128 top = larger(numf_top(real), numf_top(imaginary));
    if (top > 9)
        return 0;
    unsigned radius = top > 0 ? 1u << ((unsigned)top + 1) : 2;
    if (complement) {
        inputs[0].negative = !inputs[0].negative;
        inputs[1].negative = !inputs[1].negative;
    }
    size_t precision = working + 32, iterations = 0;
    numf_t *sum[2] = {0}, *logarithm[2] = {0}, *answer[2] = {0}, *offset = NULL;
    int status = -1;
    const numf_t *euler = numf_constant_borrow(NUMF_CONST_EULER_MASCHERONI, precision);
    if (!euler || !series_parts(inputs, precision, radius, sum, &iterations) ||
        !numc_elementary_work_parts(real, imaginary, NUMF_LOG, precision, logarithm, logarithm + 1))
        goto finish;
    offset = numf_binary(sum[0], euler, NUMF_ADD, precision);
    answer[0] = offset ? numf_binary(offset, logarithm[0], NUMF_ADD, precision) : NULL;
    answer[1] = answer[0] ? numf_binary(sum[1], logarithm[1], NUMF_ADD, precision) : NULL;
    if (!answer[0] || !answer[1])
        goto finish;
    if (complement) {
        answer[0] = numf_scaled_take(answer[0], 0, true);
        answer[1] = answer[0] ? numf_scaled_take(answer[1], 0, true) : answer[1];
        if (!answer[0] || !answer[1])
            goto finish;
    }
    for (unsigned component = 0; component < 2; ++component) {
        __int128 recurrence_error = 2 * radius + 2 * length(iterations + 1) + 16 - (__int128)precision;
        __int128 logarithm_error = larger(0, numf_top(logarithm[component])) - precision +
                                    24 + 2 * length(precision);
        __int128 addition_error = larger(0, larger(numf_top(sum[component]), numf_top(logarithm[component]))) -
                                   precision + 4;
        errors[component] = larger(recurrence_error, larger(logarithm_error, addition_error)) + 3;
        result[component] = answer[component];
        answer[component] = NULL;
    }
    status = 1;
finish:
    numf_clear(sum, 2);
    numf_clear(logarithm, 2);
    numf_clear(answer, 2);
    numf_free(offset);
    return status;
}

typedef struct {
    const numr_t *real;
    const numr_t *imaginary;
    size_t precision;
    bool complement;
} request_t;

static int rounded(const numf_t *value, __int128 error, size_t precision, numf_t **result)
{
    __int128 top = numf_top(value), allowance = error - top + numf_precision(value);
    return top == INT64_MIN || allowance > UINT_MAX ? 0 :
        numf_round_relative(value, allowance < 0 ? 0 : (unsigned)allowance, precision, result);
}

static void *expint_evaluate(void *context)
{
    const request_t *request = context;
    size_t extra = 64;
    while (extra <= 32768) {
        if (request->precision > 65504 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = request->precision + extra;
        numf_t *owned[2] = {0}, *work[2] = {0}, *final[2] = {0};
        const numf_t *real = numr_float_operand(request->real, working + 32, owned);
        const numf_t *imaginary = real ? numr_float_operand(request->imaginary, working + 32, owned + 1) : NULL;
        numf_view_t r, i;
        bool axis = false;
        __int128 errors[2] = {0};
        int status = -1;
        if (real && imaginary && numf_borrow(real, &r) && numf_borrow(imaginary, &i)) {
            axis = !i.count;
            if (!axis) {
                __int128 a = numf_top(real), b = numf_top(imaginary);
                __int128 largest = a > b ? a : b;
                __int128 smallest = r.count && a < b ? a : b;
                size_t planned = 64;
                if (largest >= 3 && largest <= 9)
                    planned += (size_t)1 << ((unsigned)largest + 2);
                if (smallest < -16 && smallest >= -32000 && 64 - smallest > (__int128)planned)
                    planned = (size_t)(64 - smallest);
                if (extra < planned) {
                    numf_clear(owned, 2);
                    extra = planned;
                    continue;
                }
            }
            if (axis) {
                numf_t *opposite = request->complement ? numf_scaled(real, 0, true, working + 32) : NULL;
                const numf_t *argument = request->complement ? opposite : real;
                status = argument ? numf_expint_work(argument, working, work, errors) : -1;
                numf_free(opposite);
                if (status > 0 && request->complement) {
                    work[0] = numf_scaled_take(work[0], 0, true);
                    if (!work[0])
                        status = -1;
                }
                if (status > 0) {
                    bool negative = r.negative != i.negative;
                    if (request->complement)
                        negative = !negative;
                    work[1] = numf_from_words(NULL, 0, 0, negative, working + 32);
                    if (!work[1])
                        status = -1;
                }
            } else
                status = family_work_parts(real, imaginary, working, work, errors, request->complement);
        }
        numf_clear(owned, 2);
        if (status <= 0) {
            numf_clear(work, 2);
            if (!status)
                errno = ERANGE;
            return NULL;
        }
        status = rounded(work[0], errors[0], request->precision, final);
        if (status > 0) {
            if (axis) {
                final[1] = numf_with_precision(work[1], request->precision);
                status = final[1] ? 1 : -1;
            } else
                status = rounded(work[1], errors[1], request->precision, final + 1);
        }
        numf_clear(work, 2);
        if (status > 0) {
            numc_t *result = numc_capture_floats(final[0], final[1]);
            numf_clear(final, 2);
            return result;
        }
        numf_clear(final, 2);
        if (status < 0)
            return NULL;
        extra *= 2;
    }
    errno = ERANGE;
    return NULL;
}

static numc_t *expint_capture(const numr_t *real, const numr_t *imaginary, size_t precision, bool complement)
{
    if (!real || !imaginary || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    request_t request = {.real = real, .imaginary = imaginary, .precision = precision, .complement = complement};
    return numf_workspace_run(expint_evaluate, &request);
}

/* Share the analytic recurrence and absolute-coordinate bounds without changing Ei's principal log. */
int numc_expint_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                            numf_t **result, __int128 *errors)
{
    return family_work_parts(real, imaginary, working, result, errors, false);
}

/* E1 uses the opposite entire argument and a negated principal logarithm at the original argument. */
int numc_expint_e1_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                            numf_t **result, __int128 *errors)
{
    return family_work_parts(real, imaginary, working, result, errors, true);
}

/* Capture completed Ei components into ordinary Numr owners before their workspace expires. */
numc_t *numc_expint(const numr_t *real, const numr_t *imaginary, size_t precision)
{
    return expint_capture(real, imaginary, precision, false);
}

/* The original Numr sources and common endpoint refinement also own the E1 continuation. */
numc_t *numc_expint_e1(const numr_t *real, const numr_t *imaginary, size_t precision)
{
    return expint_capture(real, imaginary, precision, true);
}
