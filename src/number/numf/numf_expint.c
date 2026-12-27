/**
 * @file numf_expint.c
 * @brief Shared native real Ei/E1 work and original-source owning refinement.
 *
 * The recurrence uses the integer kernels and the source's canonical mantissa. Terms have one
 * shared binary scale; no numerical owners are constructed inside the recurrence. A geometric
 * omitted-tail bound and conservative exponential majorant cover recurrence, capture and summation
 * losses. Growing native Euler and logarithm work finish the principal value. Ei and E1 share source
 * recapture, algorithm planning and final endpoint refinement; short E1 work has its own bounded grid.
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
#define MARS_NUMF_EXPINT_INTERNAL_ACCESS
#include "numf_expint.h"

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

static numf_t *fixed_series(const numf_view_t *input, size_t precision, unsigned radius, size_t *iterations)
{
    size_t capacity = (precision + 2 * radius + 95) / 64;
    uint64_t digits[7 * capacity + 2];
    uint64_t *term = digits, *next = term + capacity, *contribution = next + capacity;
    uint64_t *sum = contribution + capacity, *joined = sum + capacity + 1;
    uint64_t *product = joined + capacity + 1;
    number_integer_view_t original = {.words = input->words, .count = input->count};
    __int128 shift = (__int128)input->scale + precision;
    if (shift > SIZE_MAX || -shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t used = shift < 0 ? num_integer_shift_right_words(term, &original, (size_t)-shift, NULL, NULL) :
                             num_integer_shift_left_words(term, &original, (size_t)shift);
    if (used == SIZE_MAX)
        return NULL;
    memcpy(sum, term, used * sizeof(*sum));
    size_t sum_count = used;
    bool sum_negative = input->negative;
    for (size_t index = 2; index <= 100000; ++index) {
        const uint64_t *multiplied_words = term;
        size_t multiplied = used;
        if (input->count != 1 || input->words[0] != 1) {
            multiplied = num_integer_product_span(product, term, used, input->words, input->count);
            if (multiplied == SIZE_MAX)
                return NULL;
            multiplied_words = product;
        }
        const uint64_t *scaled = multiplied_words;
        used = multiplied;
        if (input->scale) {
            number_integer_view_t complete = {.words = multiplied_words, .count = multiplied};
            used = input->scale < 0 ?
                num_integer_shift_right_words(next, &complete, (size_t)-input->scale, NULL, NULL) :
                num_integer_shift_left_words(next, &complete, (size_t)input->scale);
            if (used == SIZE_MAX)
                return NULL;
            scaled = next;
        }
        num_integer_divide_word_span(term, scaled, used, index);
        used = significant(term, used);
        num_integer_divide_word_span(contribution, term, used, index);
        size_t contribution_count = significant(contribution, used);
        number_integer_view_t left = {.words = sum, .count = sum_count, .negative = sum_negative};
        number_integer_view_t right = {.words = contribution, .count = contribution_count,
                                       .negative = input->negative && (index & 1)};
        sum_count = num_integer_sum_words(joined, &left, &right, false, &sum_negative);
        if (sum_count == SIZE_MAX)
            return NULL;
        uint64_t *swap = sum;
        sum = joined;
        joined = swap;
        if (!used && index >= 2 * radius) {
            *iterations = index;
            return numf_from_words(sum, sum_count, -(int64_t)precision, sum_negative, precision);
        }
    }
    errno = ERANGE;
    return NULL;
}

int numf_expint_series_work(const numf_t *source, size_t working, numf_t **result, __int128 *error)
{
    if (!source || !result || !error || working < 32 || working > 65504) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t input;
    if (!numf_borrow(source, &input))
        return -1;
    __int128 top = numf_top(source);
    if (!input.count) {
        errno = ERANGE;
        return -1;
    }
    if (top > 12)
        return 0;
    unsigned radius = top > 0 ? 1u << (unsigned)top : 1;
    size_t precision = working + 32, count = 0;
    numf_t *sum = fixed_series(&input, precision, radius, &count);
    numf_t *absolute = sum ? numf_scaled(source, 0, input.negative, precision) : NULL;
    numf_t *logarithm = absolute ? numf_eval_work(NUMF_LOG, absolute, precision) : NULL;
    const numf_t *euler = logarithm ? numf_constant_borrow(NUMF_CONST_EULER_MASCHERONI, precision) : NULL;
    numf_t *next = NULL, *answer = NULL;
    int status = -1;
    if (!sum || !absolute || !logarithm || !euler)
        goto finish;
    /* e^R < 2^(2R). Recurrence errors grow linearly in the step count; a quadratic
     * count allowance contains the sum of term, capture and rounding contributions.
     * Native logarithm work receives its separate conservative polynomial-ulp allowance. */
    __int128 series_error = 2 * radius + 2 * length(count + 1) + 12 - (__int128)precision;
    __int128 logarithm_error = numf_top(logarithm) - precision + 24 + 2 * length(precision);
    __int128 addition_error = larger(numf_top(sum), larger(numf_top(logarithm), 0)) - precision + 4;
    next = numf_binary(sum, euler, NUMF_ADD, precision);
    answer = next ? numf_binary(next, logarithm, NUMF_ADD, precision) : NULL;
    if (!answer)
        goto finish;
    *error = larger(series_error, larger(logarithm_error, addition_error)) + 3;
    *result = answer;
    answer = NULL;
    status = 1;
finish:
    numf_free(sum);
    numf_free(absolute);
    numf_free(logarithm);
    numf_free(next);
    numf_free(answer);
    return status;
}

typedef struct {
    const numr_t *source;
    size_t precision;
    bool complement;
} request_t;

static void *expint_evaluate(void *context)
{
    request_t *request = context;
    if (request->complement) {
        numf_t *short_value = NULL;
        int status = numf_expint_e1_short(request->source, request->precision, &short_value);
        if (status < 0)
            return NULL;
        if (status > 0) {
            if (!numf_escape(&short_value)) {
                numf_free(short_value);
                return NULL;
            }
            return short_value;
        }
    }
    size_t extra = 64;
    bool asymptotic = true;
    while (extra <= 32768) {
        if (request->precision > 65504 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = request->precision + extra;
        numf_t *owned = NULL, *work = NULL, *rounded = NULL;
        const numf_t *input = numr_float_operand(request->source, working + 32, &owned);
        if (input && request->complement) {
            numf_t *opposite = numf_scaled(input, 0, true, working + 32);
            numf_free(owned);
            owned = opposite;
            input = opposite;
        }
        __int128 error = 0;
        int status = input ? numf_expint_unit_work(input, working, &work, &error) : -1;
        if (!status && asymptotic)
            status = numf_expint_asympt_work(input, working, &work, &error);
        if (!status)
            asymptotic = false;
        if (!status) {
            numf_view_t view;
            if (!numf_borrow(input, &view)) {
                numf_free(owned);
                return NULL;
            }
            __int128 source_top = numf_top(input);
            if (source_top >= 3 && source_top <= 12) {
                size_t radius = (size_t)1 << (unsigned)source_top;
                size_t planned = (view.negative ? 4 : 2) * radius + 64;
                if (extra < planned) {
                    numf_free(owned);
                    extra = planned;
                    continue;
                }
            }
            status = numf_expint_series_work(input, working, &work, &error);
        }
        numf_free(owned);
        if (status <= 0) {
            numf_free(work);
            if (!status)
                errno = ERANGE;
            return NULL;
        }
        if (request->complement) {
            work = numf_scaled_take(work, 0, true);
            if (!work)
                return NULL;
        }
        __int128 top = numf_top(work), allowance = error - top + numf_precision(work);
        status = top == INT64_MIN || allowance > UINT_MAX ? 0 :
            numf_round_relative(work, allowance < 0 ? 0 : (unsigned)allowance, request->precision, &rounded);
        numf_free(work);
        if (status > 0) {
            if (!numf_escape(&rounded)) {
                numf_free(rounded);
                return NULL;
            }
            return rounded;
        }
        numf_free(rounded);
        if (status < 0)
            return NULL;
        extra *= 2;
    }
    errno = ERANGE;
    return NULL;
}

/* Select internal work without exposing concrete algorithm declarations across the module boundary. */
int numf_expint_work(const numf_t *source, size_t working, numf_t **result, __int128 *error)
{
    int status = numf_expint_unit_work(source, working, result, error);
    if (!status)
        status = numf_expint_asympt_work(source, working, result, error);
    return status ? status : numf_expint_series_work(source, working, result, error);
}

static numf_t *expint_capture(const numr_t *source, size_t precision, bool complement)
{
    if (!source || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    request_t request = {.source = source, .precision = precision, .complement = complement};
    return numf_workspace_run(expint_evaluate, &request);
}

/* Only the final Ei owner escapes; exact and named sources regenerate on each guarded attempt. */
numf_t *numf_expint(const numr_t *source, size_t precision)
{
    return expint_capture(source, precision, false);
}

/* Exact argument and result sign reversals share the same original-source refinement for real E1. */
numf_t *numf_expint_e1(const numr_t *source, size_t precision)
{
    return expint_capture(source, precision, true);
}
