/**
 * @file numf_expint_asympt.c
 * @brief Native real Ei asymptotics with an explicit principal-value remainder bound.
 *
 * For positive x the remainder after N terms is exp(x)/x^N times the principal-value
 * integral of exp(-t)t^N/(x-t). Outside [x/2,3x/2], its absolute integral is at most 2*N!/x.
 * Pairing the middle interval around x bounds it by x*sup|f'|, with sup|f'|<=2*N!.
 * Relative to exp(x)/x the complete bound is therefore (2*x*x+2)*N!/x^N.
 * Negative x has the sharper alternating Laplace-integral bound N!/|x|^N.
 * A fixed integer grid adds explicit recurrence/source and native exponential allowances.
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

int numf_expint_asympt_work(const numf_t *source, size_t working, numf_t **result, __int128 *error)
{
    if (!source || !result || !error || working < 32 || working > 65504) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t input;
    __int128 top = numf_top(source);
    if (!numf_borrow(source, &input))
        return -1;
    if (top < 7 || top > 20 || working > ((size_t)1 << ((unsigned)top + 1)))
        return 0;
    size_t precision = working + 32, capacity = (precision + 127) / 64;
    uint64_t digits[6 * capacity];
    uint64_t *term = digits, *sum = term + capacity, *product = sum + capacity;
    uint64_t *next = product + 2 * capacity, *factor = next + capacity;
    memset(term, 0, 2 * capacity * sizeof(*term));
    term[precision / 64] = UINT64_C(1) << (precision % 64);
    memcpy(sum, term, capacity * sizeof(*sum));
    size_t used = precision / 64 + 1, factor_count = 0, index = 0;
    numf_t *absolute = NULL, *unit = NULL, *inverse = NULL;
    numf_t *series = NULL, *exponential = NULL, *prefactor = NULL, *answer = NULL;
    int status = -1;
    uint64_t one = 1;
    if (input.count > 1) {
        absolute = numf_scaled(source, 0, input.negative, precision);
        unit = absolute ? numf_from_words(&one, 1, 0, false, precision) : NULL;
        inverse = absolute && unit ? numf_binary(unit, absolute, NUMF_DIVIDE, precision) : NULL;
        numf_view_t reciprocal;
        if (!inverse || !numf_borrow(inverse, &reciprocal))
            goto finish;
        number_integer_view_t view = {.words = reciprocal.words, .count = reciprocal.count};
        __int128 shift = (__int128)reciprocal.scale + precision;
        factor_count = shift < 0 ?
            num_integer_shift_right_words(factor, &view, (size_t)-shift, NULL, NULL) :
            num_integer_shift_left_words(factor, &view, (size_t)shift);
        if (factor_count == SIZE_MAX)
            goto finish;
    }
    uint64_t whole[2] = {0};
    number_integer_view_t magnitude = {.words = input.words, .count = input.count};
    size_t whole_count = input.scale < 0 ?
        num_integer_shift_right_words(whole, &magnitude, (size_t)-input.scale, NULL, NULL) :
        num_integer_shift_left_words(whole, &magnitude, (size_t)input.scale);
    if (whole_count == SIZE_MAX)
        goto finish;
    /* One below the captured floor also stays below an exact/named source that
     * rounded upwards across an integer during its guarded capture. */
    size_t limit = (size_t)whole[0] - 1;
    for (index = 1; index <= limit; ++index) {
        uint64_t multiplier = index;
        size_t multiplied = num_integer_product_span(product, term, used, &multiplier, 1);
        if (multiplied == SIZE_MAX)
            goto finish;
        if (input.count == 1) {
            number_integer_view_t complete = {.words = product, .count = multiplied};
            size_t shifted = input.scale < 0 ?
                num_integer_shift_left_words(next, &complete, (size_t)-input.scale) :
                num_integer_shift_right_words(next, &complete, (size_t)input.scale, NULL, NULL);
            if (shifted == SIZE_MAX)
                goto finish;
            num_integer_divide_word_span(term, next, shifted, input.words[0]);
            used = significant(term, shifted);
        } else {
            /* The multiplied term has at most one extra word; this prefix is copied
             * before the full reciprocal product reuses the complete product buffer. */
            memcpy(next, product, multiplied * sizeof(*next));
            size_t complete_count = num_integer_product_span(product, next, multiplied, factor, factor_count);
            if (complete_count == SIZE_MAX)
                goto finish;
            number_integer_view_t complete = {.words = product, .count = complete_count};
            used = num_integer_shift_right_words(term, &complete, precision, NULL, NULL);
            if (used == SIZE_MAX)
                goto finish;
        }
        __int128 term_top = used ? (__int128)(64 * (used - 1) + 64 - __builtin_clzll(term[used - 1])) -
                                   precision : INT64_MIN;
        if (!used || index == limit || term_top < -(__int128)working)
            break;
        memset(term + used, 0, (capacity - used) * sizeof(*term));
        if (num_integer_accumulate_words(sum, term, capacity, input.negative && (index & 1))) {
            errno = EOVERFLOW;
            goto finish;
        }
    }
    __int128 omitted = used ? (__int128)(64 * (used - 1) + 64 - __builtin_clzll(term[used - 1])) -
                              precision : INT64_MIN;
    if (!input.negative)
        omitted += 2 * top + 3;
    /* For n<=floor(|x|)-1, true recurrence ratios are below one. A fixed reciprocal
     * differs from1/|x| by less than three F-grid units, including source capture.
     * Each step therefore adds at most3*n+1 units. F>=64, n<2^20 keeps accumulated
     * amplification below two, so a term error is below8*(n+1)^2 units. Summation
     * contributes at most8*(N+1)^3 units. The positive principal-value remainder's
     * (2*x*x+2) multiplier and all endpoint conversions fit2^(2*top+20)*(N+1)^3.
     * This remains conservative for the exact one-word-division path. */
    __int128 grid_error = 2 * top + 3 * length(index + 1) + 20 - (__int128)precision;
    __int128 series_error = larger(omitted, grid_error) + 2;
    series = numf_from_words(sum, significant(sum, capacity), -(int64_t)precision, false, precision);
    exponential = series ? numf_eval_work(NUMF_EXP, source, precision) : NULL;
    prefactor = exponential ? numf_binary(exponential, source, NUMF_DIVIDE, precision) : NULL;
    answer = series && prefactor ? numf_binary(series, prefactor, NUMF_MULTIPLY, precision) : NULL;
    if (!answer)
        goto finish;
    __int128 elementary_error = numf_top(answer) - precision + 32 + 2 * length(precision) + top;
    *error = larger(numf_top(prefactor) + series_error + 2, elementary_error) + 3;
    *result = answer;
    answer = NULL;
    status = 1;
finish:
    numf_free(absolute);
    numf_free(unit);
    numf_free(inverse);
    numf_free(series);
    numf_free(exponential);
    numf_free(prefactor);
    numf_free(answer);
    return status;
}
