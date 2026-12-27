/**
 * @file numc_error.c
 * @brief Entire Cartesian error functions over native real components and bounded series work.
 *
 * Original numr components are captured afresh at each work budget. A complex Kummer series and
 * native exponential provide entire continuation without numerical reference engines. Component
 * error budgets are checked by integer endpoint rounding after original-source capture on every pass.
 * No complex owner or public numerical intermediate is constructed inside the series loop.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMC_ERROR_INTERNAL_ACCESS
#include "numc_error.h"

static size_t trim(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

static __int128 leading(const number_integer_view_t *value, size_t fractional)
{
    return value->count ? (__int128)(value->count - 1) * 64 + 64u -
        (unsigned)__builtin_clzll(value->words[value->count - 1]) - fractional : INT64_MIN;
}

static bool import(uint64_t *output, size_t capacity, const numf_t *value,
                     size_t fractional, number_integer_view_t *view)
{
    numf_view_t source;
    if (!numf_borrow(value, &source))
        return false;
    number_integer_view_t input = {.words = source.words, .count = source.count};
    __int128 shift = (__int128)source.scale + fractional;
    if (shift > SIZE_MAX || -shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    size_t count = shift < 0 ? num_integer_shift_right_words(output, &input, (size_t)-shift, NULL, NULL) :
                              num_integer_shift_left_words(output, &input, (size_t)shift);
    if (count == SIZE_MAX || count > capacity) {
        if (count != SIZE_MAX)
            errno = EOVERFLOW;
        return false;
    }
    *view = (number_integer_view_t){.words = output, .count = count, .negative = count && source.negative};
    return true;
}

static bool multiply(uint64_t *output, size_t capacity, const number_integer_view_t *left,
                       const number_integer_view_t *right, size_t fractional, uint64_t *product,
                       number_integer_view_t *view)
{
    size_t count = num_integer_product_span(product, left->words, left->count, right->words, right->count);
    if (count == SIZE_MAX)
        return false;
    number_integer_view_t full = {.words = product, .count = count};
    if (count > fractional / 64 && count - fractional / 64 > capacity) {
        errno = EOVERFLOW;
        return false;
    }
    count = num_integer_shift_right_words(output, &full, fractional, NULL, NULL);
    if (count == SIZE_MAX)
        return false;
    *view = (number_integer_view_t){.words = output, .count = count,
                                    .negative = count && left->negative != right->negative};
    return true;
}

static bool add(uint64_t *output, size_t capacity, const number_integer_view_t *left,
                  const number_integer_view_t *right, bool subtract, number_integer_view_t *view)
{
    if (left->count >= capacity || right->count >= capacity) {
        errno = EOVERFLOW;
        return false;
    }
    bool negative;
    size_t count = num_integer_sum_words(output, left, right, subtract, &negative);
    if (count == SIZE_MAX)
        return false;
    *view = (number_integer_view_t){.words = output, .count = count, .negative = negative};
    return true;
}

static bool cartesian_product(uint64_t *output, size_t capacity,
                               const number_integer_view_t left[2], const number_integer_view_t right[2],
                               size_t fractional, uint64_t *parts, uint64_t *product,
                               number_integer_view_t result[2])
{
    number_integer_view_t components[4];
    if (!multiply(parts, capacity, left, right, fractional, product, components) ||
        !multiply(parts + capacity, capacity, left + 1, right + 1, fractional, product, components + 1) ||
        !multiply(parts + 2 * capacity, capacity, left, right + 1, fractional, product, components + 2) ||
        !multiply(parts + 3 * capacity, capacity, left + 1, right, fractional, product, components + 3))
        return false;
    return add(output, capacity, components, components + 1, true, result) &&
           add(output + capacity, capacity, components + 2, components + 3, false, result + 1);
}

/* Every dropped product or quotient loses less than one grid unit; the enclosing family
 * propagates this through its existing absolute term-majorant and component-radius budget. */
static int fixed_kummer(const numf_t *const factor[2], const numf_t *threshold, size_t working,
                               numf_t **sum, size_t *terms, __int128 *peak)
{
    if (working < 32 || working > 768 || numf_top(threshold) > 7)
        return 0;
    size_t fractional = working + 16, capacity = 2 * (fractional / 64 + 1) + 2;
    uint64_t storage[16 * capacity];
    memset(storage, 0, sizeof(storage));
    uint64_t *factors = storage, *term_words = factors + 2 * capacity, *sum_words = term_words + 2 * capacity;
    uint64_t *next_words = sum_words + 2 * capacity, *joined_words = next_words + 2 * capacity;
    uint64_t *parts = joined_words + 2 * capacity, *product = parts + 4 * capacity;
    number_integer_view_t fixed_factor[2], term[2], total[2];
    uint64_t geometric[2] = {0};
    number_integer_view_t bounded;
    if (!import(factors, capacity, factor[0], fractional, fixed_factor) ||
        !import(factors + capacity, capacity, factor[1], fractional, fixed_factor + 1) ||
        !import(geometric, 2, threshold, 0, &bounded))
        return -1;
    uint64_t limit = bounded.count ? geometric[0] + 1 : 1;
    term_words[fractional / 64] = UINT64_C(1) << (fractional % 64);
    sum_words[fractional / 64] = UINT64_C(1) << (fractional % 64);
    term[0] = (number_integer_view_t){.words = term_words, .count = fractional / 64 + 1};
    term[1] = (number_integer_view_t){.words = term_words + capacity};
    total[0] = (number_integer_view_t){.words = sum_words, .count = fractional / 64 + 1};
    total[1] = (number_integer_view_t){.words = sum_words + capacity};
    __int128 largest = 1;
    for (size_t n = 1; n < 100000; ++n) {
        number_integer_view_t next[2], joined[2];
        if (!cartesian_product(next_words, capacity, term, fixed_factor, fractional, parts, product, next))
            return -1;
        for (unsigned component = 0; component < 2; ++component) {
            uint64_t *words = next_words + component * capacity;
            num_integer_divide_word_span(words, words, next[component].count, 2 * n + 1);
            next[component].count = trim(words, next[component].count);
            if (!next[component].count)
                next[component].negative = false;
            if (!add(joined_words + component * capacity, capacity, total + component,
                     next + component, false, joined + component))
                return -1;
        }
        __int128 a = leading(next, fractional), b = leading(next + 1, fractional);
        __int128 t = a > b ? a : b;
        if (t > largest)
            largest = t;
        a = leading(joined, fractional);
        b = leading(joined + 1, fractional);
        if (t + working + 16 < (a > b ? a : b) && 2 * n + 3 > limit) {
            numf_t *result[2] = {numf_from_words(joined[0].words, joined[0].count, -(int64_t)fractional,
                                                 joined[0].negative, working),
                                  numf_from_words(joined[1].words, joined[1].count, -(int64_t)fractional,
                                                 joined[1].negative, working)};
            if (!result[0] || !result[1]) {
                numf_clear(result, 2);
                return -1;
            }
            numf_clear(sum, 2);
            sum[0] = result[0];
            sum[1] = result[1];
            *terms = n;
            *peak = largest;
            return 1;
        }
        for (unsigned component = 0; component < 2; ++component) {
            uint64_t *words = term_words + component * capacity;
            memcpy(words, next[component].words, next[component].count * sizeof(*words));
            term[component] = next[component];
            term[component].words = words;
            words = sum_words + component * capacity;
            memcpy(words, joined[component].words, joined[component].count * sizeof(*words));
            total[component] = joined[component];
            total[component].words = words;
        }
    }
    errno = ERANGE;
    return -1;
}

typedef struct {
    const numr_t *real;
    const numr_t *imaginary;
    size_t precision;
    bool complement;
} complex_error_request_t;

static __int128 pair_top(numf_t *const pair[2])
{
    __int128 real = numf_top(pair[0]), imaginary = numf_top(pair[1]);
    return real > imaginary ? real : imaginary;
}

static bool product_replace(numf_t **target, const numf_t *const factor[2], size_t working)
{
    const numf_t *input[2] = {target[0], target[1]};
    numf_t *result[2] = {0};
    if (!numc_product_work_parts(input, factor, working, result))
        return false;
    numf_clear(target, 2);
    target[0] = result[0];
    target[1] = result[1];
    return true;
}

/* A resource bound uses exact stored integer bits; it never contributes numerical result digits. */
static bool coordinate_ceiling(const numf_t *source, unsigned maximum_bits, unsigned *ceiling)
{
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return false;
    if (!view.count) {
        *ceiling = 0;
        return true;
    }
    __int128 top = numf_top(source);
    if (top > maximum_bits) {
        errno = ERANGE;
        return false;
    }
    if (top <= 0) {
        *ceiling = 1;
        return true;
    }
    if (view.scale >= 0) {
        *ceiling = (unsigned)(view.words[0] << view.scale);
        return true;
    }
    size_t dropped = (size_t)-(__int128)view.scale, whole = dropped / 64;
    unsigned part = dropped % 64;
    uint64_t low = whole < view.count ? view.words[whole] : 0;
    uint64_t high = whole + 1 < view.count ? view.words[whole + 1] : 0;
    *ceiling = (unsigned)(low >> part | (part ? high << (64 - part) : 0)) + 1;
    return true;
}

typedef struct {
    numf_t *denominator;
    numf_t *numerator[2];
} error_block_t;

static void block_clear(error_block_t *block)
{
    numf_free(block->denominator);
    numf_clear(block->numerator, 2);
    *block = (error_block_t){0};
}

/* T/Q represents the local interval sum; its first power is one irrespective of its global index. */
static bool kummer_split(unsigned begin, unsigned count, numf_t *const powers[18][2],
                          size_t working, error_block_t *result)
{
    if (count == 2) {
        long first = 2 * (long)begin + 3, last = first + 2, denominator = first * last;
        result->denominator = numf_small(denominator, working);
        result->numerator[0] = numf_with_long(powers[0][0], last, NUMF_MULTIPLY, working);
        result->numerator[1] = numf_with_long(powers[0][1], last, NUMF_MULTIPLY, working);
        return result->denominator && result->numerator[0] && result->numerator[1] &&
               numf_replace(result->numerator,
                              numf_with_long(result->numerator[0], denominator, NUMF_ADD, working));
    }
    if (count == 1) {
        result->denominator = numf_small(2 * (long)begin + 3, working);
        result->numerator[0] = numf_small(2 * (long)begin + 3, working);
        result->numerator[1] = numf_small(0, working);
        return result->denominator && result->numerator[0] && result->numerator[1];
    }
    unsigned power = 31u - (unsigned)__builtin_clz(count - 1), left_count = 1u << power;
    error_block_t left = {0}, right = {0};
    numf_t *joined[2] = {0};
    bool ok = false;
    if (!kummer_split(begin, left_count, powers, working, &left) ||
        !kummer_split(begin + left_count, count - left_count, powers, working, &right))
        goto finish;
    const numf_t *factor[2] = {powers[power][0], powers[power][1]};
    const numf_t *numerator[2] = {right.numerator[0], right.numerator[1]};
    if (!numc_product_work_parts(factor, numerator, working, joined))
        goto finish;
    for (unsigned component = 0; component < 2; ++component) {
        numf_t *term = numf_binary(left.numerator[component], right.denominator, NUMF_MULTIPLY, working);
        bool added = term && numf_replace(joined + component,
            numf_binary(joined[component], term, NUMF_ADD, working));
        numf_free(term);
        if (!added)
            goto finish;
    }
    result->denominator = numf_binary(left.denominator, right.denominator, NUMF_MULTIPLY, working);
    if (!result->denominator)
        goto finish;
    result->numerator[0] = joined[0];
    result->numerator[1] = joined[1];
    joined[0] = joined[1] = NULL;
    ok = true;
finish:
    block_clear(&left);
    block_clear(&right);
    numf_clear(joined, 2);
    return ok;
}

/* Upward integer arithmetic bounds A^n/n! without logarithmic approximations. The mantissa
 * stays normalised after every step; its scale contributes only an exact binary exponent. */
static unsigned kummer_length(unsigned magnitude, size_t working)
{
    uint64_t mantissa = UINT64_C(1) << 63;
    int64_t scale = -63;
    for (unsigned count = 1; count < 100000; ++count) {
        __uint128_t product = (__uint128_t)mantissa * magnitude;
        __uint128_t next = product / count + (product % count != 0);
        unsigned width = next >> 64 ? 128u - (unsigned)__builtin_clzll((uint64_t)(next >> 64)) :
                                      64u - (unsigned)__builtin_clzll((uint64_t)next);
        if (width > 64) {
            unsigned dropped = width - 64;
            next = (next >> dropped) + ((next & (((__uint128_t)1 << dropped) - 1)) != 0);
            scale += dropped;
            if (next >> 64) {
                next = (next >> 1) + (next & 1);
                ++scale;
            }
        } else if (width < 64) {
            next <<= 64 - width;
            scale -= 64 - width;
        }
        mantissa = (uint64_t)next;
        if (count > 2 * magnitude && scale + 65 < -(__int128)working - 32)
            return count;
    }
    errno = ERANGE;
    return 0;
}

/* The odd denominator product exceeds2^N*N!, so A>=|X|_1/2 majorises every term by
 * A^N/N!. Once N>2*A, the remaining tail is below twice that value. */
static bool bounded_kummer_split(numf_t *const factor[2], size_t working, unsigned magnitude,
                                  numf_t **sum, size_t *terms)
{
    if (working > 65500) {
        errno = ERANGE;
        return false;
    }
    unsigned count = kummer_length(magnitude, working);
    if (!count)
        return false;
    numf_t *powers[18][2] = {{0}};
    unsigned length = 32u - (unsigned)__builtin_clz(count);
    powers[0][0] = numf_with_precision(factor[0], working);
    powers[0][1] = numf_with_precision(factor[1], working);
    bool ok = powers[0][0] && powers[0][1];
    for (unsigned index = 1; ok && index < length; ++index) {
        const numf_t *previous[2] = {powers[index - 1][0], powers[index - 1][1]};
        ok = numc_product_work_parts(previous, previous, working, powers[index]);
    }
    error_block_t result = {0};
    ok = ok && kummer_split(0, count, powers, working, &result);
    numf_t *rounded[2] = {0};
    for (unsigned component = 0; ok && component < 2; ++component) {
        rounded[component] = numf_binary(result.numerator[component], result.denominator, NUMF_DIVIDE, working);
        ok = rounded[component] != NULL;
    }
    block_clear(&result);
    for (unsigned index = 0; index < length; ++index)
        numf_clear(powers[index], 2);
    if (ok) {
        numf_clear(sum, 2);
        sum[0] = rounded[0];
        sum[1] = rounded[1];
        *terms = count;
    } else
        numf_clear(rounded, 2);
    return ok;
}

/* Share the unrounded entire work with enclosing mathematical families and independent probes. */
bool numc_error_work_parts(const numf_t *real, const numf_t *imaginary, bool complement,
                            size_t working, numf_t **result, __int128 *error)
{
    if (!real || !imaginary || !result || !error || working < 32 || !num_precision_valid(working)) {
        errno = EINVAL;
        return false;
    }
    if (complement) {
        int direct_tail = numc_error_tail_work(real, imaginary, working, result, error);
        if (direct_tail)
            return direct_tail > 0;
    }
    const numf_t *input[2] = {real, imaginary};
    numf_t *square[2] = {0}, *factor[2] = {0}, *term[2] = {0}, *sum[2] = {0}, *prefactor[2] = {0};
    numf_t *threshold = NULL;
    bool ok = false;
    if (!numc_product_work_parts(input, input, working, square))
        goto finish;
    numf_view_t square_real;
    if (!numf_borrow(square[0], &square_real))
        goto finish;
    __int128 square_top = pair_top(square);
    bool direct = square_real.count && square_real.negative && square_top > 1 &&
                  (square_top > 5 || numf_top(real) < numf_top(imaginary) - 3);
    for (unsigned component = 0; component < 2; ++component) {
        factor[component] = numf_scaled(square[component], direct ? 0 : 1, direct, working);
        term[component] = numf_small(component ? 0 : 1, working);
        sum[component] = numf_small(component ? 0 : 1, working);
        if (!factor[component] || !term[component] || !sum[component])
            goto finish;
    }
    numf_view_t square_imaginary;
    if (!numf_borrow(square[1], &square_imaginary))
        goto finish;
    numf_t *absolute[2] = {numf_scaled(square[0], 0, square_real.negative, working),
                           numf_scaled(square[1], 0, square_imaginary.negative, working)};
    threshold = absolute[0] && absolute[1] ? numf_binary(absolute[0], absolute[1], NUMF_ADD, working) : NULL;
    numf_clear(absolute, 2);
    if (!threshold || !numf_replace(&threshold, numf_scaled(threshold, 2, false, working)))
        goto finish;
    __int128 peak = 1;
    size_t terms = 0;
    const numf_t *step[2] = {factor[0], factor[1]};
    int fixed = direct ? 0 : fixed_kummer(step, threshold, working, sum, &terms, &peak);
    if (fixed < 0)
        goto finish;
    bool ready = fixed > 0;
    if (!ready && !direct && working >= 512 && numf_top(threshold) <= 16) {
        numf_t *norm = numf_scaled(threshold, -2, false, working);
        unsigned magnitude = 0;
        bool eligible = norm && coordinate_ceiling(norm, 14, &magnitude);
        numf_free(norm);
        if (!eligible || !bounded_kummer_split(factor, working, magnitude ? magnitude : 1, sum, &terms))
            goto finish;
        ready = true;
        peak = magnitude <= 2 ? 3 : (3 * magnitude + 1) / 2 + 1;
    }
    for (terms = ready ? terms : 1; !ready && terms < 100000; ++terms) {
        const numf_t *multiplier[2] = {factor[0], factor[1]};
        if (!product_replace(term, multiplier, working))
            goto finish;
        numf_t *contribution[2] = {0};
        for (unsigned component = 0; component < 2; ++component) {
            if (!numf_replace(term + component,
                              numf_with_long(term[component], direct ? (long)terms : 2 * (long)terms + 1,
                                              NUMF_DIVIDE, working))) {
                numf_clear(contribution, 2);
                goto finish;
            }
            if (direct)
                contribution[component] = numf_with_long(term[component], 2 * (long)terms + 1,
                                                         NUMF_DIVIDE, working);
            const numf_t *current = direct ? contribution[component] : term[component];
            if (!current || !numf_replace(sum + component,
                  numf_binary(sum[component], current, NUMF_ADD, working))) {
                numf_clear(contribution, 2);
                goto finish;
            }
        }
        __int128 top = pair_top(direct ? contribution : term), total = pair_top(sum);
        numf_clear(contribution, 2);
        if (top > peak)
            peak = top;
        if (top + working + 16 < total) {
            numf_t *index = numf_small(2 * (long)terms + 3, working);
            bool valid = index != NULL, bounded = valid && numf_order(index, threshold) > 0;
            numf_free(index);
            if (!valid)
                goto finish;
            if (bounded)
                break;
        }
    }
    if (terms == 100000) {
        errno = ERANGE;
        goto finish;
    }
    for (unsigned component = 0; component < 2; ++component)
        if (!numf_replace(square + component, numf_scaled(square[component], 0, true, working)))
            goto finish;
    if (direct) {
        prefactor[0] = numf_with_precision(real, working);
        prefactor[1] = numf_with_precision(imaginary, working);
        if (!prefactor[0] || !prefactor[1])
            goto finish;
    } else if (!numc_elementary_work_parts(square[0], square[1], NUMF_EXP, working, prefactor, prefactor + 1) ||
               !product_replace(prefactor, input, working))
        goto finish;
    const numf_t *normaliser = numf_constant_borrow(NUMF_CONST_NEG_TWO_OVER_SQRT_PI, working);
    if (!normaliser)
        goto finish;
    for (unsigned component = 0; component < 2; ++component)
        if (!numf_replace(prefactor + component,
                          numf_binary(prefactor[component], normaliser, NUMF_MULTIPLY, working)) ||
            !numf_replace(prefactor + component, numf_scaled(prefactor[component], 0, true, working)))
            goto finish;
    __int128 prefactor_top = pair_top(prefactor);
    const numf_t *multiplier[2] = {prefactor[0], prefactor[1]};
    if (!product_replace(sum, multiplier, working))
        goto finish;
    if (complement) {
        for (unsigned component = 0; component < 2; ++component)
            if (!numf_replace(sum + component, numf_scaled(sum[component], 0, true, working)))
                goto finish;
        if (!numf_replace(sum, numf_with_long(sum[0], 1, NUMF_ADD, working)))
            goto finish;
    }
    peak += prefactor_top;
    __int128 output_top = pair_top(sum);
    if (output_top > peak)
        peak = output_top;
    if (complement && peak < 1)
        peak = 1;
    *error = peak - working + 32 + 64u - (unsigned)__builtin_clzll(working) +
             2 * (64u - (unsigned)__builtin_clzll(terms + 1)) + (square_top > 0 ? square_top : 0);
    result[0] = sum[0];
    result[1] = sum[1];
    sum[0] = sum[1] = NULL;
    ok = true;
finish:
    numf_clear(square, 2);
    numf_clear(factor, 2);
    numf_clear(term, 2);
    numf_clear(sum, 2);
    numf_clear(prefactor, 2);
    numf_free(threshold);
    return ok;
}

static void *complex_error_workspace(void *context)
{
    const complex_error_request_t *request = context;
    size_t extra = 80;
    for (;;) {
        if (extra > 65536 || request->precision > 65536 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = request->precision + extra;
        numf_t *owned[2] = {0}, *work[2] = {0}, *rounded[2] = {0};
        const numf_t *real = numr_float_operand(request->real, working, owned);
        const numf_t *imaginary = numr_float_operand(request->imaginary, working, owned + 1);
        bool real_axis = imaginary && numf_top(imaginary) == INT64_MIN;
        bool imaginary_axis = real && numf_top(real) == INT64_MIN;
        if (real && imaginary && extra == 80 && !real_axis) {
            unsigned real_bound, imaginary_bound;
            numf_view_t r, i;
            if (!coordinate_ceiling(real, 8, &real_bound) || !coordinate_ceiling(imaginary, 8, &imaginary_bound) ||
                !numf_borrow(real, &r) || !numf_borrow(imaginary, &i)) {
                numf_clear(owned, 2);
                return NULL;
            }
            numf_t *absolute[2] = {numf_scaled(real, 0, r.negative, working),
                                   numf_scaled(imaginary, 0, i.negative, working)};
            bool valid = absolute[0] && absolute[1];
            bool kummer = valid && (numf_order(absolute[0], absolute[1]) >= 0 ||
                (real_bound <= 4 && imaginary_bound <= 4 && numf_top(real) >= numf_top(imaginary) - 3));
            numf_clear(absolute, 2);
            if (!valid) {
                numf_clear(owned, 2);
                return NULL;
            }
            if (kummer && (real_bound || imaginary_bound)) {
                extra += 3 * (real_bound * real_bound + imaginary_bound * imaginary_bound);
                numf_clear(owned, 2);
                continue;
            }
        }
        __int128 error = 0;
        bool ok = false;
        if (real && imaginary && real_axis) {
            work[0] = numf_error_work(real, request->complement, working, request->precision, &error);
            work[1] = numf_with_precision(imaginary, working);
            ok = work[0] && work[1];
        } else
            ok = real && imaginary && numc_error_work_parts(real, imaginary, request->complement,
                                                            working, work, &error);
        if (ok && imaginary_axis && !real_axis) {
            numf_t *axis = request->complement ? numf_small(1, working) : numf_with_precision(real, working);
            ok = axis && numf_replace(work, axis);
        }
        numf_clear(owned, 2);
        if (!ok) {
            numf_clear(work, 2);
            return NULL;
        }
        int status = 1;
        for (unsigned component = 0; component < 2 && status > 0; ++component) {
            bool exact = (!component && imaginary_axis) || (component && real_axis);
            __int128 top = numf_top(work[component]), allowance = error - top + working;
            if (exact) {
                rounded[component] = numf_with_precision(work[component], request->precision);
                status = rounded[component] ? 1 : -1;
            } else
                status = top == INT64_MIN || allowance > UINT_MAX ? 0 :
                         numf_round_relative(work[component], allowance < 0 ? 0 : (unsigned)allowance,
                                              request->precision, rounded + component);
        }
        numf_clear(work, 2);
        if (status > 0) {
            numc_t *result = numc_capture_floats(rounded[0], rounded[1]);
            numf_clear(rounded, 2);
            return result;
        }
        numf_clear(rounded, 2);
        if (status < 0)
            return NULL;
        extra *= 2;
    }
}

/* Publish only the completed pair of independent real components after the finite workspace ends. */
numc_t *numc_error(const numr_t *real, const numr_t *imaginary, bool complement, size_t precision)
{
    if (!numr_kind(real) || !numr_kind(imaginary) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    complex_error_request_t request = {.real = real, .imaginary = imaginary,
                                       .precision = precision, .complement = complement};
    return numf_workspace_run(complex_error_workspace, &request);
}
