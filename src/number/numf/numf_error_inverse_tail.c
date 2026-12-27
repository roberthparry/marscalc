/**
 * @file numf_error_inverse_tail.c
 * @brief Inverse complementary-error correction with a bounded two-word continued fraction.
 *
 * Positive Stieltjes convergents enclose the scaled complementary value. Backward recurrence
 * uses126 fractional bits and the shared allocation-free two-word integer division. A native
 * exponential supplies the remaining factor. Residuals retain192 bits;96-bit correction errors
 * scale with the independently bounded root neighbourhood. One Halley correction retains the original
 * target; no reference engine or successive-iterate agreement decides publication.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_ERROR_INVERSE_INTERNAL_ACCESS
#include "numf_error_inverse.h"

enum { tail_fractional = 126, tail_working = 192, tail_maximum_terms = 80 };

static unsigned __int128 fixed_division(unsigned __int128 numerator, unsigned __int128 denominator)
{
    uint64_t source[2] = {(uint64_t)numerator, numerator >> 64}, shifted[4] = {0};
    uint64_t quotient[3], remainder[2];
    number_integer_view_t input = {.words = source, .count = source[1] ? 2 : 1};
    size_t count = num_integer_shift_left_words(shifted, &input, tail_fractional);
    if (count == SIZE_MAX)
        return 0;
    size_t used = num_integer_divide_pair_words(quotient, remainder, shifted, count, denominator);
    if (used > 2) {
        errno = EOVERFLOW;
        return 0;
    }
    return (used > 1 ? (unsigned __int128)quotient[1] << 64 : 0) | (used ? quotient[0] : 0);
}

/* For F_n=1+a_1/(1+...+a_n), reciprocal convergents alternate around S.
 * Their adjacent gap is product(a_k)/(P_n*P_(n-1)). Positivity gives
 * P_n/P_(n-1)=1+a_n/(P_(n-1)/P_(n-2)); updating this positive ratio gives the exact
 * adjacent gap rather than the looser product(a_k/(1+a_k)) majorant. The gap is
 * increasing in positive w=1/(2*x*x), since its denominator factors have negative roots.
 * For x>=5 and N<=80, a_k=k/(2*x*x)<=1.6. Every non-terminal backward sensitivity
 * is below.65; coefficient capture and quotient losses therefore keep S within
 * 1024 units of its126-bit grid. This includes the terminal sensitivity.
 */
/* Positive continuants give the same exact gap without floating-point divisions in its planner. */
unsigned numf_error_inverse_tail_length(long double x)
{
    if (!(x >= 5 && x <= 100))
        return 0;
    long double upper = (1 / (2 * x * x)) * (1 + 0x1p-40L);
    long double previous = 1, before = 1, numerator = 1;
    const long double tolerance = ldexpl(1.0L, -tail_fractional + 10);
    for (unsigned terms = 1; terms < tail_maximum_terms; ++terms) {
        long double factor = terms * upper;
        long double next = previous + factor * before;
        numerator *= factor;
        long double denominator = next * previous;
        /* Inflation exceeds the complete native recurrence error in every host mode. */
        if (numerator * (1 + 0x1p-32L) < denominator * tolerance)
            return terms;
        before = previous;
        previous = next;
    }
    return 0;
}

static numf_t *scaled_complement(long double x, const numf_t *square, __int128 *error)
{
    unsigned terms = numf_error_inverse_tail_length(x);
    if (!terms) {
        errno = ERANGE;
        return NULL;
    }
    const size_t bits = 128;
    numf_t *twice = numf_scaled(square, 1, false, bits), *one = numf_small(1, bits);
    numf_t *reciprocal = twice && one ? numf_binary(one, twice, NUMF_DIVIDE, bits) : NULL;
    numf_free(twice);
    numf_free(one);
    if (!reciprocal)
        return NULL;
    numf_view_t view;
    bool ok = numf_borrow(reciprocal, &view);
    uint64_t words[4] = {0};
    if (ok) {
        number_integer_view_t input = {.words = view.words, .count = view.count};
        __int128 shift = (__int128)view.scale + tail_fractional;
        size_t count = shift < 0 ? num_integer_shift_right_words(words, &input, (size_t)-shift, NULL, NULL) :
                                   num_integer_shift_left_words(words, &input, (size_t)shift);
        ok = count != SIZE_MAX && count <= 2;
    }
    numf_free(reciprocal);
    if (!ok)
        return NULL;
    unsigned __int128 inverse = (unsigned __int128)words[1] << 64 | words[0];
    unsigned __int128 unit = (unsigned __int128)1 << tail_fractional, fraction = 0;
    for (unsigned n = terms; n; --n) {
        fraction = fixed_division(n * inverse, unit + fraction);
        if (!fraction)
            return NULL;
    }
    unsigned __int128 value = fixed_division(unit, unit + fraction);
    if (!value)
        return NULL;
    uint64_t digits[2] = {(uint64_t)value, value >> 64};
    *error = -tail_fractional + 10;
    return numf_from_words(digits, 2, -tail_fractional, false, tail_working);
}

/* Publish only an enclosed Halley correction around a native53-bit starting point. */
int numf_error_inverse_tail(const numf_t *target, const numf_t *point, bool negative,
                                       size_t precision, numf_t **result)
{
    if (!target || !point || !result || precision > 106)
        return 0;
    numf_view_t input;
    if (!numf_borrow(point, &input))
        return -1;
    if (input.count != 1 || 64u - (unsigned)__builtin_clzll(input.words[0]) > 53 || input.negative)
        return 0;
    long double x = ldexpl((long double)input.words[0], (int)input.scale);
    if (!(x >= 5) || x > 100)
        return 0;
    numf_t *values[12] = {numf_binary(point, point, NUMF_MULTIPLY, 160)};
    __int128 fractional_error = 0;
    int status = -1;
    values[1] = values[0] ? scaled_complement(x, values[0], &fractional_error) : NULL;
    values[2] = values[1] ? numf_scaled(values[0], 0, true, 160) : NULL;
    values[3] = values[2] ? numf_eval_work(NUMF_EXP, values[2], 160) : NULL;
    const numf_t *inverse_root_pi = values[3] ? numf_constant_borrow(NUMF_CONST_SQRT1ONPI, 160) : NULL;
    values[4] = inverse_root_pi ? numf_binary(inverse_root_pi, values[3], NUMF_MULTIPLY, tail_working) : NULL;
    values[5] = values[4] ? numf_binary(values[1], values[4], NUMF_MULTIPLY, tail_working) : NULL;
    if (!values[5] || !numf_replace(values + 5,
                                     numf_binary(values[5], point, NUMF_DIVIDE, tail_working)))
        goto finish;
    values[6] = numf_scaled(values[4], 1, false, 96);
    values[7] = values[6] ? numf_binary(values[5], target, NUMF_SUBTRACT, tail_working) : NULL;
    values[8] = values[7] ? numf_binary(point, values[7], NUMF_MULTIPLY, 96) : NULL;
    values[9] = values[8] ? numf_binary(values[6], values[8], NUMF_SUBTRACT, 96) : NULL;
    values[10] = values[9] ? numf_binary(values[7], values[9], NUMF_DIVIDE, 96) : NULL;
    values[11] = values[10] ? numf_binary(point, values[10], NUMF_ADD, tail_working) : NULL;
    if (!values[11])
        goto finish;
    __int128 forward_error = numf_top(values[5]) + fractional_error + 3;
    __int128 residual = numf_top(values[7]);
    if (forward_error > residual)
        residual = forward_error;
    __int128 slope = numf_top(values[6]), top = numf_top(point), neighbourhood = residual - slope + 4;
    if (neighbourhood + top >= -7) {
        status = 0;
        goto finish;
    }
    __int128 radius = forward_error - slope + 2;
    __int128 arithmetic = top - tail_working + 12, derivative = neighbourhood - 88;
    __int128 cubic = 3 * neighbourhood + 2 * top + 8;
    if (arithmetic > radius)
        radius = arithmetic;
    if (derivative > radius)
        radius = derivative;
    if (cubic > radius)
        radius = cubic;
    radius += 2;
    __int128 allowance = radius - numf_top(values[11]) + tail_working;
    numf_t *rounded = NULL;
    status = allowance > UINT_MAX ? 0 : numf_round_relative(values[11], allowance < 0 ? 0 : (unsigned)allowance,
                                                            precision, &rounded);
    if (status > 0 && negative && !numf_replace(&rounded, numf_scaled(rounded, 0, true, precision))) {
        numf_free(rounded);
        status = -1;
    }
    if (status > 0)
        *result = rounded;
finish:
    numf_clear(values, 12);
    return status;
}
