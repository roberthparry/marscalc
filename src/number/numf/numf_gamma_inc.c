/**
 * @file numf_gamma_inc.c
 * @brief Native real incomplete-Gamma tails, original-source refinement and finite identities.
 *
 * Positive lower tails use a convergent series and a geometric remainder. Negative coordinates with
 * integral shape use the alternate defining series. Half shapes share native error functions and
 * bounded positive integers use finite exponential polynomials. A direct continued fraction serves
 * small upper tails; its wider convergence policy remains experimental. Every retry recaptures the
 * original Numr values, and only a completed finite owner escapes the automatic numerical workspace.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct {
    const numr_t *shape;
    const numr_t *coordinate;
    numf_gamma_inc_kind_t kind;
    size_t precision;
    int twice_shape;
    bool integer_shape;
    bool odd_shape;
} gamma_inc_request_t;

typedef struct {
    numf_t *value;
    __int128 error;
    __int128 peak;
    bool enclosed;
} gamma_inc_work_t;

static __int128 larger(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static unsigned length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static bool positive(const numf_t *source)
{
    numf_view_t view;
    return numf_borrow(source, &view) && view.count && !view.negative;
}

static numf_t *absolute(const numf_t *source, size_t working)
{
    numf_view_t view;
    return numf_borrow(source, &view) ? numf_scaled(source, 0, view.negative, working) : NULL;
}

/* The final geometric remainder uses the next denominator's separation from |x|. Every original
 * capture is32 bits wider; a one-working-ulp source bound also covers its rounded recurrence inputs. */
static int lower_series(const numf_t *a, const numf_t *x, bool alternating, size_t working,
                          numf_t **result, __int128 *error)
{
    numf_t *term = NULL, *sum = NULL, *power = NULL;
    numf_t *one = numf_small(1, working), *magnitude = absolute(x, working + 32), *denominator = NULL;
    numf_t *joined = NULL, *gap = NULL;
    int status = -1;
    term = one ? numf_binary(one, a, NUMF_DIVIDE, working) : NULL;
    sum = term ? numf_with_precision(term, working) : NULL;
    power = alternating ? numf_small(1, working) : NULL;
    if (!sum || !magnitude || (alternating && !power))
        goto finish;
    __int128 peak = numf_top(term), minimum = numf_top(a);
    for (size_t index = 1; index <= 200000; ++index) {
        denominator = numf_with_long(a, (long)index, NUMF_ADD, working + 32);
        if (!denominator)
            goto finish;
        __int128 denominator_top = numf_top(denominator);
        if (denominator_top == INT64_MIN) {
            status = 0;
            goto finish;
        }
        if (denominator_top < minimum)
            minimum = denominator_top;
        if ((__int128)working <= numf_top(a) - minimum + 8) {
            status = 0;
            goto finish;
        }
        if (alternating) {
            if (!numf_replace(&power, numf_binary(power, magnitude, NUMF_MULTIPLY, working)) ||
                !numf_replace(&power, numf_with_long(power, (long)index, NUMF_DIVIDE, working)))
                goto finish;
            joined = numf_binary(power, denominator, NUMF_DIVIDE, working);
        } else {
            joined = numf_binary(term, x, NUMF_MULTIPLY, working);
            if (joined && !numf_replace(&joined, numf_binary(joined, denominator, NUMF_DIVIDE, working)))
                goto finish;
        }
        if (!numf_replace(&term, joined))
            goto finish;
        joined = NULL;
        if (numf_top(term) > peak)
            peak = numf_top(term);
        if (!numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, working)))
            goto finish;
        __int128 sum_top = numf_top(sum), term_top = numf_top(term);
        bool possible = sum_top != INT64_MIN && term_top + 16 < sum_top - (__int128)working + 64;
        if (possible && positive(denominator)) {
            if (alternating) {
                gap = numf_with_long(magnitude, -(long)(index + 1), NUMF_ADD, working + 32);
                gap = numf_scaled_take(gap, 0, true);
            } else {
                gap = numf_with_long(denominator, 1, NUMF_ADD, working + 32);
                if (gap && !numf_replace(&gap, numf_binary(gap, magnitude, NUMF_SUBTRACT, working + 32)))
                    goto finish;
            }
            if (!gap)
                goto finish;
            __int128 gap_top = numf_top(gap);
            bool separated = positive(gap) && (__int128)working >
                larger(numf_top(a), numf_top(x)) - gap_top + 8;
            __int128 tail = term_top + numf_top(magnitude) - gap_top + 5;
            numf_free(gap);
            gap = NULL;
            if (separated && tail < sum_top - (__int128)working - 8) {
                __int128 condition = larger(0, numf_top(a) - minimum + 2);
                *error = larger(tail, peak - (__int128)working + 3 * length(index + 1) + 24 + condition) + 2;
                *result = sum;
                sum = NULL;
                status = 1;
                goto finish;
            }
        }
        numf_free(denominator);
        denominator = NULL;
    }
    errno = ERANGE;
finish:
    numf_free(term);
    numf_free(sum);
    numf_free(power);
    numf_free(one);
    numf_free(magnitude);
    numf_free(denominator);
    numf_free(joined);
    numf_free(gap);
    return status;
}

/* Forward continuants avoid a full-width quotient at every fraction level. The determinant
 * product measures adjacent-convergent separation without subtracting nearly equal ratios. */
static numf_t *upper_fraction(const numf_t *a, const numf_t *x, size_t working)
{
    numf_t *v[15] = {0}, *answer;
    enum { BASE, A0, A1, B0, B1, DET, COEFFICIENT, DENOMINATOR, LEFT, RIGHT, NEXT_A, NEXT_B, ANSWER };
    v[BASE] = numf_binary(x, a, NUMF_SUBTRACT, working + 32);
    if (v[BASE] && !numf_replace(v + BASE, numf_with_long(v[BASE], 1, NUMF_ADD, working + 32)))
        goto finish;
    v[A0] = numf_small(1, working);
    v[A1] = v[BASE] ? numf_with_precision(v[BASE], working) : NULL;
    v[B0] = numf_small(0, working);
    v[B1] = numf_small(1, working);
    v[DET] = numf_small(1, working);
    if (!v[A0] || !v[A1] || !v[B0] || !v[B1] || !v[DET])
        goto finish;
    for (size_t index = 1; index <= 200000; ++index) {
        v[COEFFICIENT] = numf_with_long(a, -(long)index, NUMF_ADD, working + 32);
        if (v[COEFFICIENT] && !numf_replace(v + COEFFICIENT,
                numf_with_long(v[COEFFICIENT], (long)index, NUMF_MULTIPLY, working)))
            goto finish;
        v[DENOMINATOR] = numf_with_long(v[BASE], 2 * (long)index, NUMF_ADD, working);
        if (!v[COEFFICIENT] || !v[DENOMINATOR] ||
            !numf_replace(v + DET, numf_binary(v[DET], v[COEFFICIENT], NUMF_MULTIPLY, working)))
            goto finish;
        v[LEFT] = numf_binary(v[DENOMINATOR], v[A1], NUMF_MULTIPLY, working);
        v[RIGHT] = numf_binary(v[COEFFICIENT], v[A0], NUMF_MULTIPLY, working);
        v[NEXT_A] = v[LEFT] && v[RIGHT] ? numf_binary(v[LEFT], v[RIGHT], NUMF_ADD, working) : NULL;
        numf_clear(v + LEFT, 2);
        v[LEFT] = numf_binary(v[DENOMINATOR], v[B1], NUMF_MULTIPLY, working);
        v[RIGHT] = numf_binary(v[COEFFICIENT], v[B0], NUMF_MULTIPLY, working);
        v[NEXT_B] = v[LEFT] && v[RIGHT] ? numf_binary(v[LEFT], v[RIGHT], NUMF_ADD, working) : NULL;
        numf_clear(v + LEFT, 2);
        if (!v[NEXT_A] || !v[NEXT_B])
            goto finish;
        __int128 difference = numf_top(v[DET]) - numf_top(v[A1]) - numf_top(v[NEXT_B]) + 5;
        bool nonzero = numf_top(v[NEXT_A]) != INT64_MIN && numf_top(v[NEXT_B]) != INT64_MIN;
        if (nonzero && (numf_top(v[DET]) == INT64_MIN ||
                        (index >= 4 && difference < -(__int128)working - 16))) {
            v[ANSWER] = numf_binary(v[NEXT_B], v[NEXT_A], NUMF_DIVIDE, working);
            break;
        }
        numf_free(v[A0]);
        v[A0] = v[A1];
        v[A1] = v[NEXT_A];
        v[NEXT_A] = NULL;
        numf_free(v[B0]);
        v[B0] = v[B1];
        v[B1] = v[NEXT_B];
        v[NEXT_B] = NULL;
        numf_clear(v + COEFFICIENT, 2);
    }
    if (!v[ANSWER])
        errno = ERANGE;
finish:
    answer = v[ANSWER];
    v[ANSWER] = NULL;
    numf_clear(v, sizeof(v) / sizeof(*v));
    return answer;
}

static int half_shape(const gamma_inc_request_t *request, const numf_t *x, size_t working,
                       gamma_inc_work_t *result)
{
    bool upper = (request->kind & 1) != 0, regularised = request->kind >= NUMF_GAMMA_INC_P;
    numf_t *root = numf_sqrt(x, working), *answer = NULL;
    __int128 error = 0;
    if (root)
        answer = numf_error_work(root, upper, working, working > 32 ? working - 16 : working, &error);
    numf_free(root);
    if (!answer)
        return -1;
    error += 3;
    if (!regularised) {
        const numf_t *coefficient = numf_constant_borrow(NUMF_CONST_SQRT_PI, working);
        numf_t *product = coefficient ? numf_binary(answer, coefficient, NUMF_MULTIPLY, working) : NULL;
        numf_free(answer);
        if (!product)
            return -1;
        answer = product;
        error = larger(error + numf_top(coefficient) + 2,
                         numf_top(answer) - (__int128)working + 4) + 2;
    }
    *result = (gamma_inc_work_t){answer, error, numf_top(answer), true};
    return 1;
}

/* Gamma(n) is exact. Either positive omitted tail resolves even a halfway factorial from below.
 * For large x, every x^k*exp(-x) decreases past k; a coarse lower endpoint bounds the finite sum. */
static numf_t *integer_complement(const gamma_inc_request_t *request, const numf_t *x, unsigned shape)
{
    if (!positive(x))
        return NULL;
    __int128 x_top = numf_top(x), omitted_bound;
    bool small_x = x_top < -1 && (request->kind & 1);
    bool large_x = x_top >= 11 && !(request->kind & 1);
    if (!small_x && !large_x)
        return NULL;
    if (small_x)
        omitted_bound = (__int128)shape * (x_top + 1);
    else {
        unsigned coarse = x_top > 33 ? 32 : (unsigned)x_top - 1;
        omitted_bound = length(shape + 1) + (__int128)(shape - 1) * coarse - ((__int128)1 << coarse);
    }
    if (request->kind >= NUMF_GAMMA_INC_P) {
        if (omitted_bound < -(__int128)request->precision - 4)
            return numf_small(1, request->precision);
        return NULL;
    }
    number_t factorial = num_factorial(shape - 1);
    numf_t *exact = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, 512) : NULL;
    num_destroy(&factorial);
    numf_view_t view;
    numf_t *result = NULL;
    if (exact && numf_borrow(exact, &view)) {
        __int128 threshold = numf_top(exact) - (__int128)request->precision - 2;
        if (view.scale < threshold)
            threshold = view.scale;
        if (large_x)
            omitted_bound += numf_top(exact) + 1;
        if (omitted_bound < threshold - 4)
            result = numf_round_tail(view.words, view.count, view.scale, false, request->precision, -1);
    }
    numf_free(exact);
    return result;
}

static int integer_polynomial(const gamma_inc_request_t *request, const numf_t *x, unsigned shape,
                                size_t working, gamma_inc_work_t *result)
{
    numf_t *v[7] = {numf_small(1, working), numf_small(1, working)}, *answer = NULL;
    enum { TERM, SUM, EXPONENT, EXPONENTIAL, PROBABILITY, COMPLEMENT, FACTORIAL };
    int status = -1;
    __int128 peak = 0;
    if (!v[TERM] || !v[SUM])
        goto finish;
    for (unsigned index = 1; index < shape; ++index) {
        if (!numf_replace(v + TERM, numf_binary(v[TERM], x, NUMF_MULTIPLY, working)) ||
            !numf_replace(v + TERM, numf_with_long(v[TERM], index, NUMF_DIVIDE, working)) ||
            !numf_replace(v + SUM, numf_binary(v[SUM], v[TERM], NUMF_ADD, working)))
            goto finish;
        peak = larger(peak, numf_top(v[TERM]));
    }
    if (numf_top(v[SUM]) == INT64_MIN) {
        numr_t coordinates[] = {*request->coordinate, num_real_borrow(NUM_ZERO)};
        int exact = num_gamma_inc_polynomial_zero(coordinates, shape);
        if (exact <= 0) {
            status = exact;
            goto finish;
        }
        if (request->kind == NUMF_GAMMA_INC_LOWER) {
            number_t factorial = num_factorial(shape - 1);
            answer = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, request->precision) : NULL;
            num_destroy(&factorial);
        } else
            answer = numf_small(request->kind == NUMF_GAMMA_INC_P ? 1 : 0, request->precision);
        if (answer) {
            *result = (gamma_inc_work_t){answer, INT64_MIN, numf_top(answer), true};
            status = 1;
        }
        goto finish;
    }
    v[EXPONENT] = numf_scaled(x, 0, true, working + 32);
    v[EXPONENTIAL] = v[EXPONENT] ? numf_eval_work(NUMF_EXP, v[EXPONENT], working) : NULL;
    v[PROBABILITY] = v[EXPONENTIAL] ? numf_binary(v[SUM], v[EXPONENTIAL], NUMF_MULTIPLY, working) : NULL;
    if (!v[PROBABILITY])
        goto finish;
    __int128 sum_error = peak - (__int128)working + 3 * length(shape + 1) + 16;
    __int128 exponential_allowance = 32 + 2 * length(working) + larger(0, numf_top(x));
    __int128 error = larger(sum_error + numf_top(v[EXPONENTIAL]) + 2,
                           numf_top(v[PROBABILITY]) - working + exponential_allowance) + 3;
    unsigned selected = PROBABILITY;
    if (!(request->kind & 1)) {
        v[COMPLEMENT] = numf_with_long(v[PROBABILITY], -1, NUMF_ADD, working);
        v[COMPLEMENT] = numf_scaled_take(v[COMPLEMENT], 0, true);
        if (!v[COMPLEMENT])
            goto finish;
        error = larger(error, larger(0, numf_top(v[PROBABILITY])) - working + 3) + 2;
        selected = COMPLEMENT;
    }
    if (request->kind < NUMF_GAMMA_INC_P) {
        number_t factorial = num_factorial(shape - 1);
        v[FACTORIAL] = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, working) : NULL;
        num_destroy(&factorial);
        answer = v[FACTORIAL] ? numf_binary(v[selected], v[FACTORIAL], NUMF_MULTIPLY, working) : NULL;
        if (!answer)
            goto finish;
        error = larger(error + numf_top(v[FACTORIAL]) + 2,
                         numf_top(answer) - working + 4) + 2;
    } else {
        answer = v[selected];
        v[selected] = NULL;
    }
    *result = (gamma_inc_work_t){answer, error, larger(peak, numf_top(answer)), true};
    status = 1;
finish:
    numf_clear(v, sizeof(v) / sizeof(*v));
    return status;
}

static int negative_integer_upper(const numf_t *a, const numf_t *x, unsigned count,
                                    size_t working, gamma_inc_work_t *result)
{
    numf_t *opposite = numf_scaled(x, 0, true, working + 32), *value = NULL;
    __int128 error = 0;
    int status = opposite ? numf_expint_work(opposite, working, &value, &error) : -1;
    numf_free(opposite);
    if (status <= 0)
        return status;
    value = numf_scaled_take(value, 0, true);
    numf_t *factor = NULL, *logarithm = numf_eval_work(NUMF_LOG, x, working);
    if (!value || !logarithm)
        goto failure;
    for (unsigned index = 1; index <= count; ++index) {
        factor = numf_with_long(logarithm, -(long)index, NUMF_MULTIPLY, working);
        if (!factor || !numf_replace(&factor, numf_binary(factor, x, NUMF_SUBTRACT, working)) ||
            !numf_replace(&factor, numf_eval_work(NUMF_EXP, factor, working)))
            goto failure;
        __int128 addition = larger(numf_top(value), numf_top(factor));
        if (!numf_replace(&value, numf_binary(value, factor, NUMF_SUBTRACT, working)) ||
            !numf_replace(&value, numf_with_long(value, -(long)index, NUMF_DIVIDE, working)))
            goto failure;
        __int128 factor_error = numf_top(factor) - (__int128)working + 40 + 2 * length(working) +
            larger(length(index + 1), larger(numf_top(x), numf_top(logarithm) + length(index + 1)));
        __int128 sub_error = larger(larger(error, factor_error), addition - working + 3) + 2;
        error = larger(sub_error - (length(index) - 1) + 1, numf_top(value) - working + 3) + 1;
        numf_free(factor);
        factor = NULL;
    }
    numf_free(logarithm);
    (void)a;
    *result = (gamma_inc_work_t){value, error, numf_top(value), true};
    return 1;
failure:
    numf_free(value);
    numf_free(logarithm);
    numf_free(factor);
    return -1;
}

static int general_work(const gamma_inc_request_t *request, const numf_t *a, const numf_t *x,
                          bool fraction, size_t working, gamma_inc_work_t *result)
{
    numf_t *v[10] = {0};
    enum { SUM, ABS_X, LOG_X, EXPONENT, LOG_GAMMA, FACTOR, VALUE, COMPLETE, ANSWER };
    __int128 sum_error = 0, gamma_error = 0;
    bool alternating = !positive(x), negative_gamma = false;
    int status = -1;
    if (fraction) {
        v[SUM] = upper_fraction(a, x, working);
        if (!v[SUM])
            goto finish;
    } else {
        status = lower_series(a, x, alternating, working, v + SUM, &sum_error);
        if (status <= 0)
            goto finish;
    }
    status = -1;
    v[ABS_X] = absolute(x, working + 32);
    v[LOG_X] = v[ABS_X] ? numf_eval_work(NUMF_LOG, v[ABS_X], working) : NULL;
    v[EXPONENT] = v[LOG_X] ? numf_binary(a, v[LOG_X], NUMF_MULTIPLY, working) : NULL;
    if (!v[EXPONENT])
        goto finish;
    __int128 logarithm_peak = larger(0, larger(numf_top(a), numf_top(v[EXPONENT])));
    if (!alternating || fraction) {
        logarithm_peak = larger(logarithm_peak, numf_top(x));
        if (!numf_replace(v + EXPONENT, numf_binary(v[EXPONENT], x, NUMF_SUBTRACT, working)))
            goto finish;
    }
    __int128 logarithm_error = logarithm_peak - working + 32 + 2 * length(working);
    if (request->kind >= NUMF_GAMMA_INC_P) {
        v[LOG_GAMMA] = numf_lgamma_value_work(a, working, &negative_gamma, &gamma_error);
        if (!v[LOG_GAMMA] ||
            !numf_replace(v + EXPONENT, numf_binary(v[EXPONENT], v[LOG_GAMMA], NUMF_SUBTRACT, working)))
            goto finish;
        logarithm_error = larger(logarithm_error, gamma_error) + 3;
    }
    if (logarithm_error >= -8) {
        status = 0;
        goto finish;
    }
    v[FACTOR] = numf_eval_work(NUMF_EXP, v[EXPONENT], working);
    if (!v[FACTOR])
        goto finish;
    if ((alternating && request->odd_shape) != negative_gamma)
        v[FACTOR] = numf_scaled_take(v[FACTOR], 0, true);
    v[VALUE] = v[FACTOR] ? numf_binary(v[SUM], v[FACTOR], NUMF_MULTIPLY, working) : NULL;
    if (!v[VALUE])
        goto finish;
    __int128 error = fraction ? INT64_MAX : larger(sum_error + numf_top(v[FACTOR]) + 3,
        numf_top(v[VALUE]) + logarithm_error + 4) + 3;
    __int128 peak = numf_top(v[VALUE]);
    bool wanted_upper = (request->kind & 1) != 0;
    unsigned selected = VALUE;
    if (wanted_upper != fraction) {
        if (request->kind >= NUMF_GAMMA_INC_P) {
            v[ANSWER] = numf_with_long(v[VALUE], -1, NUMF_ADD, working);
            v[ANSWER] = numf_scaled_take(v[ANSWER], 0, true);
            peak = larger(peak, 0);
            if (!fraction)
                error = larger(error, peak - working + 3) + 2;
        } else {
            v[COMPLETE] = numf_gamma_value_work(a, working, &gamma_error);
            v[ANSWER] = v[COMPLETE] ? numf_binary(v[COMPLETE], v[VALUE], NUMF_SUBTRACT, working) : NULL;
            if (!v[ANSWER])
                goto finish;
            peak = larger(peak, numf_top(v[COMPLETE]));
            if (!fraction)
                error = larger(larger(error, gamma_error), peak - working + 3) + 2;
        }
        if (!v[ANSWER])
            goto finish;
        selected = ANSWER;
    }
    *result = (gamma_inc_work_t){v[selected], error, peak, !fraction};
    v[selected] = NULL;
    status = 1;
finish:
    numf_clear(v, sizeof(v) / sizeof(*v));
    return status;
}

static int evaluate(const gamma_inc_request_t *request, const numf_t *a, const numf_t *x,
                      size_t working, gamma_inc_work_t *result)
{
    if (numf_top(x) == INT64_MIN) {
        __int128 error;
        numf_t *value = numf_gamma_value_work(a, working, &error);
        if (!value)
            return -1;
        *result = (gamma_inc_work_t){value, error, numf_top(value), true};
        return 1;
    }
    if (request->twice_shape == 1 && positive(x))
        return half_shape(request, x, working, result);
    unsigned integer = request->twice_shape > 0 && !(request->twice_shape & 1) ?
        (unsigned)request->twice_shape / 2 : 0;
    if (integer && integer <= 64) {
        numf_t *tiny = integer_complement(request, x, integer);
        if (tiny) {
            *result = (gamma_inc_work_t){tiny, INT64_MIN, numf_top(tiny), true};
            return 1;
        }
        numf_t *boundary = numf_small((long)integer, 64);
        boundary = numf_scaled_take(boundary, -1, false);
        bool lower_series_selected = !(request->kind & 1) && positive(x) &&
                                       boundary && numf_order(x, boundary) < 0;
        numf_free(boundary);
        if (!lower_series_selected)
            return integer_polynomial(request, x, integer, working, result);
    }
    numf_view_t shape_view, coordinate_view;
    if (!numf_borrow(a, &shape_view) || !numf_borrow(x, &coordinate_view))
        return -1;
    if ((!shape_view.count || (shape_view.negative && numf_is_integer(a))) && !request->integer_shape)
        return 0;
    double shape_trial = numf_trial_value(&shape_view), coordinate_trial = numf_trial_value(&coordinate_view);
    bool nonpositive_integer = request->integer_shape && (!shape_view.count || shape_view.negative);
    if (nonpositive_integer && request->twice_shape != INT_MIN && request->twice_shape >= -128 &&
        coordinate_trial <= fmax(4, .125 * working))
        return negative_integer_upper(a, x, (unsigned)(-request->twice_shape / 2), working, result);
    bool fraction = positive(x) && (nonpositive_integer ||
        coordinate_trial > fmax(64, .5 * working) + fmax(0, shape_trial) ||
        ((request->kind & 1) && coordinate_trial > fmax(fmax(32, .0625 * request->precision), shape_trial + 1)) ||
        ((request->kind & 1) && numf_top(a) < -12 && coordinate_trial > .25));
    return general_work(request, a, x, fraction, working, result);
}

static void *gamma_inc_workspace(void *context)
{
    const gamma_inc_request_t *request = context;
    numf_t *previous = NULL, *answer = NULL;
    int short_status = numf_gamma_inc_fixed(request->shape, request->coordinate,
                                            request->twice_shape, request->kind, request->precision, &answer);
    if (!short_status)
        short_status = numf_gamma_inc_short(request->shape, request->coordinate,
                                            request->twice_shape, request->kind, request->precision, &answer);
    if (short_status) {
        if (short_status > 0 && !numf_escape(&answer)) {
            numf_free(answer);
            answer = NULL;
        }
        return short_status > 0 ? answer : NULL;
    }
    size_t initial = 80 + 2 * length(request->precision + 1);
    if (request->precision >= 1024 && (request->kind & 1) &&
        (request->twice_shape == INT_MIN || request->twice_shape > 128 || request->twice_shape < 0)) {
        numf_t *shape_probe = numr_float_copy(request->shape, 64);
        numf_t *coordinate_probe = numr_float_copy(request->coordinate, 64);
        numf_view_t av, xv;
        if (!shape_probe || !coordinate_probe || !numf_borrow(shape_probe, &av) ||
            !numf_borrow(coordinate_probe, &xv)) {
            numf_free(shape_probe);
            numf_free(coordinate_probe);
            return NULL;
        }
        double a = numf_trial_value(&av), x = numf_trial_value(&xv);
        if (a > 0 && x > a + 32 && x <= .0625 * request->precision) {
            size_t cancellation = (size_t)ceil(2 * x) + 96;
            if (cancellation > initial)
                initial = cancellation;
        }
        numf_free(shape_probe);
        numf_free(coordinate_probe);
    }
    for (size_t extra = initial; extra <= 32768 && request->precision <= 63840 - extra; extra *= 2) {
        size_t working = request->precision + extra;
        numf_t *a = numr_float_copy(request->shape, working + 32);
        numf_t *x = a ? numr_float_copy(request->coordinate, working + 32) : NULL;
        gamma_inc_work_t value = {0};
        int status = x ? evaluate(request, a, x, working, &value) : -1;
        numf_free(a);
        numf_free(x);
        if (status < 0)
            break;
        if (status > 0 && value.enclosed) {
            status = value.error == INT64_MIN ? 1 :
                numf_round_absolute(value.value, value.error, request->precision, &answer);
            if (value.error == INT64_MIN) {
                answer = value.value;
                value.value = NULL;
            }
        } else if (status > 0) {
            __int128 top = numf_top(value.value);
            bool separated = top != INT64_MIN && value.peak - top + 64 < (__int128)extra;
            numf_t *rounded = separated ? numf_with_precision(value.value, request->precision) : NULL;
            bool equal = rounded && numf_same_rounding(previous, rounded);
            numf_free(previous);
            previous = rounded;
            if (equal) {
                answer = previous;
                previous = NULL;
                status = 1;
            } else
                status = 0;
        }
        numf_free(value.value);
        if (status < 0 || answer)
            break;
        errno = ERANGE;
    }
    numf_free(previous);
    if (answer && !numf_escape(&answer)) {
        numf_free(answer);
        answer = NULL;
    }
    if (!answer && !errno)
        errno = ERANGE;
    return answer;
}

/* Recapture both original sources at each work budget and escape only the completed final owner. */
numf_t *numf_gamma_inc(const numr_t *shape, const numr_t *coordinate, int twice_shape,
                        numf_gamma_inc_kind_t kind, size_t precision)
{
    if (!shape || !coordinate || (unsigned)kind >= NUMF_GAMMA_INC_COUNT || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    gamma_inc_request_t request = {shape, coordinate, kind, precision, twice_shape, numr_is_integer(shape), false};
    if (numr_sign(coordinate) < 0 && request.integer_shape) {
        numf_t *exact = NULL;
        int captured = numr_capture_dyadic(shape, 65536, &exact);
        numf_view_t view;
        if (captured <= 0 || !numf_borrow(exact, &view)) {
            numf_free(exact);
            if (!errno)
                errno = ERANGE;
            return NULL;
        }
        request.odd_shape = view.count && view.scale == 0;
        numf_free(exact);
    }
    return numf_workspace_run(gamma_inc_workspace, &request);
}
