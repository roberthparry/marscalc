/**
 * @file numc_beta.c
 * @brief Native complex Beta and analytic log-Beta compositions from original real-only components.
 *
 * The numerical facade supplies independent original argument sums and proofs of conjugacy or zero
 * components. Shared unrounded log-Gamma work preserves continuous phase, while real-axis Gamma
 * signs remain separate from the exponential. Bounded compositions propagate Gamma's absolute
 * radii; wider work retains the documented independent-rounding-agreement qualification policy.
 * Only the final complete Numr-based complex owner leaves the finite workspace.
 */
#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numr_t *sources;
    unsigned sum_known;
    unsigned zero_components;
    bool conjugate;
    bool reflection;
    bool logarithmic;
    size_t precision;
    bool *bounded;
    unsigned integer_real[2];
    number_t factorial;
} beta_request_t;

typedef struct {
    numf_t *part[2];
    numf_t *turns;
    __int128 error;
    bool negative;
    bool enclosed;
} beta_log_gamma_t;

static void clear_log_gamma(beta_log_gamma_t *value)
{
    numf_clear(value->part, 2);
    numf_free(value->turns);
    *value = (beta_log_gamma_t){0};
}

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

/* log(k/sinh(k)) uses a positive series near zero, retaining its tiny quadratic leading term. */
static numf_t *log_conjugate_base(const numf_t *imaginary, size_t working)
{
    numf_t *v[8] = {numf_scaled(imaginary, 0, numf_signbit(imaginary), working + 32)};
    const numf_t *pi = v[0] ? numf_constant_borrow(NUMF_CONST_PI, working) : NULL;
    v[1] = pi ? numf_binary(v[0], pi, NUMF_MULTIPLY, working) : NULL;
    numf_t *result = NULL;
    if (!v[1]) goto finish;
    if (numf_top(v[1]) <= 0) {
        v[2] = numf_binary(v[1], v[1], NUMF_MULTIPLY, working);
        v[3] = v[2] ? numf_with_long(v[2], 6, NUMF_DIVIDE, working) : NULL;
        v[4] = v[3] ? numf_with_precision(v[3], working) : NULL;
        if (!v[4]) goto finish;
        bool converged = false;
        for (size_t index = 2; index <= working + 32; ++index) {
            long denominator = (long)(2 * index) * (long)(2 * index + 1);
            if (!numf_replace(v + 3, numf_binary(v[3], v[2], NUMF_MULTIPLY, working)) ||
                !numf_replace(v + 3, numf_with_long(v[3], denominator, NUMF_DIVIDE, working))) goto finish;
            if (numf_top(v[3]) < numf_top(v[4]) - (__int128)working - 16) { converged = true; break; }
            if (!numf_replace(v + 4, numf_binary(v[4], v[3], NUMF_ADD, working))) goto finish;
        }
        if (!converged) { errno = ERANGE; goto finish; }
        result = numf_eval_work(NUMF_LOG1P, v[4], working);
        if (result) result = numf_scaled_take(result, 0, true);
    } else {
        v[2] = numf_scaled(v[1], 1, false, working);
        v[3] = v[2] ? numf_eval_work(NUMF_LOG, v[2], working) : NULL;
        unsigned length = 64u - (unsigned)__builtin_clzll(working + 32);
        if (v[3] && numf_top(v[1]) > length) {
            /* k>working+32 bounds the omitted log1p(-exp(-2k)) below2^(-working-30).
             * Avoid asking exp to represent an unnecessary, potentially enormous negative exponent. */
            result = numf_binary(v[3], v[1], NUMF_SUBTRACT, working);
            goto finish;
        }
        v[4] = v[1] ? numf_scaled(v[1], 1, true, working) : NULL;
        v[5] = v[4] ? numf_eval_work(NUMF_EXP, v[4], working) : NULL;
        if (v[5]) v[5] = numf_scaled_take(v[5], 0, true);
        v[6] = v[5] ? numf_eval_work(NUMF_LOG1P, v[5], working) : NULL;
        v[7] = v[3] ? numf_binary(v[3], v[1], NUMF_SUBTRACT, working) : NULL;
        if (v[6] && v[7]) result = numf_binary(v[7], v[6], NUMF_SUBTRACT, working);
    }
finish:
    numf_clear(v, 8);
    return result;
}

/* Gamma(n+iy)Gamma(m-iy) reduces to pi*y/sinh(pi*y) and positive-real rising factors. */
static int integer_pair_parts(const beta_request_t *request, size_t working, numf_t **rounded)
{
    numf_t *y = numr_float_copy(request->sources + 1, working + 32);
    numf_t *base = y ? log_conjugate_base(y, working) : NULL;
    numf_t *factorial = base ? numf_from_fraction(request->factorial, NUM_ONE, working + 32) : NULL;
    numf_t *work[2] = {0};
    int status = -1;
    if (!factorial) goto finish;
    if (request->logarithmic) {
        numf_t *normalisation = numf_eval_work(NUMF_LOG, factorial, working);
        work[0] = normalisation ? numf_binary(base, normalisation, NUMF_SUBTRACT, working) : NULL;
        numf_free(normalisation);
    } else {
        numf_t *positive = numf_eval_work(NUMF_EXP, base, working);
        work[0] = positive ? numf_binary(positive, factorial, NUMF_DIVIDE, working) : NULL;
        numf_free(positive);
    }
    work[1] = work[0] ? numf_small(0, working) : NULL;
    if (!work[1]) goto finish;
    for (unsigned side = 0; side < 2; ++side) {
        numf_t *signed_y = numf_scaled(y, 0, side != 0, working + 32);
        if (!signed_y) goto finish;
        bool valid = true;
        for (unsigned index = 1; index < request->integer_real[side] && valid; ++index) {
            numf_t *real = numf_small(index, working + 32), *next[2] = {0};
            if (!real) { valid = false; break; }
            if (request->logarithmic) {
                numf_t *term[2] = {0};
                valid = numc_elementary_work_parts(real, signed_y, NUMF_LOG, working, term, term + 1);
                for (unsigned part = 0; part < 2 && valid; ++part) {
                    next[part] = numf_binary(work[part], term[part], NUMF_ADD, working);
                    valid = next[part] != NULL;
                }
                numf_clear(term, 2);
            } else {
                const numf_t *left[] = {work[0], work[1]}, *right[] = {real, signed_y};
                valid = numc_product_work_parts(left, right, working, next);
            }
            numf_free(real);
            numf_clear(work, 2);
            work[0] = next[0]; work[1] = next[1];
        }
        numf_free(signed_y);
        if (!valid) goto finish;
    }
    for (unsigned part = 0; part < 2; ++part) {
        if ((request->zero_components >> part) & 1) rounded[part] = numf_small(0, request->precision);
        else if (numf_is_zero(work[part])) { status = 0; goto finish; }
        else rounded[part] = numf_with_precision(work[part], request->precision);
        if (!rounded[part]) goto finish;
    }
    status = 1;
finish:
    numf_free(y); numf_free(base); numf_free(factorial); numf_clear(work, 2);
    if (status < 1) numf_clear(rounded, 2);
    return status;
}

/* Retain the original period before any short capture can round an odd large integer to an even one. */
static numf_t *periodic_real(const numr_t *source, size_t working)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (ordinary) return numf_periodic_two(ordinary);
    if (numr_is_named(source)) {
        numf_t *probe = numr_float_copy(source, 64);
        if (!probe) return NULL;
        __int128 top = numf_top(probe);
        numf_free(probe);
        if (top < 0) top = 0;
        if (top > 63872 - (__int128)working - 32) { errno = ERANGE; return NULL; }
        numf_t *captured = numr_float_copy(source, working + 32 + (size_t)top);
        numf_t *reduced = captured ? numf_periodic_two(captured) : NULL;
        numf_free(captured);
        return reduced;
    }
    number_t value = numr_borrow_number(source), numerator = {0}, denominator = {0};
    number_t period = {0}, quotient = {0}, remainder = {0};
    numf_t *result = NULL;
    if (!number_real_fraction_parts(value, &numerator, &denominator)) goto finish;
    period = num_mul(denominator, NUM_TWO);
    if (num_is_valid(period) && !num_divmod(numerator, period, &quotient, &remainder))
        result = numf_from_fraction(remainder, denominator, working + 32);
finish:
    num_destroy(&numerator); num_destroy(&denominator); num_destroy(&period);
    num_destroy(&quotient); num_destroy(&remainder);
    return result;
}

/* Keep floor(x) independent of a shorter phase capture, just as period parity is kept independently. */
static numf_t *integral_real(const numr_t *source, size_t working, bool *odd)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    if (!numr_is_named(source)) {
        if (!ordinary) {
            number_t floor = num_floor(numr_borrow_number(source));
            numf_t *result = num_is_valid(floor) ? numf_from_fraction(floor, NUM_ONE, working + 32) : NULL;
            if (result) *odd = num_test_bit(floor, 0);
            num_destroy(&floor);
            return result;
        }
    }
    numf_t *captured = ordinary ? NULL : numr_float_copy(source, working + 32);
    numf_t *result = ordinary || captured ? numf_integral_round(ordinary ? ordinary : captured, 0) : NULL;
    numf_free(captured);
    if (result) {
        numf_view_t view;
        if (!numf_borrow(result, &view)) { numf_free(result); return NULL; }
        *odd = view.count && !view.scale && (view.words[0] & 1);
    }
    return result;
}

/* Exponential scaling keeps the reflection denominator finite and expm1 retains a tiny imaginary part. */
static int reflection_parts(const beta_request_t *request, size_t working, numf_t **rounded)
{
    enum {
        PERIOD, IMAGINARY, ABSOLUTE, K, NEGATIVE_TWICE_K, EXPONENTIAL, EXPONENTIAL_MINUS_ONE,
        SINE, COSINE, FIRST, SECOND, DENOMINATOR_REAL, DENOMINATOR_IMAGINARY, NORM,
        NUMERATOR, REAL, IMAG, LOG_DENOMINATOR_REAL, LOG_DENOMINATOR_IMAGINARY,
        WHOLE_TURNS, PHASE, VALUE_COUNT
    };
    numf_t *v[VALUE_COUNT] = {0};
    int status = -1;
    v[PERIOD] = periodic_real(request->sources, working);
    v[IMAGINARY] = numr_float_copy(request->sources + 1, working + 32);
    if (!v[PERIOD] || !v[IMAGINARY]) goto finish;
    bool negative_y = numf_signbit(v[IMAGINARY]);
    v[ABSOLUTE] = numf_scaled(v[IMAGINARY], 0, negative_y, working + 32);
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working);
    v[K] = v[ABSOLUTE] && pi ? numf_binary(v[ABSOLUTE], pi, NUMF_MULTIPLY, working) : NULL;
    v[NEGATIVE_TWICE_K] = v[K] ? numf_scaled(v[K], 1, true, working) : NULL;
    if (!v[NEGATIVE_TWICE_K] || !numf_sincos_pi_work(v[PERIOD], working, v + SINE, v + COSINE)) goto finish;
    v[EXPONENTIAL_MINUS_ONE] = numf_eval_work(NUMF_EXPM1, v[NEGATIVE_TWICE_K], working);
    if (!v[EXPONENTIAL_MINUS_ONE]) goto finish;
    v[FIRST] = numf_with_long(v[EXPONENTIAL_MINUS_ONE], 2, NUMF_ADD, working);
    v[SECOND] = numf_scaled(v[EXPONENTIAL_MINUS_ONE], 0, true, working);
    v[DENOMINATOR_REAL] = v[FIRST] ? numf_binary(v[SINE], v[FIRST], NUMF_MULTIPLY, working) : NULL;
    v[DENOMINATOR_IMAGINARY] = v[SECOND] ?
        numf_binary(v[COSINE], v[SECOND], NUMF_MULTIPLY, working) : NULL;
    if (!v[DENOMINATOR_REAL] || !v[DENOMINATOR_IMAGINARY]) goto finish;
    if (request->logarithmic) {
        bool odd;
        v[WHOLE_TURNS] = integral_real(request->sources, working, &odd);
        if (!v[WHOLE_TURNS]) goto finish;
        if (odd) {
            v[DENOMINATOR_REAL] = numf_scaled_take(v[DENOMINATOR_REAL], 0, true);
            v[DENOMINATOR_IMAGINARY] = numf_scaled_take(v[DENOMINATOR_IMAGINARY], 0, true);
        }
        if (!v[DENOMINATOR_REAL] || !v[DENOMINATOR_IMAGINARY] ||
            !numc_elementary_work_parts(v[DENOMINATOR_REAL], v[DENOMINATOR_IMAGINARY], NUMF_LOG, working,
                                         v + LOG_DENOMINATOR_REAL, v + LOG_DENOMINATOR_IMAGINARY)) goto finish;
        const numf_t *normalisation = numf_constant_borrow(NUMF_CONST_LN_2PI, working);
        v[REAL] = normalisation ? numf_binary(normalisation, v[K], NUMF_SUBTRACT, working) : NULL;
        if (!v[REAL] || !numf_replace(v + REAL,
                numf_binary(v[REAL], v[LOG_DENOMINATOR_REAL], NUMF_SUBTRACT, working))) goto finish;
        v[PHASE] = v[WHOLE_TURNS] ? numf_binary(v[WHOLE_TURNS], pi, NUMF_MULTIPLY, working) : NULL;
        if (!v[PHASE]) goto finish;
        v[IMAG] = numf_binary(v[PHASE], v[LOG_DENOMINATOR_IMAGINARY], NUMF_SUBTRACT, working);
        if (v[IMAG] && negative_y) v[IMAG] = numf_scaled_take(v[IMAG], 0, true);
    } else {
        if (negative_y) v[DENOMINATOR_IMAGINARY] = numf_scaled_take(v[DENOMINATOR_IMAGINARY], 0, true);
        if (!v[DENOMINATOR_IMAGINARY]) goto finish;
        if (!numf_replace(v + FIRST, numf_binary(v[DENOMINATOR_REAL], v[DENOMINATOR_REAL],
                                                 NUMF_MULTIPLY, working)) ||
            !numf_replace(v + SECOND, numf_binary(v[DENOMINATOR_IMAGINARY], v[DENOMINATOR_IMAGINARY],
                                                  NUMF_MULTIPLY, working))) goto finish;
        v[NORM] = numf_binary(v[FIRST], v[SECOND], NUMF_ADD, working);
        if (!v[NORM] || numf_is_zero(v[NORM])) { status = 0; goto finish; }
        if (!numf_replace(v + FIRST, numf_scaled(v[K], 0, true, working))) goto finish;
        v[EXPONENTIAL] = numf_eval_work(NUMF_EXP, v[FIRST], working);
        v[NUMERATOR] = v[EXPONENTIAL] ? numf_binary(pi, v[EXPONENTIAL], NUMF_MULTIPLY, working) : NULL;
        if (!v[NUMERATOR] || !numf_replace(v + NUMERATOR, numf_scaled(v[NUMERATOR], 1, false, working)) ||
            !numf_replace(v + NUMERATOR, numf_binary(v[NUMERATOR], v[NORM], NUMF_DIVIDE, working))) goto finish;
        v[REAL] = numf_binary(v[NUMERATOR], v[DENOMINATOR_REAL], NUMF_MULTIPLY, working);
        v[IMAG] = numf_binary(v[NUMERATOR], v[DENOMINATOR_IMAGINARY], NUMF_MULTIPLY, working);
        if (v[IMAG]) v[IMAG] = numf_scaled_take(v[IMAG], 0, true);
    }
    if (!v[REAL] || !v[IMAG]) goto finish;
    unsigned zeros = request->zero_components;
    for (unsigned part = 0; part < 2; ++part) {
        if ((zeros >> part) & 1) rounded[part] = numf_small(0, request->precision);
        else if (numf_is_zero(v[REAL + part])) { status = 0; goto finish; }
        else rounded[part] = numf_with_precision(v[REAL + part], request->precision);
        if (!rounded[part]) goto finish;
    }
    status = 1;
finish:
    numf_clear(v, VALUE_COUNT);
    if (status < 1) numf_clear(rounded, 2);
    return status;
}

/* A real-axis phase is an integer turn count; keeping it separate makes Gamma signs exact. */
static int axis_log_gamma(const numf_t *real, const numf_t *imaginary, size_t working,
                            size_t capture, beta_log_gamma_t *result)
{
    numf_view_t view;
    if (!numf_borrow(real, &view)) return -1;
    if (!view.count || (view.negative && view.scale >= 0)) return 0;
    if (view.negative) {
        bool negative_gamma;
        numf_t *distance = numf_reflection_distance(real, capture, &negative_gamma, NULL);
        if (!distance) return -1;
        bool separated = numf_top(distance) > numf_top(real) - (__int128)capture + 4;
        numf_free(distance);
        if (!separated) return 0;
        result->turns = numf_integral_round(real, 0);
        if (!result->turns) return -1;
        if (numf_signbit(imaginary)) result->turns = numf_scaled_take(result->turns, 0, true);
        if (!result->turns) return -1;
    }
    result->part[0] = numf_lgamma_value_work(real, working, &result->negative, &result->error);
    result->part[1] = result->part[0] ? numf_small(0, working) : NULL;
    result->enclosed = true;
    return result->part[0] && result->part[1] ? 1 : -1;
}

static int gamma_work(const numf_t *real, const numf_t *imaginary, size_t working,
                       size_t capture, beta_log_gamma_t *result)
{
    if (numf_is_zero(imaginary)) return axis_log_gamma(real, imaginary, working, capture, result);
    int status = numc_lgamma_enclosed_work_parts(real, imaginary, working, result->part, &result->error);
    if (status < 0) return -1;
    result->enclosed = status != 0;
    if (!status && !numc_lgamma_work_parts(real, imaginary, working, result->part)) return -1;
    return 1;
}

/* Independent sum captures avoid treating cancellation between rounded arguments as an identity. */
static int capture_arguments(const beta_request_t *request, size_t working, numf_t **values, size_t *captured)
{
    size_t capture = working + 32;
    for (;;) {
        if (capture > 63872) { errno = ERANGE; return -1; }
        bool valid = true;
        for (unsigned index = 0; index < 4 && valid; ++index) {
            values[index] = numr_float_copy(request->sources + index, capture);
            valid = values[index] != NULL;
        }
        size_t needed = capture;
        for (unsigned part = 0; part < 2 && valid; ++part) {
            bool known = (request->sum_known >> part) & 1;
            values[4 + part] = known ? numr_float_copy(request->sources + 4 + part, capture) :
                numf_binary(values[part], values[2 + part], NUMF_ADD, capture);
            valid = values[4 + part] != NULL;
            if (!valid || known) continue;
            __int128 top = numf_top(values[4 + part]);
            if (top == INT64_MIN) {
                if (capture > SIZE_MAX / 2) { errno = EOVERFLOW; valid = false; break; }
                needed = capture * 2;
            } else {
                __int128 peak = maximum(numf_top(values[part]), numf_top(values[2 + part]));
                __int128 loss = peak > top ? peak - top : 0;
                if (loss > 63872 || working + 40 + loss > 63872) {
                    errno = ERANGE;
                    valid = false;
                    break;
                }
                if ((size_t)(working + 40 + loss) > needed) needed = (size_t)(working + 40 + loss);
            }
        }
        if (!valid) { numf_clear(values, 6); return -1; }
        if (needed <= capture) { *captured = capture; return 1; }
        numf_clear(values, 6);
        capture = needed;
    }
}

/* Form one unrounded logarithm before either a final exponential or either coordinate rounding. */
static int beta_parts(const beta_request_t *request, size_t working, numf_t **rounded)
{
    if (request->reflection) return reflection_parts(request, working, rounded);
    numf_t *arguments[6] = {0}, *work[2] = {0};
    beta_log_gamma_t logs[3] = {0};
    size_t captured;
    int status = capture_arguments(request, working, arguments, &captured);
    if (status < 1) return status;
    bool enclosed = true, negative = false;
    __int128 error = INT64_MIN, peak = 0;
    status = -1;
    for (unsigned index = 0; index < 3; ++index) {
        if (request->conjugate && index == 1) continue;
        int state = gamma_work(arguments[2 * index], arguments[2 * index + 1], working, captured, logs + index);
        if (state < 1) { status = state; goto finish; }
        enclosed &= logs[index].enclosed;
        negative ^= logs[index].negative;
        error = maximum(error, logs[index].error + (request->conjugate && index == 0));
        peak = maximum(peak, maximum(numf_top(logs[index].part[0]), numf_top(logs[index].part[1])));
    }
    if (request->conjugate) {
        work[0] = numf_scaled(logs[0].part[0], 1, false, working);
        work[1] = numf_small(0, working);
    } else {
        for (unsigned part = 0; part < 2; ++part)
            work[part] = numf_binary(logs[0].part[part], logs[1].part[part], NUMF_ADD, working);
    }
    for (unsigned part = 0; part < 2; ++part)
        if (!work[part] || !numf_replace(work + part,
                numf_binary(work[part], logs[2].part[part], NUMF_SUBTRACT, working))) goto finish;
    error = maximum(error + 3, peak - working + 5);
    if (request->logarithmic) {
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working);
        if (!pi) goto finish;
        for (unsigned index = 0; index < 3; ++index) {
            if (!logs[index].turns) continue;
            numf_t *phase = numf_binary(logs[index].turns, pi, NUMF_MULTIPLY, working);
            if (!phase) goto finish;
            error = maximum(error, numf_top(phase) - working + 5);
            numf_t *combined = numf_binary(work[1], phase, index == 2 ? NUMF_SUBTRACT : NUMF_ADD, working);
            numf_free(phase);
            if (!numf_replace(work + 1, combined)) goto finish;
        }
    } else {
        if (enclosed && error >= -3) { status = 0; goto finish; }
        numf_t *exponential[2] = {0};
        bool valid;
        if (request->conjugate) {
            exponential[0] = numf_eval_work(NUMF_EXP, work[0], working);
            exponential[1] = exponential[0] ? numf_small(0, working) : NULL;
            valid = exponential[0] && exponential[1];
        } else valid = numc_elementary_work_parts(work[0], work[1], NUMF_EXP, working,
                                                   exponential, exponential + 1);
        numf_clear(work, 2);
        work[0] = exponential[0]; work[1] = exponential[1];
        if (!valid) goto finish;
        error += maximum(numf_top(work[0]), numf_top(work[1])) + 8;
        if (negative) {
            work[0] = numf_scaled_take(work[0], 0, true);
            work[1] = numf_scaled_take(work[1], 0, true);
            if (!work[0] || !work[1]) goto finish;
        }
    }
    unsigned zeros = request->zero_components;
    for (unsigned part = 0; part < 2; ++part) {
        if ((zeros >> part) & 1) rounded[part] = numf_small(0, request->precision);
        else if (!enclosed && numf_is_zero(work[part])) { status = 0; goto finish; }
        else if (enclosed) {
            int state = numf_round_absolute(work[part], error + 2, request->precision, rounded + part);
            if (state < 1) { status = state; goto finish; }
        } else rounded[part] = numf_with_precision(work[part], request->precision);
        if (!rounded[part]) goto finish;
    }
    status = enclosed ? 2 : 1;
finish:
    numf_clear(arguments, 6); numf_clear(work, 2);
    for (unsigned index = 0; index < 3; ++index) clear_log_gamma(logs + index);
    if (status < 1) numf_clear(rounded, 2);
    return status;
}

static void *beta_workspace(void *context)
{
    const beta_request_t *request = context;
    numf_t *previous[2] = {0};
    numc_t *result = NULL;
    size_t initial = 96 + 4 * (64u - (unsigned)__builtin_clzll(request->precision + 1024));
    for (unsigned index = 0; index < 4; ++index) {
        numf_t *probe = numr_float_copy(request->sources + index, 64);
        if (!probe) return NULL;
        __int128 top = numf_top(probe), needed = initial;
        numf_free(probe);
        if (top != INT64_MIN) {
            if (request->reflection || request->integer_real[0]) {
                if (index == 1 && top > 0) needed = maximum(needed, top + 64);
            } else {
                if (!(index & 1) && top > 0) needed = maximum(needed, top + 64);
                if ((index & 1) && top < -16) needed = maximum(needed, 64 - 2 * top);
            }
        }
        if (needed > 32768) { errno = ERANGE; return NULL; }
        initial = (size_t)needed;
    }
    for (size_t extra = initial; extra <= 32768 && request->precision <= 63840 - extra; extra *= 2) {
        numf_t *rounded[2] = {0};
        static int (*const evaluators[])(const beta_request_t *, size_t, numf_t **) = {
            beta_parts, integer_pair_parts
        };
        int status = evaluators[request->integer_real[0] != 0](request, request->precision + extra, rounded);
        if (status < 0) break;
        bool accepted = status == 2 || (status == 1 &&
            numf_same_rounding(previous[0], rounded[0]) && numf_same_rounding(previous[1], rounded[1]));
        numf_clear(previous, 2);
        if (accepted) {
            result = numc_capture_floats(rounded[0], rounded[1]);
            if (result && request->bounded) *request->bounded = status == 2;
            numf_clear(rounded, 2);
            break;
        }
        previous[0] = rounded[0]; previous[1] = rounded[1];
        errno = ERANGE;
    }
    numf_clear(previous, 2);
    return result;
}

/* Preserve the original components and mathematical identity proofs throughout all private retries. */
numc_t *numc_beta_parts(const numr_t sources[6], unsigned sum_known, unsigned zero_components,
                        bool conjugate, bool reflection, bool logarithmic, size_t precision, bool *bounded)
{
    if (!sources || sum_known > 3 || zero_components > 3 || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    for (unsigned index = 0; index < 6; ++index) {
        if ((index < 4 || ((sum_known >> (index - 4)) & 1)) && numr_kind(sources + index) == NUMR_INVALID) {
            errno = EINVAL;
            return NULL;
        }
    }
    if (precision > 63680) { errno = ERANGE; return NULL; }
    beta_request_t request = {.sources = sources, .sum_known = sum_known, .zero_components = zero_components,
                              .conjugate = conjugate, .reflection = reflection, .logarithmic = logarithmic,
                              .precision = precision, .bounded = bounded};
    return numf_workspace_run(beta_workspace, &request);
}

/* Short positive integral real parts use a source-preserving hyperbolic identity instead of Gamma calls. */
numc_t *numc_beta_integer_pair(const numr_t sources[4], unsigned first, unsigned second,
                               unsigned zero_components, bool logarithmic, size_t precision)
{
    if (!sources || !first || !second || first > 8 || second > 8 || first + second > 8 ||
        zero_components > 3 || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    if (precision > 63680) { errno = ERANGE; return NULL; }
    number_t factorial = num_factorial((unsigned long)first + second - 1);
    numc_t *result = NULL;
    if (num_is_valid(factorial)) {
        beta_request_t request = {.sources = sources, .zero_components = zero_components,
                                  .conjugate = first == second, .logarithmic = logarithmic,
                                  .precision = precision, .integer_real = {first, second}, .factorial = factorial};
        result = numf_workspace_run(beta_workspace, &request);
    }
    num_destroy(&factorial);
    return result;
}
