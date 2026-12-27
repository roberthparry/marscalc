/**
 * @file numf_expint_inverse.c
 * @brief Isolated native positive-root Ei/E1 inversion with progressive Newton work and residual certification.
 *
 * For h<=min(x/2,1/2), either derivative exp(+/-x)/x changes by less than a factor of four
 * throughout [x-h,x+h]. A residual below h times a proved derivative lower bound divided by four
 * establishes a local root bracket and bounds its distance by four residuals over that lower bound.
 * Explicit forward radii and original-target capture enter the residual; successive agreement only
 * schedules wider work and never establishes correctness. No reference numerical engine is called.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    numr_t source;
    size_t precision;
    bool complement;
} request_t;

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static numf_t *half(size_t precision)
{
    uint64_t one = 1;
    return numf_from_words(&one, 1, -1, false, precision);
}

static numf_t *seed(const numf_t *target, bool complement, size_t precision)
{
    numf_view_t view;
    if (!numf_borrow(target, &view))
        return NULL;
    __int128 top = numf_top(target);
    numf_t *v[3] = {0}, *result = NULL;
    if ((complement && top >= 1) || (!complement && view.count && view.negative)) {
        const numf_t *euler = numf_constant_borrow(NUMF_CONST_EULER_MASCHERONI, precision);
        v[0] = complement ? numf_scaled(target, 0, true, precision) : numf_with_precision(target, precision);
        v[1] = v[0] && euler ? numf_binary(v[0], euler, NUMF_SUBTRACT, precision) : NULL;
        result = v[1] ? numf_eval_work(NUMF_EXP, v[1], precision) : NULL;
    } else if ((complement && top < -1) || (!complement && top > 2)) {
        v[0] = numf_eval_work(NUMF_LOG, target, precision);
        if (v[0] && complement)
            v[0] = numf_scaled_take(v[0], 0, true);
        v[1] = v[0] ? numf_eval_work(NUMF_LOG, v[0], precision) : NULL;
        result = v[1] ? numf_binary(v[0], v[1], complement ? NUMF_SUBTRACT : NUMF_ADD, precision) : NULL;
    } else
        result = half(precision);
    numf_clear(v, 3);
    return result;
}

static int forward(const numf_t *x, bool complement, size_t working, numf_t **value, __int128 *error)
{
    numf_t *opposite = complement ? numf_scaled(x, 0, true, working + 32) : NULL;
    if (complement && !opposite)
        return -1;
    int status = numf_expint_work(complement ? opposite : x, working, value, error);
    numf_free(opposite);
    /* Asymptotic work can enclose a value without resolving this Newton stage. Once its
     * least term is insufficient, cross that selector's ceiling and reserve the same
     * cancellation budget as the owning forward family before using a correction. */
    __int128 top = numf_top(x);
    if (status > 0 && *error > numf_top(*value) - working + 16 && top >= 3 && top <= 12) {
        size_t radius = (size_t)1 << (unsigned)top;
        size_t expanded = working + (complement ? 4 : 2) * radius + 64;
        numf_free(*value);
        *value = NULL;
        if (expanded > 65504) {
            errno = ERANGE;
            return 0;
        }
        numf_t *captured = numf_scaled(x, 0, complement, expanded + 32);
        status = captured ? numf_expint_work(captured, expanded, value, error) : -1;
        numf_free(captured);
    }
    if (status > 0 && complement) {
        *value = numf_scaled_take(*value, 0, true);
        if (!*value)
            status = -1;
    }
    return status;
}

static numf_t *slope(const numf_t *x, bool complement, size_t precision)
{
    numf_t *argument = complement ? numf_scaled(x, 0, true, precision) : NULL;
    if (complement && !argument)
        return NULL;
    numf_t *exponential = numf_eval_work(NUMF_EXP, complement ? argument : x, precision);
    numf_t *result = exponential ? numf_binary(exponential, x, NUMF_DIVIDE, precision) : NULL;
    numf_free(argument);
    numf_free(exponential);
    return complement ? numf_scaled_take(result, 0, true) : result;
}

static int certify(const numf_t *x, const numf_t *target, const numf_t *value,
                    const numf_t *residual, const numf_t *derivative, __int128 forward_error,
                    size_t precision, numf_t **result)
{
    size_t working = numf_precision(x);
    __int128 top = numf_top(x), derivative_top = numf_top(derivative);
    if (top == INT64_MIN || derivative_top == INT64_MIN || top > 20)
        return 0;
    /* At >=96 bits and x<2^20, the native exponential and quotient budget is
     * below half the derivative. Its exact magnitude is therefore >=2^(top-2). */
    __int128 lower = derivative_top - 2;
    __int128 radius = maximum(numf_top(residual), forward_error);
    radius = maximum(radius, numf_top(target) - working + 2);
    radius = maximum(radius, maximum(numf_top(value), numf_top(target)) - working + 3) + 2;
    __int128 local = top - 2 < -1 ? top - 2 : -1;
    if (radius - lower >= local - 2)
        return 0;
    __int128 root_error = radius - lower + 2;
    __int128 allowance = root_error - top + working;
    return allowance > UINT_MAX ? 0 :
        numf_round_relative(x, allowance < 0 ? 0 : (unsigned)allowance, precision, result);
}

static int solve(const numr_t *original, bool complement, size_t precision,
                    size_t goal, numf_t **result)
{
    numf_t *x = NULL;
    int status = -1;
    size_t stage = 32;
    for (;;) {
        size_t bits = stage + 64;
        numf_t *owned = NULL;
        const numf_t *captured = numr_float_operand(original, bits, &owned);
        numf_t *target = captured ? numf_with_precision(captured, bits) : NULL;
        numf_free(owned);
        if (!target)
            goto finish;
        if (!x)
            x = seed(target, complement, bits);
        else if (!numf_replace(&x, numf_with_precision(x, bits))) {
            numf_free(target);
            goto finish;
        }
        if (!x) {
            numf_free(target);
            goto finish;
        }
        bool advanced = false;
        for (unsigned iteration = 0; iteration < 64; ++iteration) {
            numf_t *v[5] = {0};
            __int128 error;
            int work = forward(x, complement, bits - 32, v, &error);
            if (work <= 0) {
                if (!work)
                    errno = ERANGE;
                numf_clear(v, 5);
                numf_free(target);
                goto finish;
            }
            v[1] = numf_binary(v[0], target, NUMF_SUBTRACT, bits);
            v[2] = v[1] ? slope(x, complement, bits) : NULL;
            if (!v[2]) {
                numf_clear(v, 5);
                numf_free(target);
                goto finish;
            }
            if (bits >= precision + 16) {
                status = certify(x, target, v[0], v[1], v[2], error, precision, result);
                if (status) {
                    numf_clear(v, 5);
                    numf_free(target);
                    goto finish;
                }
                status = -1;
            }
            v[3] = numf_binary(v[1], v[2], NUMF_DIVIDE, bits);
            numf_view_t correction;
            if (!v[3] || !numf_borrow(v[3], &correction)) {
                numf_clear(v, 5);
                numf_free(target);
                goto finish;
            }
            bool close = numf_top(v[3]) <= numf_top(x) - stage - 4;
            if (numf_top(v[3]) >= numf_top(x) - 1 &&
                !numf_replace(v + 3, numf_scaled(x, -1, correction.negative, bits))) {
                numf_clear(v, 5);
                numf_free(target);
                goto finish;
            }
            v[4] = numf_binary(x, v[3], NUMF_SUBTRACT, bits);
            if (!v[4]) {
                numf_clear(v, 5);
                numf_free(target);
                goto finish;
            }
            close |= numf_same_rounding(x, v[4]);
            numf_free(x);
            x = v[4];
            v[4] = NULL;
            numf_clear(v, 5);
            if (close) {
                advanced = true;
                break;
            }
        }
        numf_free(target);
        if (!advanced) {
            errno = ERANGE;
            goto finish;
        }
        if (stage == goal) {
            status = 0;
            goto finish;
        }
        stage = stage > goal / 2 ? goal : stage * 2;
    }
finish:
    numf_free(x);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    for (size_t extra = 64; extra <= 16384; extra *= 2) {
        if (request->precision > 65472 - extra) {
            errno = ERANGE;
            return NULL;
        }
        numf_t *result = NULL;
        int status = solve(&request->source, request->complement, request->precision,
                            request->precision + extra, &result);
        if (status < 0)
            return NULL;
        if (status > 0) {
            if (!numf_escape(&result)) {
                numf_free(result);
                return NULL;
            }
            return result;
        }
    }
    errno = ERANGE;
    return NULL;
}

static numf_t *root_value(const numr_t *source, size_t precision, bool complement)
{
    request_t request = {.source = *source, .precision = precision, .complement = complement};
    return numf_workspace_run(evaluate, &request);
}

static void *logarithmic_evaluate(void *context)
{
    const request_t *request = context;
    for (size_t extra = 64; extra <= 16384; extra *= 2) {
        if (request->precision > 65440 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t root_precision = request->precision + extra, working = root_precision + 32;
        numf_t *root = root_value(&request->source, root_precision, false);
        numf_t *value = root ? numf_eval_work(NUMF_EXP, root, working) : NULL, *rounded = NULL;
        if (!value) {
            numf_free(root);
            return NULL;
        }
        __int128 input = numf_top(root);
        unsigned length = 64u - (unsigned)__builtin_clzll(working);
        __int128 radius = maximum(input + 34, 32 + 2 * length) + 3;
        int status = input == INT64_MIN || input - root_precision >= -2 || radius > UINT_MAX ? 0 :
            numf_round_relative(value, (unsigned)radius, request->precision, &rounded);
        numf_free(root);
        numf_free(value);
        if (status < 0)
            return NULL;
        if (status > 0) {
            if (!numf_escape(&rounded)) {
                numf_free(rounded);
                return NULL;
            }
            return rounded;
        }
    }
    errno = ERANGE;
    return NULL;
}

static numf_t *capture(const numr_t *source, size_t precision, bool complement, bool logarithmic)
{
    if (numr_kind(source) == NUMR_INVALID || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (complement && numr_sign(source) <= 0) {
        errno = EDOM;
        return NULL;
    }
    request_t request = {.source = *source, .precision = precision, .complement = complement};
    return numf_workspace_run(logarithmic ? logarithmic_evaluate : evaluate, &request);
}

/* Regenerate the original real target before every native residual-enclosed refinement stage. */
numf_t *numf_expint_inverse(const numr_t *source, bool complement, size_t precision)
{
    return capture(source, precision, complement, false);
}

/* Enclose the positive Ei root before the guarded exponential and single final Li-inverse rounding. */
numf_t *numf_logint_inverse(const numr_t *source, size_t precision)
{
    return capture(source, precision, false, true);
}
