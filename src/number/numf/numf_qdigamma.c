/**
 * @file numf_qdigamma.c
 * @brief Native real q-digamma series with cancellation-safe pole and reciprocal-base work.
 *
 * The q-Gamma logarithmic derivative is accumulated using positive geometric powers. A geometric
 * remainder determines termination independently of rounded sum stagnation. Negative arguments use
 * original pole offsets with expm1, and bases above one use the reciprocal identity. Wider public
 * evaluations must agree after final rounding; this is experimental agreement, not a universal proof.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct {
    const numr_t *sources;
    size_t precision;
    unsigned shifts;
    bool reciprocal;
    unsigned step;
    unsigned start;
} request_t;

static int sign(const numf_t *source)
{
    numf_view_t view;
    return numf_borrow(source, &view) && view.count ? (view.negative ? -1 : 1) : 0;
}

/* A difference of a named identity is a snapshot; recapture the identity itself on every retry. */
static numf_t *base_logarithm(const request_t *request, const numf_t *base, const numf_t *delta, size_t precision)
{
    return !request->step && !numr_is_named(request->sources) && sign(delta) && numf_top(delta) < 0 ?
        numf_eval_work(NUMF_LOG1P, delta, precision) : numf_eval_work(NUMF_LOG, base, precision);
}

/* The existing160-bit logarithm enclosure is ample for the short paths' final error allowances. */
static numf_t *bounded_logarithm(const numf_t *source, size_t precision)
{
    numf_t *value = NULL;
    __int128 radius;
    int status = numf_log_wide_value_work(source, &value, &radius);
    return status ? (status > 0 ? value : NULL) : numf_eval_work(NUMF_LOG, source, precision);
}

/* Here input exponents are below17; the shared126-grid absolute log error is below2^-118.
 * Conversion to106-bit work and all subsequent amplification fit the short series'2^-84 allowance. */
static numf_t *short_logarithm(const numf_t *source, size_t precision)
{
    numf_t *value = NULL;
    __int128 radius;
    int status = numf_log_short_value_work(source, &value, &radius);
    return status ? (status > 0 ? value : NULL) : numf_eval_work(NUMF_LOG, source, precision);
}

static numf_t *bounded_exponential(const numf_t *source, size_t precision)
{
    uint64_t words[2];
    int64_t scale;
    int status = numf_exponential_pair_value_work(source, false, words, &scale);
    if (!status) return numf_eval_work(NUMF_EXP, source, precision);
    return status > 0 ? numf_from_words(words, words[1] ? 2 : words[0] != 0, scale, false, precision) : NULL;
}

/* On[1/2,2], thirteen atanh terms leave less than2^-44 logarithm remainder. Ordinary binary64
 * rounding and input capture are covered separately by the much wider2^-30 final allowance. */
static double low_logarithm(double x)
{
    double y = (x - 1) / (x + 1), square = y * y, power = y, sum = y;
    for (unsigned n = 3; n <= 25; n += 2) { power *= square; sum += power / n; }
    return 2 * sum;
}

/* For t>0, 0<1/(1-exp(-t))-1/t-1/2<t/12. Summing the resulting geometric powers bounds
 * psi_q(z) between C-L^2*p/(12*(1-p)^2) and C, where C=log((1-p)/(1-q))+L*p/(2*(1-p)).
 * At z=1/2 the logarithmic ratio is -log(1+sqrt(q)); no exponential or long series is required. */
static int low_half_interval(const request_t *request, numf_t **result)
{
    if (request->precision > 4 || request->shifts || numr_is_named(request->sources + 4) ||
        fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 0;
    numr_t half = num_real_borrow(NUM_HALF);
    numr_t difference = numr_binary(request->sources + 4, &half, NUMR_SUBTRACT, 96);
    if (!numr_kind(&difference)) return -1;
    bool equal = numr_is_zero(&difference);
    numr_destroy(&difference);
    if (!equal) return 0;
    numf_t *input = numr_float_copy(request->sources, 96), *value = NULL;
    if (!input) return -1;
    double original = numf_to_double(input), q = request->reciprocal ? 1 / original : original;
    int status = 0;
    if (q >= .5 && q <= .9375) {
        double root = sqrt(q), gap = 1 - root, logarithm = low_logarithm(q);
        double centre = -low_logarithm(1 + root) + logarithm * root / (2 * gap);
        double remainder = logarithm * logarithm * root / (12 * gap * gap);
        if (request->reciprocal) centre += logarithm;
        double midpoint = centre - remainder / 2, radius = remainder / 2 + 0x1p-30;
        int exponent;
        frexp(radius, &exponent);
        value = numf_from_qfloat((qfloat_t){midpoint, 0}, 53);
        status = value ? numf_round_absolute_persistent(value, exponent, request->precision, result) : -1;
    }
    numf_free(input); numf_free(value);
    return status;
}

/* Away from a pole, a positive exponent is evaluated through exp(-u) to avoid overflow. */
static numf_t *pole_term(const numf_t *logarithm, const numf_t *offset, size_t precision)
{
    numf_t *product = numf_binary(logarithm, offset, NUMF_MULTIPLY, precision);
    numf_t *one = numf_small(1, precision), *denominator = NULL, *result = NULL;
    if (product && one) {
        if (sign(product) > 0) {
            numf_t *negative = numf_scaled(product, 0, true, precision);
            denominator = negative ? numf_eval_work(NUMF_EXPM1, negative, precision) : NULL;
            numf_free(negative);
            if (denominator) result = numf_binary(one, denominator, NUMF_DIVIDE, precision);
        } else {
            denominator = numf_eval_work(NUMF_EXPM1, product, precision);
            numf_t *quotient = denominator ? numf_binary(one, denominator, NUMF_DIVIDE, precision) : NULL;
            numf_t *sum = quotient ? numf_binary(one, quotient, NUMF_ADD, precision) : NULL;
            if (sum) result = numf_scaled(sum, 0, true, precision);
            numf_free(quotient); numf_free(sum);
        }
    }
    numf_free(product); numf_free(one); numf_free(denominator);
    return result;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    size_t precision = request->precision;
    numf_t *input[6] = {0}, *one = numf_small(1, precision), *logarithm = NULL;
    numf_t *base = NULL, *gap = NULL, *power = NULL, *sum = NULL, *result = NULL;
    for (unsigned i = 0; i < 6; ++i) {
        input[i] = numr_float_copy(request->sources + i, precision);
        if (!input[i]) goto finish;
    }
    if (!one) goto finish;
    if (request->shifts && numr_is_named(request->sources + 4)) {
        numf_t *shift = numf_small(request->shifts, precision);
        bool ok = shift && numf_replace(input + 2, numf_binary(input[4], shift, NUMF_ADD, precision)) &&
                  numf_replace(input + 3, numf_binary(input[2], one, NUMF_SUBTRACT, precision));
        numf_free(shift);
        if (!ok) goto finish;
    }
    logarithm = base_logarithm(request, input[0], input[1], precision);
    if (!logarithm) goto finish;
    if (request->reciprocal && !numf_replace(&logarithm, numf_scaled(logarithm, 0, true, precision))) goto finish;
    if (!sign(logarithm)) { errno = ERANGE; goto finish; }
    base = request->reciprocal ? numf_binary(one, input[0], NUMF_DIVIDE, precision) :
                                numf_with_precision(input[0], precision);
    gap = numf_eval_work(NUMF_EXPM1, logarithm, precision);
    if (!base || !gap || !numf_replace(&gap, numf_scaled(gap, 0, true, precision))) goto finish;
    if (numf_top(base) < 0) {
        numf_t *negative = numf_scaled(base, 0, true, precision);
        sum = negative ? numf_eval_work(NUMF_LOG1P, negative, precision) : NULL;
        numf_free(negative);
    } else sum = numf_eval_work(NUMF_LOG, gap, precision);
    if (!sum || !numf_replace(&sum, numf_scaled(sum, 0, true, precision))) goto finish;
    numf_t *exponent = numf_binary(logarithm, input[2], NUMF_MULTIPLY, precision);
    power = exponent ? numf_eval_work(NUMF_EXP, exponent, precision) : NULL;
    numf_free(exponent);
    if (!power) goto finish;
    bool done = false;
    for (unsigned long k = 0; k < 1000000; ++k) {
        numf_t *denominator = numf_binary(one, power, NUMF_SUBTRACT, precision);
        if (!denominator) goto finish;
        if (!sign(denominator)) {
            if (k) { numf_free(denominator); errno = ERANGE; goto finish; }
            /* q^z rounded to one; recompute its small denominator without cancellation. */
            numf_t *term = pole_term(logarithm, input[2], precision);
            numf_free(denominator);
            if (!term || !numf_replace(&term, numf_binary(logarithm, term, NUMF_MULTIPLY, precision)) ||
                !numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, precision))) {
                numf_free(term); goto finish;
            }
            numf_free(term);
        } else {
            numf_t *term = numf_binary(power, denominator, NUMF_DIVIDE, precision);
            numf_free(denominator);
            if (!term || !numf_replace(&term, numf_binary(logarithm, term, NUMF_MULTIPLY, precision)) ||
                !numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, precision))) {
                numf_free(term); goto finish;
            }
            numf_free(term);
        }
        if (!numf_replace(&power, numf_binary(power, base, NUMF_MULTIPLY, precision))) goto finish;
        /* Once power < 1/2, omitted terms have magnitude below 2*|log(q)|*power/(1-q). */
        if (numf_top(power) < 0 &&
            numf_top(logarithm) + numf_top(power) - numf_top(gap) + 3 <
                numf_top(sum) - (__int128)precision - 8) { done = true; break; }
    }
    if (!done) { errno = ERANGE; goto finish; }
    for (unsigned j = 0; j < request->shifts; ++j) {
        numf_t *index = numf_small((long)j, precision);
        numf_t *offset = index ? numf_binary(input[3], index, NUMF_SUBTRACT, precision) : NULL;
        numf_t *term = offset ? pole_term(logarithm, offset, precision) : NULL;
        numf_free(index); numf_free(offset);
        if (!term || !numf_replace(&term, numf_binary(logarithm, term, NUMF_MULTIPLY, precision)) ||
            !numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, precision))) {
            numf_free(term); goto finish;
        }
        numf_free(term);
    }
    if (request->reciprocal) {
        numf_t *three = numf_small(3, precision);
        numf_t *half = three ? numf_scaled(three, -1, false, precision) : NULL;
        numf_t *shifted = numr_is_named(request->sources + 4) ?
            (half ? numf_binary(input[4], half, NUMF_SUBTRACT, precision) : NULL) :
            numf_with_precision(input[5], precision);
        numf_t *correction = shifted ? numf_binary(shifted, logarithm, NUMF_MULTIPLY, precision) : NULL;
        numf_free(three); numf_free(half); numf_free(shifted);
        if (!correction || !numf_replace(&sum, numf_binary(sum, correction, NUMF_SUBTRACT, precision))) {
            numf_free(correction); goto finish;
        }
        numf_free(correction);
    }
    result = sum; sum = NULL;
    if (!numf_escape(&result)) { numf_free(result); result = NULL; }
finish:
    numf_clear(input, 6);
    numf_free(one); numf_free(logarithm); numf_free(base); numf_free(gap);
    numf_free(power); numf_free(sum);
    return result;
}

/* Capture the original real operands inside one disposable finite workspace. */
static int binary_series(const request_t *request, numf_t **result)
{
    if (!request->step || !request->start || request->precision > 106) return 0;
    if (request->start > 126) {
        const uint64_t word = 1;
        numf_t *base = numf_from_words(&word, 1, -(int64_t)request->step, false, 160);
        numf_t *one = numf_small(1, 160), *gap = base && one ? numf_binary(one, base, NUMF_SUBTRACT, 160) : NULL;
        numf_t *value = gap ? bounded_logarithm(gap, 160) : NULL;
        int status = -1;
        if (value && numf_replace(&value, numf_scaled(value, 0, true, 160))) {
            __int128 radius = -(__int128)request->start +
                (32u - (unsigned)__builtin_clz(request->step)) + 3;
            if (radius < -144) radius = -144;
            status = request->reciprocal ? 0 :
                numf_round_absolute_persistent(value, radius, request->precision, result);
        }
        numf_free(base); numf_free(one); numf_free(gap); numf_free(value);
        return status;
    }
    size_t working = request->precision + 64;
    const unsigned fractional = 126;
    unsigned __int128 unit = (unsigned __int128)1 << fractional, sum = 0;
    unsigned terms = 0;
    for (unsigned m = request->start; m <= fractional; m += request->step) {
        sum += m < 64 ? unit / ((UINT64_C(1) << m) - 1) : (unsigned __int128)1 << (fractional - m);
        ++terms;
    }
    uint64_t words[] = {(uint64_t)sum, (uint64_t)(sum >> 64)};
    numf_t *value = numf_from_words(words, words[1] ? 2 : words[0] != 0, -126, false, working);
    numf_t *logarithm = numf_constant_work(NUMF_CONST_LN2, working), *base = NULL, *gap = NULL;
    numf_t *factor = numf_small((long)request->step, working), *answer = NULL, *one = numf_small(1, working);
    int status = -1;
    if (!value || !logarithm || !factor || !one ||
        !numf_replace(&logarithm, numf_binary(logarithm, factor, NUMF_MULTIPLY, working)) ||
        !numf_replace(&logarithm, numf_scaled(logarithm, 0, true, working))) goto finish;
    uint64_t word = 1;
    base = numf_from_words(&word, 1, -(int64_t)request->step, false, working);
    gap = base ? numf_binary(one, base, NUMF_SUBTRACT, working) : NULL;
    answer = gap ? bounded_logarithm(gap, working) : NULL;
    if (!answer || !numf_replace(&answer, numf_scaled(answer, 0, true, working)) ||
        !numf_replace(&value, numf_binary(value, logarithm, NUMF_MULTIPLY, working)) ||
        !numf_replace(&answer, numf_binary(answer, value, NUMF_ADD, working))) goto finish;
    __int128 radius = numf_top(logarithm) - fractional +
        (64u - (unsigned)__builtin_clzll((uint64_t)terms + 2)) + 3;
    __int128 arithmetic = numf_top(value) - (__int128)working + 10;
    if (arithmetic > radius) radius = arithmetic;
    arithmetic = numf_top(answer) - (__int128)working + 10;
    if (arithmetic > radius) radius = arithmetic;
    if (request->reciprocal) {
        numf_t *original = numr_float_copy(request->sources + 4, working), *three = numf_small(3, working);
        numf_t *half = three ? numf_scaled(three, -1, false, working) : NULL;
        numf_t *offset = original && half ? numf_binary(original, half, NUMF_SUBTRACT, working) : NULL;
        numf_t *correction = offset ? numf_binary(offset, logarithm, NUMF_MULTIPLY, working) : NULL;
        numf_free(original); numf_free(three); numf_free(half); numf_free(offset);
        if (!correction || !numf_replace(&answer, numf_binary(answer, correction, NUMF_SUBTRACT, working))) {
            numf_free(correction); goto finish;
        }
        numf_free(correction);
        radius += 1;
    }
    status = numf_round_absolute_persistent(answer, radius, request->precision, result);
finish:
    numf_free(value); numf_free(logarithm); numf_free(base); numf_free(gap);
    numf_free(factor); numf_free(answer); numf_free(one);
    return status;
}

/* A proved reciprocal binary base halves or shifts the fixed-grid power exactly. Quotients use
 * caller-owned word spans; no numerical owner is created inside the series. The first denominator
 * is at least1/16 and all later denominators exceed1/2. Power-grid and quotient errors total less
 * than2^12 grid units through124 terms, including the omitted geometric tail. */
static int binary_power_series(const request_t *request, numf_t **result)
{
    if (!request->step || request->shifts || request->precision > 106) return 0;
    size_t working = request->precision + 64;
    numf_t *argument = numr_float_copy(request->sources + 4, working);
    numf_t *logarithm = numf_constant_work(NUMF_CONST_LN2, working), *factor = numf_small(request->step, working);
    numf_t *power = NULL, *product = NULL, *one = numf_small(1, working), *base = NULL, *gap = NULL;
    numf_t *sum_value = NULL, *answer = NULL;
    int status = -1;
    if (!argument || !logarithm || !factor || !one ||
        !numf_replace(&logarithm, numf_binary(logarithm, factor, NUMF_MULTIPLY, working)) ||
        !numf_replace(&logarithm, numf_scaled(logarithm, 0, true, working))) goto finish;
    product = numf_binary(logarithm, argument, NUMF_MULTIPLY, working);
    power = product ? bounded_exponential(product, working) : NULL;
    if (!power) goto finish;
    numf_view_t view;
    uint64_t digits[2];
    if (!numf_borrow(power, &view)) goto finish;
    if (view.negative || numf_top(power) > 0) { status = 0; goto finish; }
    if (!numf_series_import_pair124(digits, &view)) goto finish;
    unsigned __int128 current = (unsigned __int128)digits[1] << 64 | digits[0];
    const unsigned __int128 unit = (unsigned __int128)1 << 124;
    if (current >= unit - (unit >> 4)) { status = 0; goto finish; }
    unsigned __int128 sum = 0;
    for (unsigned k = 0; current && k < 125; ++k) {
        unsigned __int128 divisor = unit - current;
        uint64_t dividend[] = {0, (uint64_t)current << 60,
            ((uint64_t)(current >> 64) << 60) | ((uint64_t)current >> 4), (uint64_t)(current >> 64) >> 4};
        uint64_t quotient[3] = {0}, remainder[2];
        size_t count = 4;
        while (count > 2 && !dividend[count - 1]) --count;
        size_t length = num_integer_divide_pair_words(quotient, remainder, dividend, count, divisor);
        if (length > 2) { errno = EOVERFLOW; goto finish; }
        sum += (unsigned __int128)quotient[1] << 64 | quotient[0];
        current >>= request->step;
    }
    uint64_t sum_words[] = {(uint64_t)sum, (uint64_t)(sum >> 64)};
    sum_value = numf_from_words(sum_words, sum_words[1] ? 2 : sum_words[0] != 0, -124, false, working);
    uint64_t word = 1;
    base = numf_from_words(&word, 1, -(int64_t)request->step, false, working);
    gap = base ? numf_binary(one, base, NUMF_SUBTRACT, working) : NULL;
    answer = gap ? bounded_logarithm(gap, working) : NULL;
    if (!sum_value || !answer || !numf_replace(&answer, numf_scaled(answer, 0, true, working)) ||
        !numf_replace(&sum_value, numf_binary(sum_value, logarithm, NUMF_MULTIPLY, working)) ||
        !numf_replace(&answer, numf_binary(answer, sum_value, NUMF_ADD, working))) goto finish;
    __int128 radius = numf_top(logarithm) - 124 + 12;
    __int128 arithmetic = numf_top(answer) - (__int128)working + 12;
    if (arithmetic > radius) radius = arithmetic;
    if (request->reciprocal) {
        numf_t *three = numf_small(3, working), *half = three ? numf_scaled(three, -1, false, working) : NULL;
        numf_t *offset = half ? numf_binary(argument, half, NUMF_SUBTRACT, working) : NULL;
        numf_t *correction = offset ? numf_binary(offset, logarithm, NUMF_MULTIPLY, working) : NULL;
        numf_free(three); numf_free(half); numf_free(offset);
        if (!correction || !numf_replace(&answer, numf_binary(answer, correction, NUMF_SUBTRACT, working))) {
            numf_free(correction); goto finish;
        }
        numf_free(correction);
        radius += 1;
    }
    status = numf_round_absolute_persistent(answer, radius, request->precision, result);
finish:
    numf_free(argument); numf_free(logarithm); numf_free(factor); numf_free(power); numf_free(product);
    numf_free(one); numf_free(base); numf_free(gap); numf_free(sum_value); numf_free(answer);
    return status;
}

/* Native double-double arithmetic supplies two bounded short-precision regions. The wider ordinary
 * region separates denominators by1/128 and caps the initial power at65536. The near-one region
 * uses positive arguments at least1/4, reduced bases at most1023/1024, denominators above2^-12
 * and fewer than2^17 terms. Its absolute weighted sum is below16 by the integral bound
 * a*p/(1-p)-log(1-p), with a=-log(q). Propagated power and arithmetic errors stay below2^-62;
 * the ordinary region retains2^-64. Other host modes and ambiguous endpoints use wider work. */
static int qfloat_series(const request_t *request, numf_t **result)
{
    if (request->precision > 53 || fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0) return 0;
    const size_t working = 160;
    numf_t *owned[2] = {0};
    const numf_t *input[2] = {numr_float_operand(request->sources, working, owned),
        numr_float_operand(request->sources + 4, working, owned + 1)};
    numf_t *one = numf_small(1, working), *reciprocal_base = NULL, *gap = NULL, *logarithm = NULL;
    const numf_t *base = input[0];
    numf_t *gap_log = NULL, *product = NULL, *power = NULL;
    int status = -1;
    if (!input[0] || !input[1] || !one) goto finish;
    double argument = numf_to_double(input[1]);
    double original_base = numf_to_double(input[0]);
    double reduced = request->reciprocal ? 1 / original_base : original_base;
    bool near_one = reduced > .9375;
    if (!isfinite(argument) || argument < (near_one ? .25 : -4) || argument > 32 ||
        reduced < 0x1p-16 || reduced > 1023.0 / 1024) {
        status = 0; goto finish;
    }
    logarithm = short_logarithm(input[0], working);
    if (request->reciprocal) {
        reciprocal_base = numf_binary(one, input[0], NUMF_DIVIDE, working);
        base = reciprocal_base;
    }
    if (!logarithm || !base) goto finish;
    if (request->reciprocal && !numf_replace(&logarithm, numf_scaled(logarithm, 0, true, working))) goto finish;
    gap = numf_binary(one, base, NUMF_SUBTRACT, working);
    gap_log = gap ? short_logarithm(gap, working) : NULL;
    if (!gap_log) goto finish;
    qfloat_t q = numf_to_qfloat(base), p, l = numf_to_qfloat(logarithm);
    numf_view_t argument_view;
    if (!numf_borrow(input[1], &argument_view)) goto finish;
    if (argument_view.count == 1 && argument_view.words[0] <= 63 && argument_view.scale == -1 &&
        !argument_view.negative) {
        /* One hardware square root and its exact double-double residual give the106-bit work root. */
        double root = sqrt(q.hi);
        qfloat_t trial = {root, 0}, residual = qf_sub(q, qf_mul(trial, trial));
        p = qf_add(trial, (qfloat_t){(residual.hi + residual.lo) / (2 * root), 0});
        uint64_t integer = argument_view.words[0] >> 1;
        qfloat_t factor = q;
        while (integer) {
            if (integer & 1) p = qf_mul(p, factor);
            integer >>= 1;
            if (integer) factor = qf_mul(factor, factor);
        }
    } else {
        product = numf_binary(logarithm, input[1], NUMF_MULTIPLY, working);
        power = product ? bounded_exponential(product, working) : NULL;
        if (!power) goto finish;
        p = numf_to_qfloat(power);
    }
    if (fabs(p.hi) > 65536) { status = 0; goto finish; }
    qfloat_t sum = numf_to_qfloat(gap_log);
    sum.hi = -sum.hi; sum.lo = -sum.lo;
    bool done = false;
    unsigned limit = near_one ? 131072 : 4096;
    double separation = near_one ? 0x1p-12 : 0x1p-7;
    for (unsigned k = 0; k < limit; ++k) {
        qfloat_t denominator = qf_sub(QF_ONE, p);
        if (fabs(denominator.hi) < separation) { status = 0; goto finish; }
        /* For p<2^-48, replacing p/(1-p) by p adds less than24*p^2 over the entire
         * remaining geometric tail, below2^-91 throughout this bounded base interval. */
        qfloat_t quotient = p.hi < 0x1p-48 ? p : qf_div(p, denominator);
        qfloat_t term = qf_mul(l, quotient);
        sum = qf_add(sum, term);
        p = qf_mul(p, q);
        if (p.hi < 0x1p-100) { done = true; break; }
    }
    if (!done || !isfinite(sum.hi)) { status = 0; goto finish; }
    if (request->reciprocal) {
        qfloat_t offset = qf_sub(numf_to_qfloat(input[1]), (qfloat_t){1.5, 0});
        sum = qf_sub(sum, qf_mul(offset, l));
    }
    /* For q<=1/16 and positive z>=1/4, denominators exceed1/2 and fewer than48 terms suffice.
     * Their weighted magnitude is below16, retaining an absolute2^-84 bound. */
    __int128 radius = near_one ? -62 : reduced <= .0625 && argument >= .25 ? -84 : -64;
    /* A normalised pair's leading exponent differs from frexp(hi) by at most one. Choosing
     * two fewer relative bits therefore encloses the absolute radius without an intermediate owner. */
    int leading;
    frexp(sum.hi, &leading);
    int accurate = leading - 2 - (int)radius;
    status = accurate < 2 ? 0 : numf_round_qfloat_interval(sum,
        accurate > 120 ? 120 : (unsigned)accurate, request->precision, result);
finish:
    numf_clear(owned, 2); numf_free(one); numf_free(reciprocal_base); numf_free(gap); numf_free(logarithm);
    numf_free(gap_log); numf_free(product); numf_free(power);
    return status;
}

/* A small positive base and a large original integer argument can make the complete series tail
 * irrelevant to final rounding. Leading binary exponents bound it before any logarithm of q or
 * power is evaluated. The logarithm grid supplies its own independent centre radius. */
static int small_base_tail(const request_t *request, numf_t **result)
{
    if (request->reciprocal || request->shifts || request->precision > 106 ||
        !numr_is_integer(request->sources + 4)) return 0;
    numf_t *argument = numr_float_copy(request->sources + 4, 64);
    numf_t *base = argument ? numr_float_copy(request->sources, 192) : NULL;
    numf_t *one = NULL, *gap = NULL, *value = NULL;
    int status = -1;
    if (!base) goto finish;
    double integer = numf_to_double(argument);
    __int128 top = numf_top(base);
    if (integer < 32 || integer > 1024 || top < -64 || top > -3) { status = 0; goto finish; }
    one = numf_small(1, 192);
    gap = one ? numf_binary(one, base, NUMF_SUBTRACT, 192) : NULL;
    __int128 error = 0;
    status = gap ? numf_log_wide_value_work(gap, &value, &error) : -1;
    if (status <= 0) goto finish;
    if (!numf_replace(&value, numf_scaled(value, 0, true, 192))) { status = -1; goto finish; }
    unsigned logarithm_bits = 64u - (unsigned)__builtin_clzll((uint64_t)(1 - top));
    __int128 tail = top * (unsigned)integer + logarithm_bits + 2;
    __int128 radius = error + 2;
    if (tail > radius) radius = tail;
    status = numf_round_absolute_persistent(value, radius + 1, request->precision, result);
finish:
    numf_free(argument); numf_free(base); numf_free(one); numf_free(gap); numf_free(value);
    return status;
}

static void *final_evaluate(void *context)
{
    const request_t *request = context;
    numf_t *result = NULL;
    int short_status = binary_series(request, &result);
    if (short_status) return short_status > 0 ? result : NULL;
    short_status = binary_power_series(request, &result);
    if (short_status) return short_status > 0 ? result : NULL;
    short_status = low_half_interval(request, &result);
    if (short_status) return short_status > 0 ? result : NULL;
    short_status = small_base_tail(request, &result);
    if (short_status) return short_status > 0 ? result : NULL;
    short_status = qfloat_series(request, &result);
    if (short_status) return short_status > 0 ? result : NULL;
    numf_t *previous = NULL;
    for (size_t extra = 48; extra <= 65536; extra *= 2) {
        if (extra > SIZE_MAX - request->precision || !num_precision_valid(request->precision + extra)) {
            errno = EOVERFLOW; break;
        }
        request_t wider = *request;
        wider.precision += extra;
        numf_t *value = evaluate(&wider);
        numf_t *rounded = value ? numf_with_precision(value, request->precision) : NULL;
        numf_free(value);
        if (!rounded) break;
        if (previous && numf_same_rounding(previous, rounded)) {
            numf_free(previous);
            if (!numf_escape(&rounded)) { numf_free(rounded); return NULL; }
            return rounded;
        }
        numf_free(previous);
        previous = rounded;
    }
    numf_free(previous);
    if (!errno) errno = ERANGE;
    return NULL;
}

/* Select a proved short grid or independently widened original-source finite work. */
numf_t *numf_qdigamma_real(const numr_t sources[6], unsigned shifts, bool reciprocal,
                          unsigned step, unsigned start, size_t precision)
{
    if (!sources || !num_precision_valid(precision) || shifts > 1024) { errno = EINVAL; return NULL; }
    request_t request = {sources, precision, shifts, reciprocal, step, start};
    return numf_workspace_run(final_evaluate, &request);
}
