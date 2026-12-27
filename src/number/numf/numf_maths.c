/**
 * @file numf_maths.c
 * @brief Native elementary dispatch, guarded refinement and dyadic mathematical workspace helpers.
 *
 * Every family uses independent finite arithmetic. Reduced elementary kernels first try explicit rounding
 * enclosures. Other paths grow precision until two guarded evaluations have the same requested rounding.
 * That experimental fallback does not certify every transcendental input; differential tests record its
 * accuracy and benchmarks retain every speed miss. No external numerical backend computes the result.
 * Original finite sources are admitted before workspace allocation; guarded retries reuse that
 * domain decision, while transformed operands retain the checked working entry point.
 */
#include <errno.h>
#include <limits.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

static numf_t *elementary_limit(numf_math_t operation, const numf_t *value, size_t precision);

/* Exact small constants do not pass through decimal text or another numerical module. */
numf_t *numf_small(long n, size_t precision)
{
    uint64_t word = n < 0 ? 0ul - (unsigned long)n : (unsigned long)n;
    return numf_from_words(&word, word != 0, 0, n < 0, precision);
}

bool numf_term_done(const numf_t *term, const numf_t *sum, size_t precision)
{
    __int128 t = numf_top(term), s = numf_top(sum);
    return t == INT64_MIN || (s != INT64_MIN && t < s - (__int128)precision - 8);
}

bool numf_replace(numf_t **value, numf_t *replacement)
{
    if (!replacement)
        return false;
    numf_free(*value);
    *value = replacement;
    return true;
}

void numf_clear(numf_t **values, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        numf_free(values[i]);
        values[i] = NULL;
    }
}

numf_t *numf_with_long(const numf_t *x, long n, numf_operation_t op, size_t precision)
{
    uint64_t word = n < 0 ? 0ul - (unsigned long)n : (unsigned long)n;
    numf_view_t a, b = {.words = &word, .count = word != 0, .negative = n < 0};
    return numf_borrow(x, &a) ? numf_binary_views(&a, &b, op, precision) : NULL;
}

number_t numf_nearest_integer(const numf_t *x)
{
    numf_view_t v;
    if (!numf_borrow(x, &v))
        return (number_t){0};
    if (!v.count)
        return num_new();
    __int128 top = (__int128)v.scale + (v.count - 1) * 64 + 64 - __builtin_clzll(v.words[v.count - 1]);
    if (top < 0)
        return num_new();
    if (top <= 64) {
        uint64_t words[2] = {0};
        if (v.scale >= 0)
            words[0] = v.words[0] << v.scale;
        else {
            uint64_t drop = 0u - (uint64_t)v.scale;
            size_t word = drop / 64;
            unsigned offset = drop % 64;
            if (word < v.count) {
                words[0] = v.words[word] >> offset;
                if (offset && word + 1 < v.count)
                    words[0] |= v.words[word + 1] << (64 - offset);
            }
            bool guard = (drop - 1) / 64 < v.count &&
                ((v.words[(drop - 1) / 64] >> ((drop - 1) % 64)) & 1);
            /* Canonical non-zero significands are odd: every discarded field longer than
             * one bit therefore has a sticky bit, without inspecting its remaining words. */
            if (guard && (drop > 1 || (words[0] & 1))) {
                ++words[0];
                words[1] = !words[0];
            }
        }
        return num_integer_from_words(words, words[1] ? 2 : words[0] != 0, v.negative);
    }
    number_t magnitude = num_integer_from_words(v.words, v.count, false), rounded = {0};
    if (!num_is_valid(magnitude))
        return rounded;
    if (v.scale >= 0)
        rounded = number_shl_floor(magnitude, v.scale);
    else {
        uint64_t drop = 0u - (uint64_t)v.scale;
        rounded = drop > LONG_MAX ? num_new() : number_shr_floor(magnitude, (long)drop);
        bool guard = drop && (drop - 1) / 64 < v.count &&
                     ((v.words[(drop - 1) / 64] >> ((drop - 1) % 64)) & 1);
        bool sticky = drop > 1;
        number_integer_view_t integer;
        bool odd = num_integer_borrow(&rounded, &integer) && integer.count && (integer.words[0] & 1);
        if (guard && (sticky || odd)) {
            number_t up = num_add_long(rounded, 1);
            num_destroy(&rounded);
            rounded = up;
        }
    }
    num_destroy(&magnitude);
    if (v.negative && num_is_valid(rounded)) {
        number_t negative = num_neg(rounded);
        num_destroy(&rounded);
        rounded = negative;
    }
    return rounded;
}

static numf_t *square_root_family(numf_math_t op, const numf_t *x, size_t precision)
{
    (void)op;
    return numf_sqrt(x, precision);
}

static numf_t *cube_root_family(numf_math_t op, const numf_t *x, size_t precision)
{
    (void)op;
    return numf_cube_root_work(x, precision);
}

/* Classify real domains before constructing roots, logarithms or reciprocals that must fail. */
static int real_domain(numf_math_t operation, const numf_t *value)
{
    enum {
        NEGATIVE_LARGE = 1, NEGATIVE_ONE = 2, NEGATIVE_UNIT = 4, ZERO = 8,
        POSITIVE_UNIT = 16, POSITIVE_ONE = 32, POSITIVE_LARGE = 64,
        POSITIVE = POSITIVE_UNIT | POSITIVE_ONE | POSITIVE_LARGE,
        NONZERO = NEGATIVE_LARGE | NEGATIVE_ONE | NEGATIVE_UNIT | POSITIVE,
        UNIT_CLOSED = NEGATIVE_ONE | NEGATIVE_UNIT | ZERO | POSITIVE_UNIT | POSITIVE_ONE,
        OUTSIDE_CLOSED = NEGATIVE_LARGE | NEGATIVE_ONE | POSITIVE_ONE | POSITIVE_LARGE
    };
    static const unsigned char domains[NUMF_MATH_COUNT] = {
        [NUMF_LOG]       = POSITIVE,
        [NUMF_LOG1P]     = NEGATIVE_UNIT | ZERO | POSITIVE,
        [NUMF_LOG2]      = POSITIVE,
        [NUMF_LOG10]     = POSITIVE,
        [NUMF_ASIN]      = UNIT_CLOSED,
        [NUMF_ACOS]      = UNIT_CLOSED,
        [NUMF_COSEC]     = NONZERO,
        [NUMF_COT]       = NONZERO,
        [NUMF_ACOSH]     = POSITIVE_ONE | POSITIVE_LARGE,
        [NUMF_ATANH]     = NEGATIVE_UNIT | ZERO | POSITIVE_UNIT,
        [NUMF_COSECH]    = NONZERO,
        [NUMF_COTH]      = NONZERO,
        [NUMF_MATH_SQRT] = ZERO | POSITIVE,
        [NUMF_ASEC]      = OUTSIDE_CLOSED,
        [NUMF_ACOSEC]    = OUTSIDE_CLOSED,
        [NUMF_ASECH]     = POSITIVE_UNIT | POSITIVE_ONE,
        [NUMF_ACOSECH]   = NONZERO,
        [NUMF_ACOTH]     = NEGATIVE_LARGE | POSITIVE_LARGE,
    };
    unsigned domain = domains[operation];
    if (!domain)
        return true;
    numf_view_t view;
    if (!numf_borrow(value, &view))
        return -1;
    if (!view.count)
        return (domain & ZERO) != 0;
    __int128 top = (__int128)view.scale + view.count * 64 - __builtin_clzll(view.words[view.count - 1]);
    unsigned magnitude = top < 1 ? 0 : top > 1 ? 2 :
        view.count == 1 && view.words[0] == 1 && view.scale == 0 ? 1 : 2;
    static const unsigned char classes[2][3] = {
        {POSITIVE_UNIT, POSITIVE_ONE, POSITIVE_LARGE},
        {NEGATIVE_UNIT, NEGATIVE_ONE, NEGATIVE_LARGE},
    };
    return (domain & classes[view.negative][magnitude]) != 0;
}

/* An admitted original source selects its owning family without repeating domain classification. */
static numf_t *evaluate_family(numf_math_t op, const numf_t *x, size_t precision)
{
    static numf_t *(*const families[NUMF_MATH_COUNT])(numf_math_t, const numf_t *, size_t) = {
        [NUMF_EXP]          = numf_explog_work,
        [NUMF_EXPM1]        = numf_explog_work,
        [NUMF_EXP2]         = numf_explog_work,
        [NUMF_EXP10]        = numf_explog_work,
        [NUMF_LOG]          = numf_explog_work,
        [NUMF_LOG1P]        = numf_explog_work,
        [NUMF_LOG2]         = numf_explog_work,
        [NUMF_LOG10]        = numf_explog_work,
        [NUMF_SIN]          = numf_trig_work,
        [NUMF_COS]          = numf_trig_work,
        [NUMF_TAN]          = numf_trig_work,
        [NUMF_ASIN]         = numf_trig_work,
        [NUMF_ACOS]         = numf_trig_work,
        [NUMF_ATAN]         = numf_trig_work,
        [NUMF_SEC]          = numf_trig_work,
        [NUMF_COSEC]        = numf_trig_work,
        [NUMF_COT]          = numf_trig_work,
        [NUMF_SINH]         = numf_hyperbolic_work,
        [NUMF_COSH]         = numf_hyperbolic_work,
        [NUMF_TANH]         = numf_hyperbolic_work,
        [NUMF_ASINH]        = numf_hyperbolic_work,
        [NUMF_ACOSH]        = numf_hyperbolic_work,
        [NUMF_ATANH]        = numf_hyperbolic_work,
        [NUMF_SECH]         = numf_hyperbolic_work,
        [NUMF_COSECH]       = numf_hyperbolic_work,
        [NUMF_COTH]         = numf_hyperbolic_work,
        [NUMF_MATH_SQRT]    = square_root_family,
        [NUMF_CUBRT]        = cube_root_family,
        [NUMF_ASEC]         = numf_trig_work,
        [NUMF_ACOSEC]       = numf_trig_work,
        [NUMF_ACOT]         = numf_trig_work,
        [NUMF_ASECH]        = numf_hyperbolic_work,
        [NUMF_ACOSECH]      = numf_hyperbolic_work,
        [NUMF_ACOTH]        = numf_hyperbolic_work,
    };
    return families[op](op, x, precision);
}

/* Transformed and cross-family operands retain complete argument, domain and pole validation. */
numf_t *numf_eval_work(numf_math_t op, const numf_t *x, size_t precision)
{
    if ((unsigned)op >= NUMF_MATH_COUNT || !x || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    int domain = real_domain(op, x);
    if (domain <= 0) {
        static const bool zero_poles[NUMF_MATH_COUNT] = {
            [NUMF_COSEC] = true,
            [NUMF_COT] = true,
            [NUMF_COSECH] = true,
            [NUMF_COTH] = true,
        };
        if (!domain && zero_poles[op] && numf_is_zero(x)) {
            errno = 0;
            return numf_special(NUMF_CLASS_INFINITY, numf_signbit(x), precision);
        }
        if (numf_classification(x) != NUMF_CLASS_FINITE) {
            errno = 0;
            return elementary_limit(op, x, precision);
        }
        if (!domain)
            errno = EDOM;
        return NULL;
    }
    return evaluate_family(op, x, precision);
}

/* Scalar and coupled refinement share the same signed-zero-aware canonical comparison. */
bool numf_same_rounding(const numf_t *left, const numf_t *right)
{
    numf_view_t a, b;
    if (!left || !right)
        return false;
    if (numf_borrow(left, &a) && numf_borrow(right, &b))
        return a.negative == b.negative && a.count == b.count && a.scale == b.scale &&
               (!a.count || !memcmp(a.words, b.words, a.count * sizeof(uint64_t)));
    numf_class_t first = numf_classification(left), second = numf_classification(right);
    if (first != NUMF_CLASS_FINITE || second != NUMF_CLASS_FINITE) {
        errno = 0;
        return first == second && (first == NUMF_CLASS_NAN || numf_signbit(left) == numf_signbit(right));
    }
    return false;
}

/* Factored inverse-circular endpoints retain 1-x and 1+x before multiplication; their square root
 * and atan2 have bounded relative propagation, including the small acos endpoint. Hyperbolic inverses
 * likewise add non-negative magnitudes before log1p. Reduced native series contribute <128*p*u,
 * and these stable compositions stay below 1024*p*u. A 2^12*p-ulp radius covers the complete chain.
 * Log1p additionally requires |x|>=2^-8, bounding the initial addition's relative amplification by 512.
 * Ordinary logarithms additionally require |result|>=2^-9, bounding cancellation amplification by 512;
 * their larger 2^18*p-ulp radius includes the shared ln(2)/ln(10) generation and reconstruction.
 * Reciprocal circular endpoints factor x-1 before multiplication, and the hyperbolic secant/cotangent
 * inverses use positive root/asinh or log1p compositions. Their extra division, root and scale stages
 * remain below 2^14*p working ulps; the final endpoint comparison still decides acceptance.
 * Wide logarithms retain the same radius: the AGM kernel adds its own internal budget before
 * returning a working approximation, so that family's enclosure does not require a precision cap.
 * Atan keeps tiny arguments relative, while |x|>1/8 has |atan(x)|>1/16. Reciprocal reduction has
 * bounded relative sensitivity, and subtracting a grid anchor perturbs its small residual absolutely
 * by less than sixteen working ulps. Anchor addition and pi/2 reconstruction cannot amplify that
 * error by more than sixteen. The grouped series stays within the existing 128*p-ulp seed budget;
 * the larger 2^12*p-ulp enclosure therefore also covers the complete atan reconstruction.
 * Acot inherits that bound after its correctly rounded reciprocal. Acoth uses the positive log1p
 * reconstruction; the logarithm kernel's internal wide budget preserves its existing 2^14*p radius. */
/* On 2^-16<=|x|<1, paired exponential factors have at most128*p working ulps of relative error.
 * Reconstructing exp(x)=sinh(x)+cosh(x) amplifies this by less than8; the cancellation-free expm1
 * half-angle product contributes fewer than four further factor errors. A2^14*p relative-ulp radius
 * covers both and their rounded source capture. For1<=|x|<8, at most top(x)+3 rounded
 * outer squares amplify the relative seed error. Adding top(x)+6 radius bits also covers
 * the source capture and expm1's subtraction: on this interval its cancellation factor is
 * below2. Full interval endpoint agreement still decides final rounding. */
static int stable_enclosed(numf_math_t operation, const numf_t *x, size_t precision, numf_t **result)
{
    static const struct {
        unsigned char radius;
        unsigned char guard;
        size_t precision_limit;
        bool separated_zero;
    } policies[NUMF_MATH_COUNT] = {
        [NUMF_EXP]     = {14, 40, SIZE_MAX, false},
        [NUMF_EXPM1]   = {14, 40, SIZE_MAX, false},
        [NUMF_LOG]     = {18, 28, SIZE_MAX, true },
        [NUMF_LOG1P]   = {18, 28, SIZE_MAX, true },
        [NUMF_LOG2]    = {18, 28, SIZE_MAX, true },
        [NUMF_LOG10]   = {18, 28, SIZE_MAX, true },
        [NUMF_ASIN]    = {12, 32,     8100, false},
        [NUMF_ACOS]    = {12, 32,     8100, false},
        [NUMF_ATAN]    = {12, 32, SIZE_MAX, false},
        [NUMF_ASINH]   = {12, 32,     8100, false},
        [NUMF_ACOSH]   = {12, 32,     8100, false},
        [NUMF_ASEC]    = {14, 32,     8100, false},
        [NUMF_ACOSEC]  = {14, 32,     8100, false},
        [NUMF_ACOT]    = {14, 32, SIZE_MAX, false},
        [NUMF_ASECH]   = {14, 32,     8100, false},
        [NUMF_ACOSECH] = {14, 32,     8100, false},
        [NUMF_ACOTH]   = {14, 32, SIZE_MAX, false},
    };
    /* Logarithmic reduction multiplies ln(2) by the signed source exponent. A larger
     * coefficient scales both the result and its error, retaining the same relative bound.
     * The existing separated-result test still rejects cancellation near logarithmic zero. */
    bool logarithmic = operation >= NUMF_LOG && operation <= NUMF_LOG10;
    if (!policies[operation].radius || precision > policies[operation].precision_limit ||
        (!logarithmic && numf_top(x) > 16))
        return 0;
    if ((operation == NUMF_EXP || operation == NUMF_EXPM1) &&
        (precision < 512 || numf_top(x) < -15 || numf_top(x) > 3))
        return 0;
    if (operation == NUMF_LOG1P && numf_top(x) < -7)
        return 0;
    /* Guard entries choose only the initial work budget. Every family still proves endpoint
     * agreement with its complete radius, declining to ordinary refinement when necessary. */
    unsigned extra = 64u - (unsigned)__builtin_clzll(precision);
    size_t working = precision + extra + policies[operation].guard;
    if (!num_precision_valid(working)) {
        errno = EOVERFLOW;
        return -1;
    }
    unsigned radius = 64u - (unsigned)__builtin_clzll(working) + policies[operation].radius;
    if ((operation == NUMF_EXP || operation == NUMF_EXPM1) && numf_top(x) > 0)
        radius += (unsigned)numf_top(x) + 6;
    numf_t *approximation = evaluate_family(operation, x, working);
    if (!approximation)
        return -1;
    int status = 0;
    if (!policies[operation].separated_zero || numf_top(approximation) >= -8)
        status = numf_round_relative(approximation, radius, precision, result);
    numf_free(approximation);
    return status;
}

typedef struct {
    const numf_t *base;
    const numf_t *exponent;
    __int128 exponent_top;
    size_t precision;
    int status;
} real_power_request_t;

static int power_factor_enclosed(numf_math_t operation, const numf_t *source, size_t precision, numf_t **result)
{
    int status = numf_series_certified(operation, source, precision, result);
    return status ? status : stable_enclosed(operation, source, precision, result);
}

/* Correctly rounded logarithm and product errors total below 2^(Y+L-w+1). Their exponent perturbation
 * is below1/4 on these bounded source magnitudes. Since exp(t+d)/exp(t) differs from one by less
 * than2*abs(d), allowing a further factor two for the rounded exponential and its last ulp gives
 * the conservative absolute radius 2^(E-w+max(4,Y+L+5)). Both endpoints must round identically. */
static void *real_power_workspace(void *context)
{
    real_power_request_t *request = context;
    for (size_t extra = 64; extra <= 192; extra += 64) {
        size_t working = request->precision + extra;
        numf_t *logarithm = NULL, *product = NULL, *exponential = NULL, *rounded = NULL;
        int status = power_factor_enclosed(NUMF_LOG, request->base, working, &logarithm);
        if (status <= 0) { request->status = status; return NULL; }
        __int128 logarithm_top = numf_top(logarithm);
        if (logarithm_top < -16 || logarithm_top > 16) {
            numf_free(logarithm);
            return NULL;
        }
        product = numf_binary(logarithm, request->exponent, NUMF_MULTIPLY, working);
        numf_free(logarithm);
        status = product ? power_factor_enclosed(NUMF_EXP, product, working, &exponential) : -1;
        numf_free(product);
        if (status <= 0) { request->status = status; return NULL; }
        __int128 allowance = request->exponent_top + logarithm_top + 5;
        if (allowance < 4) allowance = 4;
        __int128 error = numf_top(exponential) - working + allowance;
        status = numf_round_absolute_persistent(exponential, error, request->precision, &rounded);
        numf_free(exponential);
        if (status) {
            request->status = status;
            return rounded;
        }
    }
    return NULL;
}

/* General real powers keep one certified composition instead of repeating complete logarithms and exponentials. */
int numf_power_bounded(const numf_t *base, const numf_t *exponent, size_t precision, numf_t **result)
{
    if (!base || !exponent || !result || !num_precision_valid(precision)) { errno = EINVAL; return -1; }
    numf_view_t x, y;
    if (precision > 65504 - 192 || !numf_borrow_ordinary(base, &x) || !numf_borrow_ordinary(exponent, &y) ||
        x.negative || !x.count || !y.count) return 0;
    if (y.scale >= 0) return 0;
    if (y.scale == -1) {
        if (y.negative || y.count != 1 || y.words[0] > 15) return 0;
        unsigned long order = (unsigned long)y.words[0];
        unsigned __int128 bits = ((unsigned __int128)(x.count - 1) * 64 + 64 -
                                  (unsigned)__builtin_clzll(x.words[x.count - 1])) * order;
        if (bits > 65504 - 128) return 0;
        __int128 scale = (__int128)x.scale * order;
        if (scale < INT64_MIN || scale > INT64_MAX || scale + (__int128)bits - 1 > INT64_MAX) return 0;
        size_t exact_precision = bits < 2 ? 2 : (size_t)bits;
        numf_t *power = NULL;
        int status = numf_integer_power_bounded(base, order, exact_precision, &power);
        if (status <= 0) return status;
        numf_t *root = numf_sqrt(power, precision);
        numf_free(power);
        if (!root) return -1;
        *result = root;
        return 1;
    }
    __int128 top = numf_top(exponent);
    if (top < -16 || top > 16) return 0;
    real_power_request_t request = {.base = base, .exponent = exponent, .exponent_top = top, .precision = precision};
    numf_t *value = numf_workspace_run(real_power_workspace, &request);
    if (request.status > 0) *result = value;
    return request.status;
}

static numf_t *refined_math(numf_math_t op, const numf_t *value, size_t precision)
{
    numf_t *certified = NULL;
    if (stable_enclosed(op, value, precision, &certified))
        return certified;
    __int128 top = numf_top(value);
    size_t extra = 64;
    if (top > 0) {
        if (top > SIZE_MAX - extra) {
            errno = EOVERFLOW;
            return NULL;
        }
        extra += (size_t)top;
    }
    numf_t *previous = NULL;
    for (;;) {
        if (precision > SIZE_MAX - extra || !num_precision_valid(precision + extra)) {
            numf_free(previous);
            errno = EOVERFLOW;
            return NULL;
        }
        numf_t *working = evaluate_family(op, value, precision + extra);
        numf_t *rounded = working ? numf_with_precision(working, precision) : NULL;
        numf_free(working);
        if (!rounded) {
            numf_free(previous);
            return NULL;
        }
        if (previous && numf_same_rounding(previous, rounded)) {
            numf_free(previous);
            return rounded;
        }
        numf_free(previous);
        previous = rounded;
        if (extra > SIZE_MAX / 2) {
            numf_free(previous);
            errno = EOVERFLOW;
            return NULL;
        }
        extra *= 2;
    }
}

/* A certified factor c=f*(1+e), |e|<=u, and a correctly rounded reciprocal q=(1+d)/c,
 * |d|<=u, give |q*f-1|<=2u/(1-u)<4u for working>=2. Eight working ulps enclose that
 * result without any assumption about the factor's magnitude. Only a certified factor is used;
 * unsupported argument reductions or ambiguous factor rounding retain ordinary refinement. */
static int reciprocal_enclosed(numf_math_t op, const numf_t *value, size_t precision, numf_t **result)
{
    static const unsigned char factors[NUMF_MATH_COUNT] = {
        [NUMF_SEC]    = NUMF_COS + 1,
        [NUMF_COSEC]  = NUMF_SIN + 1,
        [NUMF_COT]    = NUMF_TAN + 1,
        [NUMF_SECH]   = NUMF_COSH + 1,
        [NUMF_COSECH] = NUMF_SINH + 1,
        [NUMF_COTH]   = NUMF_TANH + 1,
    };
    if (!factors[op] || precision > SIZE_MAX - 24 || !num_precision_valid(precision + 12))
        return 0;
    __int128 top = numf_top(value);
    if (top < -16 || top > 0)
        return 0;
    for (size_t extra = 12; extra <= 24 && num_precision_valid(precision + extra); extra += 12) {
        size_t working = precision + extra;
        numf_t *factor = NULL;
        int status = numf_series_certified((numf_math_t)(factors[op] - 1), value, working, &factor);
        if (status < 0)
            return -1;
        if (!status)
            continue;
        numf_t *one = numf_small(1, working);
        numf_t *quotient = one ? numf_binary(one, factor, NUMF_DIVIDE, working) : NULL;
        numf_free(factor);
        numf_free(one);
        if (!quotient)
            return -1;
        status = numf_round_relative(quotient, 3, precision, result);
        numf_free(quotient);
        if (status)
            return status;
    }
    return 0;
}

/* The cached logarithms retain at least64 extra bits. On this bounded precision range their series
 * error is below one working relative ulp. Multiplication adds one, so the exponential argument's
 * absolute error is below6u. Base ten reduces by four and reconstructs by two rounded squares.
 * The certified exponential and those squares keep the final relative error below64u; a128-ulp
 * enclosure covers the chain. Endpoint agreement, rather than a second evaluation, accepts rounding. */
static int scaled_exponential_enclosed(numf_math_t op, const numf_t *value, size_t precision, numf_t **result)
{
    static const unsigned char logarithms[NUMF_MATH_COUNT] = {
        [NUMF_EXP2]  = NUMF_CONST_LN2 + 1,
        [NUMF_EXP10] = NUMF_CONST_LN10 + 1,
    };
    if (!logarithms[op] || precision > 8100)
        return 0;
    __int128 top = numf_top(value);
    if (top < -15 || top > 0)
        return 0;
    unsigned halves = op == NUMF_EXP10 ? 2 : 0;
    for (size_t extra = 24; extra <= 48; extra += 24) {
        size_t working = precision + extra;
        const numf_t *logarithm = numf_constant_borrow((numf_constant_t)(logarithms[op] - 1), working);
        numf_t *argument = logarithm ? numf_binary(value, logarithm, NUMF_MULTIPLY, working) : NULL;
        if (argument && halves)
            argument = numf_scaled_take(argument, -(int64_t)halves, false);
        if (!argument)
            return -1;
        numf_t *exponential = NULL;
        int status = numf_series_certified(NUMF_EXP, argument, working, &exponential);
        /* Wide bit-burst exponentials have their own certified entry. A declined compact
         * series must not send the entire scaled function through two uncoupled evaluations. */
        if (!status) {
            exponential = numf_elementary(NUMF_EXP, argument, working);
            status = exponential ? 1 : -1;
        }
        numf_free(argument);
        if (status < 0)
            return -1;
        if (!status)
            continue;
        for (unsigned i = 0; exponential && i < halves; ++i) {
            numf_t *square = numf_binary(exponential, exponential, NUMF_MULTIPLY, working);
            numf_free(exponential);
            exponential = square;
        }
        if (!exponential)
            return -1;
        status = numf_round_relative(exponential, 6, precision, result);
        numf_free(exponential);
        if (status)
            return status;
    }
    return 0;
}

typedef struct {
    numf_math_t operation;
    const numf_t *value;
    size_t precision;
} real_evaluation_t;

typedef enum {
    LIMIT_NAN, LIMIT_INFINITY, LIMIT_SIGNED_INFINITY, LIMIT_ZERO, LIMIT_SIGNED_ZERO,
    LIMIT_ONE, LIMIT_SIGNED_ONE, LIMIT_MINUS_ONE, LIMIT_HALF_PI, LIMIT_SIGNED_HALF_PI,
    LIMIT_PI, LIMIT_COMPLEX
} real_limit_t;

/* Non-finite limits precede finite recurrences; a complex-domain result remains an explicit decline. */
static real_limit_t elementary_limit_kind(numf_math_t operation, numf_class_t classification, bool negative)
{
    static const real_limit_t limits[NUMF_MATH_COUNT][2] = {
        [NUMF_EXP]       = {LIMIT_INFINITY,        LIMIT_ZERO},
        [NUMF_EXPM1]     = {LIMIT_INFINITY,        LIMIT_MINUS_ONE},
        [NUMF_EXP2]      = {LIMIT_INFINITY,        LIMIT_ZERO},
        [NUMF_EXP10]     = {LIMIT_INFINITY,        LIMIT_ZERO},
        [NUMF_LOG]       = {LIMIT_INFINITY,        LIMIT_COMPLEX},
        [NUMF_LOG1P]     = {LIMIT_INFINITY,        LIMIT_COMPLEX},
        [NUMF_LOG2]      = {LIMIT_INFINITY,        LIMIT_COMPLEX},
        [NUMF_LOG10]     = {LIMIT_INFINITY,        LIMIT_COMPLEX},
        [NUMF_SIN]       = {LIMIT_NAN,             LIMIT_NAN},
        [NUMF_COS]       = {LIMIT_NAN,             LIMIT_NAN},
        [NUMF_TAN]       = {LIMIT_NAN,             LIMIT_NAN},
        [NUMF_ASIN]      = {LIMIT_COMPLEX,         LIMIT_COMPLEX},
        [NUMF_ACOS]      = {LIMIT_COMPLEX,         LIMIT_COMPLEX},
        [NUMF_ATAN]      = {LIMIT_SIGNED_HALF_PI,  LIMIT_SIGNED_HALF_PI},
        [NUMF_SEC]       = {LIMIT_NAN,             LIMIT_NAN},
        [NUMF_COSEC]     = {LIMIT_NAN,             LIMIT_NAN},
        [NUMF_COT]       = {LIMIT_NAN,             LIMIT_NAN},
        [NUMF_SINH]      = {LIMIT_SIGNED_INFINITY, LIMIT_SIGNED_INFINITY},
        [NUMF_COSH]      = {LIMIT_INFINITY,        LIMIT_INFINITY},
        [NUMF_TANH]      = {LIMIT_SIGNED_ONE,      LIMIT_SIGNED_ONE},
        [NUMF_ASINH]     = {LIMIT_SIGNED_INFINITY, LIMIT_SIGNED_INFINITY},
        [NUMF_ACOSH]     = {LIMIT_INFINITY,        LIMIT_COMPLEX},
        [NUMF_ATANH]     = {LIMIT_COMPLEX,         LIMIT_COMPLEX},
        [NUMF_SECH]      = {LIMIT_ZERO,            LIMIT_ZERO},
        [NUMF_COSECH]    = {LIMIT_SIGNED_ZERO,     LIMIT_SIGNED_ZERO},
        [NUMF_COTH]      = {LIMIT_SIGNED_ONE,      LIMIT_SIGNED_ONE},
        [NUMF_MATH_SQRT] = {LIMIT_INFINITY,        LIMIT_COMPLEX},
        [NUMF_CUBRT]     = {LIMIT_SIGNED_INFINITY, LIMIT_SIGNED_INFINITY},
        [NUMF_ASEC]      = {LIMIT_HALF_PI,         LIMIT_HALF_PI},
        [NUMF_ACOSEC]    = {LIMIT_SIGNED_ZERO,     LIMIT_SIGNED_ZERO},
        [NUMF_ACOT]      = {LIMIT_ZERO,            LIMIT_PI},
        [NUMF_ASECH]     = {LIMIT_COMPLEX,         LIMIT_COMPLEX},
        [NUMF_ACOSECH]   = {LIMIT_SIGNED_ZERO,     LIMIT_SIGNED_ZERO},
        [NUMF_ACOTH]     = {LIMIT_SIGNED_ZERO,     LIMIT_SIGNED_ZERO},
    };
    return classification == NUMF_CLASS_NAN ? LIMIT_NAN : limits[operation][negative];
}

/* The same limit catalogue serves real work owners and direct owning mathematical publication. */
bool numf_elementary_literal(numf_math_t operation, const numf_t *value, numf_literal_t *literal)
{
    if (!value || !literal || (unsigned)operation >= NUMF_MATH_COUNT) {
        errno = EINVAL;
        return false;
    }
    numf_class_t classification = numf_classification(value);
    return numf_elementary_literal_parts(operation, classification, numf_signbit(value), literal);
}

/* Owning scalar dispatch has already read the private classification and need not inspect it again. */
bool numf_elementary_literal_parts(numf_math_t operation, numf_class_t classification, bool negative,
                                    numf_literal_t *literal)
{
    if (!literal || (unsigned)operation >= NUMF_MATH_COUNT || (unsigned)classification > NUMF_CLASS_NAN) {
        errno = EINVAL;
        return false;
    }
    if (classification == NUMF_CLASS_FINITE)
        return false;
    real_limit_t limit = elementary_limit_kind(operation, classification, negative);
    if (limit >= LIMIT_HALF_PI)
        return false;
    static const struct {
        numf_literal_t literal;
        bool source_sign;
    } recipes[] = {
        [LIMIT_NAN]             = {{0, NUMF_CLASS_NAN,      false}, false},
        [LIMIT_INFINITY]        = {{0, NUMF_CLASS_INFINITY, false}, false},
        [LIMIT_SIGNED_INFINITY] = {{0, NUMF_CLASS_INFINITY, false}, true },
        [LIMIT_ZERO]            = {{0, NUMF_CLASS_FINITE,   false}, false},
        [LIMIT_SIGNED_ZERO]     = {{0, NUMF_CLASS_FINITE,   false}, true },
        [LIMIT_ONE]             = {{1, NUMF_CLASS_FINITE,   false}, false},
        [LIMIT_SIGNED_ONE]      = {{1, NUMF_CLASS_FINITE,   false}, true },
        [LIMIT_MINUS_ONE]       = {{1, NUMF_CLASS_FINITE,   true }, false},
    };
    *literal = recipes[limit].literal;
    if (recipes[limit].source_sign)
        literal->negative = negative;
    return true;
}

static numf_t *elementary_limit(numf_math_t operation, const numf_t *value, size_t precision)
{
    bool negative = numf_signbit(value);
    real_limit_t limit = elementary_limit_kind(operation, numf_classification(value), negative);
    if (limit == LIMIT_COMPLEX) {
        errno = EDOM;
        return NULL;
    }
    if (limit == LIMIT_NAN || limit == LIMIT_INFINITY || limit == LIMIT_SIGNED_INFINITY)
        return numf_special(limit == LIMIT_NAN ? NUMF_CLASS_NAN : NUMF_CLASS_INFINITY,
                            limit == LIMIT_SIGNED_INFINITY && negative, precision);
    if (limit == LIMIT_ZERO || limit == LIMIT_SIGNED_ZERO)
        return numf_from_words(NULL, 0, 0, limit == LIMIT_SIGNED_ZERO && negative, precision);
    if (limit == LIMIT_ONE || limit == LIMIT_SIGNED_ONE || limit == LIMIT_MINUS_ONE)
        return numf_small(limit == LIMIT_MINUS_ONE || (limit == LIMIT_SIGNED_ONE && negative) ? -1 : 1, precision);
    const numf_t *angle = numf_constant_borrow(limit == LIMIT_PI ? NUMF_CONST_PI : NUMF_CONST_PI_2, precision);
    return angle ? numf_scaled(angle, 0, limit == LIMIT_SIGNED_HALF_PI && negative, precision) : NULL;
}

static void *evaluate_real_workspace(void *context)
{
    const real_evaluation_t *request = context;
    numf_t *result = refined_math(request->operation, request->value, request->precision);
    if (result && !numf_escape(&result)) {
        numf_free(result);
        return NULL;
    }
    return result;
}

/* Direct rounding kernels avoid workspace setup; longer mathematical work shares bounded temporaries. */
numf_t *numf_elementary(numf_math_t op, const numf_t *value, size_t precision)
{
    if (value && (unsigned)op < NUMF_MATH_COUNT && numf_classification(value) != NUMF_CLASS_FINITE) {
        if (!num_precision_valid(precision)) {
            errno = EINVAL;
            return NULL;
        }
        return elementary_limit(op, value, precision);
    }
    static numf_t *(*const roots[])(const numf_t *, size_t) = {
        [NUMF_MATH_SQRT - NUMF_MATH_SQRT] = numf_sqrt,
        [NUMF_CUBRT     - NUMF_MATH_SQRT] = numf_cube_root_work,
    };
    if ((unsigned)op - NUMF_MATH_SQRT < sizeof(roots) / sizeof(*roots))
        return roots[(unsigned)op - NUMF_MATH_SQRT](value, precision);
    if (!value || (unsigned)op >= NUMF_MATH_COUNT || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    numf_t *certified = NULL;
    if (numf_exponential_range_result(op, value, precision, &certified))
        return certified;
    if (op == NUMF_LOG2 && numf_binary_logarithm_exact(value, precision, &certified))
        return certified;
    /* Reject non-real domains before trying scalar enclosures or reserving temporary storage.
     * Zeros retain the ordinary family's existing pole classification. */
    int domain = real_domain(op, value);
    if (domain < 0)
        return NULL;
    if (!domain) {
        if (numf_is_zero(value))
            return numf_eval_work(op, value, precision);
        errno = EDOM;
        return NULL;
    }
    if (op == NUMF_ATAN && numf_atan_grid_enclosed(value, precision, &certified))
        return certified;
    if (op == NUMF_ATANH && numf_atanh_enclosed(value, precision, &certified))
        return certified;
    if (op == NUMF_LOG && precision <= 64 && numf_log_short_enclosed(value, precision, &certified))
        return certified;
    if (numf_series_certified(op, value, precision, &certified))
        return certified;
    if (scaled_exponential_enclosed(op, value, precision, &certified))
        return certified;
    if (reciprocal_enclosed(op, value, precision, &certified))
        return certified;
    real_evaluation_t request = {op, value, precision};
    /* Exponential seeds retain few owning intermediates; their integer split tree has its own arena.
     * Bound their temporary reservation separately, retaining both stack probing and heap fallback. */
    size_t bytes_per_bit = op == NUMF_EXP || op == NUMF_EXPM1 ? 8 : 64;
    size_t capacity = precision < 512 * 1024 / bytes_per_bit ? precision * bytes_per_bit : 512 * 1024;
    if (capacity < 16 * 1024) capacity = 16 * 1024;
    return numf_workspace_run_sized(evaluate_real_workspace, &request, capacity);
}
