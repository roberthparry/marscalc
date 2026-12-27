/**
 * @file numf_explog.c
 * @brief Independent exponential and logarithmic families with cancellation-aware series.
 *
 * Exponentials reduce by exact binary scaling before a Taylor series and repeated squaring. Logarithms
 * use an atanh series after binary normalisation and a directly indexed, precision-growing dyadic
 * logarithm grid. Wide logarithms away from one use a scaled arithmetic-geometric mean instead of
 * hundreds of full-width series terms. Log1p/expm1 retain tiny arguments directly, including arguments
 * far below the output precision relative to one. Guarded constant prefixes bound arithmetic cost
 * independently of earlier cache growth. All arithmetic remains in native numf/numz.
 */
#include <errno.h>
#include <limits.h>

#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

/* Whole-word prefixes retain at least p+1 significant bits. Their relative truncation is below
 * one working ulp, within the existing series/reconstruction allowances. Generations remain immutable. */
static bool constant_prefix_view(const numf_t *value, size_t p, numf_view_t *view)
{
    if (!value || !numf_borrow(value, view)) return false;
    size_t keep = (p + 63) / 64 + 1;
    if (view->count > keep) {
        size_t skipped = view->count - keep;
        view->words += skipped;
        view->count = keep;
        view->scale += (int64_t)(skipped * 64);
    }
    return true;
}

static bool logarithm_constant_view(numf_constant_t constant, size_t p, numf_view_t *view)
{
    return constant_prefix_view(numf_constant_borrow(constant, p), p, view);
}

/* Preserve every source digit while limiting only an independently guarded catalogue operand. */
static numf_t *constant_binary(const numf_t *source, numf_constant_t constant,
                                numf_operation_t operation, size_t p)
{
    numf_view_t value, scale;
    return numf_borrow(source, &value) && logarithm_constant_view(constant, p, &scale) ?
        numf_binary_views(&value, &scale, operation, p) : NULL;
}

/* Exact signed coefficients share the same bounded constant prefix without constructing a work owner. */
static numf_t *constant_long_product(numf_constant_t constant, long coefficient, size_t p)
{
    uint64_t magnitude = coefficient < 0 ? 0 - (uint64_t)coefficient : (uint64_t)coefficient;
    numf_view_t scale, factor = {.words = &magnitude, .count = magnitude != 0, .negative = coefficient < 0};
    return logarithm_constant_view(constant, p, &scale) ?
        numf_binary_views(&scale, &factor, NUMF_MULTIPLY, p) : NULL;
}

/* These conservative bounds are beyond both finite exponent endpoints, including rounding margins.
 * Base two needs a further bit: 2^(-2^63) is still the smallest representable positive dyadic. */
bool numf_exponential_range_result(numf_math_t op, const numf_t *x, size_t p, numf_t **result)
{
    static const unsigned char thresholds[NUMF_MATH_COUNT] = {
        [NUMF_EXP]   = 64,
        [NUMF_EXPM1] = 64,
        [NUMF_EXP2]  = 65,
        [NUMF_EXP10] = 64,
    };
    if ((unsigned)op >= NUMF_MATH_COUNT || !thresholds[op])
        return false;
    __int128 top = numf_top(x);
    if (top < thresholds[op]) {
        if ((op != NUMF_EXP && op != NUMF_EXPM1) || top != 63)
            return false;
        /* This last input bin straddles the exponent limit. At 128 guide bits the absolute
         * quotient error is below 2^-60. A margin of two integer units proves saturation on either
         * side while leaving boundary/subnormal rounding to the ordinary finite path. */
        numf_t *guide = constant_binary(x, NUMF_CONST_INVLN2, NUMF_MULTIPLY, 128);
        number_t integer = guide ? numf_nearest_integer(guide) : (number_t){0};
        number_t magnitude = num_is_valid(integer) ? num_abs(integer) : (number_t){0};
        number_t bound = num_create_from_string("9223372036854775810");
        bool valid = guide && num_is_valid(magnitude) && num_is_valid(bound);
        bool beyond = valid && num_ge(magnitude, bound);
        num_destroy(&bound);
        num_destroy(&magnitude);
        num_destroy(&integer);
        numf_free(guide);
        if (!valid) {
            *result = NULL;
            return true;
        }
        if (!beyond)
            return false;
    }
    *result = numf_signbit(x) ? numf_small(op == NUMF_EXPM1 ? -1 : 0, p) :
        numf_special(NUMF_CLASS_INFINITY, false, p);
    return true;
}

static numf_t *exponential_series(const numf_t *x, size_t p, bool minus_one)
{
    if (numf_top(x) >= -16)
        return numf_series_work(minus_one ? NUMF_SERIES_EXPM1 : NUMF_SERIES_EXP, x, p);
    numf_t *v[3] = {numf_small(1, p), minus_one ? numf_scaled(x, 0, false, p) : numf_small(1, p), NULL};
    numf_t *result = NULL;
    if (!v[0] || !v[1])
        goto finish;
    for (long n = 1; n < LONG_MAX; ++n) {
        if (!numf_replace(&v[0], numf_binary(v[0], x, NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[0], numf_with_long(v[0], n, NUMF_DIVIDE, p)))
            goto finish;
        if (!(minus_one && n == 1) && !numf_replace(&v[1], numf_binary(v[1], v[0], NUMF_ADD, p)))
            goto finish;
        if (numf_term_done(v[0], v[1], p)) {
            result = v[1];
            v[1] = NULL;
            break;
        }
    }
finish:
    numf_clear(v, 3);
    return result;
}

/* Scalar exponentials compose one value per dyadic seed; paired hyperbolic work remains available.
 * The shared factorial/bit-burst pair avoids the scalar exponential's full-width power recurrence.
 * For |x|<1, sinh(x)+cosh(x) has cancellation factor below exp(2)<8. Expm1 instead uses
 * 2*sinh(x/2)*(sinh(x/2)+cosh(x/2)), retaining tiny differences without subtracting a rounded one. */
static numf_t *paired_exponential(const numf_t *x, size_t p, bool minus_one)
{
    if (!minus_one) {
        numf_t *value = NULL;
        int status = numf_series_binary_exponential(x, p, &value);
        if (status) return value;
    }
    numf_t *reduced = minus_one ? numf_scaled(x, -1, false, p) : NULL;
    const numf_t *argument = minus_one ? reduced : x;
    numf_t *s = NULL, *c = NULL, *result = NULL;
    if (argument && numf_series_pair(argument, p, true, &s, &c)) {
        result = numf_binary(s, c, NUMF_ADD, p);
        if (minus_one) {
            numf_t *product = result ? numf_binary(s, result, NUMF_MULTIPLY, p) : NULL;
            numf_free(result);
            result = numf_scaled_take(product, 1, false);
        }
    }
    numf_free(reduced);
    numf_free(s);
    numf_free(c);
    return result;
}

/* Choose the binary exponent with a narrow reciprocal product, then reduce at a wider budget.
 * Since |k|<2^(top(x)+1), p+top(x)+8 bounds the ln(2) capture error below 2^(-p-7).
 * The 128-bit quotient identifies a nearest integer to much better than one unit throughout
 * the admitted int64 exponent range; a one-unit tie choice changes no mathematical identity.
 * The residual stays below one in magnitude. Exact binary scaling replaces repeated squaring. */
numf_t *numf_exp_binary_scale_work(const numf_t *x, size_t p)
{
    numf_t *endpoint = NULL;
    if (numf_exponential_range_result(NUMF_EXP, x, p, &endpoint))
        return endpoint;
    __int128 top = numf_top(x);
    if (top < 0 || top > SIZE_MAX - 8 || p > SIZE_MAX - (size_t)top - 8 ||
        p > SIZE_MAX - 8 || !num_precision_valid(p + (size_t)top + 8)) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t working = p + (size_t)top + 8;
    numf_t *v[4] = {0};
    number_t integer = {0};
    long exponent;
    numf_t *result = NULL;
    if (top <= 3) {
        /* The guide selects an integer identity only. For |x|<8, an adjacent choice still
         * leaves |x-k*ln(2)|<1; every numerical reduction uses the original source below. */
        double guide = numf_to_double(x) * 1.4426950408889634074;
        exponent = (long)(guide + (guide < 0 ? -.5 : .5));
    } else {
        v[0] = constant_binary(x, NUMF_CONST_INVLN2, NUMF_MULTIPLY, 128);
        integer = v[0] ? numf_nearest_integer(v[0]) : (number_t){0};
        if (!num_is_valid(integer) || !num_to_long(integer, &exponent)) goto finish;
    }
    v[1] = constant_long_product(NUMF_CONST_LN2, exponent, working);
    v[2] = v[1] ? numf_binary(x, v[1], NUMF_SUBTRACT, working) : NULL;
    v[3] = v[2] ? (p >= 512 && numf_top(v[2]) >= -16 ?
        paired_exponential(v[2], p + 8, false) : exponential_series(v[2], p + 8, false)) : NULL;
    result = v[3] ? numf_with_precision(v[3], p) : NULL;
    result = numf_scaled_take(result, exponent, false);
finish:
    num_destroy(&integer);
    numf_clear(v, 4);
    return result;
}

static numf_t *exponential(const numf_t *x, size_t p)
{
    numf_t *endpoint = NULL;
    if (numf_exponential_range_result(NUMF_EXP, x, p, &endpoint))
        return endpoint;
    __int128 top = numf_top(x);
    if (p >= 512 && top >= -16 && top <= 0)
        return paired_exponential(x, p, false);
    /* Bounded moderate sources can use the scalar bit-burst tree directly. Its exact
     * power-of-two reduction avoids constructing ln(2) merely to reduce a cold argument;
     * guarded outer squares are already included in that tree's work-error contract. */
    if (p >= 1152 && top > 0 && top <= 8)
        return paired_exponential(x, p, false);
    /* Wider moderate arguments use the same exact binary rescaling as large arguments,
     * avoiding the five or six rounded squares of the short-series reconstruction. */
    if (top >= 4 || (p >= 512 && top > 0))
        return numf_exp_binary_scale_work(x, p);
    unsigned halves = top > -3 ? (unsigned)(top + 3) : 0;
    /* The short fixed-point recurrence already divides its argument by 256. Its documented
     * |x|<1 bound therefore needs no second reduction to |x|<1/8 before those eight halvings.
     * Keep the original wide paired policy; fewer outer squares also reduce error amplification. */
    if (p >= 128 && p <= 256)
        halves = top > 0 ? (unsigned)top : 0;
    numf_t *reduced = numf_scaled(x, -(int64_t)halves, false, p);
    /* Range reduction produces the same small argument used by the wide paired kernel.
     * Retain its bit-burst series advantage before reconstructing a larger exponential too. */
    numf_t *result = reduced ? (p >= 512 && numf_top(reduced) >= -16 ?
        paired_exponential(reduced, p, false) : exponential_series(reduced, p, false)) : NULL;
    numf_free(reduced);
    for (unsigned i = 0; result && i < halves; ++i) {
        numf_t *square = numf_binary(result, result, NUMF_MULTIPLY, p);
        numf_free(result);
        result = square;
    }
    return result;
}

static numf_t *exponential_minus_one(const numf_t *x, size_t p)
{
    __int128 top = numf_top(x);
    if (p >= 512 && top >= -15 && top <= 0)
        return paired_exponential(x, p, true);
    if (numf_top(x) <= -3)
        return exponential_series(x, p, true);
    numf_t *e = exponential(x, p), *result = e ? numf_with_long(e, -1, NUMF_ADD, p) : NULL;
    numf_free(e);
    return result;
}

/* Twice the odd-power atanh series, with |z| <= 1/3 in its logarithm callers. */
numf_t *numf_log_series(const numf_t *z, size_t p)
{
    /* The fixed grid retains64+bit_length(p) guard bits. At |z|>=2^-33, even
     * 64*(N+2)^2 grid units, with N<=p for the rectangular path, contribute fewer
     * than p/2^24 relative work ulps. This remains inside the existing128*p budget.
     * Smaller arguments retain floating scales rather than disappearing from the grid. */
    if (numf_top(z) >= -32)
        return numf_series_work(NUMF_SERIES_LOG, z, p);
    numf_t *v[4] = {numf_scaled(z, 0, false, p), numf_scaled(z, 0, false, p),
                    numf_binary(z, z, NUMF_MULTIPLY, p), NULL};
    numf_t *result = NULL;
    if (!v[0] || !v[1] || !v[2])
        goto finish;
    for (long n = 3; n < LONG_MAX - 2; n += 2) {
        if (!numf_replace(&v[0], numf_binary(v[0], v[2], NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[3], numf_with_long(v[0], n, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[1], numf_binary(v[1], v[3], NUMF_ADD, p)))
            goto finish;
        if (numf_term_done(v[3], v[1], p)) {
            result = numf_take_scaled(v + 1, 1, false);
            break;
        }
    }
finish:
    numf_clear(v, 4);
    return result;
}

/* Choose the nearest directly indexed dyadic, retaining the existing mantissa centre around one. */
static unsigned logarithm_index(const numf_view_t *source, size_t bits, bool upper_half, unsigned kept)
{
    size_t aligned = bits + upper_half;
    if (aligned <= kept)
        return (unsigned)(source->words[0] << (kept - aligned));
    size_t drop = aligned - kept, whole = drop / 64;
    unsigned part = drop % 64;
    uint64_t index = source->words[whole] >> part;
    if (part && whole + 1 < source->count)
        index |= source->words[whole + 1] << (64 - part);
    bool half = (source->words[(drop - 1) / 64] >> ((drop - 1) % 64)) & 1;
    return (unsigned)index + half;
}

/* A leading64-bit interval can prove the existing AGM admission without allocating a scaled
 * mantissa and subtracting its anchor. Ambiguous boundary prefixes retain that complete test. */
static bool logarithm_mean_prefix(const numf_view_t *source, unsigned index, bool upper, size_t precision)
{
    unsigned shift = (unsigned)__builtin_clzll(source->words[source->count - 1]);
    uint64_t leading = source->words[source->count - 1] << shift;
    if (shift && source->count > 1) leading |= source->words[source->count - 2] >> (64 - shift);
    unsigned __int128 anchor = (unsigned __int128)index << (58 + upper);
    unsigned __int128 distance = leading >= anchor ? leading - anchor : anchor - leading - 1;
    size_t reduction = precision / 256;
    return reduction > 63u + upper ? distance != 0 :
        distance >= (UINT64_C(1) << (63u + upper - reduction));
}

/* AGM is monotone and homogeneous in its positive inputs. Each rounded mean/root step perturbs
 * both endpoints by at most two relative working ulps; propagation therefore grows with iteration
 * count, rather than with their initial ratio. Once the relative gap is below 2^(-q/2-4), the
 * arithmetic mean differs from the exact common limit by less than one working ulp. Earlier
 * close-pair corrections have their remainder bounded separately below. */
/* A term bounded by m*2^(-multiple*common) needs only the remaining absolute-result bits and guard budget. */
static size_t mean_correction_precision(size_t q, size_t common, unsigned multiple)
{
    size_t omitted = multiple * common;
    return omitted < q ? q - omitted + 32 : 32;
}

static numf_t *logarithm_mean(const numf_t *ratio, size_t q)
{
    /* The initial pair is exactly (1,ratio): take its first means directly, avoiding a copy,
     * multiplication by one and convergence comparison across its deliberately distant exponents. */
    numf_t *v[5] = {numf_with_long(ratio, 1, NUMF_ADD, q), numf_sqrt(ratio, q)};
    v[0] = numf_scaled_take(v[0], -1, false);
    numf_t *result = NULL;
    unsigned levels = 64u - (unsigned)__builtin_clzll(q);
    for (unsigned iteration = 0; v[0] && v[1] && iteration < 3 * levels + 16; ++iteration) {
        size_t stopping = (q + 1) / 2 + 5;
        size_t common = numf_common_prefix(v[0], v[1], stopping + 1);
        /* Adjacent binades can have a tiny gap despite having no common leading digits.
         * Preserve exact cancellation there; distant initial exponents need no subtraction. */
        if (!common) {
            __int128 a = numf_top(v[0]), b = numf_top(v[1]);
            if (a + 1 == b || b + 1 == a) {
                if (!numf_replace(&v[2], numf_binary(v[0], v[1], NUMF_SUBTRACT, q)))
                    break;
                __int128 shared = (a < b ? a : b) - numf_top(v[2]);
                if (shared > 0)
                    common = shared > (__int128)stopping ? stopping + 1 : (size_t)shared;
            }
        }
        if (!numf_replace(&v[3], numf_binary(v[0], v[1], NUMF_ADD, q)))
            break;
        v[3] = numf_scaled_take(v[3], -1, false);
        if (!v[3])
            break;
        if (common > stopping) {
            result = v[3];
            v[3] = NULL;
            break;
        }
        /* With m=(a+b)/2, d=a-b and c=d^2/(16*m),
         * AGM(a,b)=m-c-5*c^2/(4*m)+O(d^6/m^5). For t=d/(2*m), its reciprocal
         * hypergeometric series has coefficients (binomial(2*j,j)/4^j)^2<=1.
         * On t^2<=1/16, the reciprocal's tail after 1-t^2/4-5*t^4/64 is <4*t^6.
         * Adding -11*t^6/256 leaves a tail <4*t^8; adding -469*t^8/16384 leaves <4*t^10.
         * Indeed the positive hypergeometric coefficients have increasing adjacent ratios;
         * their reciprocal coefficients after the unit term are negative with magnitude at most one.
         * The omitted tail is therefore bounded by t^(2j)/(1-t^2)<2*t^(2j).
         * A q/10+6-bit common prefix permits the eighth-order form; q/8+6 permits the sixth-order
         * form and q/6+6 permits the fourth-order form. The eighth-order first correction needs
         * four-fifths precision plus32 bits, its combined remainder three-fifths plus32 bits, and
         * its innermost linear factor two-fifths plus32 bits.
         * The first correction is below 2^(-q/4-14)*m in the sixth-order form:
         * three-quarters precision plus24 bits suffices. In the fourth-order form it is
         * below 2^(-q/3-14)*m, requiring two-thirds precision plus24 bits; its square
         * needs only one-third precision plus24 bits. When the prefix already
         * exceeds q/4+6, retain the cheaper quadratic correction and its half-width work.
         * The actual measured common prefix can be longer than these admission bounds. Choose each
         * correction budget as max(0,q-j*common)+32 for its m*2^(-j*common) magnitude bound, rather
         * than paying for the worst admitted fraction. All terms are positive before subtraction,
         * and the extra32 bits cover their product, division and Horner reconstruction errors.
         * All forms stay within the propagated working-ulp budget above. */
        if (common > (q + 9) / 10 + 6) {
            bool eighth = common <= (q + 7) / 8 + 6;
            bool sixth = common <= (q + 5) / 6 + 6;
            bool fourth = common <= (q + 3) / 4 + 6;
            size_t reduced = mean_correction_precision(q, common, 2);
            if (!numf_replace(&v[2], numf_binary(v[0], v[1], NUMF_SUBTRACT, reduced)) ||
                !numf_replace(&v[4], numf_binary(v[2], v[2], NUMF_MULTIPLY, reduced)))
                break;
            v[4] = numf_scaled_take(v[4], -4, false);
            if (!v[4] || !numf_replace(&v[2], numf_binary(v[4], v[3], NUMF_DIVIDE, reduced)))
                break;
            if (fourth) {
                size_t shorter = mean_correction_precision(q, common, 4);
                if (eighth) {
                    /* With u=c/m, the remaining terms are c*u*(5+u*(11+469*u/16))/4. */
                    size_t inner = mean_correction_precision(q, common, 6);
                    if (!numf_replace(&v[4], numf_binary(v[2], v[3], NUMF_DIVIDE, shorter)) ||
                        !numf_replace(&v[0], numf_with_long(v[4], 469, NUMF_MULTIPLY, inner)))
                        break;
                    v[0] = numf_scaled_take(v[0], -4, false);
                    if (!v[0] || !numf_replace(&v[0], numf_with_long(v[0], 11, NUMF_ADD, inner)) ||
                        !numf_replace(&v[0], numf_binary(v[0], v[4], NUMF_MULTIPLY, shorter)) ||
                        !numf_replace(&v[0], numf_with_long(v[0], 5, NUMF_ADD, shorter)) ||
                        !numf_replace(&v[4], numf_binary(v[4], v[0], NUMF_MULTIPLY, shorter)) ||
                        !numf_replace(&v[4], numf_binary(v[4], v[2], NUMF_MULTIPLY, shorter)))
                        break;
                    v[4] = numf_scaled_take(v[4], -2, false);
                    if (!v[4]) break;
                } else if (sixth) {
                    /* With u=c/m, both remaining terms are c*u*(5+11*u)/4. Their leading
                     * magnitude is <2^(-q/2-28)*m, so half-width work plus24 bits suffices. */
                    if (!numf_replace(&v[4], numf_binary(v[2], v[3], NUMF_DIVIDE, shorter)) ||
                        !numf_replace(&v[0], numf_with_long(v[4], 11, NUMF_MULTIPLY, shorter)) ||
                        !numf_replace(&v[0], numf_with_long(v[0], 5, NUMF_ADD, shorter)) ||
                        !numf_replace(&v[4], numf_binary(v[4], v[0], NUMF_MULTIPLY, shorter)) ||
                        !numf_replace(&v[4], numf_binary(v[4], v[2], NUMF_MULTIPLY, shorter)))
                        break;
                    v[4] = numf_scaled_take(v[4], -2, false);
                    if (!v[4])
                        break;
                } else {
                    if (!numf_replace(&v[4], numf_binary(v[2], v[2], NUMF_MULTIPLY, shorter)) ||
                        !numf_replace(&v[4], numf_with_long(v[4], 5, NUMF_MULTIPLY, shorter)))
                        break;
                    v[4] = numf_scaled_take(v[4], -2, false);
                    if (!v[4] || !numf_replace(&v[4], numf_binary(v[4], v[3], NUMF_DIVIDE, shorter)))
                        break;
                }
            }
            if (!numf_replace(&v[3], numf_binary(v[3], v[2], NUMF_SUBTRACT, q)) ||
                (fourth && !numf_replace(&v[3], numf_binary(v[3], v[4], NUMF_SUBTRACT, q))))
                break;
            result = v[3];
            v[3] = NULL;
            break;
        }
        if (!numf_replace(&v[4], numf_binary(v[0], v[1], NUMF_MULTIPLY, q)) ||
            !numf_replace(&v[1], numf_sqrt(v[4], q)))
            break;
        numf_free(v[0]);
        v[0] = v[3];
        v[3] = NULL;
    }
    numf_clear(v, 5);
    return result;
}

/* For s=m*2^k, 1<=m<2 and k=ceil(q/2)+16, the elliptic-integral expansion gives
 * pi/(2 AGM(1,4/s)) = log(s) + O(log(s)/s^2). Its tail is below q*2^(-q-28).
 * Let L=bit_length(p), I<=3L+20, and u=2^-q. Rounded positive means and roots perturb each
 * endpoint by at most two relative ulps. Monotonicity and homogeneity bound the propagated
 * relative error by (8I+32)*u, including the final close-pair correction. Reconstruction,
 * constant-prefix truncation and cancellation for |log(x)|>=1/128 stay conservatively below
 * 2^16*p*L*u; large source exponents increase the result and coefficient together.
 * At q=p+6+L this is below1024L p-bit ulps. For p>=2048,8L<p, so1024L<128p:
 * the approximation fits the same 128p-ulp seed budget as the ordinary logarithm series.
 * The existing outer relative enclosure decides the requested result, refining ambiguous endpoints;
 * no intermediate correctly rounded logarithm is required. */
static numf_t *logarithm_agm(const numf_view_t *source, size_t source_bits, size_t p)
{
    unsigned levels = 64u - (unsigned)__builtin_clzll(p);
    size_t q = p + 6 + levels;
    if (!num_precision_valid(q)) {
        errno = EOVERFLOW;
        return NULL;
    }
    int64_t k = (int64_t)((q + 1) / 2 + 16);
    __int128 exponent = (__int128)source->scale + source_bits - 1;
    if (exponent < LONG_MIN || exponent > LONG_MAX) {
        errno = EOVERFLOW;
        return NULL;
    }
    numf_view_t scaled = *source;
    scaled.scale = k + 1 - (int64_t)source_bits;
    uint64_t four = 4;
    numf_view_t numerator = {.words = &four, .count = 1};
    numf_t *v[4] = {numf_binary_views(&numerator, &scaled, NUMF_DIVIDE, q)};
    numf_t *result = NULL;
    numf_view_t pi, log_two, denominator;
    __int128 coefficient = exponent - k;
    if (!v[0] || !logarithm_constant_view(NUMF_CONST_PI, q, &pi) ||
        (coefficient && !logarithm_constant_view(NUMF_CONST_LN2, q, &log_two)) ||
        !numf_replace(&v[1], logarithm_mean(v[0], q)))
        goto finish;
    v[1] = numf_scaled_take(v[1], 1, false);
    uint64_t factor = coefficient < 0 ? (uint64_t)-coefficient : (uint64_t)coefficient;
    numf_view_t multiplier = {.words = &factor, .count = 1, .negative = coefficient < 0};
    if (!v[1] || !numf_borrow(v[1], &denominator) ||
        !numf_replace(&v[2], numf_binary_views(&pi, &denominator, NUMF_DIVIDE, q)))
        goto finish;
    /* Combine e*ln(2)-k*ln(2) before arithmetic; retain the wider exact signed coefficient. */
    if (coefficient &&
        (!numf_replace(&v[3], numf_binary_views(&log_two, &multiplier, NUMF_MULTIPLY, q)) ||
         !numf_replace(&v[2], numf_binary(v[2], v[3], NUMF_ADD, q))))
        goto finish;
    result = numf_with_precision(v[2], p);
finish:
    numf_clear(v, 4);
    return result;
}

static numf_t *logarithm(const numf_t *x, size_t p)
{
    numf_view_t source;
    if (!numf_borrow(x, &source))
        return NULL;
    if (!source.count || source.negative) {
        errno = EDOM;
        return NULL;
    }
    size_t source_bits = (source.count - 1) * 64 + 64 - __builtin_clzll(source.words[source.count - 1]);
    bool upper_half = source_bits > 1 &&
        ((source.words[(source_bits - 2) / 64] >> ((source_bits - 2) % 64)) & 1);
    __int128 top = numf_top(x), exponent = top - 1 + upper_half;
    if (exponent < LONG_MIN || exponent > LONG_MAX) {
        errno = EOVERFLOW;
        return NULL;
    }
    /* Medium budgets amortise a finer anchor through fewer residual terms. Wide budgets retain
     * the original grid and its original series/AGM admission, independently of cache growth. */
    unsigned kept = p < 4096 ? p < 512 ? 9 : 11 : 6, base = 1u << (kept - 1);
    unsigned index = logarithm_index(&source, source_bits, upper_half, kept);
    if (p >= 4096 && (index != 32 || exponent) && logarithm_mean_prefix(&source, index, upper_half, p))
        return logarithm_agm(&source, source_bits, p);
    /* Centre the mantissa on one: numbers just below one must not subtract nearly equal logarithms. */
    numf_t *v[6] = {numf_from_words(source.words, source.count, kept - upper_half - (int64_t)source_bits, false,
                                    source_bits > p ? source_bits : p)};
    numf_t *result = NULL;
    if (!v[0] || !numf_replace(&v[1], numf_with_long(v[0], -(long)index, NUMF_ADD, p)))
        goto finish;
    /* Exact anchors and tiny residuals already need few series terms. Their exponent comparison
     * keeps those cheap paths even at wide precision. Since 32*m+n lies in [48,96], the residual
     * top relative to64 estimates the odd-series length; require approximately128 terms before
     * selecting AGM. Small precisions and cancellation around one retain the local series. */
    if (p >= 4096 && (index != 32 || exponent) &&
        numf_top(v[1]) >= 6 - (__int128)(p / 256)) {
        result = logarithm_agm(&source, source_bits, p);
        goto finish;
    }
    const numf_t *anchor = index != base ? numf_log_anchor_borrow(index, p) : NULL;
    if (index != base && !anchor)
        goto finish;
    /* m stays in [3/4,3/2), |base*m-n|<=1/2, and the residual ratio is at most
     * 1/(3*base-1): 1/95, 1/767 or 1/3071 on the three nested grids.
     * The short residual series and immutable ln(n/base) reconstruct ln(m). Only n=base occurs close
     * enough to one for logarithmic cancellation, where the anchor is exactly zero and is omitted. */
    if (!numf_replace(&v[2], numf_with_long(v[0], index, NUMF_ADD, p)) ||
        !numf_replace(&v[3], numf_binary(v[1], v[2], NUMF_DIVIDE, p)) ||
        !numf_replace(&v[4], numf_log_series(v[3], p)))
        goto finish;
    if (anchor) {
        numf_view_t residual, offset;
        if (!numf_borrow(v[4], &residual) || !constant_prefix_view(anchor, p, &offset) ||
            !numf_replace(v + 4, numf_binary_views(&residual, &offset, NUMF_ADD, p))) goto finish;
    }
    if (!exponent) {
        result = v[4];
        v[4] = NULL;
    } else {
        if (numf_replace(v + 5, constant_long_product(NUMF_CONST_LN2, (long)exponent, p)))
            result = numf_binary(v[4], v[5], NUMF_ADD, p);
    }
finish:
    numf_clear(v, 6);
    return result;
}

static numf_t *logarithm_one_plus(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    __int128 top = view.count ? (__int128)view.scale + (view.count - 1) * 64 + 64 -
                                __builtin_clzll(view.words[view.count - 1]) : INT64_MIN;
    if (view.negative && view.count && top > 0) {
        errno = EDOM;
        return NULL;
    }
    /* Tiny arguments retain the cancellation-free ratio. At |x|>=1/32, rounding 1+x
     * adds less than 64 working ulps to log1p's relative error, within the guarded
     * composition bound. The shared logarithm grid then avoids a long unreduced series. */
    if (top < -4) {
        numf_t *denominator = numf_with_long(x, 2, NUMF_ADD, p);
        numf_t *ratio = denominator ? numf_binary(x, denominator, NUMF_DIVIDE, p) : NULL;
        numf_t *result = ratio ? numf_log_series(ratio, p) : NULL;
        numf_free(denominator);
        numf_free(ratio);
        return result;
    }
    /* Exact dyadic addition preserves a small distance from -1 before logarithm normalisation. */
    size_t source = numf_precision(x);
    numf_t *sum = numf_with_long(x, 1, NUMF_ADD, source > p ? source : p);
    numf_t *result = sum ? logarithm(sum, p) : NULL;
    numf_free(sum);
    return result;
}

static numf_t *scaled_exponential(const numf_t *x, size_t p, numf_constant_t constant)
{
    numf_t *argument = constant_binary(x, constant, NUMF_MULTIPLY, p);
    numf_t *result = argument ? exponential(argument, p) : NULL;
    numf_free(argument);
    return result;
}

/* A guarded reciprocal constant permits multiplication with the same two rounding contributions
 * as division by its guarded base. The logarithm's existing seed enclosure covers both choices. */
static numf_t *scaled_logarithm(const numf_t *x, size_t p, numf_constant_t constant, numf_operation_t operation)
{
    numf_t *log = logarithm(x, p);
    numf_t *result = log ? constant_binary(log, constant, operation, p) : NULL;
    numf_free(log);
    return result;
}

static bool integer_exponent(const numf_t *x, long *integer)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return false;
    if (!view.count) {
        *integer = 0;
        return true;
    }
    uint64_t limit = (uint64_t)LONG_MAX + view.negative;
    if (view.count != 1 || view.scale < 0 || view.scale >= (int64_t)(sizeof(long) * CHAR_BIT) ||
        view.words[0] > limit >> view.scale)
        return false;
    uint64_t magnitude = view.words[0] << view.scale;
    *integer = view.negative ? (magnitude == limit ? LONG_MIN : -(long)magnitude) : (long)magnitude;
    return true;
}

static numf_t *exponential_two(const numf_t *x, size_t p)
{
    long exponent;
    uint64_t one = 1;
    return integer_exponent(x, &exponent) ? numf_from_words(&one, 1, exponent, false, p) :
                                          scaled_exponential(x, p, NUMF_CONST_LN2);
}

static numf_t *exponential_ten(const numf_t *x, size_t p)
{
    long exponent;
    if (!integer_exponent(x, &exponent) || exponent < -64 || exponent > 64)
        return scaled_exponential(x, p, NUMF_CONST_LN10);
    number_t ten = num_create_from_long(10), power = num_pow_int(ten, (int)exponent), n = {0}, d = {0};
    numf_t *result = num_is_valid(power) && num_get_fraction_parts(power, &n, &d) ?
        numf_from_fraction(n, d, p) : NULL;
    num_destroy(&ten);
    num_destroy(&power);
    num_destroy(&n);
    num_destroy(&d);
    return result;
}
static numf_t *logarithm_two(const numf_t *x, size_t p)
{
    return scaled_logarithm(x, p, NUMF_CONST_INVLN2, NUMF_MULTIPLY);
}

static numf_t *logarithm_ten(const numf_t *x, size_t p)
{
    return scaled_logarithm(x, p, NUMF_CONST_INVLN10, NUMF_MULTIPLY);
}

/* Function indices select direct family callbacks, without parsing names or building expression trees. */
numf_t *numf_explog_work(numf_math_t op, const numf_t *x, size_t p)
{
    numf_t *endpoint = NULL;
    if (numf_exponential_range_result(op, x, p, &endpoint))
        return endpoint;
    if (op == NUMF_LOG && p <= 96 && numf_log_short_enclosed(x, p, &endpoint))
        return endpoint;
    static numf_t *(*const functions[])(const numf_t *, size_t) = {
        exponential, exponential_minus_one, exponential_two, exponential_ten,
        logarithm, logarithm_one_plus, logarithm_two, logarithm_ten
    };
    return functions[op - NUMF_EXP](x, p);
}
