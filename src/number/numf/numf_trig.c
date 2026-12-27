/**
 * @file numf_trig.c
 * @brief Native circular functions, shared range reduction and principal real inverse functions.
 *
 * Sine/cosine share quadrant reduction and Taylor powers. Inverse tangent uses reciprocal and half-angle
 * reduction before its odd-power series; wide reduced arguments refine a short seed using shared native
 * sine/cosine factors. Inverse sine/cosine factor 1-x*x as (1-x)*(1+x), preserving a
 * small endpoint distance that would be erased by rounding x*x first. No external numerical engine is used.
 */
#include <errno.h>
#include <limits.h>

#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef enum {
    CIRCULAR_UNKNOWN,
    CIRCULAR_ZERO,
    CIRCULAR_ONE,
    CIRCULAR_NEG_ONE,
    CIRCULAR_HALF,
    CIRCULAR_NEG_HALF,
    CIRCULAR_SQRT_HALF,
    CIRCULAR_NEG_SQRT_HALF,
    CIRCULAR_SQRT_THREE_HALF,
    CIRCULAR_NEG_SQRT_THREE_HALF,
    CIRCULAR_TWO,
    CIRCULAR_NEG_TWO,
    CIRCULAR_SQRT_TWO,
    CIRCULAR_NEG_SQRT_TWO,
    CIRCULAR_SQRT_THREE,
    CIRCULAR_NEG_SQRT_THREE,
    CIRCULAR_INV_SQRT_THREE,
    CIRCULAR_NEG_INV_SQRT_THREE,
    CIRCULAR_TWO_INV_SQRT_THREE,
    CIRCULAR_NEG_TWO_INV_SQRT_THREE,
    CIRCULAR_POLE
} circular_value_t;

static numf_t *named_circular_value(circular_value_t value, size_t precision)
{
    static const signed char numerators[] = {0, 0, 1, -1, 1, -1};
    if (value <= CIRCULAR_NEG_HALF) {
        numf_t *result = numf_small(numerators[value], precision);
        return value >= CIRCULAR_HALF ? numf_scaled_take(result, -1, false) : result;
    }
    numf_constant_t constant = value < CIRCULAR_SQRT_THREE_HALF ?
        NUMF_CONST_SQRT_HALF : NUMF_CONST_SQRT3_OVER_TWO;
    numf_t *result = numf_constant_work(constant, precision);
    return value & 1 ? numf_scaled_take(result, 0, true) : result;
}

/* Only the recorded mathematical identity selects a row. Ordinary dyadics, including rounded pi,
 * keep their ordinary numerical meaning. Both outputs commit together even on allocation failure. */
static bool named_circular_values(const numf_t *value, circular_value_t *sine, circular_value_t *cosine)
{
    static const struct { circular_value_t sine, cosine; } values[24] = {
        [ 0] = {CIRCULAR_ZERO,                CIRCULAR_ONE},
        [ 2] = {CIRCULAR_HALF,                CIRCULAR_SQRT_THREE_HALF},
        [ 3] = {CIRCULAR_SQRT_HALF,           CIRCULAR_SQRT_HALF},
        [ 4] = {CIRCULAR_SQRT_THREE_HALF,      CIRCULAR_HALF},
        [ 6] = {CIRCULAR_ONE,                 CIRCULAR_ZERO},
        [ 8] = {CIRCULAR_SQRT_THREE_HALF,      CIRCULAR_NEG_HALF},
        [ 9] = {CIRCULAR_SQRT_HALF,           CIRCULAR_NEG_SQRT_HALF},
        [10] = {CIRCULAR_HALF,                CIRCULAR_NEG_SQRT_THREE_HALF},
        [12] = {CIRCULAR_ZERO,                CIRCULAR_NEG_ONE},
        [14] = {CIRCULAR_NEG_HALF,            CIRCULAR_NEG_SQRT_THREE_HALF},
        [15] = {CIRCULAR_NEG_SQRT_HALF,       CIRCULAR_NEG_SQRT_HALF},
        [16] = {CIRCULAR_NEG_SQRT_THREE_HALF,  CIRCULAR_NEG_HALF},
        [18] = {CIRCULAR_NEG_ONE,             CIRCULAR_ZERO},
        [20] = {CIRCULAR_NEG_SQRT_THREE_HALF,  CIRCULAR_HALF},
        [21] = {CIRCULAR_NEG_SQRT_HALF,       CIRCULAR_SQRT_HALF},
        [22] = {CIRCULAR_NEG_HALF,            CIRCULAR_SQRT_THREE_HALF},
    };
    unsigned cycle;
    if (!numf_pi_cycle(value, &cycle) || !values[cycle].sine)
        return false;
    *sine = values[cycle].sine;
    *cosine = values[cycle].cosine;
    return true;
}

static int named_circular_pair(const numf_t *value, size_t precision, numf_t **sine, numf_t **cosine)
{
    circular_value_t sine_value, cosine_value;
    if (!named_circular_values(value, &sine_value, &cosine_value))
        return 0;
    numf_t *s = named_circular_value(sine_value, precision);
    numf_t *c = s ? named_circular_value(cosine_value, precision) : NULL;
    if (!s || !c) {
        numf_free(s);
        numf_free(c);
        return -1;
    }
    *sine = s;
    *cosine = c;
    return 1;
}

/* sqrt(3)/3 has no exact dyadic halfway case. The guarded root, division and optional exact doubling
 * contribute fewer than eight relative working ulps; a thirty-two-ulp enclosure is conservative. */
static number_t circular_thirds(circular_value_t value, size_t precision)
{
    size_t extra = 32;
    for (;;) {
        if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
            errno = EOVERFLOW;
            return (number_t){0};
        }
        size_t working = precision + extra;
        const numf_t *root = numf_constant_borrow(NUMF_CONST_SQRT3, working);
        numf_t *work = root ? numf_with_long(root, 3, NUMF_DIVIDE, working) : NULL;
        if (!work)
            return (number_t){0};
        if (value == CIRCULAR_TWO_INV_SQRT_THREE)
            work = numf_scaled_take(work, 1, false);
        if (!work)
            return (number_t){0};
        numf_t *rounded = NULL;
        int status = numf_round_relative(work, 5, precision, &rounded);
        numf_free(work);
        if (status < 0)
            return (number_t){0};
        if (status)
            return num_float_publish(rounded);
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            return (number_t){0};
        }
        extra *= 2;
    }
}

/* Scalar dispatch shares the paired identity rows. A small magnitude matrix describes the closed
 * quotients; sign is independent and unrecognised algebraic combinations retain numerical evaluation. */
number_t numf_named_circular(const numf_t *value, numf_math_t operation, size_t precision, bool *handled)
{
    static const struct { unsigned numerator, denominator; } policies[NUMF_MATH_COUNT] = {
        [NUMF_SIN]   = {1, 3},
        [NUMF_COS]   = {2, 3},
        [NUMF_TAN]   = {1, 2},
        [NUMF_COT]   = {2, 1},
        [NUMF_SEC]   = {3, 2},
        [NUMF_COSEC] = {3, 1},
    };
    static const circular_value_t quotients[5][5] = {
        [0] = {CIRCULAR_UNKNOWN, CIRCULAR_ZERO, CIRCULAR_ZERO, CIRCULAR_ZERO, CIRCULAR_ZERO},
        [1] = {CIRCULAR_POLE, CIRCULAR_ONE, CIRCULAR_TWO, CIRCULAR_SQRT_TWO, CIRCULAR_TWO_INV_SQRT_THREE},
        [2] = {CIRCULAR_POLE, CIRCULAR_HALF, CIRCULAR_ONE, CIRCULAR_SQRT_HALF, CIRCULAR_INV_SQRT_THREE},
        [3] = {CIRCULAR_POLE, CIRCULAR_SQRT_HALF, CIRCULAR_SQRT_TWO, CIRCULAR_ONE, CIRCULAR_UNKNOWN},
        [4] = {CIRCULAR_POLE, CIRCULAR_SQRT_THREE_HALF, CIRCULAR_SQRT_THREE, CIRCULAR_UNKNOWN, CIRCULAR_ONE},
    };
    static const number_t *const literals[8] = {
        [0] = &NUM_ZERO,
        [1] = &NUM_ONE,
        [2] = &NUM_HALF,
        [3] = &NUM_SQRT_HALF,
        [4] = &NUM_SQRT3_OVER_TWO,
        [5] = &NUM_TWO,
        [6] = &NUM_SQRT2,
        [7] = &NUM_SQRT3,
    };
    if (!handled || !num_precision_valid(precision) || (unsigned)operation >= NUMF_MATH_COUNT) {
        errno = EINVAL;
        return (number_t){0};
    }
    *handled = false;
    circular_value_t values[3] = {0, 0, CIRCULAR_ONE};
    if (!policies[operation].numerator || !named_circular_values(value, values, values + 1))
        return (number_t){0};
    unsigned numerator = values[policies[operation].numerator - 1];
    unsigned denominator = values[policies[operation].denominator - 1];
    unsigned result = quotients[numerator >> 1][denominator >> 1];
    if (!result)
        return (number_t){0};
    *handled = true;
    bool negative = (numerator > CIRCULAR_ZERO && (numerator & 1)) !=
                    (denominator > CIRCULAR_ZERO && (denominator & 1));
    if (result == CIRCULAR_POLE)
        return num_clone(negative ? NUM_NINF : NUM_INF);
    number_t answer;
    if (result >= CIRCULAR_INV_SQRT_THREE)
        answer = circular_thirds((circular_value_t)result, precision);
    else {
        number_t literal = *literals[result >> 1];
        bool exact = result <= CIRCULAR_NEG_HALF || result == CIRCULAR_TWO;
        answer = exact || precision == num_get_default_prec_bits() ?
            num_clone(literal) : num_const_prec(literal, precision);
    }
    if (negative && result != CIRCULAR_ZERO && num_is_valid(answer)) {
        number_t negated = num_neg(answer);
        num_destroy(&answer);
        answer = negated;
    }
    return answer;
}

/* The positive denominator avoids cancellation even when the tangent is tiny or negative. */
static bool halve_tangent(numf_t **angle, numf_t **square, numf_t **denominator, size_t p)
{
    return numf_replace(square, numf_binary(*angle, *angle, NUMF_MULTIPLY, p)) &&
           numf_replace(square, numf_with_long(*square, 1, NUMF_ADD, p)) &&
           numf_replace(denominator, numf_sqrt(*square, p)) &&
           numf_replace(denominator, numf_with_long(*denominator, 1, NUMF_ADD, p)) &&
           numf_replace(angle, numf_binary(*angle, *denominator, NUMF_DIVIDE, p));
}

/* At wide precision, several roots cost less than hundreds of full-width power products.
 * Stop above 2^-16 so the existing fixed-grid series retains its established relative error budget.
 * Each stable reduction adds a bounded relative rounding error; fewer than sixteen steps remain
 * well inside the family's existing 128*p-ulp working enclosure. Scaling back by 2^h is exact. */
static numf_t *atan_halved_series(const numf_t *x, size_t p)
{
    numf_t *v[3] = {numf_scaled(x, 0, false, p)};
    numf_t *result = NULL;
    unsigned halves = 0;
    if (!v[0])
        goto finish;
    while (numf_top(v[0]) > -14) {
        if (!halve_tangent(v, v + 1, v + 2, p))
            goto finish;
        ++halves;
    }
    result = numf_series_work(NUMF_SERIES_ATAN, v[0], p);
    if (result)
        result = numf_scaled_take(result, halves, false);
finish:
    numf_clear(v, 3);
    return result;
}

/* With alpha=atan(x), the update a+(x*cos(a)-sin(a))*cos(a) has error
 * e-sin(e)*cos(e)+x*sin(e)^2. For |x|<1/2 and |e|<1/16 its magnitude is below e^2.
 * The 96-bit reduced-series seed has at least eighty absolute correct bits under its 128*p-ulp
 * budget. Each step doubles that bound; thirty-two guards plus bit_length(p) cover the shared
 * sine/cosine seed and arithmetic errors. Final absolute error below 2^(-p-24), with |x|>=2^-17,
 * fits comfortably inside the ordinary 128*p-ulp seed enclosure. No approximate host seed is used. */
static numf_t *atan_newton(const numf_t *x, size_t p)
{
    unsigned guard = 32u + 64u - (unsigned)__builtin_clzll(p);
    if (p > SIZE_MAX - 24 - guard) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t target = p + 24, bits = target;
    /* Work backwards from the final budget so its last Newton step is preceded by half-width work,
     * rather than an accidental second almost-full-width evaluation near a power-of-two budget. */
    while (bits > 80)
        bits = (bits + 1) / 2;
    numf_t *v[5] = {numf_atan_series(x, 96)};
    numf_t *result = NULL;
    while (v[0] && bits < target) {
        size_t next = bits > target / 2 ? target : bits * 2;
        size_t working = next + guard;
        if (!num_precision_valid(working)) {
            errno = EOVERFLOW;
            break;
        }
        numf_free(v[1]);
        numf_free(v[2]);
        v[1] = v[2] = NULL;
        if (!numf_sincos_work(v[0], working, v + 1, v + 2) ||
            !numf_replace(v + 3, numf_binary(x, v[2], NUMF_MULTIPLY, working)) ||
            !numf_replace(v + 3, numf_binary(v[3], v[1], NUMF_SUBTRACT, working)) ||
            !numf_replace(v + 4, numf_binary(v[3], v[2], NUMF_MULTIPLY, working)) ||
            !numf_replace(v, numf_binary(v[0], v[4], NUMF_ADD, working)))
            goto finish;
        bits = next;
    }
    if (v[0] && bits == target)
        result = numf_with_precision(v[0], p);
finish:
    numf_clear(v, 5);
    return result;
}

/* The alternating series is used only after its caller proves a rapidly convergent argument. */
numf_t *numf_atan_series(const numf_t *x, size_t p)
{
    __int128 top = numf_top(x);
    if (p >= 4096 && top >= -16 && top <= -6)
        return atan_halved_series(x, p);
    if (p >= 4096 && top >= -16 && top <= -1)
        return atan_newton(x, p);
    if (p >= 2048 && top > -14)
        return atan_halved_series(x, p);
    if (top >= -16)
        return numf_series_work(NUMF_SERIES_ATAN, x, p);
    numf_t *v[4] = {numf_scaled(x, 0, false, p), numf_scaled(x, 0, false, p),
                    numf_binary(x, x, NUMF_MULTIPLY, p), NULL};
    numf_t *result = NULL;
    if (!v[0] || !v[1] || !v[2] || !numf_replace(&v[2], numf_take_scaled(v + 2, 0, true)))
        goto finish;
    for (long n = 3; n < LONG_MAX - 2; n += 2) {
        if (!numf_replace(&v[0], numf_binary(v[0], v[2], NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[3], numf_with_long(v[0], n, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[1], numf_binary(v[1], v[3], NUMF_ADD, p)))
            goto finish;
        if (numf_term_done(v[3], v[1], p)) {
            result = v[1];
            v[1] = NULL;
            break;
        }
    }
finish:
    numf_clear(v, 4);
    return result;
}

/* Cache generation deliberately bypasses the anchor lookup to keep construction acyclic. */
numf_t *numf_atan_seed_work(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    if (!view.count)
        return numf_scaled(x, 0, false, p);
    numf_t *v[6] = {numf_scaled(x, 0, view.negative, p), numf_small(1, p)};
    numf_t *result = NULL;
    unsigned halves = 0;
    bool inverse = v[0] && v[1] && numf_order(v[0], v[1]) > 0;
    if (!v[0] || !v[1] || (inverse && !numf_replace(&v[0], numf_binary(v[1], v[0], NUMF_DIVIDE, p))))
        goto finish;
    while (numf_top(v[0]) > -3) {
        if (!halve_tangent(v, v + 2, v + 3, p))
            goto finish;
        ++halves;
    }
    if (!numf_replace(&v[4], numf_atan_series(v[0], p)) ||
        !numf_replace(&v[4], numf_take_scaled(v + 4, halves, false)))
        goto finish;
    if (inverse) {
        if (!numf_replace(&v[5], numf_constant_work(NUMF_CONST_PI, p)) ||
            !numf_replace(&v[5], numf_take_scaled(v + 5, -1, false)) ||
            !numf_replace(&v[4], numf_binary(v[5], v[4], NUMF_SUBTRACT, p)))
            goto finish;
    }
    result = numf_take_scaled(v + 4, 0, view.negative);
finish:
    numf_clear(v, 6);
    return result;
}

static unsigned atan_index(const numf_view_t *view)
{
    int64_t scale = view->scale + 4;
    if (scale >= 0)
        return (unsigned)(view->words[0] << scale);
    size_t drop = (size_t)-scale, whole = drop / 64;
    unsigned part = drop % 64;
    uint64_t integer = whole < view->count ? view->words[whole] >> part : 0;
    if (part && whole + 1 < view->count)
        integer |= view->words[whole + 1] << (64 - part);
    bool half = drop && (drop - 1) / 64 < view->count &&
                ((view->words[(drop - 1) / 64] >> ((drop - 1) % 64)) & 1);
    return (unsigned)integer + half;
}

/* Grid seeds use at most two stable half-angle reductions and a reduced odd series. Their native
 * rounding error is below 128*p ulps; the shared cache supplies an additional 64 guard bits. */
int numf_atan_grid_enclosed(const numf_t *x, size_t precision, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return -1;
    if (precision > 8100 || view.count != 1 || view.scale < -4 || view.scale > 0 || numf_top(x) > 1)
        return 0;
    unsigned index = atan_index(&view);
    if (index > 16)
        return 0;
    const numf_t *anchor = numf_atan_anchor_borrow(index, precision);
    if (!anchor)
        return -1;
    unsigned radius = 64u - (unsigned)__builtin_clzll(numf_precision(anchor)) + 8;
    numf_t *rounded = NULL;
    int status = numf_round_relative(anchor, radius, precision, &rounded);
    if (status > 0 && view.negative) {
        numf_t *negative = numf_scaled(rounded, 0, true, precision);
        numf_free(rounded);
        rounded = negative;
        if (!rounded)
            status = -1;
    }
    if (status > 0)
        *result = rounded;
    return status;
}

static numf_t *inverse_tangent(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    if (!view.count || numf_top(x) <= -3)
        return numf_atan_seed_work(x, p);
    /* Exact grid arguments use the same anchors as general reduction, without constructing a tail. */
    if (view.count == 1 && view.scale >= -4 && view.scale <= 0 && numf_top(x) <= 1) {
        unsigned index = atan_index(&view);
        if (index <= 16) {
            const numf_t *anchor = numf_atan_anchor_borrow(index, p);
            return anchor ? numf_scaled(anchor, 0, view.negative, p) : NULL;
        }
    }
    numf_t *v[6] = {numf_scaled(x, 0, view.negative, p), numf_small(1, p)};
    numf_t *result = NULL;
    bool inverse = v[0] && v[1] && numf_order(v[0], v[1]) > 0;
    if (!v[0] || !v[1] || (inverse && !numf_replace(&v[0], numf_binary(v[1], v[0], NUMF_DIVIDE, p))))
        goto finish;
    numf_view_t reduced;
    if (!numf_borrow(v[0], &reduced))
        goto finish;
    unsigned index = atan_index(&reduced);
    const numf_t *anchor = numf_atan_anchor_borrow(index, p);
    uint64_t word = index;
    if (!anchor || !numf_replace(&v[2], numf_from_words(&word, word != 0, -4, false, p)) ||
        !numf_replace(&v[3], numf_binary(v[0], v[2], NUMF_SUBTRACT, p)) ||
        !numf_replace(&v[2], numf_binary(v[0], v[2], NUMF_MULTIPLY, p)) ||
        !numf_replace(&v[2], numf_with_long(v[2], 1, NUMF_ADD, p)) ||
        !numf_replace(&v[3], numf_binary(v[3], v[2], NUMF_DIVIDE, p)) ||
        !numf_replace(&v[4], numf_atan_series(v[3], p)) ||
        !numf_replace(&v[4], numf_binary(anchor, v[4], NUMF_ADD, p)))
        goto finish;
    if (inverse && (!numf_replace(&v[5], numf_constant_work(NUMF_CONST_PI, p)) ||
                    !numf_replace(&v[5], numf_take_scaled(v + 5, -1, false)) ||
                    !numf_replace(&v[4], numf_binary(v[5], v[4], NUMF_SUBTRACT, p))))
        goto finish;
    result = numf_take_scaled(v + 4, 0, view.negative);
finish:
    numf_clear(v, 6);
    return result;
}

static const struct { unsigned sine, cosine; bool negative_sine, negative_cosine; } circular_quadrants[] = {
    [0] = {0, 1, false, false},
    [1] = {1, 0, false, true },
    [2] = {0, 1, true,  true },
    [3] = {1, 0, true,  false},
};

/* Any integer turn gives the same exact identity; a nearest approximate turn merely keeps the
 * remainder short. All reduction arithmetic uses the caller's separate phase precision. */
static numf_t *circular_remainder(const numf_t *source, size_t precision, unsigned *quadrant)
{
    const numf_t *half_pi = numf_constant_borrow(NUMF_CONST_PI_2, precision);
    numf_t *values[3] = {half_pi ? numf_binary(source, half_pi, NUMF_DIVIDE, precision) : NULL};
    number_t turns = values[0] ? numf_nearest_integer(values[0]) : (number_t){0};
    numf_t *remainder = NULL;
    number_integer_view_t view;
    if (!num_is_valid(turns) || !num_integer_borrow(&turns, &view))
        goto finish;
    unsigned residue = view.count ? view.words[0] & 3 : 0;
    if (num_sign(turns) < 0)
        residue = (4 - residue) & 3;
    values[1] = numf_from_fraction(turns, NUM_ONE, precision);
    values[2] = values[1] ? numf_binary(values[1], half_pi, NUMF_MULTIPLY, precision) : NULL;
    remainder = values[2] ? numf_binary(source, values[2], NUMF_SUBTRACT, precision) : NULL;
    if (remainder)
        *quadrant = residue;
finish:
    numf_clear(values, 3);
    num_destroy(&turns);
    return remainder;
}

/* Reduction and reduced factors contribute fewer than(8+128*working) absolute working ulps.
 * A retained factor is at least2^-9 in magnitude, so its relative allowance is below
 * 136*512*working ulps. Quotient/reciprocal propagation costs at most eight times this,
 * including final arithmetic: the total stays below2^20*working ulps. The integer turn
 * need not be exact-nearest; any selected turn retains the same exact circular identity. */
static int circular_phase_enclosed(numf_math_t operation, const numf_t *source, size_t precision, numf_t **result)
{
    __int128 top = numf_top(source);
    if (top <= 8 || top > 4096 || !precision || precision > 60000)
        return 0;
    size_t logarithm = 64u - (unsigned)__builtin_clzll(precision);
    size_t working = precision + logarithm + 32;
    /* Spend at most eight already available word bits before taking a broad fallback.
     * The unchanged radius then resolves closer target midpoints without another work word. */
    if (precision >= 512) {
        size_t spare = (64 - working % 64) % 64;
        working += spare < 8 ? spare : 8;
    }
    size_t reduction = working + (size_t)top + 16;
    if (!num_precision_valid(reduction)) {
        errno = EOVERFLOW;
        return -1;
    }
    unsigned quadrant = 0;
    numf_t *remainder = circular_remainder(source, reduction, &quadrant);
    numf_t *factors[2] = {0}, *ordered[2] = {0}, *answer = NULL;
    int status = -1;
    static const unsigned char numerators[NUMF_MATH_COUNT] = {
        [NUMF_SIN]   = 1,
        [NUMF_COS]   = 2,
        [NUMF_TAN]   = 1,
        [NUMF_SEC]   = 0,
        [NUMF_COSEC] = 0,
        [NUMF_COT]   = 2,
    };
    static const unsigned char denominators[NUMF_MATH_COUNT] = {
        [NUMF_SIN]   = 0,
        [NUMF_COS]   = 0,
        [NUMF_TAN]   = 2,
        [NUMF_SEC]   = 2,
        [NUMF_COSEC] = 1,
        [NUMF_COT]   = 1,
    };
    unsigned n = numerators[operation], d = denominators[operation];
    bool single = !n || !d;
    __int128 reduced_top = numf_top(remainder);
    unsigned target = (n ? n : d) - 1;
    unsigned factor = target ? circular_quadrants[quadrant].cosine : circular_quadrants[quadrant].sine;
    bool negative = target ? circular_quadrants[quadrant].negative_cosine :
                             circular_quadrants[quadrant].negative_sine;
    if ((single || !factor) && precision <= 256 && remainder) {
        static const numf_math_t single_operations[2][2] = {
            {NUMF_SIN, NUMF_COS},
            {NUMF_COSEC, NUMF_SEC},
        };
        numf_math_t reduced_operation = single ? single_operations[!n][factor] : NUMF_TAN;
        status = numf_series_circular_enclosed(remainder, reduced_operation,
                                                precision, -(__int128)working - 12, &answer);
        if (status) {
            if (status > 0) {
                if (!single)
                    negative = circular_quadrants[quadrant].negative_sine !=
                               circular_quadrants[quadrant].negative_cosine;
                answer = numf_scaled_take(answer, 0, negative);
                if (!answer) {
                    status = -1;
                    goto finish;
                }
                *result = answer;
                answer = NULL;
            }
            goto finish;
        }
        status = -1;
    }
    /* A single factor can use the same polynomial family as the pair. Keep binary splitting
     * beyond its coefficient grid rather than introducing a longer direct recurrence. */
    bool one_factor_grid = working <= 256 || (precision >= 512 &&
        working + 32 + 64u - (unsigned)__builtin_clzll(working) < NUMF_SERIES_COEFFICIENT_BITS);
    if (single && one_factor_grid && reduced_top >= -16 && reduced_top <= 0) {
        numf_t *value = numf_series_circular_factor(remainder, factor != 0, working);
        ordered[target] = numf_scaled_take(value, 0, negative);
        if (!ordered[target])
            goto finish;
        if (numf_top(ordered[target]) < -8) {
            status = 0;
            goto finish;
        }
    } else {
        if (!remainder || !numf_sincos_work(remainder, working, factors, factors + 1))
            goto finish;
        ordered[0] = numf_take_scaled(factors + circular_quadrants[quadrant].sine,
                                      0, circular_quadrants[quadrant].negative_sine);
        ordered[1] = numf_take_scaled(factors + circular_quadrants[quadrant].cosine,
                                      0, circular_quadrants[quadrant].negative_cosine);
        if (!ordered[0] || !ordered[1])
            goto finish;
        if (numf_top(ordered[0]) < -8 || numf_top(ordered[1]) < -8) {
            status = 0;
            goto finish;
        }
    }
    if (!d) {
        answer = ordered[n - 1];
        ordered[n - 1] = NULL;
    } else if (!n) {
        numf_t *one = numf_small(1, working);
        answer = one ? numf_binary(one, ordered[d - 1], NUMF_DIVIDE, working) : NULL;
        numf_free(one);
    } else {
        answer = numf_binary(ordered[n - 1], ordered[d - 1], NUMF_DIVIDE, working);
    }
    if (answer)
        status = numf_round_relative(answer, 20 + 64u - (unsigned)__builtin_clzll(working), precision, result);
finish:
    numf_free(remainder);
    numf_clear(factors, 2);
    numf_clear(ordered, 2);
    numf_free(answer);
    return status;
}

typedef struct {
    numf_math_t operation;
    const numf_t *source;
    size_t precision;
    numf_t *result;
    int status;
} phase_enclosure_request_t;

static void *phase_enclosure_workspace(void *context)
{
    phase_enclosure_request_t *request = context;
    request->status = circular_phase_enclosed(request->operation, request->source,
                                               request->precision, &request->result);
    if (request->status > 0 && !numf_escape(&request->result)) {
        numf_free(request->result);
        request->result = NULL;
        request->status = -1;
    }
    return request->status >= 0 ? request : NULL;
}

/* Reuse the bounded numerical workspace while retaining only an accepted independent result. */
int numf_circular_phase_enclosed(numf_math_t operation, const numf_t *source, size_t precision, numf_t **result)
{
    phase_enclosure_request_t request = {operation, source, precision, NULL, -1};
    numf_workspace_run_sized(phase_enclosure_workspace, &request, 16384);
    if (request.status > 0)
        *result = request.result;
    return request.status;
}

bool numf_sincos_work(const numf_t *x, size_t p, numf_t **sine, numf_t **cosine)
{
    int named = named_circular_pair(x, p, sine, cosine);
    if (named)
        return named > 0;
    numf_view_t source;
    if (!numf_borrow(x, &source))
        return false;
    if (!source.count) {
        numf_t *s = numf_scaled(x, 0, false, p), *c = numf_small(1, p);
        if (!s || !c) {
            numf_free(s);
            numf_free(c);
            return false;
        }
        *sine = s;
        *cosine = c;
        return true;
    }
    if (numf_top(x) > 0) {
        /* The captured finite operand is exact here. Reuse the bounded single-grid work before
         * introducing rounded owners at every binary reconstruction stage; outer callers retain
         * their separate original-source capture allowance. Ambiguity keeps the established path. */
        if (p >= 32 && p <= 256 && numf_top(x) <= 3) {
            int bounded = numf_moderate_pair_work(x, false, p, sine, cosine);
            if (bounded)
                return bounded > 0;
        }
        int scaled = numf_series_binary_pair(x, p, false, sine, cosine);
        if (scaled)
            return scaled > 0;
    }
    numf_t *v[9] = {0}, *results[2] = {0};
    unsigned quadrant = 0;
    bool ok = false;
    /* The shared pair already bounds both families throughout |x|<1. Retain the original
     * short significand there instead of introducing a dense pi/2 remainder unnecessarily. */
    if (numf_top(x) <= 0)
        v[0] = numf_scaled(x, 0, false, p);
    else {
        v[0] = circular_remainder(x, p, &quadrant);
        if (!v[0])
            goto finish;
    }
    numf_t *fixed_sine = NULL, *fixed_cosine = NULL;
    /* Below the short relative-error interval, paired_work retains64 source-grid guards.
     * Through2^-33 those guards also contain the sine's extra exponent loss, so wide
     * tiny arguments can keep the fixed-point series instead of allocating two recurrences. */
    if (v[0] && (numf_top(v[0]) >= -16 || (p >= 512 && numf_top(v[0]) >= -32))) {
        if (!numf_series_pair(v[0], p, false, &fixed_sine, &fixed_cosine))
            goto finish;
        numf_free(v[1]);
        numf_free(v[2]);
        v[1] = fixed_sine;
        v[2] = fixed_cosine;
        goto series_complete;
    }
    if (!v[0] || !numf_replace(&v[1], numf_scaled(v[0], 0, false, p)) ||
        !numf_replace(&v[2], numf_small(1, p)) ||
        !numf_replace(&v[3], numf_scaled(v[0], 0, false, p)) ||
        !numf_replace(&v[4], numf_small(1, p)) ||
        !numf_replace(&v[5], numf_binary(v[0], v[0], NUMF_MULTIPLY, p)) ||
        !numf_replace(&v[5], numf_take_scaled(v + 5, 0, true)))
        goto finish;
    for (long n = 1; n < (LONG_MAX - 1) / 2; ++n) {
        if (!numf_replace(&v[3], numf_binary(v[3], v[5], NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[3], numf_with_long(v[3], 2 * n, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[3], numf_with_long(v[3], 2 * n + 1, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[4], numf_binary(v[4], v[5], NUMF_MULTIPLY, p)) ||
            !numf_replace(&v[4], numf_with_long(v[4], 2 * n - 1, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[4], numf_with_long(v[4], 2 * n, NUMF_DIVIDE, p)) ||
            !numf_replace(&v[1], numf_binary(v[1], v[3], NUMF_ADD, p)) ||
            !numf_replace(&v[2], numf_binary(v[2], v[4], NUMF_ADD, p)))
            goto finish;
        if (numf_term_done(v[3], v[1], p) && numf_term_done(v[4], v[2], p))
            break;
    }
series_complete:
    results[0] = numf_take_scaled(v + 1 + circular_quadrants[quadrant].sine,
                                 0, circular_quadrants[quadrant].negative_sine);
    results[1] = numf_take_scaled(v + 1 + circular_quadrants[quadrant].cosine,
                                 0, circular_quadrants[quadrant].negative_cosine);
    if (results[0] && results[1]) {
        *sine = results[0];
        *cosine = results[1];
        results[0] = results[1] = NULL;
        ok = true;
    }
finish:
    numf_clear(v, 9);
    numf_clear(results, 2);
    return ok;
}

static numf_t *sine(const numf_t *x, size_t p)
{
    numf_t *s = NULL, *c = NULL;
    numf_sincos_work(x, p, &s, &c);
    numf_free(c);
    return s;
}

static numf_t *cosine(const numf_t *x, size_t p)
{
    numf_t *s = NULL, *c = NULL;
    numf_sincos_work(x, p, &s, &c);
    numf_free(s);
    return c;
}

static numf_t *tangent(const numf_t *x, size_t p)
{
    numf_t *s = NULL, *c = NULL;
    numf_t *result = numf_sincos_work(x, p, &s, &c) ? numf_binary(s, c, NUMF_DIVIDE, p) : NULL;
    numf_free(s);
    numf_free(c);
    return result;
}

/* Ordinary coordinates are inspected once; named inputs retain the existing materialisation boundary. */
static bool capture_argument(const numf_t *y, const numf_t *x, numf_view_t views[2], bool *ordinary)
{
    *ordinary = numf_borrow_ordinary(y, views) && numf_borrow_ordinary(x, views + 1);
    return *ordinary || (numf_borrow(y, views) && numf_borrow(x, views + 1));
}

static numf_t *argument_captured(const numf_t *y, const numf_t *x, size_t p,
                                  const numf_view_t views[2], bool ordinary)
{
    numf_t *short_result = NULL;
    if (ordinary && numf_atan2_short_views(views, views + 1, p, &short_result)) return short_result;
    const numf_view_t a = views[0], b = views[1];
    if (!b.count) {
        if (!a.count && !b.negative)
            return numf_scaled(y, 0, false, p);
        numf_t *pi = numf_constant_work(NUMF_CONST_PI, p);
        numf_t *result = pi ? numf_scaled(pi, a.count ? -1 : 0, a.negative, p) : NULL;
        numf_free(pi);
        return result;
    }
    bool reciprocal = numf_top(y) > numf_top(x);
    numf_t *ratio;
    if (reciprocal && numf_top(y) - numf_top(x) > (__int128)p + 8)
        ratio = numf_small(0, p);
    else
        ratio = numf_binary(reciprocal ? x : y, reciprocal ? y : x, NUMF_DIVIDE, p);
    numf_t *result = ratio ? inverse_tangent(ratio, p) : NULL;
    numf_free(ratio);
    if (result && reciprocal) {
        numf_t *half_pi = numf_constant_work(NUMF_CONST_PI_2, p);
        half_pi = numf_scaled_take(half_pi, 0, a.negative);
        numf_t *difference = half_pi ? numf_binary(half_pi, result, NUMF_SUBTRACT, p) : NULL;
        numf_free(half_pi);
        numf_free(result);
        result = difference;
    } else if (result && b.negative) {
        numf_t *pi = numf_constant_work(NUMF_CONST_PI, p);
        numf_t *sum = pi ? numf_binary(result, pi, a.negative ? NUMF_SUBTRACT : NUMF_ADD, p) : NULL;
        numf_free(pi);
        numf_free(result);
        result = sum;
    }
    return result;
}

/* Reuse a single coordinate capture through short reduction and the general quadrant fallback. */
numf_t *numf_atan2_work(const numf_t *y, const numf_t *x, size_t p)
{
    numf_view_t views[2];
    bool ordinary;
    return capture_argument(y, x, views, &ordinary) ? argument_captured(y, x, p, views, ordinary) : NULL;
}

/* Input rounding and the quotient perturb atan by less than its existing128*p-ulp seed budget.
 * Quadrant reconstruction adds pi without cancellation; the omitted tiny reciprocal is below one
 * working ulp. The established2^14*p-ulp circular inverse radius also covers these argument steps. */
int numf_atan2_enclosed(const numf_t *y, const numf_t *x, size_t working, size_t precision, numf_t **result)
{
    if (!y || !x || !result || !num_precision_valid(working) || !num_precision_valid(precision) ||
        working <= precision) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t views[2];
    bool ordinary;
    if (!capture_argument(y, x, views, &ordinary))
        return -1;
    numf_t *approximation = argument_captured(y, x, working, views, ordinary);
    if (!approximation)
        return -1;
    int status;
    /* Axis angles are proved zero or rational multiples of pi; retain their identity when changing precision. */
    if (!views[0].count || !views[1].count) {
        *result = numf_with_precision(approximation, precision);
        status = *result ? 1 : -1;
    } else {
        unsigned radius = 14 + 64u - (unsigned)__builtin_clzll(working);
        status = numf_round_relative(approximation, radius, precision, result);
    }
    numf_free(approximation);
    return status;
}

static numf_t *inverse_circular(const numf_t *x, size_t p, bool cosine_result)
{
    numf_t *v[5] = {numf_small(1, p)};
    numf_t *result = NULL;
    if (!v[0] || !numf_replace(&v[1], numf_binary(v[0], x, NUMF_SUBTRACT, p)) ||
        !numf_replace(&v[2], numf_with_long(x, 1, NUMF_ADD, p)) ||
        !numf_replace(&v[3], numf_binary(v[1], v[2], NUMF_MULTIPLY, p)) ||
        !numf_replace(&v[4], numf_sqrt(v[3], p)))
        goto finish;
    result = cosine_result ? numf_atan2_work(v[4], x, p) : numf_atan2_work(x, v[4], p);
finish:
    numf_clear(v, 5);
    return result;
}

static numf_t *inverse_sine(const numf_t *x, size_t p) { return inverse_circular(x, p, false); }
static numf_t *inverse_cosine(const numf_t *x, size_t p) { return inverse_circular(x, p, true); }

static numf_t *reciprocal(const numf_t *x, size_t p, numf_math_t op)
{
    numf_t *denominator = numf_trig_work(op, x, p), *one = numf_small(1, p);
    numf_t *result = denominator && one ? numf_binary(one, denominator, NUMF_DIVIDE, p) : NULL;
    numf_free(denominator);
    numf_free(one);
    return result;
}

static numf_t *secant(const numf_t *x, size_t p) { return reciprocal(x, p, NUMF_COS); }
static numf_t *cosecant(const numf_t *x, size_t p) { return reciprocal(x, p, NUMF_SIN); }

/* The direct quotient remains finite at a tangent pole and avoids an unnecessary reciprocal. */
static numf_t *cotangent(const numf_t *x, size_t p)
{
    numf_t *sine = NULL, *cosine = NULL;
    numf_t *result = numf_sincos_work(x, p, &sine, &cosine) ?
        numf_binary(cosine, sine, NUMF_DIVIDE, p) : NULL;
    numf_free(sine);
    numf_free(cosine);
    return result;
}

/* Preserve x-1 before any reciprocal can erase its endpoint distance. */
static numf_t *inverse_reciprocal_circular(const numf_t *x, size_t p, bool cosine_result)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    numf_t *v[5] = {numf_with_long(x, -1, NUMF_ADD, p), numf_with_long(x, 1, NUMF_ADD, p)};
    numf_t *result = NULL;
    if (v[0] && v[1] && numf_replace(v + 2, numf_binary(v[0], v[1], NUMF_MULTIPLY, p)) &&
        numf_replace(v + 3, numf_sqrt(v[2], p)) &&
        (numf_top(v[3]) != INT64_MIN || numf_replace(v + 3, numf_small(0, p))) &&
        numf_replace(v + 4, numf_small(view.negative ? -1 : 1, p)))
        result = cosine_result ? numf_atan2_work(v[3], v[4], p) : numf_atan2_work(v[4], v[3], p);
    numf_clear(v, 5);
    return result;
}

static numf_t *inverse_secant(const numf_t *x, size_t p) { return inverse_reciprocal_circular(x, p, true); }
static numf_t *inverse_cosecant(const numf_t *x, size_t p) { return inverse_reciprocal_circular(x, p, false); }

/* The real cotangent inverse takes values in [0,pi], including its finite value at zero. */
static numf_t *inverse_cotangent(const numf_t *x, size_t p)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    if (view.negative || numf_top(x) <= 1) {
        const numf_t *half_pi = numf_constant_borrow(NUMF_CONST_PI_2, p);
        numf_t *angle = half_pi ? inverse_tangent(x, p) : NULL;
        numf_t *result = angle ? numf_binary(half_pi, angle, NUMF_SUBTRACT, p) : NULL;
        numf_free(angle);
        return result;
    }
    numf_t *one = numf_small(1, p), *result = one ? numf_atan2_work(one, x, p) : NULL;
    numf_free(one);
    return result;
}

/* The inverse functions occupy the same family table as their forward counterparts. */
numf_t *numf_trig_work(numf_math_t op, const numf_t *x, size_t p)
{
    static numf_t *(*const functions[NUMF_MATH_COUNT])(const numf_t *, size_t) = {
        [NUMF_SIN]    = sine,
        [NUMF_COS]    = cosine,
        [NUMF_TAN]    = tangent,
        [NUMF_ASIN]   = inverse_sine,
        [NUMF_ACOS]   = inverse_cosine,
        [NUMF_ATAN]   = inverse_tangent,
        [NUMF_SEC]    = secant,
        [NUMF_COSEC]  = cosecant,
        [NUMF_COT]    = cotangent,
        [NUMF_ASEC]   = inverse_secant,
        [NUMF_ACOSEC] = inverse_cosecant,
        [NUMF_ACOT]   = inverse_cotangent,
    };
    return functions[op](x, p);
}

/* With t=x or 2*x, the original inverse endpoints factor as t*(2-t). The finite source has
 * at most its original precision bits, so guarded subtraction preserves its endpoint distance.
 * Root/product errors and the stable atan2 reconstruction fit below the existing 2^14*w inverse
 * radius; the larger 2^18*w budget includes both affine stages and original tiny-angle rounding. */
int numf_inverse_circular_profile_enclosed(const numf_t *source, unsigned profile, size_t working,
                                            size_t precision, numf_t **result)
{
    if (!source || profile >= 8 || !result || working < 32 || working <= precision ||
        !num_precision_valid(working) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t input;
    if (!numf_borrow(source, &input))
        return -1;
    if ((input.negative && input.count) || numf_top(source) > 0)
        return 0;
    bool half = profile >= 4, cosine = (profile & 2) == 0, positive = (profile & 1) != 0;
    numf_t *values[6] = {numf_scaled(source, half, false, working)};
    numf_t *answer = NULL;
    int status = -1;
    if (!values[0])
        goto finish;
    values[1] = numf_with_long(values[0], -2, NUMF_ADD, working);
    if (values[1])
        values[1] = numf_scaled_take(values[1], 0, true);
    values[2] = values[1] ? numf_binary(values[0], values[1], NUMF_MULTIPLY, working) : NULL;
    if (values[2] && !input.count)
        values[2] = numf_scaled_take(values[2], 0, input.negative);
    values[3] = values[2] ? numf_sqrt(values[2], working) : NULL;
    values[4] = values[3] ? numf_with_long(values[0], -1, NUMF_ADD, working) : NULL;
    if (values[4] && !positive && numf_top(values[4]) != INT64_MIN)
        values[4] = numf_scaled_take(values[4], 0, true);
    if (values[4])
        values[5] = cosine ? numf_atan2_work(values[3], values[4], working) :
                             numf_atan2_work(values[4], values[3], working);
    if (!values[5])
        goto finish;
    if (numf_top(values[5]) == INT64_MIN) {
        answer = numf_with_precision(values[5], precision);
        status = answer ? 1 : -1;
    } else {
        unsigned radius = 18 + 64u - (unsigned)__builtin_clzll(working);
        status = numf_round_relative(values[5], radius, precision, &answer);
    }
    if (status > 0)
        *result = answer;
finish:
    numf_clear(values, 6);
    return status;
}

/* The paired kernel contributes fewer than128*working ulps before bounded reconstruction.
 * Pi-based reduction adds an absolute error proportional to the original argument. The larger
 * 2^24*working radius includes source capture, multiplication and affine reconstruction. */
int numf_circular_profile_enclosed(const numf_t *source, unsigned profile, size_t working,
                                    size_t precision, numf_t **result)
{
    if (!source || profile >= 8 || working < 32 || working <= precision || !result ||
        !num_precision_valid(working) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    bool half = profile >= 4, cosine = (profile & 2) == 0, positive = (profile & 1) != 0;
    numf_view_t input;
    if (!numf_borrow(source, &input))
        return -1;
    if (!input.count) {
        long value = cosine ? positive ? 2 : 0 : 1;
        numf_t *answer = numf_small(value, precision);
        if (answer && half)
            answer = numf_scaled_take(answer, -1, false);
        if (!answer)
            return -1;
        *result = answer;
        return 1;
    }
    int reduced = numf_series_circular_profile(source, profile, precision, result);
    if (reduced)
        return reduced;
    __int128 input_top = numf_top(source);
    if (input_top > 0 && (__int128)working <= input_top + 32)
        return 0;
    unsigned radius = 24 + 64u - (unsigned)__builtin_clzll(working);
    numf_t *values[4] = {0};
    int status = -1;
    if (cosine) {
        values[0] = numf_scaled(source, -1, false, working);
        values[1] = values[0] ? numf_eval_work(positive ? NUMF_COS : NUMF_SIN, values[0], working) : NULL;
        if (!values[1])
            goto finish;
        __int128 factor_top = numf_top(values[1]);
        if (factor_top == INT64_MIN) {
            status = 0;
            goto finish;
        }
        /* For tiny angles, sine and its original capture retain relative accuracy without
         * cancellation. Other factors carry their absolute range-reduction uncertainty. */
        if (positive || input_top >= -16) {
            __int128 loss = (input_top > 0 ? input_top : 0) - factor_top;
            if (loss > 0) {
                if (loss > UINT_MAX - radius) {
                    status = 0;
                    goto finish;
                }
                radius += (unsigned)loss;
            }
        }
        values[2] = numf_binary(values[1], values[1], NUMF_MULTIPLY, working);
        values[3] = values[2] ? numf_scaled(values[2], half ? 0 : 1, false, working) : NULL;
    } else {
        values[0] = numf_eval_work(NUMF_SIN, source, working);
        values[1] = values[0] ? numf_scaled(values[0], 0, !positive, working) : NULL;
        values[3] = values[1] ? numf_with_long(values[1], 1, NUMF_ADD, working) : NULL;
        if (!values[3])
            goto finish;
        __int128 output_top = numf_top(values[3]);
        if (output_top == INT64_MIN) {
            status = 0;
            goto finish;
        }
        __int128 loss = (input_top > 0 ? input_top : 0) - output_top;
        if (loss > 0) {
            if (loss > UINT_MAX - radius) {
                status = 0;
                goto finish;
            }
            radius += (unsigned)loss;
        }
        if (half)
            values[3] = numf_take_scaled(values + 3, -1, false);
    }
    if (!values[3])
        goto finish;
    status = numf_round_relative(values[3], radius, precision, result);
finish:
    numf_clear(values, 4);
    return status;
}
