/**
 * @file numc_gamma.c
 * @brief Native complex Gamma, continuous log-Gamma and their selected inverse continuations.
 *
 * Positive-half-plane recurrence uses balanced products and bounded coarse arguments to retain the
 * continuous phase; separately sector-bounded blocks remain the fallback. A right-half-plane sector bound
 * controls the omitted Stirling tail. Exponentially scaled reflection avoids large hyperbolic values
 * and uses exact fractional reduction at integer/half-integer real coordinates. Original Numr values
 * regenerate at every guarded pass; only the complete final Numr-based owner leaves the workspace.
 * Inverse Gamma, log-Gamma, factorial and the first three differentiated Gamma families share
 * progressively growing Newton work. An immutable target capture is reused only within its
 * unchanged working budget; every larger budget and independent pass recaptures the original.
 * Higher guards
 * recapture original targets, correct the preceding unrounded point and check its new residual;
 * residual-scaled derivative budgets select work without accepting an answer.
 * Lower log-Gamma inverses with larger phases first follow a bounded coarse predictor/corrector
 * path from the real lower branch. Differentiated inverses follow their real germ or anchor at two.
 * Those paths select a seed; the original final checks still apply.
 * Rounded agreement remains experimental and does not establish universal correct rounding.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    numf_t *part[2];
} gamma_pair_t;

static void pair_clear(gamma_pair_t *value)
{
    numf_clear(value->part, 2);
}

static bool pair_valid(const gamma_pair_t *value)
{
    return value->part[0] && value->part[1];
}

static bool pair_replace(gamma_pair_t *destination, gamma_pair_t value)
{
    if (!pair_valid(&value)) {
        pair_clear(&value);
        return false;
    }
    pair_clear(destination);
    *destination = value;
    return true;
}

static gamma_pair_t pair_small(long real, size_t working)
{
    return (gamma_pair_t){{numf_small(real, working), numf_small(0, working)}};
}

static gamma_pair_t pair_binary(const gamma_pair_t *left, const gamma_pair_t *right,
                                 numf_operation_t operation, size_t working)
{
    gamma_pair_t result = {0};
    for (unsigned index = 0; index < 2; ++index)
        result.part[index] = numf_binary(left->part[index], right->part[index], operation, working);
    return result;
}

static gamma_pair_t pair_product(const gamma_pair_t *left, const gamma_pair_t *right, size_t working)
{
    gamma_pair_t result = {0};
    const numf_t *a[] = {left->part[0], left->part[1]}, *b[] = {right->part[0], right->part[1]};
    numc_product_work_parts(a, b, working, result.part);
    return result;
}

static gamma_pair_t pair_shift(const gamma_pair_t *source, long offset, size_t working)
{
    return (gamma_pair_t){{numf_with_long(source->part[0], offset, NUMF_ADD, working),
                           numf_with_precision(source->part[1], working)}};
}

static gamma_pair_t pair_elementary(const gamma_pair_t *source, numf_math_t operation, size_t working)
{
    gamma_pair_t result = {0};
    numc_elementary_work_parts(source->part[0], source->part[1], operation, working,
                                result.part, result.part + 1);
    return result;
}

static __int128 pair_top(const gamma_pair_t *source)
{
    __int128 real = numf_top(source->part[0]), imaginary = numf_top(source->part[1]);
    return real > imaginary ? real : imaginary;
}

static gamma_pair_t rising_product_plain(const gamma_pair_t *source, size_t start, size_t count, size_t working)
{
    if (!count)
        return pair_small(1, working);
    if (count == 1)
        return pair_shift(source, (long)start, working);
    size_t half = count / 2;
    gamma_pair_t left = rising_product_plain(source, start, half, working), right = {0}, result = {0};
    if (pair_valid(&left))
        right = rising_product_plain(source, start + half, count - half, working);
    if (pair_valid(&right))
        result = pair_product(&left, &right, working);
    pair_clear(&left);
    pair_clear(&right);
    return result;
}

static gamma_pair_t pair_real_product(const gamma_pair_t *source, const numf_t *scalar, size_t working)
{
    return (gamma_pair_t){{numf_binary(source->part[0], scalar, NUMF_MULTIPLY, working),
                           numf_binary(source->part[1], scalar, NUMF_MULTIPLY, working)}};
}

/* Positive real coefficients give a norm condition number at most2^(width/2) in Re(z)>0.
 * Shared exact rows and narrow real products replace most full-width Cartesian recurrence products. */
static gamma_pair_t rising_product_blocked(const gamma_pair_t *source, size_t count, size_t working)
{
    enum { WIDTH = 16 };
    gamma_pair_t powers[WIDTH + 1] = {0}, result = pair_small(1, working);
    if (!pair_valid(&result))
        goto failure;
    powers[1] = pair_shift(source, 0, working);
    if (!pair_valid(powers + 1))
        goto failure;
    for (unsigned index = 2; index <= WIDTH; ++index) {
        powers[index] = pair_product(powers + index / 2, powers + index - index / 2, working);
        if (!pair_valid(powers + index))
            goto failure;
    }
    for (size_t block = 0; block < count / WIDTH; ++block) {
        const number_t *row = numf_rising_block(WIDTH, block);
        gamma_pair_t polynomial = {0};
        if (row) {
            polynomial.part[0] = numf_from_fraction(row[0], NUM_ONE, working);
            polynomial.part[1] = numf_small(0, working);
        }
        bool ok = pair_valid(&polynomial);
        for (unsigned index = 1; index < WIDTH && ok; ++index) {
            numf_t *scalar = numf_from_fraction(row[index], NUM_ONE, working);
            gamma_pair_t term = scalar ? pair_real_product(powers + index, scalar, working) : (gamma_pair_t){0};
            numf_free(scalar);
            ok = pair_valid(&term) && pair_replace(&polynomial, pair_binary(&polynomial, &term, NUMF_ADD, working));
            pair_clear(&term);
        }
        ok = ok && pair_replace(&polynomial, pair_binary(&polynomial, powers + WIDTH, NUMF_ADD, working)) &&
                    pair_replace(&result, pair_product(&result, &polynomial, working));
        pair_clear(&polynomial);
        if (!ok)
            goto failure;
    }
    if (count % WIDTH) {
        gamma_pair_t tail = rising_product_plain(source, count / WIDTH * WIDTH, count % WIDTH, working);
        bool ok = pair_valid(&tail) && pair_replace(&result, pair_product(&result, &tail, working));
        pair_clear(&tail);
        if (!ok)
            goto failure;
    }
    for (unsigned index = 0; index <= WIDTH; ++index)
        pair_clear(powers + index);
    return result;
failure:
    pair_clear(&result);
    for (unsigned index = 0; index <= WIDTH; ++index)
        pair_clear(powers + index);
    return (gamma_pair_t){0};
}

static gamma_pair_t rising_product(const gamma_pair_t *source, size_t start, size_t count, size_t working)
{
    return working >= 512 && !start && count >= 32 ? rising_product_blocked(source, count, working) :
                                                   rising_product_plain(source, start, count, working);
}

/* Repeated64-bit magnitude products are inflated by2^-56, covering their rounding in any host mode.
 * The scalar upper power controls the sector tail while rectangular splitting retains the complex sum. */
static bool rectangular_correction(const gamma_pair_t *inverse, const gamma_pair_t *square,
                                    size_t working, gamma_pair_t *result)
{
    enum { MAXIMUM_WIDTH = 16 };
    unsigned width = working >= 640 ? 16 : 8;
    gamma_pair_t baby[MAXIMUM_WIDTH] = {0}, giant = {0}, factor = {0}, polynomial = {0}, sum = {0}, term = {0};
    numf_t *v[6] = {0};
    bool ok = false;
    uint64_t inflation = (UINT64_C(1) << 56) + 1;
    v[0] = numf_from_words(&inflation, 1, -56, false, 64);
    v[1] = numf_binary(inverse->part[0], inverse->part[0], NUMF_MULTIPLY, 64);
    v[2] = numf_binary(inverse->part[1], inverse->part[1], NUMF_MULTIPLY, 64);
    v[3] = v[1] && v[2] ? numf_binary(v[1], v[2], NUMF_ADD, 64) : NULL;
    if (!v[0] || !v[3] || !numf_replace(v + 3, numf_binary(v[3], v[0], NUMF_MULTIPLY, 64)))
        goto finish;
    v[4] = numf_eval_work(NUMF_MATH_SQRT, v[3], 64);
    if (!v[4] || !numf_replace(v + 4, numf_binary(v[4], v[0], NUMF_MULTIPLY, 64)))
        goto finish;
    baby[0] = pair_small(1, working);
    if (!pair_valid(baby))
        goto finish;
    for (unsigned index = 1; index < width; ++index) {
        baby[index] = pair_product(baby + index - 1, square, working);
        if (!pair_valid(baby + index))
            goto finish;
    }
    giant = pair_product(baby + width - 1, square, working);
    factor = pair_shift(inverse, 0, working);
    polynomial = pair_small(0, working);
    sum = pair_small(0, working);
    if (!pair_valid(&giant) || !pair_valid(&factor) || !pair_valid(&polynomial) || !pair_valid(&sum))
        goto finish;
    unsigned active = 0;
    bool converged = false;
    for (size_t index = 1; index <= working / 2 + 32; ++index) {
        const numf_t *coefficient = numf_stirling_borrow(index, working);
        if (!coefficient)
            goto finish;
        __int128 tail = numf_top(coefficient) + numf_top(v[4]) + (__int128)index + 2;
        if (tail < -(__int128)working - 16) {
            converged = true;
            break;
        }
        term = pair_real_product(baby + active, coefficient, working);
        bool added = pair_valid(&term) && pair_replace(&polynomial, pair_binary(&polynomial, &term, NUMF_ADD, working));
        pair_clear(&term);
        if (!added)
            goto finish;
        if (++active == width) {
            term = pair_product(&factor, &polynomial, working);
            bool completed = pair_valid(&term) && pair_replace(&sum, pair_binary(&sum, &term, NUMF_ADD, working)) &&
                             pair_replace(&factor, pair_product(&factor, &giant, working)) &&
                             pair_replace(&polynomial, pair_small(0, working));
            pair_clear(&term);
            if (!completed)
                goto finish;
            active = 0;
        }
        if (!numf_replace(v + 4, numf_binary(v[4], v[3], NUMF_MULTIPLY, 64)) ||
            !numf_replace(v + 4, numf_binary(v[4], v[0], NUMF_MULTIPLY, 64)))
            goto finish;
    }
    if (!converged) {
        errno = ERANGE;
        goto finish;
    }
    if (active) {
        term = pair_product(&factor, &polynomial, working);
        if (!pair_valid(&term) || !pair_replace(&sum, pair_binary(&sum, &term, NUMF_ADD, working)))
            goto finish;
    }
    *result = sum;
    sum = (gamma_pair_t){0};
    ok = true;
finish:
    for (unsigned index = 0; index < MAXIMUM_WIDTH; ++index)
        pair_clear(baby + index);
    pair_clear(&giant); pair_clear(&factor); pair_clear(&polynomial); pair_clear(&sum); pair_clear(&term);
    numf_clear(v, 6);
    return ok;
}

/* m*abs(Im(z))/Re(z)<1/2 keeps each product's argument strictly inside the principal sector. */
static bool sector_recurrence_log(const gamma_pair_t *source, size_t count, size_t working, gamma_pair_t *result)
{
    gamma_pair_t sum = pair_small(0, working);
    if (!pair_valid(&sum)) {
        pair_clear(&sum);
        return false;
    }
    for (size_t start = 0; start < count;) {
        gamma_pair_t point = pair_shift(source, (long)start, working);
        if (!pair_valid(&point)) {
            pair_clear(&point);
            goto failure;
        }
        __int128 gap = numf_top(point.part[0]) - numf_top(point.part[1]);
        size_t width = gap > 18 ? count - start : gap > 2 ? (size_t)1 << (unsigned)(gap - 2) : 1;
        if (width > count - start)
            width = count - start;
        gamma_pair_t product = rising_product(&point, 0, width, working), logarithm = {0};
        pair_clear(&point);
        if (pair_valid(&product))
            logarithm = pair_elementary(&product, NUMF_LOG, working);
        pair_clear(&product);
        bool ok = pair_valid(&logarithm) && pair_replace(&sum, pair_binary(&sum, &logarithm, NUMF_ADD, working));
        pair_clear(&logarithm);
        if (!ok)
            goto failure;
        start += width;
    }
    *result = sum;
    return true;
failure:
    pair_clear(&sum);
    return false;
}

/* At most24 alternating terms on |t|<=1/2 leave less than2^-54. Including every binary64
 * conversion/arithmetic operation in any host mode,2^-40 bounds one coarse angle. These values
 * select an integer turn count; no coarse trigonometric value enters the final work pair. */
static double coarse_angle(double real, double imaginary)
{
    bool complement = imaginary > real;
    double t = complement ? real / imaginary : imaginary / real, offset = 0;
    if (t > .5) {
        t = (t - 1) / (t + 1);
        offset = 0x1.921fb54442d18p-1;
    }
    double square = -t * t, power = t, sum = t;
    for (unsigned index = 1; index < 24; ++index) {
        power *= square;
        sum += power / (2 * index + 1);
    }
    return complement ? 0x1.921fb54442d18p0 - (offset + sum) : offset + sum;
}

static double normalised_trial(numf_view_t source, __int128 top, __int128 maximum)
{
    if (!source.count || top < maximum - 64)
        return 0;
    source.negative = false;
    __int128 scale = (__int128)source.scale - maximum;
    if (scale < INT64_MIN || scale > INT64_MAX)
        return NAN;
    source.scale = (int64_t)scale;
    return numf_trial_value(&source);
}

/* A balanced product needs one logarithm. A bounded coarse sum locates its continuous argument;
 * even at the smallest admitted work budget, product/logarithm phase error is below1/8 radian.
 * The coarse angles and ordinary summation have combined radius below
 * count*2^-40+(count+1)^2*2^-48<2^-16 for count<=32768. The selected turn is therefore unique; ambiguous
 * or non-finite estimates retain the separately sector-bounded recurrence. */
static bool recurrence_log(const gamma_pair_t *source, size_t count, size_t working, gamma_pair_t *result)
{
    if (!count) {
        *result = pair_small(0, working);
        return pair_valid(result);
    }
    numf_view_t real, imaginary;
    if (!numf_borrow(source->part[0], &real) || !numf_borrow(source->part[1], &imaginary))
        return false;
    __int128 real_top = numf_top(source->part[0]), imaginary_top = numf_top(source->part[1]);
    __int128 maximum = real_top > imaginary_top ? real_top : imaginary_top;
    double x = normalised_trial(real, real_top, maximum), y = normalised_trial(imaginary, imaginary_top, maximum);
    double phase = coarse_angle(x, y), original_x = numf_trial_value(&real), original_y = fabs(numf_trial_value(&imaginary));
    for (size_t index = 1; index < count; ++index)
        phase += imaginary_top < -64 ? 0 : coarse_angle(original_x + index, original_y);
    if (imaginary.negative)
        phase = -phase;
    gamma_pair_t product = rising_product(source, 0, count, working), logarithm = {0};
    if (pair_valid(&product))
        logarithm = pair_elementary(&product, NUMF_LOG, working);
    pair_clear(&product);
    if (!pair_valid(&logarithm)) {
        pair_clear(&logarithm);
        return false;
    }
    numf_view_t argument;
    if (!numf_borrow(logarithm.part[1], &argument)) {
        pair_clear(&logarithm);
        return false;
    }
    double observed = numf_trial_value(&argument), estimate = (phase - observed) / 0x1.921fb54442d18p2;
    if (!isfinite(estimate) || fabs(estimate) > 65536) {
        pair_clear(&logarithm);
        return sector_recurrence_log(source, count, working, result);
    }
    long turns = (long)llround(estimate);
    if (fabs(phase - observed - turns * 0x1.921fb54442d18p2) > .125) {
        pair_clear(&logarithm);
        return sector_recurrence_log(source, count, working, result);
    }
    if (turns) {
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working);
        numf_t *offset = pi ? numf_with_long(pi, 2 * turns, NUMF_MULTIPLY, working) : NULL;
        bool ok = offset && numf_replace(logarithm.part + 1,
            numf_binary(logarithm.part[1], offset, NUMF_ADD, working));
        numf_free(offset);
        if (!ok) {
            pair_clear(&logarithm);
            return false;
        }
    }
    *result = logarithm;
    return true;
}

static bool positive_log(const gamma_pair_t *source, size_t working, gamma_pair_t *result)
{
    enum { SHIFTED, LOG_SHIFTED, HALF_SHIFTED, MAIN, ONE, INVERSE, SQUARE, POWER, CORRECTION, TERM,
           RECURRENCE, PAIR_COUNT };
    gamma_pair_t v[PAIR_COUNT] = {0};
    numf_view_t real;
    if (!numf_borrow(source->part[0], &real) || !real.count || real.negative) {
        errno = EDOM;
        return false;
    }
    size_t target = working / (working >= 2048 ? 2 : 4) + 16, shift = 0;
    unsigned target_bits = 64u - (unsigned)__builtin_clzll(target);
    if (numf_top(source->part[0]) <= target_bits && numf_top(source->part[1]) <= target_bits) {
        double trial = numf_trial_value(&real);
        shift = trial < target ? target - (size_t)trial : 0;
    }
    bool ok = false;
    v[SHIFTED] = pair_shift(source, (long)shift, working);
    if (!pair_valid(v + SHIFTED))
        goto finish;
    v[LOG_SHIFTED] = pair_elementary(v + SHIFTED, NUMF_LOG, working);
    v[HALF_SHIFTED] = pair_shift(v + SHIFTED, 0, working);
    if (!pair_valid(v + LOG_SHIFTED) || !pair_valid(v + HALF_SHIFTED))
        goto finish;
    numf_t *half = numf_scaled_take(numf_small(1, working), -1, false);
    bool subtracted = half && numf_replace(v[HALF_SHIFTED].part,
        numf_binary(v[HALF_SHIFTED].part[0], half, NUMF_SUBTRACT, working));
    numf_free(half);
    if (!subtracted)
        goto finish;
    v[MAIN] = pair_product(v + HALF_SHIFTED, v + LOG_SHIFTED, working);
    if (!pair_valid(v + MAIN) || !pair_replace(v + MAIN, pair_binary(v + MAIN, v + SHIFTED, NUMF_SUBTRACT, working)))
        goto finish;
    const numf_t *normalisation = numf_constant_borrow(NUMF_CONST_LOG_SQRT_2PI, working);
    if (!normalisation || !numf_replace(v[MAIN].part,
        numf_binary(v[MAIN].part[0], normalisation, NUMF_ADD, working)))
        goto finish;
    v[ONE] = pair_small(1, working);
    if (!pair_valid(v + ONE))
        goto finish;
    const numf_t *one[] = {v[ONE].part[0], v[ONE].part[1]},
                 *denominator[] = {v[SHIFTED].part[0], v[SHIFTED].part[1]};
    if (!numc_quotient_work_parts(one, denominator, working, v[INVERSE].part))
        goto finish;
    v[SQUARE] = pair_product(v + INVERSE, v + INVERSE, working);
    if (working < 256)
        v[POWER] = pair_shift(v + INVERSE, 0, working);
    v[CORRECTION] = pair_small(0, working);
    if (!pair_valid(v + SQUARE) || (working < 256 && !pair_valid(v + POWER)) || !pair_valid(v + CORRECTION))
        goto finish;
    bool converged = false;
    if (working >= 256) {
        gamma_pair_t correction = {0};
        if (!rectangular_correction(v + INVERSE, v + SQUARE, working, &correction))
            goto finish;
        converged = pair_replace(v + CORRECTION, correction);
    }
    for (size_t index = 1; working < 256 && index <= working / 2 + 32; ++index) {
        const numf_t *coefficient = numf_stirling_borrow(index, working);
        if (!coefficient)
            goto finish;
        for (unsigned part = 0; part < 2; ++part)
            v[TERM].part[part] = numf_binary(v[POWER].part[part], coefficient, NUMF_MULTIPLY, working);
        if (!pair_valid(v + TERM))
            goto finish;
        /* |R_n|<=sec(arg(z)/2)^(2n)*|c_n/z^(2n-1)|; Re(z)>0 makes sec^(2n)<=2^n.
         * Two additional bits cover the Cartesian norm and the strict tail test's work rounding. */
        if (pair_top(v + TERM) + (__int128)index + 2 < -(__int128)working - 16) {
            converged = true;
            break;
        }
        if (!pair_replace(v + CORRECTION, pair_binary(v + CORRECTION, v + TERM, NUMF_ADD, working)) ||
            !pair_replace(v + POWER, pair_product(v + POWER, v + SQUARE, working)))
            goto finish;
        pair_clear(v + TERM);
    }
    if (!converged) {
        errno = ERANGE;
        goto finish;
    }
    if (!recurrence_log(source, shift, working, v + RECURRENCE) ||
        !pair_replace(v + MAIN, pair_binary(v + MAIN, v + CORRECTION, NUMF_ADD, working)) ||
        !pair_replace(v + MAIN, pair_binary(v + MAIN, v + RECURRENCE, NUMF_SUBTRACT, working)))
        goto finish;
    *result = v[MAIN];
    v[MAIN] = (gamma_pair_t){0};
    ok = true;
finish:
    for (unsigned index = 0; index < PAIR_COUNT; ++index)
        pair_clear(v + index);
    return ok;
}

/* exp(2*pi*i*x)-1 retains its quadratic real correction instead of subtracting a rounded cosine. */
static bool reflection_phase_delta(const numf_t *real, size_t working, gamma_pair_t *result)
{
    if (numf_is_integer(real)) {
        *result = pair_small(0, working);
        return pair_valid(result);
    }
    numf_view_t view;
    if (!numf_borrow(real, &view)) return false;
    if (view.scale == -1) {
        *result = pair_small(-2, working);
        return pair_valid(result);
    }
    numf_t *sine = NULL, *cosine = NULL;
    if (!numf_sincos_pi_work(real, working, &sine, &cosine)) return false;
    gamma_pair_t delta = {{numf_scaled_take(numf_binary(sine, sine, NUMF_MULTIPLY, working), 1, true),
                           numf_scaled_take(numf_binary(sine, cosine, NUMF_MULTIPLY, working), 1, false)}};
    numf_free(sine);
    numf_free(cosine);
    if (!pair_valid(&delta)) {
        pair_clear(&delta);
        return false;
    }
    *result = delta;
    return true;
}

/* For Im(z)>0, log(sin(pi*z))=-log(2)+i*pi/2-i*pi*z+log1p(-exp(2*pi*i*z)). */
static bool reflected_log(const gamma_pair_t *source, size_t working, gamma_pair_t *result)
{
    gamma_pair_t reflected = {{numf_scaled_take(numf_with_long(source->part[0], -1, NUMF_ADD, working), 0, true),
                               numf_with_precision(source->part[1], working)}}, normalisation = {0}, phase = {0};
    gamma_pair_t logarithm = {0};
    numf_t *v[7] = {0};
    bool ok = false;
    if (!pair_valid(&reflected) || !positive_log(&reflected, working, &normalisation) ||
        !numf_replace(normalisation.part + 1, numf_scaled(normalisation.part[1], 0, true, working)) ||
        !reflection_phase_delta(source->part[0], working, &phase))
        goto finish;
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, working),
                 *ln2 = numf_constant_borrow(NUMF_CONST_LN2, working),
                 *lnpi = numf_constant_borrow(NUMF_CONST_LN_PI, working);
    if (!pi || !ln2 || !lnpi)
        goto finish;
    v[0] = numf_binary(source->part[1], pi, NUMF_MULTIPLY, working);
    v[0] = numf_scaled_take(v[0], 1, true);
    v[6] = v[0] ? numf_eval_work(NUMF_EXPM1, v[0], working) : NULL;
    v[1] = v[6] ? numf_with_long(v[6], 1, NUMF_ADD, working) : NULL;
    if (!v[1] || !v[6])
        goto finish;
    for (unsigned part = 0; part < 2; ++part) {
        if (!numf_replace(phase.part + part, numf_binary(phase.part[part], v[1], NUMF_MULTIPLY, working)) ||
            !numf_replace(phase.part + part, numf_scaled(phase.part[part], 0, true, working)))
            goto finish;
    }
    if (!numf_replace(phase.part, numf_binary(phase.part[0], v[6], NUMF_SUBTRACT, working)))
        goto finish;
    logarithm = pair_elementary(&phase, NUMF_LOG, working);
    v[2] = numf_binary(source->part[1], pi, NUMF_MULTIPLY, working);
    v[3] = numf_binary(source->part[0], pi, NUMF_MULTIPLY, working);
    v[4] = numf_scaled(pi, -1, false, working);
    if (!pair_valid(&logarithm) || !v[2] || !v[3] || !v[4] ||
        !numf_replace(logarithm.part, numf_binary(logarithm.part[0], v[2], NUMF_ADD, working)) ||
        !numf_replace(logarithm.part, numf_binary(logarithm.part[0], ln2, NUMF_SUBTRACT, working)) ||
        !numf_replace(logarithm.part + 1, numf_binary(logarithm.part[1], v[3], NUMF_SUBTRACT, working)) ||
        !numf_replace(logarithm.part + 1, numf_binary(logarithm.part[1], v[4], NUMF_ADD, working)))
        goto finish;
    v[5] = numf_binary(lnpi, logarithm.part[0], NUMF_SUBTRACT, working);
    if (!v[5] || !numf_replace(logarithm.part, v[5]))
        goto finish;
    v[5] = NULL;
    if (!numf_replace(logarithm.part + 1, numf_scaled(logarithm.part[1], 0, true, working)) ||
        !pair_replace(&logarithm, pair_binary(&logarithm, &normalisation, NUMF_SUBTRACT, working)))
        goto finish;
    *result = logarithm;
    logarithm = (gamma_pair_t){0};
    ok = true;
finish:
    pair_clear(&reflected);
    pair_clear(&normalisation);
    pair_clear(&phase);
    pair_clear(&logarithm);
    numf_clear(v, 7);
    return ok;
}

/* Supply unrounded analytic work to the owning Gamma/Beta families without public intermediate values. */
bool numc_lgamma_work_parts(const numf_t *real, const numf_t *imaginary, size_t working, numf_t **result)
{
    numf_view_t x, y;
    if (!real || !imaginary || !result || working < 32 || working > 63872 ||
        !numf_borrow(real, &x) || !numf_borrow(imaginary, &y) || !y.count) {
        errno = EINVAL;
        return false;
    }
    gamma_pair_t source = {{numf_with_precision(real, working + 32),
                            numf_scaled(imaginary, 0, y.negative, working + 32)}}, logarithm = {0};
    bool ok = pair_valid(&source) && (x.count && !x.negative ?
        positive_log(&source, working, &logarithm) : reflected_log(&source, working, &logarithm));
    pair_clear(&source);
    if (ok && y.negative)
        ok = numf_replace(logarithm.part + 1, numf_scaled(logarithm.part[1], 0, true, working));
    if (!ok) {
        pair_clear(&logarithm);
        return false;
    }
    result[0] = logarithm.part[0];
    result[1] = logarithm.part[1];
    return true;
}

typedef struct {
    const numc_t *source;
    bool logarithmic;
    size_t precision;
    bool enclosed;
} gamma_request_t;

/* Admission has a full bit of slack for a64-bit named/exact probe. The working proof uses
 * |Re(z)|,|Im(z)|<512 and |Im(z)|>2^-10, rather than the sharper probe boundaries. */
static int enclosed_domain(const numc_t *source)
{
    for (unsigned part = 0; part < 2; ++part) {
        const numr_t *component = numc_component(source, part);
        const numf_t *ordinary = numr_ordinary_float_borrow(component);
        numf_t *probe = ordinary ? NULL : numr_float_copy(component, 64);
        if (!ordinary && !probe)
            return -1;
        __int128 top = numf_top(ordinary ? ordinary : probe);
        numf_free(probe);
        if (top > 8 || (part && top < -8))
            return 0;
    }
    return 1;
}

/* In the admitted domain, shifted norms are below working+1024 and recurrence logarithms
 * have norm below(working+1024)*(bit_length(working+1024)+8). P includes a further factor64.
 * Binary Cartesian work loses at most32u in norm per product/quotient; width16 polynomial
 * conditioning contributes at most2^8. Shared elementary work has the2^18*q*u allowance used by
 * the real Gamma family. Coefficient/range reduction, at mostO(q) recurrence/series operations,
 * source capture32 bits beyond q and their cross terms fit2^40*q^3*u*2^P. Reflection includes
 * its1/|Im(z)| condition bound. This deliberately broad absolute envelope is independently tested;
 * matching rounded endpoints are required, including for very small final Cartesian components. */
static __int128 logarithm_radius(const numf_t *real_source, const numf_t *imaginary_source, size_t working)
{
    unsigned bits = 64u - (unsigned)__builtin_clzll(working + 1024);
    unsigned logarithm_bits = 32u - (unsigned)__builtin_clz(bits + 8);
    __int128 peak = bits + logarithm_bits + 6;
    numf_view_t real;
    if (!numf_borrow(real_source, &real))
        return INT64_MAX;
    __int128 reflection = !real.count || real.negative ? 4 - numf_top(imaginary_source) : 0;
    if (reflection < 0)
        reflection = 0;
    return peak - (__int128)working + 40 + 3 * bits + reflection;
}

/* Reuse Gamma's bounded proof for compositions instead of duplicating its recurrence/tail allowance. */
int numc_lgamma_enclosed_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                                    numf_t **result, __int128 *error)
{
    if (!real || !imaginary || !result || !error || working < 32 || working > 63872 ||
        numf_classification(real) != NUMF_CLASS_FINITE ||
        numf_classification(imaginary) != NUMF_CLASS_FINITE || numf_is_zero(imaginary)) {
        errno = EINVAL;
        return -1;
    }
    __int128 imaginary_top = numf_top(imaginary);
    if (numf_top(real) > 8 || imaginary_top > 8 || imaginary_top < -8) return 0;
    __int128 radius = logarithm_radius(real, imaginary, working);
    if (radius == INT64_MAX) return -1;
    if (!numc_lgamma_work_parts(real, imaginary, working, result)) return -1;
    *error = radius;
    return 1;
}

static int round_parts(const gamma_pair_t *source, __int128 error, size_t precision, gamma_pair_t *result)
{
    for (unsigned part = 0; part < 2; ++part) {
        int status = numf_round_absolute(source->part[part], error, precision, result->part + part);
        if (status <= 0) {
            pair_clear(result);
            return status;
        }
    }
    return 1;
}

static void *gamma_workspace(void *context)
{
    const gamma_request_t *request = context;
    gamma_pair_t previous = {0};
    numc_t *result = NULL;
    size_t initial = request->enclosed ?
        96 + 4 * (64u - (unsigned)__builtin_clzll(request->precision + 1024)) : 32;
    if (!request->enclosed) {
        const numr_t *imaginary = numc_component(request->source, 1);
        const numf_t *ordinary = numr_ordinary_float_borrow(imaginary);
        numf_t *probe = ordinary ? NULL : numr_float_copy(imaginary, 64);
        if (!ordinary && !probe)
            return NULL;
        __int128 top = numf_top(ordinary ? ordinary : probe);
        numf_free(probe);
        /* Near the real axis, log-Gamma can lose two powers of Im(z), while exponentiation
         * can recover a finite component from a pole-sized value times a tiny phase correction.
         * Both agreement passes must resolve that scale rather than repeatedly accepting zero. */
        if (top < -16) {
            __int128 required = 64 - 2 * top;
            if (required > 32768) {
                errno = ERANGE;
                return NULL;
            }
            if ((size_t)required > initial)
                initial = (size_t)required;
        }
    }
    if (request->precision > 63840 - initial) {
        errno = ERANGE;
        return NULL;
    }
    for (size_t extra = initial; extra <= 32768 && request->precision <= 63840 - extra; extra *= 2) {
        size_t working = request->precision + extra;
        gamma_pair_t original = {0}, work = {0}, rounded = {0};
        bool exact[2] = {false, false};
        for (unsigned part = 0; part < 2; ++part) {
            const numr_t *source = numc_component(request->source, part);
            int captured = numr_capture_dyadic(source, working + 32, original.part + part);
            if (captured < 0)
                break;
            exact[part] = captured > 0;
            if (!captured)
                original.part[part] = numr_float_copy(source, working + 32);
        }
        bool ok = pair_valid(&original);
        /* A non-exact real capture must resolve a pole-sized imaginary separation before its phase
         * can decide rounded agreement. Ordinary stored dyadics and small integers are exact captures. */
        bool refine = ok && !exact[0] &&
            numf_top(original.part[0]) - numf_top(original.part[1]) > (__int128)extra + 16;
        __int128 error = request->enclosed && ok ? logarithm_radius(original.part[0], original.part[1], working) : 0;
        if (request->enclosed && error == INT64_MAX) ok = false;
        if (ok && !refine)
            ok = numc_lgamma_work_parts(original.part[0], original.part[1], working, work.part);
        pair_clear(&original);
        if (ok && !refine && !request->logarithmic && pair_top(&work) + 16 > (__int128)extra)
            refine = true;
        if (ok && !refine && !request->logarithmic)
            ok = pair_replace(&work, pair_elementary(&work, NUMF_EXP, working));
        if (ok && !refine && request->enclosed) {
            if (!request->logarithmic)
                error += pair_top(&work) + 8;
            int status = round_parts(&work, error, request->precision, &rounded);
            pair_clear(&work);
            if (status < 0)
                break;
            if (status > 0) {
                result = numc_capture_floats(rounded.part[0], rounded.part[1]);
                pair_clear(&rounded);
                break;
            }
            refine = true;
        } else if (ok && !refine) {
            for (unsigned part = 0; part < 2; ++part)
                rounded.part[part] = numf_with_precision(work.part[part], request->precision);
        }
        pair_clear(&work);
        if (!ok || (!refine && !pair_valid(&rounded))) {
            pair_clear(&rounded);
            break;
        }
        bool accepted = !refine && numf_same_rounding(previous.part[0], rounded.part[0]) &&
                                     numf_same_rounding(previous.part[1], rounded.part[1]);
        pair_clear(&previous);
        if (accepted) {
            result = numc_capture_floats(rounded.part[0], rounded.part[1]);
            pair_clear(&rounded);
            break;
        }
        previous = rounded;
        errno = ERANGE;
    }
    pair_clear(&previous);
    return result;
}

/* Capture original Numr components afresh and publish only a complete independently owned final pair. */
numc_t *numc_gamma(const numc_t *source, bool logarithmic, size_t precision)
{
    if (!source || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numc_is_real(source)) {
        errno = EDOM;
        return NULL;
    }
    if (precision > 63744) {
        errno = ERANGE;
        return NULL;
    }
    int enclosed = precision >= 106 ? enclosed_domain(source) : 0;
    if (enclosed < 0)
        return NULL;
    gamma_request_t request = {source, logarithmic, precision, enclosed > 0};
    return numf_workspace_run(gamma_workspace, &request);
}

typedef struct {
    unsigned order;
    bool differentiated;
    bool logarithmic_target;
    bool lower;
    bool factorial;
    long anchor_twice;
} gamma_inverse_family_t;

static const gamma_inverse_family_t inverse_families[] = {
    [0] = {0, false, false, false, false, 1},
    [1] = {0, false, false, true,  false, 1},
    [2] = {0, false, true,  false, false, 1},
    [3] = {0, false, true,  true,  false, 1},
    [4] = {0, false, false, false, true,  1},
    [5] = {0, true,  true,  false, false, 4},
    [6] = {1, true,  true,  false, false, 4},
    [7] = {2, true,  true,  false, false, 4},
};

typedef struct {
    const numc_t *source;
    const gamma_inverse_family_t *family;
    size_t precision;
} gamma_inverse_request_t;

/* Re-form log(target) from original Numr components at every stage; log-Gamma inverses use the
 * target directly, avoiding both exponential overflow and a changed logarithm sheet. */
static gamma_pair_t inverse_log_target(const gamma_inverse_request_t *request, size_t working)
{
    gamma_pair_t original = {{numr_float_copy(numc_component(request->source, NUMC_REAL), working),
        numr_float_copy(numc_component(request->source, NUMC_IMAGINARY), working)}};
    if (!pair_valid(&original) || request->family->logarithmic_target) return original;
    gamma_pair_t logarithm = pair_elementary(&original, NUMF_LOG, working);
    pair_clear(&original);
    return logarithm;
}

static gamma_pair_t inverse_polygamma(const gamma_pair_t *point, unsigned order, size_t working)
{
    gamma_pair_t result = {0};
    numc_t *captured = numc_capture_floats(point->part[0], point->part[1]);
    numc_t *slope = captured ? numc_polygamma(captured, order, working) : NULL;
    if (slope) {
        result.part[0] = numr_float_copy(numc_component(slope, NUMC_REAL), working);
        result.part[1] = numr_float_copy(numc_component(slope, NUMC_IMAGINARY), working);
    }
    numc_free(captured); numc_free(slope);
    return result;
}

/* Dispatch the unrounded forward work by mathematical family, preserving each original point. */
static bool inverse_forward(const gamma_inverse_request_t *request, const gamma_pair_t *point,
                            size_t working, gamma_pair_t *result)
{
    if (request->family->differentiated) {
        *result = inverse_polygamma(point, request->family->order, working);
        return pair_valid(result);
    }
    return numc_lgamma_work_parts(point->part[0], point->part[1], working, result->part);
}

static unsigned inverse_slope_order(const gamma_inverse_request_t *request)
{
    return request->family->differentiated ? request->family->order + 1 : 0;
}

/* The specialised zero-through-two and general higher-order real enclosures have identical contracts. */
static int inverse_real_polygamma(const numf_t *point, unsigned order, size_t working, size_t precision,
                                  numf_t **result)
{
    static int (*const evaluate[])(const numf_t *, unsigned, size_t, size_t, numf_t **) = {
        numf_polygamma_enclosed, numf_polygamma_order_enclosed};
    return evaluate[order >= 3](point, order, working, precision, result);
}

/* Derivative rounding perturbs a Newton correction in proportion to that correction. A cheap
 * trial chooses work only: every update still uses a newly evaluated derivative, and the original
 * higher-guard residual and final-rounding checks decide acceptance. Near zero derivatives retain
 * the existing ceiling; small residuals need fewer derivative bits than an early coarse iterate. */
static gamma_pair_t inverse_correction_slope(const gamma_inverse_request_t *request, const gamma_pair_t *point,
                                            const gamma_pair_t *residual, size_t working)
{
    size_t ceiling = working / 2 + 48;
    unsigned order = inverse_slope_order(request);
    if (working < 512) return inverse_polygamma(point, order, ceiling);
    gamma_pair_t trial = inverse_polygamma(point, order, 96);
    if (!pair_valid(&trial)) return trial;
    __int128 top = pair_top(&trial), remainder = pair_top(residual), scale = pair_top(point);
    size_t budget = ceiling;
    if (top != INT64_MIN) {
        __int128 needed = remainder == INT64_MIN ? 96 :
            (__int128)working + remainder - top - (scale > 0 ? scale : 0) + 64;
        budget = needed < 96 ? 96 : needed > (__int128)ceiling ? ceiling : (size_t)needed;
    }
    if (budget == 96) return trial;
    pair_clear(&trial);
    return inverse_polygamma(point, order, budget);
}

/* The path predictor uses Euclidean distance only for its local trust limit, never for final rounding. */
static numf_t *inverse_distance(const gamma_pair_t *point, size_t working)
{
    numf_t *a = numf_binary(point->part[0], point->part[0], NUMF_MULTIPLY, working);
    numf_t *b = numf_binary(point->part[1], point->part[1], NUMF_MULTIPLY, working);
    numf_t *sum = a && b ? numf_binary(a, b, NUMF_ADD, working) : NULL;
    numf_t *result = sum ? numf_sqrt(sum, working) : NULL;
    numf_free(a); numf_free(b); numf_free(sum);
    return result;
}

/* A bounded predictor/corrector follows the real lower germ instead of accepting a periodic
 * exponential seed on a different inverse sheet. This coarse path supplies a seed only; original
 * targets, higher guards and final residual/rounding tests remain the publication authority. */
static gamma_pair_t inverse_branch_path(const gamma_inverse_request_t *request, const gamma_pair_t *target,
                                       size_t working)
{
    gamma_pair_t point = pair_small(0, working), anchor = pair_small(0, working), slope = pair_small(0, working);
    gamma_pair_t delta = {0};
    bool ok = pair_valid(&point) && pair_valid(&anchor) && pair_valid(&slope);
    numf_t *root = NULL;
    int status = -1;
    if (ok) status = request->family->differentiated ?
        numf_polygamma_inverse_enclosed(target->part[0], request->family->order, working + 96, working, &root) :
        numf_gamma_inverse_enclosed(target->part[0], 3, working + 96, working, &root);
    if (status == 1) {
        numf_free(point.part[0]); point.part[0] = root;
        numf_free(anchor.part[0]); anchor.part[0] = numf_with_precision(target->part[0], working);
    } else if (ok) {
        numf_free(root);
        numf_free(point.part[0]);
        point.part[0] = numf_scaled_take(numf_small(request->family->anchor_twice, working), -1, false);
        numf_t *value = NULL;
        if (point.part[0]) status = request->family->differentiated ?
            inverse_real_polygamma(point.part[0], request->family->order, working + 96, working, &value) :
            numf_gamma_enclosed(point.part[0], true, working + 96, working, &value);
        else status = -1;
        if (status == 1) { numf_free(anchor.part[0]); anchor.part[0] = value; }
        else { numf_free(value); ok = false; }
    }
    numf_t *derivative = NULL;
    if (ok) ok = inverse_real_polygamma(point.part[0], inverse_slope_order(request),
        working + 96, working, &derivative) == 1;
    if (ok) { numf_free(slope.part[0]); slope.part[0] = derivative; }
    else numf_free(derivative);
    if (ok) delta = pair_binary(target, &anchor, NUMF_SUBTRACT, working);
    ok = ok && pair_valid(&delta);
    uint64_t position = 0, increment = UINT64_C(1) << 29, finish = UINT64_C(1) << 32;
    for (unsigned segment = 0; ok && segment < 1024 && position < finish; ++segment) {
        uint64_t next = increment > finish - position ? finish : position + increment;
        numf_t *fraction = numf_scaled_take(numf_small((long)next, working), -32, false);
        numf_t *step_fraction = numf_scaled_take(numf_small((long)(next - position), working), -32, false);
        gamma_pair_t stage = {0}, displacement = {0}, predictor = {0}, guess = {0};
        for (unsigned part = 0; part < 2 && fraction && step_fraction; ++part) {
            numf_t *product = numf_binary(delta.part[part], fraction, NUMF_MULTIPLY, working);
            stage.part[part] = product ? numf_binary(anchor.part[part], product, NUMF_ADD, working) : NULL;
            displacement.part[part] = numf_binary(delta.part[part], step_fraction, NUMF_MULTIPLY, working);
            numf_free(product);
        }
        numf_free(fraction); numf_free(step_fraction);
        bool trial_ok = pair_valid(&stage) && pair_valid(&displacement) &&
            numc_quotient_work_parts((const numf_t *const *)displacement.part,
                (const numf_t *const *)slope.part, working, predictor.part);
        if (trial_ok) guess = pair_binary(&point, &predictor, NUMF_ADD, working);
        numf_t *distance = trial_ok ? inverse_distance(&predictor, working) : NULL;
        numf_t *limit = distance ? numf_scaled(distance, 3, false, working) : NULL;
        if (limit) numf_replace(&limit, numf_with_long(limit, 1, NUMF_ADD, working));
        numf_free(distance);
        bool converged = false;
        for (unsigned iteration = 0; trial_ok && limit && pair_valid(&guess) && iteration < 32; ++iteration) {
            gamma_pair_t forward = {0}, residual = {0}, derivative_pair = {0}, correction = {0}, moved = {0};
            trial_ok = inverse_forward(request, &guess, working, &forward);
            if (trial_ok) {
                residual = pair_binary(&forward, &stage, NUMF_SUBTRACT, working);
                derivative_pair = inverse_polygamma(&guess, inverse_slope_order(request), working);
                trial_ok = pair_valid(&residual) && pair_valid(&derivative_pair) &&
                    numc_quotient_work_parts((const numf_t *const *)residual.part,
                        (const numf_t *const *)derivative_pair.part, working, correction.part);
            }
            __int128 scale = pair_top(&guess), target_scale = pair_top(&stage);
            converged = trial_ok && pair_top(&correction) < (scale > 0 ? scale : 0) - 80 &&
                pair_top(&residual) < (target_scale > 0 ? target_scale : 0) - 80;
            if (trial_ok && !converged) {
                trial_ok = pair_replace(&guess, pair_binary(&guess, &correction, NUMF_SUBTRACT, working));
                if (trial_ok) moved = pair_binary(&guess, &point, NUMF_SUBTRACT, working);
                distance = pair_valid(&moved) ? inverse_distance(&moved, working) : NULL;
                trial_ok = distance && numf_order(distance, limit) <= 0;
                numf_free(distance);
            }
            pair_clear(&forward); pair_clear(&residual); pair_clear(&derivative_pair);
            pair_clear(&correction); pair_clear(&moved);
            if (converged) break;
        }
        pair_clear(&stage); pair_clear(&displacement); pair_clear(&predictor); numf_free(limit);
        if (converged) {
            ok = pair_replace(&point, guess);
            if (ok) ok = pair_replace(&slope, inverse_polygamma(&point, inverse_slope_order(request), working));
            position = next;
            if (increment < (UINT64_C(1) << 30)) increment *= 2;
        } else {
            pair_clear(&guess);
            increment /= 2;
            if (!increment) { ok = false; errno = ERANGE; }
        }
    }
    pair_clear(&anchor); pair_clear(&slope); pair_clear(&delta);
    if (!ok || position != finish) { pair_clear(&point); errno = ERANGE; }
    return point;
}

/* Grow Newton work only after the current correction is small. Final acceptance also checks the
 * unshifted log-Gamma residual at that same point; a small step alone cannot accept a root. */
static gamma_pair_t inverse_refine(const gamma_inverse_request_t *request, size_t extra, const gamma_pair_t *seed)
{
    size_t final = request->precision + extra;
    bool seeded = pair_valid(seed);
    size_t working = seeded || final < 128 ? final : 128;
    gamma_pair_t target = {0}, point = {0};
    if (seeded) {
        point.part[0] = numf_with_precision(seed->part[0], working);
        point.part[1] = numf_with_precision(seed->part[1], working);
    } else {
        target = inverse_log_target(request, working);
        if (pair_valid(&target) && (request->family->differentiated ||
            (request->family->lower && request->family->logarithmic_target && numf_top(target.part[1]) >= 2))) {
            point = inverse_branch_path(request, &target, working);
        } else if (request->family->lower) {
            gamma_pair_t opposite = {{target.part[0] ? numf_scaled(target.part[0], 0, true, working) : NULL,
                target.part[1] ? numf_scaled(target.part[1], 0, true, working) : NULL}};
            if (pair_valid(&opposite)) point = pair_elementary(&opposite, NUMF_EXP, working);
            pair_clear(&opposite);
        } else {
            numf_t *half_three = numf_scaled_take(numf_small(3, working), -1, false);
            if (pair_valid(&target) && half_three) {
                point.part[0] = numf_binary(target.part[0], half_three, NUMF_ADD, working);
                point.part[1] = numf_with_precision(target.part[1], working);
                if (point.part[0] && numf_order(point.part[0], half_three) < 0) {
                    numf_free(point.part[0]); point.part[0] = numf_with_precision(half_three, working);
                }
            }
            numf_free(half_three);
        }
    }
    if (!pair_valid(&point)) { pair_clear(&target); pair_clear(&point); return (gamma_pair_t){0}; }
    bool accepted = false;
    size_t target_working = pair_valid(&target) ? working : 0;
    for (unsigned iteration = 0; iteration < 96; ++iteration) {
        /* The original target is immutable. Reuse its guarded capture within this work budget;
         * each larger budget and each independently guarded pass still recapture the original. */
        if (working != target_working) {
            pair_clear(&target);
            target = inverse_log_target(request, working);
            target_working = working;
        }
        gamma_pair_t logarithm = {0}, slope = {0}, residual = {0}, step = {0};
        bool ok = pair_valid(&target) && inverse_forward(request, &point, working, &logarithm);
        if (ok) {
            residual = pair_binary(&logarithm, &target, NUMF_SUBTRACT, working);
            slope = pair_valid(&residual) ? inverse_correction_slope(request, &point, &residual, working) :
                (gamma_pair_t){0};
            ok = pair_valid(&residual) && pair_valid(&slope) &&
                numc_quotient_work_parts((const numf_t *const *)residual.part,
                    (const numf_t *const *)slope.part, working, step.part);
        }
        __int128 point_top = pair_top(&point), target_top = ok ? pair_top(&target) : INT64_MIN;
        __int128 scale = point_top > 0 ? point_top : 0;
        bool small = ok && pair_top(&step) < scale + (working == final ?
            -(__int128)request->precision - 40 : -(__int128)working / 2 + 12);
        /* A higher-guard seed must receive a newly evaluated correction before acceptance;
         * preserving its old digits alone must not manufacture rounded agreement. */
        accepted = small && (!seeded || iteration > 0) && working == final && pair_top(&residual) <
            (target_top > 0 ? target_top : 0) - (__int128)request->precision - 32;
        if (ok && !accepted) ok = pair_replace(&point, pair_binary(&point, &step, NUMF_SUBTRACT, working));
        pair_clear(&logarithm); pair_clear(&slope); pair_clear(&residual); pair_clear(&step);
        if (!ok || accepted) break;
        if (small && working < final) {
            working = working > final / 2 ? final : working * 2;
            gamma_pair_t wider = {{numf_with_precision(point.part[0], working),
                numf_with_precision(point.part[1], working)}};
            if (!pair_replace(&point, wider)) break;
        }
    }
    pair_clear(&target);
    if (!accepted) { pair_clear(&point); errno = ERANGE; }
    return point;
}

static void *gamma_inverse_workspace(void *context)
{
    const gamma_inverse_request_t *request = context;
    gamma_pair_t previous = {0}, seed = {0};
    for (size_t extra = 96; extra <= 16384 && request->precision + extra <= 63744; extra *= 2) {
        gamma_pair_t refined = inverse_refine(request, extra, &seed), rounded = {0};
        pair_clear(&seed);
        if (!pair_valid(&refined)) { pair_clear(&previous); return NULL; }
        seed = refined;
        if (request->family->factorial) {
            refined = pair_shift(&seed, -1, request->precision + extra);
        } else refined = (gamma_pair_t){0};
        const gamma_pair_t *answer = request->family->factorial ? &refined : &seed;
        if (pair_valid(answer)) {
            rounded.part[0] = numf_with_precision(answer->part[0], request->precision);
            rounded.part[1] = numf_with_precision(answer->part[1], request->precision);
        }
        pair_clear(&refined);
        if (!pair_valid(&rounded)) { pair_clear(&rounded); pair_clear(&previous); pair_clear(&seed); return NULL; }
        bool agrees = pair_valid(&previous) && !numf_order(previous.part[0], rounded.part[0]) &&
                      !numf_order(previous.part[1], rounded.part[1]);
        pair_clear(&previous);
        if (agrees) {
            numc_t *result = numc_capture_floats(rounded.part[0], rounded.part[1]);
            pair_clear(&rounded); pair_clear(&seed);
            return result;
        }
        previous = rounded;
    }
    pair_clear(&previous); pair_clear(&seed); errno = ERANGE;
    return NULL;
}

/* Reuse native forward work for both non-real inverse germs and the increasing factorial translation. */
numc_t *numc_gamma_inverse(const numc_t *source, unsigned selector, size_t precision)
{
    if (!source || selector >= sizeof inverse_families / sizeof *inverse_families || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numc_is_real(source) ||
        numr_classification(numc_component(source, NUMC_REAL)) != NUMF_CLASS_FINITE ||
        numr_classification(numc_component(source, NUMC_IMAGINARY)) != NUMF_CLASS_FINITE) {
        errno = EDOM;
        return NULL;
    }
    if (precision > 63000) { errno = ERANGE; return NULL; }
    gamma_inverse_request_t request = {source, inverse_families + selector, precision};
    return numf_workspace_run(gamma_inverse_workspace, &request);
}
