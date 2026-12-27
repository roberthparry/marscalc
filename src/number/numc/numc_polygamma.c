/**
 * @file numc_polygamma.c
 * @brief Native Cartesian Gamma derivatives with original-offset recurrence and differentiated tails.
 *
 * This implementation shares native Bernoulli data and Cartesian word work with the real family.
 * Integer shifts are applied to the original real component before capture, retaining arbitrarily
 * small pole distances. Separate real and imaginary Euler--Maclaurin tail majorants preserve tiny
 * transverse components. Bounded work propagates a normwise absolute rounding radius; other work
 * retains experimental independently widened agreement. This file is used only in the independent
 * Number experiment, without external numerical backends.
 */
#include <errno.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"

typedef struct {
    const numr_t *real, *imaginary;
    unsigned order;
    size_t precision;
    double coarse_real;
    bool positive_transverse;
} polygamma_request_t;

static __int128 maximum(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static bool multiply_replace(numf_t **destination, const numf_t *const factor[2], size_t working)
{
    const numf_t *current[] = {destination[0], destination[1]};
    numf_t *product[2] = {0};
    if (!numc_product_work_parts(current, factor, working, product)) return false;
    numf_clear(destination, 2);
    destination[0] = product[0]; destination[1] = product[1];
    return true;
}

static bool complex_power(const numf_t *const source[2], uint64_t exponent, size_t working, numf_t **result)
{
    numf_t *value[] = {exponent ? numf_with_precision(source[0], working) : numf_small(1, working),
                       exponent ? numf_with_precision(source[1], working) : numf_small(0, working)};
    bool ok = value[0] && value[1];
    uint64_t highest = exponent ? UINT64_C(1) << (63u - (unsigned)__builtin_clzll(exponent)) : 0;
    for (uint64_t mask = highest >> 1; ok && mask; mask >>= 1) {
        const numf_t *current[] = {value[0], value[1]};
        ok = multiply_replace(value, current, working);
        if (ok && (exponent & mask)) ok = multiply_replace(value, source, working);
    }
    if (ok) { result[0] = value[0]; result[1] = value[1]; }
    else numf_clear(value, 2);
    return ok;
}

static numf_t *original_offset(const numr_t *source, long offset, size_t working)
{
    number_t integer = num_create_from_long(offset);
    if (!num_is_valid(integer)) return NULL;
    numr_t shift = num_real_borrow(integer);
    numr_t original = numr_binary(source, &shift, NUMR_ADD, working);
    numf_t *result = numr_kind(&original) == NUMR_INVALID ? NULL : numr_float_copy(&original, working);
    numr_destroy(&original); num_destroy(&integer);
    return result;
}

/* In the positive half-plane, |z+j| >= (|z|+j)/sqrt(2), so the sixteen-factor polynomial
 * has normwise condition below 2^8. Its elementary reciprocal coefficients satisfy
 * |e_k| <= binomial(16,k)*R^k, where R bounds every root reciprocal. Propagating those bounds
 * through Newton identities through order four costs less than 2^48*256^power work ulps
 * of R^power per block. Carry that ABSOLUTE radius and the final rounding separately: a
 * component can cancel without any relative-condition assumption. Original negative/pole
 * offsets remain in the direct prefix and are never replaced by a rounded block coordinate. */
static bool reciprocal_blocks(const polygamma_request_t *request, long prefix, size_t count,
                                size_t working, numf_t **result, __int128 *error)
{
    enum { LENGTH = 16, ORDERS = 5 };
    size_t precision = working + 128;
    unsigned power = request->order + 1;
    numf_t *powers[LENGTH + 1][2] = {{0}}, *total[2] = {0};
    powers[0][0] = numf_small(1, precision);
    powers[0][1] = numf_small(0, precision);
    powers[1][0] = original_offset(request->real, prefix, precision + 32);
    powers[1][1] = numr_float_copy(request->imaginary, precision + 32);
    bool ok = powers[0][0] && powers[0][1] && powers[1][0] && powers[1][1];
    __int128 coordinate_top = ok ? maximum(numf_top(powers[1][0]), numf_top(powers[1][1])) : 0;
    const numf_t *point[] = {powers[1][0], powers[1][1]}, *unit[] = {powers[0][0], powers[0][1]};
    for (unsigned degree = 2; ok && degree <= LENGTH; ++degree) {
        const numf_t *previous[] = {powers[degree - 1][0], powers[degree - 1][1]};
        ok = numc_product_work_parts(previous, point, precision, powers[degree]);
    }
    if (ok) {
        total[0] = numf_small(0, precision); total[1] = numf_small(0, precision);
        ok = total[0] && total[1];
    }
    for (size_t block = 0; ok && block < count / LENGTH; ++block) {
        const number_t *coefficients = numf_rising_block(LENGTH, block);
        numf_t *derivatives[ORDERS][2] = {{0}}, *sums[ORDERS][2] = {{0}}, *reciprocal[2] = {0};
        ok = coefficients != NULL;
        for (unsigned order = 0; ok && order <= power; ++order) {
            derivatives[order][0] = numf_small(0, precision);
            derivatives[order][1] = numf_small(0, precision);
            ok = derivatives[order][0] && derivatives[order][1];
            for (unsigned degree = order; ok && degree <= LENGTH; ++degree) {
                unsigned long factor = 1;
                for (unsigned k = 1; k <= order; ++k) factor = factor * (degree - k + 1) / k;
                number_t scaled = factor != 1 ? num_mul_long(coefficients[degree], (long)factor) : (number_t){0};
                const number_t *coefficient = factor == 1 ? coefficients + degree : &scaled;
                number_integer_view_t integer;
                ok = num_integer_borrow(coefficient, &integer);
                for (unsigned part = 0; ok && part < 2; ++part) {
                    numf_view_t floating;
                    ok = numf_borrow(powers[degree - order][part], &floating);
                    numf_view_t exact = {.words = integer.words, .count = integer.count, .precision = precision};
                    numf_t *term = ok ? numf_binary_views(&floating, &exact, NUMF_MULTIPLY, precision) : NULL;
                    ok = term && numf_replace(derivatives[order] + part,
                        numf_binary(derivatives[order][part], term, NUMF_ADD, precision));
                    numf_free(term);
                }
                num_destroy(&scaled);
            }
        }
        const numf_t *denominator[] = {derivatives[0][0], derivatives[0][1]};
        ok = ok && numc_quotient_work_parts(unit, denominator, precision, reciprocal);
        const numf_t *inverse[] = {reciprocal[0], reciprocal[1]};
        for (unsigned order = 1; ok && order <= power; ++order) {
            ok = multiply_replace(derivatives[order], inverse, precision);
            for (unsigned part = 0; ok && part < 2; ++part) {
                long factor = order & 1 ? (long)order : -(long)order;
                sums[order][part] = numf_with_long(derivatives[order][part], factor, NUMF_MULTIPLY, precision);
                ok = sums[order][part] != NULL;
            }
            for (unsigned k = 1; ok && k < order; ++k) {
                const numf_t *left[] = {derivatives[k][0], derivatives[k][1]};
                const numf_t *right[] = {sums[order - k][0], sums[order - k][1]};
                numf_t *term[2] = {0};
                ok = numc_product_work_parts(left, right, precision, term);
                for (unsigned part = 0; ok && part < 2; ++part)
                    ok = numf_replace(sums[order] + part, numf_binary(sums[order][part], term[part],
                        k & 1 ? NUMF_ADD : NUMF_SUBTRACT, precision));
                numf_clear(term, 2);
            }
        }
        for (unsigned part = 0; ok && part < 2; ++part)
            ok = numf_replace(total + part, numf_binary(total[part], sums[power][part], NUMF_ADD, precision));
        for (unsigned order = 0; order < ORDERS; ++order) {
            numf_clear(derivatives[order], 2); numf_clear(sums[order], 2);
        }
        numf_clear(reciprocal, 2);
    }
    numf_t *rounded[2] = {0};
    for (unsigned part = 0; ok && part < 2; ++part) {
        rounded[part] = numf_with_precision(total[part], working);
        ok = rounded[part] != NULL;
    }
    if (ok) {
        unsigned blocks = 64u - (unsigned)__builtin_clzll(count / LENGTH);
        __int128 work_error = (__int128)power * (2 - coordinate_top) - precision + 48 + 8 * power + blocks + 3;
        __int128 rounding_error = maximum(numf_top(total[0]), numf_top(total[1])) - working + 2;
        *error = maximum(work_error, rounding_error) + 1;
    }
    for (unsigned degree = 0; degree <= LENGTH; ++degree) numf_clear(powers[degree], 2);
    numf_clear(total, 2);
    if (ok) { result[0] = rounded[0]; result[1] = rounded[1]; }
    else numf_clear(rounded, 2);
    return ok;
}

/* A complex norm never cancels in a product or reciprocal, even when one coordinate does.
 * With at most 16384 reciprocals, 32768 tail terms and order 16, fewer than 2^21 rounded real
 * operations and powers of degree below 2^17 occur. Positive squared norms make reciprocal
 * division normwise stable; fused products and factored squares have a normwise local error
 * below 32 work ulps, including the wide three-product kernel. Power sensitivity, coefficient
 * rounding and summation fit below 2^44 ulps of the largest contribution norm. The wider 2^48 allowance uses the largest
 * coordinate from EITHER part, and includes the order multiplier separately. It therefore
 * retains a radius through component cancellation rather than assuming relative conditioning.
 * The logarithm supplies its own radius. A component spread above 32 bits declines this path
 * to avoid needlessly widening tiny transverse outputs; endpoint disagreement also refines. */
static bool enclosed_work(const __int128 peak[2], long count, size_t working, size_t terms)
{
    return count <= 16384 && working <= 63840 && terms <= 32768 &&
           peak[0] - peak[1] <= 32 && peak[1] - peak[0] <= 32;
}

enum {
    SHIFTED_REAL, IMAGINARY, ONE, ZERO, INVERSE_REAL, INVERSE_IMAGINARY, SQUARE_REAL, SQUARE_IMAGINARY,
    POWER_REAL, POWER_IMAGINARY, SUM_REAL, SUM_IMAGINARY, ASYMPTOTIC_REAL, ASYMPTOTIC_IMAGINARY,
    PREVIOUS_FACTORIAL, BOUND_COORDINATE, BOUND_INVERSE, BOUND_SQUARE, BOUND_POWER,
    COEFFICIENT_RATIO, COEFFICIENT, WORK_VALUES
};

/* A first pass uses only positive 64-bit magnitude bounds. A ratio bound of one half keeps
 * each Horner suffix below twice its leading coefficient. At level n, contribution-scaled
 * precision leaves 40 extra bits: local scalar/product perturbations are below
 * 2^(common_peak-working-20). Summing at most 4096 such errors stays far inside the enclosing
 * 2^48 work-ulp radius, including final multiplication and the original reciprocal's error.
 * Prefix work retains its separately propagated radius. Widely separated output components
 * retain the general forward path. */
static int horner_tail(const polygamma_request_t *request, size_t working, numf_t **v,
                         __int128 peak[2], __int128 tail_error[2], size_t *terms)
{
    if (request->order > 16 || working < 1024 || working > 8192 || numf_top(v[SHIFTED_REAL]) < 6 ||
        numf_top(v[IMAGINARY]) > numf_top(v[SHIFTED_REAL]) - 4 ||
        peak[0] - peak[1] > 32 || peak[1] - peak[0] > 32) return 0;
    size_t bits[working / 2 + 1], count = 0;
    __int128 common = maximum(peak[0], peak[1]), tail[2] = {0};
    double inverse_square = numf_to_double(v[BOUND_SQUARE]);
    numf_t *power = numf_with_precision(v[BOUND_POWER], 64), *value[2] = {0}, *term[2] = {0};
    int status = power ? 0 : -1;
    for (size_t index = 1; power && index <= working / 2; ++index) {
        const numf_t *coefficient = numf_polygamma_coefficient_borrow(index, request->order, 64);
        if (!coefficient) { status = -1; break; }
        __int128 top = numf_top(coefficient);
        /* |c_n/c_(n-1)| < (2n+m-1)(2n+m-2)/(4*pi^2), since zeta(2n) decreases.
         * pi>3 gives denominator36. The0.49 cutoff leaves over forty rounding-error bits
         * between the native64-bit/coarse binary64 probe and the required one-half bound. */
        double degree = (double)(2 * index + request->order - 1);
        double ratio = degree * (degree - 1) * inverse_square / 36;
        if (index > 1 && (!isfinite(ratio) || ratio >= 0.49)) break;
        unsigned degree_bits = 64u - (unsigned)__builtin_clzll(request->order + 2 * index);
        tail[0] = top + numf_top(power) + degree_bits + 5;
        tail[1] = tail[0] + numf_top(v[IMAGINARY]) + degree_bits + numf_top(v[BOUND_INVERSE]) + 4;
        if (tail[0] < peak[0] - working + 32 && tail[1] < peak[1] - working + 32) {
            count = index - 1; status = 1; break;
        }
        __int128 needed = (__int128)working + top + numf_top(power) - common + 40;
        bits[index] = needed < 64 ? 64 : needed > (__int128)working + 32 ? working + 32 : (size_t)needed;
        if (!numf_replace(&power, numf_binary(power, v[BOUND_SQUARE], NUMF_MULTIPLY, 64))) {
            status = -1; break;
        }
    }
    numf_free(power);
    if (status != 1) return status;
    if (count) {
        const numf_t *coefficient = numf_polygamma_coefficient_borrow(count, request->order, bits[count]);
        value[0] = coefficient ? numf_with_precision(coefficient, bits[count]) : NULL;
        value[1] = value[0] ? numf_small(0, bits[count]) : NULL;
        bool ok = value[0] && value[1];
        for (size_t index = count; ok && --index;) {
            size_t precision = bits[index];
            numf_t *square[2] = {numf_with_precision(v[SQUARE_REAL], precision + 32),
                                 numf_with_precision(v[SQUARE_IMAGINARY], precision + 32)};
            const numf_t *factor[] = {square[0], square[1]};
            coefficient = numf_polygamma_coefficient_borrow(index, request->order, precision);
            ok = square[0] && square[1] && coefficient && multiply_replace(value, factor, precision) &&
                 numf_replace(value, numf_binary(value[0], coefficient, NUMF_ADD, precision));
            numf_clear(square, 2);
        }
        const numf_t *initial[] = {v[POWER_REAL], v[POWER_IMAGINARY]}, *suffix[] = {value[0], value[1]};
        ok = ok && numc_product_work_parts(initial, suffix, working, term);
        for (unsigned part = 0; ok && part < 2; ++part) {
            peak[part] = maximum(peak[part], numf_top(term[part]));
            ok = numf_replace(v + ASYMPTOTIC_REAL + part, numf_binary(v[ASYMPTOTIC_REAL + part], term[part],
                request->order ? NUMF_ADD : NUMF_SUBTRACT, working));
            peak[part] = maximum(peak[part], numf_top(v[ASYMPTOTIC_REAL + part]));
        }
        numf_clear(value, 2); numf_clear(term, 2);
        if (!ok) return -1;
    }
    tail_error[0] = tail[0]; tail_error[1] = tail[1]; *terms = count + 1;
    return 1;
}

static int derivative_parts(const polygamma_request_t *request, size_t working, numf_t **rounded)
{
    numf_t *v[WORK_VALUES] = {0};
    int status = -1;
    int logarithm_status = 0;
    __int128 logarithm_error[2] = {0};
    double coarse = request->coarse_real;
    /* Coarse magnitudes select a bounded recurrence count only. The native coordinates supply
     * every reciprocal, tail and rounding bound, including zero-shift left-half-plane sectors. */
    if (!isfinite(coarse)) { errno = ERANGE; goto finish; }
    v[IMAGINARY] = numr_float_copy(request->imaginary, working + 32);
    if (!v[IMAGINARY]) goto finish;
    if (numf_classification(v[IMAGINARY]) != NUMF_CLASS_FINITE) { errno = EDOM; goto finish; }
    /* A near-minimal short reduction is useful at small budgets. Wider low-order sums can
     * afford a longer recurrence: it removes a much larger prefix of full-width Bernoulli
     * products. Higher orders and extreme budgets retain the ordinary sixth-bit reduction. */
    size_t boundary = working < 2048 ? working / 9 + 10 + request->order :
                                     working / 6 + 18 + request->order;
    if (request->order > 16) {
        /* General coefficients are cheap to advance, while each extra reciprocal needs a
         * logarithmic-cost complex power. A quarter-order margin keeps the first asymptotic
         * ratio below one for large orders; the existing explicit remainder, rounding interior
         * and independently widened agreement still decide acceptance, including on retries. */
        boundary = working < 2048 ? working / 10 + 12 + request->order / 4 :
                                   working / 8 + 18 + request->order / 4;
    }
    if (working >= 2048 && working <= 8192 && request->order <= 3)
        boundary = working / 3 + 32 + request->order;
    unsigned boundary_bits = 64u - (unsigned)__builtin_clzll(boundary);
    __int128 imaginary_top = numf_top(v[IMAGINARY]);
    bool sufficient_imaginary = imaginary_top > boundary_bits ||
        (imaginary_top == boundary_bits && fabs(numf_to_double(v[IMAGINARY])) >= (double)boundary);
    double trial_count = !sufficient_imaginary && coarse < (double)boundary ?
        ceil((double)boundary - coarse) + 2 : 0;
    if (!isfinite(trial_count) || trial_count > 16384) { errno = ERANGE; goto finish; }
    long count = (long)trial_count;
    bool left_half_plane = !count && numr_sign(request->real) < 0;
    v[SHIFTED_REAL] = original_offset(request->real, count, working + 32);
    v[ONE] = v[SHIFTED_REAL] && v[IMAGINARY] ? numf_small(1, working + 32) : NULL;
    v[ZERO] = v[ONE] ? numf_small(0, working + 32) : NULL;
    if (!v[ZERO]) goto finish;
    const numf_t *unit[] = {v[ONE], v[ZERO]}, *shifted[] = {v[SHIFTED_REAL], v[IMAGINARY]};
    if (!numc_quotient_work_parts(unit, shifted, working, v + INVERSE_REAL)) goto finish;
    const numf_t *inverse[] = {v[INVERSE_REAL], v[INVERSE_IMAGINARY]};
    if (!numc_product_work_parts(inverse, inverse, working, v + SQUARE_REAL)) goto finish;
    const numf_t *square[] = {v[SQUARE_REAL], v[SQUARE_IMAGINARY]};
    bool general_order = request->order > 16;
    if (general_order) {
        v[PREVIOUS_FACTORIAL] = numf_polygamma_factorial_scale(request->order, working + 32);
        v[COEFFICIENT_RATIO] = v[PREVIOUS_FACTORIAL] ? numf_small(request->order, working + 32) : NULL;
        if (!v[COEFFICIENT_RATIO] || !numf_replace(v + COEFFICIENT_RATIO,
            numf_with_long(v[COEFFICIENT_RATIO], (long)request->order + 1, NUMF_MULTIPLY, working + 32))) goto finish;
    } else {
        uint64_t factorial = 1;
        for (unsigned index = 2; index <= request->order; ++index) factorial *= index;
        uint64_t previous = request->order ? factorial / request->order : 1;
        v[PREVIOUS_FACTORIAL] = numf_from_words(&previous, 1, 0, false, working + 32);
    }
    v[SUM_REAL] = v[PREVIOUS_FACTORIAL] ? numf_small(0, working) : NULL;
    v[SUM_IMAGINARY] = v[SUM_REAL] ? numf_small(0, working) : NULL;
    if (!v[SUM_IMAGINARY]) goto finish;
    __int128 peak[2] = {INT64_MIN, INT64_MIN};
    __int128 recurrence_error = INT64_MIN;
    long block_start = count, block_count = 0;
    __int128 shifted_top = numf_top(v[SHIFTED_REAL]);
    bool comparable_coordinates = shifted_top - imaginary_top <= 32 && imaginary_top - shifted_top <= 32;
    if (working >= 2048 && working <= 8192 && request->order <= 3 && count >= 64 && comparable_coordinates) {
        double prefix = ceil(2 - coarse) + 2;
        if (isfinite(prefix) && prefix < (double)count - 32) {
            block_start = prefix > 0 ? (long)prefix : 0;
            block_count = (count - block_start) / 16 * 16;
            numf_t *blocked[2] = {0};
            if (!reciprocal_blocks(request, block_start, (size_t)block_count, working, blocked,
                                    &recurrence_error)) goto finish;
            for (unsigned part = 0; part < 2; ++part) {
                numf_free(v[SUM_REAL + part]); v[SUM_REAL + part] = blocked[part];
                peak[part] = numf_top(blocked[part]);
            }
        }
    }
    for (long index = 0; index < count; ++index) {
        if (index == block_start) index += block_count;
        if (index >= count) break;
        numf_t *real = original_offset(request->real, index, working + 32), *reciprocal[2] = {0}, *power[2] = {0};
        const numf_t *point[] = {real, v[IMAGINARY]};
        bool ok = real && numc_quotient_work_parts(unit, point, working, reciprocal);
        const numf_t *base[] = {reciprocal[0], reciprocal[1]};
        ok = ok && complex_power(base, (uint64_t)request->order + 1, working, power);
        for (unsigned part = 0; part < 2 && ok; ++part) {
            peak[part] = maximum(peak[part], numf_top(power[part]));
            ok = ok && numf_replace(v + SUM_REAL + part,
                                     numf_binary(v[SUM_REAL + part], power[part], NUMF_ADD, working));
            peak[part] = maximum(peak[part], numf_top(v[SUM_REAL + part]));
        }
        numf_free(real); numf_clear(reciprocal, 2); numf_clear(power, 2);
        if (!ok) goto finish;
    }
    if (!request->order) {
        v[POWER_REAL] = numf_with_precision(square[0], working);
        v[POWER_IMAGINARY] = numf_with_precision(square[1], working);
        if (!v[POWER_REAL] || !v[POWER_IMAGINARY]) goto finish;
        logarithm_status = numc_logarithm_component_work_parts(v[SHIFTED_REAL], v[IMAGINARY], working,
                                                                v + ASYMPTOTIC_REAL, logarithm_error);
        if (logarithm_status < 0) goto finish;
        for (unsigned part = 0; part < 2; ++part) {
            numf_t *half = numf_scaled(inverse[part], -1, false, working);
            bool ok = half && numf_replace(v + ASYMPTOTIC_REAL + part,
                numf_binary(v[ASYMPTOTIC_REAL + part], half, NUMF_SUBTRACT, working));
            numf_free(half);
            if (!ok) goto finish;
        }
    } else {
        numf_t *first[2] = {0}, *second[2] = {0};
        bool ok = complex_power(inverse, request->order, working, first);
        const numf_t *leading[] = {first[0], first[1]};
        ok = ok && numc_product_work_parts(leading, inverse, working, second);
        ok = ok && numc_product_work_parts(leading, square, working, v + POWER_REAL);
        for (unsigned part = 0; part < 2 && ok; ++part) {
            ok = numf_replace(second + part, numf_with_long(second[part], request->order, NUMF_MULTIPLY, working));
            if (ok) second[part] = numf_scaled_take(second[part], -1, false);
            v[ASYMPTOTIC_REAL + part] = ok && second[part] ?
                numf_binary(first[part], second[part], NUMF_ADD, working) : NULL;
            ok = v[ASYMPTOTIC_REAL + part] != NULL;
        }
        numf_clear(first, 2); numf_clear(second, 2);
        if (!ok) goto finish;
    }
    bool transverse_bound = !left_half_plane && numf_top(v[IMAGINARY]) <= numf_top(v[SHIFTED_REAL]);
    const numf_t *bound_coordinate = transverse_bound ? v[SHIFTED_REAL] : v[IMAGINARY];
    /* These positive powers supply exponents, never result digits. At most 2^33 factors of a
     * rounded 64-bit reciprocal contribute relative error below 2^-29. One extra exponent bit
     * in each use below covers the complete capture and accumulation error, including a power
     * lying immediately on either side of an exact power of two. */
    v[BOUND_COORDINATE] = numf_scaled(bound_coordinate, 0, numf_signbit(bound_coordinate), 64);
    v[BOUND_INVERSE] = v[BOUND_COORDINATE] ?
        numf_binary(v[ONE], v[BOUND_COORDINATE], NUMF_DIVIDE, 64) : NULL;
    v[BOUND_SQUARE] = v[BOUND_INVERSE] ? numf_binary(v[BOUND_INVERSE], v[BOUND_INVERSE],
                                                     NUMF_MULTIPLY, 64) : NULL;
    v[BOUND_POWER] = v[BOUND_SQUARE] ? numf_integer_power_work(v[BOUND_INVERSE], (uint64_t)request->order + 2,
                                                              64) : NULL;
    if (!v[BOUND_POWER]) goto finish;
    bool completed = false;
    size_t terms = 0;
    __int128 tail_error[2] = {0};
    for (unsigned part = 0; part < 2; ++part)
        peak[part] = maximum(peak[part], numf_top(v[ASYMPTOTIC_REAL + part]));
    if (!left_half_plane && (request->order || logarithm_status > 0)) {
        int horner = horner_tail(request, working, v, peak, tail_error, &terms);
        if (horner < 0) goto finish;
        completed = horner > 0;
    }
    size_t term_limit = left_half_plane ? 32768 : working / 2;
    __int128 previous_tail = INT64_MAX;
    for (size_t index = 1; !completed && index <= term_limit; ++index) {
        /* The real family owns the immutable differentiated generations shared by this continuation. */
        const numf_t *coefficient = NULL;
        if (general_order) {
            const numf_t *base = numf_stirling_borrow(index, working + 32);
            if (!base || !numf_replace(v + COEFFICIENT,
                numf_binary(base, v[COEFFICIENT_RATIO], NUMF_MULTIPLY, working + 32))) goto finish;
            coefficient = v[COEFFICIENT];
        } else coefficient = numf_polygamma_coefficient_borrow(index, request->order,
                                                                working >= 1024 ? 64 : working + 32);
        numf_t *term[2] = {0};
        if (!coefficient) goto finish;
        __int128 tail[2];
        unsigned derivative_bits = 64u - (unsigned)__builtin_clzll(request->order + 2 * index);
        /* Re(w)>=0 gives |w+t|^2 >= |w|^2+t^2. The remainder integral is bounded by
         * (pi/2)*|w|^-a, at most2*a times the first omitted real-axis term. Either
         * coordinate magnitude is a lower bound on |w|. For a small imaginary coordinate,
         * its derivative integral also retains the additional |Im(w)|/Re(w) factor. */
        /* For Re(w)<0, extend the remainder integral to the whole horizontal line:
         * integral |w+t|^(-a-1) dt <= pi*|Im(w)|^(-a), for a>=1. Using the imaginary
         * coordinate and one extra bit doubles the right-half-plane bound without shifting
         * across a potentially enormous negative real prefix. */
        tail[0] = numf_top(coefficient) + numf_top(v[BOUND_POWER]) + derivative_bits + 5 + left_half_plane;
        tail[1] = transverse_bound ?
            tail[0] + numf_top(v[IMAGINARY]) + derivative_bits + numf_top(v[BOUND_INVERSE]) + 4 : tail[0];
        for (unsigned part = 0; part < 2; ++part)
            peak[part] = maximum(peak[part], numf_top(v[ASYMPTOTIC_REAL + part]));
        /* The explicit tail need not reach the full scratch precision: sixteen bits below
         * the arithmetic radius already leaves ample margin. Carry it into the final radius. */
        if (tail[0] < peak[0] - working + 32 && tail[1] < peak[1] - working + 32) {
            completed = true;
            terms = index;
            tail_error[0] = tail[0]; tail_error[1] = tail[1];
            break;
        }
        /* Left-sector coordinate majorants can need more terms than half the bit budget.
         * Keep the existing32768-term arithmetic proof, and decline once the bound turns
         * upward: an asymptotic series cannot certify a smaller remainder beyond its minimum. */
        if (left_half_plane && tail[0] > previous_tail) { status = 0; goto finish; }
        previous_tail = tail[0];
        numf_t *owned_coefficient = NULL;
        if (working >= 1024 && !general_order) {
            size_t bits = 64;
            for (unsigned part = 0; part < 2; ++part) {
                __int128 needed = (__int128)working + numf_top(coefficient) +
                                  numf_top(v[POWER_REAL + part]) - peak[part] + 32;
                if (needed > (__int128)bits)
                    bits = needed > (__int128)working + 32 ? working + 32 : (size_t)needed;
            }
            if (bits > 64) coefficient = numf_polygamma_coefficient_borrow(index, request->order, bits);
            if (!coefficient) goto finish;
            if (numf_precision(coefficient) > bits + 64) {
                owned_coefficient = numf_with_precision(coefficient, bits);
                if (!owned_coefficient) goto finish;
                coefficient = owned_coefficient;
            }
            /* The coefficient perturbation is below 2^(peak-working-30) in either part.
             * At most 32768 such terms stay below 2^(peak-working-15), well inside the
             * existing arithmetic radius. An older wider cache generation remains immutable. */
        }
        bool ok = true;
        for (unsigned part = 0; part < 2 && ok; ++part) {
            term[part] = numf_binary(v[POWER_REAL + part], coefficient, NUMF_MULTIPLY, working);
            if (!term[part]) { ok = false; break; }
            peak[part] = maximum(peak[part], numf_top(term[part]));
            ok = numf_replace(v + ASYMPTOTIC_REAL + part,
                numf_binary(v[ASYMPTOTIC_REAL + part], term[part],
                             request->order ? NUMF_ADD : NUMF_SUBTRACT, working));
        }
        numf_clear(term, 2);
        numf_free(owned_coefficient);
        if (!ok || !multiply_replace(v + POWER_REAL, square, working) ||
            !numf_replace(v + BOUND_POWER, numf_binary(v[BOUND_POWER], v[BOUND_SQUARE],
                                                         NUMF_MULTIPLY, 64))) goto finish;
        if (general_order && !numf_polygamma_ratio_advance(v + COEFFICIENT_RATIO,
            request->order, index, working + 32)) goto finish;
    }
    /* A majorant can reach its minimum or term budget before resolving the requested digits.
     * Retry with wider work: its larger endpoint can select a longer positive recurrence.
     * Exhausting this approximation is not a mathematical domain failure. */
    if (!completed) { status = 0; goto finish; }
    /* For digamma, every direct reciprocal has imaginary sign opposite to the original y,
     * including offsets across negative poles. In the shifted right half-plane, a transverse
     * ratio below2^-31 keeps all powers through degree2^17 within2^-14 of the real axis.
     * Their real products do not cancel, and their imaginary products have matching signs;
     * the three-product kernel is never selected. Componentwise work-ulp accumulation therefore
     * fits the same2^48 allowance, while independent logarithm radii retain a tiny phase. */
    bool transverse_enclosed = !left_half_plane && !request->order && logarithm_status > 0 &&
                              numf_top(v[IMAGINARY]) <= numf_top(v[SHIFTED_REAL]) - 32;
    /* For orders17..4096 and at most32768 tail terms, every power degree is below2^17 and
     * fewer than2^16 contributions enter the result. A stable complex quotient/product costs
     * at most32 local norm ulps. Binary-power sensitivity, four rounded ratio steps per tail
     * term and all accumulation errors therefore fit below2^50 work ulps of the largest
     * contribution norm, including recapture. The general radius is at least2^58 ulps, plus
     * the common-peak margin; final factorial rounding is enclosed separately below.
     * Working precision>=128 keeps every perturbation in the linear-error regime. The same
     * independently bounded tail and final component endpoints decide acceptance. Wider
     * orders, separated peaks and unresolved endpoints retain the agreement/refinement path. */
    bool bounded_general = general_order && request->order <= 4096 && working >= 128;
    bool common_enclosed = (!general_order || bounded_general) && !transverse_enclosed &&
                           enclosed_work(peak, count, working, terms) &&
                           (request->order || logarithm_status > 0);
    bool enclosed = transverse_enclosed || common_enclosed;
    __int128 common_peak = maximum(peak[0], peak[1]) + 5;
    for (unsigned part = 0; part < 2; ++part) {
        if (request->order && !numf_replace(v + SUM_REAL + part,
            numf_with_long(v[SUM_REAL + part], request->order, NUMF_MULTIPLY, working))) goto finish;
        peak[part] = maximum(peak[part], numf_top(v[SUM_REAL + part]));
        numf_t *value = numf_binary(v[ASYMPTOTIC_REAL + part], v[SUM_REAL + part],
                                     request->order ? NUMF_ADD : NUMF_SUBTRACT, working);
        if (value && request->order && !(request->order & 1)) value = numf_scaled_take(value, 0, true);
        if (!value) goto finish;
        __int128 top = numf_top(value);
        if (numf_is_zero(value) || peak[part] - top + 48 > (__int128)working - request->precision) {
            numf_free(value); status = 0; goto finish;
        }
        unsigned radius = 48 + (general_order ? 2 * (32u - (unsigned)__builtin_clz(request->order)) : 0);
        __int128 error = peak[part] - working + radius;
        /* In the separated positive half-plane, every power through m+65536 has phase below2^-8.
         * Real differences therefore have bounded condition, and imaginary product terms have
         * coherent signs. The shifted first Bernoulli correction is below one quarter of its
         * leading component; component-wise accumulation retains the same conservative radius.
         * Other high-order coordinates keep the common norm allowance through cancellation. */
        if (common_enclosed || (general_order && !request->positive_transverse))
            error = maximum(error, common_peak - working + radius);
        if (block_count) error = maximum(error, recurrence_error + 5);
        if (!request->order && logarithm_status > 0) error = maximum(error, logarithm_error[part] + 3);
        error = maximum(error, tail_error[part]) + 1;
        if (request->order > 2 && !numf_replace(&value,
            numf_binary(value, v[PREVIOUS_FACTORIAL], NUMF_MULTIPLY, working))) {
            numf_free(value); goto finish;
        }
        if (request->order > 2) {
            error += numf_top(v[PREVIOUS_FACTORIAL]) + 2;
            error = maximum(error, numf_top(value) - working + 4);
        }
        /* Agreement alone can mistake a guard-truncated target midpoint for settled digits.
         * Require a rounding interior before comparing independently widened approximations.
         * This guard supplements the experimental policy; it is not a universal error certificate. */
        int interior = numf_round_absolute(value, error, request->precision, rounded + part);
        numf_free(value);
        if (interior < 0) goto finish;
        if (!interior) { status = 0; goto finish; }
    }
    status = enclosed ? 2 : 1;
finish:
    numf_clear(v, WORK_VALUES);
    if (status < 1) numf_clear(rounded, 2);
    return status;
}

/* For a large derivative order, reciprocal powers decay before a long asymptotic shift is useful.
 * If a=Re(z)+K>0, the uncomputed norm tail is at most a^(-m-1)+a^(-m)/m. A64-bit
 * reciprocal-power estimate plus four exponent bits covers its capture and powering errors.
 * The common contribution peak bounds BOTH output coordinates, including phase cancellation.
 * Existing independently widened agreement remains required for this new normalised path. */
static int direct_order_parts(const polygamma_request_t *request, size_t working, numf_t **result)
{
    enum {
        DIRECT_ONE, DIRECT_ZERO, DIRECT_IMAGINARY, DIRECT_REAL, DIRECT_INVERSE_REAL, DIRECT_INVERSE_IMAGINARY,
        DIRECT_TERM_REAL, DIRECT_TERM_IMAGINARY, DIRECT_SUM_REAL, DIRECT_SUM_IMAGINARY, DIRECT_FACTOR,
        DIRECT_BOUND, DIRECT_BOUND_INVERSE, DIRECT_BOUND_POWER, DIRECT_VALUES
    };
    numf_t *v[DIRECT_VALUES] = {0}, *rounded[2] = {0};
    int status = -1;
    bool completed = false, fallback = false;
    __int128 peak[2] = {INT64_MIN, INT64_MIN}, tail[2] = {INT64_MIN, INT64_MIN};
    v[DIRECT_ONE] = numf_small(1, working);
    v[DIRECT_ZERO] = v[DIRECT_ONE] ? numf_small(0, working) : NULL;
    v[DIRECT_IMAGINARY] = v[DIRECT_ZERO] ? numr_float_copy(request->imaginary, working + 32) : NULL;
    v[DIRECT_SUM_REAL] = v[DIRECT_IMAGINARY] ? numf_small(0, working) : NULL;
    v[DIRECT_SUM_IMAGINARY] = v[DIRECT_SUM_REAL] ? numf_small(0, working) : NULL;
    if (!v[DIRECT_SUM_IMAGINARY]) goto finish;
    const numf_t *unit[] = {v[DIRECT_ONE], v[DIRECT_ZERO]};
    uint64_t power = (uint64_t)request->order + 1;
    for (long index = 0; index < 4096; ++index) {
        if (!numf_replace(v + DIRECT_REAL, original_offset(request->real, index, working + 32))) goto finish;
        const numf_t *point[] = {v[DIRECT_REAL], v[DIRECT_IMAGINARY]};
        if (!numc_quotient_work_parts(unit, point, working, v + DIRECT_INVERSE_REAL)) goto finish;
        const numf_t *inverse[] = {v[DIRECT_INVERSE_REAL], v[DIRECT_INVERSE_IMAGINARY]};
        if (!complex_power(inverse, power, working, v + DIRECT_TERM_REAL)) goto finish;
        for (unsigned part = 0; part < 2; ++part) {
            peak[part] = maximum(peak[part], numf_top(v[DIRECT_TERM_REAL + part]) + 1);
            if (!numf_replace(v + DIRECT_SUM_REAL + part,
                numf_binary(v[DIRECT_SUM_REAL + part], v[DIRECT_TERM_REAL + part], NUMF_ADD, working))) goto finish;
        }
        if (!numf_replace(v + DIRECT_BOUND, original_offset(request->real, index + 1, 64))) goto finish;
        if (!numf_is_zero(v[DIRECT_BOUND]) && !numf_signbit(v[DIRECT_BOUND])) {
            if (!numf_replace(v + DIRECT_BOUND_INVERSE,
                numf_binary(v[DIRECT_ONE], v[DIRECT_BOUND], NUMF_DIVIDE, 64)) ||
                !numf_replace(v + DIRECT_BOUND_POWER,
                numf_integer_power_work(v[DIRECT_BOUND_INVERSE], power, 64))) goto finish;
            __int128 integral = numf_top(v[DIRECT_BOUND]) -
                                (31u - (unsigned)__builtin_clz(request->order));
            tail[0] = numf_top(v[DIRECT_BOUND_POWER]) + (integral > 0 ? integral : 0) + 4;
            tail[1] = request->positive_transverse ? tail[0] + numf_top(v[DIRECT_IMAGINARY]) +
                (64u - (unsigned)__builtin_clzll(power)) + numf_top(v[DIRECT_BOUND_INVERSE]) + 4 : tail[0];
            __int128 common = maximum(peak[0], peak[1]);
            bool real_done = tail[0] < (request->positive_transverse ? peak[0] : common) - working + 16;
            bool imaginary_done = tail[1] < (request->positive_transverse ? peak[1] : common) - working + 16;
            if (real_done && imaginary_done) { completed = true; break; }
        }
        numf_clear(v + DIRECT_INVERSE_REAL, 4);
    }
    if (!completed) { fallback = true; goto finish; }
    v[DIRECT_FACTOR] = numf_polygamma_factorial_scale(request->order, working + 32);
    if (!v[DIRECT_FACTOR] || !numf_replace(v + DIRECT_FACTOR,
        numf_with_long(v[DIRECT_FACTOR], request->order, NUMF_MULTIPLY, working + 32))) goto finish;
    unsigned radius = 48 + 2 * (32u - (unsigned)__builtin_clz(request->order));
    for (unsigned part = 0; part < 2; ++part) {
        __int128 contribution = request->positive_transverse ? peak[part] : maximum(peak[0], peak[1]);
        __int128 error = maximum(contribution - working + radius, tail[part] + 2) + numf_top(v[DIRECT_FACTOR]) + 2;
        numf_t *value = numf_binary(v[DIRECT_SUM_REAL + part], v[DIRECT_FACTOR], NUMF_MULTIPLY, working);
        if (value && !(request->order & 1)) value = numf_scaled_take(value, 0, true);
        if (!value) goto finish;
        __int128 component_error = maximum(error, numf_top(value) - working + 2);
        int accepted = numf_round_absolute(value, component_error, request->precision, rounded + part);
        numf_free(value);
        if (accepted <= 0) { status = accepted; goto finish; }
    }
    status = 1;
finish:
    numf_clear(v, DIRECT_VALUES);
    if (status > 0) { result[0] = rounded[0]; result[1] = rounded[1]; }
    else numf_clear(rounded, 2);
    return fallback ? derivative_parts(request, working, result) : status;
}

/* Reduce to a distance from an integer or half-integer before floating capture. Exact fractions
 * retain every bit, and ordinary dyadics keep their complete stored significand during reduction.
 * Both returned trigonometric components omit the same integer-parity sign, which cancels in cot
 * and squared cosecant. Capturing a value near one-half first would erase a tiny cosine. */
static bool reflection_sincos(const numr_t *source, size_t working, numf_t **sine, numf_t **cosine)
{
    if (numr_kind(source) == NUMR_FLOAT) {
        numf_t *owned = NULL;
        const numf_t *original = numr_float_operand(source, working, &owned);
        bool ok = original && numf_sincos_pi_work(original, working, sine, cosine);
        numf_free(owned);
        return ok;
    }
    number_t borrowed = numr_borrow_number(source), integer = num_round(borrowed);
    if (!num_is_valid(integer)) return false;
    size_t capture = numr_precision(source);
    if (capture < working) capture = working;
    numr_t whole = num_real_borrow(integer);
    numr_t fraction = numr_binary(source, &whole, NUMR_SUBTRACT, capture);
    bool negative = numr_signbit(&fraction);
    bool ok = numr_kind(&fraction) != NUMR_INVALID && (!negative || numr_negate_owned(&fraction));
    number_t magnitude = numr_borrow_number(&fraction);
    number_t scaled = ok ? num_mul_long(magnitude, 4) : (number_t){0};
    bool swapped = num_is_valid(scaled) && num_cmp(scaled, NUM_ONE) > 0;
    numf_t *distance = NULL;
    if (ok && num_is_valid(scaled)) {
        if (swapped) {
            numr_t fourfold = num_real_borrow(scaled);
            number_t two = num_create_from_long(2);
            numr_t divisor = num_real_borrow(two);
            numr_t doubled = num_is_valid(two) ? numr_binary(&fourfold, &divisor, NUMR_DIVIDE, capture) :
                                                (numr_t){0};
            distance = numr_kind(&doubled) == NUMR_INVALID ? NULL : numr_complement_work(&doubled, working);
            if (distance) distance = numf_scaled_take(distance, -1, false);
            numr_destroy(&doubled); num_destroy(&two);
        } else distance = numr_float_copy(&fraction, working);
    }
    numf_t *pair[2] = {0};
    ok = distance && numf_sincos_pi_work(distance, working, pair, pair + 1);
    if (ok && negative) {
        unsigned part = swapped ? 1 : 0;
        pair[part] = numf_scaled_take(pair[part], 0, true);
        ok = pair[part] != NULL;
    }
    if (ok) { *sine = pair[swapped]; *cosine = pair[!swapped]; }
    else numf_clear(pair, 2);
    numf_free(distance); num_destroy(&scaled);
    numr_destroy(&fraction); num_destroy(&integer);
    return ok;
}

/* For u=Re(1-z)>=65, |Im(psi(u+iv))|<=2|v|/u. Higher orders satisfy
 * |psi_m(u+iv)|<=2(m-1)!/u^m and |Im(psi_m(u+iv))|<=2m!|v|/u^(m+1).
 * The real digamma part is below log(|u+iv|)+2. These coarse upper bounds select work only:
 * shorten the positive contribution when the computed reflection term dominates its bound.
 * Its own rounding interior and the unchanged outer radius and two guards still decide acceptance. */
static size_t reflection_base_bits(unsigned order, size_t working, __int128 real_top,
                                    __int128 imaginary_top, const numf_t *const correction[2])
{
    size_t ordinary = working > 108 ? working - 44 : 64;
    if (real_top < 6 || real_top > 1026) return ordinary;
    __int128 lower = real_top - 2, bound[2];
    if (!order) {
        uint64_t logarithmic_bound = (uint64_t)real_top + 4;
        bound[0] = 65u - (unsigned)__builtin_clzll(logarithmic_bound);
        bound[1] = imaginary_top - lower + 2;
    } else {
        static const unsigned magnitude[] = {0, 2, 2, 3}, transverse[] = {0, 2, 3, 5};
        bound[0] = magnitude[order] - (__int128)order * lower;
        bound[1] = transverse[order] + imaginary_top - (__int128)(order + 1) * lower;
    }
    size_t needed = 64;
    for (unsigned part = 0; part < 2; ++part) {
        __int128 top = numf_top(correction[part]);
        size_t bits = ordinary;
        if (top > bound[part] + 2) {
            __int128 budget = (__int128)working + bound[part] - top - 44;
            bits = budget < 64 ? 64 : budget > (__int128)ordinary ? ordinary : (size_t)budget;
        }
        if (bits > needed) needed = bits;
    }
    return needed;
}

/* cot(pi*z) has denominator sin(pi*x)^2+sinh(pi*y)^2, a sum of positive squares.
 * Compute csc(pi*z)^2 independently: forming 1+cot(pi*z)^2 would erase its exponentially
 * small value away from the real axis. The low-order cotangent derivatives then share both
 * work pairs without a long negative recurrence. Independent guarded agreement remains required. */
static int reflected_parts(const polygamma_request_t *request, size_t working, numf_t **rounded)
{
    enum {
        PI_Y, SIN_X, COS_X, SINH_Y, COSH_Y, SQUARE_SIN, SQUARE_SINH, DENOMINATOR,
        COT_REAL, COT_IMAGINARY, SIN_REAL, SIN_IMAGINARY, CSC_REAL, CSC_IMAGINARY,
        CORRECTION_REAL, CORRECTION_IMAGINARY, ONE, ZERO, SCALE, POLYNOMIAL_REAL, POLYNOMIAL_IMAGINARY,
        REFLECTION_VALUES
    };
    size_t guarded = working + 16;
    numf_t *v[REFLECTION_VALUES] = {0}, *base[2] = {0}, *reciprocal[2] = {0};
    numr_t reflected[2] = {0};
    int status = -1;
    numf_t *real = numr_complement_work(request->real, guarded);
    numf_t *imaginary = real ? numr_float_copy(request->imaginary, guarded) : NULL;
    if (!real || !imaginary) goto finish;
    __int128 real_top = numf_top(real), imaginary_top = numf_top(imaginary);
    imaginary = numf_scaled_take(imaginary, 0, true);
    reflected[0] = numr_take_float(&real);
    reflected[1] = numr_take_float(&imaginary);
    if (numr_kind(reflected) == NUMR_INVALID || numr_kind(reflected + 1) == NUMR_INVALID) goto finish;
    const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, guarded);
    v[PI_Y] = pi ? numr_float_copy(request->imaginary, guarded) : NULL;
    if (!v[PI_Y] || !numf_replace(v + PI_Y, numf_binary(v[PI_Y], pi, NUMF_MULTIPLY, guarded)) ||
        !reflection_sincos(request->real, guarded, v + SIN_X, v + COS_X) ||
        !numf_sinhcosh_work(v[PI_Y], guarded, v + SINH_Y, v + COSH_Y)) goto finish;
    v[SQUARE_SIN] = numf_binary(v[SIN_X], v[SIN_X], NUMF_MULTIPLY, guarded);
    v[SQUARE_SINH] = v[SQUARE_SIN] ? numf_binary(v[SINH_Y], v[SINH_Y], NUMF_MULTIPLY, guarded) : NULL;
    v[DENOMINATOR] = v[SQUARE_SINH] ? numf_binary(v[SQUARE_SIN], v[SQUARE_SINH], NUMF_ADD, guarded) : NULL;
    v[COT_REAL] = v[DENOMINATOR] ? numf_binary(v[SIN_X], v[COS_X], NUMF_MULTIPLY, guarded) : NULL;
    v[COT_IMAGINARY] = v[COT_REAL] ? numf_binary(v[SINH_Y], v[COSH_Y], NUMF_MULTIPLY, guarded) : NULL;
    if (!v[COT_IMAGINARY]) goto finish;
    for (unsigned part = 0; part < 2; ++part)
        if (!numf_replace(v + COT_REAL + part,
            numf_binary(v[COT_REAL + part], v[DENOMINATOR], NUMF_DIVIDE, guarded))) goto finish;
    v[COT_IMAGINARY] = numf_scaled_take(v[COT_IMAGINARY], 0, true);
    if (!v[COT_IMAGINARY]) goto finish;
    const numf_t *cotangent[] = {v[COT_REAL], v[COT_IMAGINARY]};
    if (!request->order) {
        v[CORRECTION_REAL] = numf_with_precision(v[COT_REAL], guarded);
        v[CORRECTION_IMAGINARY] = numf_with_precision(v[COT_IMAGINARY], guarded);
    } else {
        v[SIN_REAL] = numf_binary(v[SIN_X], v[COSH_Y], NUMF_MULTIPLY, guarded);
        v[SIN_IMAGINARY] = v[SIN_REAL] ? numf_binary(v[COS_X], v[SINH_Y], NUMF_MULTIPLY, guarded) : NULL;
        v[ONE] = v[SIN_IMAGINARY] ? numf_small(1, guarded) : NULL;
        v[ZERO] = v[ONE] ? numf_small(0, guarded) : NULL;
        const numf_t *sine[] = {v[SIN_REAL], v[SIN_IMAGINARY]}, *unit[] = {v[ONE], v[ZERO]};
        if (!v[ZERO] || !numc_quotient_work_parts(unit, sine, guarded, reciprocal)) goto finish;
        const numf_t *inverse[] = {reciprocal[0], reciprocal[1]};
        if (!numc_product_work_parts(inverse, inverse, guarded, v + CSC_REAL)) goto finish;
        const numf_t *cosecant[] = {v[CSC_REAL], v[CSC_IMAGINARY]};
        if (request->order == 1) {
            v[CORRECTION_REAL] = numf_with_precision(v[CSC_REAL], guarded);
            v[CORRECTION_IMAGINARY] = numf_with_precision(v[CSC_IMAGINARY], guarded);
        } else if (request->order == 2) {
            if (!numc_product_work_parts(cotangent, cosecant, guarded, v + CORRECTION_REAL)) goto finish;
        } else {
            if (!numc_product_work_parts(cotangent, cotangent, guarded, v + POLYNOMIAL_REAL)) goto finish;
            for (unsigned part = 0; part < 2; ++part)
                if (!numf_replace(v + POLYNOMIAL_REAL + part,
                    numf_with_long(v[POLYNOMIAL_REAL + part], 3, NUMF_MULTIPLY, guarded))) goto finish;
            if (!numf_replace(v + POLYNOMIAL_REAL,
                numf_with_long(v[POLYNOMIAL_REAL], 1, NUMF_ADD, guarded))) goto finish;
            const numf_t *polynomial[] = {v[POLYNOMIAL_REAL], v[POLYNOMIAL_IMAGINARY]};
            if (!numc_product_work_parts(polynomial, cosecant, guarded, v + CORRECTION_REAL)) goto finish;
        }
    }
    if (!v[CORRECTION_REAL] || !v[CORRECTION_IMAGINARY]) goto finish;
    /* Keep the polynomial's non-cancelling norm, not just its possibly tiny final coordinates.
     * |csc(pi*z)^2|=1/D and |cot(pi*z)|<2^(max(component exponents)+1). These positive
     * bounds retain the work radius when 1+3*cot^2 or one Cartesian product nearly vanishes. */
    __int128 cotangent_top = maximum(numf_top(v[COT_REAL]), numf_top(v[COT_IMAGINARY])) + 1;
    __int128 cosecant_top = 2 - numf_top(v[DENOMINATOR]);
    __int128 polynomial_top[] = {cotangent_top, cosecant_top, cotangent_top + cosecant_top + 1,
        maximum(0, 2 * cotangent_top + 2) + cosecant_top + 1};
    bool phase_axis = numf_is_zero(v[SIN_X]) || numf_is_zero(v[COS_X]);
    v[SCALE] = numf_integer_power_work(pi, request->order + 1, guarded);
    if (v[SCALE] && request->order > 1) v[SCALE] = numf_scaled_take(v[SCALE], 1, false);
    if (!v[SCALE]) goto finish;
    __int128 correction_peak = polynomial_top[request->order] + numf_top(v[SCALE]);
    for (unsigned part = 0; part < 2; ++part) {
        if (!numf_replace(v + CORRECTION_REAL + part,
            numf_binary(v[CORRECTION_REAL + part], v[SCALE], NUMF_MULTIPLY, working))) goto finish;
    }
    const numf_t *correction[] = {v[CORRECTION_REAL], v[CORRECTION_IMAGINARY]};
    size_t base_bits = reflection_base_bits(request->order, working, real_top, imaginary_top, correction);
    polygamma_request_t positive = {.real = reflected, .imaginary = reflected + 1, .order = request->order,
        .precision = base_bits, .coarse_real = 1 - request->coarse_real};
    status = derivative_parts(&positive, base_bits + 80, base);
    if (status < 1) goto finish;
    status = -1;
    for (unsigned part = 0; part < 2; ++part) {
        __int128 peak = maximum(numf_top(base[part]), numf_top(v[CORRECTION_REAL + part]));
        bool structural_zero = phase_axis && part == (request->order & 1);
        if (!structural_zero) peak = maximum(peak, correction_peak);
        numf_t *value = request->order & 1 ?
            numf_binary(v[CORRECTION_REAL + part], base[part], NUMF_SUBTRACT, working) :
            numf_binary(base[part], v[CORRECTION_REAL + part], NUMF_SUBTRACT, working);
        if (!value) goto finish;
        int interior = numf_round_absolute(value, peak - working + 48, request->precision, rounded + part);
        numf_free(value);
        if (interior <= 0) { status = interior; goto finish; }
    }
    status = 1;
finish:
    numf_free(real); numf_free(imaginary);
    numr_destroy(reflected); numr_destroy(reflected + 1);
    numf_clear(base, 2); numf_clear(reciprocal, 2); numf_clear(v, REFLECTION_VALUES);
    if (status < 1) numf_clear(rounded, 2);
    return status;
}

static void *derivative_workspace(void *context)
{
    polygamma_request_t *request = context;
    numf_t *owned[2] = {0};
    const numf_t *real = numr_float_operand(request->real, 64, owned);
    const numf_t *imaginary = real ? numr_float_operand(request->imaginary, 64, owned + 1) : NULL;
    if (!imaginary) { numf_clear(owned, 2); return NULL; }
    request->coarse_real = numf_to_double(real);
    uint64_t power = (uint64_t)request->order + 1;
    unsigned phase_bits = 64u - (unsigned)__builtin_clzll(power);
    unsigned largest_phase_bits = phase_bits + 1 > 18 ? phase_bits + 1 : 18;
    request->positive_transverse = request->order > 16 && !numf_signbit(real) && !numf_is_zero(real) &&
                                  numf_top(real) - numf_top(imaginary) >= largest_phase_bits + 8;
    unsigned direct_budget = request->positive_transverse && numf_top(real) <= 0 ? 12 : 4;
    bool direct_order = request->order > 16 && (uint64_t)request->order * direct_budget >= request->precision + 128 &&
                        fabs(request->coarse_real) <= 8 && fabs(numf_to_double(imaginary)) <= 8;
    bool reflection = request->order <= 3 && request->coarse_real <= -64 &&
                      fabs(numf_to_double(imaginary)) < 32;
    static int (*const evaluations[])(const polygamma_request_t *, size_t, numf_t **) = {
        derivative_parts, direct_order_parts, reflected_parts
    };
    /* Separate source coordinates can produce a still smaller logarithmic phase. Leave more
     * room for its common absolute radius instead of paying for a failed short first attempt.
     * These probes select work only; every numerical offset still recaptures its original. */
    size_t initial = reflection ? 64 : numf_top(real) - numf_top(imaginary) > 12 ? 96 : 80;
    numf_clear(owned, 2);
    numf_t *previous[2] = {0};
    numc_t *answer = NULL;
    for (size_t extra = initial; extra <= 16384 && request->precision <= 63840 - extra; extra *= 2) {
        numf_t *rounded[2] = {0};
        int status = evaluations[reflection ? 2 : direct_order](request, request->precision + extra, rounded);
        if (status < 0) break;
        bool accepted = status == 2 || (status == 1 && numf_same_rounding(previous[0], rounded[0]) &&
                                                       numf_same_rounding(previous[1], rounded[1]));
        numf_clear(previous, 2);
        if (accepted) {
            answer = numc_capture_floats(rounded[0], rounded[1]);
            numf_clear(rounded, 2);
            break;
        }
        previous[0] = rounded[0]; previous[1] = rounded[1];
        errno = ERANGE;
    }
    numf_clear(previous, 2);
    return answer;
}

/* The facade routes real containers through their established real kernels before selecting this entry. */
numc_t *numc_polygamma(const numc_t *source, unsigned order, size_t precision)
{
    if (!source || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    if (precision > 63648) { errno = ERANGE; return NULL; }
    const numr_t *real = numc_component(source, NUMC_REAL), *imaginary = numc_component(source, NUMC_IMAGINARY);
    if (numr_is_zero(imaginary)) { errno = EDOM; return NULL; }
    polygamma_request_t request = {.real = real, .imaginary = imaginary, .order = order, .precision = precision};
    return numf_workspace_run(derivative_workspace, &request);
}
