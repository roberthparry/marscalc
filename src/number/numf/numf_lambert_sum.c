/**
 * @file numf_lambert_sum.c
 * @brief Enclosed qfloat Lambert sections for bounded ordinary real original sources.
 *
 * Native double-double arithmetic avoids constructing a multiprecision owner at every recurrence
 * step. Exact Eulerian coefficients are shared with wider Cartesian work. Positive polynomial
 * majorants cover arithmetic cancellation, and a distinct positive geometric remainder bounds
 * omitted terms. Acceptance requires identical final enclosure roundings; unsupported or ambiguous
 * cases retain the owning controller's wider original-source evaluation. No external engine supplies
 * digits, and no process precision, source or host rounding mode changes.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_LAMBERT_SUM_INTERNAL_ACCESS
#include "number_lambert_sum.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

/* A bounded binary base replaces an entire logarithm with its growing ln(2) identity. The reduced
 * sinh/cosh pair exposes the same explicit error allowance used by scalar certified consumers. */
int numf_lambert_binary_power_work(const numf_t *base, const numf_t *coordinate, size_t working, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(base, &view)) return -1;
    double point = numf_to_double(coordinate);
    if (working < 128 || working > 15840 || view.negative || view.count != 1 || view.words[0] != 1 ||
        view.scale < -9 || view.scale > -1 || !(point >= .015625 && point <= 32)) return 0;
    size_t precision = working + 32;
    const numf_t *ln2 = numf_constant_borrow(NUMF_CONST_LN2, working + 64);
    numf_t *logarithm = ln2 ? numf_with_long(ln2, (long)view.scale, NUMF_MULTIPLY, precision) : NULL;
    numf_t *product = logarithm ? numf_binary(logarithm, coordinate, NUMF_MULTIPLY, precision) : NULL;
    __int128 top = product ? numf_top(product) : INT64_MIN;
    unsigned halves = top >= -1 ? (unsigned)(top + 2) : 0;
    numf_t *reduced = product ? numf_scaled(product, -(int64_t)halves, false, precision) : NULL;
    numf_t *sine = NULL, *cosine = NULL, *value = NULL;
    int status = -1;
    if (!reduced) goto finish;
    if (!numf_series_pair(reduced, precision, true, &sine, &cosine)) goto finish;
    unsigned radius = numf_pair_error_bits(numf_top(reduced), numf_top(cosine), true, precision);
    /* Pairing needs at most28 allowance bits, cancellation in sinh+cosh at most two,
     * and binary reconstruction at most ten. Thirty-two wider work bits leave fewer
     * than2^10 final relative working ulps, inside the advertised2^12 bound. */
    if (!radius || radius > 28 || halves > 10) { status = 0; goto finish; }
    value = numf_binary(sine, cosine, NUMF_ADD, precision);
    for (unsigned j = 0; value && j < halves; ++j)
        if (!numf_replace(&value, numf_binary(value, value, NUMF_MULTIPLY, precision))) break;
    if (value) {
        numf_t *rounded = numf_with_precision(value, working);
        if (rounded) { *result = rounded; status = 1; }
    }
finish:
    numf_free(logarithm); numf_free(product); numf_free(reduced);
    numf_free(sine); numf_free(cosine); numf_free(value);
    return status;
}

static qfloat_t power(qfloat_t base, unsigned exponent)
{
    qfloat_t result = {1, 0};
    while (exponent) {
        if (exponent & 1u) result = qf_mul(result, base);
        exponent >>= 1;
        if (exponent) base = qf_mul(base, base);
    }
    return result;
}

/* The rounded high part is integral below2^118; subtract it in signed128 arithmetic before
 * rounding the residual. The resulting pair has the ordinary106-bit capture error. */
static qfloat_t coefficient(unsigned __int128 value)
{
    double high = (double)value;
    return (qfloat_t){high, (double)((__int128)value - (__int128)high)};
}

/* A binary logarithm is an exact integer multiple of the growing ln(2) identity. Forming
 * its bounded exponent on the106-bit grid contributes below2^-92 relative power error;
 * the shared126-grid exponential retains its independent2^-121 arithmetic allowance. */
static int binary_initial_power(const numf_t *base, const numf_t *shift, qfloat_t *result)
{
    numf_view_t view;
    if (!numf_borrow(base, &view)) return -1;
    if (view.negative || view.count != 1 || view.words[0] != 1 || view.scale < -9 || view.scale > -1) return 0;
    const numf_t *ln2 = numf_constant_borrow(NUMF_CONST_LN2, 128);
    if (!ln2) return -1;
    qfloat_t exponent = qf_mul(numf_to_qfloat(ln2), numf_to_qfloat(shift));
    if (view.scale == -1) exponent = (qfloat_t){-exponent.hi, -exponent.lo};
    else exponent = qf_mul(exponent, (qfloat_t){(double)view.scale, 0});
    numf_t *argument = numf_from_qfloat(exponent, 128), *value = NULL;
    uint64_t words[2];
    int64_t scale;
    int status = argument ? numf_exponential_pair_value_work(argument, false, words, &scale) : -1;
    if (status > 0) {
        value = numf_from_words(words, words[1] ? 2 : words[0] != 0, scale, false, 128);
        if (value) *result = numf_to_qfloat(value);
        else status = -1;
    }
    numf_free(argument); numf_free(value);
    return status;
}

/* Short log has absolute error below2^-118 here. Multiplication by z<=32 and the independently
 * enclosed126-grid exponential leave relative initial-power error below2^-110 before qfloat capture. */
static int initial_power(const numf_t *base, const numf_t *shift, qfloat_t q, int coordinate, qfloat_t *result)
{
    if (coordinate != INT_MIN) {
        *result = power(q, (unsigned)coordinate);
        return 1;
    }
    numf_view_t original;
    if (q.hi > 0 && numf_borrow(shift, &original) && original.count == 1 && original.scale == -1 &&
        !original.negative && original.words[0] <= 65) {
        /* A binary64 root seed and its exact double-double residual give one Newton correction.
         * Its squared seed error and final pair rounding stay below2^-100 relative error. */
        double root = sqrt(q.hi);
        qfloat_t trial = {root, 0}, residual = qf_sub(q, qf_mul(trial, trial));
        qfloat_t corrected = qf_add(trial, (qfloat_t){(residual.hi + residual.lo) / (2 * root), 0});
        *result = qf_mul(corrected, power(q, (unsigned)(original.words[0] >> 1)));
        return 1;
    }
    int binary = binary_initial_power(base, shift, result);
    if (binary) return binary;
    numf_t *logarithm = NULL, *product = NULL, *value = NULL;
    __int128 radius;
    int status = numf_log_short_value_work(base, &logarithm, &radius);
    if (status > 0 && radius <= -118) {
        product = numf_binary(logarithm, shift, NUMF_MULTIPLY, 160);
        uint64_t words[2];
        int64_t scale;
        status = product ? numf_exponential_pair_value_work(product, false, words, &scale) : -1;
        if (status > 0) {
            value = numf_from_words(words, words[1] ? 2 : words[0] != 0, scale, false, 128);
            if (value) *result = numf_to_qfloat(value);
            else status = -1;
        }
    } else if (status > 0) status = 0;
    numf_free(logarithm); numf_free(product); numf_free(value);
    return status;
}

/* The positive Eulerian polynomial at |w| bounds every numerator operation even when the
 * signed polynomial cancels. Fourteen spare binary64 bits cover its short bound calculation. */
static double rational_majorant(qfloat_t w, qfloat_t denominator, const qfloat_t *row, unsigned degree)
{
    double magnitude = fabs(w.hi) * (1 + 0x1p-48);
    double distance = fabs(denominator.hi) * (1 - 0x1p-48);
    if (!(distance >= .125) || !(magnitude <= 16)) return INFINITY;
    double numerator = 1;
    if (degree > 1) {
        numerator = row[degree - 1].hi;
        for (unsigned j = degree - 1; j; --j) numerator = numerator * magnitude + row[j - 1].hi;
    }
    return 2 * magnitude * numerator / pow(distance, degree + 1);
}

static qfloat_t rational_polylog(qfloat_t w, qfloat_t denominator, const qfloat_t *row, unsigned degree)
{
    if (!degree) return qf_div(w, denominator);
    if (degree == 1) return qf_div(w, qf_mul(denominator, denominator));
    qfloat_t numerator = row[degree - 1];
    for (unsigned j = degree - 1; j; --j) numerator = qf_add(qf_mul(numerator, w), row[j - 1]);
    return qf_div(qf_mul(w, numerator), power(denominator, degree + 1));
}

/* For |w|<=13/16, decreasing positive denominators bound the omitted tail by the last
 * term's magnitude times |w|/(1-|w|). The stop leaves less than2^-98 of the positive
 * majorant; at most512 ordinary qfloat terms stay inside the final arithmetic allowance. */
static int positive_polylog(qfloat_t w, unsigned order, qfloat_t *result)
{
    double magnitude = fabs(w.hi) * (1 + 0x1p-48);
    if (!(magnitude <= .8125)) return 0;
    if (order == 1) {
        numf_t *gap = numf_from_qfloat(qf_sub(QF_ONE, w), 128), *logarithm = NULL;
        __int128 radius;
        int status = gap ? numf_log_short_value_work(gap, &logarithm, &radius) : -1;
        if (status > 0 && radius <= -118) {
            qfloat_t value = numf_to_qfloat(logarithm);
            *result = (qfloat_t){-value.hi, -value.lo};
        } else if (status > 0) status = 0;
        numf_free(gap); numf_free(logarithm);
        return status;
    }
    qfloat_t sum = w, factor = w;
    for (unsigned k = 2; k <= 512; ++k) {
        if (!number_work_step("Lambert polylogarithm terms")) return -1;
        factor = qf_mul(factor, w);
        qfloat_t denominator = power((qfloat_t){k, 0}, order);
        qfloat_t term = qf_div(factor, denominator);
        sum = qf_add(sum, term);
        if (fabs(term.hi) < magnitude * 0x1p-100) {
            *result = sum;
            return 1;
        }
    }
    return 0;
}

/* For positive original arguments, interchange the two absolutely convergent sums:
 * S=sum_k u^k/k^s*(1-q^(k*N))/(1-q^k). The geometric factor decreases with k.
 * Before k>=2*d,2^d bounds the coefficient ratio; afterwards1+2*d/k suffices.
 * A separate positive ratio tail bounds the omitted sum. At most2048 qfloat updates,
 * guarded initial powers and separated denominators retain2^-70 relative accuracy. */
static int transposed_section(qfloat_t u, qfloat_t q, unsigned degree, int order, size_t count,
                                size_t precision, numf_t **result)
{
    double upper = u.hi * (1 + 0x1p-48);
    if (!(upper > 0 && upper <= .8125 && q.hi > 0 && q.hi <= .625)) return 0;
    qfloat_t variable = u, base = q, sum = {0};
    for (unsigned k = 1; k <= 2048; ++k) {
        if (!number_work_step("Lambert transposed terms")) return -1;
        qfloat_t coefficient = power((qfloat_t){k, 0}, order < 0 ? degree : (unsigned)order);
        qfloat_t term = order < 0 ? qf_mul(variable, coefficient) : qf_div(variable, coefficient);
        term = qf_div(term, qf_sub(QF_ONE, base));
        if (count != SIZE_MAX && count < 256)
            term = qf_mul(term, qf_sub(QF_ONE, power(base, (unsigned)count)));
        /* For q<=5/8,N>=256 the removed finite factor is below2^-173.
         * Likewise, discarding q^k below2^-120 changes the positive sum by less
         * than2^-119 relative. Both fit the final2^-70 arithmetic allowance. */
        sum = qf_add(sum, term);
        if (!isfinite(sum.hi)) return 0;
        double ratio = k < 2 * degree ? ldexp(upper, (int)degree) : upper * (1 + 2.0 * degree / k);
        if (ratio < .95 && 4 * fabs(term.hi) * ratio / (1 - ratio) < sum.hi * 0x1p-90)
            return numf_round_qfloat_interval(sum, 70, precision, result);
        variable = qf_mul(variable, u);
        base = base.hi < 0x1p-120 ? QF_ZERO : qf_mul(base, q);
    }
    return 0;
}

/* With normal intermediates, basic qfloat operations contribute fewer than2^-100 relative ulps
 * of their positive arithmetic majorants. There are at most2048 updates, powers through64 and
 * rational degrees through32. |w|<=16 and |1-w|>=1/8 bound argument propagation by2^13;
 * ordinary source errors are below2^-100, while the binary-logarithm path retains2^-92.
 * That initial error is shared by the subsequent powers rather than added once per step;
 * separated argument conditioning and all recurrence errors fit the2^-70 positive-majorant allowance. The tail
 * contributes less than2^-90 of that majorant. Endpoint conversion widens this allowance again. */
int numf_lambert_sum_short(const numr_t *const sources[3], unsigned weight, int order, size_t count,
                            int coordinate, size_t precision, numf_t **result)
{
    if (precision > 53 || fegetround() != FE_TONEAREST || FLT_EVAL_METHOD != 0 ||
        !count || (coordinate < 0 && coordinate != INT_MIN)) return 0;
    for (unsigned k = 0; k < 3; ++k) if (numr_is_named(sources[k])) return 0;
    numf_t *owned[3] = {0};
    const numf_t *input[3];
    qfloat_t values[3];
    int status = -1;
    for (unsigned k = 0; k < 3; ++k) {
        input[k] = numr_float_operand(sources[k], 160, owned + k);
        if (!input[k]) goto finish;
        values[k] = numf_to_qfloat(input[k]);
    }
    double a = values[0].hi, q = values[1].hi, z = values[2].hi, base = fabs(q);
    status = 0;
    if (!(a >= 1.0 / 512 && a <= 1 && base >= 1.0 / 512 && base <= 2 && z >= 0 && z <= 32) ||
        (weight && !numr_is_zero(sources[2]) && z < .0625) ||
        (coordinate != INT_MIN && coordinate > 32) || (q < 0 && coordinate == INT_MIN) ||
        (base > .625 && (count > 64 || coordinate == INT_MIN))) goto finish;
    qfloat_t initial;
    status = initial_power(input[1], input[2], values[1], coordinate, &initial);
    if (status <= 0) goto finish;
    qfloat_t w = qf_mul(values[0], initial), sum = {0};
    unsigned degree = order < 0 ? (unsigned)-order : 0;
    if (!weight && count > 8 && q > 0 && base <= .625) {
        status = transposed_section(w, values[1], degree, order, count, precision, result);
        if (status) goto finish;
    }
    unsigned __int128 integers[32];
    qfloat_t row[32];
    num_lambert_coefficients(degree, integers);
    for (unsigned j = 0; j < (degree ? degree : 1); ++j) row[j] = coefficient(integers[j]);
    double bound = 0, factorial_log = 0;
    for (unsigned j = 2; j <= degree; ++j) factorial_log += log2(j);
    bool done = false;
    status = 0;
    for (size_t n = 0; n < count && n < 2048; ++n) {
        if (!number_work_step("Lambert terms")) { status = -1; goto finish; }
        if (!isfinite(w.hi) || fabs(w.hi) < 0x1p-900 || fabs(w.hi) > 16) goto finish;
        qfloat_t denominator = qf_sub(QF_ONE, w);
        double magnitude = fabs(w.hi) * (1 + 0x1p-48);
        double majorant = order > 0 ? magnitude <= .8125 ? 2 * magnitude / (1 - magnitude) : INFINITY :
            rational_majorant(w, denominator, row, degree);
        if (!isfinite(majorant)) goto finish;
        qfloat_t location = qf_add(values[2], (qfloat_t){(double)n, 0});
        qfloat_t polynomial = power(location, weight);
        qfloat_t li;
        if (order > 0) {
            int attempt = positive_polylog(w, (unsigned)order, &li);
            if (attempt <= 0) { status = attempt; goto finish; }
        } else li = rational_polylog(w, denominator, row, degree);
        qfloat_t term = qf_mul(polynomial, li);
        sum = qf_add(sum, term);
        bound += 2 * fabs(polynomial.hi) * majorant;
        if (!isfinite(bound) || !isfinite(sum.hi)) goto finish;
        if (n + 1 == count || ((n & 7u) == 7u && base <= .625 && num_lambert_short_tail(fabs(w.hi) * (1 + 0x1p-48),
            base * (1 + 0x1p-48), z, weight, degree, n, bound, factorial_log))) {
            done = true;
            break;
        }
        w = qf_mul(w, values[1]);
    }
    if (done && sum.hi && bound > 0) {
        int leading, envelope;
        frexp(fabs(sum.hi), &leading); frexp(bound, &envelope);
        int accurate = leading - envelope + 67;
        if (accurate >= 2)
            status = numf_round_qfloat_interval(sum, accurate > 100 ? 100 : (unsigned)accurate, precision, result);
    }
finish:
    numf_clear(owned, 3);
    return status;
}
