/**
 * @file numf_gamma_inc_short.c
 * @brief Enclosed short incomplete-Gamma work over exact ordinary binary64 inputs.
 *
 * Positive defining terms or adjacent positive Stieltjes convergents occupy allocation-free qfloat
 * registers. Shared native fixed-grid logarithm, log-Gamma and exponential kernels supply prefactors.
 * A conservative absolute enclosure includes recurrence, source, grid and complement errors before
 * final rounding. Unsupported inputs, host modes or ambiguous endpoints retain original-source work.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

static qfloat_t scaled_pair(qfloat_t value, int scale)
{
    return (qfloat_t){ldexp(value.hi, scale), ldexp(value.lo, scale)};
}

/* Four exact32-bit chunks retain106 bits without converting an unsigned64-bit integer inexactly. */
static qfloat_t pair_value(const uint64_t words[2], int64_t scale)
{
    qfloat_t result = {0};
    for (unsigned chunk = 4; chunk;) {
        unsigned index = --chunk;
        uint32_t part = (uint32_t)(words[index / 2] >> (32 * (index & 1)));
        result = qf_add(scaled_pair(result, 32), (qfloat_t){part, 0});
    }
    return scaled_pair(result, (int)scale);
}

/* Positive terms and a>=1/16 bound input sensitivity. After n+1>2*x, the remainder is
 * at most twice the next term. The fourfold test leaves slack for the106-bit recurrence. */
static bool series(double shape, double coordinate, qfloat_t *result)
{
    qfloat_t a = {shape, 0}, x = {coordinate, 0};
    qfloat_t term = qf_div(QF_ONE, a), sum = term;
    for (unsigned index = 1; index <= 512; ++index) {
        qfloat_t denominator = qf_add(a, (qfloat_t){index, 0});
        term = qf_div(qf_mul(term, x), denominator);
        sum = qf_add(sum, term);
        if (index + 1 > 2 * coordinate &&
            4 * term.hi * coordinate / (index + 1) < sum.hi * 0x1p-94) {
            *result = sum;
            return isfinite(sum.hi);
        }
    }
    return false;
}

/* For0<a<=1 the S-fraction has positive coefficients1-a,1,2-a,2,... and denominators
 * 1,x,1,x,... . Adjacent convergents bracket Gamma(a,x)/(x^a*exp(-x)). Rescaling every
 * continuant by the same exact binary power preserves that bracket and avoids overflow. */
static bool fraction(double shape, double coordinate, qfloat_t *result)
{
    qfloat_t previous_a = QF_ONE, a = {coordinate, 0};
    qfloat_t previous_b = {0}, b = QF_ONE, previous = qf_div(b, a);
    for (unsigned index = 1; index <= 512; ++index) {
        unsigned order = (index + 1) / 2;
        qfloat_t coefficient = index & 1 ? qf_sub((qfloat_t){order, 0}, (qfloat_t){shape, 0}) :
                                                       (qfloat_t){order, 0};
        double denominator = index & 1 ? 1 : coordinate;
        qfloat_t next_a = qf_add(qf_mul(a, (qfloat_t){denominator, 0}), qf_mul(previous_a, coefficient));
        qfloat_t next_b = qf_add(qf_mul(b, (qfloat_t){denominator, 0}), qf_mul(previous_b, coefficient));
        qfloat_t current = qf_div(next_b, next_a);
        qfloat_t gap = qf_sub(current, previous);
        if (index >= 4 && fabs(gap.hi) < fabs(current.hi) * 0x1p-96) {
            *result = current;
            return isfinite(current.hi) && current.hi > 0;
        }
        previous_a = a;
        previous_b = b;
        a = next_a;
        b = next_b;
        previous = current;
        if (a.hi > 0x1p400 || b.hi > 0x1p400) {
            previous_a = scaled_pair(previous_a, -400);
            previous_b = scaled_pair(previous_b, -400);
            a = scaled_pair(a, -400);
            b = scaled_pair(b, -400);
        }
    }
    return false;
}

/* |x|<=1 bounds the alternating exponential cancellation, and the error-function series has
 * sum>=0.7. One exact-residual Newton step refines the binary64 root to the double-double budget.
 * The native106-bit constant and at most64 iterations fit the same conservative2^-84 radius. */
/* On |x|<=1 the degree24 exponential remainder is below2^-83 relative to x. The sums
 * of |1/n!| and n*|1/n!| bound all weighted Horner/constant errors by fewer than32 native
 *64-bit units, including final multiplication and subtraction. A64-unit enclosure leaves slack
 * for the two endpoint constructions. Equal binary64 endpoints certify the stored result. */
static int unit_native(double coordinate, numf_gamma_inc_kind_t kind, numf_t **result)
{
    if (LDBL_MANT_DIG < 64 || FLT_EVAL_METHOD != 0)
        return 0;
    static const long double coefficients[24] = {
+        1.0L / 1.0L, -1.0L / 2.0L, 1.0L / 6.0L,
        -1.0L / 24.0L, 1.0L / 120.0L, -1.0L / 720.0L,
        1.0L / 5040.0L, -1.0L / 40320.0L, 1.0L / 362880.0L,
        -1.0L / 3628800.0L, 1.0L / 39916800.0L, -1.0L / 479001600.0L,
        1.0L / 6227020800.0L, -1.0L / 87178291200.0L, 1.0L / 1307674368000.0L,
        -1.0L / 20922789888000.0L, 1.0L / 355687428096000.0L, -1.0L / 6402373705728000.0L,
        1.0L / 121645100408832000.0L, -1.0L / 2432902008176640000.0L, 1.0L / 51090942171709440000.0L,
        -1.0L / 1124000727777607680000.0L, 1.0L / 25852016738884976640000.0L, -1.0L / 620448401733239439360000.0L
    };
    long double x = coordinate, polynomial = coefficients[23];
    for (unsigned index = 23; index;)
        polynomial = coefficients[--index] + x * polynomial;
    long double value = x * polynomial;
    long double radius = fabsl(value) * 0x1p-58L;
    if (kind & 1) {
        value = 1 - value;
        radius += fabsl(value) * 0x1p-61L;
    }
    double lower = (double)(value - radius), upper = (double)(value + radius);
    if (lower != upper)
        return 0;
    *result = numf_capture_native_rounded(lower, 53);
    return *result ? 1 : -1;
}

static int small_identity(double coordinate, bool half_shape, numf_gamma_inc_kind_t kind,
                            size_t precision, numf_t **result)
{
    if (!half_shape && precision == 53) {
        int status = unit_native(coordinate, kind, result);
        if (status)
            return status;
    }
    qfloat_t term = half_shape ? QF_ONE : (qfloat_t){coordinate, 0}, sum = term;
    bool converged = false;
    for (unsigned index = half_shape ? 1 : 2; index <= 64; ++index) {
        term = qf_div(qf_mul(term, (qfloat_t){-coordinate, 0}), (qfloat_t){index, 0});
        qfloat_t contribution = half_shape ? qf_div(term, (qfloat_t){2 * index + 1, 0}) : term;
        sum = qf_add(sum, contribution);
        if (fabs(contribution.hi) < fabs(sum.hi) * 0x1p-94) {
            converged = true;
            break;
        }
    }
    if (!converged)
        return 0;
    numf_t *owned_coefficient = NULL, *approximation = NULL;
    qfloat_t complete = QF_ONE;
    if (half_shape) {
        qfloat_t root = {sqrt(coordinate), 0};
        root = qf_mul(qf_add(root, qf_div((qfloat_t){coordinate, 0}, root)), QF_HALF);
        sum = qf_mul(sum, root);
        bool regularised = kind >= NUMF_GAMMA_INC_P;
        numf_constant_t identity = regularised ? NUMF_CONST_2_SQRTPI : NUMF_CONST_SQRT_PI;
        if (regularised || (kind & 1)) {
            const numf_t *constant = numf_constant_borrow(identity, 106);
            owned_coefficient = constant ? numf_with_precision(constant, 106) : NULL;
            numf_view_t view;
            if (!owned_coefficient || !numf_borrow(owned_coefficient, &view)) {
                numf_free(owned_coefficient);
                return -1;
            }
            uint64_t words[2] = {view.words[0], view.count > 1 ? view.words[1] : 0};
            qfloat_t coefficient = pair_value(words, view.scale);
            if (regularised)
                sum = qf_mul(sum, coefficient);
            else
                complete = coefficient;
        }
        if (!regularised)
            sum = scaled_pair(sum, 1);
    }
    int exponent;
    frexp(fabs(sum.hi), &exponent);
    __int128 error = exponent - 84;
    if (kind & 1) {
        int complete_exponent;
        frexp(fabs(complete.hi), &complete_exponent);
        if (complete_exponent - 84 > error)
            error = complete_exponent - 84;
        ++error;
        sum = qf_sub(complete, sum);
    }
    approximation = numf_from_qfloat(sum, 128);
    int status = approximation ? numf_round_absolute(approximation, error + 2, precision, result) : -1;
    numf_free(approximation);
    numf_free(owned_coefficient);
    return status;
}

/* At most512 positive recurrence steps contribute fewer than2^14 conservative106-bit
 * arithmetic units. Bounded shape, coordinate and normal magnitudes leave a wider2^-84 relative
 * radius, also containing grid,106-bit capture and the2^-94 truncation allowance. A complement
 * adds the complete-Gamma radius absolutely; no cancellation is hidden in a relative result error. */
int numf_gamma_inc_short(const numr_t *shape, const numr_t *coordinate,
                           int twice_shape, numf_gamma_inc_kind_t kind, size_t precision, numf_t **result)
{
    if (!shape || !coordinate || !result || (unsigned)kind >= NUMF_GAMMA_INC_COUNT) {
        errno = EINVAL;
        return -1;
    }
    if (precision > 53 || fegetround() != FE_TONEAREST)
        return 0;
    const numf_t *a = numr_ordinary_float_borrow(shape), *x = numr_ordinary_float_borrow(coordinate);
    numf_view_t av, xv;
    if (!x)
        return 0;
    if (!numf_borrow(x, &xv))
        return -1;
    if (twice_shape == 2 && xv.qfloat && xv.precision <= 53 && xv.count == 1 &&
        numf_top(x) >= -32 && numf_top(x) <= 1) {
        double value = numf_trial_value(&xv);
        if (fabs(value) <= 1)
            return small_identity(value, false, kind, precision, result);
    }
    if (!a)
        return 0;
    if (!numf_borrow(a, &av))
        return -1;
    if (!av.qfloat || !xv.qfloat || av.precision > 53 || xv.precision > 53 ||
        !av.count || !xv.count || av.negative || xv.negative || av.count != 1 || xv.count != 1 ||
        numf_top(a) < -4 || numf_top(a) > 5 || numf_top(x) < -32 || numf_top(x) > 8)
        return 0;
    double first = numf_trial_value(&av), second = numf_trial_value(&xv);
    if (first < .0625 || first > 16 || second > 128)
        return 0;
    if (first == .5 && second <= 1)
        return small_identity(second, true, kind, precision, result);
    bool upper = second > first + 1;
    if (upper && first > 1)
        return 0;
    qfloat_t sum;
    if (!(upper ? fraction(first, second, &sum) : series(first, second, &sum)))
        return 0;
    numf_t *logarithm = NULL, *exponent = NULL, *log_gamma = NULL, *approximation = NULL;
    numf_t *answer = NULL, *half_coefficient = NULL;
    __int128 logarithm_error = 0, gamma_error = 0;
    int status = numf_log_wide_value_work(x, &logarithm, &logarithm_error);
    if (status <= 0)
        goto finish;
    exponent = numf_binary(a, logarithm, NUMF_MULTIPLY, 192);
    if (!exponent || !numf_replace(&exponent, numf_binary(exponent, x, NUMF_SUBTRACT, 192))) {
        status = -1;
        goto finish;
    }
    bool complement = ((kind & 1) != 0) != upper;
    bool regularised = kind >= NUMF_GAMMA_INC_P;
    bool half_shape = first == .5;
    qfloat_t half_gamma = {0};
    if (half_shape && (regularised || complement)) {
        const numf_t *coefficient = numf_constant_borrow(NUMF_CONST_SQRT_PI, 106);
        half_coefficient = coefficient ? numf_with_precision(coefficient, 106) : NULL;
        numf_view_t view;
        if (!half_coefficient || !numf_borrow(half_coefficient, &view) || view.count > 2) {
            status = -1;
            goto finish;
        }
        uint64_t words[2] = {view.words[0], view.count > 1 ? view.words[1] : 0};
        half_gamma = pair_value(words, view.scale);
    }
    if ((regularised || complement) && !half_shape) {
        bool negative = false;
        log_gamma = numf_lgamma_value_work(a, 160, &negative, &gamma_error);
        if (!log_gamma) {
            status = -1;
            goto finish;
        }
        if (negative || gamma_error >= -96) {
            status = 0;
            goto finish;
        }
        if (regularised && !numf_replace(&exponent,
                numf_binary(exponent, log_gamma, NUMF_SUBTRACT, 192))) {
            status = -1;
            goto finish;
        }
    }
    uint64_t digits[2];
    int64_t scale;
    status = numf_exponential_pair_value_work(exponent, false, digits, &scale);
    if (status <= 0)
        goto finish;
    if (scale < -500 || scale > 250) {
        status = 0;
        goto finish;
    }
    qfloat_t value = qf_mul(sum, pair_value(digits, scale));
    if (regularised && half_shape)
        value = qf_div(value, half_gamma);
    int value_exponent;
    frexp(fabs(value.hi), &value_exponent);
    __int128 error = value_exponent - 84;
    if (complement) {
        qfloat_t complete = QF_ONE;
        if (!regularised && half_shape)
            complete = half_gamma;
        else if (!regularised) {
            status = numf_exponential_pair_value_work(log_gamma, false, digits, &scale);
            if (status <= 0)
                goto finish;
            complete = pair_value(digits, scale);
        }
        int complete_exponent;
        frexp(fabs(complete.hi), &complete_exponent);
        if (complete_exponent - 84 > error)
            error = complete_exponent - 84;
        ++error;
        value = qf_sub(complete, value);
    }
    if (!isfinite(value.hi) || !value.hi) {
        status = 0;
        goto finish;
    }
    approximation = numf_from_qfloat(value, 128);
    status = approximation ? numf_round_absolute(approximation, error + 2, precision, &answer) : -1;
    if (status > 0) {
        *result = answer;
        answer = NULL;
    }
finish:
    numf_free(logarithm);
    numf_free(exponent);
    numf_free(log_gamma);
    numf_free(approximation);
    numf_free(half_coefficient);
    numf_free(answer);
    return status;
}
