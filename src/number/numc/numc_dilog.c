/**
 * @file numc_dilog.c
 * @brief Private principal complex dilogarithm with native reductions and component enclosures.
 *
 * Reciprocal and reflection identities reduce finite non-real sources to |w|<=1 and Re(w)<=1/2.
 * There t=-Log(1-w) has norm below3/2. The real family's immutable Bernoulli coefficients supply
 * Li2(w)=t*(1-t/4+t*t*P(t*t)); the tail decreases by at least four binary places per term.
 * Original Numr coordinates regenerate on wider retries. Absolute component radii include capture,
 * native logarithms, reduction, coefficient conversion and Cartesian arithmetic before final rounding.
 * Final storage contains two independent Numr values. Number's public facade owns dispatch and
 * real-axis zero policy. Large logarithms enlarge the reconstruction enclosure; a proved inverse
 * tail can omit the inner series when its complete contribution is below the working radius.
 * Near the negative axis, an independently rounded real centre and its imaginary linear term use
 * separate quadratic and cubic Taylor bounds, preserving tiny coordinates even when the reciprocal
 * series still matters. This path never infers a zero correction from rounded working arithmetic.
 * Inside the unit disk both signs of the real centre share stronger derivative bounds. Tiny purely
 * imaginary inputs use separate finite components from the real family's certified small-axis work.
 */
#include <errno.h>
#include <limits.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    numf_t *part[2];
} pair_t;

typedef struct {
    const numc_t *source;
    size_t precision;
} request_t;

static bool valid(pair_t value)
{
    return value.part[0] && value.part[1];
}

static __int128 maximum(__int128 left, __int128 right)
{
    return left > right ? left : right;
}

static __int128 top(pair_t value)
{
    return valid(value) ? maximum(numf_top(value.part[0]), numf_top(value.part[1])) : 1;
}

static void clear(pair_t *value)
{
    numf_clear(value->part, 2);
}

static bool replace(pair_t *target, pair_t value)
{
    clear(target);
    *target = value;
    return valid(value);
}

static pair_t complete(numf_t *real, numf_t *imaginary)
{
    pair_t result = {{real, imaginary}};
    if (!valid(result))
        clear(&result);
    return result;
}

static pair_t product(pair_t left, pair_t right, size_t working)
{
    pair_t result = {0};
    const numf_t *a[2] = {left.part[0], left.part[1]}, *b[2] = {right.part[0], right.part[1]};
    if (valid(left) && valid(right))
        numc_product_work_parts(a, b, working, result.part);
    return result;
}

static pair_t sum(pair_t left, pair_t right, bool subtract, size_t working)
{
    if (!valid(left) || !valid(right))
        return (pair_t){0};
    numf_operation_t operation = subtract ? NUMF_SUBTRACT : NUMF_ADD;
    return complete(numf_binary(left.part[0], right.part[0], operation, working),
                    numf_binary(left.part[1], right.part[1], operation, working));
}

static pair_t scale(pair_t value, int exponent, bool negative, size_t working)
{
    if (!valid(value))
        return (pair_t){0};
    return complete(numf_scaled(value.part[0], exponent, negative, working),
                    numf_scaled(value.part[1], exponent, negative, working));
}

static pair_t logarithm(pair_t value, bool translated, size_t working)
{
    pair_t result = {0};
    if (valid(value))
        numc_elementary_work_parts(value.part[0], value.part[1], translated ? NUMF_LOG1P : NUMF_LOG,
                                    working, result.part, result.part + 1);
    return result;
}

static pair_t one_minus(pair_t value, size_t working)
{
    numf_t *real = valid(value) ? numf_with_long(value.part[0], -1, NUMF_ADD, working) : NULL;
    real = numf_scaled_take(real, 0, true);
    return complete(real, real ? numf_scaled(value.part[1], 0, true, working) : NULL);
}

static pair_t constant(size_t working)
{
    const numf_t *square = numf_constant_borrow(NUMF_CONST_PI_SQUARED, working);
    numf_t *real = square ? numf_with_long(square, 6, NUMF_DIVIDE, working) : NULL;
    return complete(real, real ? numf_small(0, working) : NULL);
}

static numf_t *norm_squared(pair_t value, size_t working)
{
    numf_t *r = valid(value) ? numf_binary(value.part[0], value.part[0], NUMF_MULTIPLY, working) : NULL;
    numf_t *i = r ? numf_binary(value.part[1], value.part[1], NUMF_MULTIPLY, working) : NULL;
    numf_t *result = i ? numf_binary(r, i, NUMF_ADD, working) : NULL;
    numf_free(r);
    numf_free(i);
    return result;
}

static pair_t reciprocal(pair_t value, size_t working)
{
    pair_t result = {0};
    numf_t *one = numf_small(1, working), *zero = one ? numf_small(0, working) : NULL;
    const numf_t *numerator[2] = {one, zero}, *denominator[2] = {value.part[0], value.part[1]};
    if (zero && valid(value))
        numc_quotient_work_parts(numerator, denominator, working, result.part);
    numf_free(one);
    numf_free(zero);
    return result;
}

static size_t coefficient_budget(size_t working, size_t decay, size_t index)
{
    size_t discarded = decay * (index - 1);
    size_t bits = discarded >= working + 16 ? 64 : working + 16 - discarded;
    return bits < 64 ? 64 : bits > working ? working : bits;
}

/* |t|<3/2 and2*pi>6 give a ratio below1/16. The omitted tail is below
 * 8*2^(-4*(N+1)); coefficient conversion and bounded Horner arithmetic join the outer radius. */
static pair_t polynomial(pair_t argument, size_t working, size_t decay)
{
    size_t count = (working + 63 + decay - 1) / decay;
    const numf_t *const *coefficients = numf_dilog_coefficients(working, count);
    pair_t square = coefficients ? product(argument, argument, working) : (pair_t){0};
    pair_t local_square = {0};
    size_t local = coefficient_budget(working, decay, count), square_budget = 0;
    pair_t value = valid(square) ? complete(numf_with_precision(coefficients[count - 1], local),
                                           numf_small(0, local)) : (pair_t){0};
    for (size_t index = count - 1; valid(value) && index > 0; --index) {
        local = coefficient_budget(working, decay, index);
        size_t required = (local + 95) / 64 * 64;
        if (required >= working)
            required = working;
        if (required != square_budget) {
            square_budget = required;
            if (!replace(&local_square, complete(numf_with_precision(square.part[0], required),
                                                 numf_with_precision(square.part[1], required)))) {
                clear(&value);
                break;
            }
        }
        if (!replace(&value, product(value, local_square, local)) ||
            !numf_replace(value.part, numf_binary(value.part[0], coefficients[index - 1], NUMF_ADD, local)))
            break;
    }
    pair_t quarter = valid(value) ? scale(argument, -2, false, working) : (pair_t){0};
    bool ok = valid(quarter) && replace(&value, product(value, square, working)) &&
              replace(&value, sum(value, quarter, true, working)) &&
              numf_replace(value.part, numf_with_long(value.part[0], 1, NUMF_ADD, working)) &&
              replace(&value, product(value, argument, working));
    clear(&square);
    clear(&local_square);
    clear(&quarter);
    if (!ok)
        clear(&value);
    return value;
}

/* Ordinary forward results and inverse residuals share the same bounded logarithmic germ.
 * Relative final rounding belongs to the caller; a nearly zero coordinate need not refine here. */
static int logarithmic_germ(pair_t argument, size_t working, pair_t *result)
{
    size_t capture = working + 32;
    pair_t negative = scale(argument, 0, true, capture);
    pair_t logarithmic = logarithm(negative, true, capture), value = {0};
    numf_t *norm = NULL, *two = NULL;
    int status = -1;
    if (!replace(&logarithmic, scale(logarithmic, 0, true, capture)))
        goto finish;
    norm = norm_squared(logarithmic, capture);
    two = norm ? numf_small(2, capture) : NULL;
    if (!two)
        goto finish;
    if (numf_order(norm, two) >= 0) {
        status = 0;
        goto finish;
    }
    __int128 norm_top = numf_top(norm);
    size_t decay = norm_top < -(__int128)working ? working : (size_t)(5 - norm_top);
    value = polynomial(logarithmic, working, decay);
    if (!valid(value))
        goto finish;
    *result = value;
    value = (pair_t){0};
    status = 1;
finish:
    clear(&negative);
    clear(&logarithmic);
    clear(&value);
    numf_free(norm);
    numf_free(two);
    return status;
}

static __int128 grid_product(__int128 left, __int128 right)
{
    unsigned __int128 a = left < 0 ? (unsigned __int128)-left : (unsigned __int128)left;
    unsigned __int128 b = right < 0 ? (unsigned __int128)-right : (unsigned __int128)right;
    __int128 value = (__int128)numf_grid_product_126(a, b);
    return (left < 0) != (right < 0) ? -value : value;
}

/* For |Re(z)|,|Im(z)|<=1/8, each power contracts in the1-norm by at most1/4.
 * Four product floors add less than4u in that norm, with u=2^-126. Contracted power errors
 * stay below16u/3, and their squared-index-weighted sum is below4u. Original-coordinate floors
 * contribute below8u/3 through Li2's derivative. At most95 divisions add190u; a vanished-power
 * tail adds less than2u. Thus the complete error is below256u=2^-118. The forward public path
 * deliberately retains its older wider radius, including its separate original-source captures.
 * Ambiguous final endpoints fall back to the original-source Bernoulli refinement. */
static int short_parts(const numf_t *real, const numf_t *imaginary, pair_t *result)
{
    const numf_t *inputs[2] = {real, imaginary};
    pair_t values = {0};
    __int128 argument[2], power[2], sum[2];
    int status = -1;
    for (unsigned component = 0; component < 2; ++component) {
        const numf_t *value = inputs[component];
        numf_view_t view;
        unsigned __int128 magnitude;
        if (!value || !numf_borrow(value, &view))
            goto finish;
        if (numf_top(value) > -3 && !(view.count == 1 && view.words[0] == 1 && view.scale == -3)) {
            status = 0;
            goto finish;
        }
        if (!numf_grid_magnitude_126(&view, &magnitude))
            goto finish;
        argument[component] = view.negative ? -(__int128)magnitude : (__int128)magnitude;
        power[component] = sum[component] = argument[component];
    }
    for (unsigned index = 2; index <= 96; ++index) {
        __int128 next[2] = {grid_product(power[0], argument[0]) - grid_product(power[1], argument[1]),
                            grid_product(power[0], argument[1]) + grid_product(power[1], argument[0])};
        for (unsigned component = 0; component < 2; ++component) {
            power[component] = next[component];
            sum[component] += next[component] / (index * index);
        }
        if (!power[0] && !power[1])
            break;
    }
    for (unsigned component = 0; component < 2; ++component) {
        bool negative = sum[component] < 0;
        unsigned __int128 magnitude = negative ? (unsigned __int128)-sum[component] : (unsigned __int128)sum[component];
        uint64_t words[2] = {(uint64_t)magnitude, magnitude >> 64};
        values.part[component] = numf_from_words(words, words[1] ? 2 : words[0] != 0, -126, negative, 128);
        if (!values.part[component])
            goto finish;
    }
    *result = values;
    values = (pair_t){0};
    status = 1;
finish:
    clear(&values);
    return status;
}

static int short_work(const numc_t *source, size_t precision, numc_t **result)
{
    if (precision > 106)
        return 0;
    numf_t *owned[2] = {0}, *rounded[2] = {0};
    const numf_t *real = numr_float_operand(numc_component(source, 0), 160, owned);
    const numf_t *imaginary = real ? numr_float_operand(numc_component(source, 1), 160, owned + 1) : NULL;
    pair_t values = {0};
    int status = imaginary ? short_parts(real, imaginary, &values) : -1;
    for (unsigned component = 0; status > 0 && component < 2; ++component) {
        __int128 allowance = -112 - numf_top(values.part[component]) + numf_precision(values.part[component]);
        status = allowance > UINT_MAX ? 0 :
            numf_round_relative(values.part[component], allowance < 0 ? 0 : (unsigned)allowance,
                                  precision, rounded + component);
    }
    if (status > 0) {
        *result = numc_capture_floats(rounded[0], rounded[1]);
        status = *result ? 1 : -1;
    }
    numf_clear(owned, 2);
    numf_clear(rounded, 2);
    clear(&values);
    return status;
}

/* The reduced logarithm's norm is below sqrt(2), with a fixed gap from the3/2 tail boundary.
 * Captures and each Cartesian reduction retain32 extra bits. Logarithm work contributes fewer
 * than2^(22+bit_length(q)) absolute work ulps on the bounded reduction arguments. Horner partials
 * stay bounded because each coefficient decreases faster than |t*t| grows. In particular the k-th
 * coefficient is below2^(2-5*k). With |t*t|<=2^b the contribution decay is at least5-b bits.
 * A q-(5-b)*(k-1)+16 local budget
 * therefore contributes below2^(-q-14) absolute error after its remaining Horner multiplications.
 * The64-bit floor and full-budget cap only widen this safety margin. Shortened square captures retain
 * at least32 extra local bits; full-budget squares retain their original bound. Coefficient errors,
 * fewer than16*N Cartesian operations and the two reconstruction products fit the conservative
 * 2^(48+2*bit_length(q)-q) absolute radius while logarithmic coordinates stay below2^5. For
 * larger logarithms the two reconstruction products enlarge this by2^(2*(log_top-5)); native
 * logarithm work and original-source capture scale within the same conservative budget. An
 * independently bounded omitted reciprocal germ joins this radius. Component endpoints retain cancellation. */
static __int128 work_radius(size_t working, __int128 logarithmic_top)
{
    unsigned bits = 64u - (unsigned)__builtin_clzll(working);
    __int128 amplification = maximum(0, logarithmic_top - 5);
    return 48 + 2 * bits + 2 * amplification - (__int128)working;
}

/* Supply the shared germ and its absolute error directly to native inverse residual work. */
int numc_dilog_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                         numf_t **out_real, numf_t **out_imaginary, __int128 *radius)
{
    if (!real || !imaginary || !out_real || !out_imaginary || out_real == out_imaginary || !radius ||
        working < 64 || working > 65000) {
        errno = EINVAL;
        return -1;
    }
    if (working <= 106) {
        pair_t short_value = {0};
        int status = short_parts(real, imaginary, &short_value);
        if (status > 0) {
            *out_real = short_value.part[0];
            *out_imaginary = short_value.part[1];
            *radius = -118;
        }
        return status;
    }
    size_t capture = working + 32;
    pair_t argument = complete(numf_with_precision(real, capture), numf_with_precision(imaginary, capture));
    pair_t value = {0};
    numf_t *norm = valid(argument) ? norm_squared(argument, capture) : NULL;
    uint64_t nine = 9;
    numf_t *bound = norm ? numf_from_words(&nine, 1, -5, false, capture) : NULL;
    int status = -1;
    if (!bound)
        goto finish;
    /* Rounded norm<=9/32 leaves a fixed gap before |z|=17/32. In this disk
     * each coordinate of -Log(1-z) has magnitude below one, so its norm squared<2. */
    if (numf_order(norm, bound) > 0) {
        status = 0;
        goto finish;
    }
    status = logarithmic_germ(argument, working, &value);
    if (status > 0) {
        *out_real = value.part[0];
        *out_imaginary = value.part[1];
        *radius = work_radius(working, 0);
        /* Let S be the larger coordinate top. For S<=-5, |z|<2^(S+1)<1/16
         * and |t|=|-Log(1-z)|<=2|z|<2^(S+2). Stable log1p uses x*(x+2)+y*y:
         * capture, products and sums have norm error O(|z|*u), even if its real
         * part cancels. Its phase derivative with respect to the rounded1+x
         * is O(|y|), so atan2 retains the same norm scale. Horner's constant-sized
         * inner errors are multiplied by t at the final step; coefficient and
         * omitted-series errors retain that factor as well. The existing2^48*q^2
         * budget therefore scales by2^(S+4), including two further safety bits.
         * This bound concerns the exact stored inputs; original captures remain
         * the consuming inverse's responsibility. Exact zero needs no scaling. */
        __int128 source_top = top(argument);
        if (source_top != INT64_MIN && source_top < -4)
            *radius += source_top + 4;
        value = (pair_t){0};
    }
finish:
    clear(&argument);
    clear(&value);
    numf_free(norm);
    numf_free(bound);
    return status;
}

static int certify(pair_t value, size_t working, size_t precision, __int128 logarithmic_top,
                    const __int128 *component_radii, numc_t **result)
{
    __int128 ordinary_radius = work_radius(working, logarithmic_top);
    numf_t *rounded[2] = {0};
    int status = 1;
    for (unsigned component = 0; component < 2 && status > 0; ++component) {
        __int128 radius = component_radii ? component_radii[component] : ordinary_radius;
        __int128 allowance = radius - numf_top(value.part[component]) + numf_precision(value.part[component]);
        status = allowance > UINT_MAX ? 0 :
            numf_round_relative(value.part[component], allowance < 0 ? 0 : (unsigned)allowance,
                                  precision, rounded + component);
    }
    if (status > 0) {
        *result = numc_capture_floats(rounded[0], rounded[1]);
        status = *result ? 1 : -1;
    }
    numf_clear(rounded, 2);
    return status;
}

/* At large modulus Log(-z)=a+i*b has a positive, well-conditioned real logarithm. The native
 * atan2 seed has a2^14*q relative-ulp budget, without cancellation at tiny angles. Source capture,
 * the radial logarithm and the factored square retain32 guards;2^48*q^2 work ulps contain the
 * relative errors of a,b and -a*b. Unlike a norm radius, this preserves an arbitrarily small b.
 * For w=1/z, |Im Li2(w)|<=2*|Im(w)| when |w|<=1/2. Original-source capture gives
 * |Im(w)|<=2^(top(Im z)+5-2*source_top). Add each independent tail with an extra error bit. */
static int certify_asymptotic(pair_t value, pair_t logarithm, const numf_t *imaginary,
                                size_t working, size_t precision, __int128 source_top, numc_t **result)
{
    __int128 a = numf_top(logarithm.part[0]), b = numf_top(logarithm.part[1]);
    __int128 ordinate = numf_top(imaginary);
    if (a == INT64_MIN || b == INT64_MIN || ordinate == INT64_MIN ||
        numf_top(value.part[1]) == INT64_MIN)
        return 0;
    unsigned bits = 64u - (unsigned)__builtin_clzll(working);
    __int128 radii[2] = {
        maximum(work_radius(working, maximum(a, b)), 3 - source_top) + 1,
        maximum(48 + 2 * bits + a + b - (__int128)working, ordinate + 6 - 2 * source_top) + 1,
    };
    return certify(value, working, precision, maximum(a, b), radii, result);
}

static bool near_real_axis(pair_t source, size_t working)
{
    numf_view_t real;
    __int128 radial = numf_top(source.part[0]), ordinate = numf_top(source.part[1]);
    return numf_borrow(source.part[0], &real) && (real.negative || radial <= -1) &&
        radial != INT64_MIN && ordinate != INT64_MIN &&
        2 * (ordinate - radial) < -(__int128)working - 64;
}

/* For x=-R and |y|<=R/4, the vertical segment has |z|>=R and |1-z|>=1+R.
 * With L=log(1+R), |Log(1-z)|<=L+1, hence |Li2''(z)|<=(L+2)/R^2 and
 * |Li2'''(z)|<=(2*L+11)/R^3. Conjugation makes the omitted real term quadratic
 * and the omitted imaginary term cubic: evaluate Li2(x) and y*log1p(R)/R separately.
 * Captured tops E,I give original R>=2^(E-2), |y|<=2^(I+1). For the captured
 * logarithm's M=max(0,top(log1p(R))), L+2<2^(M+3) and 2*L+11<2^(M+5).
 * The corresponding tails are below2^(M+10+2*I-2*E) and2^(M+14+3*I-3*E).
 * For E<=-1, either sign of the real centre is admitted. Relative capture uncertainty
 * below9/8 and |y|<=|x|/4 keep the complete
 * segment inside |z|<3/4. The defining power series gives |Li2''|<=4 and |Li2'''|<=24
 * there. Its stronger tails are below2^(2*I+3) and2^(3*I+5), with further padding below.
 * The scalar centre is independently rounded from its original Numr source. Logarithm work,
 * relative captures, division and multiplication fit2^48*q^2 relative work ulps: the slope's
 * logarithmic sensitivity has magnitude below2 on admitted centres. These bounds retain arbitrarily tiny
 * ordinates without requiring a common absolute series radius or a cancelled complex product. */
static int real_axis_work(const numr_t *original, pair_t source, size_t working,
                                size_t precision, numc_t **result)
{
    size_t capture = working + 32;
    numf_t *opposite = numf_scaled(source.part[0], 0, true, capture);
    numf_t *logarithm = opposite ? numf_eval_work(NUMF_LOG1P, opposite, capture) : NULL;
    numf_t *slope = logarithm ? numf_binary(logarithm, opposite, NUMF_DIVIDE, capture) : NULL;
    pair_t value = complete(slope ? numf_dilog_real(original, capture) : NULL,
                            slope ? numf_binary(source.part[1], slope, NUMF_MULTIPLY, capture) : NULL);
    int status = -1;
    if (valid(value)) {
        __int128 e = numf_top(opposite), i = numf_top(source.part[1]);
        __int128 m = maximum(0, numf_top(logarithm));
        __int128 real_tail = m + 10 + 2 * i - 2 * e, imaginary_tail = m + 14 + 3 * i - 3 * e;
        if (e <= -1) {
            real_tail = 2 * i + 4;
            imaginary_tail = 3 * i + 8;
        }
        unsigned bits = 64u - (unsigned)__builtin_clzll(working);
        __int128 radii[2] = {
            maximum(numf_top(value.part[0]) - (__int128)capture, real_tail) + 1,
            maximum(numf_top(value.part[1]) + 48 + 2 * bits - (__int128)working,
                    imaginary_tail) + 1,
        };
        status = certify(value, working, precision, m, radii, result);
    }
    numf_free(opposite);
    numf_free(logarithm);
    numf_free(slope);
    clear(&value);
    return status;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    if (numr_is_zero(numc_component(request->source, NUMC_REAL))) {
        numf_t *parts[2] = {0};
        int status = numf_dilog_imaginary_parts(numc_component(request->source, NUMC_IMAGINARY),
                                               request->precision, parts, parts + 1);
        numc_t *result = status > 0 ? numc_capture_floats(parts[0], parts[1]) : NULL;
        numf_clear(parts, 2);
        if (status)
            return result;
    }
    numc_t *short_result = NULL;
    int short_status = short_work(request->source, request->precision, &short_result);
    if (short_status)
        return short_result;
    for (size_t extra = 80; extra <= 10240; extra *= 2) {
        if (request->precision > 63968 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = request->precision + extra, capture = working + 32;
        numf_t *owned[2] = {0}, *norm = NULL, *one = NULL, *half = NULL;
        pair_t z = {0}, inversion = {0}, reflection = {0}, value = {0};
        pair_t negative = {0}, log_a = {0}, log_b = {0}, term = {0}, endpoint = {0};
        numc_t *rounded = NULL;
        int status = -1;
        bool inverted = false, reflected = false;
        __int128 logarithmic_top = 1;
        const numf_t *real = numr_float_operand(numc_component(request->source, NUMC_REAL), capture, owned);
        const numf_t *imaginary = real ?
            numr_float_operand(numc_component(request->source, NUMC_IMAGINARY), capture, owned + 1) : NULL;
        z = imaginary ? complete(numf_with_precision(real, capture), numf_with_precision(imaginary, capture)) :
            (pair_t){0};
        if (!valid(z))
            goto finish;
        if (near_real_axis(z, working)) {
            status = real_axis_work(numc_component(request->source, NUMC_REAL), z, working,
                                        request->precision, &rounded);
            goto finish;
        }
        /* A capture may cross a classification boundary by one ulp; both neighbouring reductions
         * remain inside the padded logarithmic region checked before polynomial evaluation. */
        one = numf_small(1, capture);
        half = one ? numf_scaled(one, -1, false, capture) : NULL;
        if (!half)
            goto finish;
        __int128 source_top = top(z);
        inverted = source_top > 0;
        if (!inverted) {
            norm = norm_squared(z, capture);
            if (!norm)
                goto finish;
            inverted = numf_order(norm, one) > 0;
        }
        if (inverted) {
            negative = scale(z, 0, true, capture);
            log_a = logarithm(negative, false, capture);
            logarithmic_top = maximum(logarithmic_top, top(log_a));
            term = product(log_a, log_a, capture);
            endpoint = valid(term) ? constant(capture) : (pair_t){0};
            if (!replace(&term, scale(term, -1, false, capture)) ||
                !replace(&endpoint, scale(endpoint, 0, true, capture)))
                goto finish;
            inversion = sum(endpoint, term, true, capture);
            if (!valid(inversion))
                goto finish;
            /* A captured dominant coordinate is at least2^(source_top-1). Even allowing
             * capture uncertainty, the original modulus is at least2^(source_top-2).
             * Thus |1/z|<=2^(2-source_top), and |Li2(1/z)|<2^(3-source_top) here. */
            if (source_top > (__int128)working + 64) {
                status = certify_asymptotic(inversion, log_a, imaginary, working,
                                                request->precision, source_top, &rounded);
                goto finish;
            }
            if (!replace(&z, reciprocal(z, capture)))
                goto finish;
            clear(&negative);
            clear(&log_a);
            clear(&term);
            clear(&endpoint);
        }
        reflected = numf_order(z.part[0], half) > 0;
        if (reflected) {
            log_a = logarithm(z, false, capture);
            if (!replace(&z, one_minus(z, capture)))
                goto finish;
            log_b = logarithm(z, false, capture);
            logarithmic_top = maximum(logarithmic_top, maximum(top(log_a), top(log_b)));
            term = product(log_a, log_b, capture);
            endpoint = valid(term) ? constant(capture) : (pair_t){0};
            reflection = sum(endpoint, term, true, capture);
            if (!valid(reflection))
                goto finish;
            clear(&log_a);
            clear(&log_b);
            clear(&term);
            clear(&endpoint);
        }
        status = logarithmic_germ(z, working, &value);
        if (status <= 0)
            goto finish;
        status = -1;
        if (!valid(value) || (reflected && !replace(&value, sum(reflection, value, true, capture))) ||
            (inverted && !replace(&value, sum(inversion, value, true, capture))))
            goto finish;
        status = certify(value, working, request->precision, logarithmic_top, NULL, &rounded);
finish:
        numf_clear(owned, 2);
        numf_free(norm);
        numf_free(one);
        numf_free(half);
        clear(&z);
        clear(&inversion);
        clear(&reflection);
        clear(&value);
        clear(&negative);
        clear(&log_a);
        clear(&log_b);
        clear(&term);
        clear(&endpoint);
        if (status < 0)
            return NULL;
        if (status > 0)
            return rounded;
    }
    errno = ERANGE;
    return NULL;
}

/* Preserve original real-only coordinates throughout private principal continuation. */
numc_t *numc_dilog(const numc_t *source, size_t precision)
{
    if (!source || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (numc_is_real(source)) {
        errno = EDOM;
        return NULL;
    }
    request_t request = {source, precision};
    return numf_workspace_run(evaluate, &request);
}

typedef struct {
    const numr_t *source;
    const numf_t *real;
    size_t precision;
    bool lower;
} cut_request_t;

static void *evaluate_cut(void *context)
{
    const cut_request_t *request = context;
    for (size_t extra = 80; extra <= 10240; extra *= 2) {
        if (request->precision > 63968 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t capture = request->precision + extra + 32;
        numr_t one = num_real_borrow(NUM_ONE);
        numr_t delta = numr_binary(request->source, &one, NUMR_SUBTRACT, capture);
        numf_t *owned = NULL, *logarithm = NULL, *product = NULL, *rounded = NULL;
        numc_t *result = NULL;
        int status = -1;
        if (numr_kind(&delta) == NUMR_INVALID)
            goto finish;
        if (numr_sign(&delta) <= 0) {
            if (numr_is_named(request->source) && numr_is_zero(&delta))
                status = 0;
            else
                errno = EDOM;
            goto finish;
        }
        const numf_t *distance = numr_float_operand(&delta, capture, &owned);
        logarithm = distance ? numf_eval_work(NUMF_LOG1P, distance, capture) : NULL;
        const numf_t *pi = logarithm ? numf_constant_borrow(NUMF_CONST_PI, capture) : NULL;
        product = pi ? numf_binary(pi, logarithm, NUMF_MULTIPLY, capture) : NULL;
        product = numf_scaled_take(product, 0, request->lower);
        if (!product)
            goto finish;
        /* Exact/ordinary x-1 retains a relative capture bound before stable log1p. For a named x,
         * original capture contributes an absolute log error below four capture ulps, since
         * d(log x)/dx=1/x. Tiny log magnitudes therefore require this separate relative allowance.
         * Native logarithm work, pi and multiplication fit the remaining conservative margin. */
        __int128 loss = numr_is_named(request->source) && numf_top(logarithm) < 0 ?
            -numf_top(logarithm) : 0;
        unsigned bits = 64u - (unsigned)__builtin_clzll(capture);
        __int128 allowance = 40 + 2 * bits + loss;
        status = allowance > UINT_MAX ? 0 : numf_round_relative(product, (unsigned)allowance,
                                                               request->precision, &rounded);
        if (status > 0) {
            result = numc_capture_floats(request->real, rounded);
            status = result ? 1 : -1;
        }
finish:
        numr_destroy(&delta);
        numf_free(owned);
        numf_free(logarithm);
        numf_free(product);
        numf_free(rounded);
        if (status < 0)
            return NULL;
        if (status > 0)
            return result;
    }
    errno = ERANGE;
    return NULL;
}

/* Complete an already enclosed real projection with the selected signed side of the positive cut. */
numc_t *numc_dilog_cut(const numr_t *source, const numf_t *real, bool lower, size_t precision)
{
    if (!source || !real || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    cut_request_t request = {source, real, precision, lower};
    return numf_workspace_run(evaluate_cut, &request);
}
