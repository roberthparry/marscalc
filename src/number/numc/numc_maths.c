/**
 * @file numc_maths.c
 * @brief Native principal elementary complex functions over two independent real components.
 *
 * Persistent values retain numr real and imaginary owners. Guarded finite pairs remain local work only;
 * no reference backend computes a result. Elementary identities share real range reduction and stable
 * log1p/expm1 forms. Real-axis inverse branches retain their exact zero component instead of attempting
 * to refine a cancellation residual to zero. Successive rounded agreement is experimental evidence,
 * not universal certification.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "qfloat-t.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMC_LOG_INTERNAL_ACCESS
#include "numc_log.h"

typedef struct {
    numf_t *r;
    numf_t *i;
} finite_pair_t;

typedef finite_pair_t (*complex_function_t)(finite_pair_t, size_t);

static bool valid(finite_pair_t z)
{
    return z.r && z.i;
}

static void clear(finite_pair_t *z)
{
    numf_free(z->r);
    numf_free(z->i);
    *z = (finite_pair_t){0};
}

/* Mathematical pair arguments are read-only. Track conversion ownership separately so borrowing an
 * existing component never mutates or releases it through the working pair's ordinary pointer type. */
static finite_pair_t input_pair(const numc_t *value, numf_math_t operation, size_t precision, finite_pair_t *owned)
{
    const numf_t *real = num_math_operand(numc_component(value, NUMC_REAL), operation, false, precision, &owned->r);
    const numf_t *imaginary = num_math_operand(numc_component(value, NUMC_IMAGINARY), operation, true,
                                               precision, &owned->i);
    return (finite_pair_t){(numf_t *)real, (numf_t *)imaginary};
}

static finite_pair_t complete(numf_t *r, numf_t *i)
{
    finite_pair_t z = {r, i};
    if (!valid(z))
        clear(&z);
    return z;
}

static finite_pair_t unit(long r, long i, size_t p)
{
    return complete(numf_small(r, p), numf_small(i, p));
}

static finite_pair_t copy(finite_pair_t z, size_t p)
{
    return valid(z) ? complete(numf_with_precision(z.r, p), numf_with_precision(z.i, p)) : (finite_pair_t){0};
}

static void imaginary_zero_side(finite_pair_t *target, finite_pair_t source, bool negate, size_t p)
{
    numf_view_t v;
    if (valid(*target) && source.i && numf_borrow(source.i, &v) && !v.count) {
        numf_t *zero = numf_from_words(NULL, 0, 0, v.negative != negate, p);
        numf_free(target->i);
        target->i = zero;
    }
}

/* Owned work pairs retain their existing precision; neither component needs a cloned significand. */
static finite_pair_t scale_take(finite_pair_t *z, int64_t shift, bool negate)
{
    return complete(numf_take_scaled(&z->r, shift, negate), numf_take_scaled(&z->i, shift, negate));
}

/* Multiplication by +/-i exchanges owned Cartesian components and changes one sign. */
static finite_pair_t rotate_take(finite_pair_t *z, int64_t shift, bool clockwise)
{
    return complete(numf_take_scaled(&z->i, shift, !clockwise), numf_take_scaled(&z->r, shift, clockwise));
}

static numf_t *eval(numf_math_t op, const numf_t *x, size_t p)
{
    return x ? numf_eval_work(op, x, p) : NULL;
}

/* Match the established Cartesian reciprocal, including its exact-zero numerator arithmetic. */
static bool reciprocal_zero_negative(bool real_negative, bool imaginary_negative)
{
    return real_negative && !imaginary_negative;
}

/* Ordered real-domain kernels retain their endpoint differences. Reciprocal inverses retain the
 * ordinary composition's signed-zero convention; unsupported domains continue through the complex branch. */
static int real_axis_work(finite_pair_t z, numf_math_t operation, size_t precision, finite_pair_t *result)
{
    numf_view_t imaginary;
    if (!valid(z) || !numf_borrow(z.i, &imaginary))
        return -1;
    if (imaginary.count)
        return 0;
    int saved = errno;
    errno = 0;
    numf_t *real = numf_eval_work(operation, z.r, precision);
    if (!real) {
        if (errno == EDOM) {
            errno = saved;
            return 0;
        }
        return -1;
    }
    static const unsigned char zero_policies[NUMF_MATH_COUNT] = {
        [NUMF_ASEC]    = 2,
        [NUMF_ACOSEC]  = 1,
        [NUMF_ASECH]   = 1,
        [NUMF_ACOSECH] = 1,
        [NUMF_ACOTH]   = 1,
    };
    bool negative = imaginary.negative;
    if (zero_policies[operation]) {
        numf_view_t source;
        if (!numf_borrow(z.r, &source)) {
            numf_free(real);
            return -1;
        }
        negative = reciprocal_zero_negative(source.negative, imaginary.negative) !=
                   (zero_policies[operation] == 2);
    }
    *result = complete(real, numf_from_words(NULL, 0, 0, negative, precision));
    return valid(*result) ? 1 : -1;
}

static finite_pair_t sum(finite_pair_t a, finite_pair_t b, bool subtract, size_t p)
{
    if (!valid(a) || !valid(b))
        return (finite_pair_t){0};
    numf_operation_t op = subtract ? NUMF_SUBTRACT : NUMF_ADD;
    return complete(numf_binary(a.r, b.r, op, p), numf_binary(a.i, b.i, op, p));
}

/* (x+y)*(x-y)+2*x*y*i needs two products instead of four. Factoring also retains a small
 * real difference before multiplication. All owners are guarded workspace values; the outer family
 * still encloses or refines the requested rounding. Exact real cancellation has the ordinary +0 sign. */
static finite_pair_t square_pair(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    numf_t *v[3] = {numf_binary(z.r, z.i, NUMF_ADD, p), numf_binary(z.r, z.i, NUMF_SUBTRACT, p),
                    numf_binary(z.r, z.i, NUMF_MULTIPLY, p)};
    numf_t *real = v[0] && v[1] ? numf_binary(v[0], v[1], NUMF_MULTIPLY, p) : NULL;
    numf_view_t view;
    if (real && numf_borrow(real, &view) && !view.count && view.negative)
        real = numf_scaled_take(real, 0, true);
    finite_pair_t result = complete(real, numf_take_scaled(v + 2, 1, false));
    numf_clear(v, 3);
    return result;
}

static finite_pair_t product(finite_pair_t a, finite_pair_t b, bool divide, size_t p)
{
    if (!valid(a) || !valid(b))
        return (finite_pair_t){0};
    numf_view_t views[4];
    if (!numf_borrow(a.r, views) || !numf_borrow(a.i, views + 1) ||
        !numf_borrow(b.r, views + 2) || !numf_borrow(b.i, views + 3)) return (finite_pair_t){0};
    numf_t *v[3] = {numf_product_sum_views(views, views + 2, views + 1, views + 3, !divide, p),
        divide ? numf_product_sum_views(views + 1, views + 2, views, views + 3, true, p) :
                 numf_product_sum_views(views, views + 3, views + 1, views + 2, false, p), NULL};
    finite_pair_t result = {0};
    if (!v[0] || !v[1]) goto done;
    if (divide) {
        v[2] = numf_product_sum_views(views + 2, views + 2, views + 3, views + 3, false, p);
        if (v[2]) result = complete(numf_binary(v[0], v[2], NUMF_DIVIDE, p),
                                    numf_binary(v[1], v[2], NUMF_DIVIDE, p));
    } else {
        result = (finite_pair_t){v[0], v[1]};
        v[0] = v[1] = NULL;
    }
done:
    numf_clear(v, 3);
    return result;
}

/* Reuse the existing Cartesian quotient without publishing intermediate numerical owners. */
bool numc_quotient_work_parts(const numf_t *const left[2], const numf_t *const right[2],
                                   size_t working, numf_t **result)
{
    if (!left || !right || !left[0] || !left[1] || !right[0] || !right[1] || !result ||
        !num_precision_valid(working)) {
        errno = EINVAL;
        return false;
    }
    finite_pair_t a = {(numf_t *)left[0], (numf_t *)left[1]};
    finite_pair_t b = {(numf_t *)right[0], (numf_t *)right[1]};
    finite_pair_t quotient = product(a, b, true, working);
    if (!valid(quotient))
        return false;
    result[0] = quotient.r;
    result[1] = quotient.i;
    return true;
}

/* At wide precision one additional pair of sums costs less than the fourth full-width product.
 * Enclosing family callers retain an absolute component budget through any cross-term cancellation. */
static finite_pair_t product_three(finite_pair_t a, finite_pair_t b, size_t p)
{
    numf_t *values[7] = {numf_binary(a.r, a.i, NUMF_ADD, p), numf_binary(b.r, b.i, NUMF_ADD, p),
                         numf_binary(a.r, b.r, NUMF_MULTIPLY, p), numf_binary(a.i, b.i, NUMF_MULTIPLY, p)};
    finite_pair_t result = {0};
    for (unsigned index = 0; index < 4; ++index)
        if (!values[index])
            goto finish;
    values[4] = numf_binary(values[0], values[1], NUMF_MULTIPLY, p);
    values[5] = numf_binary(values[2], values[3], NUMF_SUBTRACT, p);
    values[6] = values[4] ? numf_binary(values[4], values[2], NUMF_SUBTRACT, p) : NULL;
    if (values[6]) {
        numf_t *imaginary = numf_binary(values[6], values[3], NUMF_SUBTRACT, p);
        result = complete(values[5], imaginary);
        values[5] = NULL;
    }
finish:
    numf_clear(values, 7);
    return result;
}

static bool balanced_components(finite_pair_t value)
{
    __int128 real = numf_top(value.r), imaginary = numf_top(value.i);
    return real != INT64_MIN && imaginary != INT64_MIN && real - imaginary <= 8 && imaginary - real <= 8;
}

/* Shared mathematical families use the same Cartesian product and factored square kernels. */
bool numc_product_work_parts(const numf_t *const left[2], const numf_t *const right[2],
                              size_t working, numf_t **result)
{
    if (!left || !right || !left[0] || !left[1] || !right[0] || !right[1] || !result ||
        !num_precision_valid(working)) {
        errno = EINVAL;
        return false;
    }
    finite_pair_t a = {(numf_t *)left[0], (numf_t *)left[1]};
    finite_pair_t b = {(numf_t *)right[0], (numf_t *)right[1]};
    bool three = working >= 2048 && balanced_components(a) && balanced_components(b);
    finite_pair_t value = left[0] == right[0] && left[1] == right[1] ? square_pair(a, working) :
                         three ? product_three(a, b, working) : product(a, b, false, working);
    if (!valid(value))
        return false;
    result[0] = value.r;
    result[1] = value.i;
    return true;
}

static finite_pair_t reciprocal(finite_pair_t z, size_t p)
{
    numf_view_t real, imaginary;
    if (!valid(z) || !numf_borrow(z.r, &real) || !numf_borrow(z.i, &imaginary))
        return (finite_pair_t){0};
    if (!imaginary.count) {
        /* Match the ordinary Cartesian product's zero sign: (0*r-1*i)/(r*r). */
        numf_t *one = numf_small(1, p);
        numf_t *r = one ? numf_binary(one, z.r, NUMF_DIVIDE, p) : NULL;
        bool negative = reciprocal_zero_negative(real.negative, imaginary.negative);
        numf_t *i = !r ? NULL : real.count ? numf_from_words(NULL, 0, 0, negative, p) :
                                            numf_special(NUMF_CLASS_NAN, false, p);
        numf_free(one);
        return complete(r, i);
    }
    if (!real.count) {
        /* In (1+i*0)/(r+i*y), the real numerator is r+0*y. Its exact zero is negative
         * only when both terms are negative. Divide the non-zero axis directly; squaring y
         * and adding zero would discard this sign and perform unnecessary word arithmetic. */
        numf_t *one = numf_small(1, p);
        numf_t *i = one ? numf_binary(one, z.i, NUMF_DIVIDE, p) : NULL;
        i = numf_scaled_take(i, 0, true);
        numf_t *r = i ? numf_from_words(NULL, 0, 0, real.negative && imaginary.negative, p) : NULL;
        numf_free(one);
        return complete(r, i);
    }
    finite_pair_t one = unit(1, 0, p), result = product(one, z, true, p);
    clear(&one);
    return result;
}

static finite_pair_t exponential(finite_pair_t z, size_t p)
{
    numf_t *factor = eval(NUMF_EXP, z.r, p), *s = NULL, *c = NULL;
    finite_pair_t result = {0};
    if (factor && z.i && numf_sincos_work(z.i, p, &s, &c))
        result = complete(numf_binary(factor, c, NUMF_MULTIPLY, p), numf_binary(factor, s, NUMF_MULTIPLY, p));
    numf_free(factor);
    numf_free(s);
    numf_free(c);
    return result;
}

static numf_t *norm_squared(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return NULL;
    numf_t *a = numf_binary(z.r, z.r, NUMF_MULTIPLY, p);
    numf_t *b = numf_binary(z.i, z.i, NUMF_MULTIPLY, p);
    numf_t *s = a && b ? numf_binary(a, b, NUMF_ADD, p) : NULL;
    numf_free(a);
    numf_free(b);
    return s;
}

static numf_t *norm(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return NULL;
    const numf_t *components[] = {z.r, z.i};
    return numf_norm(components, 2, p);
}

/* A binary-power axis supplies its logarithm without normalising a dense rounded norm.
 * The small other coordinate enters through log1p, preserving its complete radial correction. */
static numf_t *binary_axis_log_norm(finite_pair_t z, size_t p, bool *selected)
{
    *selected = false;
    const numf_t *major = numf_top(z.r) >= numf_top(z.i) ? z.r : z.i;
    const numf_t *minor = major == z.r ? z.i : z.r;
    numf_view_t view;
    if (!numf_borrow(major, &view) || view.count != 1 || view.words[0] != 1 ||
        view.scale == INT64_MIN || numf_top(minor) - numf_top(major) >= -4)
        return NULL;
    *selected = true;
    numf_t *ratio = numf_scaled(minor, -view.scale, false, p);
    numf_t *square = ratio ? numf_binary(ratio, ratio, NUMF_MULTIPLY, p) : NULL;
    numf_t *offset = square ? eval(NUMF_LOG1P, square, p) : NULL;
    numf_t *result = NULL, *base = NULL;
    if (offset && !view.scale) {
        result = offset;
        offset = NULL;
    } else if (offset) {
        const numf_t *ln2 = numf_constant_borrow(NUMF_CONST_LN2, p);
        base = ln2 ? numf_with_long(ln2, (long)view.scale, NUMF_MULTIPLY, p) : NULL;
        base = numf_scaled_take(base, 1, false);
        result = base ? numf_binary(base, offset, NUMF_ADD, p) : NULL;
    }
    numf_free(ratio);
    numf_free(square);
    numf_free(offset);
    numf_free(base);
    return result;
}

static numf_t *log_norm(finite_pair_t z, size_t p)
{
    bool selected;
    numf_t *result = binary_axis_log_norm(z, p, &selected);
    if (selected)
        return result;
    numf_t *square = norm_squared(z, p);
    if (!square)
        return NULL;
    numf_view_t view;
    if (!numf_borrow(square, &view)) {
        numf_free(square);
        return NULL;
    }
    __int128 square_top = numf_top(square);
    bool near_unit = false;
    if (square_top == 0 || square_top == 1) {
        uint64_t high = view.words[view.count - 1];
        unsigned bits = 64u - (unsigned)__builtin_clzll(high);
        uint64_t prefix = bits >= 11 ? high >> (bits - 11) : high << (11 - bits);
        if (bits < 11 && view.count > 1)
            prefix |= view.words[view.count - 2] >> (53 + bits);
        near_unit = square_top == 1 ? prefix == 1024 : prefix >= 2046;
    }
    if (near_unit) {
        /* Within2^-10 of one, retain the complete radial offset before log1p. Outside this
         * interval, norm rounding contributes less than2^12 working ulps relatively to log(norm),
         * within the shared polynomial-ulp enclosure; ordinary guarded refinement also applies.
         * Even when a
         * rounded square differs from one, its discarded quadratic term can decide
         * the final logarithm's rounding. Exact products of the captured components
         * preserve that term instead of testing only whether the square rounded to one. */
        const numf_t *u = numf_top(z.r) >= 0 ? z.r : z.i, *v = u == z.r ? z.i : z.r;
        size_t source = numf_precision(u) > numf_precision(v) ? numf_precision(u) : numf_precision(v);
        size_t exact = source * 2 + 8;
        if (exact < p)
            exact = p;
        numf_t *values[5] = {numf_with_long(u, -1, NUMF_ADD, exact), numf_with_long(u, 1, NUMF_ADD, exact)};
        if (values[0] && values[1])
            values[2] = numf_binary(values[0], values[1], NUMF_MULTIPLY, exact);
        values[3] = numf_binary(v, v, NUMF_MULTIPLY, exact);
        if (values[2] && values[3])
            values[4] = numf_binary(values[2], values[3], NUMF_ADD, exact);
        if (values[4])
            result = eval(NUMF_LOG1P, values[4], p);
        numf_clear(values, 5);
    } else
        result = eval(NUMF_LOG, square, p);
    numf_free(square);
    return result;
}

static finite_pair_t logarithm(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    numf_t *log = log_norm(z, p);
    numf_t *r = numf_scaled_take(log, -1, false);
    numf_t *i = r ? numf_atan2_work(z.i, z.r, p) : NULL;
    return complete(r, i);
}

/* A caller with validated component views need not borrow and classify those same inputs again. */
static finite_pair_t square_root_from_norm(finite_pair_t z, numf_t *magnitude, size_t p,
                                            bool real_negative, bool imaginary_negative,
                                            size_t output_precision, bool *small_rounded)
{
    numf_t *v[6] = {magnitude};
    finite_pair_t result = {0};
    if (!v[0])
        return result;
    v[1] = numf_binary(v[0], z.r, real_negative ? NUMF_SUBTRACT : NUMF_ADD, p);
    v[2] = numf_scaled_take(v[1], -1, false);
    v[1] = NULL;
    v[3] = v[2] ? numf_sqrt(v[2], p) : NULL;
    if (v[3]) {
        /* The stable norm/root chain and captured numerator give less than 256 working ulps
         * of relative quotient error. Carry that bound through the final division so the smaller
         * component can round directly to its requested precision. Ambiguity keeps the old path. */
        int enclosed = output_precision >= 1024 ?
            numf_quotient_enclosed(z.i, v[3], p - 8, output_precision, v + 4) : 0;
        if (!enclosed)
            v[4] = numf_binary(z.i, v[3], NUMF_DIVIDE, p);
        if (small_rounded)
            *small_rounded = enclosed > 0;
        /* Exact scaling by one half commutes with nearest-even quotient rounding. Leave the
         * larger root unchanged and halve the smaller quotient rather than doubling/restoring it. */
        if (real_negative && imaginary_negative)
            v[3] = numf_scaled_take(v[3], 0, true);
        v[4] = numf_scaled_take(v[4], -1, real_negative && imaginary_negative);
        if (v[3] && v[4]) {
            result = real_negative ? (finite_pair_t){v[4], v[3]} : (finite_pair_t){v[3], v[4]};
            v[3] = v[4] = NULL;
        }
    }
    numf_clear(v, 6);
    return result;
}

/* General compositions retain a separately rounded norm and their established intermediate policy. */
static finite_pair_t square_root_parts(finite_pair_t z, size_t p, bool real_negative, bool imaginary_negative)
{
    return square_root_from_norm(z, norm(z, p), p, real_negative, imaginary_negative, 0, NULL);
}

/* The bounded exact norm selects its own supported significand and exponent spans, even at a
 * wider output precision. Other inputs retain the outer root certificate; extreme exponents
 * keep normalisation so squaring cannot overflow its exponent storage. */
static numf_t *root_work_norm(finite_pair_t z, const numf_view_t views[2], size_t precision)
{
    numf_t *result = NULL;
    int status = numf_hypot_bounded_views(views, views + 1, precision, &result);
    if (status)
        return result;
    if (precision <= 512)
        return numf_norm_views(views, 2, precision);
    __int128 real = numf_top(z.r), imaginary = numf_top(z.i);
    __int128 margin = (__int128)precision + 64;
    __int128 lower = (__int128)INT64_MIN + margin, upper = (__int128)INT64_MAX - margin;
    if (2 * real <= lower || 2 * imaginary <= lower || 2 * real >= upper || 2 * imaginary >= upper)
        return norm(z, precision);
    numf_t *square = norm_squared(z, precision);
    result = square ? numf_sqrt(square, precision) : NULL;
    numf_free(square);
    return result;
}

static finite_pair_t square_root(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    numf_view_t a, b;
    if (!numf_borrow(z.r, &a) || !numf_borrow(z.i, &b))
        return (finite_pair_t){0};
    if (!a.count && !b.count)
        return complete(numf_small(0, p), numf_with_precision(z.i, p));
    return square_root_parts(z, p, a.negative, b.negative);
}

static bool circular_pair(finite_pair_t z, size_t p, finite_pair_t *sine, finite_pair_t *cosine)
{
    numf_t *v[4] = {0};
    finite_pair_t s = {0}, c = {0};
    if (!valid(z) || !numf_sincos_work(z.r, p, v, v + 1))
        return false;
    bool ok = numf_sinhcosh_work(z.i, p, v + 2, v + 3);
    if (ok && sine) {
        s = complete(numf_binary(v[0], v[3], NUMF_MULTIPLY, p),
                     numf_binary(v[1], v[2], NUMF_MULTIPLY, p));
        ok = valid(s);
    }
    if (ok && cosine) {
        numf_t *imaginary = numf_binary(v[0], v[2], NUMF_MULTIPLY, p);
        numf_t *negative = numf_scaled_take(imaginary, 0, true);
        c = complete(numf_binary(v[1], v[3], NUMF_MULTIPLY, p), negative);
        ok = valid(c);
    }
    numf_clear(v, 4);
    if (!ok) {
        clear(&s);
        clear(&c);
        return false;
    }
    if (sine)
        *sine = s;
    if (cosine)
        *cosine = c;
    return true;
}

static finite_pair_t sine(finite_pair_t z, size_t p)
{
    finite_pair_t result = {0};
    circular_pair(z, p, &result, NULL);
    return result;
}

static finite_pair_t cosine(finite_pair_t z, size_t p)
{
    finite_pair_t result = {0};
    circular_pair(z, p, NULL, &result);
    return result;
}

/* tan(a+ib)=(sin(2a)+i*sinh(2b))/(cos(2a)+cosh(2b)). With |b|>=1/8 the positive
 * denominator exceeds0.03, avoiding cancellation between the generic complex quotient's large
 * numerator products. The upper coordinate bound keeps both doubled inputs inside the native
 * binary-reduction interval. Optional radii contain factor error, denominator cancellation and
 * final division; unsupported or uncertain bounds never certify the resulting approximation. */
static int tangent_analytic(finite_pair_t z, size_t p, finite_pair_t *result, unsigned radii[2])
{
    if (!valid(z) || p < 512)
        return 0;
    __int128 a = numf_top(z.r), b = numf_top(z.i);
    if (a < -17 || a > 7 || b < -2 || b > 7)
        return 0;
    numf_t *v[7] = {numf_scaled(z.r, 1, false, p), numf_scaled(z.i, 1, false, p)};
    finite_pair_t value = {0};
    bool ok = v[0] && v[1] && numf_sincos_work(v[0], p, v + 2, v + 3) &&
              numf_sinhcosh_work(v[1], p, v + 4, v + 5);
    if (ok)
        v[6] = numf_binary(v[3], v[5], NUMF_ADD, p);
    if (v[6])
        value = complete(numf_binary(v[2], v[6], NUMF_DIVIDE, p),
                          numf_binary(v[4], v[6], NUMF_DIVIDE, p));
    if (valid(value) && radii) {
        radii[0] = radii[1] = 0;
        __int128 denominator = numf_top(v[6]), growth = numf_top(v[5]);
        unsigned real = numf_pair_error_bits(a + 1, numf_top(v[2]), false, p);
        unsigned imaginary = numf_pair_error_bits(b + 1, numf_top(v[4]), true, p);
        __int128 largest = a > b ? a : b;
        unsigned radius = 14 + 64u - (unsigned)__builtin_clzll(p) +
                          (unsigned)(largest > 0 ? largest + 1 : 1) + 4;
        __int128 loss = growth > denominator ? growth - denominator : 0;
        if (denominator != INT64_MIN && loss <= UINT_MAX - radius - 3) {
            unsigned bound = radius + (unsigned)loss + 3;
            /* Relative denominator error below1/4 bounds reciprocal propagation by two;
             * eight times the larger factor budget contains that and the rounded division. */
            if (bound < p - 2 && real && imaginary) {
                radii[0] = (real > bound ? real : bound) + 3;
                radii[1] = (imaginary > bound ? imaginary : bound) + 3;
            }
        }
    }
    numf_clear(v, 7);
    if (!valid(value))
        return -1;
    *result = value;
    return 1;
}

static finite_pair_t tangent(finite_pair_t z, size_t p)
{
    /* Odd axis identities retain the source's signed zero before Cartesian cross-products can
     * cancel it. The hyperbolic rotation below shares both identities and their cheaper real work. */
    if (valid(z) && numf_is_zero(z.r))
        return complete(numf_with_precision(z.r, p), eval(NUMF_TANH, z.i, p));
    if (valid(z) && numf_is_zero(z.i))
        return complete(eval(NUMF_TAN, z.r, p), numf_with_precision(z.i, p));
    finite_pair_t s = {0}, c = {0}, result = {0};
    if (tangent_analytic(z, p, &result, NULL))
        return result;
    if (circular_pair(z, p, &s, &c))
        result = product(s, c, true, p);
    clear(&s);
    clear(&c);
    return result;
}

static bool hyperbolic_pair(finite_pair_t z, size_t p, finite_pair_t *sine_result, finite_pair_t *cosine_result)
{
    finite_pair_t rotated = {z.i, z.r}, s = {0}, c = {0};
    if (!circular_pair(rotated, p, sine_result ? &s : NULL, cosine_result ? &c : NULL))
        return false;
    if (sine_result) {
        numf_t *temporary = s.r;
        s.r = s.i;
        s.i = temporary;
    }
    if (cosine_result)
        c.i = numf_scaled_take(c.i, 0, true);
    if ((sine_result && !valid(s)) || (cosine_result && !valid(c))) {
        clear(&s);
        clear(&c);
        return false;
    }
    if (sine_result)
        *sine_result = s;
    if (cosine_result)
        *cosine_result = c;
    return true;
}

static finite_pair_t hyperbolic(finite_pair_t z, bool cosine_result, size_t p)
{
    finite_pair_t result = {0};
    hyperbolic_pair(z, p, cosine_result ? NULL : &result, cosine_result ? &result : NULL);
    return result;
}

static finite_pair_t hyperbolic_sine(finite_pair_t z, size_t p)
{
    return hyperbolic(z, false, p);
}

static finite_pair_t hyperbolic_cosine(finite_pair_t z, size_t p)
{
    return hyperbolic(z, true, p);
}

static finite_pair_t hyperbolic_tangent(finite_pair_t z, size_t p)
{
    finite_pair_t rotated = {z.i, z.r}, result = tangent(rotated, p);
    numf_t *temporary = result.r;
    result.r = result.i;
    result.i = temporary;
    return result;
}

/* Real-axis branches have structural zeros and a signed approach from either half-plane. Keeping
 * those zeros exact avoids non-terminating refinement of log(abs(sqrt(1-x*x)+i*x)) towards zero. */
static finite_pair_t axis_circular_inverse(finite_pair_t z, size_t p, bool cosine)
{
    numf_view_t real, imaginary;
    if (!numf_borrow(z.r, &real) || !numf_borrow(z.i, &imaginary))
        return (finite_pair_t){0};
    int saved_errno = errno;
    numf_t *r = eval(cosine ? NUMF_ACOS : NUMF_ASIN, z.r, p);
    if (r)
        return complete(r, numf_scaled(z.i, 0, cosine, p));
    if (errno != EDOM)
        return (finite_pair_t){0};
    errno = saved_errno;
    numf_t *magnitude = numf_scaled(z.r, 0, real.negative, numf_precision(z.r));
    numf_t *i = magnitude ? eval(NUMF_ACOSH, magnitude, p) : NULL;
    numf_free(magnitude);
    if (!i)
        return (finite_pair_t){0};
    i = numf_scaled_take(i, 0, imaginary.negative != cosine);
    if (cosine)
        r = real.negative ? numf_constant_work(NUMF_CONST_PI, p) : numf_small(0, p);
    else
        r = numf_scaled_take(numf_constant_work(NUMF_CONST_PI_2, p), 0, real.negative);
    return complete(r, i);
}

static finite_pair_t inverse_sine(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    numf_view_t imaginary;
    if (!numf_borrow(z.i, &imaginary))
        return (finite_pair_t){0};
    if (!imaginary.count)
        return axis_circular_inverse(z, p, false);
    numf_view_t real;
    if (!numf_borrow(z.r, &real))
        return (finite_pair_t){0};
    if (!real.count)
        return complete(numf_with_precision(z.r, p), eval(NUMF_ASINH, z.i, p));
    finite_pair_t one = unit(1, 0, p), zz = square_pair(z, p);
    finite_pair_t difference = sum(one, zz, true, p);
    finite_pair_t root = square_root(difference, p);
    finite_pair_t iz = complete(numf_scaled(z.i, 0, true, p), numf_with_precision(z.r, p));
    finite_pair_t argument = sum(iz, root, false, p), log = logarithm(argument, p), result = {0};
    if (valid(log))
        result = rotate_take(&log, 0, true);
    clear(&one);
    clear(&zz);
    clear(&difference);
    clear(&root);
    clear(&iz);
    clear(&argument);
    clear(&log);
    return result;
}

static finite_pair_t inverse_cosine(finite_pair_t z, size_t p)
{
    numf_view_t imaginary;
    if (valid(z) && numf_borrow(z.i, &imaginary) && !imaginary.count)
        return axis_circular_inverse(z, p, true);
    finite_pair_t s = inverse_sine(z, p), result = {0};
    numf_t *pi = numf_constant_work(NUMF_CONST_PI, p);
    numf_t *half = numf_take_scaled(&pi, -1, false);
    if (valid(s) && half)
        result = complete(numf_binary(half, s.r, NUMF_SUBTRACT, p), numf_take_scaled(&s.i, 0, true));
    numf_free(pi);
    numf_free(half);
    clear(&s);
    return result;
}

/* Keep a fixed distance from the logarithmic branch points without constructing comparison owners. */
static bool bounded_component(const numf_t *value)
{
    numf_view_t view;
    if (!numf_borrow(value, &view) || !view.count)
        return false;
    unsigned shift = (unsigned)__builtin_clzll(view.words[view.count - 1]);
    __int128 top = (__int128)view.scale + view.count * 64 - shift;
    if (top < 0)
        return true;
    if (top > 0)
        return false;
    uint64_t leading = view.words[view.count - 1] << shift;
    if (shift && view.count > 1)
        leading |= view.words[view.count - 2] >> (64 - shift);
    return leading < (UINT64_C(7) << 61);
}

/* Off the real axis, Re(atanh z)=sign(x)*log1p(4|x|/((1-|x|)^2+y^2))/4 and
 * Im(atanh z)=atan2(2y,(1-|x|)*(1+|x|)-y^2)/2. Positive sums keep the logarithm stable;
 * factoring the phase denominator also retains arbitrarily small distances from the unit endpoints. */
static finite_pair_t cartesian_atanh(finite_pair_t z, size_t p)
{
    numf_view_t source;
    if (!numf_borrow(z.r, &source))
        return (finite_pair_t){0};
    numf_t *v[11] = {numf_scaled(z.r, 0, source.negative, numf_precision(z.r)), numf_small(1, p)};
    finite_pair_t result = {0};
    if (!v[0] || !v[1] || !numf_replace(&v[2], numf_binary(v[1], v[0], NUMF_SUBTRACT, p)) ||
        !numf_replace(&v[2], numf_binary(v[2], v[2], NUMF_MULTIPLY, p)) ||
        !numf_replace(&v[3], numf_binary(z.i, z.i, NUMF_MULTIPLY, p)) ||
        !numf_replace(&v[4], numf_binary(v[2], v[3], NUMF_ADD, p)) ||
        !numf_replace(&v[5], numf_scaled(v[0], 2, false, p)) ||
        !numf_replace(&v[5], numf_binary(v[5], v[4], NUMF_DIVIDE, p)) ||
        !numf_replace(&v[6], eval(NUMF_LOG1P, v[5], p)) ||
        !numf_replace(&v[7], numf_binary(v[1], v[0], NUMF_SUBTRACT, p)) ||
        !numf_replace(&v[8], numf_with_long(v[0], 1, NUMF_ADD, p)) ||
        !numf_replace(&v[7], numf_binary(v[7], v[8], NUMF_MULTIPLY, p)) ||
        !numf_replace(&v[8], numf_binary(v[7], v[3], NUMF_SUBTRACT, p)) ||
        !numf_replace(&v[9], numf_scaled(z.i, 1, false, p)) ||
        !numf_replace(&v[10], numf_atan2_work(v[9], v[8], p)))
        goto finish;
    result = complete(numf_take_scaled(v + 6, -2, source.negative), numf_take_scaled(v + 10, -1, false));
finish:
    numf_clear(v, 11);
    return result;
}

static finite_pair_t inverse_tangent(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    numf_view_t imaginary;
    if (!numf_borrow(z.i, &imaginary))
        return (finite_pair_t){0};
    if (!imaginary.count)
        return complete(eval(NUMF_ATAN, z.r, p), numf_with_precision(z.i, p));
    numf_view_t real;
    if (!numf_borrow(z.r, &real))
        return (finite_pair_t){0};
    if (!real.count) {
        int saved_errno = errno;
        numf_t *i = eval(NUMF_ATANH, z.i, p);
        if (i)
            return complete(numf_with_precision(z.r, p), i);
        if (errno != EDOM)
            return (finite_pair_t){0};
        errno = saved_errno;
        /* acoth(y)=atanh(1/y) retains y-1 without first rounding the reciprocal to one. */
        i = eval(NUMF_ACOTH, z.i, p);
        numf_t *r = i ? numf_scaled_take(numf_constant_work(NUMF_CONST_PI_2, p), 0, real.negative) : NULL;
        return complete(r, i);
    }
    numf_t *negative = numf_scaled(z.i, 0, true, numf_precision(z.i));
    finite_pair_t rotated = {negative, z.r}, h = negative ? cartesian_atanh(rotated, p) : (finite_pair_t){0};
    numf_free(negative);
    finite_pair_t result = valid(h) ? rotate_take(&h, 0, true) : (finite_pair_t){0};
    clear(&h);
    return result;
}

static finite_pair_t inverse_hyperbolic_sine(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    numf_view_t imaginary;
    if (!numf_borrow(z.i, &imaginary))
        return (finite_pair_t){0};
    if (!imaginary.count)
        return complete(eval(NUMF_ASINH, z.r, p), numf_with_precision(z.i, p));
    numf_view_t r;
    if (!numf_borrow(z.r, &r))
        return (finite_pair_t){0};
    if (!r.count) {
        /* asinh(z)=i*asin(-i*z) retains the structural real zero and both sides of the imaginary cuts. */
        finite_pair_t rotated = complete(numf_clone(z.i), numf_scaled(z.r, 0, true, p));
        finite_pair_t inverse = inverse_sine(rotated, p), result = rotate_take(&inverse, 0, false);
        clear(&rotated);
        clear(&inverse);
        return result;
    }
    /* asinh(z)=-i*asin(i*z) shares the root/log propagation and avoids copying both coordinates.
     * Preserve every source bit in the one sign change; final rounding belongs to the outer family. */
    numf_t *negative = numf_scaled(z.i, 0, true, numf_precision(z.i));
    finite_pair_t rotated = {negative, z.r};
    finite_pair_t inverse = negative ? inverse_sine(rotated, p) : (finite_pair_t){0};
    finite_pair_t result = rotate_take(&inverse, 0, true);
    numf_free(negative);
    clear(&inverse);
    return result;
}

/* On the real axis, acosh is real above one, purely imaginary on [-1,1], and has
 * imaginary part +/-pi below minus one. Each zero and branch side is known exactly. */
static finite_pair_t axis_hyperbolic_cosine_inverse(finite_pair_t z, size_t p)
{
    numf_view_t imaginary;
    if (!numf_borrow(z.i, &imaginary))
        return (finite_pair_t){0};
    int saved_errno = errno;
    numf_t *r = eval(NUMF_ACOSH, z.r, p);
    if (r)
        return complete(r, numf_with_precision(z.i, p));
    if (errno != EDOM)
        return (finite_pair_t){0};
    errno = saved_errno;
    numf_t *i = eval(NUMF_ACOS, z.r, p);
    if (i)
        return complete(numf_small(0, p), numf_scaled_take(i, 0, imaginary.negative));
    if (errno != EDOM)
        return (finite_pair_t){0};
    errno = saved_errno;
    numf_t *positive = numf_scaled(z.r, 0, true, numf_precision(z.r));
    r = positive ? eval(NUMF_ACOSH, positive, p) : NULL;
    numf_free(positive);
    i = r ? numf_scaled_take(numf_constant_work(NUMF_CONST_PI, p), 0, imaginary.negative) : NULL;
    return complete(r, i);
}

/* In the certified open right quadrant, sqrt(z*z-1) has the same branch as
 * sqrt(z-1)*sqrt(z+1). One root chain replaces two and their wide complex product.
 * The caller establishes the separated input and output bounds before accepting its enclosure. */
static finite_pair_t inverse_hyperbolic_cosine_right(finite_pair_t z, size_t p)
{
    finite_pair_t square = square_pair(z, p), one = unit(1, 0, p);
    finite_pair_t radicand = sum(square, one, true, p), root = square_root(radicand, p);
    finite_pair_t argument = sum(z, root, false, p), result = logarithm(argument, p);
    clear(&square);
    clear(&one);
    clear(&radicand);
    clear(&root);
    clear(&argument);
    return result;
}

static finite_pair_t inverse_hyperbolic_cosine(finite_pair_t z, size_t p)
{
    numf_view_t imaginary;
    if (valid(z) && numf_borrow(z.i, &imaginary) && !imaginary.count)
        return axis_hyperbolic_cosine_inverse(z, p);
    finite_pair_t one = unit(1, 0, p), minus = sum(z, one, true, p), plus = sum(z, one, false, p);
    imaginary_zero_side(&minus, z, false, p);
    imaginary_zero_side(&plus, z, false, p);
    finite_pair_t a = square_root(minus, p), b = square_root(plus, p), roots = product(a, b, false, p);
    finite_pair_t argument = sum(z, roots, false, p), result = logarithm(argument, p);
    clear(&one);
    clear(&minus);
    clear(&plus);
    clear(&a);
    clear(&b);
    clear(&roots);
    clear(&argument);
    return result;
}

static finite_pair_t inverse_hyperbolic_tangent(finite_pair_t z, size_t p)
{
    numf_view_t real;
    if (!valid(z) || !numf_borrow(z.r, &real))
        return (finite_pair_t){0};
    if (!real.count)
        return complete(numf_with_precision(z.r, p), eval(NUMF_ATAN, z.i, p));
    numf_view_t imaginary;
    if (!numf_borrow(z.i, &imaginary))
        return (finite_pair_t){0};
    if (imaginary.count)
        return cartesian_atanh(z, p);
    finite_pair_t one = unit(1, 0, p), plus = sum(one, z, false, p), minus = sum(one, z, true, p);
    imaginary_zero_side(&plus, z, false, p);
    imaginary_zero_side(&minus, z, true, p);
    finite_pair_t a = logarithm(plus, p), b = logarithm(minus, p), difference = sum(a, b, true, p);
    finite_pair_t result = scale_take(&difference, -1, false);
    clear(&one);
    clear(&plus);
    clear(&minus);
    clear(&a);
    clear(&b);
    clear(&difference);
    return result;
}

static finite_pair_t log_one_plus(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    finite_pair_t axis = {0};
    int status = real_axis_work(z, NUMF_LOG1P, p, &axis);
    if (status)
        return axis;
    numf_view_t real;
    if (!numf_borrow(z.r, &real))
        return (finite_pair_t){0};
    /* Near -1, x*(x+2)+y*y rounds away (x+1)^2 before log1p sees it. Form the small
     * Cartesian offset itself when its norm stays safely below one. */
    if (real.negative && numf_top(z.i) <= -2) {
        finite_pair_t offset = complete(numf_with_long(z.r, 1, NUMF_ADD, p), numf_with_precision(z.i, p));
        if (!valid(offset))
            return offset;
        if (numf_top(offset.r) <= -2) {
            finite_pair_t result = logarithm(offset, p);
            clear(&offset);
            return result;
        }
        clear(&offset);
    }
    numf_t *v[6] = {numf_with_long(z.r, 2, NUMF_ADD, p)};
    finite_pair_t result = {0};
    v[1] = v[0] ? numf_binary(z.r, v[0], NUMF_MULTIPLY, p) : NULL;
    v[2] = numf_binary(z.i, z.i, NUMF_MULTIPLY, p);
    v[3] = v[1] && v[2] ? numf_binary(v[1], v[2], NUMF_ADD, p) : NULL;
    v[4] = eval(NUMF_LOG1P, v[3], p);
    v[5] = numf_with_long(z.r, 1, NUMF_ADD, p);
    if (v[4] && v[5])
        result = complete(numf_take_scaled(v + 4, -1, false), numf_atan2_work(z.i, v[5], p));
    numf_clear(v, 6);
    return result;
}

static finite_pair_t exponential_minus_one(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    numf_t *v[9] = {eval(NUMF_EXPM1, z.r, p), NULL, numf_scaled(z.i, -1, false, p)};
    v[1] = numf_top(z.r) <= 0 && v[0] ? numf_with_long(v[0], 1, NUMF_ADD, p) : eval(NUMF_EXP, z.r, p);
    finite_pair_t result = {0};
    if (!v[0] || !v[1] || !v[2] || !numf_sincos_work(v[2], p, v + 3, v + 4))
        goto done;
    /* One half-angle pair supplies both sin(y) and cos(y)-1 without an extra sine evaluation. */
    v[5] = numf_binary(v[3], v[3], NUMF_MULTIPLY, p);
    v[5] = numf_scaled_take(v[5], 1, false);
    v[6] = v[5] ? numf_with_long(v[5], 1, NUMF_SUBTRACT, p) : NULL;
    v[6] = numf_scaled_take(v[6], 0, true);
    v[7] = numf_binary(v[3], v[4], NUMF_MULTIPLY, p);
    v[7] = numf_scaled_take(v[7], 1, false);
    v[8] = v[6] ? numf_binary(v[0], v[6], NUMF_MULTIPLY, p) : NULL;
    if (v[8] && v[7])
        result = complete(numf_binary(v[8], v[5], NUMF_SUBTRACT, p),
                          numf_binary(v[1], v[7], NUMF_MULTIPLY, p));
done:
    numf_clear(v, 9);
    return result;
}

/* A separated-output enclosure measures absolute error, so bounded subtraction from one is cheap.
 * Near the real-zero curve this approximation is rejected; ordinary refinement retains the half-angle form. */
static finite_pair_t exponential_difference_separated(finite_pair_t z, size_t p)
{
    finite_pair_t result = exponential(z, p);
    if (!valid(result))
        return result;
    numf_t *real = numf_with_long(result.r, -1, NUMF_ADD, p);
    numf_free(result.r);
    result.r = real;
    if (!real)
        clear(&result);
    return result;
}

static finite_pair_t base_exponential(finite_pair_t z, numf_constant_t base, size_t p)
{
    numf_t *constant = numf_constant_work(base, p);
    finite_pair_t argument = valid(z) && constant ? complete(numf_binary(z.r, constant, NUMF_MULTIPLY, p),
        numf_binary(z.i, constant, NUMF_MULTIPLY, p)) : (finite_pair_t){0};
    finite_pair_t result = exponential(argument, p);
    numf_free(constant);
    clear(&argument);
    return result;
}

static finite_pair_t base_logarithm(finite_pair_t z, numf_constant_t base, size_t p)
{
    numf_t *constant = numf_constant_work(base, p);
    finite_pair_t log = logarithm(z, p), result = {0};
    if (constant && valid(log))
        result = complete(numf_binary(log.r, constant, NUMF_DIVIDE, p), numf_binary(log.i, constant, NUMF_DIVIDE, p));
    numf_free(constant);
    clear(&log);
    return result;
}

static finite_pair_t base_two_exp(finite_pair_t z, size_t p)
{
    return base_exponential(z, NUMF_CONST_LN2, p);
}

static finite_pair_t base_ten_exp(finite_pair_t z, size_t p)
{
    return base_exponential(z, NUMF_CONST_LN10, p);
}

static finite_pair_t base_two_log(finite_pair_t z, size_t p)
{
    return base_logarithm(z, NUMF_CONST_LN2, p);
}

static finite_pair_t base_ten_log(finite_pair_t z, size_t p)
{
    return base_logarithm(z, NUMF_CONST_LN10, p);
}

static finite_pair_t reciprocal_function(finite_pair_t z, complex_function_t function, size_t p)
{
    finite_pair_t forward = function(z, p), result = reciprocal(forward, p);
    clear(&forward);
    return result;
}

static finite_pair_t secant(finite_pair_t z, size_t p)
{
    return reciprocal_function(z, cosine, p);
}

static finite_pair_t cosecant(finite_pair_t z, size_t p)
{
    return reciprocal_function(z, sine, p);
}

static finite_pair_t cotangent(finite_pair_t z, size_t p)
{
    return reciprocal_function(z, tangent, p);
}

static finite_pair_t hyperbolic_secant(finite_pair_t z, size_t p)
{
    return reciprocal_function(z, hyperbolic_cosine, p);
}

static finite_pair_t hyperbolic_cosecant(finite_pair_t z, size_t p)
{
    return reciprocal_function(z, hyperbolic_sine, p);
}

static finite_pair_t hyperbolic_cotangent(finite_pair_t z, size_t p)
{
    return reciprocal_function(z, hyperbolic_tangent, p);
}

static finite_pair_t cube_root(finite_pair_t z, size_t p)
{
    if (valid(z) && numf_top(z.r) == INT64_MIN && numf_top(z.i) == INT64_MIN)
        return unit(0, 0, p);
    finite_pair_t logarithm_z = logarithm(z, p), argument = {0};
    if (valid(logarithm_z))
        argument = complete(numf_with_long(logarithm_z.r, 3, NUMF_DIVIDE, p),
                            numf_with_long(logarithm_z.i, 3, NUMF_DIVIDE, p));
    finite_pair_t result = exponential(argument, p);
    clear(&logarithm_z);
    clear(&argument);
    return result;
}

/* For real |x|<1, acosh(1/|x|)=asech(|x|) retains x's endpoint distance. The input's
 * signed imaginary zero selects the cut after reciprocal conjugation, without constructing 1/x.
 * The component kernel and constant retain separate rounding decisions. */
static int reciprocal_real_circular_axis(const numf_t *source, bool imaginary_negative, bool cosine,
                                          bool rounded_component, size_t p, finite_pair_t *result)
{
    numf_view_t real;
    if (!source || !numf_borrow(source, &real))
        return -1;
    if (!real.count)
        return 0;
    int saved = errno;
    numf_t *owned = real.negative ? numf_scaled(source, 0, true, numf_precision(source)) : NULL;
    const numf_t *magnitude = real.negative ? owned : source;
    numf_t *height = magnitude ? (rounded_component ? numf_elementary(NUMF_ASECH, magnitude, p) :
                                                      eval(NUMF_ASECH, magnitude, p)) : NULL;
    numf_free(owned);
    if (!height) {
        if (errno == EDOM) {
            errno = saved;
            return 0;
        }
        return -1;
    }
    bool negative = reciprocal_zero_negative(real.negative, imaginary_negative) != cosine;
    height = numf_scaled_take(height, 0, negative);
    numf_t *angle = cosine ? (real.negative ? numf_constant_work(NUMF_CONST_PI, p) : numf_small(0, p)) :
                            numf_constant_work(real.negative ? NUMF_CONST_NEG_PI_2 : NUMF_CONST_PI_2, p);
    *result = complete(angle, height);
    return valid(*result) ? 1 : -1;
}

static int reciprocal_circular_axis(finite_pair_t z, bool cosine, size_t p, finite_pair_t *result)
{
    numf_view_t imaginary;
    if (!valid(z) || !numf_borrow(z.i, &imaginary)) return -1;
    return imaginary.count ? 0 : reciprocal_real_circular_axis(z.r, imaginary.negative, cosine, false, p, result);
}

/* On the bounded real interval acoth(x)=atanh(x)+/-i*pi/2. Its exact-axis sign follows
 * the established Cartesian reciprocal's zero arithmetic. Non-zero imaginary parts retain
 * their ordinary continuation; each public component keeps its own rounding decision. */
static int reciprocal_real_hyperbolic_axis(const numf_t *source, bool imaginary_negative,
                                           bool rounded_component, size_t p, finite_pair_t *result)
{
    numf_view_t real;
    if (!source || !numf_borrow(source, &real))
        return -1;
    if (!real.count || !bounded_component(source))
        return 0;
    numf_t *coordinate = rounded_component ? numf_elementary(NUMF_ATANH, source, p) : eval(NUMF_ATANH, source, p);
    numf_t *angle = coordinate ? numf_constant_work(reciprocal_zero_negative(real.negative, imaginary_negative) ?
                                    NUMF_CONST_NEG_PI_2 : NUMF_CONST_PI_2, p) : NULL;
    *result = complete(coordinate, angle);
    return valid(*result) ? 1 : -1;
}

static finite_pair_t inverse_reciprocal(finite_pair_t z, complex_function_t operation,
                                        numf_math_t real_operation, size_t p)
{
    finite_pair_t axis = {0};
    int status = real_axis_work(z, real_operation, p, &axis);
    if (status)
        return axis;
    if (real_operation == NUMF_ASEC || real_operation == NUMF_ACOSEC) {
        status = reciprocal_circular_axis(z, real_operation == NUMF_ASEC, p, &axis);
        if (status)
            return axis;
    }
    finite_pair_t argument = reciprocal(z, p), result = operation(argument, p);
    clear(&argument);
    return result;
}

static finite_pair_t inverse_secant(finite_pair_t z, size_t p)
{
    return inverse_reciprocal(z, inverse_cosine, NUMF_ASEC, p);
}

static finite_pair_t inverse_cosecant(finite_pair_t z, size_t p)
{
    return inverse_reciprocal(z, inverse_sine, NUMF_ACOSEC, p);
}

static finite_pair_t inverse_cotangent(finite_pair_t z, size_t p)
{
    if (!valid(z))
        return (finite_pair_t){0};
    numf_view_t imaginary;
    if (!numf_borrow(z.i, &imaginary))
        return (finite_pair_t){0};
    if (!imaginary.count)
        return complete(eval(NUMF_ACOT, z.r, p), numf_small(0, p));
    if (bounded_component(z.r) && bounded_component(z.i)) {
        /* Within the branch-free central rectangle, acot(z)=pi/2-atan(z). */
        finite_pair_t tangent = inverse_tangent(z, p), result = {0};
        const numf_t *half_pi = numf_constant_borrow(NUMF_CONST_PI_2, p);
        if (valid(tangent) && half_pi)
            result = complete(numf_binary(half_pi, tangent.r, NUMF_SUBTRACT, p),
                              numf_scaled(tangent.i, 0, true, p));
        clear(&tangent);
        return result;
    }
    finite_pair_t i = unit(0, 1, p), plus = sum(z, i, false, p), minus = sum(z, i, true, p);
    finite_pair_t upper = logarithm(plus, p), lower = logarithm(minus, p);
    finite_pair_t difference = sum(upper, lower, true, p), result = rotate_take(&difference, -1, true);
    clear(&i);
    clear(&plus);
    clear(&minus);
    clear(&upper);
    clear(&lower);
    clear(&difference);
    return result;
}

static finite_pair_t inverse_hyperbolic_secant(finite_pair_t z, size_t p)
{
    return inverse_reciprocal(z, inverse_hyperbolic_cosine, NUMF_ASECH, p);
}

static finite_pair_t inverse_hyperbolic_cosecant(finite_pair_t z, size_t p)
{
    numf_view_t real;
    if (!valid(z) || !numf_borrow(z.r, &real))
        return (finite_pair_t){0};
    if (!real.count) {
        numf_view_t imaginary;
        if (!numf_borrow(z.i, &imaginary))
            return (finite_pair_t){0};
        /* At z=i*y, the angle is -sign(y)*acosec(|y|) outside the cuts, or -sign(y)*pi/2
         * on them. The cut height is asech(|y|); the reciprocal's real zero selects its sign. */
        numf_t *magnitude = numf_scaled(z.i, 0, imaginary.negative, numf_precision(z.i));
        int saved = errno;
        numf_t *angle = magnitude ? eval(NUMF_ACOSEC, magnitude, p) : NULL, *height = NULL;
        if (angle)
            height = numf_small(0, p);
        else if (magnitude && errno == EDOM) {
            errno = saved;
            height = eval(NUMF_ASECH, magnitude, p);
            angle = height ? numf_constant_work(NUMF_CONST_PI_2, p) : NULL;
        }
        numf_free(magnitude);
        return complete(numf_scaled_take(height, 0, real.negative && imaginary.negative),
                        numf_scaled_take(angle, 0, !imaginary.negative));
    }
    return inverse_reciprocal(z, inverse_hyperbolic_sine, NUMF_ACOSECH, p);
}

static finite_pair_t inverse_hyperbolic_cotangent(finite_pair_t z, size_t p)
{
    finite_pair_t axis = {0};
    numf_view_t imaginary;
    if (!valid(z) || !numf_borrow(z.i, &imaginary))
        return axis;
    if (!imaginary.count) {
        int status = reciprocal_real_hyperbolic_axis(z.r, imaginary.negative, false, p, &axis);
        if (status)
            return axis;
    }
    int status = real_axis_work(z, NUMF_ACOTH, p, &axis);
    if (status)
        return axis;
    if (valid(z) && bounded_component(z.r) && bounded_component(z.i)) {
        /* The off-axis continuation differs from atanh(z) by the signed half-period. */
        finite_pair_t result = cartesian_atanh(z, p);
        const numf_t *half_pi = numf_constant_borrow(NUMF_CONST_PI_2, p);
        if (!valid(result) || !half_pi ||
            !numf_replace(&result.i, numf_binary(result.i, half_pi,
                                                imaginary.negative ? NUMF_ADD : NUMF_SUBTRACT, p)))
            clear(&result);
        return result;
    }
    finite_pair_t argument = reciprocal(z, p), result = {0};
    numf_view_t real, reciprocal_imaginary;
    if (valid(argument) && numf_borrow(z.r, &real) && real.count &&
        numf_borrow(z.i, &imaginary) && !imaginary.count && numf_top(z.r) <= 0 &&
        numf_borrow(argument.i, &reciprocal_imaginary)) {
        /* For real |x|<1 the real part is atanh(x); the ordinary reciprocal fixes the cut's zero side. */
        result = complete(eval(NUMF_ATANH, z.r, p),
                          numf_scaled_take(numf_constant_work(NUMF_CONST_PI, p), -1,
                                           reciprocal_imaginary.negative));
    } else if (valid(argument))
        result = inverse_hyperbolic_tangent(argument, p);
    clear(&argument);
    return result;
}

static const complex_function_t functions[NUMF_MATH_COUNT] = {
    [NUMF_EXP]       = exponential,
    [NUMF_EXPM1]     = exponential_minus_one,
    [NUMF_EXP2]      = base_two_exp,
    [NUMF_EXP10]     = base_ten_exp,
    [NUMF_LOG]       = logarithm,
    [NUMF_LOG1P]     = log_one_plus,
    [NUMF_LOG2]      = base_two_log,
    [NUMF_LOG10]     = base_ten_log,
    [NUMF_SIN]       = sine,
    [NUMF_COS]       = cosine,
    [NUMF_TAN]       = tangent,
    [NUMF_ASIN]      = inverse_sine,
    [NUMF_ACOS]      = inverse_cosine,
    [NUMF_ATAN]      = inverse_tangent,
    [NUMF_SEC]       = secant,
    [NUMF_COSEC]     = cosecant,
    [NUMF_COT]       = cotangent,
    [NUMF_SINH]      = hyperbolic_sine,
    [NUMF_COSH]      = hyperbolic_cosine,
    [NUMF_TANH]      = hyperbolic_tangent,
    [NUMF_ASINH]     = inverse_hyperbolic_sine,
    [NUMF_ACOSH]     = inverse_hyperbolic_cosine,
    [NUMF_ATANH]     = inverse_hyperbolic_tangent,
    [NUMF_SECH]      = hyperbolic_secant,
    [NUMF_COSECH]    = hyperbolic_cosecant,
    [NUMF_COTH]      = hyperbolic_cotangent,
    [NUMF_MATH_SQRT] = square_root,
    [NUMF_CUBRT]     = cube_root,
    [NUMF_ASEC]      = inverse_secant,
    [NUMF_ACOSEC]    = inverse_cosecant,
    [NUMF_ACOT]      = inverse_cotangent,
    [NUMF_ASECH]     = inverse_hyperbolic_secant,
    [NUMF_ACOSECH]   = inverse_hyperbolic_cosecant,
    [NUMF_ACOTH]     = inverse_hyperbolic_cotangent,
};

/* Enclosing families share the ordinary elementary table and retain their own final error policy. */
bool numc_elementary_work_parts(const numf_t *real, const numf_t *imaginary, numf_math_t operation,
                                size_t working, numf_t **real_result, numf_t **imaginary_result)
{
    if (!real || !imaginary || !real_result || !imaginary_result || real_result == imaginary_result ||
        (unsigned)operation >= NUMF_MATH_COUNT || !functions[operation] || !num_precision_valid(working)) {
        errno = EINVAL;
        return false;
    }
    finite_pair_t input = {(numf_t *)real, (numf_t *)imaginary};
    finite_pair_t result = functions[operation](input, working);
    if (!valid(result)) {
        clear(&result);
        return false;
    }
    *real_result = result.r;
    *imaginary_result = result.i;
    return true;
}

/* Keep atan2's relative radius separate from the logarithmic norm, including tiny phases. */
int numc_logarithm_component_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                                         numf_t **result, __int128 error[2])
{
    if (!real || !imaginary || !result || !error || !num_precision_valid(working)) {
        errno = EINVAL;
        return -1;
    }
    finite_pair_t input = {(numf_t *)real, (numf_t *)imaginary}, value = logarithm(input, working);
    if (!valid(value)) { clear(&value); return -1; }
    __int128 real_top = numf_top(value.r), imaginary_top = numf_top(value.i);
    bool axis = numf_is_zero(imaginary) && !numf_signbit(real) && !numf_is_zero(real) && numf_is_zero(value.i);
    bool bounded = real_top >= -8 && (axis || !numf_is_zero(value.i));
    if (bounded) {
        unsigned levels = 64u - (unsigned)__builtin_clzll(working);
        error[0] = real_top - working + 20 + levels;
        error[1] = axis ? INT64_MIN : imaginary_top - working + 16 + levels;
    }
    result[0] = value.r; result[1] = value.i;
    return bounded ? 1 : 0;
}

/* Existing compound families retain their common-radius admission and arithmetic unchanged. */
int numc_logarithm_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                               numf_t **result, __int128 *error)
{
    if (!error) { errno = EINVAL; return -1; }
    __int128 component_error[2];
    int status = numc_logarithm_component_work_parts(real, imaginary, working, result, component_error);
    if (status < 1) return status;
    __int128 real_top = numf_top(result[0]), imaginary_top = numf_top(result[1]);
    bool axis = numf_is_zero(imaginary) && !numf_signbit(real) && !numf_is_zero(real) && numf_is_zero(result[1]);
    bool positive_sector = !numf_signbit(real) && numf_top(real) >= 5 && imaginary_top >= -64 &&
                           numf_top(imaginary) <= numf_top(real) - 2;
    if (imaginary_top < -8 && !axis && !positive_sector) return 0;
    *error = (real_top > imaginary_top ? real_top : imaginary_top) - working +
             20 + 64u - (unsigned)__builtin_clzll(working);
    return 1;
}

/* Two error-free sums and fused product residuals retain x-r*r+i*i through its large cancellation. */
static double short_root_residual(double x, double real, double imaginary)
{
    double a = real * real, b = imaginary * imaginary;
    double difference = x - a, virtual_a = difference - x;
    double difference_error = (x - (difference - virtual_a)) + (-a - virtual_a);
    double sum = difference + b, virtual_b = sum - difference;
    double sum_error = (difference - (sum - virtual_b)) + (b - virtual_b);
    double product_error = fma(imaginary, imaginary, -b) - fma(real, real, -a);
    return sum + ((difference_error + sum_error) + product_error);
}

/* For exact binary64 components with exponents within +/-100, the positive-square formula has no
 * cancellation, overflow or subnormal intermediate. Its binary64 seed is within eight relative ulps.
 * One complex Newton correction uses the cancelled real residual and a single fused imaginary residual.
 * Seed error squared, residual rounding and correction division contribute below 2048*2^-106 relative
 * error to each component, including widely separated component exponents. Fast two-sums retain the
 * correction's low bits. A deliberately wider 2^-88 enclosure also includes capture
 * rounding. Only identical endpoint rounding is accepted; an ambiguous midpoint uses the exact-word
 * route below. This is a precision/range dispatch, not a tolerance that suppresses small components. */
static int short_square_root_enclosed(const numc_t *value, size_t precision, finite_pair_t *result)
{
    if (FLT_EVAL_METHOD != 0 || precision > 80 || fegetround() != FE_TONEAREST)
        return 0;
    const numr_t *real = numc_component(value, NUMC_REAL), *imaginary = numc_component(value, NUMC_IMAGINARY);
    if (numr_kind(real) != NUMR_FLOAT || numr_kind(imaginary) != NUMR_FLOAT)
        return 0;
    numf_view_t a, b;
    if (!numr_borrow_float(real, &a) || !numr_borrow_float(imaginary, &b))
        return -1;
    if (!a.qfloat || !b.qfloat || !a.count || !b.count || a.count != 1 || b.count != 1)
        return 0;
    int64_t x_top = a.scale + 64 - (unsigned)__builtin_clzll(a.words[0]);
    int64_t y_top = b.scale + 64 - (unsigned)__builtin_clzll(b.words[0]);
    if (x_top < -100 || x_top > 100 || y_top < -100 || y_top > 100)
        return 0;
    double x = ldexp((double)a.words[0], (int)a.scale), y = ldexp((double)b.words[0], (int)b.scale);
    double norm = sqrt(fma(x, x, y * y));
    double large_seed = sqrt(.5 * (norm + x)), small_seed = y / (2 * large_seed);
    double real_residual = short_root_residual(x, large_seed, small_seed);
    double imaginary_residual = fma(-2 * large_seed, small_seed, y);
    double denominator = 2 * (large_seed * large_seed + small_seed * small_seed);
    double large_correction = fma(real_residual, large_seed, imaginary_residual * small_seed) / denominator;
    double small_correction = fma(imaginary_residual, large_seed, -real_residual * small_seed) / denominator;
    double large_sum = large_seed + large_correction, small_sum = small_seed + small_correction;
    qfloat_t large = {large_sum, large_correction - (large_sum - large_seed)};
    qfloat_t small = {small_sum, small_correction - (small_sum - small_seed)};
    qfloat_t r = a.negative ? small : large, i = a.negative ? large : small;
    if (b.negative) {
        i.hi = -i.hi;
        i.lo = -i.lo;
    }
    finite_pair_t rounded = {0};
    int real_status = numf_round_qfloat_interval(r, 88, precision, &rounded.r);
    int imaginary_status = real_status > 0 ? numf_round_qfloat_interval(i, 88, precision, &rounded.i) : real_status;
    int status = real_status < 0 || imaginary_status < 0 ? -1 : real_status && imaginary_status;
    if (status > 0)
        *result = rounded;
    else
        clear(&rounded);
    return status;
}

/* The stable square-root formula has no subtractive cancellation. With u=2^-working, rounded
 * input components have relative error <=u; squares and their non-negative sum have error <5u.
 * Both square roots and the non-negative sum with |real| give <8u in the larger component;
 * recovering the smaller component by division gives <12u. A 32-ulp radius around each
 * approximation therefore encloses both exact components, including initial input rounding.
 * Axis inputs have exact zero components and retain the separate signed-zero fallback. */
static int square_root_enclosed(const numc_t *value, numf_math_t operation, size_t precision, finite_pair_t *result)
{
    (void)operation;
    int status = short_square_root_enclosed(value, precision, result);
    if (status)
        return status;
    /* Keep twenty to twenty-four guard bits without crossing an unnecessary word boundary.
     * When twelve guards retain the bounded 118-bit root kernel but twenty-four would miss it,
     * try that cheaper kernel first. The same 32-ulp enclosure decides acceptance; the smaller
     * margin can only cause ordinary fallback, never acceptance of an unresolved endpoint. */
    unsigned guard = 64 - (unsigned)(precision % 64);
    if (guard < 20 || guard > 24)
        guard = 24;
    if (precision + 12 <= 118 && precision + guard > 118)
        guard = 12;
    if (!num_precision_valid(precision + guard))
        return 0;
    size_t working = precision + guard;
    finite_pair_t owned = {0}, input = input_pair(value, operation, working, &owned);
    if (!valid(input)) {
        clear(&owned);
        return -1;
    }
    numf_view_t views[2];
    if (!numf_borrow(input.r, views) || !numf_borrow(input.i, views + 1)) {
        clear(&owned);
        return -1;
    }
    if (!views[1].count) {
        clear(&owned);
        return 0;
    }
    /* With u=2^-working, captured coordinates contribute at most u relatively. Two rounded
     * squares and their positive sum contribute below4u, hence the norm below3u. Adding |x|,
     * halving exactly and taking the second root leave the large component below4u; division
     * gives the small component below6u. The retained32u endpoint enclosure covers both. */
    numf_t *magnitude = root_work_norm(input, views, working);
    bool small_rounded = false;
    finite_pair_t evaluated = square_root_from_norm(input, magnitude, working,
                                                    views[0].negative, views[1].negative,
                                                    precision, &small_rounded), rounded = {0};
    clear(&owned);
    status = -1;
    if (valid(evaluated)) {
        int real;
        if (small_rounded && views[0].negative) {
            rounded.r = evaluated.r;
            evaluated.r = NULL;
            real = 1;
        } else
            real = numf_round_relative(evaluated.r, 5, precision, &rounded.r);
        int imaginary = real;
        if (real > 0) {
            if (small_rounded && !views[0].negative) {
                rounded.i = evaluated.i;
                evaluated.i = NULL;
            } else
                imaginary = numf_round_relative(evaluated.i, 5, precision, &rounded.i);
        }
        status = real < 0 || imaginary < 0 ? -1 : real && imaginary;
    }
    clear(&evaluated);
    if (status > 0)
        *result = rounded;
    else
        clear(&rounded);
    return status;
}

/* Away from zero in either output component, norm rounding perturbs log(norm)/2 by less than
 * 16*u absolutely. The reduced logarithm and anchored atan2 contribute below 128*p*u relatively.
 * Requiring both magnitudes >=2^-9 bounds conversion of absolute to relative error by 512.
 * A 2^18*p-ulp radius covers all these terms and rounded source components. Near the unit circle,
 * axes and output zeros decline to the cancellation-aware ordinary refinement path.
 * For bounded atan/atanh, every logarithmic norm is at least 1/64 and all inputs have magnitude below
 * two. The Cartesian formula uses positive sums and atan2; its absolute error is below 2^14*p*u.
 * Requiring output components >=2^-9 converts this to <2^23*p*u relative error. The larger 2^24*p-ulp
 * enclosure includes input rounding and the real logarithm/atan anchor error. */
/* On5/4<=Re(z)<8/3 and1/8<=|Im(z)|<1, w=z*z-1 has |Im(w)|>=5/16 and |w|<10.
 * Its principal root is in the same quadrant as z, so its sum with z cannot cancel.
 * The logarithm argument has real part above5/4 and modulus below6. Its branch agrees
 * with sqrt(z-1)*sqrt(z+1). Source rounding and the short square perturb w by less than64*u;
 * the root derivative has magnitude below one. The root and final sum contribute below 2^12*u
 * absolute error, including their rounded norms. No near-zero radicand or logarithm is admitted.
 * Log/atan2 propagation contributes less than 2^16*working*u. Requiring output components >=2^-9
 * is covered by the shared 2^24*working-ulp radius. Axes and branch-point neighbourhoods decline. */
static bool acosh_enclosure_domain(finite_pair_t z)
{
    numf_view_t real;
    if (!numf_borrow(z.r, &real) || real.negative || !real.count)
        return false;
    __int128 top = numf_top(z.r);
    if (top != 1 && top != 2) return false;
    unsigned shift = (unsigned)__builtin_clzll(real.words[real.count - 1]);
    uint64_t leading = real.words[real.count - 1] << shift;
    if (shift && real.count > 1)
        leading |= real.words[real.count - 2] >> (64 - shift);
    __int128 imaginary = numf_top(z.i);
    bool admitted_real = top == 1 ? leading >= (UINT64_C(5) << 61) : leading <= (UINT64_C(5) << 61);
    return admitted_real && imaginary >= -2 && imaginary <= 0;
}

static bool cartesian_enclosure_domain(finite_pair_t z)
{
    return bounded_component(z.r) && bounded_component(z.i);
}

static bool root_enclosure_domain(finite_pair_t z)
{
    return numf_top(z.r) <= 2 && numf_top(z.i) <= 2;
}

/* Elementary compositions and inverse profiles share one finite evaluation and final endpoint policy. */
static int composite_parts_enclosed(finite_pair_t input, complex_function_t evaluate, size_t working,
                                     size_t precision, unsigned radius, finite_pair_t *result)
{
    finite_pair_t evaluated = valid(input) ? evaluate(input, working) : (finite_pair_t){0}, rounded = {0};
    int status = -1;
    if (valid(evaluated)) {
        status = 0;
        if (numf_top(evaluated.r) >= -8 && numf_top(evaluated.i) >= -8) {
            int real = numf_round_relative(evaluated.r, radius, precision, &rounded.r);
            int imaginary = real > 0 ? numf_round_relative(evaluated.i, radius, precision, &rounded.i) : real;
            status = real < 0 || imaginary < 0 ? -1 : real && imaginary;
        }
    }
    clear(&evaluated);
    if (status > 0)
        *result = rounded;
    else
        clear(&rounded);
    return status;
}

/* Reciprocal inverses additionally require both Cartesian input magnitudes in [1/64,7/8).
 * The reciprocal modulus is below46 and its distances from the real and imaginary branch points
 * exceed0.01. Square-root/log arguments have magnitude below100; conjugate-factor identities bound
 * a cancelling logarithm argument below by1/100. The root, product and logarithm propagation,
 * conversion to relative errors for outputs >=2^-9, and native series error fit below2^40*working
 * ulps. A wider enclosure is used for these compositions; ambiguous endpoint roundings still refine. */
/* For asin/acos/asinh with Cartesian magnitudes in [1/64,4), |Im(1+/-z*z)|>=1/2048 and
 * |1+/-z*z|<33. The principal root derivative is bounded by32. In asin's logarithm argument, the conjugate
 * factor identity (sqrt(1-z*z)+i*z)*(sqrt(1-z*z)-i*z)=1 bounds its modulus below by1/12.
 * Asinh uses the same sine inverse after a Cartesian rotation, retaining the same1/12 lower bound. Product/root
 * propagation is below2^16*u, and root/log/argument propagation is below2^28*working*u. The wide AGM
 * logarithm keeps the same128*working seed budget. Requiring both output magnitudes >=2^-9
 * leaves the shared wider2^40*working relative-ulp radius conservative. Axes, tiny components and
 * branch-point neighbours decline; equal rounding of both error endpoints is still required.
 * For Cartesian atan/atanh on the same rectangle, the positive denominator is at least1/4096,
 * its log1p argument is below65536, and the phase numerator has magnitude at least1/32.
 * Factored endpoint differences keep their relative error; product, quotient, log1p and atan2
 * propagation stays below2^28*working absolute ulps and fits the same final separated-output radius.
 * On the same rectangle, log1p's shifted norm is at least1/4096 because |Im(z)|>=1/64. The factored
 * real norm, log1p and phase propagation also stay below2^28*working absolute ulps. For expm1,
 * |Re(z)|,|Im(z)|<4 bound exponential growth by exp(4)<55 and every half-angle factor by one.
 * Shared expm1 and half-angle reconstruction contribute below2^20*working absolute ulps. Conversion
 * to relative error for outputs >=2^-9 fits the same2^40*working radius; cancellations decline. */
static int composite_enclosed(const numc_t *value, numf_math_t operation, size_t precision, finite_pair_t *result)
{
    enum {DIRECT, CARTESIAN_INVERSE, RECIPROCAL_INVERSE, HYPERBOLIC_COSINE_INVERSE,
          SEPARATED_CARTESIAN, EXPONENTIAL_DIFFERENCE};
    static const unsigned char policies[NUMF_MATH_COUNT] = {
        [NUMF_LOG1P]   = SEPARATED_CARTESIAN,
        [NUMF_EXPM1]   = EXPONENTIAL_DIFFERENCE,
        [NUMF_ASIN]    = SEPARATED_CARTESIAN,
        [NUMF_ACOS]    = SEPARATED_CARTESIAN,
        [NUMF_ATAN]    = SEPARATED_CARTESIAN,
        [NUMF_ASINH]   = SEPARATED_CARTESIAN,
        [NUMF_ATANH]   = SEPARATED_CARTESIAN,
        [NUMF_ACOSH]   = HYPERBOLIC_COSINE_INVERSE,
        [NUMF_ASEC]    = RECIPROCAL_INVERSE,
        [NUMF_ACOSEC]  = RECIPROCAL_INVERSE,
        [NUMF_ACOT]    = CARTESIAN_INVERSE,
        [NUMF_ASECH]   = RECIPROCAL_INVERSE,
        [NUMF_ACOSECH] = RECIPROCAL_INVERSE,
        [NUMF_ACOTH]   = CARTESIAN_INVERSE,
    };
    unsigned policy = policies[operation];
    static bool (*const domains[])(finite_pair_t) = {
        [DIRECT]                    = NULL,
        [CARTESIAN_INVERSE]          = cartesian_enclosure_domain,
        [RECIPROCAL_INVERSE]         = cartesian_enclosure_domain,
        [HYPERBOLIC_COSINE_INVERSE]  = acosh_enclosure_domain,
        [SEPARATED_CARTESIAN]        = root_enclosure_domain,
        [EXPONENTIAL_DIFFERENCE]     = root_enclosure_domain,
    };
    bool composed = policy != DIRECT;
    bool difference = policy == EXPONENTIAL_DIFFERENCE;
    bool separated = policy == RECIPROCAL_INVERSE || policy == SEPARATED_CARTESIAN || difference;
    /* Logarithms and bounded Cartesian/root inverses retain their propagated radius with the guarded
     * wide real kernels. The other compositions retain their established precision limits.
     * All separated-zero, input-domain and exact endpoint checks remain mandatory. */
    if (policy != DIRECT && policy != CARTESIAN_INVERSE && policy != SEPARATED_CARTESIAN &&
        !difference && precision > 8100)
        return 0;
    unsigned extra = 64u - (unsigned)__builtin_clzll(precision);
    size_t working = precision + extra + (difference ? 40 : separated ? 64 : composed ? 48 : 40);
    if (!num_precision_valid(working)) {
        errno = EOVERFLOW;
        return -1;
    }
    unsigned radius = 64u - (unsigned)__builtin_clzll(working) +
                      (difference ? 30 : separated ? 40 : composed ? 24 : 18);
    finite_pair_t owned = {0}, input = input_pair(value, operation, working, &owned);
    bool outside = valid(input) && domains[policy] && !domains[policy](input);
    if (valid(input) && separated && (numf_top(input.r) < -5 || numf_top(input.i) < -5))
        outside = true;
    if (outside) {
        clear(&owned);
        return 0;
    }
    complex_function_t evaluator = difference ? exponential_difference_separated :
        policy == HYPERBOLIC_COSINE_INVERSE ? inverse_hyperbolic_cosine_right : functions[operation];
    int status = composite_parts_enclosed(input, evaluator, working, precision, radius, result);
    clear(&owned);
    return status;
}

/* Convert a shared absolute growth budget into one component's explicit relative enclosure. */
static int round_product_component(const numf_t *value, __int128 largest, unsigned radius,
                                    size_t precision, numf_t **result)
{
    __int128 top = numf_top(value);
    if (top == INT64_MIN || largest - top > UINT_MAX - radius)
        return 0;
    return numf_round_relative(value, radius + (unsigned)(largest - top), precision, result);
}

/* For non-zero |real|,|imaginary|<1, the circular factors have |cos|>0.54 and hyperbolic
 * factors have |cosh|>=1. Reduced series and the bounded exponential reconstructions each
 * contribute <128*p*u relative error, including input rounding. Product recombination has
 * no near-zero subtraction. Tangent's real quotient numerator has cancellation factor
 * cosh(2*imaginary)<4, and its denominator stays above cos(2)+1>0.58; Cartesian rotation
 * gives the same bound for tanh. A 2^14*p-ulp radius contains these propagated errors.
 * Twenty-four guard bits plus the requested budget's bit length leave several further bits
 * beyond that radius. Wide paired factors use the same relative bound with additional internal
 * reconstruction guards. Forward trigonometric products and quotients therefore retain this enclosure
 * above the former width cap. Exponential-only work keeps its separate bounded-width policy.
 * For moderate product families, at least one circular factor has magnitude >=sqrt(1/2).
 * Also tanh(|h|)>=min(1/4,|h|/2), so the larger of the two Cartesian outputs bounds cosh(h)
 * within four bits plus max(0,-top(h)). The common pair error and source perturbation therefore
 * have an absolute growth bound; each component adds its distance below that larger output.
 * Quotients retain the reduced interval because their internal products can cancel separately.
 * Reciprocal forwards add two non-negative squares and divide each coordinate by their sum.
 * A relative perturbation E in either forward coordinate changes that sum by less than 3E
 * and either quotient by less than 8E, including rounded products and division. The wider
 * 64-fold radius includes this propagation and the tangent reconstruction; eight extra guard
 * bits retain the same endpoint acceptance margin. Reciprocal families do not use the moderate
 * product interval, where separate Cartesian cancellation needs its own absolute bound.
 * Exact endpoint rounding still decides acceptance; ambiguous cases refine. */
static int reduced_enclosed(const numc_t *value, numf_math_t operation, size_t precision, finite_pair_t *result)
{
    static const unsigned char products[NUMF_MATH_COUNT] = {
        [NUMF_SIN]  = 1,
        [NUMF_COS]  = 1,
        [NUMF_SINH] = 2,
        [NUMF_COSH] = 2,
    };
    static const bool reciprocals[NUMF_MATH_COUNT] = {
        [NUMF_SEC]    = true,
        [NUMF_COSEC]  = true,
        [NUMF_COT]    = true,
        [NUMF_SECH]   = true,
        [NUMF_COSECH] = true,
        [NUMF_COTH]   = true,
    };
    if (operation == NUMF_EXP && precision > 8100)
        return 0;
    unsigned extra = 64u - (unsigned)__builtin_clzll(precision);
    bool short_exponential = false;
    if (operation == NUMF_EXP) {
        const numf_t *real = numr_ordinary_float_borrow(numc_component(value, NUMC_REAL));
        const numf_t *imaginary = numr_ordinary_float_borrow(numc_component(value, NUMC_IMAGINARY));
        short_exponential = real && imaginary && numf_top(real) <= 0 && numf_top(imaginary) <= 0;
    }
    size_t working = precision + extra +
        ((operation == NUMF_EXP && !short_exponential) || (precision >= 512 && products[operation]) ? 32 : 24);
    if (reciprocals[operation])
        working += 8;
    unsigned radius = 64u - (unsigned)__builtin_clzll(working) + 14;
    if (reciprocals[operation])
        radius += 6;
    finite_pair_t owned = {0}, input = input_pair(value, operation, working, &owned);
    if (!valid(input)) {
        clear(&owned);
        return -1;
    }
    __int128 r = numf_top(input.r), i = numf_top(input.i);
    bool reduced = r <= 0 && i <= 0;
    bool exponential_moderate = operation == NUMF_EXP && precision >= 32 && r >= -16 && i >= -16 &&
                               r <= 3 && i <= 3 && !reduced;
    bool moderate = exponential_moderate || (products[operation] && precision >= 512 && r >= -16 && i >= -16 &&
                                            r <= 8 && i <= 8 && !reduced);
    if ((!reduced && !moderate) || r == INT64_MIN || i == INT64_MIN ||
        (precision > 8100 && (r < -16 || i < -16))) {
        clear(&owned);
        return 0;
    }
    finite_pair_t evaluated = functions[operation](input, working), rounded = {0};
    clear(&owned);
    int status = -1;
    if (valid(evaluated)) {
        int real, imaginary;
        if (moderate) {
            __int128 rt = numf_top(evaluated.r), it = numf_top(evaluated.i);
            __int128 largest = rt > it ? rt : it;
            if (exponential_moderate) {
                /* exp(r) multiplies two circular components with no subtraction. On |r|,|i|<8,
                 * source perturbations and at most six outer exponential squares fit64 times
                 * the existing128*q work radius. The larger component bounds exp(r) within
                 * two bits; component-relative endpoint checks retain every smaller coordinate. */
                radius += 6;
            } else {
                __int128 hyperbolic_top = products[operation] == 1 ? i : r;
                radius += (unsigned)(r > i ? r : i) + 4;
                if (hyperbolic_top < 0)
                    radius += (unsigned)-hyperbolic_top;
            }
            real = round_product_component(evaluated.r, largest, radius, precision, &rounded.r);
            imaginary = real > 0 ? round_product_component(evaluated.i, largest, radius, precision, &rounded.i) : real;
        } else {
            real = numf_round_relative(evaluated.r, radius, precision, &rounded.r);
            imaginary = real > 0 ? numf_round_relative(evaluated.i, radius, precision, &rounded.i) : real;
        }
        status = real < 0 || imaginary < 0 ? -1 : real && imaginary;
    }
    clear(&evaluated);
    if (status > 0)
        *result = rounded;
    else
        clear(&rounded);
    return status;
}

/* Circular and hyperbolic tangent share the stable quotient through a Cartesian rotation. */
static int tangent_enclosed(const numc_t *value, numf_math_t operation, size_t precision, finite_pair_t *result)
{
    if (precision < 512)
        return reduced_enclosed(value, operation, precision, result);
    size_t working = precision + 40 + 64u - (unsigned)__builtin_clzll(precision);
    finite_pair_t owned = {0}, input = input_pair(value, operation, working, &owned), evaluated = {0}, rounded = {0};
    if (!valid(input)) {
        clear(&owned);
        return -1;
    }
    bool hyperbolic = operation == NUMF_TANH;
    finite_pair_t rotated = hyperbolic ? (finite_pair_t){input.i, input.r} : input;
    unsigned radii[2] = {0};
    int status = tangent_analytic(rotated, working, &evaluated, radii);
    clear(&owned);
    if (!status)
        return reduced_enclosed(value, operation, precision, result);
    if (status < 0)
        return -1;
    int real = radii[0] ? numf_round_relative(evaluated.r, radii[0], precision, &rounded.r) : 0;
    int imaginary = real;
    if (real > 0)
        imaginary = radii[1] ? numf_round_relative(evaluated.i, radii[1], precision, &rounded.i) : 0;
    status = real < 0 || imaginary < 0 ? -1 : real && imaginary;
    clear(&evaluated);
    if (status > 0)
        *result = hyperbolic ? (finite_pair_t){rounded.i, rounded.r} : rounded;
    else
        clear(&rounded);
    return status;
}

static numc_t *take_pair(finite_pair_t *pair)
{
    numc_t *result = numc_capture_floats(pair->r, pair->i);
    clear(pair);
    return result;
}

/* Axis-family zeros are structural; every other component retains its explicit relative enclosure. */
static int round_axis_component(const numf_t *value, unsigned radius, size_t precision, numf_t **rounded)
{
    if (numf_top(value) != INT64_MIN)
        return numf_round_relative(value, radius, precision, rounded);
    *rounded = numf_with_precision(value, precision);
    return *rounded ? 1 : -1;
}

/* On the real axis with 2^-8<=|x|<7/8, reciprocal magnitude is at most256 and every
 * circular/hyperbolic endpoint is at least1/8 away. Non-zero output components are bounded away
 * from zero by2^-10. Native inverse/root/log propagation therefore lies below2^24*p relative ulps.
 * The family axis paths produce exact structural zeros, rounded directly without a residual test.
 * Branch-point neighbourhoods and genuinely complex inputs retain ordinary guarded refinement. */
static int reciprocal_axis_enclosed(const numc_t *value, numf_math_t operation, size_t precision,
                                     finite_pair_t *result)
{
    if (precision > 8100)
        return 0;
    unsigned extra = 64u - (unsigned)__builtin_clzll(precision);
    size_t working = precision + extra + (precision <= 64 ? 32 : 40);
    unsigned radius = 64u - (unsigned)__builtin_clzll(working) + 24;
    finite_pair_t owned = {0}, input = input_pair(value, operation, working, &owned), rounded = {0};
    numf_view_t imaginary;
    if (!valid(input)) {
        clear(&owned);
        return -1;
    }
    if (!numf_borrow(input.i, &imaginary) || imaginary.count || !bounded_component(input.r) ||
        numf_top(input.r) < -7) {
        clear(&owned);
        return 0;
    }
    finite_pair_t evaluated = functions[operation](input, working);
    clear(&owned);
    int status = -1;
    if (valid(evaluated)) {
        int real = round_axis_component(evaluated.r, radius, precision, &rounded.r);
        int imaginary_part = real > 0 ? round_axis_component(evaluated.i, radius, precision, &rounded.i) : real;
        status = real < 0 || imaginary_part < 0 ? -1 : real && imaginary_part;
    }
    clear(&evaluated);
    if (status > 0)
        *result = rounded;
    else
        clear(&rounded);
    return status;
}

/* Reciprocal inverses share the same axis/Cartesian selection in their ordinary dispatch rows. */
static int inverse_reciprocal_enclosed(const numc_t *value, numf_math_t operation, size_t precision,
                                      finite_pair_t *result)
{
    return numc_is_real(value) ? reciprocal_axis_enclosed(value, operation, precision, result) :
                               composite_enclosed(value, operation, precision, result);
}

/* Bounded profiles retain one source, one final precision and a tri-state endpoint decision. */
typedef struct {
    const numc_t *source;
    unsigned profile;
    size_t precision;
    int status;
} circular_profile_work_t;

/* The ordinary separated Cartesian proof also applies after an affine profile. Both transformed
 * coordinates must stay in [1/64,4) in magnitude; an eight-bit larger radius covers conversion and
 * subtraction of the unit before inverse work. Axes and unresolved tiny outputs still decline. */
static int inverse_profile_parts(finite_pair_t input, unsigned profile, size_t working, size_t precision,
                                  finite_pair_t *result)
{
    bool half = profile >= 4, positive = (profile & 1) != 0;
    finite_pair_t affine = complete(numf_scaled(input.r, half, !positive, working),
                                     numf_scaled(input.i, half, !positive, working));
    if (!valid(affine))
        return -1;
    if (!numf_replace(&affine.r, numf_with_long(affine.r, positive ? -1 : 1, NUMF_ADD, working))) {
        clear(&affine);
        return -1;
    }
    if (!root_enclosure_domain(affine) || numf_top(affine.r) < -5 || numf_top(affine.i) < -5) {
        clear(&affine);
        return 0;
    }
    numf_math_t operation = (profile & 2) ? NUMF_ASIN : NUMF_ACOS;
    unsigned radius = 48 + 64u - (unsigned)__builtin_clzll(working);
    int status = composite_parts_enclosed(affine, functions[operation], working, precision, radius, result);
    clear(&affine);
    return status;
}

/* On the reduced Cartesian square both factors have magnitude below2. Existing pair errors,
 * original component capture, one affine reconstruction and optional exact halving therefore fit
 * inside2^16*working absolute grid units. Component endpoint decisions retain all cancellation;
 * unresolved cases decline to the original-source public refinement without guessing a zero. */
static void *circular_profile_workspace(void *context)
{
    circular_profile_work_t *request = context;
    bool inverse = request->profile >= 8;
    unsigned profile = request->profile % 8;
    size_t precision = request->precision, extra = (inverse ? 64 : 32) + 64u - (unsigned)__builtin_clzll(precision);
    if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
        request->status = -1;
        errno = EOVERFLOW;
        return NULL;
    }
    size_t working = precision + extra;
    bool cosine = (profile & 2) == 0, positive = (profile & 1) != 0;
    numf_math_t operation = inverse ? cosine ? NUMF_ACOS : NUMF_ASIN : cosine ? NUMF_COS : NUMF_SIN;
    finite_pair_t owned = {0}, input = input_pair(request->source, operation, working, &owned);
    if (!valid(input)) {
        clear(&owned);
        request->status = -1;
        return NULL;
    }
    if (inverse) {
        finite_pair_t rounded = {0};
        request->status = inverse_profile_parts(input, profile, working, precision, &rounded);
        clear(&owned);
        if (request->status <= 0)
            return NULL;
        numc_t *answer = take_pair(&rounded);
        if (!answer)
            request->status = -1;
        return answer;
    }
    __int128 r = numf_top(input.r), i = numf_top(input.i);
    if (r < -16 || i < -16 || r > 0 || i > 0) {
        clear(&owned);
        return NULL;
    }
    finite_pair_t value = functions[operation](input, working), rounded = {0};
    clear(&owned);
    request->status = -1;
    if (!valid(value))
        return NULL;
    if (!positive)
        value = scale_take(&value, 0, true);
    if (valid(value) && !numf_replace(&value.r, numf_with_long(value.r, 1, NUMF_ADD, working))) {
        clear(&value);
        return NULL;
    }
    bool half = profile >= 4;
    if (valid(value) && half)
        value = scale_take(&value, -1, false);
    if (valid(value)) {
        unsigned radius = 16 + 64u - (unsigned)__builtin_clzll(working);
        int real = round_product_component(value.r, 2 - half, radius, precision, &rounded.r);
        int imaginary = real > 0 ? round_product_component(value.i, 2 - half, radius, precision, &rounded.i) : real;
        request->status = real < 0 || imaginary < 0 ? -1 : real && imaginary;
    }
    clear(&value);
    if (request->status > 0) {
        numc_t *answer = take_pair(&rounded);
        if (!answer)
            request->status = -1;
        return answer;
    }
    clear(&rounded);
    return NULL;
}

/* A single private work pair forms each profile before its two enclosed final components. */
int numc_circular_profile_enclosed(const numc_t *value, unsigned profile, size_t precision, numc_t **result)
{
    if (!value || profile >= 16 || !result || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (numr_is_named(numc_component(value, NUMC_REAL)) || numr_is_named(numc_component(value, NUMC_IMAGINARY)))
        return 0;
    circular_profile_work_t request = {value, profile, precision, 0};
    numc_t *answer = numf_workspace_run(circular_profile_workspace, &request);
    if (request.status > 0)
        *result = answer;
    return request.status;
}

/* Only the logarithmic change of base composes two finite constants and needs widened agreement. */
static finite_pair_t nonfinite_axis_log_work(bool imaginary_negative, numf_math_t operation, size_t precision)
{
    numf_t *angle = numf_scaled_take(numf_constant_work(NUMF_CONST_PI, precision), 0, imaginary_negative);
    const numf_t *base = angle ? numf_constant_borrow(operation == NUMF_LOG2 ? NUMF_CONST_LN2 : NUMF_CONST_LN10,
                                                       precision) : NULL;
    numf_t *scaled = base ? numf_binary(angle, base, NUMF_DIVIDE, precision) : NULL;
    numf_free(angle);
    return complete(numf_special(NUMF_CLASS_INFINITY, false, precision), scaled);
}

/* Real-axis limits initialise discrete components in their final parent; only a finite angle needs a snapshot. */
static numc_t *nonfinite_axis_result(const numf_t *real, numf_literal_t source, bool imaginary_negative,
                                      numf_math_t operation, size_t precision)
{
    bool negative = source.negative, nan = source.classification == NUMF_CLASS_NAN;
    numf_literal_t literals[2] = {{0, NUMF_CLASS_FINITE, false}, {0, NUMF_CLASS_FINITE, imaginary_negative}};
    numf_t *finite = NULL;
    unsigned finite_part = 0;
    numf_constant_t angle = NUMF_CONST_PI;
    bool has_angle = false, angle_negative = false;
    if (nan) {
        static const unsigned char zero_imaginary[NUMF_MATH_COUNT] = {
            [NUMF_EXP] = 1,
            [NUMF_EXPM1] = 1,
            [NUMF_EXP2] = 1,
            [NUMF_EXP10] = 1,
            [NUMF_SIN] = 1,
            [NUMF_COS] = 1,
            [NUMF_ATAN] = 1,
            [NUMF_SINH] = 1,
            [NUMF_COSH] = 2,
            [NUMF_TANH] = 1,
            [NUMF_ASINH] = 1,
            [NUMF_ACOT] = 3,
        };
        unsigned policy = zero_imaginary[operation];
        literals[0].classification = NUMF_CLASS_NAN;
        literals[1].classification = policy ? NUMF_CLASS_FINITE : NUMF_CLASS_NAN;
        literals[1].negative = policy != 3 && (imaginary_negative != (policy == 2));
    } else if ((operation >= NUMF_LOG && operation <= NUMF_LOG10) || operation == NUMF_ACOSH) {
        literals[0].classification = NUMF_CLASS_INFINITY;
        has_angle = negative;
        finite_part = 1;
        angle_negative = imaginary_negative;
    } else if (operation == NUMF_ASIN) {
        has_angle = true;
        angle = NUMF_CONST_PI_2;
        angle_negative = negative;
        literals[1].classification = NUMF_CLASS_INFINITY;
    } else if (operation == NUMF_ACOS) {
        has_angle = negative;
        literals[1].classification = NUMF_CLASS_INFINITY;
        literals[1].negative = !imaginary_negative;
    } else if (operation == NUMF_ATANH || operation == NUMF_ASECH) {
        has_angle = true;
        angle = NUMF_CONST_PI_2;
        finite_part = 1;
        literals[0].negative = operation == NUMF_ATANH && negative;
        angle_negative = operation == NUMF_ATANH ? imaginary_negative :
                            reciprocal_zero_negative(negative, imaginary_negative);
    } else if ((operation == NUMF_MATH_SQRT || operation == NUMF_CUBRT) && negative) {
        literals[0].classification = operation == NUMF_CUBRT ? NUMF_CLASS_INFINITY : NUMF_CLASS_FINITE;
        literals[1].classification = NUMF_CLASS_INFINITY;
    } else if (operation == NUMF_TAN) {
        literals[0].classification = NUMF_CLASS_NAN;
        literals[1].classification = NUMF_CLASS_NAN;
    } else {
        if (!numf_elementary_literal_parts(operation, source.classification, negative, literals)) {
            finite = numf_elementary(operation, real, precision);
            if (!finite)
                return NULL;
        }
        bool side = imaginary_negative;
        if (operation == NUMF_COS || operation == NUMF_COSH)
            side ^= negative != (operation == NUMF_COS);
        if (operation == NUMF_ASEC || operation == NUMF_ACOSEC || operation == NUMF_ACOSECH || operation == NUMF_ACOTH)
            side = reciprocal_zero_negative(negative, imaginary_negative) != (operation == NUMF_ASEC);
        if (operation == NUMF_ACOT)
            side = false;
        literals[1].negative = side;
    }
    if (has_angle)
        return numc_constant_pair(literals[!finite_part], angle, finite_part, angle_negative, precision);
    if (!finite)
        return numc_literal_pair(literals, precision);
    numc_t *result = numc_capture_result(finite_part ? NULL : finite, finite_part ? finite : NULL, literals, precision);
    numf_free(finite);
    return result;
}

/* Reciprocal families share the tested Cartesian division rather than reproducing zero-sign rules. */
numc_t *numc_elementary_nonfinite(const numf_t *real, numf_literal_t source, bool imaginary_negative,
                                  numf_math_t operation, size_t precision)
{
    errno = 0;
    static const unsigned char reciprocal_families[NUMF_MATH_COUNT] = {
        [NUMF_SEC] = NUMF_COS + 1,
        [NUMF_COSEC] = NUMF_SIN + 1,
        [NUMF_COT] = NUMF_TAN + 1,
        [NUMF_SECH] = NUMF_COSH + 1,
        [NUMF_COSECH] = NUMF_SINH + 1,
        [NUMF_COTH] = NUMF_TANH + 1,
    };
    if (reciprocal_families[operation]) {
        numc_t *factor = numc_elementary_nonfinite(real, source, imaginary_negative,
                                                    reciprocal_families[operation] - 1, precision);
        if (!factor)
            return NULL;
        numr_t one = num_real_borrow(NUM_ONE);
        numc_t *result = numc_real_binary(factor, &one, NUMR_DIVIDE, true, precision);
        numc_free(factor);
        return result;
    }
    /* Discrete limits and directly rounded catalogue constants need no experimental agreement.
     * A negative-infinity logarithm in another base still composes pi/log(base) and must refine. */
    if ((operation != NUMF_LOG2 && operation != NUMF_LOG10) ||
        source.classification != NUMF_CLASS_INFINITY || !source.negative) {
        return nonfinite_axis_result(real, source, imaginary_negative, operation, precision);
    }
    finite_pair_t previous = {0};
    size_t extra = 64;
    for (;;) {
        if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
            errno = EOVERFLOW;
            break;
        }
        finite_pair_t work = nonfinite_axis_log_work(imaginary_negative, operation, precision + extra);
        finite_pair_t rounded = valid(work) ? copy(work, precision) : (finite_pair_t){0};
        clear(&work);
        if (!valid(rounded))
            break;
        if (numf_same_rounding(previous.r, rounded.r) && numf_same_rounding(previous.i, rounded.i)) {
            clear(&previous);
            return take_pair(&rounded);
        }
        clear(&previous);
        previous = rounded;
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            break;
        }
        extra *= 2;
    }
    clear(&previous);
    return NULL;
}

static int nonfinite_axis(const numc_t *value, numf_math_t operation, size_t precision, numc_t **result)
{
    bool imaginary_negative;
    numf_literal_t source;
    const numf_t *real = numc_nonfinite_axis(value, &source, &imaginary_negative);
    if (!real)
        return 0;
    *result = numc_elementary_nonfinite(real, source, imaginary_negative, operation, precision);
    return *result ? 1 : -1;
}

/* Rational periodic axes have only the listed exact zero coordinates. Non-zero rational
 * phases cannot be circular poles; named identities keep their separate exact-value policy. */
static unsigned periodic_rounding_policy(const numc_t *value, numf_math_t operation)
{
    unsigned periodic = num_math_phase_coordinates(operation);
    const numr_t *real = numc_component(value, NUMC_REAL), *imaginary = numc_component(value, NUMC_IMAGINARY);
    if (!periodic || numr_is_named(real) || numr_is_named(imaginary))
        return 0;
    const numr_t *phase = periodic & 1 ? real : imaginary;
    if (numr_is_zero(phase))
        return 0;
    static const unsigned char axis_zeros[NUMF_MATH_COUNT] = {
        [NUMF_SIN]    = 2,
        [NUMF_COS]    = 2,
        [NUMF_TAN]    = 2,
        [NUMF_SEC]    = 2,
        [NUMF_COSEC]  = 2,
        [NUMF_COT]    = 2,
        [NUMF_SINH]   = 1,
        [NUMF_COSH]   = 2,
        [NUMF_TANH]   = 1,
        [NUMF_SECH]   = 2,
        [NUMF_COSECH] = 1,
        [NUMF_COTH]   = 1,
    };
    const numr_t *other = periodic & 1 ? imaginary : real;
    return numr_is_zero(other) ? 4 | axis_zeros[operation] : 0;
}

/* For a large phase with top exponent E, range reduction and the raw circular work contribute
 * fewer than2^16*w*2^(E-w) absolute units on either bounded axis coordinate. Half-angle expm1
 * reconstruction and the base-two/ten logarithm captures fit the same bound. Quotient and
 * reciprocal derivatives are bounded by4*max(1,|f|)^2. The2^20*w radius contains these errors
 * and final arithmetic. Unlike successive centre agreement, its endpoints cannot silently
 * accept an unresolved midpoint. Only proved axis zeros bypass their component enclosure. */
static int round_periodic_axis(finite_pair_t evaluated, numf_math_t operation, __int128 phase_top,
                               size_t working, size_t precision, unsigned policy, finite_pair_t *result)
{
    static const bool unbounded[NUMF_MATH_COUNT] = {
        [NUMF_TAN]    = true,
        [NUMF_SEC]    = true,
        [NUMF_COSEC]  = true,
        [NUMF_COT]    = true,
        [NUMF_TANH]   = true,
        [NUMF_SECH]   = true,
        [NUMF_COSECH] = true,
        [NUMF_COTH]   = true,
    };
    __int128 largest = numf_top(evaluated.r), imaginary_top = numf_top(evaluated.i);
    if (imaginary_top > largest)
        largest = imaginary_top;
    __int128 growth = unbounded[operation] && largest > 0 ? 2 * largest : 0;
    __int128 radius = phase_top - working + 20 + 64u - (unsigned)__builtin_clzll(working) + growth;
    const numf_t *coordinates[] = {evaluated.r, evaluated.i};
    numf_t *rounded[2] = {0};
    for (unsigned part = 0; part < 2; ++part) {
        int status;
        if (numf_is_zero(coordinates[part]) && (policy & (1u << part))) {
            rounded[part] = numf_scaled(coordinates[part], 0, false, precision);
            status = rounded[part] ? 1 : -1;
        } else
            status = numf_round_absolute(coordinates[part], radius, precision, rounded + part);
        if (status <= 0) {
            numf_clear(rounded, 2);
            return status;
        }
    }
    *result = (finite_pair_t){rounded[0], rounded[1]};
    return 1;
}

/* Composed families can request the same certified rounding without an agreement-based fallback. */
int numc_elementary_enclosed_parts(const numc_t *value, unsigned operation, size_t precision, numf_t **result)
{
    if (!value || !result || (unsigned)operation >= NUMF_MATH_COUNT || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    static int (*const enclosures[NUMF_MATH_COUNT])(const numc_t *, numf_math_t, size_t, finite_pair_t *) = {
        [NUMF_EXP]       = reduced_enclosed,
        [NUMF_EXPM1]     = composite_enclosed,
        [NUMF_LOG]       = composite_enclosed,
        [NUMF_LOG1P]     = composite_enclosed,
        [NUMF_LOG2]      = composite_enclosed,
        [NUMF_LOG10]     = composite_enclosed,
        [NUMF_ASIN]      = composite_enclosed,
        [NUMF_ACOS]      = composite_enclosed,
        [NUMF_ATAN]      = composite_enclosed,
        [NUMF_ASINH]     = composite_enclosed,
        [NUMF_ATANH]     = composite_enclosed,
        [NUMF_ACOSH]     = composite_enclosed,
        [NUMF_SIN]       = reduced_enclosed,
        [NUMF_COS]       = reduced_enclosed,
        [NUMF_TAN]       = tangent_enclosed,
        [NUMF_SINH]      = reduced_enclosed,
        [NUMF_COSH]      = reduced_enclosed,
        [NUMF_TANH]      = tangent_enclosed,
        [NUMF_SEC]       = reduced_enclosed,
        [NUMF_COSEC]     = reduced_enclosed,
        [NUMF_COT]       = reduced_enclosed,
        [NUMF_SECH]      = reduced_enclosed,
        [NUMF_COSECH]    = reduced_enclosed,
        [NUMF_COTH]      = reduced_enclosed,
        [NUMF_MATH_SQRT] = square_root_enclosed,
        [NUMF_ASEC]      = inverse_reciprocal_enclosed,
        [NUMF_ACOSEC]    = inverse_reciprocal_enclosed,
        [NUMF_ACOT]      = inverse_reciprocal_enclosed,
        [NUMF_ASECH]     = inverse_reciprocal_enclosed,
        [NUMF_ACOSECH]   = inverse_reciprocal_enclosed,
        [NUMF_ACOTH]     = inverse_reciprocal_enclosed,
    };
    if (enclosures[operation]) {
        finite_pair_t enclosed = {0};
        int status = enclosures[operation](value, operation, precision, &enclosed);
        if (status > 0) { result[0] = enclosed.r; result[1] = enclosed.i; }
        return status;
    }
    return 0;
}

/* One dense family table and guarded refinement apply uniformly to every complex elementary operation. */
static numc_t *elementary_work(const numc_t *value, numf_math_t operation, size_t precision)
{
    if (operation == NUMF_CUBRT && numc_is_real(value) &&
        numr_sign(numc_component(value, NUMC_REAL)) >= 0 && !numr_is_named(numc_component(value, NUMC_REAL))) {
        numr_t root = numr_root(numc_component(value, NUMC_REAL), 3, precision);
        if (numr_kind(&root) == NUMR_INVALID) return NULL;
        numr_t zero = numr_with_precision(numc_component(value, NUMC_IMAGINARY), precision);
        numc_t *result = numr_kind(&zero) != NUMR_INVALID ? numc_take(&root, &zero) : NULL;
        numr_destroy(&root); numr_destroy(&zero);
        return result;
    }
    static int (*const exact_sources[NUMF_MATH_COUNT])(const numc_t *, unsigned, size_t, numc_t **) = {
        [NUMF_LOG]   = numc_log_exact,
        [NUMF_LOG1P] = numc_log_exact,
        [NUMF_LOG2]  = numc_log_exact,
        [NUMF_LOG10] = numc_log_exact,
    };
    if (exact_sources[operation]) {
        numc_t *exact = NULL;
        int status = exact_sources[operation](value, operation, precision, &exact);
        if (status) return status > 0 ? exact : NULL;
    }
    numf_t *enclosed[2] = {0};
    int enclosure = numc_elementary_enclosed_parts(value, operation, precision, enclosed);
    if (enclosure > 0) {
        finite_pair_t accepted = {enclosed[0], enclosed[1]};
        return take_pair(&accepted);
    }
    if (enclosure < 0) return NULL;
    size_t extra = 64;
    finite_pair_t previous = {0};
    unsigned rounding_policy = periodic_rounding_policy(value, operation);
    for (;;) {
        if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
            errno = EOVERFLOW;
            break;
        }
        size_t working = precision + extra;
        finite_pair_t owned = {0}, input = input_pair(value, operation, working, &owned);
        unsigned periodic = num_math_phase_coordinates(operation);
        __int128 phase_top = !valid(input) || !periodic ? 0 : numf_top(periodic & 1 ? input.r : input.i);
        if (phase_top > 0 && (__int128)extra < phase_top + 64) {
            clear(&owned);
            if (phase_top > SIZE_MAX - 64) {
                errno = EOVERFLOW;
                break;
            }
            extra = (size_t)phase_top + 64;
            continue;
        }
        finite_pair_t evaluated = valid(input) ? functions[operation](input, working) : (finite_pair_t){0};
        bool guarded = rounding_policy && phase_top > 8;
        finite_pair_t rounded = {0};
        int status = -1;
        if (valid(evaluated)) {
            if (guarded)
                status = round_periodic_axis(evaluated, operation, phase_top, working, precision,
                                               rounding_policy, &rounded);
            else {
                rounded = copy(evaluated, precision);
                status = valid(rounded) ? 1 : -1;
            }
        } else if (guarded && valid(input) && errno == EDOM) {
            /* A rounded apparent pole at a non-zero rational phase is unresolved work. */
            errno = 0;
            status = 0;
        }
        clear(&owned);
        clear(&evaluated);
        if (status < 0)
            break;
        if (status && numf_same_rounding(previous.r, rounded.r) && numf_same_rounding(previous.i, rounded.i)) {
            clear(&previous);
            return take_pair(&rounded);
        }
        clear(&previous);
        previous = rounded;
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            break;
        }
        extra *= 2;
    }
    clear(&previous);
    return NULL;
}

typedef struct {
    const numc_t *value;
    numf_math_t operation;
    size_t precision;
} elementary_work_t;

static void *evaluate_workspace(void *context)
{
    elementary_work_t *work = context;
    return elementary_work(work->value, work->operation, work->precision);
}

/* Only persistent real components leave the bounded private temporary workspace. */
numc_t *numc_elementary(const numc_t *value, numf_math_t operation, size_t precision)
{
    if (!value || (unsigned)operation >= NUMF_MATH_COUNT || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (operation == NUMF_ATAN && numr_is_zero(numc_component(value, NUMC_REAL)) &&
        numr_is_integer(numc_component(value, NUMC_IMAGINARY))) {
        /* Integral admission makes a two-bit capture an exact unit test: no nearby non-integral
         * source can round onto a pole. These classified results need no finite refinement loop. */
        const numr_t *imaginary = numc_component(value, NUMC_IMAGINARY);
        numf_t *unit = numr_float_copy(imaginary, 2);
        numf_endpoint_t endpoint = numf_endpoint_kind(unit);
        numf_free(unit);
        if (endpoint == NUMF_ENDPOINT_ONE || endpoint == NUMF_ENDPOINT_NEG_ONE) {
            numf_literal_t parts[2] = {
                {0, NUMF_CLASS_FINITE, numr_signbit(numc_component(value, NUMC_REAL))},
                {0, NUMF_CLASS_INFINITY, numr_signbit(imaginary)}
            };
            return numc_literal_pair(parts, precision);
        }
    }
    numc_t *limit = NULL;
    int limit_status = nonfinite_axis(value, operation, precision, &limit);
    if (limit_status)
        return limit_status > 0 ? limit : NULL;
    /* An ordinary real dyadic is already an exact captured source. Its finite coordinate has the real
     * kernel's own rounding acceptance; the independent catalogue angle needs no paired refinement. */
    if (operation == NUMF_ASEC || operation == NUMF_ACOSEC || operation == NUMF_ACOTH) {
        const numr_t *real = numc_component(value, NUMC_REAL);
        const numr_t *imaginary = numc_component(value, NUMC_IMAGINARY);
        const numf_t *source = numr_ordinary_float_borrow(real);
        if (source && numr_is_zero(imaginary) && numf_top(source) <= 0) {
            finite_pair_t rounded = {0};
            int status = operation == NUMF_ACOTH ?
                reciprocal_real_hyperbolic_axis(source, numr_signbit(imaginary), true, precision, &rounded) :
                reciprocal_real_circular_axis(source, numr_signbit(imaginary), operation == NUMF_ASEC,
                                               true, precision, &rounded);
            if (status) return status > 0 ? take_pair(&rounded) : NULL;
        }
    }
    /* The compact native correction avoids workspace setup. Other roots reuse temporary owners, while
     * the same endpoint enclosure and guarded fallback decide acceptance at every precision. */
    if (operation == NUMF_MATH_SQRT && precision <= 80 && !numc_is_real(value)) {
        finite_pair_t rounded = {0};
        int status = short_square_root_enclosed(value, precision, &rounded);
        if (status)
            return status > 0 ? take_pair(&rounded) : NULL;
    }
    elementary_work_t work = {value, operation, precision};
    if (operation == NUMF_MATH_SQRT)
        return numf_workspace_run_sized(evaluate_workspace, &work, precision <= 8192 ? 16384 : 131072);
    return numf_workspace_run(evaluate_workspace, &work);
}

typedef struct {
    const numc_t *source;
    size_t precision;
    bool hyperbolic;
    numc_t *results[2];
} paired_work_t;

/* Both complex answers share their circular and hyperbolic factors at every refinement budget. */
static void *paired_workspace(void *context)
{
    static bool (*const evaluate[])(finite_pair_t, size_t, finite_pair_t *, finite_pair_t *) = {
        circular_pair, hyperbolic_pair
    };
    paired_work_t *request = context;
    size_t precision = request->precision;
    size_t extra = 32 + 64u - (unsigned)__builtin_clzll(precision);
    finite_pair_t previous[2] = {{0}, {0}}, rounded[2] = {{0}, {0}};
    for (;;) {
        if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
            errno = EOVERFLOW;
            break;
        }
        size_t working = precision + extra;
        numf_math_t operation = request->hyperbolic ? NUMF_SINH : NUMF_SIN;
        finite_pair_t owned = {0}, input = input_pair(request->source, operation, working, &owned);
        if (!valid(input)) {
            clear(&owned);
            break;
        }
        __int128 r = numf_top(input.r), im = numf_top(input.i);
        __int128 circular_top = request->hyperbolic ? im : r;
        bool binary_reduction = working >= 64 && circular_top <= 8;
        /* The shared circular factor uses exact binary scaling in this range. Retain pi
         * reduction guards only where that range-reduction path is actually selected. */
        if (circular_top > 0 && !binary_reduction && (__int128)extra < circular_top + 64) {
            clear(&owned);
            if (circular_top > SIZE_MAX - 64) {
                errno = EOVERFLOW;
                break;
            }
            extra = (size_t)circular_top + 64;
            continue;
        }
        finite_pair_t values[2] = {{0}, {0}};
        bool moderate = r != INT64_MIN && im != INT64_MIN && r >= -16 && im >= -16 &&
                        ((working >= 512 && r <= 8 && im <= 8) ||
                         (precision >= 32 && r <= 3 && im <= 3)) && (r > 0 || im > 0);
        bool evaluated = evaluate[request->hyperbolic](input, working, values, values + 1);
        clear(&owned);
        if (!evaluated)
            break;
        /* Both components stay reduced. The shared series and positive cosine-root reconstruction
         * retain their128*p-ulp relative contract, including the wider internal grid above8192 bits.
         * Four products add fewer than eight ulps; there is no subtraction or exponential chain.
         * The existing2^14*p radius therefore applies to these paired products without a width cap. */
        bool accepted = r != INT64_MIN && im != INT64_MIN && r >= -16 && im >= -16 && r <= 0 && im <= 0;
        unsigned radius = 14 + 64u - (unsigned)__builtin_clzll(working);
        __int128 largest = INT64_MIN;
        if (moderate) {
            /* Each Cartesian component is a product, with no cancellation between products. At least
             * one circular factor has magnitude >=sqrt(1/2), so the largest output bounds the common
             * hyperbolic growth within two bits. Source errors add at most the coordinate top bits. */
            for (unsigned i = 0; i < 2; ++i) {
                __int128 real_top = numf_top(values[i].r), imaginary_top = numf_top(values[i].i);
                if (real_top > largest)
                    largest = real_top;
                if (imaginary_top > largest)
                    largest = imaginary_top;
            }
            radius += (unsigned)(r > im ? r : im) + 4;
            accepted = true;
        }
        int status = 1;
        for (unsigned i = 0; i < 2 && accepted; ++i) {
            int real = moderate ? round_product_component(values[i].r, largest, radius, precision, &rounded[i].r) :
                                  round_axis_component(values[i].r, radius, precision, &rounded[i].r);
            int imaginary = real;
            if (real > 0)
                imaginary = moderate ? round_product_component(values[i].i, largest, radius, precision, &rounded[i].i) :
                                       round_axis_component(values[i].i, radius, precision, &rounded[i].i);
            status = real < 0 || imaginary < 0 ? -1 : real && imaginary;
            accepted = status > 0;
        }
        if (status < 0) {
            clear(values);
            clear(values + 1);
            break;
        }
        if (!accepted) {
            clear(rounded);
            clear(rounded + 1);
            rounded[0] = copy(values[0], precision);
            rounded[1] = copy(values[1], precision);
            accepted = valid(rounded[0]) && valid(rounded[1]) &&
                       numf_same_rounding(previous[0].r, rounded[0].r) &&
                       numf_same_rounding(previous[0].i, rounded[0].i) &&
                       numf_same_rounding(previous[1].r, rounded[1].r) &&
                       numf_same_rounding(previous[1].i, rounded[1].i);
        }
        clear(values);
        clear(values + 1);
        if (!valid(rounded[0]) || !valid(rounded[1]))
            break;
        if (accepted) {
            numc_t *s = take_pair(rounded), *c = s ? take_pair(rounded + 1) : NULL;
            if (!s || !c) {
                numc_free(s);
                numc_free(c);
                break;
            }
            clear(previous);
            clear(previous + 1);
            request->results[0] = s;
            request->results[1] = c;
            return request;
        }
        clear(previous);
        clear(previous + 1);
        previous[0] = rounded[0];
        previous[1] = rounded[1];
        rounded[0] = rounded[1] = (finite_pair_t){0};
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            break;
        }
        extra *= 2;
    }
    clear(previous);
    clear(previous + 1);
    clear(rounded);
    clear(rounded + 1);
    return NULL;
}

/* Publish both independent complex owners only after all four components have been rounded. */
bool numc_elementary_pair(const numc_t *value, bool hyperbolic, size_t precision, numc_t **sine, numc_t **cosine)
{
    if (!value || !sine || !cosine || sine == cosine || !num_precision_valid(precision)) {
        errno = EINVAL;
        return false;
    }
    paired_work_t request = {.source = value, .precision = precision, .hyperbolic = hyperbolic};
    size_t capacity = precision < 512 * 1024 / 16 ? precision * 16 : 512 * 1024;
    if (capacity < 16 * 1024) capacity = 16 * 1024;
    if (!numf_workspace_run_sized(paired_workspace, &request, capacity))
        return false;
    *sine = request.results[0];
    *cosine = request.results[1];
    return true;
}
