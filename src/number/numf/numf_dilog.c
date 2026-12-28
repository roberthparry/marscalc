/**
 * @file numf_dilog.c
 * @brief Native dilogarithm germs and tiny imaginary-axis components with explicit enclosures.
 *
 * Short results use a 126-bit Taylor grid; normalised small-input work retains the original exponent.
 * Exact binary powers use cached reciprocal-square words and native shifts. Other inputs use t=-log(1-x) and
 * Li2(x)=t-t*t/4+sum B_(2k)*t^(2k+1)/(2k+1)!.
 * Native reciprocal-square division and the shared exact Stirling source supply the coefficients.
 * No reference digits enter this file. Proved infinitesimal tails resolve ordinary tiny dyadic ties.
 * A reduced real neighbourhood keeps |t|<3/4, so the omitted tail is below
 * 4*2^(-6*(N+1)). Original-source capture, logarithm work, coefficient conversion and polynomial
 * arithmetic join explicit absolute or normalised relative error bounds before final nearest-even rounding.
 * Public dispatch and complex continuation belong to the owning Number and Numc families.
 * Small imaginary sources and their inverse germ share quadratic/linear leading components with
 * separately proved tail signs and exact-dyadic boundary decisions. Immutable generations use indexed banks, independently of
 * precision growth, so a wide low-degree request never constructs unrelated series rows.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct _dilog_generation_t {
    numf_t **values;
    size_t precision, count;
    struct _dilog_generation_t *previous;
} generation_t;

typedef struct {
    const numr_t *source;
    size_t precision;
} request_t;

enum { GRID_TERMS = 128, COEFFICIENT_BANKS = 16, COEFFICIENT_ROWS = 22000, DYADIC_BANKS = 17 };
static pthread_mutex_t coefficient_lock = PTHREAD_MUTEX_INITIALIZER;
static generation_t *coefficients[COEFFICIENT_BANKS];

static unsigned __int128 reciprocal_squares[GRID_TERMS + 1];
static pthread_once_t grid_once = PTHREAD_ONCE_INIT;

typedef struct _dyadic_generation_t {
    uint64_t *values;
    size_t bits, words, count;
    struct _dyadic_generation_t *previous;
} dyadic_generation_t;

static pthread_mutex_t dyadic_lock = PTHREAD_MUTEX_INITIALIZER;
static dyadic_generation_t *dyadic_coefficients[DYADIC_BANKS];

static unsigned length(size_t value)
{
    return 64u - (unsigned)__builtin_clzll(value);
}

static numf_t *escaped(numf_t *result)
{
    if (result && !numf_escape(&result)) {
        numf_free(result);
        return NULL;
    }
    return result;
}

/* Li2(x)-x is positive and less than x^2/2 for |x|<=1/2. The two strict bounds
 * put this correction below both a canonical source bit and a quarter target ulp.
 * Thus only an exact halfway case can change rounding, with a known positive tail. */
static int tiny_dyadic(const numf_t *ordinary, size_t precision, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(ordinary, &view))
        return -1;
    if (!view.count)
        return 0;
    __int128 top = (__int128)view.scale + 64 * (view.count - 1) +
                   64 - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    __int128 correction = 2 * top - 1;
    if (top > -1 || correction >= view.scale || correction >= top - (__int128)precision - 2)
        return 0;
    *result = view.precision == precision ? numf_clone(ordinary) :
        numf_round_tail(view.words, view.count, view.scale, view.negative, precision, view.negative ? -1 : 1);
    return *result ? 1 : -1;
}

static int tiny_original(const numr_t *source, size_t precision, numf_t **result)
{
    const numf_t *ordinary = numr_ordinary_float_borrow(source);
    return ordinary ? tiny_dyadic(ordinary, precision, result) : 0;
}

/* At its stored precision an ordinary value is never halfway between output neighbours.
 * Li2(x)-x is positive and below x*x/2; a quarter-ulp bound therefore preserves the source. */
bool numf_dilog_preserves_source(const numf_t *source)
{
    if (!source || numf_is_named(source))
        return false;
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return false;
    if (!view.count)
        return true;
    size_t bits = 64 * (view.count - 1) + 64 - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    __int128 top = (__int128)view.scale + bits;
    return bits <= view.precision && top < -(__int128)view.precision - 1;
}

/* A captured rational may look dyadic without being exact. Inspect its original denominator
 * only after an ambiguous tiny result, and reconstruct every numerator bit before applying the
 * same positive-tail proof. Ordinary real fractions avoid this inspection altogether. */
static int tiny_exact(const numr_t *source, size_t precision, numf_t **result)
{
    if (numr_kind(source) != NUMR_RATIONAL)
        return 0;
    numf_t *original = NULL;
    int status = numr_capture_dyadic(source, 65024, &original);
    if (status > 0)
        status = tiny_dyadic(original, precision, result);
    numf_free(original);
    return status;
}

/* Exact leading dyadics share one rounding-boundary decision for signed magnitude tails.
 * Their first omitted term must lie below both the original least bit and a quarter output ulp. */
static int round_dyadic_parts(numf_t *const values[2], const __int128 tails[2], const int directions[2],
                              size_t precision, numf_t **real, numf_t **imaginary)
{
    numf_t *rounded[2] = {0};
    int status = 1;
    for (unsigned component = 0; status > 0 && component < 2; ++component) {
        numf_view_t view;
        if (!numf_borrow(values[component], &view)) {
            status = -1;
            break;
        }
        if (!view.count || tails[component] >= view.scale ||
            tails[component] >= numf_top(values[component]) - (__int128)precision - 2) {
            status = 0;
            break;
        }
        rounded[component] = numf_round_tail(view.words, view.count, view.scale, view.negative,
                                             precision, directions[component]);
        if (!rounded[component])
            status = -1;
    }
    if (status > 0) {
        *real = rounded[0];
        *imaginary = rounded[1];
        rounded[0] = rounded[1] = NULL;
    }
    numf_clear(rounded, 2);
    return status;
}

/* The exact leading real magnitude and |y| both shrink by a strictly positive tail.
 * Original dyadic bits, rather than a rounded work capture, establish every boundary distance. */
static int imaginary_dyadic(const numr_t *source, size_t precision, bool inverse,
                            numf_t **real, numf_t **imaginary)
{
    numf_t *original = NULL, *values[2] = {0};
    int status = numr_capture_dyadic(source, 65024, &original);
    if (status <= 0)
        return status;
    numf_view_t view;
    if (!numf_borrow(original, &view)) {
        status = -1;
        goto finish;
    }
    if (!view.count) {
        status = 0;
        goto finish;
    }
    size_t bits = 64 * (view.count - 1) + 64 - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    __int128 top = numf_top(original);
    values[0] = numf_binary(original, original, NUMF_MULTIPLY, 2 * bits);
    values[0] = numf_scaled_take(values[0], -2, !inverse);
    values[1] = values[0] ? numf_clone(original) : NULL;
    const __int128 tails[2] = {4 * top + (inverse ? 7 : -2), 3 * top + (inverse ? 5 : -1)};
    static const int directions[2] = {-1, -1};
    status = values[1] ? round_dyadic_parts(values, tails, directions, precision, real, imaginary) : -1;
finish:
    numf_free(original);
    numf_clear(values, 2);
    return status;
}

/* For |y|<=1/2, Re Li2(i*y)=-y^2/4 has a positive omitted tail below y^4/8;
 * Im Li2(i*y)=y has an opposite-sign omitted tail below |y|^3/4. Each component
 * therefore has its own capture/product radius. Fewer than four correctly rounded elementary
 * operations fit the generous2^16*q work-ulp allowance; original captures retain32 more bits.
 * The inverse g(w)=w-w^2/4+w^3/72-w^4/576+... is analytic on |w|<=1/4,
 * with |g(w)|<1/3. Cauchy bounds |c_n|<4^n/3. Thus its omitted real/imaginary
 * tails are below128*y^4 and32*|y|^3. After the negative quartic/cubic terms,
 * remainders are below2048*y^6 and512*|y|^5. For |y|<=2^-12 both unsigned
 * leading magnitudes therefore shrink strictly. The admission below is stronger than that bound. */
static int imaginary_parts(const numr_t *source, size_t precision, bool inverse,
                           numf_t **real, numf_t **imaginary)
{
    if (!source || !real || !imaginary || real == imaginary || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    bool tried_exact = false;
    for (size_t extra = 80; extra <= 10240; extra *= 2) {
        if (precision > 63968 - extra)
            return 0;
        size_t working = precision + extra, capture = working + 32;
        numf_t *owned = NULL, *values[2] = {0}, *rounded[2] = {0};
        const numf_t *operand = numr_float_operand(source, capture, &owned);
        __int128 top = operand ? numf_top(operand) : INT64_MIN;
        int status = -1;
        if (!operand)
            goto finish;
        if (top == INT64_MIN || (extra == 80 && 2 * top >= -(__int128)working - 64)) {
            numf_free(owned);
            return 0;
        }
        values[1] = numf_with_precision(operand, capture);
        values[0] = values[1] ? numf_binary(values[1], values[1], NUMF_MULTIPLY, capture) : NULL;
        values[0] = numf_scaled_take(values[0], -2, !inverse);
        if (!values[0])
            goto finish;
        status = 1;
        for (unsigned component = 0; status > 0 && component < 2; ++component) {
            __int128 radius = numf_top(values[component]) + 16 + length(working) - (__int128)working;
            __int128 tail = component ? 3 * top + (inverse ? 11 : 4) : 4 * top + (inverse ? 14 : 4);
            if (tail > radius)
                radius = tail;
            __int128 allowance = radius + 1 - numf_top(values[component]) + numf_precision(values[component]);
            status = allowance > UINT_MAX ? 0 :
                numf_round_relative(values[component], allowance < 0 ? 0 : (unsigned)allowance,
                                      precision, rounded + component);
        }
        if (!status && !tried_exact) {
            tried_exact = true;
            numf_clear(rounded, 2);
            status = imaginary_dyadic(source, precision, inverse, rounded, rounded + 1);
        }
        if (status > 0) {
            *real = rounded[0];
            *imaginary = rounded[1];
            rounded[0] = rounded[1] = NULL;
        }
finish:
        numf_free(owned);
        numf_clear(values, 2);
        numf_clear(rounded, 2);
        if (status)
            return status;
    }
    return 0;
}

/* Round separate original-source leading terms with the forward family's own tail certificate. */
int numf_dilog_imaginary_parts(const numr_t *source, size_t precision, numf_t **real, numf_t **imaginary)
{
    return imaginary_parts(source, precision, false, real, imaginary);
}

/* The inverse's signed quartic/cubic corrections reuse the original-dyadic rounding mechanism. */
int numf_dilog_inverse_imaginary_parts(const numr_t *source, size_t precision, numf_t **real, numf_t **imaginary)
{
    return imaginary_parts(source, precision, true, real, imaginary);
}

/* A factored quadratic retains x*x-y*y cancellation from complete original dyadics.
 * Cubic work uses192 bits and explicit norm radii; final sign acceptance includes every
 * operation and the Cauchy tail, not agreement between rounded correction approximations.
 * For r=max(|x|,|y|)<2^-16, the real tail after degree3 is below512*r^4.
 * Real coefficients give |Im(w^n)|<=n*|y|*|w|^(n-1), bounding the imaginary tail
 * by1024*|y|*r^3. Thus unequal or highly separated coordinate scales remain distinct. */
static int inverse_small_corrections(numf_t *const source[2], const numf_view_t views[2], __int128 top,
                                     size_t precision, numf_t **real, numf_t **imaginary)
{
    const size_t working = 192;
    numf_t *squares[2] = {numf_binary(source[0], source[0], NUMF_MULTIPLY, working),
                           numf_binary(source[1], source[1], NUMF_MULTIPLY, working)};
    numf_t *sum = numf_binary(source[0], source[1], NUMF_ADD, working);
    numf_t *difference = numf_binary(source[1], source[0], NUMF_SUBTRACT, working);
    numf_t *quadratic[2] = {0};
    __int128 tails[2];
    int directions[2], status = -1;
    if (!squares[0] || !squares[1] || !sum || !difference)
        goto finish;
    quadratic[0] = numf_binary(difference, sum, NUMF_MULTIPLY, working);
    quadratic[0] = numf_scaled_take(quadratic[0], -2, false);
    quadratic[1] = numf_binary(source[0], source[1], NUMF_MULTIPLY, working);
    quadratic[1] = numf_scaled_take(quadratic[1], -1, true);
    if (!quadratic[0] || !quadratic[1])
        goto finish;
    for (unsigned component = 0; component < 2; ++component) {
        numf_t *work[5] = {numf_with_long(squares[1 - component], 3, NUMF_MULTIPLY, working)};
        work[1] = work[0] ? numf_binary(squares[component], work[0], NUMF_SUBTRACT, working) : NULL;
        work[2] = work[1] ? numf_binary(source[component], work[1], NUMF_MULTIPLY, working) : NULL;
        work[3] = work[2] ? numf_with_long(work[2], 72, NUMF_DIVIDE, working) : NULL;
        work[3] = numf_scaled_take(work[3], 0, component != 0);
        work[4] = work[3] ? numf_binary(quadratic[component], work[3], NUMF_ADD, working) : NULL;
        if (!work[4]) {
            numf_clear(work, 5);
            goto finish;
        }
        __int128 quadratic_top = numf_top(quadratic[component]), cubic_top = numf_top(work[3]);
        __int128 error = quadratic_top - (__int128)working + 6;
        __int128 cubic_error = numf_top(source[component]) + 2 * top - (__int128)working + 12;
        if (cubic_error > error)
            error = cubic_error;
        __int128 sum_error = (quadratic_top > cubic_top ? quadratic_top : cubic_top) - (__int128)working + 4;
        if (sum_error > error)
            error = sum_error;
        __int128 tail = component ? numf_top(source[1]) + 3 * top + 10 : 4 * top + 9;
        if (tail > error)
            error = tail;
        error += 2;
        __int128 correction_top = numf_top(work[4]);
        numf_view_t correction;
        if (!numf_borrow(work[4], &correction)) {
            numf_clear(work, 5);
            goto finish;
        }
        if (!correction.count || correction_top - 1 <= error) {
            numf_clear(work, 5);
            status = 0;
            goto finish;
        }
        directions[component] = correction.negative == views[component].negative ? 1 : -1;
        tails[component] = correction_top + 1;
        numf_clear(work, 5);
    }
    status = round_dyadic_parts(source, tails, directions, precision, real, imaginary);
finish:
    numf_clear(squares, 2);
    numf_clear(quadratic, 2);
    numf_free(sum);
    numf_free(difference);
    return status;
}

/* Resolve original dyadic boundary decisions only after enclosing the complete correction's sign. */
int numf_dilog_inverse_small_parts(const numr_t *real_source, const numr_t *imaginary_source,
                                   size_t precision, numf_t **real, numf_t **imaginary)
{
    if (!real_source || !imaginary_source || !real || !imaginary || real == imaginary ||
        !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    const numr_t *sources[2] = {real_source, imaginary_source};
    numf_t *values[2] = {0};
    numf_view_t views[2];
    int status = 0;
    for (unsigned component = 0; component < 2; ++component) {
        status = numr_capture_dyadic(sources[component], 65024, values + component);
        if (status <= 0)
            goto finish;
        if (!numf_borrow(values[component], views + component)) {
            status = -1;
            goto finish;
        }
    }
    __int128 top = numf_top(values[0]) > numf_top(values[1]) ? numf_top(values[0]) : numf_top(values[1]);
    if (!views[0].count || !views[1].count || top > -16) {
        status = 0;
        goto finish;
    }
    status = inverse_small_corrections(values, views, top, precision, real, imaginary);
finish:
    numf_clear(values, 2);
    return status;
}

static void discard_generation(generation_t *generation)
{
    if (!generation)
        return;
    if (generation->values)
        for (size_t index = 0; index < generation->count; ++index)
            numf_free(generation->values[index]);
    free(generation->values);
    free(generation);
}

/* Precision generations remain borrowed until final teardown, including both finite and dyadic grids. */
static void __attribute__((destructor(101))) shutdown_coefficients(void)
{
    for (unsigned bank = 0; bank < COEFFICIENT_BANKS; ++bank) {
        generation_t *generation = coefficients[bank];
        coefficients[bank] = NULL;
        while (generation) {
            generation_t *previous = generation->previous;
            discard_generation(generation);
            generation = previous;
        }
    }
    for (unsigned bank = 0; bank < DYADIC_BANKS; ++bank) {
        dyadic_generation_t *generation = dyadic_coefficients[bank];
        dyadic_coefficients[bank] = NULL;
        while (generation) {
            dyadic_generation_t *previous = generation->previous;
            free(generation->values);
            free(generation);
            generation = previous;
        }
    }
}

/* B_(2k)/(2k+1)! is the shared Stirling coefficient divided by (2k+1)*(2k-2)!. */
static generation_t *build_generation(size_t precision, size_t count)
{
    generation_t *generation = calloc(1, sizeof(*generation));
    if (!generation)
        return NULL;
    generation->precision = precision;
    generation->count = count;
    generation->values = calloc(generation->count, sizeof(*generation->values));
    number_t factorial = num_clone(NUM_ONE);
    bool valid = generation->values && num_is_valid(factorial);
    for (size_t index = 1; valid && index <= generation->count; ++index) {
        number_t multiplier = num_create_from_long((long)(2 * index + 1));
        number_t denominator = num_is_valid(multiplier) ? num_mul(factorial, multiplier) : (number_t){0};
        const numf_t *stirling = num_is_valid(denominator) ?
            numf_stirling_borrow(index, precision + 32) : NULL;
        numf_t *divisor = stirling ? numf_from_fraction(denominator, NUM_ONE, precision + 32) : NULL;
        numf_t *value = divisor ? numf_binary(stirling, divisor, NUMF_DIVIDE, precision) : NULL;
        numf_free(divisor);
        num_destroy(&denominator);
        num_destroy(&multiplier);
        valid = value && numf_escape(&value);
        if (valid)
            generation->values[index - 1] = value;
        else
            numf_free(value);
        if (valid && index < generation->count) {
            multiplier = num_create_from_long((long)(2 * index * (2 * index - 1)));
            number_t next = num_is_valid(multiplier) ? num_mul(factorial, multiplier) : (number_t){0};
            num_destroy(&factorial);
            factorial = next;
            num_destroy(&multiplier);
            valid = num_is_valid(factorial);
        }
    }
    num_destroy(&factorial);
    if (!valid) {
        discard_generation(generation);
        return NULL;
    }
    return generation;
}

/* Only this lock precedes the existing Stirling lock; no coefficient consumer enters this cache backwards. */
static const generation_t *borrow_coefficients(size_t precision, size_t count)
{
    unsigned bank = count > 1 ? length(count - 1) : 0;
    size_t capacity = (size_t)1 << bank;
    if (capacity > COEFFICIENT_ROWS)
        capacity = COEFFICIENT_ROWS;
    pthread_mutex_lock(&coefficient_lock);
    generation_t *old = coefficients[bank];
    if (old && old->precision >= precision && old->count >= count) {
        pthread_mutex_unlock(&coefficient_lock);
        return old;
    }
    size_t working = precision;
    if (old && old->precision <= 32512 && 2 * old->precision > working)
        working = 2 * old->precision;
    size_t required = old && old->count > count ? old->count : count;
    if (old && count > old->count)
        required = capacity;
    /* Degree banks prevent a wide request for two rows from rebuilding a previous large degree.
     * First requests allocate their exact degree; bounded capacities amortise later row growth. */
    generation_t *generation = build_generation(working, required);
    if (generation) {
        generation->previous = old;
        coefficients[bank] = generation;
    }
    pthread_mutex_unlock(&coefficient_lock);
    return generation;
}

/* Share only immutable coefficient values, keeping cache publication and representation local. */
const numf_t *const *numf_dilog_coefficients(size_t precision, size_t count)
{
    if (precision < 32 || precision > 64000 || !count || count > COEFFICIENT_ROWS) {
        errno = EINVAL;
        return NULL;
    }
    const generation_t *generation = borrow_coefficients(precision, count);
    return generation ? (const numf_t *const *)generation->values : NULL;
}

/* Negative captures through -1 retain |log(1-x)|<=log(2)<3/4; positive captures stay at most1/2. */
static bool admitted(const numf_t *source)
{
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return false;
    __int128 top = numf_top(source);
    int bound = view.negative ? 0 : -1;
    return top <= bound || (view.count == 1 && view.words[0] == 1 && view.scale == bound);
}

/* Every coefficient is the exact lower 126-bit grid point of 1/n^2. */
static void initialise_grid(void)
{
    unsigned __int128 unit = (unsigned __int128)1 << 126;
    for (unsigned index = 1; index <= GRID_TERMS; ++index)
        reciprocal_squares[index] = unit / ((uint64_t)index * index);
}

/* Horner contraction by at most1/2 contains coefficient/product/argument errors in eight grid
 * units. The positive geometric remainder is below2^-128 at the selected degree. Sixteen units
 * also contain original 160-bit capture and the final product, for either sign of the input. */
int numf_dilog_short_work(const numf_t *source, numf_t **result, __int128 *radius)
{
    if (!source || !result || !radius) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    unsigned __int128 argument;
    if (!numf_grid_magnitude_126(&view, &argument))
        return -1;
    if (argument > ((unsigned __int128)1 << 125))
        return 0;
    bool normalised = numf_top(source) < -5;
    if (!argument && !normalised)
        return 0;
    unsigned bits = !argument ? 0 : argument >> 64 ? 128u - (unsigned)__builtin_clzll((uint64_t)(argument >> 64)) :
                                                    64u - (unsigned)__builtin_clzll((uint64_t)argument);
    unsigned decay = 126 - bits;
    if (argument && !(argument & (argument - 1)))
        ++decay;
    if (!decay)
        return 0;
    unsigned degree = 1;
    while (degree < GRID_TERMS &&
            decay * (degree + !normalised) + 2 * (length(degree + 1) - 1) < 129)
        ++degree;
    pthread_once(&grid_once, initialise_grid);
    unsigned __int128 value = reciprocal_squares[degree];
    for (unsigned index = degree - 1; index > 0; --index) {
        unsigned __int128 product = numf_grid_product_126(value, argument);
        if (view.negative && product > reciprocal_squares[index])
            return 0;
        value = view.negative ? reciprocal_squares[index] - product : reciprocal_squares[index] + product;
    }
    if (!normalised)
        value = numf_grid_product_126(value, argument);
    uint64_t words[2] = {(uint64_t)value, value >> 64};
    numf_t *approximation = numf_from_words(words, words[1] ? 2 : words[0] != 0, -126,
                                           !normalised && view.negative, 128);
    if (normalised && approximation)
        numf_replace(&approximation, numf_binary(source, approximation, NUMF_MULTIPLY, 128));
    if (!approximation)
        return -1;
    *radius = normalised ? numf_top(approximation) + 10 - (__int128)numf_precision(approximation) : -122;
    *result = approximation;
    return 1;
}

/* Final germ rounding and enclosing identities share the same bounded approximation and radius. */
static int short_work(const numf_t *source, size_t precision, numf_t **result)
{
    if (precision > 106)
        return 0;
    numf_t *approximation = NULL;
    __int128 radius;
    int status = numf_dilog_short_work(source, &approximation, &radius);
    if (status <= 0)
        return status;
    __int128 allowance = radius - numf_top(approximation) + numf_precision(approximation);
    status = allowance > UINT_MAX ? 0 :
        numf_round_relative(approximation, allowance < 0 ? 0 : (unsigned)allowance, precision, result);
    numf_free(approximation);
    return status;
}

/* Whole-word truncation commutes with floor(2^bits/n^2), so wider immutable rows also serve
 * shorter grids without recomputing coefficients or forcing the caller to use the wider precision. */
static const dyadic_generation_t *borrow_dyadic_coefficients(size_t bits, size_t count)
{
    unsigned bank = count > 1 ? length(count - 1) : 0;
    if (!count || bank >= DYADIC_BANKS) {
        errno = EOVERFLOW;
        return NULL;
    }
    pthread_mutex_lock(&dyadic_lock);
    dyadic_generation_t *old = dyadic_coefficients[bank];
    if (old && old->bits >= bits && old->count >= count) {
        pthread_mutex_unlock(&dyadic_lock);
        return old;
    }
    size_t retained = old && old->bits > bits ? old->bits : bits;
    if (old && old->bits < bits && old->bits <= 32512 && 2 * old->bits > retained)
        retained = 2 * old->bits;
    dyadic_generation_t *created = calloc(1, sizeof(*created));
    uint64_t *unit = NULL;
    if (created) {
        created->bits = retained;
        created->words = retained / 64 + 1;
        created->count = old && old->count > count ? old->count : count;
        if (old && count > old->count)
            created->count = (size_t)1 << bank;
        created->values = calloc(created->words * created->count, sizeof(*created->values));
        unit = created->values ? calloc(created->words, sizeof(*unit)) : NULL;
    }
    if (!created || !unit) {
        if (created)
            free(created->values);
        free(created);
        pthread_mutex_unlock(&dyadic_lock);
        return NULL;
    }
    unit[retained / 64] = 1;
    for (size_t index = 1; index <= created->count; ++index)
        num_integer_divide_word_span(created->values + (index - 1) * created->words,
                                     unit, created->words, (uint64_t)index * index);
    free(unit);
    created->previous = old;
    dyadic_coefficients[bank] = created;
    pthread_mutex_unlock(&dyadic_lock);
    return created;
}

/* Exact binary-power arguments replace every Taylor product with the existing word shift.
 * Coefficient and shift floors contract by at most1/2; final truncation, source capture and
 * the geometric tail fit sixteen units on the selected grid. No per-term owner is created. */
static int dyadic_work(const numf_t *source, size_t precision, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    if (view.count != 1 || view.words[0] != 1 || view.scale < -6 || view.scale > -1 || precision > 64944)
        return 0;
    unsigned decay = (unsigned)-view.scale;
    size_t bits = (precision + 111) / 64 * 64, words = bits / 64 + 1;
    size_t degree = (bits + 16) / decay + 1;
    const dyadic_generation_t *generation = borrow_dyadic_coefficients(bits, degree);
    uint64_t *scratch = generation ? calloc(2 * words, sizeof(*scratch)) : NULL;
    if (!scratch)
        return -1;
    size_t skipped = (generation->bits - bits) / 64;
    uint64_t *value = scratch, *next = scratch + words;
    memcpy(value, generation->values + (degree - 1) * generation->words + skipped, words * sizeof(*value));
    bool valid = true;
    for (size_t index = degree - 1; index > 0; --index) {
        num_integer_shift_right_span(value, value, words, decay);
        memcpy(next, generation->values + (index - 1) * generation->words + skipped, words * sizeof(*next));
        if (num_integer_accumulate_words(next, value, words, view.negative)) {
            errno = EOVERFLOW;
            valid = false;
            break;
        }
        uint64_t *swap = value;
        value = next;
        next = swap;
    }
    numf_t *approximation = NULL;
    if (valid) {
        num_integer_shift_right_span(value, value, words, decay);
        approximation = numf_from_words(value, words, -(int64_t)bits, view.negative, bits);
    }
    free(scratch);
    if (!approximation)
        return -1;
    __int128 allowance = 4 - numf_top(approximation);
    int status = allowance > UINT_MAX ? 0 :
        numf_round_relative(approximation, allowance < 0 ? 0 : (unsigned)allowance, precision, result);
    numf_free(approximation);
    return status;
}

static size_t small_budget(size_t working, size_t decay, size_t index)
{
    size_t discarded = (index - 1) * decay;
    size_t bits = discarded >= working + 16 ? 32 : working + 16 - discarded;
    return bits < 32 ? 32 : bits > working ? working : bits;
}

/* Evaluate Li2(x)/x before multiplying by the original captured x. For |x|<1/64,
 * coefficient, multiplication and addition errors contract by at most1/64 at each Horner step.
 * Term j needs fewer bits by (j-1)*decay, with sixteen guard bits: its weighted rounding error
 * is bounded by a constant times 2^-working/j^2, whose sum stays bounded independently of degree.
 * The selected geometric tail is below2^(-working-32); source capture and the final product
 * fit the deliberately wider1024-ulp relative enclosure. Tiny exponents never become a grid zero. */
static int small_work(const numf_t *source, size_t working, size_t precision, numf_t **result)
{
    __int128 top = numf_top(source);
    size_t decay = top < -(__int128)(working + 32) ? working + 32 : (size_t)-top;
    size_t degree = (working + 32) / decay + 1, bits = (working + 63) / 64 * 64;
    const dyadic_generation_t *generation = borrow_dyadic_coefficients(bits, degree);
    if (!generation)
        return -1;
    size_t skipped = (generation->bits - bits) / 64, words = bits / 64 + 1;
    const uint64_t *row = generation->values + (degree - 1) * generation->words + skipped;
    numf_t *value = numf_from_words(row, words, -(int64_t)bits, false, small_budget(working, decay, degree));
    bool valid = value != NULL;
    for (size_t index = degree - 1; valid && index > 0; --index) {
        row = generation->values + (index - 1) * generation->words + skipped;
        size_t local = small_budget(working, decay, index);
        numf_t *coefficient = numf_from_words(row, words, -(int64_t)bits, false, local);
        valid = coefficient && numf_replace(&value, numf_binary(source, value, NUMF_MULTIPLY, local)) &&
                numf_replace(&value, numf_binary(coefficient, value, NUMF_ADD, local));
        numf_free(coefficient);
    }
    valid = valid && numf_replace(&value, numf_binary(source, value, NUMF_MULTIPLY, working));
    int status = valid ? numf_round_relative(value, 10, precision, result) : -1;
    numf_free(value);
    return status;
}

static numf_t *polynomial(const numf_t *t, size_t precision, const generation_t *generation, size_t count)
{
    numf_t *square = numf_binary(t, t, NUMF_MULTIPLY, precision);
    numf_t *value = square ? numf_with_precision(generation->values[count - 1], precision) : NULL;
    bool valid = value != NULL;
    for (size_t index = count - 1; valid && index > 0; --index)
        valid = numf_replace(&value, numf_binary(value, square, NUMF_MULTIPLY, precision)) &&
                numf_replace(&value, numf_binary(value, generation->values[index - 1], NUMF_ADD, precision));
    numf_t *quarter = valid ? numf_scaled(t, -2, false, precision) : NULL;
    valid = quarter && numf_replace(&value, numf_binary(value, square, NUMF_MULTIPLY, precision)) &&
            numf_replace(&value, numf_binary(value, quarter, NUMF_SUBTRACT, precision)) &&
            numf_replace(&value, numf_with_long(value, 1, NUMF_ADD, precision)) &&
            numf_replace(&value, numf_binary(value, t, NUMF_MULTIPLY, precision));
    numf_free(square);
    numf_free(quarter);
    if (!valid) {
        numf_free(value);
        return NULL;
    }
    return value;
}

static void *evaluate(void *context)
{
    const request_t *request = context;
    if (request->precision > 106 && request->precision <= 64944) {
        numf_t *owned = NULL, *rounded = NULL;
        size_t grid_bits = (request->precision + 111) / 64 * 64;
        const numf_t *source = numr_float_operand(request->source, grid_bits + 32, &owned);
        int status = source ? dyadic_work(source, request->precision, &rounded) : -1;
        numf_free(owned);
        if (status < 0)
            return NULL;
        if (status > 0)
            return escaped(rounded);
    }
    if (request->precision <= 106) {
        numf_t *owned = NULL, *rounded = NULL;
        const numf_t *source = numr_float_operand(request->source, 160, &owned);
        int status = !source ? -1 : admitted(source) ? short_work(source, request->precision, &rounded) : 0;
        numf_free(owned);
        if (status < 0)
            return NULL;
        if (status > 0)
            return escaped(rounded);
    }
    for (size_t extra = 80; extra <= 10240; extra *= 2) {
        if (request->precision > 65024 - extra) {
            errno = ERANGE;
            return NULL;
        }
        size_t working = request->precision + extra, count = (working + 37) / 6;
        numf_t *owned = NULL, *argument = NULL, *logarithm = NULL, *value = NULL, *rounded = NULL;
        const numf_t *source = numr_float_operand(request->source, working + 32, &owned);
        int status = -1;
        if (source && !admitted(source)) {
            numf_free(owned);
            errno = EDOM;
            return NULL;
        }
        if (source && numf_top(source) < -5) {
            status = small_work(source, working, request->precision, &rounded);
            if (!status && numf_top(source) < -(__int128)request->precision - 16)
                status = tiny_exact(request->source, request->precision, &rounded);
            numf_free(owned);
            if (status < 0)
                return NULL;
            if (status > 0)
                return escaped(rounded);
            continue;
        }
        argument = source ? numf_scaled(source, 0, true, working + 32) : NULL;
        logarithm = argument ? numf_eval_work(NUMF_LOG1P, argument, working + 32) : NULL;
        logarithm = numf_scaled_take(logarithm, 0, true);
        const generation_t *generation = logarithm ? borrow_coefficients(working, count) : NULL;
        value = generation ? polynomial(logarithm, working, generation, count) : NULL;
        if (value) {
            /* |t|<3/4 gives a 1/64 coefficient-tail ratio. Source/logarithm errors propagate
             * through |d Li2(1-exp(-t))/dt|<3. Coefficient conversion and fewer than4*N+16
             * bounded operations fit 2^(24+2*bit_length(q)-q), including the omitted tail.
             * An original rational capture differs by at most one working relative ulp. */
            __int128 radius = 24 + 2 * length(working) - (__int128)working;
            __int128 allowance = radius - numf_top(value) + numf_precision(value);
            status = allowance > UINT_MAX ? 0 :
                numf_round_relative(value, allowance < 0 ? 0 : (unsigned)allowance,
                                      request->precision, &rounded);
        }
        numf_free(owned);
        numf_free(argument);
        numf_free(logarithm);
        numf_free(value);
        if (status < 0)
            return NULL;
        if (status > 0)
            return escaped(rounded);
    }
    errno = ERANGE;
    return NULL;
}

/* Attempt the private original-source real germ without changing caller precision or host rounding mode. */
numf_t *numf_dilog_germ(const numr_t *source, size_t precision)
{
    if (!num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    numf_t *tiny = NULL;
    int tiny_status = tiny_original(source, precision, &tiny);
    if (tiny_status < 0)
        return NULL;
    if (tiny_status > 0)
        return escaped(tiny);
    if (numr_kind(source) == NUMR_INVALID) {
        errno = EINVAL;
        return NULL;
    }
    if (numr_is_zero(source)) {
        numf_t *zero = numf_small(0, precision);
        zero = numf_scaled_take(zero, 0, numr_signbit(source));
        return escaped(zero);
    }
    request_t request = {source, precision};
    return numf_workspace_run(evaluate, &request);
}
