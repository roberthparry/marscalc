/**
 * @file number_hypergeometric.c
 * @brief Native defining hypergeometric series with original-parameter refinement.
 *
 * Exact terminating polynomials retain rational or Cartesian exact arithmetic. Other finite series
 * materialise every original Numr component at each guarded attempt. Real work avoids imaginary
 * owners; Cartesian products share the complex module's controlled arithmetic. A monotone bound on
 * every subsequent term ratio supplies the omitted-tail radius. Cancellation and operation-count
 * allowances accompany the sum, and two independently widened endpoint decisions must agree.
 * This finite-resource refinement remains experimental rather than a universal rounding certificate.
 */
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_HYPERGEOMETRIC_INTERNAL_ACCESS
#include "number_hypergeometric.h"

typedef struct {
    numf_t *part[2];
} pair_t;

typedef struct {
    const numr_t *sources;
    size_t upper, lower, precision, degree;
    bool nonreal, cartesian, real_result;
} request_t;

static unsigned length(size_t value)
{
    return value ? 64u - (unsigned)__builtin_clzll(value) : 0;
}

static __int128 maximum(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static __int128 top(const pair_t *value)
{
    __int128 real = numf_top(value->part[0]);
    return value->part[1] ? maximum(real, numf_top(value->part[1])) : real;
}

static void clear(pair_t *value)
{
    numf_clear(value->part, 2);
}

static bool valid(const pair_t *value, bool nonreal)
{
    return value->part[0] && (!nonreal || value->part[1]);
}

static bool replace(pair_t *value, pair_t next, bool nonreal)
{
    if (!valid(&next, nonreal)) { clear(&next); return false; }
    clear(value);
    *value = next;
    return true;
}

static pair_t small(long real, size_t working, bool nonreal)
{
    return (pair_t){{numf_small(real, working), nonreal ? numf_small(0, working) : NULL}};
}

static pair_t clone(const pair_t *value, size_t working, bool nonreal)
{
    return (pair_t){{numf_with_precision(value->part[0], working),
                    nonreal ? numf_with_precision(value->part[1], working) : NULL}};
}

static pair_t binary(const pair_t *a, const pair_t *b, numf_operation_t operation,
                     size_t working, bool nonreal)
{
    pair_t result = {0};
    if (!nonreal || operation == NUMF_ADD) {
        result.part[0] = numf_binary(a->part[0], b->part[0], operation, working);
        if (nonreal)
            result.part[1] = numf_binary(a->part[1], b->part[1], operation, working);
    } else {
        const numf_t *left[2] = {a->part[0], a->part[1]}, *right[2] = {b->part[0], b->part[1]};
        if (operation == NUMF_MULTIPLY)
            numc_product_work_parts(left, right, working, result.part);
        else
            numc_quotient_work_parts(left, right, working, result.part);
    }
    return result;
}

/* Upward binary64 bounds derive from the correctly rounded native 64-bit norm, not a host
 * transcendental estimate. Eight norm ulps cover both its rounding and the wider input captures;
 * integer ceiling then retains53 bits without a floating conversion rounding down. */
static double radius(const pair_t *value, bool nonreal)
{
    const numf_t *coordinates[2] = {value->part[0], value->part[1]};
    numf_t *norm = numf_norm(coordinates, nonreal ? 2 : 1, 64);
    numf_view_t view;
    if (!norm || !numf_borrow(norm, &view)) { numf_free(norm); return NAN; }
    if (!view.count) { numf_free(norm); return 0; }
    __int128 exponent = numf_top(norm);
    unsigned bits = 64u - (unsigned)__builtin_clzll(view.words[0]);
    unsigned __int128 normalised = (unsigned __int128)view.words[0] << (64 - bits);
    uint64_t rounded = (uint64_t)((normalised + 8 + 2047) >> 11);
    numf_free(norm);
    if (exponent > 1000) return INFINITY;
    if (exponent < -1000) return 0x1p-1000;
    return ldexp((double)rounded, (int)exponent - 53);
}

/* For every k>=n, |k+a|<=k+|a| and |k+b|>=k-|b|. A lower parameter with positive
 * real part instead has |k+b|>=k. The normalised factors and non-positive power of k decrease.
 * One nextafter per basic operation makes every positive coarse factor an upper bound in any host mode. */
static bool bounded_tail(const request_t *request, const double *bounds,
                          double argument, size_t n)
{
    if (request->upper > request->lower + 1 || !isfinite(argument)) return false;
    double ratio = argument;
    if (request->upper <= request->lower)
        for (size_t i = 0; i <= request->lower - request->upper; ++i)
            ratio = nextafter(ratio / n, INFINITY);
    for (size_t i = 0; i < request->upper + request->lower; ++i) {
        double quotient = nextafter(bounds[i] / n, INFINITY);
        if (i < request->upper) {
            double factor = nextafter(1 + quotient, INFINITY);
            ratio = nextafter(ratio * factor, INFINITY);
        } else if (bounds[i] > 0) {
            double factor = nextafter(1 - quotient, -INFINITY);
            if (!(factor > 0)) return false;
            ratio = nextafter(ratio / factor, INFINITY);
        }
    }
    return ratio <= .875;
}

/* Reconstruct each coefficient from its original captured parameter, avoiding accumulated shifts.
 * A near-zero shifted parameter adds its lost leading bits to the shared conditioning allowance. */
static int step_product(pair_t *value, const pair_t *parameters, size_t count, size_t n,
                         size_t working, bool nonreal, bool paired, __int128 *loss)
{
    for (size_t i = 0; i < count; ++i) {
        numf_t *real = numf_with_long(parameters[i].part[0], (long)n, NUMF_ADD, working + 32);
        pair_t shifted = {{real, parameters[i].part[1]}};
        if (!real) return -1;
        if (paired && numf_top(parameters[i].part[1]) != INT64_MIN) {
            numf_t *rr = numf_binary(real, real, NUMF_MULTIPLY, working + 32);
            numf_t *ii = numf_binary(parameters[i].part[1], parameters[i].part[1], NUMF_MULTIPLY, working + 32);
            numf_t *norm = rr && ii ? numf_binary(rr, ii, NUMF_ADD, working + 32) : NULL;
            numf_free(rr); numf_free(ii); numf_free(real);
            if (!norm) return -1;
            real = norm;
            shifted = (pair_t){{norm, NULL}};
            ++i;
        }
        __int128 shifted_top = top(&shifted), source_top = top(parameters + i);
        if (shifted_top == INT64_MIN) { numf_free(real); return 0; }
        *loss = maximum(*loss, source_top - shifted_top + 2);
        bool ok = replace(value, binary(value, &shifted, NUMF_MULTIPLY, working, nonreal), nonreal);
        numf_free(real);
        if (!ok) return -1;
    }
    return 1;
}

/* The 0F1 denominator is simply (n+1)*(b+n). Its two coordinates need no general Cartesian
 * product with an allocated real integer, and the fixed argument is borrowed throughout the series. */
static int confluent_denominator(pair_t *value, const pair_t *parameter, size_t n,
                                  size_t working, bool nonreal, __int128 *loss)
{
    numf_t *real = numf_with_long(parameter->part[0], (long)n, NUMF_ADD, working + 32);
    if (!real) return -1;
    pair_t shifted = {{real, parameter->part[1]}};
    __int128 shifted_top = top(&shifted);
    if (shifted_top == INT64_MIN) { numf_free(real); return 0; }
    *loss = maximum(*loss, top(parameter) - shifted_top + 2);
    value->part[0] = numf_with_long(real, (long)n + 1, NUMF_MULTIPLY, working);
    if (nonreal) value->part[1] = numf_with_long(parameter->part[1], (long)n + 1, NUMF_MULTIPLY, working);
    numf_free(real);
    return valid(value, nonreal) ? 1 : -1;
}

typedef struct {
    pair_t product, denominator, total;
} split_node_t;

static void split_clear(split_node_t *node)
{
    clear(&node->product); clear(&node->denominator); clear(&node->total);
}

/* An interval carries P, Q and T with partial sum T/Q. Combining adjacent intervals uses
 * T=T_left*Q_right+P_left*T_right, so the complete tree performs only one final division. */
static bool split_interval(const request_t *request, const pair_t *parameters, size_t working,
                            unsigned first, unsigned count, split_node_t *node)
{
    bool nonreal = request->nonreal && !request->real_result;
    if (count == 1) {
        node->product = clone(parameters + request->upper + request->lower, working, nonreal);
        node->denominator = small((long)first + 1, working, nonreal);
        __int128 loss = 0;
        bool ok = valid(&node->product, nonreal) && valid(&node->denominator, nonreal) &&
            step_product(&node->product, parameters, request->upper, first, working,
                          nonreal, request->real_result, &loss) > 0 &&
            step_product(&node->denominator, parameters + request->upper, request->lower, first, working,
                          nonreal, request->real_result, &loss) > 0;
        if (ok) node->total = clone(&node->denominator, working, nonreal);
        return ok && valid(&node->total, nonreal);
    }
    unsigned left_count = count / 2;
    split_node_t left = {0}, right = {0};
    pair_t a = {0}, b = {0};
    bool ok = split_interval(request, parameters, working, first, left_count, &left) &&
              split_interval(request, parameters, working, first + left_count, count - left_count, &right);
    if (ok) {
        a = binary(&left.total, &right.denominator, NUMF_MULTIPLY, working, nonreal);
        b = binary(&left.product, &right.total, NUMF_MULTIPLY, working, nonreal);
        ok = valid(&a, nonreal) && valid(&b, nonreal);
    }
    if (ok) {
        node->total = binary(&a, &b, NUMF_ADD, working, nonreal);
        node->product = binary(&left.product, &right.product, NUMF_MULTIPLY, working, nonreal);
        node->denominator = binary(&left.denominator, &right.denominator, NUMF_MULTIPLY, working, nonreal);
        ok = valid(&node->total, nonreal) && valid(&node->product, nonreal) && valid(&node->denominator, nonreal);
    }
    clear(&a); clear(&b); split_clear(&left); split_clear(&right);
    return ok;
}

/* Positive lower real parts give a monotone norm majorant. Scaled binary64 mantissas prevent
 * its tail from underflowing at high precision. Generous endpoint margins cover source captures
 * and basic host rounding; this pilot computes only bounds and never supplies numerical digits. */
static unsigned split_count(const request_t *request, const pair_t *parameters, size_t working,
                              const double *bounds, double argument, __int128 *peak, __int128 *tail)
{
    double upper[8], lower[8];
    size_t count = request->upper + request->lower;
    for (size_t i = 0; i < count; ++i) {
        numf_view_t view;
        if (!numf_borrow(parameters[i].part[0], &view)) return 0;
        double real = numf_trial_value(&view);
        if (real < .125 || real > 16) return 0;
        if (i < request->upper) {
            upper[i] = radius(parameters + i, request->nonreal);
            if (!(upper[i] <= 17)) return 0;
        } else lower[i - request->upper] = nextafter(real * (1 - 0x1p-46), -INFINITY);
    }
    double fraction = .5;
    __int128 exponent = 1;
    *peak = 1;
    for (unsigned n = 0; n < 8192; ++n) {
        double ratio = nextafter(argument / (n + 1), INFINITY);
        for (size_t i = 0; i < request->upper; ++i)
            ratio = nextafter(ratio * nextafter(n + upper[i], INFINITY), INFINITY);
        for (size_t i = 0; i < request->lower; ++i)
            ratio = nextafter(ratio / nextafter(n + lower[i], -INFINITY), INFINITY);
        int shift;
        fraction = frexp(nextafter(fraction * ratio, INFINITY), &shift);
        exponent += shift;
        *peak = maximum(*peak, exponent);
        if (exponent < -(__int128)working - 16 && n >= 8 &&
            bounded_tail(request, bounds, argument, n + 1)) {
            *tail = exponent + 4;
            return n + 1;
        }
    }
    return 0;
}

/* Bounded wide inputs use a balanced product tree; other inputs retain the ordinary series.
 * The absolute majorant and a cubic operation-count allowance accompany final rounding. Positive
 * real parts keep all relative coefficient perturbations bounded; tiny result components still need
 * independent endpoint agreement and can force a much wider retry from the original sources. */
static int split_series(const request_t *request, const pair_t *parameters, size_t working,
                         const double *bounds, double argument, pair_t *sum, __int128 *error)
{
    if (working < 1024 || request->degree != SIZE_MAX || request->upper + request->lower > 8 ||
        !(argument > 0 && argument <= 8) ||
        (request->upper == request->lower + 1 && argument > .625)) return 0;
    if ((!request->nonreal || request->real_result) && request->upper) return 0;
    __int128 peak, tail;
    unsigned count = split_count(request, parameters, working, bounds, argument, &peak, &tail);
    if (!count) return 0;
    split_node_t node = {0};
    bool nonreal = request->nonreal && !request->real_result;
    bool ok = split_interval(request, parameters, working, 0, count, &node);
    if (ok) {
        *sum = binary(&node.total, &node.denominator, NUMF_DIVIDE, working, nonreal);
        ok = valid(sum, nonreal);
    }
    split_clear(&node);
    *error = maximum(tail, peak - (__int128)working + 3 * length(count + 1) +
                           length(request->upper + request->lower + 8) + 32) + 1;
    return ok ? 1 : -1;
}

static int series(const request_t *request, size_t working, pair_t *sum, __int128 *error)
{
    size_t count = request->upper + request->lower, total = count + 1;
    pair_t *parameters = calloc(total, sizeof(*parameters));
    double *bounds = count ? calloc(count, sizeof(*bounds)) : NULL;
    pair_t term = {0}, factor = {0}, denominator = {0};
    bool nonreal = request->nonreal && !request->real_result;
    int status = -1;
    if (!parameters || (count && !bounds)) goto finish;
    for (size_t i = 0; i < total; ++i) {
        parameters[i].part[0] = numr_float_copy(request->sources + 2 * i, working + 32);
        if (request->nonreal) parameters[i].part[1] = numr_float_copy(request->sources + 2 * i + 1, working + 32);
        if (!valid(parameters + i, request->nonreal)) goto finish;
        if (i < count) {
            __int128 magnitude = top(parameters + i);
            bounds[i] = magnitude > 1000 ? INFINITY : magnitude < -1000 ? 0x1p-998 :
                        ldexp(1, (int)magnitude + 2);
            numf_view_t real;
            if (!numf_borrow(parameters[i].part[0], &real)) goto finish;
            if (i >= request->upper && real.count && !real.negative) bounds[i] = 0;
        }
    }
    double argument = radius(parameters + count, request->nonreal);
    if (isnan(argument)) goto finish;
    status = split_series(request, parameters, working, bounds, argument, sum, error);
    if (status) goto finish;
    status = -1;
    *sum = small(1, working, nonreal);
    term = small(1, working, nonreal);
    if (!valid(sum, nonreal) || !valid(&term, nonreal)) goto finish;
    __int128 peak = 1, loss = 0;
    bool confluent = request->upper == 0 && request->lower == 1 && !request->real_result;
    for (size_t n = 0; n < 200000; ++n) {
        if (request->degree != SIZE_MAX && n == request->degree) {
            *error = peak - (__int128)working + 2 * length(n + 1) + length(count + 8) + loss + 24;
            status = 1;
            goto finish;
        }
        status = -1;
        if (confluent) {
            status = confluent_denominator(&denominator, parameters, n, working, nonreal, &loss);
        } else {
            factor = clone(parameters + count, working, nonreal);
            denominator = small((long)n + 1, working, nonreal);
            if (!valid(&factor, nonreal) || !valid(&denominator, nonreal)) goto finish;
            status = step_product(&factor, parameters, request->upper, n, working, nonreal, request->real_result, &loss);
            if (status <= 0) goto finish;
            status = step_product(&denominator, parameters + request->upper, request->lower,
                                  n, working, nonreal, request->real_result, &loss);
        }
        if (status <= 0) goto finish;
        const pair_t *coefficient = confluent ? parameters + count : &factor;
        if (!replace(&term, binary(&term, coefficient, NUMF_MULTIPLY, working, nonreal), nonreal) ||
            !replace(&term, binary(&term, &denominator, NUMF_DIVIDE, working, nonreal), nonreal) ||
            !replace(sum, binary(sum, &term, NUMF_ADD, working, nonreal), nonreal)) {
            status = -1;
            goto finish;
        }
        clear(&factor); clear(&denominator);
        __int128 term_top = top(&term);
        peak = maximum(peak, maximum(term_top, top(sum)));
        __int128 roundoff = peak - (__int128)working + 2 * length(n + 2) + length(count + 8) + loss + 24;
        __int128 smallest = top(sum);
        if (nonreal && !request->real_result) {
            __int128 real_top = numf_top(sum->part[0]), imaginary_top = numf_top(sum->part[1]);
            if (real_top != INT64_MIN && imaginary_top != INT64_MIN)
                smallest = real_top < imaginary_top ? real_top : imaginary_top;
        }
        if (request->degree == SIZE_MAX && n >= 8 && !(n % 8) &&
            term_top < smallest - (__int128)request->precision - 16 &&
            bounded_tail(request, bounds, argument, n + 1)) {
            *error = maximum(roundoff, term_top + 4) + 1;
            status = 1;
            goto finish;
        }
    }
    status = 0;
finish:
    clear(&term); clear(&factor); clear(&denominator);
    if (parameters)
        for (size_t i = 0; i < total; ++i) clear(parameters + i);
    free(parameters); free(bounds);
    return status;
}

/* A real defining series can round directly to one under a uniform ratio bound. For p<=q+1,
 * p+q<=4, upper component magnitudes<=2 and lower real parts>=1/2, every later ratio is below
 * 2^12*|z|: |a+n|<=n+4 and |b+n|>=n+1/2, with at most four factors. If floor(log2|z|)
 * is below-precision-20, the entire non-constant tail is below2^(-precision-6), inside both
 * nearest-even neighbours of one. Non-real results are excluded; exact conjugate pairs may prove
 * a real result. All bounds inspect complete original values and no named coordinate is narrowed. */
static int tiny_real_series(const request_t *request, pair_t *answer)
{
    if (request->degree != SIZE_MAX || (request->nonreal && !request->real_result) ||
        request->upper > request->lower + 1 || request->upper + request->lower > 4) return 0;
    size_t count = request->upper + request->lower;
    const numr_t *coordinate = request->sources + 2 * count;
    if (numr_is_named(coordinate) || !numr_is_zero(coordinate + 1)) return 0;
    int saved = errno;
    errno = 0;
    long exponent = num_get_exponent2(numr_borrow_number(coordinate));
    if (errno) return -1;
    if ((__int128)exponent >= -(__int128)request->precision - 20) { errno = saved; return 0; }
    number_t negative_two = num_create_from_long(-2);
    for (size_t i = 0; i < count; ++i) {
        const numr_t *source = request->sources + 2 * i;
        if (numr_is_named(source) || numr_is_named(source + 1)) { errno = saved; return 0; }
        number_t real = numr_borrow_number(source), imaginary = numr_borrow_number(source + 1);
        bool allowed = i < request->upper ?
            num_cmp(real, negative_two) >= 0 && num_cmp(real, NUM_TWO) <= 0 &&
            num_cmp(imaginary, negative_two) >= 0 && num_cmp(imaginary, NUM_TWO) <= 0 :
            num_cmp(real, NUM_HALF) >= 0;
        if (errno) return -1;
        if (!allowed) { errno = saved; return 0; }
    }
    *answer = small(1, request->precision, request->nonreal);
    if (!valid(answer, request->nonreal)) { clear(answer); return -1; }
    errno = saved;
    return 1;
}

static void *workspace(void *context)
{
    const request_t *request = context;
    pair_t previous = {0};
    void *answer = NULL;
    if (request->degree == SIZE_MAX) {
        pair_t bounded = {0};
        int status = tiny_real_series(request, &bounded);
        if (!status) status = num_hypergeometric_short(request->sources, request->upper, request->lower,
                                                       request->nonreal, request->real_result,
                                                       request->precision, bounded.part);
        if (status > 0) {
            if (request->cartesian) {
                if (!request->nonreal) bounded.part[1] = numf_small(0, request->precision);
                if (bounded.part[1]) answer = numc_capture_floats(bounded.part[0], bounded.part[1]);
            } else if (numf_escape(bounded.part)) {
                answer = bounded.part[0]; bounded.part[0] = NULL;
            }
        }
        clear(&bounded);
        if (status || answer) return answer;
    }
    size_t initial = request->upper == 0 && request->lower == 1 && request->precision <= 512 ? 64 : 96;
    for (size_t extra = initial; extra <= 32768 && request->precision <= 63840 - extra;) {
        size_t working = request->precision + extra;
        pair_t value = {0}, rounded = {0};
        __int128 error = 0;
        int status = series(request, working, &value, &error);
        if (status > 0) {
            unsigned parts = request->nonreal ? 2 : 1;
            for (unsigned i = 0; i < parts && status > 0; ++i) {
                if (i && request->real_result)
                    rounded.part[i] = numf_small(0, request->precision);
                else
                    status = numf_round_absolute(value.part[i], error, request->precision, rounded.part + i);
                if (!rounded.part[i] && status > 0) status = -1;
            }
        }
        clear(&value);
        if (status < 0) { clear(&rounded); break; }
        bool agrees = status > 0 && numf_same_rounding(previous.part[0], rounded.part[0]) &&
            (!request->nonreal || numf_same_rounding(previous.part[1], rounded.part[1]));
        clear(&previous);
        if (agrees) {
            if (request->cartesian) {
                if (!request->nonreal) rounded.part[1] = numf_small(0, request->precision);
                if (rounded.part[1]) answer = numc_capture_floats(rounded.part[0], rounded.part[1]);
            } else if (numf_escape(rounded.part)) {
                answer = rounded.part[0];
                rounded.part[0] = NULL;
            }
            clear(&rounded);
            break;
        }
        previous = rounded;
        errno = ERANGE;
        if (extra == 32768) break;
        extra = extra >= 16384 ? extra + 4096 : extra * 2;
    }
    clear(&previous);
    if (!answer && !errno) errno = ERANGE;
    return answer;
}

/* Read integral parameter identities before any finite capture can turn a nearby value into a pole. */
static int nonpositive_index(number_t value, size_t *index)
{
    if (!num_is_integer(value) || num_sign(value) > 0) return 0;
    numr_t real = num_backend_of(&value)->kind == NUMBER_COMPLEX ?
        *numc_component(num_payload(&value), NUMC_REAL) : num_real_borrow(value);
    const numf_t *ordinary = numr_ordinary_float_borrow(&real);
    if (ordinary) {
        numf_view_t view;
        if (!numf_borrow(ordinary, &view)) return -1;
        if (!view.count) { *index = 0; return 1; }
        if (numf_top(ordinary) > 18) { *index = SIZE_MAX - 1; return 1; }
        if (view.count == 1 && view.scale >= 0 && view.scale <= 18) {
            *index = (size_t)(view.words[0] << view.scale);
            return 1;
        }
    }
    number_t scalar = num_real_part(value), numerator = {0}, denominator = {0}, absolute = {0};
    unsigned long native;
    bool ok = num_is_valid(scalar) && number_real_fraction_parts(scalar, &numerator, &denominator);
    if (ok) absolute = num_abs(numerator);
    ok = ok && num_is_valid(absolute);
    bool fits = ok && num_to_ulong(absolute, &native);
    num_destroy(&scalar); num_destroy(&numerator); num_destroy(&denominator); num_destroy(&absolute);
    *index = fits && native < SIZE_MAX ? (size_t)native : SIZE_MAX - 1;
    return ok ? 1 : -1;
}

typedef struct { __int128 real, imaginary; } gaussian_t;

typedef struct {
    gaussian_t numerator;
    int64_t scale;
    size_t precision;
    bool cartesian;
} gaussian_request_t;

static bool gaussian_product(gaussian_t a, gaussian_t b, gaussian_t *result)
{
    return num_gaussian128_product(a.real, a.imaginary, b.real, b.imaginary,
                                    &result->real, &result->imaginary);
}

static void *gaussian_workspace(void *context)
{
    const gaussian_request_t *request = context;
    __int128 coordinates[2] = {request->numerator.real, request->numerator.imaginary};
    numf_t *parts[2] = {0};
    void *result = NULL;
    for (unsigned i = 0; i < (request->cartesian ? 2u : 1u); ++i) {
        unsigned __int128 magnitude = coordinates[i] < 0 ? 0 - (unsigned __int128)coordinates[i] :
                                                         (unsigned __int128)coordinates[i];
        uint64_t words[2] = {(uint64_t)magnitude, (uint64_t)(magnitude >> 64)};
        parts[i] = numf_from_words(words, 2, request->scale, coordinates[i] < 0, request->precision);
        if (!parts[i]) goto finish;
    }
    if (request->cartesian) result = numc_capture_floats(parts[0], parts[1]);
    else if (numf_escape(parts)) { result = parts[0]; parts[0] = NULL; }
finish:
    numf_clear(parts, 2);
    return result;
}

/* A common binary denominator turns a finite binomial into exact Gaussian-integer powering.
 * Checked128-bit products reject overflow before publication; wider inputs retain the exact rational
 * path. Only the final two dyadic coordinates acquire numerical owners and rounding. */
static int gaussian_polynomial(const numr_t sources[2], size_t degree, size_t precision,
                                bool cartesian, number_t *result)
{
    numf_view_t views[2] = {{0}};
    int64_t common = 0;
    for (unsigned i = 0; i < 2; ++i) {
        if (numr_is_zero(sources + i)) continue;
        const numf_t *ordinary = numr_ordinary_float_borrow(sources + i);
        if (!ordinary || !numf_borrow(ordinary, views + i) || views[i].count > 2) return 0;
        if (views[i].scale < common) common = views[i].scale;
    }
    if (common < -120) return 0;
    __int128 coordinates[2] = {0};
    for (unsigned i = 0; i < 2; ++i) {
        if (!views[i].count) continue;
        __int128 shift = (__int128)views[i].scale - common;
        if (shift < 0 || shift >= 126) return 0;
        unsigned __int128 magnitude = views[i].words[0];
        if (views[i].count == 2) magnitude |= (unsigned __int128)views[i].words[1] << 64;
        if (magnitude > ((((unsigned __int128)1 << 126) - 1) >> (unsigned)shift)) return 0;
        magnitude <<= (unsigned)shift;
        coordinates[i] = views[i].negative ? -(__int128)magnitude : (__int128)magnitude;
    }
    gaussian_t factor, value = {1, 0};
    if (__builtin_sub_overflow((__int128)1 << (unsigned)-common, coordinates[0], &factor.real)) return 0;
    factor.imaginary = -coordinates[1];
    for (size_t power = degree; power;) {
        gaussian_t next;
        if (power & 1) {
            if (!gaussian_product(value, factor, &next)) return 0;
            value = next;
        }
        power >>= 1;
        if (power) {
            if (!gaussian_product(factor, factor, &next)) return 0;
            factor = next;
        }
    }
    gaussian_request_t request = {value, common * (int64_t)degree, precision, cartesian};
    void *owner = numf_workspace_run(gaussian_workspace, &request);
    *result = cartesian ? num_complex_publish(owner) : num_float_publish(owner);
    return num_is_valid(*result) ? 1 : -1;
}

static bool replace_number(number_t *value, number_t next)
{
    if (!num_is_valid(next)) return false;
    num_destroy(value);
    *value = next;
    return true;
}

/* Adjacent exact conjugate pairs prove a real defining series at a real argument. The proof
 * compares full original components and declines named approximations; rounded work never establishes
 * a structural zero. Each parameter is visited once and arbitrary non-adjacent pairs remain general. */
static bool conjugate_pairs(const number_t *values, size_t count, const numr_t *sources)
{
    for (size_t i = 0; i < count; ++i) {
        if (numr_is_zero(sources + 2 * i + 1)) continue;
        if (i + 1 == count || numr_is_named(sources + 2 * i) || numr_is_named(sources + 2 * i + 1) ||
            numr_is_named(sources + 2 * i + 2) || numr_is_named(sources + 2 * i + 3)) return false;
        number_t conjugate = num_conj(values[i]);
        bool equal = num_is_valid(conjugate) && num_eq(conjugate, values[i + 1]);
        num_destroy(&conjugate);
        if (!equal) return false;
        ++i;
    }
    return true;
}

/* Finite exact sums never pass through a floating approximation, even outside the convergence disk. */
static number_t polynomial(const number_t *upper, size_t p, const number_t *lower, size_t q,
                            number_t z, size_t degree)
{
    if (p == 1 && !q) {
        number_t factor = num_sub(NUM_ONE, z), result = num_clone(NUM_ONE);
        bool ok = num_is_valid(factor) && num_is_valid(result);
        for (size_t power = degree; ok && power;) {
            if (power & 1) ok = replace_number(&result, num_mul(result, factor));
            power >>= 1;
            if (ok && power) ok = replace_number(&factor, num_mul(factor, factor));
        }
        if (!ok) num_destroy(&result);
        num_destroy(&factor);
        return result;
    }
    number_t sum = num_clone(NUM_ONE), term = num_clone(NUM_ONE);
    bool ok = num_is_valid(sum) && num_is_valid(term);
    for (size_t n = 0; ok && n < degree; ++n) {
        number_t numerator = num_clone(z), denominator = num_create_from_long((long)n + 1);
        for (size_t i = 0; ok && i < p + q; ++i) {
            number_t shift = num_add_long(i < p ? upper[i] : lower[i - p], (long)n);
            number_t *factor = i < p ? &numerator : &denominator;
            ok = num_is_valid(shift) && replace_number(factor, num_mul(*factor, shift));
            num_destroy(&shift);
        }
        ok = ok && replace_number(&term, num_mul(term, numerator)) &&
             replace_number(&term, num_div(term, denominator)) && replace_number(&sum, num_add(sum, term));
        num_destroy(&numerator); num_destroy(&denominator);
    }
    num_destroy(&term);
    if (!ok) num_destroy(&sum);
    return sum;
}

/* Ordinary floating coordinates are exact dyadics. Finite polynomials can use their exact ratios
 * to settle cancellation and midpoint cases before rounding once. Named irrational coordinates
 * retain the original-source numerical path rather than acquiring invented exact binary digits. */
static number_t exact_coordinate(number_t value)
{
    number_t numerator = {0}, denominator = {0}, result = {0};
    if (number_real_fraction_parts(value, &numerator, &denominator)) result = num_div(numerator, denominator);
    num_destroy(&numerator); num_destroy(&denominator);
    return result;
}

/* For a=1/2 and a positive real complement, one exact rational square root replaces logarithm,
 * exponentiation and reciprocal rounding. Original dyadic/exact coordinates supply the fraction. */
static number_t reciprocal_root(number_t argument, size_t precision)
{
    number_t scalar = num_real_part(argument), exact = {0}, complement = {0};
    number_t numerator = {0}, denominator = {0}, result = {0};
    if (num_is_valid(scalar)) exact = exact_coordinate(scalar);
    if (num_is_valid(exact)) complement = num_sub(NUM_ONE, exact);
    if (num_is_valid(complement) && number_real_fraction_parts(complement, &numerator, &denominator))
        result = num_float_publish(numf_sqrt_fraction(denominator, numerator, precision));
    num_destroy(&scalar); num_destroy(&exact); num_destroy(&complement);
    num_destroy(&numerator); num_destroy(&denominator);
    return result;
}

static number_t dyadic_polynomial(const number_t *upper, size_t p, const number_t *lower, size_t q,
                                   number_t z, size_t degree, size_t precision, bool cartesian)
{
    size_t count = p + q + 1;
    number_t *arguments = calloc(count, sizeof(*arguments)), result = {0};
    if (!arguments) return result;
    for (size_t i = 0; i < count; ++i) {
        number_t source = i < p ? upper[i] : i < p + q ? lower[i - p] : z;
        if (!cartesian) {
            arguments[i] = exact_coordinate(source);
            if (!num_is_valid(arguments[i])) goto finish;
            continue;
        }
        number_t real = num_real_part(source), imaginary = num_imag_part(source);
        number_t re = num_is_valid(real) ? exact_coordinate(real) : (number_t){0};
        number_t im = num_is_valid(imaginary) ? exact_coordinate(imaginary) : (number_t){0};
        num_destroy(&real); num_destroy(&imaginary);
        if (num_is_valid(re) && num_is_valid(im))
            arguments[i] = cartesian ? num_create_from_parts(re, im) : num_clone(re);
        num_destroy(&re); num_destroy(&im);
        if (!num_is_valid(arguments[i])) goto finish;
    }
    number_t exact = polynomial(arguments, p, arguments + p, q, arguments[count - 1], degree);
    if (num_is_valid(exact)) {
        numr_t re = num_real_borrow(exact), im = num_real_borrow(NUM_ZERO);
        if (num_backend_of(&exact)->kind == NUMBER_COMPLEX) {
            const numc_t *value = num_payload(&exact);
            re = *numc_component(value, NUMC_REAL);
            im = *numc_component(value, NUMC_IMAGINARY);
        }
        numf_t *a = numr_float_copy(&re, precision), *b = cartesian ? numr_float_copy(&im, precision) : NULL;
        result = cartesian ? num_complex_publish(a && b ? numc_capture_floats(a, b) : NULL) :
                            num_float_publish(a);
        if (cartesian) numf_free(a);
        numf_free(b);
    }
    num_destroy(&exact);
finish:
    for (size_t i = 0; i < count; ++i) num_destroy(arguments + i);
    free(arguments);
    return result;
}

typedef enum { BINOMIAL, EXP_QUOTIENT, LOG_QUOTIENT, COS_PROFILE, SINC_PROFILE, EXP_PROFILE } identity_t;

typedef struct {
    number_t argument, upper;
    identity_t identity;
} identity_request_t;

static number_t floating_copy(number_t value, size_t precision)
{
    if (num_backend_of(&value)->kind == NUMBER_COMPLEX) {
        const numc_t *source = num_payload(&value);
        numf_t *re = numr_float_copy(numc_component(source, NUMC_REAL), precision);
        numf_t *im = re ? numr_float_copy(numc_component(source, NUMC_IMAGINARY), precision) : NULL;
        number_t result = num_complex_publish(re && im ? numc_capture_floats(re, im) : NULL);
        numf_free(re); numf_free(im);
        return result;
    }
    numr_t source = num_real_borrow(value);
    return num_float_publish(numr_float_copy(&source, precision));
}

/* Compositions recapture originals at every attempt. Exact complements precede materialisation,
 * and log1p retains exact distances to its endpoint through the existing operand capture policy. */
static number_t identity_work(const void *context, size_t working)
{
    const identity_request_t *request = context;
    size_t precision = working + 64;
    number_t a = {0}, b = {0}, c = {0}, result = {0};
    if (request->identity == EXP_PROFILE)
        return num_unary_math_work(request->argument, NUMF_EXP, precision);
    if (request->identity == BINOMIAL) {
        a = num_const_prec(request->argument, precision);
        if (num_is_valid(a)) b = num_sub(NUM_ONE, a);
        if (num_is_valid(b)) c = floating_copy(b, precision);
        num_destroy(&a); num_destroy(&b);
        a = floating_copy(request->upper, precision);
        if (num_is_valid(a)) b = num_neg(a);
        if (num_is_valid(b) && num_is_valid(c)) result = num_pow(c, b);
    } else if (request->identity == EXP_QUOTIENT || request->identity == LOG_QUOTIENT) {
        a = request->identity == EXP_QUOTIENT ? num_clone(request->argument) : num_neg(request->argument);
        if (num_is_valid(a))
            b = num_unary_math_work(a, request->identity == EXP_QUOTIENT ? NUMF_EXPM1 : NUMF_LOG1P, precision);
        if (num_is_valid(b)) c = request->identity == EXP_QUOTIENT ? num_clone(b) : num_neg(b);
        if (num_is_valid(c)) result = num_div(c, request->argument);
    } else {
        bool negative = num_is_real(request->argument) && num_sign(request->argument) < 0;
        a = negative ? num_neg(request->argument) : num_clone(request->argument);
        if (num_is_valid(a)) b = num_unary_math_work(a, NUMF_MATH_SQRT, precision);
        if (num_is_valid(b)) c = num_add(b, b);
        num_destroy(&a);
        if (num_is_valid(c)) {
            numf_math_t operation = request->identity == COS_PROFILE ?
                (negative ? NUMF_COS : NUMF_COSH) : (negative ? NUMF_SIN : NUMF_SINH);
            a = num_unary_math_work(c, operation, precision);
        }
        if (num_is_valid(a)) result = request->identity == COS_PROFILE ? num_clone(a) : num_div(a, c);
    }
    num_destroy(&a); num_destroy(&b); num_destroy(&c);
    return result;
}

static bool identity(const number_t *a, size_t p, const number_t *b, size_t q,
                     const numr_t *sources, identity_t *result)
{
    if (p == 1 && !q) { *result = BINOMIAL; return true; }
    bool plain = true;
    for (size_t i = 0; i < 2 * (p + q); ++i) plain = plain && !numr_is_named(sources + i);
    if (p == 1 && q == 1 && (plain ||
        (a[0].storage[0] == b[0].storage[0] && a[0].storage[1] == b[0].storage[1] &&
         a[0].storage[2] == b[0].storage[2])) && num_eq(a[0], b[0])) {
        *result = EXP_PROFILE; return true;
    }
    if (!plain) return false;
    number_t two = num_create_from_long(2);
    bool lower_two = q == 1 && num_eq(b[0], two);
    num_destroy(&two);
    if (p == 1 && lower_two && num_is_one(a[0])) { *result = EXP_QUOTIENT; return true; }
    if (p == 2 && lower_two && num_is_one(a[0]) && num_is_one(a[1])) {
        *result = LOG_QUOTIENT; return true;
    }
    if (!p && q == 1) {
        if (num_eq(b[0], NUM_HALF)) { *result = COS_PROFILE; return true; }
        number_t three_halves = num_create_from_frac(3, 2);
        bool match = num_eq(b[0], three_halves);
        num_destroy(&three_halves);
        if (match) { *result = SINC_PROFILE; return true; }
    }
    return false;
}

/* Retain original parameters, exact polynomial termination and the widest participating precision. */
number_t num_hypergeometric_pFq(const number_t *upper, size_t p, const number_t *lower, size_t q,
                                const number_t z)
{
    if (!p && !q) return num_exp(z);
    if ((p && !upper) || (q && !lower) || q == SIZE_MAX || p > SIZE_MAX - q - 1 ||
        p + q + 1 > SIZE_MAX / (2 * sizeof(numr_t))) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t count = p + q + 1, degree = SIZE_MAX, precision = 0;
    bool exact = true, named = false, cartesian = false, nonreal = false;
    numr_t *sources = calloc(2 * count, sizeof(*sources));
    if (!sources) return (number_t){0};
    number_t result = {0};
    for (size_t i = 0; i < count; ++i) {
        number_t input = i < p ? upper[i] : i < p + q ? lower[i - p] : z;
        const number_backend_t *backend = num_backend_of(&input);
        if (!backend) { errno = EINVAL; goto finish; }
        size_t bits = num_get_prec_bits(input);
        if (bits > precision) precision = bits;
        exact = exact && num_is_exact(input);
        if (backend->kind == NUMBER_COMPLEX) {
            const numc_t *value = num_payload(&input);
            sources[2 * i] = *numc_component(value, NUMC_REAL);
            sources[2 * i + 1] = *numc_component(value, NUMC_IMAGINARY);
            cartesian = true;
            nonreal = nonreal || !numr_is_zero(sources + 2 * i + 1);
        } else {
            sources[2 * i] = num_real_borrow(input);
            sources[2 * i + 1] = num_real_borrow(NUM_ZERO);
        }
        named = named || numr_is_named(sources + 2 * i) || numr_is_named(sources + 2 * i + 1);
        size_t index;
        if (i < p) {
            int status = nonpositive_index(input, &index);
            if (status < 0) goto finish;
            if (status && index < degree) degree = index;
        }
    }
    if (!precision) precision = num_get_default_prec_bits();
    for (size_t i = 0; i < q; ++i) {
        size_t index;
        int status = nonpositive_index(lower[i], &index);
        if (status < 0) goto finish;
        if (status && (degree == SIZE_MAX || index <= degree)) {
            errno = EDOM;
            goto finish;
        }
    }
    if (degree != SIZE_MAX && degree >= 200000) { errno = ERANGE; goto finish; }
    if (!degree || num_is_zero(z)) {
        result = exact ? num_clone(NUM_ONE) : num_float_publish(numf_small(1, precision));
        goto finish;
    }
    if (!exact && degree != SIZE_MAX && p == 1 && !q) {
        int status = gaussian_polynomial(sources + 2, degree, precision, cartesian, &result);
        if (status) goto finish;
    }
    if (exact && degree != SIZE_MAX) {
        result = polynomial(upper, p, lower, q, z, degree);
        goto finish;
    }
    if (!named && degree != SIZE_MAX) {
        result = dyadic_polynomial(upper, p, lower, q, z, degree, precision, cartesian);
        if (num_is_valid(result) || errno != EOVERFLOW) goto finish;
    }
    if (p > q + 1 && degree == SIZE_MAX && !num_is_zero(z)) { errno = EDOM; goto finish; }
    identity_t selected;
    bool identified = identity(upper, p, lower, q, sources, &selected);
    /* Products and quotients of rounded complex intermediates can erase a much smaller
     * component. Their direct series retain independent components instead. Exponential
     * cancellation is an exact original-parameter identity and delegates its complete source. */
    if (identified && (selected == EXP_PROFILE ||
        (!nonreal && (selected != BINOMIAL || num_lt(z, NUM_ONE))))) {
        if (selected == BINOMIAL && !named && num_eq(upper[0], NUM_HALF) &&
            num_is_real(z) && num_lt(z, NUM_ONE)) {
            result = reciprocal_root(z, precision);
            goto finish;
        }
        identity_request_t composed = {z, p ? upper[0] : NUM_ZERO, selected};
        result = selected == EXP_PROFILE && precision == num_get_effective_prec_bits(z) ? num_exp(z) :
                 num_refine_math(&composed, precision, identity_work);
        goto finish;
    }
    bool real_result = nonreal && num_is_real(z) && conjugate_pairs(upper, p, sources) &&
                       conjugate_pairs(lower, q, sources + 2 * p);
    request_t request = {sources, p, q, precision, degree, nonreal, cartesian, real_result};
    void *value = numf_workspace_run(workspace, &request);
    result = cartesian ? num_complex_publish(value) : num_float_publish(value);
finish:
    if (cartesian && num_is_valid(result) && num_backend_of(&result)->kind != NUMBER_COMPLEX) {
        number_t container = num_create_from_parts(result, NUM_ZERO);
        num_destroy(&result);
        result = container;
    }
    free(sources);
    return result;
}
