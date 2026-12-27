/**
 * @file number_polynomial.c
 * @brief Exact and guarded real/complex Chebyshev, Hermite and finite harmonic polynomials.
 *
 * A shared Chebyshev doubling pair needs logarithmically many recurrence steps. Hermite uses an
 * integer-coefficient Horner polynomial in (2*x)^2, halving the number of variable products. Exact
 * Harmonic polynomials use backward Horner evaluation with exact reciprocal coefficients, avoiding a
 * separately advanced power for each term. Exact real/complex components retain their representations.
 * Inexact evaluations recapture their original argument at each shared guarded-refinement step; real
 * harmonic work shares the finite temporary workspace. An exact axis accompanied by a floating zero
 * is evaluated exactly before final component rounding. No default precision is changed.
 */
#include <errno.h>
#include <limits.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"

static void clear_values(number_t *values, unsigned count)
{
    for (unsigned i = 0; i < count; ++i)
        num_destroy(values + i);
}

/* Validate exact mathematical integrality, including real finite values such as 3.0. */
static bool polynomial_degree(number_t source, unsigned long *degree)
{
    if (!num_is_valid(source)) {
        errno = EINVAL;
        return false;
    }
    if (num_integer_storage(source)) {
        if (num_to_ulong(source, degree) && *degree <= INT_MAX)
            return true;
        errno = EDOM;
        return false;
    }
    if (!num_is_real(source)) {
        errno = EDOM;
        return false;
    }
    number_t real = num_real_part(source), numerator = {0}, denominator = {0};
    /* Named non-exact constants retain mathematical identities even when a one-bit snapshot is integral. */
    numr_t component = num_real_borrow(real);
    if (numr_is_named(&component)) {
        num_destroy(&real);
        errno = EDOM;
        return false;
    }
    bool captured = num_is_valid(real) && number_real_fraction_parts(real, &numerator, &denominator);
    bool valid = captured && num_is_one(denominator) && num_to_ulong(numerator, degree) && *degree <= INT_MAX;
    num_destroy(&real);
    num_destroy(&numerator);
    num_destroy(&denominator);
    if (captured && !valid)
        errno = EDOM;
    return valid;
}

/* Three low-degree families share an exact Horner form in x*x; the odd row has one final x factor. */
static number_t small_polynomial(unsigned degree, number_t x, unsigned family)
{
    static const long coefficients[3][3][3] = {
        [0][0] = { 2,  -1,  0},
        [0][1] = { 4,  -1,  0},
        [0][2] = { 4,  -2,  0},
        [1][0] = { 4,  -3,  0},
        [1][1] = { 8,  -4,  0},
        [1][2] = { 8, -12,  0},
        [2][0] = { 8,  -8,  1},
        [2][1] = {16, -12,  1},
        [2][2] = {16, -48, 12},
    };
    const long *c = coefficients[degree - 2][family];
    number_t square = num_sqr(x), scaled = {0}, value = {0}, product = {0}, result = {0};
    if (num_is_valid(square))
        scaled = num_mul_long(square, c[0]);
    if (num_is_valid(scaled))
        value = num_add_long(scaled, c[1]);
    if (num_is_valid(value)) {
        if (degree == 2) {
            result = value;
            value = (number_t){0};
        } else if (degree == 3)
            result = num_mul(value, x);
        else {
            product = num_mul(value, square);
            if (num_is_valid(product))
                result = num_add_long(product, c[2]);
        }
    }
    num_destroy(&square);
    num_destroy(&scaled);
    num_destroy(&value);
    num_destroy(&product);
    return result;
}

/* Up to degree sixteen every Chebyshev coefficient and its recurrence product fits a native long.
 * Half-degree Horner evaluation avoids the extra neighbouring polynomial needed by binary doubling. */
static number_t short_chebyshev(unsigned degree, number_t x, bool first_kind)
{
    long coefficient = 1L << (degree - first_kind);
    number_t value = num_create_from_long(coefficient), square = num_sqr(x), result = {0};
    if (!num_is_valid(square))
        goto finish;
    for (unsigned k = 0; k < degree / 2; ++k) {
        coefficient = -coefficient * (long)(degree - 2 * k) * (long)(degree - 2 * k - 1) /
                      (4L * (long)(k + 1) * (long)(degree - k - first_kind));
        number_t product = num_mul(value, square);
        number_t next = num_is_valid(product) ? num_add_long(product, coefficient) : (number_t){0};
        num_destroy(&product);
        if (!num_is_valid(next))
            goto finish;
        num_destroy(&value);
        value = next;
    }
    if (degree & 1)
        result = num_mul(value, x);
    else {
        result = value;
        value = (number_t){0};
    }
finish:
    num_destroy(&value);
    num_destroy(&square);
    return result;
}

/* U_(2m)=U_m^2-U_(m-1)^2 and U_(2m-1)=2*U_(m-1)*(U_m-x*U_(m-1)).
 * T_n=U_n-x*U_(n-1) then gives both kinds from one binary doubling implementation. */
static number_t chebyshev(unsigned long degree, number_t x, bool first_kind)
{
    if (!degree)
        return num_clone(NUM_ONE);
    if (degree == 1)
        return first_kind ? num_clone(x) : num_mul_long(x, 2);
    if (degree <= 4)
        return small_polynomial((unsigned)degree, x, first_kind ? 0 : 1);
    if (degree <= 16)
        return short_chebyshev((unsigned)degree, x, first_kind);
    number_t previous = num_clone(NUM_ZERO), current = num_clone(NUM_ONE), result = {0};
    unsigned bits = sizeof(degree) * CHAR_BIT - (unsigned)__builtin_clzl(degree);
    for (unsigned bit = bits; bit--;) {
        number_t t[9] = {0}, next_previous = {0}, next_current = {0};
        t[0] = num_sqr(current);
        t[1] = num_sqr(previous);
        if (num_is_valid(t[0]) && num_is_valid(t[1]))
            t[2] = num_sub(t[0], t[1]);
        t[3] = num_mul(x, previous);
        if (num_is_valid(t[3]))
            t[4] = num_sub(current, t[3]);
        if (num_is_valid(t[4]))
            t[5] = num_mul(previous, t[4]);
        if (num_is_valid(t[5]))
            t[6] = num_mul_long(t[5], 2);
        if (!num_is_valid(t[2]) || !num_is_valid(t[6])) {
            clear_values(t, 9);
            goto finish;
        }
        if ((degree >> bit) & 1) {
            t[7] = num_mul(x, t[2]);
            if (num_is_valid(t[7]))
                t[8] = num_mul_long(t[7], 2);
            if (num_is_valid(t[8]))
                next_current = num_sub(t[8], t[6]);
            next_previous = t[2];
            t[2] = (number_t){0};
        } else {
            next_previous = t[6];
            next_current = t[2];
            t[6] = t[2] = (number_t){0};
        }
        clear_values(t, 9);
        if (!num_is_valid(next_current) || !num_is_valid(next_previous)) {
            num_destroy(&next_current);
            num_destroy(&next_previous);
            goto finish;
        }
        num_destroy(&previous);
        num_destroy(&current);
        previous = next_previous;
        current = next_current;
    }
    if (first_kind) {
        number_t product = num_mul(x, previous);
        if (num_is_valid(product))
            result = num_sub(current, product);
        num_destroy(&product);
    } else {
        result = current;
        current = (number_t){0};
    }
finish:
    num_destroy(&previous);
    num_destroy(&current);
    return result;
}

static number_t chebyshev_first(unsigned long degree, number_t x)
{
    return chebyshev(degree, x, true);
}

static number_t chebyshev_second(unsigned long degree, number_t x)
{
    return chebyshev(degree, x, false);
}

/* Successive exact coefficients satisfy a_k=-a_(k-1)*(n-2k+2)*(n-2k+1)/k.
 * Horner evaluation needs floor(n/2) products by the shared squared argument. */
static number_t hermite(unsigned long degree, number_t x)
{
    if (!degree)
        return num_clone(NUM_ONE);
    if (degree >= 2 && degree <= 4)
        return small_polynomial((unsigned)degree, x, 2);
    number_t twice = num_mul_long(x, 2);
    if (degree == 1)
        return twice;
    number_t square = num_is_valid(twice) ? num_sqr(twice) : (number_t){0};
    number_t coefficient = num_clone(NUM_ONE), value = num_clone(NUM_ONE), result = {0};
    if (!num_is_valid(square))
        goto finish;
    for (unsigned long k = 1; k <= degree / 2; ++k) {
        number_t t[7] = {num_mul_long(coefficient, (long)(degree - 2 * k + 2))};
        if (num_is_valid(t[0]))
            t[1] = num_mul_long(t[0], (long)(degree - 2 * k + 1));
        t[2] = num_create_from_long((long)k);
        if (num_is_valid(t[1]) && num_is_valid(t[2]))
            t[3] = num_divexact(t[1], t[2]);
        if (num_is_valid(t[3]))
            t[4] = num_neg(t[3]);
        t[5] = num_mul(value, square);
        if (num_is_valid(t[4]) && num_is_valid(t[5]))
            t[6] = num_add(t[5], t[4]);
        if (!num_is_valid(t[6])) {
            clear_values(t, 7);
            goto finish;
        }
        num_destroy(&coefficient);
        num_destroy(&value);
        coefficient = t[4];
        value = t[6];
        t[4] = t[6] = (number_t){0};
        clear_values(t, 7);
    }
    if (degree & 1)
        result = num_mul(value, twice);
    else {
        result = value;
        value = (number_t){0};
    }
finish:
    num_destroy(&twice);
    num_destroy(&square);
    num_destroy(&coefficient);
    num_destroy(&value);
    return result;
}

/* Backward Horner evaluation computes sum(x^k/k,k=1..n) with one variable product per term. */
static number_t harmonic(unsigned long degree, number_t x)
{
    if (!degree)
        return num_clone(NUM_ZERO);
    if (degree == 1 || num_is_zero(x))
        return num_clone(x);
    number_t value = num_create_from_frac(1, (long)degree), result = {0};
    for (unsigned long k = degree - 1; k && num_is_valid(value); --k) {
        number_t product = num_mul(value, x);
        number_t coefficient = num_is_valid(product) ? num_create_from_frac(1, (long)k) : (number_t){0};
        number_t next = num_is_valid(coefficient) ? num_add(product, coefficient) : (number_t){0};
        num_destroy(&product);
        num_destroy(&coefficient);
        num_destroy(&value);
        value = next;
    }
    if (num_is_valid(value))
        result = num_mul(value, x);
    num_destroy(&value);
    return result;
}

typedef struct {
    number_t source;
    unsigned long degree;
    unsigned family;
    number_t (*evaluate)(unsigned long, number_t);
} polynomial_request_t;

/* All quadratic families are a*x*x+b. Borrow real components and scale by powers of two directly,
 * avoiding repeated construction of public constants and complex containers for this shared form. */
static number_t quadratic_work(const polynomial_request_t *request, size_t precision)
{
    bool complex = num_backend_of(&request->source)->kind == NUMBER_COMPLEX;
    numr_t real = {0};
    const numr_t *r, *i = NULL;
    if (complex) {
        const numc_t *source = num_payload(&request->source);
        r = numc_component(source, NUMC_REAL);
        i = numc_component(source, NUMC_IMAGINARY);
    } else {
        real = num_real_borrow(request->source);
        r = &real;
    }
    numf_t *owned[2] = {0}, *v[7] = {0};
    const numf_t *a = numr_float_operand(r, precision, owned);
    const numf_t *b = i ? numr_float_operand(i, precision, owned + 1) : NULL;
    number_t result = {0};
    if (!a || (i && !b))
        goto finish;
    v[0] = numf_binary(a, a, NUMF_MULTIPLY, precision);
    if (!v[0])
        goto finish;
    if (b) {
        v[1] = numf_binary(b, b, NUMF_MULTIPLY, precision);
        if (!v[1])
            goto finish;
        v[2] = numf_binary(v[0], v[1], NUMF_SUBTRACT, precision);
    } else {
        v[2] = v[0];
        v[0] = NULL;
    }
    if (!v[2] || !numf_replace(v + 3, numf_scaled(v[2], request->family ? 2 : 1, false, precision)) ||
        !numf_replace(v + 4, numf_with_long(v[3], request->family == 2 ? -2 : -1, NUMF_ADD, precision)))
        goto finish;
    if (b) {
        v[5] = numf_binary(a, b, NUMF_MULTIPLY, precision);
        if (!v[5] || !numf_replace(v + 6, numf_scaled(v[5], request->family ? 3 : 2, false, precision)))
            goto finish;
        numr_t parts[2] = {numr_take_float(v + 4), numr_take_float(v + 6)};
        result = num_complex_publish(numc_take(parts, parts + 1));
        numr_destroy(parts);
        numr_destroy(parts + 1);
    } else {
        result = num_float_publish(v[4]);
        v[4] = NULL;
    }
finish:
    numf_clear(v, 7);
    numf_clear(owned, 2);
    return result;
}

typedef struct {
    const polynomial_request_t *polynomial;
    size_t precision;
} harmonic_real_request_t;

/* Each retry starts from the original source and rounds its reciprocal coefficients at the working
 * precision. Only the final owner escapes the existing finite workspace; no per-term public handles
 * or rational owners are needed for an inexact real argument. Exact inputs use the rational path. */
static void *harmonic_real_workspace(void *context)
{
    const harmonic_real_request_t *request = context;
    const polynomial_request_t *polynomial = request->polynomial;
    size_t precision = request->precision;
    numr_t real = num_real_borrow(polynomial->source);
    numf_t *owned = NULL, *v[4] = {0}, *result = NULL;
    const numf_t *input = numr_float_operand(&real, precision, &owned);
    if (!input)
        goto finish;
    v[0] = numf_small(1, precision);
    v[1] = v[0] ? numf_with_long(v[0], (long)polynomial->degree, NUMF_DIVIDE, precision) : NULL;
    if (!v[1])
        goto finish;
    for (unsigned long k = polynomial->degree - 1; k; --k) {
        if (!numf_replace(v + 2, numf_binary(v[1], input, NUMF_MULTIPLY, precision)) ||
            !numf_replace(v + 3, numf_with_long(v[0], (long)k, NUMF_DIVIDE, precision)) ||
            !numf_replace(v + 1, numf_binary(v[2], v[3], NUMF_ADD, precision)))
            goto finish;
    }
    result = numf_binary(v[1], input, NUMF_MULTIPLY, precision);
    if (result && !numf_escape(&result)) {
        numf_free(result);
        result = NULL;
    }
finish:
    numf_free(owned);
    numf_clear(v, 4);
    return result;
}

static number_t polynomial_work(const void *context, size_t precision)
{
    const polynomial_request_t *request = context;
    if (request->family == 3 && num_backend_of(&request->source)->kind == NUMBER_FLOAT) {
        harmonic_real_request_t work = {request, precision};
        return num_float_publish(numf_workspace_run(harmonic_real_workspace, &work));
    }
    if (request->degree == 2 && request->family < 3)
        return quadratic_work(request, precision);
    bool shared = num_is_immortal(request->source);
    number_t input = shared ? num_const_prec(request->source, precision) : num_clone(request->source);
    if (!num_is_valid(input))
        return input;
    if (!shared && num_set_prec_bits(&input, precision)) {
        num_destroy(&input);
        return (number_t){0};
    }
    number_t result = request->evaluate(request->degree, input);
    num_destroy(&input);
    return result;
}

static number_t polynomial(number_t degree, number_t x, unsigned family)
{
    static number_t (*const evaluate[])(unsigned long, number_t) = {
        chebyshev_first, chebyshev_second, hermite, harmonic
    };
    polynomial_request_t request = {.source = x, .family = family, .evaluate = evaluate[family]};
    if (!num_is_valid(x)) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (!polynomial_degree(degree, &request.degree))
        return (number_t){0};
    if (!request.degree)
        return request.evaluate(0, x);
    /* Degree-one identities need no guarded numerical approximation. */
    if (request.degree == 1) {
        number_t result = request.evaluate(1, x);
        if (!num_is_exact(x) && num_is_valid(result)) {
            size_t precision = num_get_effective_prec_bits(x);
            if (num_is_immortal(result)) {
                number_t snapshot = num_const_prec(result, precision);
                num_destroy(&result);
                result = snapshot;
            } else if (num_set_prec_bits(&result, precision))
                num_destroy(&result);
        }
        return result;
    }
    if (num_is_exact(x))
        return request.evaluate(request.degree, x);
    bool handled;
    number_t exact_axis = num_exact_mixed_polynomial(x, request.degree, request.evaluate,
                                                     num_get_effective_prec_bits(x), &handled);
    if (handled)
        return exact_axis;
    return num_refine_math(&request, num_get_effective_prec_bits(x), polynomial_work);
}

/* First-kind Chebyshev uses the shared binary doubling pair. */
number_t num_chebyshev_Tn(number_t degree, number_t argument)
{
    return polynomial(degree, argument, 0);
}

/* Second-kind Chebyshev publishes the directly computed doubling result. */
number_t num_chebyshev_Un(number_t degree, number_t argument)
{
    return polynomial(degree, argument, 1);
}

/* Physicists' Hermite keeps its integer coefficients exact throughout Horner evaluation. */
number_t num_hermite_Hn(number_t degree, number_t argument)
{
    return polynomial(degree, argument, 2);
}

/* Finite harmonic polynomials retain exact coefficients within the shared polynomial family. */
number_t num_harmonic_poly(number_t degree, number_t argument)
{
    return polynomial(degree, argument, 3);
}
