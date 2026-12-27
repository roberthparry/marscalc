/**
 * @file number_appell.c
 * @brief Original-source Lauricella F_D dispatch and exact terminating generating functions.
 *
 * Appell F1 shares the two-variable Lauricella implementation. Original sources survive numerical
 * retries; bounded terminating data retain exact polynomial arithmetic. The native Numc recurrence
 * returns an absolute radius before final component endpoint decisions and independent wider agreement.
 * Selected accuracy, admitted-domain and owning-timing qualification is recorded separately.
 */
#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_APPELL_INTERNAL_ACCESS
#include "number_appell.h"

typedef struct {
    number_t inputs[34];
    numr_t components[68], zero;
    const numr_t *sources[68];
    size_t variables, precision, degree, guard;
    bool real, cartesian, exact, named, product_identity, paired_real;
} fd_request_t;

/* A decline preserves errno: a non-integral upper parameter is a regular infinite-series input. */
static size_t upper_degree(number_t value)
{
    int saved = errno, integer;
    bool ok = num_int_argument(value, &integer);
    size_t degree = ok && integer <= 0 ? (size_t)-(long long)integer : SIZE_MAX;
    if (!ok && num_is_real(value) && num_is_integer(value) && num_sign(value) <= 0) degree = 65;
    errno = saved;
    return degree == SIZE_MAX || degree <= 64 ? degree : 65;
}

/* Descending polynomial updates preserve every prior coefficient until its last use. */
static number_t exact_fd(number_t common, number_t lower, const number_t *parameters,
                          const number_t *arguments, size_t variables, size_t degree)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    number_t a[17] = {NUM_ONE}, b[16] = {0}, coefficients[16] = {NUM_ONE};
    number_t sum = NUM_ONE, weight = NUM_ONE;
    for (size_t j = 0; j < variables; ++j) {
        number_t bx = num_mul(parameters[j], arguments[j]);
        if (!num_is_valid(bx)) return (number_t){0};
        for (size_t remaining = j + 1; remaining; --remaining) {
            size_t k = remaining - 1;
            number_t next = num_mul(bx, a[k]);
            if (k) next = num_sub(next, num_mul(arguments[j], b[k - 1]));
            if (k < j) next = num_add(next, b[k]);
            num_destroy(b + k); b[k] = next;
            if (!num_is_valid(next)) return (number_t){0};
        }
        for (size_t k = j + 1; k; --k) {
            number_t product = num_mul(arguments[j], a[k - 1]);
            number_t next = k <= j ? num_sub(a[k], product) : num_neg(product);
            num_destroy(a + k); a[k] = next;
            if (!num_is_valid(next)) return (number_t){0};
        }
    }
    for (size_t n = 0; n < degree; ++n) {
        number_t coefficient = NUM_ZERO;
        size_t used = n < variables ? n + 1 : variables;
        for (size_t k = 0; k < used; ++k) {
            number_t factor = num_sub(b[k], num_mul_long(a[k + 1], (long)(n - k)));
            coefficient = num_add(coefficient, num_mul(factor, coefficients[(n - k) % variables]));
            if (!num_is_valid(coefficient)) return (number_t){0};
        }
        coefficient = num_div(coefficient, num_create_from_long((long)n + 1));
        number_t numerator = num_add_long(common, (long)n), denominator = num_add_long(lower, (long)n);
        if (!num_is_valid(denominator) || num_is_zero(denominator)) { errno = EDOM; return (number_t){0}; }
        weight = num_mul(weight, num_div(numerator, denominator));
        sum = num_add(sum, num_mul(weight, coefficient));
        if (!num_is_valid(sum)) return (number_t){0};
        size_t index = (n + 1) % variables;
        num_destroy(coefficients + index); coefficients[index] = coefficient;
    }
    return number_scope_result(&scope, sum);
}

/* Finite ordinary snapshots become complete exact rationals; named values regenerate explicitly. */
static number_t exact_coordinate(number_t value, size_t working)
{
    numr_t original = num_real_borrow(value);
    if (numr_is_named(&original)) value = num_const_prec(value, working + 64);
    number_t numerator = {0}, denominator = {0};
    return number_real_fraction_parts(value, &numerator, &denominator) ? num_div(numerator, denominator) :
                                                                  (number_t){0};
}

static number_t exact_operand(number_t value, size_t working)
{
    bool cartesian = num_backend_of(&value)->kind == NUMBER_COMPLEX;
    number_t real = exact_coordinate(num_real_part(value), working);
    if (!num_is_valid(real) || !cartesian) return real;
    number_t imaginary = exact_coordinate(num_imag_part(value), working);
    return num_is_valid(imaginary) ? num_create_from_parts(real, imaginary) : (number_t){0};
}

typedef struct { __int128 real, imaginary, denominator; } small_fraction_t;

static unsigned __int128 small_magnitude(__int128 value)
{
    return value < 0 ? -(unsigned __int128)value : (unsigned __int128)value;
}

static void small_reduce(small_fraction_t *value)
{
    unsigned __int128 common = num_integer_gcd_pair(small_magnitude(value->real),
                                                      small_magnitude(value->imaginary));
    common = num_integer_gcd_pair(common, (unsigned __int128)value->denominator);
    if (common > 1) {
        value->real /= (__int128)common; value->imaginary /= (__int128)common;
        value->denominator /= (__int128)common;
    }
}

static bool small_product(small_fraction_t a, small_fraction_t b, small_fraction_t *result)
{
    small_fraction_t next;
    if (__builtin_mul_overflow(a.denominator, b.denominator, &next.denominator) ||
        !num_gaussian128_product(a.real, a.imaginary, b.real, b.imaginary, &next.real, &next.imaginary))
        return false;
    small_reduce(&next); *result = next; return true;
}

static bool small_sum(small_fraction_t a, small_fraction_t b, small_fraction_t *result)
{
    __int128 common = (__int128)num_integer_gcd_pair(a.denominator, b.denominator);
    __int128 left = b.denominator / common, right = a.denominator / common, ar, ai, br, bi;
    small_fraction_t next;
    if (__builtin_mul_overflow(a.denominator, left, &next.denominator) ||
        __builtin_mul_overflow(a.real, left, &ar) || __builtin_mul_overflow(a.imaginary, left, &ai) ||
        __builtin_mul_overflow(b.real, right, &br) || __builtin_mul_overflow(b.imaginary, right, &bi) ||
        __builtin_add_overflow(ar, br, &next.real) || __builtin_add_overflow(ai, bi, &next.imaginary)) return false;
    small_reduce(&next); *result = next; return true;
}

static bool small_quotient(small_fraction_t a, small_fraction_t b, small_fraction_t *result)
{
    __int128 real_square, imaginary_square, norm;
    small_fraction_t inverse;
    if (__builtin_mul_overflow(b.real, b.real, &real_square) ||
        __builtin_mul_overflow(b.imaginary, b.imaginary, &imaginary_square) ||
        __builtin_add_overflow(real_square, imaginary_square, &norm) || !norm ||
        __builtin_mul_overflow(b.real, b.denominator, &inverse.real) ||
        __builtin_mul_overflow(b.imaginary, -b.denominator, &inverse.imaginary)) return false;
    inverse.denominator = norm; small_reduce(&inverse);
    return small_product(a, inverse, result);
}

static bool small_source(const numr_t *const *source, small_fraction_t *result)
{
    numf_t *captured[2] = {0};
    numf_view_t views[2] = {0};
    bool ok = true;
    unsigned bits = 0;
    for (unsigned c = 0; ok && c < 2; ++c) {
        ok = numr_capture_dyadic(source[c], 32, captured + c) > 0 && numf_borrow(captured[c], views + c);
        if (ok && views[c].count) {
            ok = views[c].count == 1 && views[c].scale >= -16 && views[c].scale <= 16;
            if (ok && views[c].scale < 0 && (unsigned)-views[c].scale > bits) bits = (unsigned)-views[c].scale;
        }
    }
    __int128 coordinates[2] = {0};
    for (unsigned c = 0; ok && c < 2; ++c) {
        if (!views[c].count) continue;
        __int128 magnitude = (__int128)views[c].words[0] << (unsigned)(views[c].scale + bits);
        coordinates[c] = views[c].negative ? -magnitude : magnitude;
    }
    numf_clear(captured, 2);
    if (ok) *result = (small_fraction_t){coordinates[0], coordinates[1], (__int128)1 << bits};
    return ok;
}

static number_t small_integer(__int128 value)
{
    unsigned __int128 magnitude = small_magnitude(value);
    uint64_t words[2] = {(uint64_t)magnitude, (uint64_t)(magnitude >> 64)};
    return num_integer_from_words(words, words[1] ? 2 : words[0] ? 1 : 0, value < 0);
}

/* Short dyadic polynomials use exact Gaussian fractions on the stack. Checked overflow or a
 * wider source declines to the arbitrary-width recurrence without changing any original operand. */
static number_t small_polynomial(const fd_request_t *request)
{
    if (request->named || request->degree > 16) return (number_t){0};
    small_fraction_t inputs[34], coefficients[17] = {{1, 0, 1}}, axis[17], next[17];
    for (size_t k = 0; k < 2 + 2 * request->variables; ++k)
        if (!small_source(request->sources + 2 * k, inputs + k)) return (number_t){0};
    for (size_t n = 1; n <= request->degree; ++n) coefficients[n] = (small_fraction_t){0, 0, 1};
    for (size_t k = 0; k < request->variables; ++k) {
        axis[0] = (small_fraction_t){1, 0, 1};
        for (size_t n = 1; n <= request->degree; ++n) {
            small_fraction_t factor, product;
            if (!small_sum(inputs[2 + 2 * k], (small_fraction_t){n - 1, 0, 1}, &factor) ||
                !small_product(axis[n - 1], factor, &product) ||
                !small_product(product, inputs[3 + 2 * k], &product) ||
                !small_quotient(product, (small_fraction_t){n, 0, 1}, axis + n)) return (number_t){0};
        }
        for (size_t n = 0; n <= request->degree; ++n) {
            next[n] = (small_fraction_t){0, 0, 1};
            for (size_t j = 0; j <= n; ++j) {
                small_fraction_t product;
                if (!small_product(coefficients[n - j], axis[j], &product) ||
                    !small_sum(next[n], product, next + n)) return (number_t){0};
            }
        }
        for (size_t n = 0; n <= request->degree; ++n) coefficients[n] = next[n];
    }
    small_fraction_t weight = {1, 0, 1}, sum = {1, 0, 1};
    for (size_t n = 1; n <= request->degree; ++n) {
        small_fraction_t upper, lower, ratio, product;
        if (!small_sum(inputs[0], (small_fraction_t){n - 1, 0, 1}, &upper) ||
            !small_sum(inputs[1], (small_fraction_t){n - 1, 0, 1}, &lower) ||
            !small_quotient(upper, lower, &ratio) || !small_product(weight, ratio, &weight) ||
            !small_product(weight, coefficients[n], &product) || !small_sum(sum, product, &sum))
            return (number_t){0};
    }
    number_t denominator = small_integer(sum.denominator);
    number_t real = num_div(small_integer(sum.real), denominator);
    number_t imaginary = request->cartesian ? num_div(small_integer(sum.imaginary), denominator) : (number_t){0};
    return request->cartesian ? num_create_from_parts(real, imaginary) : real;
}

static void *finite_evaluate(void *context)
{
    const fd_request_t *request = context;
    if (request->variables != 2) return NULL;
    numf_t *rounded[2] = {0};
    int status = numc_appell_fd_finite(request->sources, request->degree, request->precision,
                                      request->real, rounded);
    void *answer = NULL;
    if (status > 0) {
        if (request->cartesian) answer = numc_capture_floats(rounded[0], rounded[1]);
        else if (numf_escape(rounded)) { answer = rounded[0]; rounded[0] = NULL; }
    }
    numf_clear(rounded, 2);
    return answer;
}

static number_t polynomial_work(const void *context, size_t precision)
{
    const fd_request_t *request = context;
    NUM_SCOPE(scope);
    if (!scope || precision > 15936) { errno = ERANGE; return (number_t){0}; }
    number_t exact = small_polynomial(request);
    if (!num_is_valid(exact)) {
        fd_request_t finite_request = *request;
        finite_request.precision = precision;
        void *value = numf_workspace_run(finite_evaluate, &finite_request);
        if (value) {
            number_t rounded = request->cartesian ? num_complex_publish(value) : num_float_publish(value);
            return number_scope_result(&scope, rounded);
        }
        number_t common = exact_operand(request->inputs[0], precision);
        number_t lower = exact_operand(request->inputs[1], precision), parameters[16], arguments[16];
        for (size_t k = 0; k < request->variables; ++k) {
            parameters[k] = exact_operand(request->inputs[2 + 2 * k], precision);
            arguments[k] = exact_operand(request->inputs[3 + 2 * k], precision);
            if (!num_is_valid(parameters[k]) || !num_is_valid(arguments[k])) return (number_t){0};
        }
        exact = num_is_valid(common) && num_is_valid(lower) ?
            exact_fd(common, lower, parameters, arguments, request->variables, request->degree) : (number_t){0};
    }
    number_t coordinates[2] = {0}, result = {0};
    for (unsigned c = 0; num_is_valid(exact) && c < (request->cartesian ? 2u : 1u); ++c) {
        number_t component = c ? num_imag_part(exact) : num_real_part(exact);
        numr_t original = num_real_borrow(component);
        coordinates[c] = num_float_publish(numr_float_copy(&original, precision));
    }
    if (num_is_valid(coordinates[0]))
        result = request->cartesian ? num_create_from_parts(coordinates[0], coordinates[1]) : coordinates[0];
    return number_scope_result(&scope, result);
}

static void *evaluate(void *context)
{
    const fd_request_t *request = context;
    if (request->real && !request->paired_real && request->variables == 2 && !request->product_identity) {
        numf_t *short_result = NULL;
        int status = numc_appell_fd_fixed_real(request->sources, request->precision, &short_result);
        if (status < 0) return NULL;
        if (status > 0) {
            void *answer = NULL;
            if (request->cartesian) {
                numf_t *zero = numf_small(0, request->precision);
                if (zero) answer = numc_capture_floats(short_result, zero);
                numf_free(zero);
            } else if (numf_escape(&short_result)) { answer = short_result; short_result = NULL; }
            numf_free(short_result);
            return answer;
        }
    }
    if ((!request->real || request->paired_real) && request->variables == 2 && !request->product_identity) {
        numf_t *rounded[2] = {0};
        int status = numc_appell_fd_fixed_complex(request->sources, request->precision, request->real, rounded);
        if (status < 0) return NULL;
        if (status > 0) {
            void *answer = numc_capture_floats(rounded[0], rounded[1]);
            numf_clear(rounded, 2);
            return answer;
        }
    }
    numf_t *previous[2] = {0};
    void *answer = NULL;
    for (size_t extra = request->guard; request->precision + extra <= 15936; extra += extra / 2) {
        numf_t *value[2] = {0}, *rounded[2] = {0};
        __int128 error;
        bool ok = numc_appell_fd_work_parts(request->sources, request->variables, request->product_identity,
                                            request->precision + extra, value, &error);
        int status = ok ? 1 : -1;
        for (unsigned c = 0; status > 0 && c < (request->real ? 1u : 2u); ++c)
            status = numf_round_absolute(value[c], error + 2, request->precision, rounded + c);
        if (status > 0 && request->real && request->cartesian) {
            rounded[1] = numf_small(0, request->precision);
            if (!rounded[1]) status = -1;
        }
        bool agreement = status > 0 && numf_same_rounding(previous[0], rounded[0]) &&
                         (!request->cartesian || numf_same_rounding(previous[1], rounded[1]));
        numf_clear(value, 2); numf_clear(previous, 2);
        if (agreement) {
            if (request->cartesian) answer = numc_capture_floats(rounded[0], rounded[1]);
            else if (numf_escape(rounded)) { answer = rounded[0]; rounded[0] = NULL; }
            numf_clear(rounded, 2); break;
        }
        previous[0] = rounded[0]; previous[1] = rounded[1];
        if (status < 0) break;
        errno = ERANGE;
    }
    numf_clear(previous, 2);
    return answer;
}

static bool include_source(fd_request_t *request, number_t source)
{
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend) { errno = EINVAL; return false; }
    size_t precision = num_get_prec_bits(source);
    if (precision > request->precision) request->precision = precision;
    request->cartesian = request->cartesian || backend->kind == NUMBER_COMPLEX;
    request->exact = request->exact && num_is_exact(source);
    return true;
}

static void borrow_sources(fd_request_t *request)
{
    request->real = true;
    for (size_t k = 0; k < 2 + 2 * request->variables; ++k) {
        number_t input = request->inputs[k];
        bool cartesian = num_backend_of(&input)->kind == NUMBER_COMPLEX;
        request->components[2 * k] = cartesian ? (numr_t){0} : num_real_borrow(input);
        for (unsigned c = 0; c < 2; ++c) {
            const numr_t *source = cartesian ? numc_component(num_payload(&input), c ? NUMC_IMAGINARY : NUMC_REAL) :
                                               c ? &request->zero : request->components + 2 * k;
            request->sources[2 * k + c] = source;
            request->named = request->named || numr_is_named(source);
        }
        if (!request->product_identity || k >= 2) request->real = request->real && num_is_real(input);
    }
}

static bool same_coordinate(number_t a, number_t b)
{
    bool exact_a = num_is_exact(a), exact_b = num_is_exact(b);
    const char *first = exact_a ? NULL : num_constant_name(a), *second = exact_b ? NULL : num_constant_name(b);
    if (first || second) return first && second && !strcmp(first, second);
    if (exact_a == exact_b) return num_eq(a, b);
    number_t an = {0}, ad = {0}, bn = {0}, bd = {0};
    return number_real_fraction_parts(a, &an, &ad) && number_real_fraction_parts(b, &bn, &bd) &&
           num_eq(num_mul(an, bd), num_mul(bn, ad));
}

/* Equal snapshots are identities; a named value is equal only to the same regenerating identity. */
static bool same_original(number_t a, number_t b)
{
    return same_coordinate(num_real_part(a), num_real_part(b)) &&
           same_coordinate(num_imag_part(a), num_imag_part(b));
}

/* At most16 axes require at most120 comparisons; arbitrary numerical keys have no direct index.
 * Full original conjugate pairs prove real coefficients before any work precision is selected. */
static int recognise_real_pairs(const fd_request_t *request)
{
    uint32_t used = 0;
    for (size_t k = 0; k < request->variables; ++k) {
        if (used & ((uint32_t)1 << k)) continue;
        number_t b = request->inputs[2 + 2 * k], x = request->inputs[3 + 2 * k];
        if (num_is_real(b) && num_is_real(x)) { used |= (uint32_t)1 << k; continue; }
        number_t conjugate_b = num_conj(b), conjugate_x = num_conj(x);
        if (!num_is_valid(conjugate_b) || !num_is_valid(conjugate_x)) {
            num_destroy(&conjugate_b); num_destroy(&conjugate_x); return -1;
        }
        bool found = false;
        for (size_t j = k + 1; !found && j < request->variables; ++j) {
            if (used & ((uint32_t)1 << j)) continue;
            found = same_original(conjugate_b, request->inputs[2 + 2 * j]) &&
                    same_original(conjugate_x, request->inputs[3 + 2 * j]);
            if (found) used |= ((uint32_t)1 << k) | ((uint32_t)1 << j);
        }
        num_destroy(&conjugate_b); num_destroy(&conjugate_x);
        if (!found) return 0;
    }
    return 1;
}

/* Near-real source sets need absolute work commensurate with their small imaginary coordinate. */
static bool select_guard(fd_request_t *request)
{
    request->guard = request->product_identity ? 96 : 64;
    if (request->real) return true;
    __int128 real_top = INT64_MIN, imaginary_top = INT64_MIN;
    size_t first = request->product_identity ? 2 : 0;
    for (size_t k = first; k < 2 + 2 * request->variables; ++k) {
        for (unsigned c = 0; c < 2; ++c) {
            const numr_t *source = request->sources[2 * k + c];
            if (numr_is_zero(source)) continue;
            numf_t *owned = NULL;
            const numf_t *value = numr_float_operand(source, 64, &owned);
            if (!value) { numf_free(owned); return false; }
            __int128 top = numf_top(value);
            if (c && top > imaginary_top) imaginary_top = top;
            if (!c && top > real_top) real_top = top;
            numf_free(owned);
        }
    }
    if (imaginary_top != INT64_MIN && real_top > imaginary_top) {
        __int128 extra = real_top - imaginary_top + 80;
        if (extra > 15936 - request->precision) { errno = ERANGE; return false; }
        if (extra > (__int128)request->guard) request->guard = (size_t)extra;
    }
    return true;
}

/* The divided logarithm has a stable log1p form even when its two original arguments nearly coincide.
 * Exact coordinate capture preserves the small difference; no subtraction of nearly equal logarithms
 * is required. Inside the two unit disks both 1-x and 1-y lie in the right half-plane, so the principal
 * logarithm quotient has no unaccounted multiple of two pi. */
static number_t logarithmic_fd_work(const void *context, size_t precision)
{
    const number_t *arguments = context;
    NUM_SCOPE(scope);
    number_t x = exact_operand(arguments[0], precision + 32), y = exact_operand(arguments[1], precision + 32);
    number_t difference = num_sub(x, y), base = num_sub(NUM_ONE, x), result = {0};
    if (num_is_valid(difference) && num_is_valid(base)) {
        if (num_is_zero(difference)) result = num_inv(base);
        else {
            number_t ratio = num_div(difference, base);
            number_t logarithm = num_is_valid(ratio) ? num_unary_math_work(ratio, NUMF_LOG1P, precision) : (number_t){0};
            if (num_is_valid(logarithm)) result = num_div(logarithm, difference);
        }
    }
    return number_scope_result(&scope, result);
}

static number_t fd(number_t common, const number_t *parameters, number_t lower,
                     const number_t *arguments, size_t variables)
{
    if (variables > 16 || (variables && (!parameters || !arguments))) {
        errno = EINVAL; return (number_t){0};
    }
    fd_request_t request = {.inputs = {common, lower}, .exact = true,
                           .zero = num_real_borrow(NUM_ZERO), .degree = upper_degree(common)};
    if (!include_source(&request, common) || !include_source(&request, lower)) return (number_t){0};
    bool axes_terminate = true;
    size_t axes_degree = 0;
    for (size_t k = 0; k < variables; ++k) {
        if (!include_source(&request, parameters[k]) || !include_source(&request, arguments[k]))
            return (number_t){0};
        if (num_is_zero(parameters[k]) || num_is_zero(arguments[k])) continue;
        size_t index = request.variables++;
        request.inputs[2 + 2 * index] = parameters[k]; request.inputs[3 + 2 * index] = arguments[k];
        size_t degree = upper_degree(parameters[k]);
        if (degree == SIZE_MAX) axes_terminate = false;
        else axes_degree = axes_degree > 64 || degree > 64 - axes_degree ? 65 : axes_degree + degree;
    }
    if (axes_terminate && axes_degree < request.degree) request.degree = axes_degree;
    if (request.degree != SIZE_MAX && request.degree > 64) { errno = ERANGE; return (number_t){0}; }
    if (!request.precision) request.precision = num_get_default_prec_bits();
    if (request.precision >= 15936 && (!request.exact || request.degree == SIZE_MAX)) {
        errno = ERANGE; return (number_t){0};
    }
    if (variables == 2 && num_is_integer(common) && num_eq(common, NUM_ONE) &&
        num_is_integer(lower) && num_eq(lower, NUM_TWO) &&
        num_is_integer(parameters[0]) && num_eq(parameters[0], NUM_ONE) &&
        num_is_integer(parameters[1]) && num_eq(parameters[1], NUM_ONE) &&
        num_lt(num_abs(arguments[0]), NUM_ONE) && num_lt(num_abs(arguments[1]), NUM_ONE))
        return num_refine_math(arguments, request.precision, logarithmic_fd_work);
    request.product_identity = request.degree == SIZE_MAX && same_original(common, lower) &&
        !(num_is_real(common) && num_is_integer(common) && num_sign(common) <= 0);
    borrow_sources(&request);
    if (!request.real && (request.product_identity || (num_is_real(common) && num_is_real(lower)))) {
        int paired = recognise_real_pairs(&request);
        if (paired < 0) return (number_t){0};
        request.paired_real = paired > 0;
        request.real = request.paired_real;
    }
    number_t result = {0};
    if (!request.variables || !request.degree) {
        result = request.exact ? num_clone(NUM_ONE) : num_float_publish(numf_small(1, request.precision));
    } else if (request.degree != SIZE_MAX) {
        if (request.exact) {
            number_t b[16], x[16];
            for (size_t k = 0; k < request.variables; ++k) {
                b[k] = request.inputs[2 + 2 * k]; x[k] = request.inputs[3 + 2 * k];
            }
            result = exact_fd(common, lower, b, x, request.variables, request.degree);
        } else result = request.named ? num_refine_math(&request, request.precision, polynomial_work) :
                                        polynomial_work(&request, request.precision);
    } else {
        number_t real_lower = num_real_part(lower);
        if (!request.product_identity &&
            (!num_is_valid(real_lower) || !num_ge(real_lower, num_create_from_frac(1, 2)))) {
            errno = num_is_real(lower) && num_is_integer(lower) && num_sign(lower) <= 0 ? EDOM : ERANGE;
            return (number_t){0};
        }
        if (!select_guard(&request)) return (number_t){0};
        void *value = numf_workspace_run(evaluate, &request);
        result = request.cartesian ? num_complex_publish(value) : num_float_publish(value);
    }
    if (num_is_valid(result) && request.cartesian && num_backend_of(&result)->kind != NUMBER_COMPLEX) {
        number_t zero = num_is_exact(result) ? NUM_ZERO :
            num_float_publish(numf_small(0, num_get_prec_bits(result)));
        result = num_create_from_parts(result, zero);
    }
    return result;
}

/* The public Lauricella entry preserves original sources and owns only its returned root. */
number_t num_lauricella_F(const number_t a, const number_t *b, const number_t c,
                            const number_t *x, size_t variable_count)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    return number_scope_result(&scope, fd(a, b, c, x, variable_count));
}

/* Appell F1 is exactly the two-variable Lauricella family, with identical ownership and precision. */
number_t num_appell_F1(const number_t a, const number_t b1, const number_t b2, const number_t c,
                         const number_t x, const number_t y)
{
    number_t parameters[2] = {b1, b2}, arguments[2] = {x, y};
    return num_lauricella_F(a, parameters, c, arguments, 2);
}
/* Preparation for the existing number_appell.c owner; shared original-source and fraction helpers remain there. */
typedef struct {
    unsigned count, argument, axis_upper_count, axis_lower_count, common_upper_count, common_lower_count;
    unsigned axis_upper[2][2], axis_lower[2], common_upper[2], common_lower;
    unsigned real_count, real_indices[2], pair_count, conjugate_pairs[3][2];
} appell_shape_t;

static const appell_shape_t appell_shapes[5] = {
    [2] = {7, 5, 1, 1, 1, 0, {{1, 0}, {2, 0}}, {3, 4}, {0, 0}, 0, 1, {0, 0}, 3, {{1, 2}, {3, 4}, {5, 6}}},
    [3] = {7, 5, 2, 0, 0, 1, {{0, 2}, {1, 3}}, {0, 0}, {0, 0}, 4, 1, {4, 0}, 3, {{0, 1}, {2, 3}, {5, 6}}},
    [4] = {6, 4, 0, 1, 2, 0, {{0, 0}, {0, 0}}, {2, 3}, {0, 1}, 0, 2, {0, 1}, 2, {{2, 3}, {4, 5}, {0, 0}}}
};

typedef struct {
    number_t inputs[7];
    numr_t components[14], zero;
    const numr_t *sources[14];
    size_t precision, guard, degree, axis_degree[2];
    unsigned family;
    bool exact, named, cartesian, real;
} appell_request_t;

static bool appell_real_symmetry(const appell_request_t *request)
{
    const appell_shape_t *shape = appell_shapes + request->family;
    for (unsigned k = 0; k < shape->real_count; ++k)
        if (!num_is_real(request->inputs[shape->real_indices[k]])) return false;
    for (unsigned k = 0; k < shape->pair_count; ++k) {
        number_t conjugate = num_conj(request->inputs[shape->conjugate_pairs[k][0]]);
        bool same = num_is_valid(conjugate) && same_original(conjugate,
            request->inputs[shape->conjugate_pairs[k][1]]);
        num_destroy(&conjugate);
        if (!same) return false;
    }
    return true;
}

static void appell_borrow(appell_request_t *request)
{
    const appell_shape_t *shape = appell_shapes + request->family;
    request->real = true;
    for (unsigned k = 0; k < shape->count; ++k) {
        number_t input = request->inputs[k];
        bool cartesian = num_backend_of(&input)->kind == NUMBER_COMPLEX;
        request->components[2 * k] = cartesian ? (numr_t){0} : num_real_borrow(input);
        for (unsigned c = 0; c < 2; ++c) {
            request->sources[2 * k + c] = cartesian ? numc_component(num_payload(&input),
                c ? NUMC_IMAGINARY : NUMC_REAL) : c ? &request->zero : request->components + 2 * k;
            request->named = request->named || numr_is_named(request->sources[2 * k + c]);
        }
        request->real = request->real && num_is_real(input);
    }
    if (!request->real) request->real = appell_real_symmetry(request);
}

static bool appell_degree_and_poles(appell_request_t *request)
{
    const appell_shape_t *shape = appell_shapes + request->family;
    request->degree = SIZE_MAX;
    for (unsigned k = 0; k < shape->common_upper_count; ++k) {
        size_t next = upper_degree(request->inputs[shape->common_upper[k]]);
        if (next < request->degree) request->degree = next;
    }
    for (unsigned axis = 0; axis < 2; ++axis) {
        request->axis_degree[axis] = num_is_zero(request->inputs[shape->argument + axis]) ? 0 : SIZE_MAX;
        for (unsigned k = 0; k < shape->axis_upper_count; ++k) {
            size_t next = upper_degree(request->inputs[shape->axis_upper[axis][k]]);
            if (next < request->axis_degree[axis]) request->axis_degree[axis] = next;
        }
        if (!request->axis_degree[axis]) {
            request->inputs[shape->argument + axis] = NUM_ZERO;
            for (unsigned k = 0; k < shape->axis_upper_count; ++k)
                request->inputs[shape->axis_upper[axis][k]] = NUM_ONE;
            for (unsigned k = 0; k < shape->axis_lower_count; ++k)
                request->inputs[shape->axis_lower[axis]] = NUM_ONE;
        }
    }
    if (request->axis_degree[0] != SIZE_MAX && request->axis_degree[1] != SIZE_MAX) {
        size_t total = request->axis_degree[0] + request->axis_degree[1];
        if (total < request->degree) request->degree = total;
    }
    if (request->degree > 64 && request->degree != SIZE_MAX) { errno = ERANGE; return false; }
    for (unsigned axis = 0; axis < 2; ++axis) {
        if (!shape->axis_lower_count) continue;
        size_t needed = request->degree < request->axis_degree[axis] ? request->degree : request->axis_degree[axis];
        size_t pole = upper_degree(request->inputs[shape->axis_lower[axis]]);
        if (needed && pole != SIZE_MAX && (needed == SIZE_MAX || needed > pole)) { errno = EDOM; return false; }
    }
    if (shape->common_lower_count) {
        size_t pole = upper_degree(request->inputs[shape->common_lower]);
        if (request->degree && pole != SIZE_MAX && (request->degree == SIZE_MAX || request->degree > pole)) {
            errno = EDOM; return false;
        }
    }
    return true;
}

static number_t appell_exact_polynomial(const appell_request_t *request, const number_t *inputs)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    const appell_shape_t *shape = appell_shapes + request->family;
    number_t coefficients[2][65] = {{NUM_ONE}, {NUM_ONE}};
    for (unsigned axis = 0; axis < 2; ++axis) {
        size_t limit = request->axis_degree[axis] < request->degree ? request->axis_degree[axis] : request->degree;
        for (size_t n = 1; n <= limit; ++n) {
            number_t value = num_mul(coefficients[axis][n - 1], inputs[shape->argument + axis]);
            for (unsigned k = 0; k < shape->axis_upper_count; ++k)
                value = num_mul(value, num_add_long(inputs[shape->axis_upper[axis][k]], (long)n - 1));
            for (unsigned k = 0; k < shape->axis_lower_count; ++k)
                value = num_div(value, num_add_long(inputs[shape->axis_lower[axis]], (long)n - 1));
            coefficients[axis][n] = num_div(value, num_create_from_long((long)n));
            if (!num_is_valid(coefficients[axis][n])) return (number_t){0};
        }
        for (size_t n = limit + 1; n <= request->degree; ++n) coefficients[axis][n] = NUM_ZERO;
    }
    number_t sum = NUM_ONE, weight = NUM_ONE;
    for (size_t n = 1; n <= request->degree; ++n) {
        number_t coefficient = NUM_ZERO;
        for (size_t j = 0; j <= n; ++j) {
            if (num_is_zero(coefficients[0][j]) || num_is_zero(coefficients[1][n - j])) continue;
            coefficient = num_add(coefficient, num_mul(coefficients[0][j], coefficients[1][n - j]));
        }
        for (unsigned k = 0; k < shape->common_upper_count; ++k)
            weight = num_mul(weight, num_add_long(inputs[shape->common_upper[k]], (long)n - 1));
        if (shape->common_lower_count)
            weight = num_div(weight, num_add_long(inputs[shape->common_lower], (long)n - 1));
        sum = num_add(sum, num_mul(weight, coefficient));
        if (!num_is_valid(sum)) return (number_t){0};
    }
    return number_scope_result(&scope, sum);
}

static number_t appell_small_polynomial(const appell_request_t *request)
{
    if (request->named || request->degree > 16) return (number_t){0};
    const appell_shape_t *shape = appell_shapes + request->family;
    small_fraction_t inputs[7], coefficients[2][17] = {{{1, 0, 1}}, {{1, 0, 1}}};
    for (unsigned k = 0; k < shape->count; ++k)
        if (!small_source(request->sources + 2 * k, inputs + k)) return (number_t){0};
    for (unsigned axis = 0; axis < 2; ++axis) {
        size_t limit = request->axis_degree[axis] < request->degree ? request->axis_degree[axis] : request->degree;
        for (size_t n = 1; n <= limit; ++n) {
            small_fraction_t value, factor;
            if (!small_product(coefficients[axis][n - 1], inputs[shape->argument + axis], &value))
                return (number_t){0};
            for (unsigned k = 0; k < shape->axis_upper_count; ++k) {
                if (!small_sum(inputs[shape->axis_upper[axis][k]], (small_fraction_t){n - 1, 0, 1}, &factor) ||
                    !small_product(value, factor, &value)) return (number_t){0};
            }
            for (unsigned k = 0; k < shape->axis_lower_count; ++k) {
                if (!small_sum(inputs[shape->axis_lower[axis]], (small_fraction_t){n - 1, 0, 1}, &factor) ||
                    !small_quotient(value, factor, &value)) return (number_t){0};
            }
            if (!small_quotient(value, (small_fraction_t){n, 0, 1}, coefficients[axis] + n)) return (number_t){0};
        }
        for (size_t n = limit + 1; n <= request->degree; ++n)
            coefficients[axis][n] = (small_fraction_t){0, 0, 1};
    }
    small_fraction_t sum = {1, 0, 1}, weight = {1, 0, 1};
    for (size_t n = 1; n <= request->degree; ++n) {
        small_fraction_t coefficient = {0, 0, 1}, product, factor;
        for (size_t j = 0; j <= n; ++j) {
            if (!small_product(coefficients[0][j], coefficients[1][n - j], &product) ||
                !small_sum(coefficient, product, &coefficient)) return (number_t){0};
        }
        for (unsigned k = 0; k < shape->common_upper_count; ++k) {
            if (!small_sum(inputs[shape->common_upper[k]], (small_fraction_t){n - 1, 0, 1}, &factor) ||
                !small_product(weight, factor, &weight)) return (number_t){0};
        }
        if (shape->common_lower_count &&
            (!small_sum(inputs[shape->common_lower], (small_fraction_t){n - 1, 0, 1}, &factor) ||
             !small_quotient(weight, factor, &weight))) return (number_t){0};
        if (!small_product(weight, coefficient, &product) || !small_sum(sum, product, &sum))
            return (number_t){0};
    }
    number_t denominator = small_integer(sum.denominator);
    number_t real = num_div(small_integer(sum.real), denominator);
    number_t imaginary = request->cartesian ? num_div(small_integer(sum.imaginary), denominator) : (number_t){0};
    return request->cartesian ? num_create_from_parts(real, imaginary) : real;
}

static void *appell_evaluate(void *context)
{
    const appell_request_t *request = context;
    for (size_t extra = request->guard; request->precision + extra < 15936; extra += extra / 2) {
        numf_t *value[2] = {0}, *rounded[2] = {0};
        __int128 error;
        bool ok = numc_appell_family_work_parts(request->family, request->sources, request->degree,
            request->precision, request->precision + extra, value, &error);
        int status = ok ? 1 : -1;
        for (unsigned c = 0; status > 0 && c < (request->real ? 1u : 2u); ++c)
            status = numf_round_absolute(value[c], error + 2, request->precision, rounded + c);
        numf_clear(value, 2);
        if (status > 0 && request->real && request->cartesian) {
            rounded[1] = numf_small(0, request->precision);
            if (!rounded[1]) status = -1;
        }
        if (status > 0) {
            void *answer = NULL;
            if (request->cartesian) answer = numc_capture_floats(rounded[0], rounded[1]);
            else if (numf_escape(rounded)) { answer = rounded[0]; rounded[0] = NULL; }
            numf_clear(rounded, 2); return answer;
        }
        numf_clear(rounded, 2);
        if (!ok && errno != ERANGE) return NULL;
    }
    errno = ERANGE; return NULL;
}

static number_t appell_polynomial_work(const void *context, size_t precision)
{
    const appell_request_t *request = context;
    const appell_shape_t *shape = appell_shapes + request->family;
    NUM_SCOPE(scope);
    if (!scope || precision > 15936) { errno = ERANGE; return (number_t){0}; }
    number_t exact = appell_small_polynomial(request);
    if (!num_is_valid(exact)) {
        appell_request_t trial = *request;
        trial.precision = precision;
        void *value = numf_workspace_run(appell_evaluate, &trial);
        if (value) {
            number_t result = request->cartesian ? num_complex_publish(value) : num_float_publish(value);
            return number_scope_result(&scope, result);
        }
        number_t captured[7];
        for (unsigned k = 0; k < shape->count; ++k) {
            captured[k] = exact_operand(request->inputs[k], precision);
            if (!num_is_valid(captured[k])) return (number_t){0};
        }
        exact = appell_exact_polynomial(request, captured);
    }
    number_t coordinates[2] = {0}, result = {0};
    for (unsigned c = 0; num_is_valid(exact) && c < (request->cartesian ? 2u : 1u); ++c) {
        number_t component = c ? num_imag_part(exact) : num_real_part(exact);
        numr_t original = num_real_borrow(component);
        coordinates[c] = num_float_publish(numr_float_copy(&original, precision));
    }
    if (num_is_valid(coordinates[0]))
        result = request->cartesian ? num_create_from_parts(coordinates[0], coordinates[1]) : coordinates[0];
    return number_scope_result(&scope, result);
}

static number_t appell_other(unsigned family, const number_t *inputs)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    const appell_shape_t *shape = appell_shapes + family;
    appell_request_t request = {.family = family, .guard = 128, .exact = true,
                                 .zero = num_real_borrow(NUM_ZERO)};
    for (unsigned k = 0; k < shape->count; ++k) {
        const number_backend_t *backend = num_backend_of(inputs + k);
        if (!backend) { errno = EINVAL; return (number_t){0}; }
        request.inputs[k] = inputs[k];
        size_t precision = num_get_prec_bits(inputs[k]);
        if (precision > request.precision) request.precision = precision;
        request.exact = request.exact && num_is_exact(inputs[k]);
        request.cartesian = request.cartesian || backend->kind == NUMBER_COMPLEX;
    }
    if (!request.precision) request.precision = num_get_default_prec_bits();
    if (!appell_degree_and_poles(&request)) return (number_t){0};
    if (request.precision >= 15936 && (!request.exact || request.degree == SIZE_MAX)) {
        errno = ERANGE; return (number_t){0};
    }
    appell_borrow(&request);
    number_t result = {0};
    if (!request.degree) {
        result = request.exact ? num_clone(NUM_ONE) : num_float_publish(numf_small(1, request.precision));
    } else if (request.degree != SIZE_MAX) {
        if (request.exact) {
            result = appell_small_polynomial(&request);
            if (!num_is_valid(result)) result = appell_exact_polynomial(&request, request.inputs);
        } else result = request.named ? num_refine_math(&request, request.precision, appell_polynomial_work) :
                                        appell_polynomial_work(&request, request.precision);
    } else {
        void *value = numf_workspace_run(appell_evaluate, &request);
        result = request.cartesian ? num_complex_publish(value) : num_float_publish(value);
    }
    if (num_is_valid(result) && request.cartesian && num_backend_of(&result)->kind != NUMBER_COMPLEX) {
        number_t zero = num_is_exact(result) ? NUM_ZERO : num_float_publish(numf_small(0, request.precision));
        result = num_create_from_parts(result, zero);
    }
    return number_scope_result(&scope, result);
}

/* Preserve the first common upper parameter and the two separate lower parameters of F2. */
number_t num_appell_F2(number_t a, number_t b1, number_t b2, number_t c1, number_t c2,
                         number_t x, number_t y)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    if (same_original(b1, c1) && same_original(b2, c2) &&
        upper_degree(c1) == SIZE_MAX && upper_degree(c2) == SIZE_MAX) {
        if (upper_degree(a) == SIZE_MAX) {
            number_t radius = num_add(num_abs(x), num_abs(y));
            if (!num_is_valid(radius) || !num_lt(radius, NUM_ONE)) { errno = EDOM; return (number_t){0}; }
        }
        number_t remaining = num_sub(num_sub(NUM_ONE, x), y), exponent = num_neg(a);
        number_t result = num_is_valid(remaining) && num_is_valid(exponent) ?
            num_pow(remaining, exponent) : (number_t){0};
        return number_scope_result(&scope, result);
    }
    const number_t inputs[] = {a, b1, b2, c1, c2, x, y};
    return number_scope_result(&scope, appell_other(2, inputs));
}

/* Preserve the distinct upper-parameter pairs associated with the two F3 axes. */
number_t num_appell_F3(number_t a1, number_t a2, number_t b1, number_t b2, number_t c,
                         number_t x, number_t y)
{
    const number_t inputs[] = {a1, a2, b1, b2, c, x, y}; return appell_other(3, inputs);
}

/* Evaluate the fourth Appell family with both common upper and separate lower parameters. */
number_t num_appell_F4(number_t a, number_t b, number_t c1, number_t c2, number_t x, number_t y)
{
    const number_t inputs[] = {a, b, c1, c2, x, y}; return appell_other(4, inputs);
}
