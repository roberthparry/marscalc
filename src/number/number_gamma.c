/**
 * @file number_gamma.c
 * @brief Public gamma-family ownership, exact integer identities and source-preserving refinement.
 *
 * Real inputs retain their original exact or named values throughout every enclosure retry. Exact
 * positive integer gamma values are rounded once from their factorial. Ordinary finite inputs are
 * borrowed unchanged. Positive-branch inverses share the forward family's coefficients and certify
 * their final monotone residual. Non-real Gamma/log-Gamma and differentiated Gamma dispatch to native
 * Cartesian families, retaining original offsets and analytic logarithm branches. Numerical work uses
 * no external numerical backends.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"

typedef struct {
    numr_t source;
    size_t precision;
    unsigned parameter;
    int (*enclose)(const numf_t *, unsigned, size_t, size_t, numf_t **);
} gamma_request_t;

typedef enum {
    GAMMA_VALUE,
    GAMMA_LOGARITHM,
    GAMMA_DIGAMMA,
    GAMMA_TRIGAMMA,
    GAMMA_TETRAGAMMA,
    GAMMA_POLYGAMMA,
    GAMMA_INVERSE_DIGAMMA,
    GAMMA_INVERSE_TRIGAMMA,
    GAMMA_INVERSE_TETRAGAMMA,
    GAMMA_INVERSE_VALUE,
    GAMMA_INVERSE_VALUE_M1,
    GAMMA_INVERSE_LOGARITHM,
    GAMMA_INVERSE_LOGARITHM_M1,
    GAMMA_INVERSE_FACTORIAL,
    GAMMA_OPERATION_COUNT
} gamma_operation_t;

static int gamma_enclose(const numf_t *x, unsigned logarithmic, size_t working,
                          size_t precision, numf_t **result)
{
    return numf_gamma_enclosed(x, logarithmic != 0, working, precision, result);
}

static numc_t *complex_gamma(const numc_t *source, unsigned logarithmic, size_t precision)
{
    return numc_gamma(source, logarithmic != 0, precision);
}

static numc_t *complex_psi_inverse(const numc_t *source, unsigned order, size_t precision)
{
    return numc_gamma_inverse(source, order + 5, precision);
}

/* Gamma tests its captured dyadic for pole identities; word kernels still require integer storage. */
static bool captured_integer(number_t source)
{
    if (num_backend_of(&source)->kind != NUMBER_FLOAT)
        return num_integer_storage(source);
    numf_view_t view;
    return numf_borrow(num_payload(&source), &view) && (!view.count || view.scale >= 0);
}

/* Every retry captures the original source, so rounding onto 1, 2 or a pole never becomes an identity. */
static void *real_gamma_workspace(void *context)
{
    const gamma_request_t *request = context;
    size_t extra = request->precision >= 512 ? 64 : 53;
    if (request->enclose == numf_polygamma_order_enclosed)
        extra = 64 + 2 * (64u - (unsigned)__builtin_clzll(request->precision)) +
                2 * (32u - (unsigned)__builtin_clz(request->parameter));
    for (;;) {
        if (extra > SIZE_MAX - request->precision || !num_precision_valid(request->precision + extra)) {
            errno = EOVERFLOW;
            return NULL;
        }
        size_t working = request->precision + extra;
        numf_t *owned = NULL, *result = NULL;
        const numf_t *input = numr_float_operand(&request->source, working, &owned);
        int status = input ? request->enclose(input, request->parameter, working,
                                              request->precision, &result) : -1;
        numf_free(owned);
        if (status < 0)
            return NULL;
        if (status) {
            if (!numf_escape(&result)) {
                numf_free(result);
                return NULL;
            }
            return result;
        }
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            return NULL;
        }
        extra *= 2;
    }
}

/* Exact factorials settle integer and halfway gamma results without refining an inexact exponential. */
static number_t integer_gamma(number_t source, size_t precision, unsigned parameter, bool *handled)
{
    bool logarithmic = parameter != 0;
    *handled = false;
    if (!captured_integer(source))
        return (number_t){0};
    if (num_eq(source, NUM_ONE) || num_eq(source, NUM_TWO)) {
        *handled = true;
        return num_float_publish(numf_small(logarithmic ? 0 : 1, precision));
    }
    if (logarithmic)
        return (number_t){0};
    unsigned long index;
    int saved = errno;
    if (num_backend_of(&source)->kind == NUMBER_FLOAT) {
        numf_view_t view;
        if (!numf_borrow(num_payload(&source), &view) || view.count != 1 || view.scale < 0 ||
            view.scale >= (int64_t)(sizeof(index) * CHAR_BIT) || view.words[0] > (ULONG_MAX >> view.scale))
            return (number_t){0};
        index = view.words[0] << view.scale;
    } else if (!num_to_ulong(source, &index)) {
        errno = saved;
        return (number_t){0};
    }
    if (precision > (ULONG_MAX - 16) / 2 || index > 2 * precision + 16)
        return (number_t){0};
    *handled = true;
    number_t factorial = num_factorial(index - 1);
    numf_t *rounded = num_is_valid(factorial) ? numf_from_fraction(factorial, NUM_ONE, precision) : NULL;
    num_destroy(&factorial);
    return num_float_publish(rounded);
}

/* Only small result precisions can put an integer inverse on a rounding midpoint. Locate a
 * possible factorial index from its bit count, then verify using exact products. The libm seed
 * never decides an identity; monotone exact comparisons retain the full search bracket. */
static number_t inverse_factorial_identity(number_t source, size_t precision, unsigned offset, bool *handled)
{
    const number_backend_t *backend = num_backend_of(&source);
    number_t owned = {0}, result = {0};
    if (backend->kind == NUMBER_FLOAT) {
        numf_view_t view;
        if (!numf_borrow(num_payload(&source), &view) || !view.count || view.negative || view.count != 1 ||
            view.scale < 0 || view.scale >= (int64_t)(sizeof(unsigned long) * CHAR_BIT) ||
            view.words[0] > (ULONG_MAX >> view.scale))
            return result;
        uint64_t integer = view.words[0] << view.scale;
        owned = num_integer_from_words(&integer, 1, false);
        if (!num_is_valid(owned)) {
            *handled = true;
            return result;
        }
        source = owned;
    }
    if (!num_integer_storage(source) || num_sign(source) <= 0)
        goto finish;
    size_t bits = num_bit_length(source);
    if (bits == SIZE_MAX || bits >= ULONG_MAX)
        goto finish;
    unsigned index_bits = 64u - (unsigned)__builtin_clzll(bits + 1);
    if (precision >= index_bits)
        goto finish;
    unsigned long low = 1, high = bits + 1;
    long double n = bits > 4 ? 2 * (long double)bits / log2l(bits) : 2;
    for (unsigned iteration = 0; iteration < 8; ++iteration) {
        long double logarithm = log2l(n);
        long double value = (n + .5L) * logarithm - n * 1.4426950408889634074L + 1.325748064736159399L;
        n -= (value - bits + .5L) / (logarithm + .7213475204444817037L / n);
        if (n < 2)
            n = 2;
    }
    unsigned long index = n < high ? (unsigned long)n : high;
    while (low <= high) {
        number_t factorial = num_factorial(index);
        if (!num_is_valid(factorial)) {
            *handled = true;
            goto finish;
        }
        int comparison = num_cmp(factorial, source);
        num_destroy(&factorial);
        if (!comparison) {
            *handled = true;
            uint64_t word = index + 1 - offset;
            number_t integer = num_integer_from_words(&word, 1, false);
            numf_t *rounded = num_is_valid(integer) ? numf_from_fraction(integer, NUM_ONE, precision) : NULL;
            num_destroy(&integer);
            result = num_float_publish(rounded);
            goto finish;
        }
        if (comparison < 0)
            low = index + 1;
        else
            high = index - 1;
        index = low + (high - low) / 2;
    }
finish:
    num_destroy(&owned);
    return result;
}

/* Identities inspect the original source, never a rounded capture that merely resembles one. */
static number_t inverse_gamma_identity(number_t source, size_t precision, unsigned selector, bool *handled)
{
    *handled = false;
    const number_backend_t *backend = num_backend_of(&source);
    bool named = backend->kind == NUMBER_FLOAT && numf_is_named(num_payload(&source));
    bool lower = (selector & 1) != 0, logarithmic = (selector & 2) != 0;
    unsigned offset = selector >> 2;
    if (!named && num_eq(source, logarithmic ? NUM_ZERO : NUM_ONE)) {
        *handled = true;
        return num_float_publish(numf_small((lower ? 1 : 2) - offset, precision));
    }
    numf_constant_t identity;
    if (!logarithmic && lower && named && numf_constant_identity(num_payload(&source), &identity) &&
        identity == NUMF_CONST_SQRT_PI) {
        *handled = true;
        uint64_t significand = 1;
        return num_float_publish(numf_from_words(&significand, 1, -1, offset != 0, precision));
    }
    if (!logarithmic && !lower && !named && captured_integer(source))
        return inverse_factorial_identity(source, precision, offset, handled);
    return (number_t){0};
}

static number_t gamma_family_budget(number_t value, gamma_operation_t operation, unsigned order, size_t requested)
{
    static const struct {
        number_t (*identity)(number_t, size_t, unsigned, bool *);
        bool inverse;
        unsigned parameter;
        int (*enclose)(const numf_t *, unsigned, size_t, size_t, numf_t **);
        numc_t *(*cartesian)(const numc_t *, unsigned, size_t);
    } policies[GAMMA_OPERATION_COUNT] = {
        [GAMMA_VALUE]                = {integer_gamma,          false, 0, gamma_enclose,                   complex_gamma},
        [GAMMA_LOGARITHM]            = {integer_gamma,          false, 1, gamma_enclose,                   complex_gamma},
        [GAMMA_DIGAMMA]              = {NULL,                   false, 0, numf_polygamma_enclosed,         numc_polygamma},
        [GAMMA_TRIGAMMA]             = {NULL,                   false, 1, numf_polygamma_enclosed,         numc_polygamma},
        [GAMMA_TETRAGAMMA]           = {NULL,                   false, 2, numf_polygamma_enclosed,         numc_polygamma},
        [GAMMA_POLYGAMMA]            = {NULL,                   false, 0, numf_polygamma_order_enclosed,   numc_polygamma},
        [GAMMA_INVERSE_DIGAMMA]      = {NULL,                   true,  0, numf_polygamma_inverse_enclosed, complex_psi_inverse},
        [GAMMA_INVERSE_TRIGAMMA]     = {NULL,                   true,  1, numf_polygamma_inverse_enclosed, complex_psi_inverse},
        [GAMMA_INVERSE_TETRAGAMMA]   = {NULL,                   true,  2, numf_polygamma_inverse_enclosed, complex_psi_inverse},
        [GAMMA_INVERSE_VALUE]        = {inverse_gamma_identity, true,  0, numf_gamma_inverse_enclosed,     numc_gamma_inverse},
        [GAMMA_INVERSE_VALUE_M1]     = {inverse_gamma_identity, true,  1, numf_gamma_inverse_enclosed,     numc_gamma_inverse},
        [GAMMA_INVERSE_LOGARITHM]    = {inverse_gamma_identity, true,  2, numf_gamma_inverse_enclosed,     numc_gamma_inverse},
        [GAMMA_INVERSE_LOGARITHM_M1] = {inverse_gamma_identity, true,  3, numf_gamma_inverse_enclosed,     numc_gamma_inverse},
        [GAMMA_INVERSE_FACTORIAL]    = {inverse_gamma_identity, true,  4, numf_gamma_inverse_enclosed,     numc_gamma_inverse},
    };
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t precision = requested ? requested : num_get_effective_prec_bits(value);
    unsigned parameter = operation == GAMMA_POLYGAMMA ? order : policies[operation].parameter;
    bool cartesian = backend->kind == NUMBER_COMPLEX;
    numr_t real = cartesian ? *numc_component(num_payload(&value), NUMC_REAL) : num_real_borrow(value);
    if (!cartesian && numr_classification(&real) != NUMF_CLASS_FINITE) {
        static const num_limit_family_t families[GAMMA_OPERATION_COUNT] = {
            [GAMMA_VALUE]                = NUM_LIMIT_GAMMA,
            [GAMMA_LOGARITHM]            = NUM_LIMIT_LOGGAMMA,
            [GAMMA_DIGAMMA]              = NUM_LIMIT_DIGAMMA,
            [GAMMA_TRIGAMMA]             = NUM_LIMIT_TRIGAMMA,
            [GAMMA_TETRAGAMMA]           = NUM_LIMIT_TETRAGAMMA,
            [GAMMA_POLYGAMMA]            = NUM_LIMIT_TRIGAMMA,
            [GAMMA_INVERSE_DIGAMMA]      = NUM_LIMIT_GAMMA_INVERSE,
            [GAMMA_INVERSE_TRIGAMMA]     = NUM_LIMIT_GAMMA_INVERSE,
            [GAMMA_INVERSE_TETRAGAMMA]   = NUM_LIMIT_GAMMA_INVERSE,
            [GAMMA_INVERSE_VALUE]        = NUM_LIMIT_GAMMA_INVERSE,
            [GAMMA_INVERSE_VALUE_M1]     = NUM_LIMIT_GAMMA_INVERSE,
            [GAMMA_INVERSE_LOGARITHM]    = NUM_LIMIT_GAMMA_INVERSE,
            [GAMMA_INVERSE_LOGARITHM_M1] = NUM_LIMIT_GAMMA_INVERSE,
            [GAMMA_INVERSE_FACTORIAL]    = NUM_LIMIT_GAMMA_INVERSE,
        };
        static const num_limit_family_t derivatives[] = {NUM_LIMIT_TETRAGAMMA, NUM_LIMIT_TRIGAMMA};
        num_limit_family_t family = operation == GAMMA_POLYGAMMA ? derivatives[parameter & 1u] : families[operation];
        number_t limit = {0};
        int limited = num_special_limit(value, family, precision, &limit);
        if (limited)
            return limited > 0 ? limit : (number_t){0};
    }
    if (cartesian && !numr_is_zero(numc_component(num_payload(&value), NUMC_IMAGINARY))) {
        if (policies[operation].cartesian)
            return num_complex_publish(policies[operation].cartesian(num_payload(&value), parameter, precision));
        errno = EDOM;
        return (number_t){0};
    }
    number_t scalar = cartesian ? num_real_part(value) : (number_t){0};
    if (cartesian && !num_is_valid(scalar))
        return scalar;
    number_t source = cartesian ? scalar : value;
    bool named = numr_is_named(&real);
    if (!policies[operation].inverse && !named && numr_sign(&real) <= 0 && captured_integer(source)) {
        num_destroy(&scalar);
        errno = EDOM;
        return (number_t){0};
    }
    bool handled = false;
    number_t result = policies[operation].identity && (!named || policies[operation].inverse) ?
        policies[operation].identity(source, precision, policies[operation].parameter, &handled) : (number_t){0};
    if (!handled) {
        gamma_request_t request = {real, precision, parameter, policies[operation].enclose};
        /* Bounded source budgets need fewer temporary owners than the general frame. Heap
         * fallback retains numerical capacity without faulting128 stack pages on first use. */
        size_t capacity = precision <= 256 ? 16u * 1024u : 512u * 1024u;
        result = num_float_publish(numf_workspace_run_sized(real_gamma_workspace, &request, capacity));
    }
    num_destroy(&scalar);
    if (cartesian && num_is_valid(result)) {
        number_t cartesian = num_create_from_parts(result, NUM_ZERO);
        num_destroy(&result);
        result = cartesian;
    }
    return result;
}

static number_t gamma_family(number_t value, gamma_operation_t operation, unsigned order)
{
    return gamma_family_budget(value, operation, order, 0);
}

/* A composing family supplies its result budget without rounding away an original pole distance. */
number_t num_digamma_precision(number_t value, size_t precision)
{
    if (!num_precision_valid(precision)) { errno = EINVAL; return (number_t){0}; }
    return gamma_family_budget(value, GAMMA_DIGAMMA, 0, precision);
}

/* Evaluate gamma using the input's exact identity or native finite rounding enclosure. */
number_t num_gamma(const number_t number)
{
    return gamma_family(number, GAMMA_VALUE, 0);
}

/* Select Gamma's increasing positive inverse branch through the same family policy. */
number_t num_gammainv(const number_t number)
{
    return gamma_family(number, GAMMA_INVERSE_VALUE, 0);
}

/* Select Gamma's decreasing positive inverse branch without changing source or defaults. */
number_t num_gammainv_m1(const number_t number)
{
    return gamma_family(number, GAMMA_INVERSE_VALUE_M1, 0);
}

/* Invert factorial on Gamma's increasing branch, shifting the root before final rounding. */
number_t num_factorialinv(const number_t number)
{
    return gamma_family(number, GAMMA_INVERSE_FACTORIAL, 0);
}

/* Retain the real logarithm's domain while evaluating positive and reflected gamma arguments. */
number_t num_lgamma(const number_t number)
{
    return gamma_family(number, GAMMA_LOGARITHM, 0);
}

/* Select the increasing positive inverse of real log Gamma. */
number_t num_lgammainv(const number_t number)
{
    return gamma_family(number, GAMMA_INVERSE_LOGARITHM, 0);
}

/* Select the decreasing positive inverse of real log Gamma. */
number_t num_lgammainv_m1(const number_t number)
{
    return gamma_family(number, GAMMA_INVERSE_LOGARITHM_M1, 0);
}

/* Evaluate the logarithmic derivative of Gamma through the shared native family policy. */
number_t num_digamma(const number_t number)
{
    return gamma_family(number, GAMMA_DIGAMMA, 0);
}

/* Invert the strictly increasing positive branch without changing the source or its precision policy. */
number_t num_digammainv(const number_t number)
{
    return gamma_family(number, GAMMA_INVERSE_DIGAMMA, 0);
}

/* Evaluate the first derivative of digamma with positive recurrence and real reflection. */
number_t num_trigamma(const number_t number)
{
    return gamma_family(number, GAMMA_TRIGAMMA, 0);
}

/* Invert the strictly decreasing positive branch using the ordinary family's root enclosure. */
number_t num_trigammainv(const number_t number)
{
    return gamma_family(number, GAMMA_INVERSE_TRIGAMMA, 0);
}

/* Evaluate the second derivative of digamma with its sign and input identity intact. */
number_t num_tetragamma(const number_t number)
{
    return gamma_family(number, GAMMA_TETRAGAMMA, 0);
}

/* Invert tetragamma on its strictly increasing positive-argument branch for negative targets. */
number_t num_tetragammainv(const number_t number)
{
    return gamma_family(number, GAMMA_INVERSE_TETRAGAMMA, 0);
}

/* Select the established low-order kernels or the general differentiated Gamma expansion. */
number_t num_polygamma(unsigned int order, const number_t number)
{
    return gamma_family(number, order < 3 ? (gamma_operation_t)(GAMMA_DIGAMMA + order) : GAMMA_POLYGAMMA, order);
}

typedef struct {
    numr_t sources[3];
    size_t precision;
    bool exact_sum;
    bool logarithmic;
} beta_request_t;

typedef struct {
    number_t source;
    unsigned long index;
} beta_integer_request_t;

/* Integer partner selection inspects concrete integrality, never a rounded named constant. */
static unsigned long beta_positive_index(number_t value)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend || backend->kind == NUMBER_COMPLEX || num_sign(value) <= 0)
        return 0;
    if (backend->kind == NUMBER_FLOAT) {
        numf_view_t view;
        if (numf_is_named(num_payload(&value)) || !numf_borrow(num_payload(&value), &view) ||
            !view.count || view.scale < 0)
            return 0;
        if (view.count != 1 || view.scale >= (int64_t)(sizeof(unsigned long) * CHAR_BIT) ||
            view.words[0] > (ULONG_MAX >> view.scale))
            return ULONG_MAX;
        return view.words[0] << view.scale;
    }
    if (!num_integer_storage(value))
        return 0;
    unsigned long index;
    return num_to_ulong(value, &index) ? index : ULONG_MAX;
}

/* B(a,n)=1/(a*C(a+n-1,n-1)) cancels Gamma poles algebraically before any numerical evaluation. */
static number_t beta_integer_work(const void *context, size_t precision)
{
    const beta_integer_request_t *request = context;
    number_t source = num_const_prec(request->source, precision);
    number_t upper = num_is_valid(source) ? num_add_long(source, (long)request->index - 1) : (number_t){0};
    number_t lower = num_create_from_long((long)request->index - 1);
    number_t choose = num_is_valid(upper) && num_is_valid(lower) ? num_binomial(upper, lower) : (number_t){0};
    number_t denominator = num_is_valid(choose) ? num_mul(source, choose) : (number_t){0};
    number_t result = num_is_valid(denominator) ? num_inv(denominator) : (number_t){0};
    if (num_is_valid(denominator) && num_is_zero(denominator))
        errno = EDOM;
    num_destroy(&source);
    num_destroy(&upper);
    num_destroy(&lower);
    num_destroy(&choose);
    num_destroy(&denominator);
    return result;
}

static number_t beta_exact_sum(number_t a, number_t b)
{
    number_t exact[2] = {0};
    const number_t sources[] = {a, b};
    for (unsigned i = 0; i < 2; ++i) {
        number_t numerator = {0}, denominator = {0};
        if (number_real_fraction_parts(sources[i], &numerator, &denominator))
            exact[i] = num_div(numerator, denominator);
        num_destroy(&numerator);
        num_destroy(&denominator);
        if (!num_is_valid(exact[i])) {
            num_destroy(exact);
            num_destroy(exact + 1);
            return (number_t){0};
        }
    }
    number_t sum = num_add(exact[0], exact[1]);
    num_destroy(exact);
    num_destroy(exact + 1);
    return sum;
}

/* The constant family owns derivation metadata; a rounded numerical comparison cannot prove cancellation. */
static bool beta_named_opposites(number_t a, number_t b)
{
    if (num_backend_of(&a)->kind != NUMBER_FLOAT || num_backend_of(&b)->kind != NUMBER_FLOAT)
        return false;
    return numf_named_opposites(num_payload(&a), num_payload(&b));
}

static bool beta_named(number_t value)
{
    return num_backend_of(&value)->kind == NUMBER_FLOAT && numf_is_named(num_payload(&value));
}

/* Sum proofs retain original rationals and dyadics; only recognised named opposites prove cancellation. */
static number_t beta_original_sum(number_t a, number_t b)
{
    if (num_is_zero(a)) return num_clone(b);
    if (num_is_zero(b)) return num_clone(a);
    if (beta_named_opposites(a, b)) return num_clone(NUM_ZERO);
    return beta_named(a) || beta_named(b) ? (number_t){0} : beta_exact_sum(a, b);
}

static int beta_original_equal(number_t a, number_t b)
{
    number_t opposite = num_neg(b), difference = {0};
    if (!num_is_valid(opposite)) return -1;
    bool equal = num_is_valid(opposite) && beta_named_opposites(a, opposite);
    if (!equal && num_is_valid(opposite) && !beta_named(a) && !beta_named(b)) {
        difference = beta_exact_sum(a, opposite);
        if (!num_is_valid(difference)) { num_destroy(&opposite); return -1; }
        equal = num_is_valid(difference) && num_is_zero(difference);
    }
    num_destroy(&opposite); num_destroy(&difference);
    return equal;
}

static int beta_half_integral(number_t value)
{
    if (beta_named(value)) return false;
    if (num_integer_storage(value)) return true;
    if (num_backend_of(&value)->kind == NUMBER_FLOAT) {
        numf_view_t view;
        return numf_borrow(num_payload(&value), &view) && (!view.count || view.scale >= -1);
    }
    number_t numerator = {0}, denominator = {0};
    bool valid = number_real_fraction_parts(value, &numerator, &denominator);
    bool half = valid && num_eq(denominator, NUM_TWO);
    num_destroy(&numerator); num_destroy(&denominator);
    return valid ? half : -1;
}

/* A short exact reciprocal polynomial can prove a zero logarithmic modulus, without discarding turns. */
static int beta_unit_modulus(const number_t coordinates[4], const numr_t sources[6])
{
    unsigned long indices[] = {numr_is_zero(sources + 1) ? beta_positive_index(coordinates[0]) : 0,
                               numr_is_zero(sources + 3) ? beta_positive_index(coordinates[2]) : 0};
    unsigned selected = indices[0] && (!indices[1] || indices[0] <= indices[1]) ? 0 : 1;
    if (!indices[selected] || indices[selected] > 64) return 0;
    unsigned other = selected ? 0 : 2;
    for (unsigned part = 0; part < 2; ++part) {
        if (beta_named(coordinates[other + part])) return 0;
        const numf_t *ordinary = numr_ordinary_float_borrow(sources + other + part);
        numf_view_t view;
        if (ordinary && (!numf_borrow(ordinary, &view) || view.scale < -4096 || view.scale > 4096)) return 0;
    }
    number_t v[9] = {0};
    int result = -1;
    v[0] = beta_exact_sum(coordinates[other], NUM_ZERO);
    v[1] = beta_exact_sum(coordinates[other + 1], NUM_ZERO);
    if (!num_is_valid(v[0]) || !num_is_valid(v[1])) goto finish;
    v[2] = num_create_from_parts(v[0], v[1]);
    if (!num_is_valid(v[2])) goto finish;
    beta_integer_request_t request = {v[2], indices[selected]};
    v[3] = beta_integer_work(&request, 128);
    if (!num_is_valid(v[3])) goto finish;
    if (!num_is_exact(v[3])) { result = 0; goto finish; }
    v[4] = num_real_part(v[3]); v[5] = num_imag_part(v[3]);
    v[6] = num_mul(v[4], v[4]); v[7] = num_mul(v[5], v[5]);
    v[8] = num_add(v[6], v[7]);
    if (num_is_valid(v[8])) result = num_eq(v[8], NUM_ONE);
finish:
    for (unsigned index = 0; index < sizeof(v) / sizeof(*v); ++index) num_destroy(v + index);
    return result;
}

/* Common conjugate factors are positive. One remaining factor has no zero component; short
 * remaining products retain exact rational zero proofs instead of testing a rounded cancellation. */
static int beta_integer_pair_zeros(number_t imaginary, unsigned first, unsigned second)
{
    if (first == second) return 2;
    unsigned difference = first > second ? first - second : second - first;
    if (difference == 1 || (difference == 2 && !beta_named(imaginary))) return 0;
    if (beta_named(imaginary)) return 0;
    numr_t original = num_real_borrow(imaginary);
    numf_t *probe = numr_float_copy(&original, 64);
    if (!probe) return -1;
    bool small = numf_top(probe) <= -3;
    numf_free(probe);
    /* At most six arguments each below1/8 keep the total phase below3/4 radians. */
    if (small) return 0;
    const numf_t *ordinary = numr_ordinary_float_borrow(&original);
    numf_view_t view;
    if (ordinary && (!numf_borrow(ordinary, &view) || view.scale < -4096 || view.scale > 4096)) return 0;
    number_t v[6] = {0};
    int zeros = -1;
    if (!number_real_fraction_parts(imaginary, v, v + 1)) goto finish;
    if (num_bit_length(v[0]) > 4096 || num_bit_length(v[1]) > 4096) { zeros = 0; goto finish; }
    v[2] = num_div(v[0], v[1]);
    v[3] = num_create_from_parts(NUM_ONE, NUM_ZERO);
    if (!num_is_valid(v[2]) || !num_is_valid(v[3])) goto finish;
    unsigned indices[] = {first, second};
    for (unsigned side = 0; side < 2; ++side) {
        number_t y = side ? num_neg(v[2]) : num_clone(v[2]);
        bool valid = num_is_valid(y);
        for (unsigned index = 1; index < indices[side] && valid; ++index) {
            number_t real = num_create_from_long(index), factor = num_create_from_parts(real, y);
            number_t next = num_mul(v[3], factor);
            num_destroy(&real); num_destroy(&factor); num_destroy(v + 3);
            v[3] = next;
            valid = num_is_valid(next);
        }
        num_destroy(&y);
        if (!valid) goto finish;
    }
    if (!num_is_exact(v[3])) { zeros = 0; goto finish; }
    v[4] = num_real_part(v[3]); v[5] = num_imag_part(v[3]);
    if (num_is_valid(v[4]) && num_is_valid(v[5]))
        zeros = (num_is_zero(v[4]) ? 1 : 0) | (num_is_zero(v[5]) ? 2 : 0);
finish:
    for (unsigned index = 0; index < sizeof(v) / sizeof(*v); ++index) num_destroy(v + index);
    return zeros;
}

/* The real-only bridge lends coordinate envelopes; no recursive public complex temporary is needed. */
static number_t complex_beta_family(number_t a, number_t b, bool logarithmic, size_t precision,
                                      unsigned *proved_zeros)
{
    const number_t originals[] = {a, b};
    numr_t sources[6] = {0};
    for (unsigned index = 0; index < 2; ++index) {
        if (num_backend_of(originals + index)->kind == NUMBER_COMPLEX) {
            const numc_t *value = num_payload(originals + index);
            sources[2 * index] = *numc_component(value, NUMC_REAL);
            sources[2 * index + 1] = *numc_component(value, NUMC_IMAGINARY);
        } else {
            sources[2 * index] = num_real_borrow(originals[index]);
            sources[2 * index + 1] = num_real_borrow(NUM_ZERO);
        }
    }
    if (!num_is_finite(a) || !num_is_finite(b)) { errno = EDOM; return (number_t){0}; }
    number_t coordinates[4], sums[2] = {0}, result = {0};
    for (unsigned index = 0; index < 4; ++index) coordinates[index] = numr_borrow_number(sources + index);
    unsigned sum_known = 0;
    for (unsigned part = 0; part < 2; ++part) {
        sums[part] = beta_original_sum(coordinates[part], coordinates[2 + part]);
        if (num_is_valid(sums[part])) {
            sources[4 + part] = num_real_borrow(sums[part]);
            sum_known |= 1u << part;
        } else if (!beta_named(coordinates[part]) && !beta_named(coordinates[2 + part])) goto finish;
    }
    for (unsigned index = 0; index < 2; ++index) {
        if (numr_is_zero(sources + 2 * index + 1) && numr_sign(sources + 2 * index) <= 0 &&
            numr_is_integer(sources + 2 * index)) {
            errno = EDOM;
            goto finish;
        }
    }
    bool axis_sum = (sum_known & 2) && num_is_zero(sums[1]);
    if (axis_sum && (sum_known & 1) && !beta_named(sums[0]) &&
        num_sign(sums[0]) <= 0 && captured_integer(sums[0])) {
        if (logarithmic) errno = EDOM;
        else result = num_create_from_parts(NUM_ZERO, NUM_ZERO);
        goto finish;
    }
    int equality = axis_sum ? beta_original_equal(coordinates[0], coordinates[2]) : 0;
    if (equality < 0) goto finish;
    bool conjugate = equality > 0;
    unsigned zero_components = conjugate ? 2 : 0;
    unsigned integer_real[2] = {0};
    if (!beta_named(coordinates[0]) && !beta_named(coordinates[2])) {
        unsigned long first = beta_positive_index(coordinates[0]), second = beta_positive_index(coordinates[2]);
        if (first && second && first <= 8 && second <= 8 && first + second <= 8) {
            integer_real[0] = (unsigned)first; integer_real[1] = (unsigned)second;
            if (axis_sum && !logarithmic) {
                int zeros = beta_integer_pair_zeros(coordinates[1], (unsigned)first, (unsigned)second);
                if (zeros < 0) goto finish;
                zero_components |= (unsigned)zeros;
            }
        }
    }
    bool reflection = axis_sum && (sum_known & 1) && num_eq(sums[0], NUM_ONE);
    if (reflection) {
        if (!beta_named(coordinates[0]) && captured_integer(coordinates[0])) zero_components = 1;
        else {
            int half = beta_half_integral(coordinates[0]);
            if (half < 0) goto finish;
            if (half) zero_components = 2;
        }
    }
    if (logarithmic) {
        zero_components = conjugate && numr_sign(sources) > 0 ? 2u : 0u;
        int unit = beta_unit_modulus(coordinates, sources);
        if (unit < 0) goto finish;
        if (unit) zero_components |= 1u;
    }
    bool bounded = false;
    numc_t *computed = NULL;
    if (integer_real[0] && !axis_sum && sum_known == 3) {
        int status = numc_beta_near_integers(sources, integer_real[0], integer_real[1], logarithmic,
                                             precision, &computed);
        if (status < 0) goto finish;
    }
    if (!computed) computed = integer_real[0] && axis_sum ?
        numc_beta_integer_pair(sources, integer_real[0], integer_real[1], zero_components, logarithmic, precision) :
        numc_beta_parts(sources, sum_known, zero_components, conjugate, reflection, logarithmic, precision, &bounded);
    result = num_complex_publish(computed);
    if (num_is_valid(result) && proved_zeros)
        *proved_zeros = zero_components | (conjugate ? 4u : 0u) | (bounded ? 8u : 0u);
finish:
    num_destroy(sums); num_destroy(sums + 1);
    return result;
}

/* Sum capture is independent of argument capture. Opposite signs may need many extra source bits
 * before the sum meets the Gamma kernel's one-working-ulp input contract. */
static int beta_work_capture(const beta_request_t *request, size_t working, numf_t **result)
{
    size_t capture = working;
    for (;;) {
        if (capture > SIZE_MAX - 8 || !num_precision_valid(capture + 8)) {
            errno = EOVERFLOW;
            return -1;
        }
        capture += 8;
        numf_t *owned[3] = {0};
        const numf_t *values[3] = {0};
        bool valid = true;
        unsigned count = request->exact_sum ? 3 : 2;
        for (unsigned i = 0; valid && i < count; ++i) {
            values[i] = numr_float_operand(request->sources + i, capture, owned + i);
            valid = values[i] != NULL;
        }
        if (valid && !request->exact_sum) {
            owned[2] = numf_binary(values[0], values[1], NUMF_ADD, working);
            values[2] = owned[2];
            valid = values[2] != NULL;
        }
        if (!valid) {
            numf_clear(owned, 3);
            return -1;
        }
        __int128 needed = working;
        if (!request->exact_sum) {
            __int128 top = numf_top(values[2]), peak = numf_top(values[0]);
            if (numf_top(values[1]) > peak)
                peak = numf_top(values[1]);
            if (top == INT64_MIN) {
                numf_clear(owned, 3);
                return 0;
            }
            if (peak > top)
                needed += peak - top;
            needed += 8;
        }
        if (needed > capture) {
            numf_clear(owned, 3);
            if (needed > SIZE_MAX) {
                errno = EOVERFLOW;
                return -1;
            }
            capture = (size_t)needed;
            continue;
        }
        int status = numf_beta_enclosed(values[0], values[1], values[2], request->logarithmic,
                                        working, request->precision, result);
        numf_clear(owned, 3);
        return status;
    }
}

static void *real_beta_workspace(void *context)
{
    const beta_request_t *request = context;
    size_t extra = 64;
    for (;;) {
        if (extra > SIZE_MAX - request->precision || !num_precision_valid(request->precision + extra)) {
            errno = EOVERFLOW;
            return NULL;
        }
        numf_t *result = NULL;
        int status = beta_work_capture(request, request->precision + extra, &result);
        if (status < 0)
            return NULL;
        if (status) {
            if (!numf_escape(&result)) {
                numf_free(result);
                return NULL;
            }
            return result;
        }
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            return NULL;
        }
        extra *= 2;
    }
}

/* For |t|<1, 0<1-t/sinh(t)<t*t. With t=pi*y and pi<4, the original dyadic
 * exponent therefore decides rounding to one without evaluating a tiny quadratic correction. */
static number_t beta_near_unit_conjugates(const numc_t *a, const numc_t *b, size_t precision, bool *handled)
{
    *handled = false;
    const numr_t *real[] = {numc_component(a, NUMC_REAL), numc_component(b, NUMC_REAL)};
    for (unsigned index = 0; index < 2; ++index)
        if (numr_is_named(real[index]) || !num_eq(numr_borrow_number(real[index]), NUM_ONE))
            return (number_t){0};
    const numf_t *imaginary[] = {numr_ordinary_float_borrow(numc_component(a, NUMC_IMAGINARY)),
                               numr_ordinary_float_borrow(numc_component(b, NUMC_IMAGINARY))};
    numf_view_t view[2];
    if (!imaginary[0] || !imaginary[1] || !numf_borrow(imaginary[0], view) ||
        !numf_borrow(imaginary[1], view + 1) || !view[0].count || view[0].negative == view[1].negative ||
        view[0].count != view[1].count || view[0].scale != view[1].scale ||
        2 * numf_top(imaginary[0]) + 6 > -(__int128)precision ||
        memcmp(view[0].words, view[1].words, view[0].count * sizeof(*view[0].words)))
        return (number_t){0};
    const numf_literal_t literals[] = {{.magnitude = 1}, {0}};
    *handled = true;
    return num_complex_publish(numc_literal_pair(literals, precision));
}

static number_t beta_family(number_t a, number_t b, bool logarithmic, size_t requested_precision)
{
    const number_backend_t *left_backend = num_backend_of(&a), *right_backend = num_backend_of(&b);
    if (!left_backend || !right_backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    bool own_real[] = {left_backend->kind == NUMBER_COMPLEX, right_backend->kind == NUMBER_COMPLEX};
    bool cartesian = own_real[0] || own_real[1];
    size_t precision = number_pair_precision(a, b);
    if (requested_precision) precision = requested_precision;
    if (!logarithmic && left_backend->kind == NUMBER_COMPLEX && right_backend->kind == NUMBER_COMPLEX) {
        bool handled;
        number_t short_value = beta_near_unit_conjugates(num_payload(&a), num_payload(&b), precision, &handled);
        if (handled) return short_value;
    }
    if (logarithmic && left_backend->kind == NUMBER_FLOAT && right_backend->kind == NUMBER_FLOAT &&
        !numf_is_named(num_payload(&a)) && !numf_is_named(num_payload(&b))) {
        numf_view_t views[2];
        if (numf_borrow(num_payload(&a), views) && numf_borrow(num_payload(&b), views + 1) &&
            views[0].count == 1 && views[1].count == 1 && !views[0].negative && !views[1].negative &&
            views[0].words[0] == 1 && views[1].words[0] == 1 && views[0].scale == views[1].scale) {
            if (!views[0].scale)
                return num_float_publish(numf_small(0, precision));
            if (views[0].scale == -1) {
                return num_float_publish(numf_constant_work(NUMF_CONST_LN_PI, precision));
            }
        }
    }
    number_t real[] = {own_real[0] ? num_real_part(a) : a, own_real[1] ? num_real_part(b) : b};
    number_t sum = {0}, result = {0};
    if (!num_is_valid(real[0]) || !num_is_valid(real[1]))
        goto finish;
    bool left_real = num_is_real(a), right_real = num_is_real(b);
    if (logarithmic && left_real && right_real && (num_sign(real[0]) <= 0 || num_sign(real[1]) <= 0)) {
        errno = EDOM;
        goto finish;
    }
    unsigned long indices[] = {left_real ? beta_positive_index(real[0]) : 0,
                                right_real ? beta_positive_index(real[1]) : 0};
    unsigned selected = indices[0] && (!indices[1] || indices[0] <= indices[1]) ? 0 : 1;
    if (logarithmic && indices[0] == 1 && indices[1] == 1) {
        result = num_float_publish(numf_small(0, precision));
        goto finish;
    }
    if (logarithmic && (!left_real || !right_real) && indices[selected] == 1) {
        number_t original = selected ? a : b;
        number_t logarithm = num_complex_publish(numc_elementary(num_payload(&original), NUMF_LOG, precision));
        if (num_is_valid(logarithm)) result = num_neg(logarithm);
        num_destroy(&logarithm);
        goto finish;
    }
    numr_t sources[] = {num_real_borrow(real[0]), num_real_borrow(real[1])};
    bool named = numr_is_named(sources) || numr_is_named(sources + 1);
    if (logarithmic && left_real && right_real && !named &&
        num_eq(real[0], NUM_HALF) && num_eq(real[1], NUM_HALF)) {
        result = num_float_publish(numf_constant_work(NUMF_CONST_LN_PI, precision));
        goto finish;
    }
    if (!logarithmic && indices[selected] && indices[selected] <= 4096) {
        beta_integer_request_t request = {selected ? a : b, indices[selected]};
        if (request.index == 1) {
            number_t widened = {0};
            number_t source = request.source;
            if (!num_is_exact(source) && num_get_effective_prec_bits(source) != precision) {
                widened = num_const_prec(source, precision);
                source = widened;
            }
            if (num_is_valid(source)) result = num_inv(source);
            num_destroy(&widened);
        }
        else if (num_is_exact(request.source))
            result = beta_integer_work(&request, precision);
        else
            result = num_refine_math(&request, precision, beta_integer_work);
        goto finish;
    }
    if (!left_real || !right_real) {
        result = complex_beta_family(a, b, logarithmic, precision, NULL);
        goto finish;
    }
    beta_request_t request = {.sources = {sources[0], sources[1]},
                               .precision = precision, .logarithmic = logarithmic};
    if ((!numr_is_named(request.sources) && numr_sign(request.sources) <= 0 && captured_integer(real[0])) ||
        (!numr_is_named(request.sources + 1) && numr_sign(request.sources + 1) <= 0 && captured_integer(real[1]))) {
        errno = indices[selected] ? EOVERFLOW : EDOM;
        goto finish;
    }
    if (named && beta_named_opposites(real[0], real[1])) {
        result = num_clone(NUM_ZERO);
        goto finish;
    }
    if (!named && (numr_sign(request.sources) < 0 || numr_sign(request.sources + 1) < 0)) {
        sum = beta_exact_sum(real[0], real[1]);
        if (!num_is_valid(sum))
            goto finish;
        if (num_sign(sum) <= 0 && captured_integer(sum)) {
            result = num_clone(NUM_ZERO);
            goto finish;
        }
        request.sources[2] = num_real_borrow(sum);
        request.exact_sum = true;
    }
    result = num_float_publish(numf_workspace_run(real_beta_workspace, &request));
finish:
    if (own_real[0])
        num_destroy(real);
    if (own_real[1])
        num_destroy(real + 1);
    num_destroy(&sum);
    if (cartesian && num_is_valid(result) && num_backend_of(&result)->kind != NUMBER_COMPLEX) {
        number_t complete = num_create_from_parts(result, NUM_ZERO);
        num_destroy(&result);
        result = complete;
    }
    return result;
}

/* Compositional callers request their own guard budget without replacing the original shape arguments. */
number_t num_logbeta_work(number_t a, number_t b, size_t precision, unsigned *proved_zeros)
{
    if (!num_is_valid(a) || !num_is_valid(b) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (!num_is_real(a) || !num_is_real(b))
        return complex_beta_family(a, b, true, precision, proved_zeros);
    number_t result = beta_family(a, b, true, precision);
    if (num_is_valid(result) && proved_zeros) {
        bool own[] = {num_backend_of(&a)->kind == NUMBER_COMPLEX, num_backend_of(&b)->kind == NUMBER_COMPLEX};
        number_t real[] = {own[0] ? num_real_part(a) : a, own[1] ? num_real_part(b) : b};
        int equal = num_is_valid(real[0]) && num_is_valid(real[1]) ? beta_original_equal(real[0], real[1]) : -1;
        if (own[0]) num_destroy(real);
        if (own[1]) num_destroy(real + 1);
        if (equal < 0) { num_destroy(&result); return (number_t){0}; }
        *proved_zeros = 10u | (num_is_zero(result) ? 1u : 0u) | (equal ? 4u : 0u);
    }
    return result;
}

/* Share real Gamma work, resolving integer continuations and exact denominator poles first. */
number_t num_beta(const number_t a, const number_t b)
{
    return beta_family(a, b, false, 0);
}

/* Round the combined logarithmic work without an intermediate Beta owner or exponential. */
number_t num_logbeta(const number_t a, const number_t b)
{
    return beta_family(a, b, true, 0);
}
