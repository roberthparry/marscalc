/**
 * @file number_sequences.c
 * @brief Exact factorials, Fibonacci numbers and generalised binomial coefficients.
 *
 * Factorials use balanced products with bounded native batches. Fibonacci uses
 * logarithmically many doubling steps. Partition counts are implemented in number_partition.c.
 * Rational binomial upper arguments use integer coefficient products and one final fraction reduction.
 * Real and complex upper arguments share a balanced falling product and guarded source recapture;
 * non-integral and large lower arguments share the analytic Beta continuation.
 */
#include <errno.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_SEQUENCES_INTERNAL_ACCESS
#include "numz_sequences.h"
#define MARS_NUMZ_PRODUCTS_INTERNAL_ACCESS
#include "numz_products.h"
#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"

#if !defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
/* Form balanced exact products rather than growing one accumulator for every factor. */
number_t num_factorial(unsigned long n)
{
    return numz_factorial_owned(n);
}

/* Select the exact two-square integer sequence implementation without exposing its workspace. */
number_t num_fibonacci(unsigned long n)
{
    return numz_fibonacci(n);
}
#endif

static number_t binomial_short_coefficients(number_t a, number_t b, unsigned long terms, bool *matched)
{
    number_integer_view_t numerator, denominator;
    *matched = terms <= 32 && num_integer_borrow_pair(&a, &b, &numerator, &denominator) &&
               numerator.count <= 1 && denominator.count == 1 &&
               (!numerator.count || numerator.words[0] <= UINT32_MAX) && denominator.words[0] <= UINT32_MAX;
    if (!*matched)
        return (number_t){0};
    uint64_t factors[32], n[32], d[32];
    size_t scratch_count = numz_binomial_storage_words(1, 32);
    uint64_t scratch[scratch_count];
    int64_t factor = numerator.count ? (int64_t)numerator.words[0] : 0;
    if (numerator.negative)
        factor = -factor;
    bool negative = false;
    for (size_t i = 0; i < terms; ++i) {
        if (!factor)
            return num_new();
        negative ^= factor < 0;
        factors[i] = factor < 0 ? (uint64_t)-factor : (uint64_t)factor;
        factor -= (int64_t)denominator.words[0];
    }
    size_t nc = numz_factor_product_words(n, factors, terms, scratch);
    for (size_t i = 0; i < terms; ++i)
        factors[i] = denominator.words[0] * (i + 1);
    size_t dc = numz_factor_product_words(d, factors, terms, scratch);
    number_t top = num_integer_from_words(n, nc, negative);
    number_t bottom = num_is_valid(top) ? num_integer_from_words(d, dc, false) : (number_t){0};
    number_t result = num_is_valid(top) && num_is_valid(bottom) ? num_div(top, bottom) : (number_t){0};
    num_destroy(&bottom);
    num_destroy(&top);
    return result;
}

static number_t binomial_rational(number_t n, number_t k)
{
    if (num_sign(k) < 0)
        return num_new();
    if (num_is_zero(k))
        return num_create_from_long(1);
    if (num_is_one(k))
        return num_clone(n);
    unsigned long terms;
    if (!num_to_ulong(k, &terms)) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    number_t a = {0}, b = {0}, power = {0}, factorial = {0}, denominator = {0};
    number_t numerator = {0}, factor = {0}, result = {0};
    if (!number_real_fraction_parts(n, &a, &b))
        goto finish;
    bool matched;
    result = binomial_short_coefficients(a, b, terms, &matched);
    if (matched)
        goto finish;
    /* Prove/allocate the denominator bound before any potentially long product loop. */
    power = num_pow(b, k);
    if (!num_is_valid(power))
        goto finish;
    factorial = num_factorial(terms);
    if (!num_is_valid(factorial))
        goto finish;
    denominator = num_mul(power, factorial);
    if (!num_is_valid(denominator))
        goto finish;
    numerator = num_clone(a);
    factor = num_clone(a);
    if (!num_is_valid(numerator) || !num_is_valid(factor))
        goto finish;
    /* C(a/b,k) = a(a-b)...(a-(k-1)b) / (b^k k!); reduce once at publication. */
    for (unsigned long i = 1; i < terms; ++i) {
        if (!num_integer_take(&factor, num_sub(factor, b)) ||
            !num_integer_take(&numerator, num_mul(numerator, factor)))
            goto finish;
    }
    result = num_div(numerator, denominator);
finish:
    num_destroy(&a);
    num_destroy(&b);
    num_destroy(&power);
    num_destroy(&factorial);
    num_destroy(&denominator);
    num_destroy(&numerator);
    num_destroy(&factor);
    return result;
}

static number_t falling_product(number_t n, unsigned long start, unsigned long count)
{
    if (count == 1)
        return num_add_long(n, -(long)start);
    unsigned long half = count / 2;
    number_t left = falling_product(n, start, half);
    number_t right = num_is_valid(left) ? falling_product(n, start + half, count - half) : (number_t){0};
    number_t result = num_is_valid(left) && num_is_valid(right) ? num_mul(left, right) : (number_t){0};
    num_destroy(&left);
    num_destroy(&right);
    return result;
}

static number_t binomial_product(unsigned long count, number_t n)
{
    number_t numerator = falling_product(n, 0, count);
    number_t denominator = num_is_valid(numerator) ? num_factorial(count) : (number_t){0};
    number_t result = num_is_valid(denominator) ? num_div(numerator, denominator) : (number_t){0};
    num_destroy(&numerator);
    num_destroy(&denominator);
    return result;
}

typedef struct {
    number_t source, denominator;
    unsigned long count;
    size_t working;
} binomial_request_t;

static numf_t *falling_real(const numf_t *n, unsigned long start, unsigned long count, size_t precision)
{
    if (count == 1)
        return numf_with_long(n, -(long)start, NUMF_ADD, precision);
    unsigned long half = count / 2;
    numf_t *left = falling_real(n, start, half, precision);
    numf_t *right = left ? falling_real(n, start + half, count - half, precision) : NULL;
    numf_t *result = right ? numf_binary(left, right, NUMF_MULTIPLY, precision) : NULL;
    numf_free(left);
    numf_free(right);
    return result;
}

static void *binomial_real_workspace(void *context)
{
    const binomial_request_t *request = context;
    numr_t real = num_real_borrow(request->source);
    numf_t *owned = NULL;
    const numf_t *input = numr_float_operand(&real, request->working, &owned);
    numf_t *product = input ? falling_real(input, 0, request->count, request->working) : NULL;
    numf_t *result = product ? numf_binary_fraction(product, NUM_ONE, request->denominator,
                                                   NUMF_MULTIPLY, false, request->working) : NULL;
    numf_free(owned);
    numf_free(product);
    if (result && !numf_escape(&result)) {
        numf_free(result);
        result = NULL;
    }
    return result;
}

static number_t binomial_work(const void *context, size_t precision)
{
    const binomial_request_t *request = context;
    if (num_backend_of(&request->source)->kind == NUMBER_FLOAT) {
        binomial_request_t work = *request;
        work.working = precision;
        return num_float_publish(numf_workspace_run(binomial_real_workspace, &work));
    }
    number_t input = num_const_prec(request->source, precision);
    number_t numerator = num_is_valid(input) ? falling_product(input, 0, request->count) : (number_t){0};
    number_t result = num_is_valid(numerator) ? num_div(numerator, request->denominator) : (number_t){0};
    num_destroy(&input);
    num_destroy(&numerator);
    return result;
}

typedef struct _binomial_continuation_t {
    number_t upper, lower;
} binomial_continuation_t;

/* Binomial(n,k)=1/((n+1)*Beta(n-k+1,k+1)) shares the signed, scaled Gamma composition. */
static number_t binomial_continuation_work(const void *context, size_t precision)
{
    const binomial_continuation_t *source = context;
    NUM_SCOPE(scope);
    number_t n = num_is_real(source->upper) ? num_as_inexact_real_prec(source->upper, precision) :
                                             num_as_complex_prec(source->upper, precision);
    number_t k = num_is_real(source->lower) ? num_as_inexact_real_prec(source->lower, precision) :
                                             num_as_complex_prec(source->lower, precision);
    number_t beta = num_beta(num_add_long(num_sub(n, k), 1), num_add_long(k, 1));
    number_t result = num_inv(num_mul(num_add_long(n, 1), beta));
    return number_scope_result(&scope, result);
}

static number_t binomial_continuation(number_t n, number_t k)
{
    if (!num_is_finite(n) || !num_is_finite(k)) { errno = EDOM; return (number_t){0}; }
    /* A non-integral lower argument cannot cancel an upper Gamma pole. */
    if (num_is_real(n) && num_is_integer(n) && num_sign(n) < 0) {
        errno = EDOM;
        return (number_t){0};
    }
    size_t precision = number_pair_precision(n, k);
    if (num_is_exact(n) && num_is_exact(k)) {
        number_t difference = num_sub(n, k);
        if (!num_is_valid(difference)) return difference;
        bool denominator_pole = num_is_real(difference) && num_is_integer(difference) && num_sign(difference) < 0;
        num_destroy(&difference);
        if (denominator_pole)
            return num_backend_of(&n)->kind == NUMBER_COMPLEX || num_backend_of(&k)->kind == NUMBER_COMPLEX ?
                   num_as_complex_prec(NUM_ZERO, precision) : num_clone(NUM_ZERO);
    }
    binomial_continuation_t source = {n, k};
    return num_refine_math_guarded(&source, precision, 96, binomial_continuation_work);
}

static number_t binomial_numerical(number_t n, number_t k)
{
    if (num_sign(k) < 0)
        return num_clone(NUM_ZERO);
    if (num_is_zero(k))
        return num_clone(NUM_ONE);
    if (num_is_one(k))
        return num_clone(n);
    binomial_request_t request = {.source = n};
    if (!num_to_ulong(k, &request.count) || request.count > 4096)
        return binomial_continuation(n, k);
    if (num_is_exact(n))
        return binomial_product(request.count, n);
    size_t precision = num_get_effective_prec_bits(n);
    bool handled;
    number_t result = num_exact_mixed_polynomial(n, request.count, binomial_product, precision, &handled);
    if (handled)
        return result;
    request.denominator = num_factorial(request.count);
    if (num_is_valid(request.denominator))
        result = num_refine_math(&request, precision, binomial_work);
    num_destroy(&request.denominator);
    return result;
}

/* Stored dyadics such as 3.0 are integral indices; rounded named constants never become indices. */
static number_t binomial_index(number_t k)
{
    return num_integer_capture(k);
}

/* Share the family dispatch while retaining the specialised integer product kernel unchanged. */
number_t num_binomial(const number_t n, const number_t k)
{
    static number_t (*const methods[NUMBER_KIND_COUNT])(number_t, number_t) = {
        [NUMBER_INTEGER]  = numz_binomial_owned,
        [NUMBER_U16]      = numz_binomial_owned,
        [NUMBER_I16]      = numz_binomial_owned,
        [NUMBER_U32]      = numz_binomial_owned,
        [NUMBER_I32]      = numz_binomial_owned,
        [NUMBER_U64]      = numz_binomial_owned,
        [NUMBER_I64]      = numz_binomial_owned,
        [NUMBER_U128]     = numz_binomial_owned,
        [NUMBER_I128]     = numz_binomial_owned,
        [NUMBER_RATIONAL] = binomial_rational,
        [NUMBER_FLOAT]    = binomial_numerical,
        [NUMBER_COMPLEX]  = binomial_numerical,
    };
    const number_backend_t *backend = num_backend_of(&n);
    if (!backend || !num_is_valid(k)) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (num_integer_storage(k))
        return methods[backend->kind](n, k);
    number_t index = binomial_index(k);
    number_t result = num_is_valid(index) ? methods[backend->kind](n, index) : binomial_continuation(n, k);
    num_destroy(&index);
    return result;
}

/* Adjacent values share native prefixes and every multiword square in the concrete integer implementation. */
int num_fibonacci_pair(unsigned long n, number_t *current, number_t *previous)
{
    return numz_fibonacci_pair(n, current, previous);
}

/* Lucas values share the native prefixes and borrowed doubling frames of Fibonacci. */
int num_lucas_pair(unsigned long n, number_t *current, number_t *previous)
{
    if (!previous) {
        errno = EINVAL;
        return -1;
    }
    return numz_lucas_values(n, current, previous);
}

#if !defined(MARS_NUMBER_OWNED_ENTRY_NATIVE)
/* Construct just L(n), without an owning predecessor or intermediate arithmetic values. */
number_t num_lucas(unsigned long n)
{
    return numz_lucas(n);
}
#endif

/* Only recursive products require the full checked scratch-storage policy. */
static __attribute__((noinline)) number_t large_packed_product(const uint64_t *factors, size_t count)
{
    size_t work = numz_binomial_storage_words(1, count);
    if (work == SIZE_MAX || count > SIZE_MAX / sizeof(uint64_t) - work) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    uint64_t small[512], *storage = count + work <= 512 ? small : malloc((count + work) * sizeof(*storage));
    if (!storage)
        return (number_t){0};
    size_t used = numz_factor_product_words(storage, factors, count, storage + count);
    number_t result = num_integer_from_words(storage, used, false);
    if (storage != small)
        free(storage);
    return result;
}

/* The leaf kernel needs no workspace for up to three packed factors. */
static number_t packed_product(const uint64_t *factors, size_t count)
{
    if (count > 3)
        return large_packed_product(factors, count);
    uint64_t words[3];
    size_t used = numz_factor_product_words(words, factors, count, NULL);
    return num_integer_from_words(words, used, false);
}

/* Pack consecutive native factors once; the shared word tree owns no intermediate numbers. */
number_t num_multifactorial(unsigned long n, unsigned long step)
{
    if (!step) {
        errno = EDOM;
        return (number_t){0};
    }
    if (!n)
        return num_create_from_long(1);
    if (step == 2 && !(n & 1))
        return numz_even_double_factorial_owned(n);
    unsigned long terms = (n - 1) / step + 1;
    if (terms > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    uint64_t small[128], *factors = terms <= 128 ? small : malloc(terms * sizeof(*factors));
    if (!factors)
        return (number_t){0};
    uint64_t batch = 1;
    size_t count = 0;
    for (unsigned long factor = (n - 1) % step + 1;; factor += step) {
        uint64_t next;
        if (__builtin_mul_overflow(batch, factor, &next)) {
            factors[count++] = batch;
            batch = factor;
        } else {
            batch = next;
        }
        if (factor == n)
            break;
    }
    factors[count++] = batch;
    number_t result = packed_product(factors, count);
    if (factors != small)
        free(factors);
    return result;
}

static number_t prime_product(const uint64_t *sieve, unsigned long n, size_t slots)
{
    size_t capacity = 128;
    if (n > 1024) {
        unsigned width = 64 - (unsigned)__builtin_clzl(n);
        capacity = 1 + (n / 2) / (64 / width);
    }
    if (capacity > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    uint64_t small[128], *factors = capacity <= 128 ? small : malloc(capacity * sizeof(*factors));
    if (!factors)
        return (number_t){0};
    uint64_t batch = 2;
    uint64_t limit = UINT64_MAX / n;
    size_t count = 0;
    size_t blocks = (slots - 1) / 64 + 1;
    for (size_t block = 0; block < blocks; ++block) {
        uint64_t candidates = ~sieve[block];
        if (block + 1 == blocks && slots % 64)
            candidates &= UINT64_MAX >> (64 - slots % 64);
        while (candidates) {
            unsigned bit = (unsigned)__builtin_ctzll(candidates);
            unsigned long prime = (unsigned long)(block * 128 + 2 * bit + 1);
            if (batch > limit) {
                factors[count++] = batch;
                batch = prime;
            } else {
                batch *= prime;
            }
            candidates &= candidates - 1;
        }
    }
    factors[count++] = batch;
    number_t result = packed_product(factors, count);
    if (factors != small)
        free(factors);
    return result;
}

/* Composite bits for odd values 1..1023, independently enumerated by trial division.
 * This bounded bootstrap seeds the same sieve for all inputs; larger spans are marked below. */
static const uint64_t prime_sieve_seed[8] = {
    UINT64_C(0x7e92ed659b4b3491),
    UINT64_C(0xde697df279b5b3cd),
    UINT64_C(0x5b769edfa5fbcb36),
    UINT64_C(0xb5d77d2ed679eebb),
    UINT64_C(0xf7cb66decdbdbfcf),
    UINT64_C(0xeb75b77bbddaf9b4),
    UINT64_C(0xf4bf4bf793cfbdfa),
    UINT64_C(0x9afb76d7edaef75f)
};

/* Sieve odd candidates once, pack native products, then multiply through a balanced tree. */
number_t num_primorial(unsigned long n)
{
    if (n < 2)
        return num_create_from_long(1);
    size_t slots = (size_t)(n / 2 + (n & 1)), blocks = (slots - 1) / 64 + 1;
    if (blocks > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t bytes = blocks * sizeof(uint64_t);
    uint64_t small[16], *sieve = blocks <= 16 ? small : malloc(bytes);
    if (!sieve)
        return (number_t){0};
    size_t seed = blocks < 8 ? blocks : 8;
    memcpy(sieve, prime_sieve_seed, seed * sizeof(*sieve));
    memset(sieve + seed, 0, (blocks - seed) * sizeof(*sieve));
    unsigned long last = blocks <= 8 ? 0 : (unsigned long)numz_isqrt_word(n);
    for (unsigned long p = 3; p <= last; p += 2) {
        if (sieve[(p / 2) / 64] & (UINT64_C(1) << ((p / 2) % 64)))
            continue;
        unsigned long step = 2 * p;
        unsigned long first = p * p;
        if (first < 1024) {
            first = 1024 + (p - 1024 % p) % p;
            if (!(first & 1))
                first += p;
        }
        if (first > n)
            continue;
        for (unsigned long multiple = first;; multiple += step) {
            sieve[(multiple / 2) / 64] |= UINT64_C(1) << ((multiple / 2) % 64);
            if (n - multiple < step)
                break;
        }
    }
    number_t result = prime_product(sieve, n, slots);
    if (sieve != small)
        free(sieve);
    return result;
}
