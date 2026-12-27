/**
 * @file numf_pi.c
 * @brief Owned exact rational pi factors, immutable numerical generations and angle identities.
 *
 * Only exact arithmetic with proven pi sources creates these recipes. Ordinary nearby floating values
 * remain ordinary. Each recipe owns copied coefficient words and releases all of its cache generations;
 * arbitrary angles never enter a permanent global dictionary. Ordinary Numf owners keep their layout,
 * allocation and arithmetic paths. Materialisation encloses the guarded pi cache and the exact rational
 * multiplication before accepting nearest-even rounding.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMF_STORAGE_INTERNAL_ACCESS
#include "numf_storage.h"

_Static_assert(NUMF_PI_RECIPE < UINT8_MAX, "Pi recipes need an independent finite identity");

/** @brief One immutable point generation; previous generations remain valid for existing borrowers. */
typedef struct _pi_generation_t {
    numf_t *point; /**< Independent persistent ordinary point. */
    struct _pi_generation_t *previous; /**< Earlier generation belonging to the same recipe. */
} pi_generation_t;

static pthread_mutex_t publication_mutex = PTHREAD_MUTEX_INITIALIZER;

/* Catalogue indices provide exact coefficients and allocation-free periodic identity inspection. */
static const struct { signed char numerator; unsigned char denominator, cycle; } pi_factors[NUMF_CONST_COUNT] = {
    [NUMF_CONST_PI]       = { 1, 1, 12},
    [NUMF_CONST_2PI]      = { 2, 1,  0},
    [NUMF_CONST_PI_2]     = { 1, 2,  6},
    [NUMF_CONST_NEG_PI_2] = {-1, 2, 18},
    [NUMF_CONST_PI_4]     = { 1, 4,  3},
    [NUMF_CONST_3PI_4]    = { 3, 4,  9},
    [NUMF_CONST_PI_6]     = { 1, 6,  2},
    [NUMF_CONST_PI_3]     = { 1, 3,  4},
};

/* Classification is safe for short inline sources because the owning module inspects their prefix first. */
static bool catalogue_factor(const numf_t *value, numf_constant_t *constant)
{
    return numf_constant_identity(value, constant) && pi_factors[*constant].denominator;
}

/* Only exact recipe metadata can establish an angle; decimal resemblance is deliberately irrelevant. */
int numf_pi_factor(const numf_t *value, number_t *factor)
{
    if (!factor) { errno = EINVAL; return -1; }
    numf_constant_t constant;
    if (catalogue_factor(value, &constant)) {
        *factor = num_create_from_frac(pi_factors[constant].numerator, pi_factors[constant].denominator);
        return num_is_valid(*factor) ? 1 : -1;
    }
    if (!numf_is_pi_recipe(value)) return 0;
    size_t nc = value->digits[0], dc = value->digits[1];
    number_t n = num_integer_from_words(value->digits + 3, nc, value->negative);
    number_t d = num_integer_from_words(value->digits + 3 + nc, dc, false);
    number_t result = num_is_valid(n) && num_is_valid(d) ? num_div(n, d) : (number_t){0};
    num_destroy(&n); num_destroy(&d);
    if (!num_is_valid(result)) return -1;
    *factor = result;
    return 1;
}

/* The recipe carries its reduced twelfth-turn class even when its coefficient has many integer words. */
bool numf_pi_cycle(const numf_t *value, unsigned *cycle)
{
    if (!cycle) return false;
    numf_constant_t constant;
    if (catalogue_factor(value, &constant)) {
        *cycle = pi_factors[constant].cycle;
        return true;
    }
    if (!numf_is_pi_recipe(value) || !value->short_bits) return false;
    *cycle = value->short_bits - 1u;
    return true;
}

/* Catalogue aliases use a dense small-integer key; an arbitrary coefficient never triggers a scan. */
static unsigned canonical_factor(number_t numerator, number_t denominator)
{
    static const unsigned char identities[5][7] = {
        [0] = {[2] = NUMF_CONST_NEG_PI_2 + 1},
        [2] = {[1] = NUMF_CONST_PI + 1, [2] = NUMF_CONST_PI_2 + 1, [3] = NUMF_CONST_PI_3 + 1,
               [4] = NUMF_CONST_PI_4 + 1, [6] = NUMF_CONST_PI_6 + 1},
        [3] = {[1] = NUMF_CONST_2PI + 1},
        [4] = {[4] = NUMF_CONST_3PI_4 + 1},
    };
    if (num_bit_length(numerator) > 2 || num_bit_length(denominator) > 3) return 0;
    long n = 0, d = 0;
    if (!num_to_long(numerator, &n) || !num_to_long(denominator, &d)) return 0;
    return n >= -1 && n <= 3 && d >= 1 && d <= 6 ? identities[n + 1][d] : 0;
}

/* Recipes always have persistent ownership, even during a numerical workspace's temporary frame. */
numf_t *numf_from_pi_factor(number_t factor, size_t precision)
{
    if (!num_is_exact(factor) || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    number_t n = {0}, d = {0};
    if (!num_get_fraction_parts(factor, &n, &d)) return NULL;
    numf_t *result = NULL;
    if (num_is_zero(n)) {
        uint64_t zero = 0;
        result = numf_from_words(&zero, 0, 0, false, precision);
        goto finish;
    }
    unsigned identity = canonical_factor(n, d);
    if (identity) {
        result = numf_constant_work((numf_constant_t)(identity - 1), precision);
        goto finish;
    }
    number_integer_view_t nv, dv;
    if (!num_integer_borrow(&n, &nv) || !num_integer_borrow(&d, &dv)) goto finish;
    if (nv.count > SIZE_MAX - dv.count - 3 ||
        nv.count + dv.count + 3 > (SIZE_MAX - sizeof(numf_t)) / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        goto finish;
    }
    size_t count = nv.count + dv.count + 3;
    result = malloc(sizeof(*result) + count * sizeof(uint64_t));
    if (!result) goto finish;
    *result = (numf_t){.precision = precision, .count = count, .negative = nv.negative,
        .storage = NUMF_NAMED, .constant_id = NUMF_PI_RECIPE, .lifetime = NUMF_PERSISTENT};
    result->digits[0] = nv.count;
    result->digits[1] = dv.count;
    result->digits[2] = 0;
    memcpy(result->digits + 3, nv.words, nv.count * sizeof(uint64_t));
    memcpy(result->digits + 3 + nv.count, dv.words, dv.count * sizeof(uint64_t));
    if (num_bit_length(d) <= 4) {
        long divisor = 0;
        if (!num_to_long(d, &divisor)) divisor = 0;
        if (divisor > 0 && !(12 % divisor)) {
            number_t modulus = num_create_from_long(24), reduced = num_mod(n, modulus);
            if (!num_is_valid(reduced)) {
                free(result); result = NULL;
            } else {
                long cycle = 0;
                if (!num_to_long(reduced, &cycle)) {
                    num_destroy(&modulus); num_destroy(&reduced);
                    free(result); result = NULL;
                    goto finish;
                }
                cycle = cycle * (12 / divisor) % 24;
                result->short_bits = (unsigned char)((cycle + 24) % 24 + 1);
            }
            num_destroy(&modulus); num_destroy(&reduced);
        }
    }
finish:
    num_destroy(&n); num_destroy(&d);
    return result;
}

/* Copy immutable coefficients only; cache fields may be published by concurrent readers. */
numf_t *numf_pi_clone(const numf_t *value, size_t precision)
{
    if (!num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    numf_t *copy = malloc(sizeof(*copy) + value->count * sizeof(uint64_t));
    if (!copy) return NULL;
    *copy = (numf_t){.precision = precision, .count = value->count, .negative = value->negative,
        .storage = NUMF_NAMED, .short_bits = value->short_bits, .constant_id = NUMF_PI_RECIPE,
        .lifetime = NUMF_PERSISTENT};
    copy->digits[0] = value->digits[0];
    copy->digits[1] = value->digits[1];
    copy->digits[2] = 0;
    memcpy(copy->digits + 3, value->digits + 3, (value->count - 3) * sizeof(uint64_t));
    return copy;
}

/* The pi cache has64 guard bits. Capturing an ordinary working centre adds at most one relative ulp;
 * exact rational multiplication adds at most another. A32-ulp radius covers both and cache rounding,
 * including canonical significands whose last retained bit is far above the nominal precision ulp. */
static numf_t *rounded_factor(const numf_t *value, size_t precision)
{
    size_t extra = 64;
    number_t n = num_integer_from_words(value->digits + 3, value->digits[0], value->negative);
    number_t d = num_integer_from_words(value->digits + 3 + value->digits[0], value->digits[1], false);
    numf_t *result = NULL;
    while (num_is_valid(n) && num_is_valid(d)) {
        if (extra > SIZE_MAX - precision || !num_precision_valid(precision + extra)) {
            errno = EOVERFLOW;
            break;
        }
        size_t work = precision + extra;
        const numf_t *pi = numf_constant_borrow(NUMF_CONST_PI, work > 64 ? work - 64 : 1);
        numf_view_t view;
        numf_t *centre = pi && numf_borrow(pi, &view) ?
            numf_from_words(view.words, view.count, view.scale, view.negative, work) : NULL;
        numf_t *point = centre ? numf_binary_fraction(centre, n, d, NUMF_MULTIPLY, false, work) : NULL;
        int status = point ? numf_round_relative(point, 5, precision, &result) : -1;
        numf_free(centre); numf_free(point);
        if (status || extra > SIZE_MAX / 2) break;
        extra *= 2;
    }
    num_destroy(&n); num_destroy(&d);
    if (result && !numf_escape(&result)) { numf_free(result); result = NULL; }
    return result;
}

/* Readers keep borrowed points until their recipe dies; publication never invalidates earlier generations. */
const numf_t *numf_pi_borrow(const numf_t *value, size_t precision)
{
    numf_t *owner = (numf_t *)value;
    bool snapshot = precision <= value->precision;
    numf_t *fixed = (numf_t *)(uintptr_t)__atomic_load_n(value->digits + 2, __ATOMIC_ACQUIRE);
    if (snapshot && fixed) return fixed;
    pi_generation_t *head = (pi_generation_t *)(uintptr_t)__atomic_load_n(&value->scale, __ATOMIC_ACQUIRE);
    if (!snapshot && head && numf_precision(head->point) >= precision) return head->point;
    size_t target = snapshot ? value->precision : precision;
    if (!snapshot && target <= SIZE_MAX - 64 && num_precision_valid(target + 64)) target += 64;
    numf_t *point = rounded_factor(value, target);
    pi_generation_t *generation = point ? malloc(sizeof(*generation)) : NULL;
    if (!generation) { numf_free(point); return NULL; }
    pthread_mutex_lock(&publication_mutex);
    fixed = (numf_t *)(uintptr_t)__atomic_load_n(owner->digits + 2, __ATOMIC_RELAXED);
    head = (pi_generation_t *)(uintptr_t)__atomic_load_n(&owner->scale, __ATOMIC_RELAXED);
    const numf_t *retained = snapshot ? fixed : head && numf_precision(head->point) >= precision ? head->point : NULL;
    if (!retained) {
        *generation = (pi_generation_t){point, head};
        __atomic_store_n(&owner->scale, (int64_t)(uintptr_t)generation, __ATOMIC_RELEASE);
        if (snapshot) __atomic_store_n(owner->digits + 2, (uint64_t)(uintptr_t)point, __ATOMIC_RELEASE);
        retained = point;
        generation = NULL;
    }
    pthread_mutex_unlock(&publication_mutex);
    if (generation) { numf_free(point); free(generation); }
    return retained;
}

/* Component-aware destructors also call this for recipes embedded in a complex parent. */
void numf_pi_clear(numf_t *value)
{
    pi_generation_t *generation = (pi_generation_t *)(uintptr_t)value->scale;
    value->scale = 0;
    value->digits[2] = 0;
    while (generation) {
        pi_generation_t *previous = generation->previous;
        numf_free(generation->point);
        free(generation);
        generation = previous;
    }
}

/* Decimal enclosures reuse catalogue guard bits and owned recipe generations through one interface. */
const numf_t *numf_named_guarded_borrow(const numf_t *value, size_t minimum)
{
    if (numf_is_pi_recipe(value)) return numf_pi_borrow(value, minimum);
    numf_constant_t constant;
    if (!numf_constant_identity(value, &constant)) { errno = EINVAL; return NULL; }
    return numf_constant_borrow(constant, minimum > 64 ? minimum - 64 : 1);
}

/* Ordinary dyadics supply exact rational coefficients without interpreting a nearby named source as rational. */
static number_t dyadic_factor(const numf_t *value)
{
    numf_view_t view;
    if (numf_is_named(value) || numf_classification(value) != NUMF_CLASS_FINITE ||
        !numf_borrow(value, &view) || view.count > 2 || view.scale < -4096 || view.scale > 4096)
        return (number_t){0};
    number_t n = num_integer_from_words(view.words, view.count, view.negative), d = num_clone(NUM_ONE);
    number_t shifted = {0}, result = {0};
    if (view.count && view.scale) {
        shifted = number_shl_floor(view.scale > 0 ? n : d, (long)(view.scale > 0 ? view.scale : -view.scale));
        if (!num_is_valid(shifted)) goto finish;
        number_t *changed = view.scale > 0 ? &n : &d;
        num_destroy(changed);
        *changed = shifted;
        shifted = (number_t){0};
    }
    if (num_is_valid(n) && num_is_valid(d)) result = num_div(n, d);
finish:
    num_destroy(&n); num_destroy(&d); num_destroy(&shifted);
    return result;
}

/* Exact linear combinations, stored dyadic factors and cancelled quotients retain angle provenance. */
int numf_pi_binary_factor(const numf_t *left, const numf_t *right, numf_operation_t operation,
                          number_t *factor, bool *angular)
{
    NUM_SCOPE(scope);
    number_t a = {0}, b = {0};
    int first = numf_pi_factor(left, &a), second = numf_pi_factor(right, &b);
    if (first < 0 || second < 0) return -1;
    bool both = first && second;
    if (both && operation == NUMF_MULTIPLY) return 0;
    if (!both) {
        if (operation != NUMF_MULTIPLY && (operation != NUMF_DIVIDE || !first)) return 0;
        if (!first && !second) return 0;
        number_t scalar = dyadic_factor(first ? right : left);
        if (!num_is_valid(scalar) || (operation == NUMF_DIVIDE && num_is_zero(scalar))) return 0;
        if (first) b = scalar;
        else a = scalar;
    }
    static number_t (*const operations[NUMF_OPERATION_COUNT])(number_t, number_t) = {
        [NUMF_ADD] = num_add,
        [NUMF_SUBTRACT] = num_sub,
        [NUMF_MULTIPLY] = num_mul,
        [NUMF_DIVIDE] = num_div,
    };
    number_t result = operations[operation](a, b);
    if (!num_is_valid(result)) return -1;
    *factor = number_scope_result(&scope, result);
    *angular = !both || operation != NUMF_DIVIDE;
    return 1;
}

/* Mixed exact arithmetic preserves provenance only while its algebra remains linear in pi. */
int numf_pi_mixed(const numf_t *floating, number_t numerator, number_t denominator,
                  numf_operation_t operation, bool reversed, size_t precision, numf_t **result)
{
    if (operation != NUMF_MULTIPLY && (operation != NUMF_DIVIDE || reversed)) return 0;
    NUM_SCOPE(scope);
    number_t factor = {0};
    int status = numf_pi_factor(floating, &factor);
    if (status <= 0) return status;
    number_t scalar = num_div(numerator, denominator);
    number_t changed = !num_is_valid(scalar) ? (number_t){0} : operation == NUMF_MULTIPLY ?
        num_mul(factor, scalar) : num_div(factor, scalar);
    *result = num_is_valid(changed) ? numf_from_pi_factor(changed, precision) : NULL;
    return *result ? 1 : -1;
}

/* Sign-pair aliases use direct catalogue indexing; arbitrary pi factors keep their exact coefficient. */
int numf_pi_scaled(const numf_t *value, int64_t shift, bool negate, size_t precision, numf_t **result)
{
    static const unsigned char opposites[NUMF_CONST_COUNT] = {
        [NUMF_CONST_INV_E] = NUMF_CONST_NEG_INV_E + 1,
        [NUMF_CONST_NEG_INV_E] = NUMF_CONST_INV_E + 1,
        [NUMF_CONST_2_SQRTPI] = NUMF_CONST_NEG_TWO_OVER_SQRT_PI + 1,
        [NUMF_CONST_NEG_TWO_OVER_SQRT_PI] = NUMF_CONST_2_SQRTPI + 1,
        [NUMF_CONST_LOG_SQRT_2PI] = NUMF_CONST_NEG_LOG_SQRT_2PI + 1,
        [NUMF_CONST_NEG_LOG_SQRT_2PI] = NUMF_CONST_LOG_SQRT_2PI + 1,
    };
    numf_constant_t constant;
    if (!shift && negate && numf_constant_identity(value, &constant) && opposites[constant]) {
        *result = numf_constant_work((numf_constant_t)(opposites[constant] - 1), precision);
        return *result ? 1 : -1;
    }
    NUM_SCOPE(scope);
    number_t factor = {0}, n = {0}, d = {0};
    int status = numf_pi_factor(value, &factor);
    if (status <= 0) return status;
    if (!num_get_fraction_parts(factor, &n, &d)) return -1;
    uint64_t distance = shift < 0 ? 0 - (uint64_t)shift : (uint64_t)shift;
    if (distance > LONG_MAX) { errno = EOVERFLOW; return -1; }
    number_t changed_n = shift > 0 ? number_shl_floor(n, (long)distance) : num_clone(n);
    number_t changed_d = shift < 0 ? number_shl_floor(d, (long)distance) : num_clone(d);
    if (negate && num_is_valid(changed_n)) changed_n = num_neg(changed_n);
    number_t changed = num_is_valid(changed_n) && num_is_valid(changed_d) ?
        num_div(changed_n, changed_d) : (number_t){0};
    *result = num_is_valid(changed) ? numf_from_pi_factor(changed, precision) : NULL;
    return *result ? 1 : -1;
}
