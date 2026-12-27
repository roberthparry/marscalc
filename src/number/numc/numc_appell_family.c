/**
 * @file numc_appell_family.c
 * @brief Four-state native Appell F2, F3 and F4 work with independent defining-series tails.
 *
 * Result digits remain in native Numf coordinates. Positive extended-exponent host values supply
 * arithmetic radii only; unsupported host exponent ranges decline instead of clipping bounds.
 * Original sources regenerate at every guarded attempt. A separate positive defining-series
 * majorant bounds the omitted total degrees before final public component rounding.
 */
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_APPELL_INTERNAL_ACCESS
#include "number_appell.h"
#define MARS_NUMC_ZETA_INTERNAL_ACCESS
#include "numc_zeta.h"
#define MARS_NUMC_APPELL_GRID_INTERNAL_ACCESS
#include "numc_appell_grid.h"

typedef struct {
    numc_zeta_pair_t value;
    long double error;
} enclosure_t;

typedef struct {
    enclosure_t a, c, b, d, x, y, omega;
    const enclosure_t *sources;
    size_t working;
    bool fourth;
} recurrence_t;

static long double positive_sum(long double a, long double b)
{
    if (!a) return b;
    if (!b) return a;
    return (a + b) * (1 + 0x1p-60L);
}

static long double positive_product(long double a, long double b)
{
    if (!a || !b) return 0;
    long double result = a * b;
    return result ? result * (1 + 0x1p-60L) : LDBL_TRUE_MIN;
}

static long double positive_quotient(long double a, long double b)
{
    if (!a) return 0;
    long double result = a / b;
    return result ? result * (1 + 0x1p-60L) : LDBL_TRUE_MIN;
}

static long double power_bound(__int128 exponent)
{
    if (exponent >= LDBL_MAX_EXP) return INFINITY;
    if (exponent < LDBL_MIN_EXP - LDBL_MANT_DIG) return LDBL_TRUE_MIN;
    return ldexpl(1, (int)exponent);
}

static long double source_coordinate_bound(const numf_t *value);

static long double norm_bound(const numc_zeta_pair_t *value)
{
    return positive_sum(source_coordinate_bound(value->part[0]), source_coordinate_bound(value->part[1]));
}

/* Finite coordinates and word grids share the same leading-word upper bound. */
static long double words_norm_bound(const uint64_t *words, size_t count, __int128 scale)
{
    if (!count) return 0;
    size_t last = count - 1;
    unsigned bits = 64u - (unsigned)__builtin_clzll(words[last]);
    uint64_t high = words[last] << (64 - bits);
    if (last && bits < 64) high |= words[last - 1] >> bits;
    __int128 exponent = scale + (__int128)last * 64 + bits - 64;
    if (exponent >= LDBL_MAX_EXP - 64) return INFINITY;
    if (exponent < LDBL_MIN_EXP - LDBL_MANT_DIG - 64) return LDBL_TRUE_MIN;
    long double leading = ((long double)high + 1) * (1 + 0x1p-60L);
    long double result = ldexpl(leading, (int)exponent);
    return result ? result * (1 + 0x1p-60L) : LDBL_TRUE_MIN;
}

static long double source_coordinate_bound(const numf_t *value)
{
    if (!value) return 0;
    numf_view_t view;
    return numf_borrow(value, &view) ? words_norm_bound(view.words, view.count, view.scale) : INFINITY;
}

static long double source_norm_bound(const enclosure_t *value)
{
    long double real = source_coordinate_bound(value->value.part[0]);
    long double imaginary = source_coordinate_bound(value->value.part[1]);
    return positive_sum(positive_sum(real, imaginary), value->error);
}

static long double coordinate_lower(const numf_t *value)
{
    if (!value) return 0;
    numf_view_t view;
    if (!numf_borrow(value, &view) || !view.count) return 0;
    size_t last = view.count - 1;
    __int128 exponent = (__int128)view.scale + (__int128)last * 64;
    if (exponent >= LDBL_MAX_EXP - 64 || exponent < LDBL_MIN_EXP - LDBL_MANT_DIG) return 0;
    long double leading = (long double)view.words[last] * (1 - 0x1p-60L);
    return ldexpl(leading, (int)exponent) * (1 - 0x1p-60L);
}

static long double rounded_error(const numc_zeta_pair_t *value, size_t working)
{
    return positive_product(norm_bound(value), power_bound(32 - (__int128)working));
}

static bool valid(const enclosure_t *value)
{
    return value->value.part[0] && isfinite(value->error);
}

static void clear(enclosure_t *value)
{
    numc_zeta_pair_clear(&value->value); value->error = 0;
}

static bool replace(enclosure_t *value, enclosure_t next)
{
    if (!valid(&next)) { clear(&next); return false; }
    clear(value); *value = next; return true;
}

static enclosure_t small(long n, size_t working)
{
    return (enclosure_t){.value = numc_zeta_pair_small(n, working)};
}

static enclosure_t binary(const enclosure_t *a, const enclosure_t *b, bool subtract, size_t working)
{
    enclosure_t result = {.value = numc_zeta_pair_binary(&a->value, &b->value,
                                                        subtract ? NUMF_SUBTRACT : NUMF_ADD, working)};
    if (result.value.part[0])
        result.error = positive_sum(positive_sum(a->error, b->error), rounded_error(&result.value, working));
    return result;
}

static enclosure_t product(const enclosure_t *a, const enclosure_t *b, size_t working)
{
    enclosure_t result = {.value = numc_zeta_pair_product(&a->value, &b->value, working)};
    if (result.value.part[0]) {
        long double first = positive_product(positive_sum(norm_bound(&a->value), a->error), b->error);
        long double second = positive_product(norm_bound(&b->value), a->error);
        result.error = positive_sum(positive_sum(first, second), rounded_error(&result.value, working));
    }
    return result;
}

static enclosure_t quotient(const enclosure_t *a, const enclosure_t *b, size_t working)
{
    enclosure_t result = {0};
    long double denominator = fmaxl(coordinate_lower(b->value.part[0]), coordinate_lower(b->value.part[1]));
    if (!(denominator > 2 * b->error)) return result;
    denominator = (denominator - b->error) * (1 - 0x1p-60L);
    result.value = numc_zeta_pair_quotient(&a->value, &b->value, working);
    if (result.value.part[0]) {
        long double numerator = positive_sum(a->error,
            positive_product(positive_sum(norm_bound(&result.value), rounded_error(&result.value, working)),
                               b->error));
        result.error = positive_sum(positive_quotient(numerator, denominator),
                                     rounded_error(&result.value, working));
    }
    return result;
}

static enclosure_t shifted(const enclosure_t *value, long n, size_t working)
{
    enclosure_t result = {.value = numc_zeta_pair_shift(&value->value, n, working)};
    if (result.value.part[0]) result.error = positive_sum(value->error, rounded_error(&result.value, working));
    return result;
}

static enclosure_t divided(const enclosure_t *value, unsigned long n, size_t working)
{
    enclosure_t result = {.value = numc_zeta_pair_with_long(&value->value, (long)n, NUMF_DIVIDE, working)};
    if (result.value.part[0])
        result.error = positive_sum(positive_quotient(value->error, n), rounded_error(&result.value, working));
    return result;
}

static bool initialise_second_or_fourth(recurrence_t *plan, unsigned family)
{
    size_t working = plan->working;
    const enclosure_t *z = plan->sources;
    unsigned lower = family == 2 ? 3 : 2, count = family == 2 ? 7 : 6;
    enclosure_t one = small(1, working), zero = small(0, working);
    bool ok = valid(&one) && valid(&zero) &&
        replace(&plan->a, binary(&one, z + lower, true, working)) &&
        replace(&plan->c, binary(&one, z + lower + 1, true, working)) &&
        replace(&plan->x, binary(z + count - 2, &zero, false, working)) &&
        replace(&plan->y, binary(z + count - 1, &zero, false, working));
    plan->fourth = family == 4;
    if (ok && family == 2)
        ok = replace(&plan->b, product(z + 1, &plan->x, working)) &&
             replace(&plan->d, product(z + 2, &plan->y, working));
    else if (ok)
        ok = replace(&plan->b, binary(&plan->x, &zero, false, working)) &&
             replace(&plan->d, binary(&plan->y, &zero, false, working));
    clear(&one); clear(&zero); return ok;
}

static bool initialise_third(recurrence_t *plan, unsigned family)
{
    (void)family;
    size_t working = plan->working;
    const enclosure_t *z = plan->sources;
    enclosure_t xy = {0}, total = {0}, zero = small(0, working);
    bool ok = valid(&zero) && replace(&plan->a, binary(z, z + 2, false, working)) &&
        replace(&plan->c, binary(z + 1, z + 3, false, working)) &&
        replace(&plan->b, product(z, z + 2, working)) &&
        replace(&plan->d, product(z + 1, z + 3, working)) &&
        replace(&plan->x, binary(z + 5, &zero, false, working)) &&
        replace(&plan->y, binary(z + 6, &zero, false, working)) &&
        replace(&xy, product(&plan->x, &plan->y, working)) &&
        replace(&total, binary(&plan->x, &plan->y, false, working)) &&
        replace(&plan->omega, quotient(&xy, &total, working));
    clear(&xy); clear(&total); clear(&zero); return ok;
}

static bool advance_second_or_fourth(const recurrence_t *plan, const enclosure_t state[4],
                                      size_t n, enclosure_t next[4])
{
    size_t working = plan->working;
    const enclosure_t *z = plan->sources;
    enclosure_t factor = {0}, term = {0}, divisor = {0}, temporary = {0};
    bool ok = replace(&factor, shifted(z, (long)n, working));
    if (ok && plan->fourth)
        ok = replace(&term, shifted(z + 1, (long)n, working)) &&
             replace(&factor, product(&factor, &term, working));
    if (ok)
        ok = replace(next + 3, product(&plan->b, state + 2, working)) &&
             replace(&term, product(&plan->d, state + 1, working)) &&
             replace(next + 3, binary(next + 3, &term, false, working));
    if (ok && !plan->fourth)
        ok = replace(&term, binary(&plan->x, &plan->y, false, working)) &&
             replace(&term, product(&term, state + 3, working)) &&
             replace(next + 3, binary(next + 3, &term, false, working));
    if (ok) ok = replace(next + 3, product(next + 3, &factor, working));
    if (ok && !n) ok = replace(next + 3, small(0, working));
    else if (ok)
        ok = replace(&divisor, binary(&plan->a, &plan->c, false, working)) &&
             replace(&temporary, small((long)n + 1, working)) &&
             replace(&divisor, binary(&temporary, &divisor, true, working)) &&
             replace(next + 3, quotient(next + 3, &divisor, working));
    for (unsigned axis = 1; ok && axis <= 2; ++axis) {
        const enclosure_t *coefficient = axis == 1 ? &plan->b : &plan->d;
        const enclosure_t *argument = axis == 1 ? &plan->x : &plan->y;
        const enclosure_t *offset = axis == 1 ? &plan->a : &plan->c;
        ok = replace(next + axis, product(coefficient, state, working));
        if (ok && !plan->fourth)
            ok = replace(&term, product(argument, state + axis, working)) &&
                 replace(next + axis, binary(next + axis, &term, false, working));
        if (ok)
            ok = replace(next + axis, product(next + axis, &factor, working)) &&
                 replace(next + axis, binary(next + axis, next + 3, false, working)) &&
                 replace(&temporary, small((long)n + 1, working)) &&
                 replace(&divisor, binary(&temporary, offset, true, working)) &&
                 replace(next + axis, quotient(next + axis, &divisor, working));
    }
    if (ok)
        ok = replace(next, binary(next + 1, next + 2, false, working)) &&
             replace(next, divided(next, n + 1, working));
    clear(&factor); clear(&term); clear(&divisor); clear(&temporary); return ok;
}

static bool advance_third(const recurrence_t *plan, const enclosure_t state[4],
                           size_t n, enclosure_t next[4])
{
    size_t working = plan->working;
    enclosure_t factor = {0}, term = {0}, divisor = {0};
    bool ok = replace(&divisor, shifted(plan->sources + 4, (long)n, working)) &&
        replace(&term, binary(&plan->a, &plan->c, false, working)) &&
        replace(&term, shifted(&term, (long)n, working)) &&
        replace(next + 3, product(&term, state + 3, working)) &&
        replace(&term, product(&plan->b, state + 2, working)) &&
        replace(next + 3, binary(next + 3, &term, false, working)) &&
        replace(&term, product(&plan->d, state + 1, working)) &&
        replace(next + 3, binary(next + 3, &term, false, working)) &&
        replace(next + 3, product(next + 3, &plan->omega, working)) &&
        replace(next + 3, quotient(next + 3, &divisor, working));
    for (unsigned axis = 1; ok && axis <= 2; ++axis) {
        const enclosure_t *offset = axis == 1 ? &plan->a : &plan->c;
        const enclosure_t *coefficient = axis == 1 ? &plan->b : &plan->d;
        const enclosure_t *argument = axis == 1 ? &plan->x : &plan->y;
        ok = replace(&factor, shifted(offset, (long)n, working)) &&
             replace(next + axis, product(&factor, state + axis, working)) &&
             replace(&term, product(coefficient, state, working)) &&
             replace(next + axis, binary(next + axis, &term, false, working)) &&
             replace(next + axis, binary(next + axis, state + 3, true, working)) &&
             replace(next + axis, product(next + axis, argument, working)) &&
             replace(next + axis, quotient(next + axis, &divisor, working));
    }
    if (ok)
        ok = replace(next, binary(next + 1, next + 2, false, working)) &&
             replace(next, divided(next, n + 1, working));
    clear(&factor); clear(&term); clear(&divisor); return ok;
}

typedef bool (*initialise_fn)(recurrence_t *plan, unsigned family);
typedef bool (*advance_fn)(const recurrence_t *plan, const enclosure_t state[4], size_t n, enclosure_t next[4]);
typedef struct { unsigned count; initialise_fn initialise; advance_fn advance; } family_t;
static const family_t families[5] = {
    [2] = {7, initialise_second_or_fourth, advance_second_or_fourth},
    [3] = {7, initialise_third, advance_third},
    [4] = {6, initialise_second_or_fourth, advance_second_or_fourth}
};

static bool grid_linear(const numc_appell_grid_t state[4], const __int128 factors[4], size_t capacity,
                          numc_appell_grid_t *result, numc_appell_grid_t scratch[2])
{
    result->count = 0; result->negative = false;
    for (unsigned k = 0; k < 4; ++k) {
        if (!factors[k] || !state[k].count) continue;
        if (!numc_appell_grid_product_word(state + k, factors[k], capacity, scratch) ||
            !numc_appell_grid_sum(result, scratch, false, capacity, scratch + 1)) return false;
        numc_appell_grid_t temporary = *result; *result = scratch[1]; scratch[1] = temporary;
    }
    return true;
}

static bool grid_multiply(numc_appell_grid_t *value, __int128 factor, size_t capacity,
                            numc_appell_grid_t *scratch)
{
    if (!numc_appell_grid_product_word(value, factor, capacity, scratch)) return false;
    numc_appell_grid_t temporary = *value; *value = *scratch; *scratch = temporary;
    return true;
}

static bool grid_shift(numc_appell_grid_t *value, unsigned bits)
{
    number_integer_view_t source = numc_appell_grid_view(value);
    value->count = num_integer_shift_right_words(value->words, &source, bits, NULL, NULL);
    if (value->count == SIZE_MAX) return false;
    numc_appell_grid_normalise(value); return true;
}

static bool grid_divide(numc_appell_grid_t *value, __int128 denominator)
{
    unsigned __int128 magnitude = denominator < 0 ? -(unsigned __int128)denominator : (unsigned __int128)denominator;
    if (!magnitude || magnitude > UINT64_MAX) return false;
    num_integer_divide_word_span(value->words, value->words, value->count, (uint64_t)magnitude);
    value->negative = value->negative != (denominator < 0);
    numc_appell_grid_normalise(value); return true;
}

static long double grid_error_sum(const long double errors[4], const long double factors[4])
{
    long double result = 0;
    for (unsigned k = 0; k < 4; ++k)
        result = positive_sum(result, positive_product(errors[k], fabsl(factors[k])));
    return result;
}

typedef struct { __int128 real, imaginary; } gaussian_integer_t;
typedef struct { numc_appell_grid_t part[2]; } gaussian_grid_t;

static unsigned __int128 integer_magnitude(__int128 value)
{
    return value < 0 ? -(unsigned __int128)value : (unsigned __int128)value;
}

static long double gaussian_norm(gaussian_integer_t value)
{
    return positive_sum((long double)integer_magnitude(value.real), (long double)integer_magnitude(value.imaginary));
}

static bool gaussian_product(gaussian_integer_t a, gaussian_integer_t b, gaussian_integer_t *result)
{
    return num_gaussian128_product(a.real, a.imaginary, b.real, b.imaginary, &result->real, &result->imaginary);
}

static gaussian_integer_t gaussian_scale(gaussian_integer_t value, __int128 factor)
{
    return (gaussian_integer_t){value.real * factor, value.imaginary * factor};
}

static gaussian_integer_t gaussian_add(gaussian_integer_t a, gaussian_integer_t b)
{
    return (gaussian_integer_t){a.real + b.real, a.imaginary + b.imaginary};
}

static long double gaussian_ratio_norm(gaussian_integer_t numerator, gaussian_integer_t denominator)
{
    unsigned __int128 a = integer_magnitude(denominator.real), b = integer_magnitude(denominator.imaginary);
    unsigned __int128 norm = a * a + b * b;
    gaussian_integer_t product;
    if (!norm || norm > UINT64_MAX || !gaussian_product(numerator,
            (gaussian_integer_t){denominator.real, -denominator.imaginary}, &product)) return INFINITY;
    return positive_quotient(gaussian_norm(product), (long double)norm);
}

static void gaussian_grid_swap(gaussian_grid_t *a, gaussian_grid_t *b)
{
    gaussian_grid_t temporary = *a; *a = *b; *b = temporary;
}

static bool gaussian_grid_multiply(gaussian_grid_t *value, gaussian_integer_t factor, size_t capacity,
                                     gaussian_grid_t *result, gaussian_grid_t *scratch)
{
    if (!numc_appell_grid_gaussian_product(value->part, factor.real, factor.imaginary,
                                            capacity, result->part, scratch->part)) return false;
    gaussian_grid_swap(value, result); return true;
}

static bool gaussian_grid_sum(const gaussian_grid_t *a, const gaussian_grid_t *b, size_t capacity,
                                gaussian_grid_t *result)
{
    return numc_appell_grid_sum(a->part, b->part, false, capacity, result->part) &&
        numc_appell_grid_sum(a->part + 1, b->part + 1, false, capacity, result->part + 1);
}

static bool gaussian_grid_linear(const gaussian_grid_t state[4], const gaussian_integer_t factors[4],
                                   size_t capacity, gaussian_grid_t *result, gaussian_grid_t scratch[3])
{
    for (unsigned c = 0; c < 2; ++c) { result->part[c].count = 0; result->part[c].negative = false; }
    for (unsigned k = 0; k < 4; ++k) {
        if ((!factors[k].real && !factors[k].imaginary) || (!state[k].part[0].count && !state[k].part[1].count)) continue;
        if (!numc_appell_grid_gaussian_product(state[k].part, factors[k].real, factors[k].imaginary,
                                                capacity, scratch[0].part, scratch[2].part) ||
            !gaussian_grid_sum(result, scratch, capacity, scratch + 1)) return false;
        gaussian_grid_swap(result, scratch + 1);
    }
    return true;
}

static bool gaussian_grid_shift(gaussian_grid_t *value, unsigned bits)
{
    return grid_shift(value->part, bits) && grid_shift(value->part + 1, bits);
}

static bool gaussian_grid_divide(gaussian_grid_t *value, gaussian_integer_t denominator, size_t capacity,
                                   gaussian_grid_t *result, gaussian_grid_t *scratch)
{
    if (!denominator.imaginary)
        return grid_divide(value->part, denominator.real) && grid_divide(value->part + 1, denominator.real);
    unsigned __int128 a = integer_magnitude(denominator.real), b = integer_magnitude(denominator.imaginary);
    unsigned __int128 norm = a * a + b * b;
    if (!norm || norm > UINT64_MAX || !gaussian_grid_multiply(value,
            (gaussian_integer_t){denominator.real, -denominator.imaginary}, capacity, result, scratch)) return false;
    return grid_divide(value->part, (__int128)norm) && grid_divide(value->part + 1, (__int128)norm);
}

static long double gaussian_error_sum(const long double errors[4], const gaussian_integer_t factors[4],
                                       unsigned denominator_bits)
{
    long double result = 0;
    for (unsigned k = 0; k < 4; ++k)
        result = positive_sum(result, positive_product(errors[k],
            ldexpl(gaussian_norm(factors[k]), -(int)denominator_bits)));
    return result;
}

typedef struct {
    enclosure_t captured[5];
    numc_appell_grid_t coefficients[5];
    long double norms[5], errors[5];
} real_wide_t;

/* Only the rising numerator and scalar lower factors require exact small dyadics. Other
 * parameters retain their complete stored coordinates or regenerate their named constants. */
static int real_wide_prepare(const numr_t *const *sources, size_t working, __int128 integers[7],
                               unsigned *bits, long double z[7], real_wide_t *wide)
{
    const numr_t *common[3] = {sources[0], sources[6], sources[8]};
    __int128 exact[3];
    int status = numc_appell_grid_dyadics(common, 3, 1, exact, bits);
    if (status <= 0) return status;
    __int128 d = (__int128)1 << *bits;
    if (exact[0] <= -32 * d || exact[0] >= 32 * d || exact[1] < d || exact[1] >= 32 * d ||
        exact[2] < d || exact[2] >= 32 * d) return 0;
    for (unsigned k = 0; k < 7; ++k) integers[k] = 0;
    integers[0] = exact[0]; integers[3] = exact[1]; integers[4] = exact[2];
    enclosure_t captured[7] = {0};
    bool ok = true;
    for (unsigned k = 0; ok && k < 7; ++k) {
        captured[k].value = numc_zeta_pair_capture(sources + 2 * k, working);
        ok = captured[k].value.part[0] && !captured[k].value.part[1];
        if (ok) {
            captured[k].error = rounded_error(&captured[k].value, working);
            z[k] = source_norm_bound(captured + k);
            ok = z[k] < 32;
        }
    }
    z[0] = (long double)exact[0] / (long double)d;
    z[3] = (long double)exact[1] / (long double)d;
    z[4] = (long double)exact[2] / (long double)d;
    if (ok)
        ok = replace(wide->captured, product(captured + 1, captured + 5, working)) &&
            replace(wide->captured + 1, product(captured + 2, captured + 6, working)) &&
            replace(wide->captured + 2, shifted(captured + 5, 0, working)) &&
            replace(wide->captured + 3, shifted(captured + 6, 0, working)) &&
            replace(wide->captured + 4, binary(captured + 5, captured + 6, false, working));
    for (unsigned k = 0; k < 7; ++k) clear(captured + k);
    if (!ok) {
        for (unsigned k = 0; k < 5; ++k) clear(wide->captured + k);
        return errno == ENOMEM ? -1 : 0;
    }
    return 1;
}

static bool real_wide_capture(real_wide_t *wide, size_t working, size_t capacity)
{
    bool ok = true;
    for (unsigned k = 0; k < 5; ++k) {
        if (ok) ok = numc_appell_grid_capture(wide->captured[k].value.part[0], working,
                                               capacity, wide->coefficients + k);
        if (ok) {
            wide->norms[k] = words_norm_bound(wide->coefficients[k].words, wide->coefficients[k].count,
                                               -(__int128)working);
            wide->errors[k] = positive_sum(positive_product(wide->captured[k].error,
                                                              power_bound(working)), 1);
        }
        clear(wide->captured + k);
    }
    return ok;
}

/* Scale the wide linear form by D^2, matching the exact-dyadic recurrence. Formation
 * errors multiply independently bounded true states, rather than assuming small errors. */
static bool real_wide_linear(const real_wide_t *wide, const numc_appell_grid_t state[4],
                               const long double errors[4], unsigned axis, unsigned bits, size_t working,
                               size_t capacity, numc_appell_grid_t *result, numc_appell_grid_t scratch[2],
                               long double *linear_error)
{
    static const unsigned mappings[3][4] = {
        {0, 2, 5, 5}, {1, 5, 3, 5}, {5, 1, 0, 4}
    };
    result->count = 0; result->negative = false; *linear_error = 0;
    for (unsigned k = 0; k < 4; ++k) {
        unsigned factor = mappings[axis][k];
        if (factor == 5) continue;
        if (!numc_appell_grid_product(state + k, wide->coefficients + factor, capacity, scratch) ||
            !grid_shift(scratch, (unsigned)working - 2 * bits) ||
            !numc_appell_grid_sum(result, scratch, false, capacity, scratch + 1)) return false;
        numc_appell_grid_t temporary = *result; *result = scratch[1]; scratch[1] = temporary;
        long double state_bound = positive_sum(words_norm_bound(state[k].words, state[k].count,
            -(__int128)working), positive_product(errors[k], power_bound(-(__int128)working)));
        long double contribution = positive_sum(positive_product(wide->norms[factor], errors[k]),
            positive_product(state_bound, wide->errors[factor]));
        *linear_error = positive_sum(*linear_error, positive_sum(contribution, power_bound(-2 * (__int128)bits)));
    }
    return true;
}

/* Exact dyadic factors and scalar quotients keep all four states on one caller-owned grid. */
static int real_grid(unsigned family, const numr_t *const *sources, size_t degree, size_t precision,
                       size_t working, numf_t *result[2], __int128 *error)
{
    unsigned count = family == 4 ? 6 : 7, argument = count - 2;
    for (unsigned k = 0; k < count; ++k) if (!numr_is_zero(sources[2 * k + 1])) return 0;
    __int128 integers[7];
    unsigned bits;
    int status = numc_appell_grid_dyadics(sources, count, 2, integers, &bits);
    real_wide_t wide = {0};
    long double z[7];
    bool use_wide = !status && family == 2;
    if (use_wide) status = real_wide_prepare(sources, working, integers, &bits, z, &wide);
    if (status <= 0) return status;
    __int128 d = (__int128)1 << bits, d2 = d * d;
    for (unsigned k = 0; !use_wide && k < count; ++k) {
        if (integers[k] <= -32 * d || integers[k] >= 32 * d) return 0;
        z[k] = (long double)integers[k] / (long double)d;
    }
    unsigned lower = family == 2 ? 3 : family == 3 ? 4 : 2;
    for (unsigned k = 0; k < (family == 3 ? 1u : 2u); ++k)
        if (integers[lower + k] < d) return 0;
    if (family == 3 && integers[argument] + integers[argument + 1] == 0) return 0;
    long double radius = family == 2 ? fabsl(z[argument]) + fabsl(z[argument + 1]) :
        family == 3 ? fmaxl(fabsl(z[argument]), fabsl(z[argument + 1])) : 0;
    if (family == 4) {
        long double a = sqrtl(fabsl(z[argument])) * (1 + 0x1p-60L);
        long double b = sqrtl(fabsl(z[argument + 1])) * (1 + 0x1p-60L);
        radius = positive_product(positive_sum(a, b), positive_sum(a, b));
    }
    radius = positive_product(radius, positive_quotient(4, 3));
    long double upper_a = fmaxl(1, family == 3 ? fabsl(z[0]) + fabsl(z[1]) : fabsl(z[0]));
    long double upper_b = fmaxl(1, family == 2 ? fabsl(z[1]) + fabsl(z[2]) :
        family == 3 ? fabsl(z[2]) + fabsl(z[3]) : fabsl(z[1]));
    if (upper_a >= 32 || upper_b >= 32 || (degree == SIZE_MAX && !(radius > 0 && radius < 0.5L))) {
        for (unsigned k = 0; k < 5; ++k) clear(wide.captured + k);
        return 0;
    }
    size_t capacity = ((use_wide ? 2 : 1) * working + 512 + 63) / 64 + 3;
    unsigned span_count = use_wide ? 20 : 15;
    uint64_t *storage = calloc(span_count * capacity, sizeof(*storage));
    if (!storage) {
        for (unsigned k = 0; k < 5; ++k) clear(wide.captured + k);
        return -1;
    }
    numc_appell_grid_t spans[20] = {0};
    for (unsigned k = 0; k < span_count; ++k) spans[k].words = storage + k * capacity;
    if (use_wide) {
        for (unsigned k = 0; k < 5; ++k) wide.coefficients[k] = spans[15 + k];
        if (!real_wide_capture(&wide, working, capacity)) { free(storage); return 0; }
    }
    numc_appell_grid_t state[4] = {spans[0], spans[1], spans[2], spans[3]};
    numc_appell_grid_t next[4] = {spans[4], spans[5], spans[6], spans[7]};
    numc_appell_grid_t sum = spans[8], work = spans[9], scratch[2] = {spans[10], spans[11]};
    numc_appell_grid_t multiplier = spans[12], addition = spans[13], next_sum = spans[14];
    state[0].count = working / 64 + 1; state[0].words[working / 64] = (uint64_t)1 << (working % 64);
    sum.count = state[0].count;
    for (size_t k = 0; k < sum.count; ++k) sum.words[k] = state[0].words[k];
    long double errors[4] = {0}, sum_error = 0, majorant = 1, tail = INFINITY;
    __int128 cross[2], linear[2] = {0};
    if (family == 3) {
        cross[0] = integers[0] * integers[2]; cross[1] = integers[1] * integers[3];
    } else if (family == 2) {
        cross[0] = integers[1] * integers[argument]; cross[1] = integers[2] * integers[argument + 1];
        linear[0] = integers[argument] * d; linear[1] = integers[argument + 1] * d;
    } else { cross[0] = integers[argument]; cross[1] = integers[argument + 1]; }
    bool converged = false, ok = true;
    for (size_t n = 0; ok && n < 65536; ++n) {
        long double next_errors[4] = {0}, factors[4] = {0};
        long double linear_error = 0;
        __int128 coefficients[4] = {0};
        if (family == 3) {
            __int128 common = integers[4] + (__int128)n * d;
            __int128 total = integers[0] + integers[1] + integers[2] + integers[3] + (__int128)n * d;
            coefficients[1] = cross[1]; coefficients[2] = cross[0]; coefficients[3] = total * d;
            ok = grid_linear(state, coefficients, capacity, &work, scratch) &&
                grid_multiply(&work, integers[argument], capacity, &multiplier) &&
                grid_multiply(&work, integers[argument + 1], capacity, &multiplier) && grid_shift(&work, 2 * bits) &&
                grid_divide(&work, (integers[argument] + integers[argument + 1]) * common);
            factors[1] = z[1] * z[3]; factors[2] = z[0] * z[2];
            factors[3] = z[0] + z[1] + z[2] + z[3] + n;
            long double ratio = positive_quotient(positive_product(fabsl(z[argument]), fabsl(z[argument + 1])),
                fabsl((z[argument] + z[argument + 1]) * (z[4] + n)));
            next_errors[3] = positive_sum(positive_product(grid_error_sum(errors, factors), ratio), 1);
        } else if (n) {
            coefficients[1] = cross[1]; coefficients[2] = cross[0];
            if (family == 2) coefficients[3] = (integers[argument] + integers[argument + 1]) * d;
            ok = (use_wide ? real_wide_linear(&wide, state, errors, 2, bits, working, capacity,
                                               &work, scratch, &linear_error) :
                            grid_linear(state, coefficients, capacity, &work, scratch)) &&
                grid_multiply(&work, integers[0] + (__int128)n * d, capacity, &multiplier);
            if (ok && family == 4)
                ok = grid_multiply(&work, integers[1] + (__int128)n * d, capacity, &multiplier);
            if (ok) ok = grid_shift(&work, 2 * bits) &&
                grid_divide(&work, (__int128)n * d + integers[lower] + integers[lower + 1] - d);
            factors[1] = family == 2 ? z[2] * z[argument + 1] : z[argument + 1];
            factors[2] = family == 2 ? z[1] * z[argument] : z[argument];
            factors[3] = family == 2 ? z[argument] + z[argument + 1] : 0;
            long double common = fabsl(z[0] + n);
            if (family == 4) common = positive_product(common, fabsl(z[1] + n));
            next_errors[3] = positive_sum(positive_quotient(
                positive_product(use_wide ? linear_error : grid_error_sum(errors, factors), common),
                n + z[lower] + z[lower + 1] - 1), 1);
        } else { work.count = 0; work.negative = false; }
        numc_appell_grid_t swap = next[3]; next[3] = work; work = swap;
        for (unsigned axis = 0; ok && axis < 2; ++axis) {
            for (unsigned k = 0; k < 4; ++k) { coefficients[k] = 0; factors[k] = 0; }
            coefficients[0] = cross[axis];
            if (family == 3) {
                coefficients[axis + 1] = (integers[axis] + integers[axis + 2] + (__int128)n * d) * d;
                coefficients[3] = -d2;
                ok = grid_linear(state, coefficients, capacity, &work, scratch) &&
                    grid_multiply(&work, integers[argument + axis], capacity, &multiplier) &&
                    grid_shift(&work, 2 * bits) && grid_divide(&work, integers[4] + (__int128)n * d);
                factors[0] = z[axis] * z[axis + 2]; factors[axis + 1] = z[axis] + z[axis + 2] + n;
                factors[3] = 1;
                next_errors[axis + 1] = positive_sum(positive_quotient(
                    positive_product(grid_error_sum(errors, factors), fabsl(z[argument + axis])), z[4] + n), 1);
            } else {
                coefficients[axis + 1] = linear[axis];
                ok = (use_wide ? real_wide_linear(&wide, state, errors, axis, bits, working, capacity,
                                                   &work, scratch, &linear_error) :
                                grid_linear(state, coefficients, capacity, &work, scratch)) &&
                    grid_multiply(&work, integers[0] + (__int128)n * d, capacity, &multiplier);
                if (ok && family == 4)
                    ok = grid_multiply(&work, integers[1] + (__int128)n * d, capacity, &multiplier);
                if (ok) ok = grid_shift(&work, 2 * bits) &&
                    numc_appell_grid_product_word(next + 3, d, capacity, &addition) &&
                    numc_appell_grid_sum(&work, &addition, false, capacity, scratch);
                if (ok) { swap = work; work = scratch[0]; scratch[0] = swap; }
                if (ok) ok = grid_divide(&work, integers[lower + axis] + (__int128)n * d);
                factors[0] = family == 2 ? z[axis + 1] * z[argument + axis] : z[argument + axis];
                factors[axis + 1] = family == 2 ? z[argument + axis] : 0;
                long double common = fabsl(z[0] + n);
                if (family == 4) common = positive_product(common, fabsl(z[1] + n));
                next_errors[axis + 1] = positive_sum(positive_quotient(positive_sum(
                    positive_product(use_wide ? linear_error : grid_error_sum(errors, factors), common), next_errors[3]),
                    z[lower + axis] + n), 2);
            }
            swap = next[axis + 1]; next[axis + 1] = work; work = swap;
        }
        if (ok) ok = numc_appell_grid_sum(next + 1, next + 2, false, capacity, next) && grid_divide(next, n + 1) &&
            numc_appell_grid_sum(&sum, next, false, capacity, &next_sum);
        if (!ok) break;
        next_errors[0] = positive_sum(positive_quotient(positive_sum(next_errors[1], next_errors[2]), n + 1), 1);
        sum_error = positive_sum(sum_error, next_errors[0]);
        swap = sum; sum = next_sum; next_sum = swap;
        for (unsigned k = 0; k < 4; ++k) { swap = state[k]; state[k] = next[k]; next[k] = swap; errors[k] = next_errors[k]; }
        if (n + 1 == degree) { tail = 0; converged = true; break; }
        if (degree != SIZE_MAX) continue;
        long double first = positive_quotient(positive_sum(n, upper_a), n + 1);
        long double second = positive_quotient(positive_sum(n, upper_b), n + 1);
        majorant = positive_product(majorant, positive_product(radius, positive_product(first, second)));
        first = positive_sum(1, positive_quotient(upper_a - 1, n + 2));
        second = positive_sum(1, positive_quotient(upper_b - 1, n + 2));
        long double ratio = positive_product(radius, positive_product(first, second));
        if (ratio < 0.875L) {
            tail = positive_quotient(positive_product(majorant, ratio), (1 - ratio) * (1 - 0x1p-60L));
            __int128 leading = sum.count ? (__int128)(sum.count - 1) * 64 +
                64 - __builtin_clzll(sum.words[sum.count - 1]) - working : 0;
            if (tail < power_bound(leading - precision - 64)) { converged = true; break; }
        }
    }
    long double total = positive_sum(positive_product(sum_error, power_bound(-(__int128)working)), tail);
    if (!ok || !converged || !isfinite(total)) { free(storage); return 0; }
    numf_t *value = numf_from_words(sum.words, sum.count, -(int64_t)working,
                                    sum.negative, sum.count ? 64 * sum.count : 64);
    numf_t *imaginary = value ? numf_small(0, working) : NULL;
    free(storage);
    if (!value || !imaginary) { numf_free(value); numf_free(imaginary); return -1; }
    int exponent = 0;
    if (total) frexpl(total, &exponent);
    result[0] = value; result[1] = imaginary; *error = total ? exponent : INT64_MIN;
    return 1;
}

static int complex_grid(unsigned family, const numr_t *const *sources, size_t degree, size_t precision,
                          size_t working, numf_t *result[2], __int128 *error)
{
    unsigned count = family == 4 ? 6 : 7, argument = count - 2, bits;
    __int128 coordinates[14];
    int status = numc_appell_grid_dyadics(sources, 2 * count, 1, coordinates, &bits);
    if (status <= 0) return status;
    if (bits > 8) return 0;
    __int128 d = (__int128)1 << bits, d2 = d * d;
    gaussian_integer_t z[7];
    long double norms[7];
    for (unsigned k = 0; k < count; ++k) {
        z[k] = (gaussian_integer_t){coordinates[2 * k], coordinates[2 * k + 1]};
        norms[k] = ldexpl(gaussian_norm(z[k]), -(int)bits);
        if (norms[k] >= 32) return 0;
    }
    unsigned lower = family == 2 ? 3 : family == 3 ? 4 : 2;
    for (unsigned k = 0; k < (family == 3 ? 1u : 2u); ++k) if (z[lower + k].real < d) return 0;
    gaussian_integer_t xy, combined = gaussian_add(z[argument], z[argument + 1]);
    if (!gaussian_product(z[argument], z[argument + 1], &xy) ||
        (family == 3 && !combined.real && !combined.imaginary)) return 0;
    long double radius = family == 2 ? positive_sum(norms[argument], norms[argument + 1]) :
        family == 3 ? fmaxl(norms[argument], norms[argument + 1]) : 0;
    if (family == 4) {
        long double a = sqrtl(norms[argument]) * (1 + 0x1p-60L);
        long double b = sqrtl(norms[argument + 1]) * (1 + 0x1p-60L);
        radius = positive_product(positive_sum(a, b), positive_sum(a, b));
    }
    radius = positive_product(radius, positive_quotient(4, 3));
    long double upper_a = fmaxl(1, family == 3 ? positive_sum(norms[0], norms[1]) : norms[0]);
    long double upper_b = fmaxl(1, family == 2 ? positive_sum(norms[1], norms[2]) :
        family == 3 ? positive_sum(norms[2], norms[3]) : norms[1]);
    if (upper_a >= 32 || upper_b >= 32 || (degree == SIZE_MAX && !(radius > 0 && radius < 0.5L))) return 0;
    gaussian_integer_t cross[2], linear[2] = {{0}};
    if (family == 3) {
        if (!gaussian_product(z[0], z[2], cross) || !gaussian_product(z[1], z[3], cross + 1)) return 0;
    } else if (family == 2) {
        if (!gaussian_product(z[1], z[argument], cross) ||
            !gaussian_product(z[2], z[argument + 1], cross + 1)) return 0;
        linear[0] = gaussian_scale(z[argument], d); linear[1] = gaussian_scale(z[argument + 1], d);
    } else { cross[0] = z[argument]; cross[1] = z[argument + 1]; }
    size_t capacity = (working + 1024 + 63) / 64 + 4;
    uint64_t *storage = calloc(32 * capacity, sizeof(*storage));
    if (!storage) return -1;
    gaussian_grid_t spans[16] = {0};
    for (unsigned k = 0; k < 16; ++k)
        for (unsigned c = 0; c < 2; ++c) spans[k].part[c].words = storage + (2 * k + c) * capacity;
    gaussian_grid_t state[4] = {spans[0], spans[1], spans[2], spans[3]};
    gaussian_grid_t next[4] = {spans[4], spans[5], spans[6], spans[7]};
    gaussian_grid_t sum = spans[8], work = spans[9], scratch[3] = {spans[10], spans[11], spans[12]};
    gaussian_grid_t multiplier = spans[13], addition = spans[14], next_sum = spans[15];
    state[0].part[0].count = working / 64 + 1;
    state[0].part[0].words[working / 64] = (uint64_t)1 << (working % 64);
    sum.part[0].count = state[0].part[0].count;
    for (size_t k = 0; k < sum.part[0].count; ++k) sum.part[0].words[k] = state[0].part[0].words[k];
    long double errors[4] = {0}, sum_error = 0, majorant = 1, tail = INFINITY;
    bool converged = false, ok = true;
    for (size_t n = 0; ok && n < 65536; ++n) {
        gaussian_integer_t coefficients[4] = {{0}}, common_a = gaussian_add(z[0], (gaussian_integer_t){n * d, 0});
        gaussian_integer_t common_b = gaussian_add(z[1], (gaussian_integer_t){n * d, 0}), common_product = common_a;
        long double common_norm = ldexpl(gaussian_norm(common_a), -(int)bits), next_errors[4] = {0};
        if (family == 4) {
            ok = gaussian_product(common_a, common_b, &common_product);
            common_norm = ldexpl(gaussian_norm(common_product), -(int)(2 * bits));
        }
        gaussian_integer_t denominator = {0};
        if (ok && family == 3) {
            gaussian_integer_t offset = gaussian_add(z[4], (gaussian_integer_t){n * d, 0});
            gaussian_integer_t total = gaussian_add(gaussian_add(z[0], z[1]), gaussian_add(z[2], z[3]));
            coefficients[1] = cross[1]; coefficients[2] = cross[0];
            coefficients[3] = gaussian_scale(gaussian_add(total, (gaussian_integer_t){n * d, 0}), d);
            ok = gaussian_product(combined, offset, &denominator) &&
                gaussian_grid_linear(state, coefficients, capacity, &work, scratch) &&
                gaussian_grid_multiply(&work, z[argument], capacity, &multiplier, scratch + 2) &&
                gaussian_grid_multiply(&work, z[argument + 1], capacity, &multiplier, scratch + 2) &&
                gaussian_grid_shift(&work, 2 * bits) &&
                gaussian_grid_divide(&work, denominator, capacity, &multiplier, scratch + 2);
            next_errors[3] = positive_sum(positive_product(gaussian_error_sum(errors, coefficients, 2 * bits),
                                                           gaussian_ratio_norm(xy, denominator)), 8);
        } else if (ok && n) {
            coefficients[1] = cross[1]; coefficients[2] = cross[0];
            if (family == 2) coefficients[3] = gaussian_scale(combined, d);
            denominator = gaussian_add(gaussian_add(z[lower], z[lower + 1]), (gaussian_integer_t){n * d - d, 0});
            ok = gaussian_grid_linear(state, coefficients, capacity, &work, scratch) &&
                gaussian_grid_multiply(&work, common_a, capacity, &multiplier, scratch + 2);
            if (ok && family == 4)
                ok = gaussian_grid_multiply(&work, common_b, capacity, &multiplier, scratch + 2);
            if (ok) ok = gaussian_grid_shift(&work, 2 * bits) &&
                gaussian_grid_divide(&work, denominator, capacity, &multiplier, scratch + 2);
            long double base = gaussian_error_sum(errors, coefficients, family == 2 ? 2 * bits : bits);
            next_errors[3] = positive_sum(positive_product(positive_product(base, common_norm),
                gaussian_ratio_norm((gaussian_integer_t){d, 0}, denominator)), 8);
        } else {
            for (unsigned c = 0; c < 2; ++c) { work.part[c].count = 0; work.part[c].negative = false; }
        }
        gaussian_grid_swap(next + 3, &work);
        for (unsigned axis = 0; ok && axis < 2; ++axis) {
            for (unsigned k = 0; k < 4; ++k) coefficients[k] = (gaussian_integer_t){0};
            coefficients[0] = cross[axis];
            if (family == 3) {
                gaussian_integer_t total = gaussian_add(gaussian_add(z[axis], z[axis + 2]),
                                                         (gaussian_integer_t){n * d, 0});
                coefficients[axis + 1] = gaussian_scale(total, d);
                coefficients[3] = (gaussian_integer_t){-d2, 0};
                denominator = gaussian_add(z[4], (gaussian_integer_t){n * d, 0});
                ok = gaussian_grid_linear(state, coefficients, capacity, &work, scratch) &&
                    gaussian_grid_multiply(&work, z[argument + axis], capacity, &multiplier, scratch + 2) &&
                    gaussian_grid_shift(&work, 2 * bits) &&
                    gaussian_grid_divide(&work, denominator, capacity, &multiplier, scratch + 2);
                next_errors[axis + 1] = positive_sum(positive_product(
                    gaussian_error_sum(errors, coefficients, 2 * bits),
                    gaussian_ratio_norm(z[argument + axis], denominator)), 8);
            } else {
                coefficients[axis + 1] = linear[axis];
                denominator = gaussian_add(z[lower + axis], (gaussian_integer_t){n * d, 0});
                ok = gaussian_grid_linear(state, coefficients, capacity, &work, scratch) &&
                    gaussian_grid_multiply(&work, common_a, capacity, &multiplier, scratch + 2);
                if (ok && family == 4)
                    ok = gaussian_grid_multiply(&work, common_b, capacity, &multiplier, scratch + 2);
                if (ok) ok = gaussian_grid_shift(&work, 2 * bits) &&
                    numc_appell_grid_gaussian_product(next[3].part, d, 0, capacity, addition.part, scratch[2].part) &&
                    gaussian_grid_sum(&work, &addition, capacity, scratch);
                if (ok) gaussian_grid_swap(&work, scratch);
                if (ok) ok = gaussian_grid_divide(&work, denominator, capacity, &multiplier, scratch + 2);
                long double base = gaussian_error_sum(errors, coefficients, family == 2 ? 2 * bits : bits);
                next_errors[axis + 1] = positive_sum(positive_product(positive_sum(
                    positive_product(base, common_norm), next_errors[3]),
                    gaussian_ratio_norm((gaussian_integer_t){d, 0}, denominator)), 8);
            }
            gaussian_grid_swap(next + axis + 1, &work);
        }
        if (ok) ok = gaussian_grid_sum(next + 1, next + 2, capacity, next) &&
            grid_divide(next[0].part, n + 1) && grid_divide(next[0].part + 1, n + 1) &&
            gaussian_grid_sum(&sum, next, capacity, &next_sum);
        if (!ok) break;
        next_errors[0] = positive_sum(positive_quotient(positive_sum(next_errors[1], next_errors[2]), n + 1), 2);
        sum_error = positive_sum(sum_error, next_errors[0]);
        gaussian_grid_swap(&sum, &next_sum);
        for (unsigned k = 0; k < 4; ++k) { gaussian_grid_swap(state + k, next + k); errors[k] = next_errors[k]; }
        if (n + 1 == degree) { tail = 0; converged = true; break; }
        if (degree != SIZE_MAX) continue;
        long double first = positive_quotient(positive_sum(n, upper_a), n + 1);
        long double second = positive_quotient(positive_sum(n, upper_b), n + 1);
        majorant = positive_product(majorant, positive_product(radius, positive_product(first, second)));
        first = positive_sum(1, positive_quotient(upper_a - 1, n + 2));
        second = positive_sum(1, positive_quotient(upper_b - 1, n + 2));
        long double ratio = positive_product(radius, positive_product(first, second));
        if (ratio < 0.875L) {
            tail = positive_quotient(positive_product(majorant, ratio), (1 - ratio) * (1 - 0x1p-60L));
            __int128 leading = INT64_MIN;
            for (unsigned c = 0; c < 2; ++c) {
                if (!sum.part[c].count) continue;
                size_t last = sum.part[c].count - 1;
                __int128 top = (__int128)last * 64 + 64 - __builtin_clzll(sum.part[c].words[last]) - working;
                if (top > leading) leading = top;
            }
            if (leading == INT64_MIN) leading = 0;
            if (tail < power_bound(leading - precision - 64)) { converged = true; break; }
        }
    }
    long double total = positive_sum(positive_product(sum_error, power_bound(-(__int128)working)), tail);
    if (!ok || !converged || !isfinite(total)) { free(storage); return 0; }
    numf_t *answer[2] = {0};
    for (unsigned c = 0; c < 2; ++c) answer[c] = numf_from_words(sum.part[c].words, sum.part[c].count,
        -(int64_t)working, sum.part[c].negative, sum.part[c].count ? 64 * sum.part[c].count : 64);
    free(storage);
    if (!answer[0] || !answer[1]) { numf_clear(answer, 2); return -1; }
    int exponent = 0;
    if (total) frexpl(total, &exponent);
    result[0] = answer[0]; result[1] = answer[1]; *error = total ? exponent : INT64_MIN;
    return 1;
}

/* The independent defining-series tail plan is shared by owning and word-grid convolutions. */
static bool convolution_limit(size_t degree, long double radius, long double upper_a, long double upper_b,
                                size_t working, size_t *result, long double *tail_result)
{
    size_t limit = degree;
    long double tail = 0;
    if (limit == SIZE_MAX) {
        long double majorant = 1;
        for (limit = 0; limit < 65536; ++limit) {
            long double first = positive_quotient(positive_sum(limit, upper_a), limit + 1);
            long double second = positive_quotient(positive_sum(limit, upper_b), limit + 1);
            majorant = positive_product(majorant, positive_product(radius, positive_product(first, second)));
            first = positive_sum(1, positive_quotient(upper_a - 1, limit + 2));
            second = positive_sum(1, positive_quotient(upper_b - 1, limit + 2));
            long double ratio = positive_product(radius, positive_product(first, second));
            if (ratio < 0.875L) {
                tail = positive_quotient(positive_product(majorant, ratio), (1 - ratio) * (1 - 0x1p-60L));
                if (tail < power_bound(64 - (__int128)working)) { ++limit; break; }
            }
        }
        if (limit >= 65536) return false;
    }
    *result = limit; *tail_result = tail; return true;
}

/* Normalised axis coefficients avoid factorial growth. The common N!/(c)_N and reciprocal
 * binomial weight reconstruct the defining double series even when x+y vanishes exactly. */
static bool third_convolution(const enclosure_t *z, size_t degree, long double radius,
                                long double upper_a, long double upper_b, size_t working,
                                enclosure_t *result, long double *tail_result)
{
    size_t limit;
    long double tail;
    if (!convolution_limit(degree, radius, upper_a, upper_b, working, &limit, &tail)) return false;
    enclosure_t *storage = calloc(2 * (limit + 1), sizeof(*storage));
    if (!storage) return false;
    enclosure_t *axis[2] = {storage, storage + limit + 1};
    enclosure_t factor = {0}, temporary = {0}, weight = small(1, working), sum = small(1, working);
    bool ok = valid(&weight) && valid(&sum);
    for (unsigned k = 0; ok && k < 2; ++k) {
        ok = replace(axis[k], small(1, working));
        for (size_t n = 1; ok && n <= limit; ++n) {
            ok = replace(&factor, shifted(z + k, (long)n - 1, working)) &&
                 replace(axis[k] + n, product(axis[k] + n - 1, &factor, working)) &&
                 replace(&factor, shifted(z + 2 + k, (long)n - 1, working)) &&
                 replace(axis[k] + n, product(axis[k] + n, &factor, working)) &&
                 replace(axis[k] + n, product(axis[k] + n, z + 5 + k, working)) &&
                 replace(axis[k] + n, divided(axis[k] + n, n * n, working));
        }
    }
    for (size_t n = 1; ok && n <= limit; ++n) {
        enclosure_t coefficient = small(0, working), inverse_choose = small(1, working), term = {0};
        ok = valid(&coefficient) && valid(&inverse_choose);
        for (size_t m = 0; ok && m <= n; ++m) {
            ok = replace(&term, product(axis[0] + m, axis[1] + n - m, working)) &&
                 replace(&term, product(&term, &inverse_choose, working)) &&
                 replace(&coefficient, binary(&coefficient, &term, false, working));
            if (ok && m < n)
                ok = replace(&temporary, small((long)m + 1, working)) &&
                     replace(&inverse_choose, product(&inverse_choose, &temporary, working)) &&
                     replace(&inverse_choose, divided(&inverse_choose, n - m, working));
        }
        if (ok)
            ok = replace(&factor, shifted(z + 4, (long)n - 1, working)) &&
                 replace(&temporary, small((long)n, working)) &&
                 replace(&weight, product(&weight, &temporary, working)) &&
                 replace(&weight, quotient(&weight, &factor, working)) &&
                 replace(&term, product(&weight, &coefficient, working)) &&
                 replace(&sum, binary(&sum, &term, false, working));
        clear(&coefficient); clear(&inverse_choose); clear(&term);
    }
    clear(&factor); clear(&temporary); clear(&weight);
    for (size_t k = 0; k < 2 * (limit + 1); ++k) clear(storage + k);
    free(storage);
    if (!ok) { clear(&sum); return false; }
    *result = sum; *tail_result = tail; return true;
}

/* Exact dyadic axis coefficients and binomial weights need no per-term numerical owners. */
static int real_convolution_grid(const numr_t *const *sources, size_t degree, size_t working,
                                   numf_t *result[2], __int128 *error)
{
    for (unsigned k = 0; k < 7; ++k) if (!numr_is_zero(sources[2 * k + 1])) return 0;
    __int128 values[7];
    unsigned bits;
    int status = numc_appell_grid_dyadics(sources, 7, 2, values, &bits);
    if (status <= 0) return status;
    __int128 d = (__int128)1 << bits;
    long double z[7];
    for (unsigned k = 0; k < 7; ++k) {
        if (values[k] <= -32 * d || values[k] >= 32 * d) return 0;
        z[k] = (long double)values[k] / (long double)d;
    }
    if (values[4] < d) return 0;
    long double radius = positive_product(fmaxl(fabsl(z[5]), fabsl(z[6])), positive_quotient(4, 3));
    long double upper_a = fmaxl(1, fabsl(z[0]) + fabsl(z[1]));
    long double upper_b = fmaxl(1, fabsl(z[2]) + fabsl(z[3]));
    if (upper_a >= 32 || upper_b >= 32 || (degree == SIZE_MAX && !(radius > 0 && radius < 0.5L))) return 0;
    long double tail = 0;
    size_t limit;
    if (!convolution_limit(degree, radius, upper_a, upper_b, working, &limit, &tail)) return 0;
    size_t capacity = (2 * working + 1024 + 63) / 64 + 4, axes_count = 2 * (limit + 1), slots = axes_count + 12;
    size_t metadata = slots * sizeof(numc_appell_grid_t), alignment = _Alignof(long double);
    if (metadata % alignment) metadata += alignment - metadata % alignment;
    size_t bounds_bytes = 4 * (limit + 1) * sizeof(long double);
    size_t bytes = metadata + bounds_bytes + slots * capacity * sizeof(uint64_t);
    unsigned char *block = calloc(1, bytes);
    if (!block) return -1;
    numc_appell_grid_t *spans = (numc_appell_grid_t *)block;
    long double *axis_errors[2] = {(long double *)(block + metadata), (long double *)(block + metadata) + limit + 1};
    long double *axis_norms[2] = {axis_errors[1] + limit + 1, axis_errors[1] + 2 * (limit + 1)};
    uint64_t *words = (uint64_t *)(block + metadata + bounds_bytes);
    for (size_t k = 0; k < slots; ++k) spans[k].words = words + k * capacity;
    numc_appell_grid_t *axis[2] = {spans, spans + limit + 1}, *scratch = spans + axes_count;
    numc_appell_grid_t work = scratch[0], multiplier = scratch[1], coefficient = scratch[2], next_coefficient = scratch[3];
    numc_appell_grid_t term = scratch[4], weighted = scratch[5], inverse = scratch[6], weight = scratch[7];
    numc_appell_grid_t next_weight = scratch[8], sum = scratch[9], next_sum = scratch[10], final_term = scratch[11];
    long double unit = power_bound(-(__int128)working);
    bool ok = true;
    for (unsigned which = 0; ok && which < 2; ++which) {
        axis[which][0].count = working / 64 + 1;
        axis[which][0].words[working / 64] = (uint64_t)1 << (working % 64);
        axis_norms[which][0] = 1;
        for (size_t n = 1; ok && n <= limit; ++n) {
            ok = numc_appell_grid_product_word(axis[which] + n - 1, values[which] + (__int128)(n - 1) * d,
                                                capacity, &work) &&
                grid_multiply(&work, values[which + 2] + (__int128)(n - 1) * d, capacity, &multiplier) &&
                grid_multiply(&work, values[which + 5], capacity, &multiplier) &&
                grid_shift(&work, 3 * bits) && grid_divide(&work, (__int128)n * n);
            if (!ok) break;
            numc_appell_grid_t temporary = axis[which][n]; axis[which][n] = work; work = temporary;
            long double factor = positive_quotient(positive_product(positive_product(fabsl(z[which] + n - 1),
                fabsl(z[which + 2] + n - 1)), fabsl(z[which + 5])), (long double)n * n);
            axis_errors[which][n] = positive_sum(positive_product(axis_errors[which][n - 1], factor), 1);
            axis_norms[which][n] = positive_sum(words_norm_bound(axis[which][n].words, axis[which][n].count,
                -(__int128)working), positive_product(axis_errors[which][n], unit));
        }
    }
    weight.count = sum.count = working / 64 + 1;
    weight.words[working / 64] = sum.words[working / 64] = (uint64_t)1 << (working % 64);
    long double sum_error = 0, weight_error = 0;
    for (size_t n = 1; ok && n <= limit; ++n) {
        coefficient.count = 0; coefficient.negative = false;
        inverse.count = working / 64 + 1; inverse.negative = false;
        for (size_t k = 0; k < inverse.count; ++k) inverse.words[k] = 0;
        inverse.words[working / 64] = (uint64_t)1 << (working % 64);
        long double coefficient_error = 0, coefficient_norm = 0, inverse_error = 0, inverse_exact_bound = 1;
        for (size_t m = 0; ok && m <= n; ++m) {
            ok = numc_appell_grid_product(axis[0] + m, axis[1] + n - m, capacity, &term) &&
                grid_shift(&term, (unsigned)working) &&
                numc_appell_grid_product(&term, &inverse, capacity, &weighted) &&
                grid_shift(&weighted, (unsigned)working) &&
                numc_appell_grid_sum(&coefficient, &weighted, false, capacity, &next_coefficient);
            if (!ok) break;
            numc_appell_grid_t temporary = coefficient; coefficient = next_coefficient; next_coefficient = temporary;
            long double first = axis_norms[0][m], second = axis_norms[1][n - m];
            long double term_error = positive_sum(positive_sum(
                positive_product(first, axis_errors[1][n - m]), positive_product(second, axis_errors[0][m])), 1);
            long double true_term_bound = positive_product(first, second);
            long double inverse_approx_bound = positive_sum(inverse_exact_bound, positive_product(inverse_error, unit));
            long double weighted_error = positive_sum(positive_sum(positive_product(true_term_bound, inverse_error),
                positive_product(inverse_approx_bound, term_error)), 1);
            coefficient_error = positive_sum(coefficient_error, weighted_error);
            coefficient_norm = positive_sum(coefficient_norm, positive_product(true_term_bound, inverse_exact_bound));
            if (m < n) {
                ok = grid_multiply(&inverse, m + 1, capacity, &multiplier) && grid_divide(&inverse, n - m);
                long double factor = positive_quotient(m + 1, n - m);
                inverse_error = positive_sum(positive_product(inverse_error, factor), 1);
                inverse_exact_bound = fminl(1, positive_product(inverse_exact_bound, factor));
            }
        }
        if (!ok) break;
        ok = numc_appell_grid_product_word(&weight, (__int128)n * d, capacity, &next_weight) &&
            grid_divide(&next_weight, values[4] + (__int128)(n - 1) * d);
        if (!ok) break;
        numc_appell_grid_t temporary = weight; weight = next_weight; next_weight = temporary;
        weight_error = positive_sum(positive_product(weight_error, positive_quotient(n, z[4] + n - 1)), 1);
        ok = numc_appell_grid_product(&coefficient, &weight, capacity, &final_term) &&
            grid_shift(&final_term, (unsigned)working) && numc_appell_grid_sum(&sum, &final_term, false, capacity, &next_sum);
        if (!ok) break;
        temporary = sum; sum = next_sum; next_sum = temporary;
        long double approximate_weight = positive_sum(1, positive_product(weight_error, unit));
        long double final_error = positive_sum(positive_sum(positive_product(coefficient_norm, weight_error),
            positive_product(approximate_weight, coefficient_error)), 1);
        sum_error = positive_sum(sum_error, final_error);
    }
    long double total = positive_sum(positive_product(sum_error, unit), tail);
    if (!ok || !isfinite(total)) { free(block); return 0; }
    numf_t *real = numf_from_words(sum.words, sum.count, -(int64_t)working, sum.negative,
                                   sum.count ? 64 * sum.count : 64);
    numf_t *imaginary = real ? numf_small(0, working) : NULL;
    free(block);
    if (!real || !imaginary) { numf_free(real); numf_free(imaginary); return -1; }
    int exponent = 0;
    if (total) frexpl(total, &exponent);
    result[0] = real; result[1] = imaginary; *error = total ? exponent : INT64_MIN;
    return 1;
}

/* Numerical result publication and guarded retries remain with the original-source facade. */
bool numc_appell_family_work_parts(unsigned family, const numr_t *const *sources, size_t degree,
                                   size_t precision, size_t working, numf_t *result[2], __int128 *error)
{
    if (LDBL_MANT_DIG < 64 || family < 2 || family > 4 || !sources || !result || !error || !precision || precision >= 15936 ||
        working < precision + 64 || working >= (size_t)LDBL_MAX_EXP - 256) { errno = EINVAL; return false; }
    const family_t *selected = families + family;
    for (unsigned k = 0; k < 2 * selected->count; ++k)
        if (!sources[k]) { errno = EINVAL; return false; }
    if (degree != SIZE_MAX && (!degree || degree > 64)) { errno = EINVAL; return false; }
    int grid_status = real_grid(family, sources, degree, precision, working, result, error);
    if (grid_status) return grid_status > 0;
    grid_status = complex_grid(family, sources, degree, precision, working, result, error);
    if (grid_status) return grid_status > 0;
    if (family == 3) {
        grid_status = real_convolution_grid(sources, degree, working, result, error);
        if (grid_status) return grid_status > 0;
    }
    int original_errno = errno;
    errno = 0;
    enclosure_t z[7] = {0}, state[4] = {0}, sum = {0};
    recurrence_t plan = {.sources = z, .working = working};
    bool ok = true;
    for (unsigned k = 0; ok && k < selected->count; ++k) {
        z[k].value = numc_zeta_pair_capture(sources + 2 * k, working);
        ok = z[k].value.part[0] != NULL;
        if (ok) z[k].error = rounded_error(&z[k].value, working);
    }
    unsigned lower = family == 2 ? 3 : family == 3 ? 4 : 2;
    unsigned lower_count = family == 3 ? 1 : 2;
    for (unsigned k = 0; ok && k < selected->count; ++k) ok = source_norm_bound(z + k) < 32;
    for (unsigned k = 0; ok && k < lower_count; ++k) {
        long double real = numf_to_double(z[lower + k].value.part[0]);
        real -= fabsl(real) * 0x1p-48L + z[lower + k].error;
        ok = real > 0.75L;
    }
    long double x = ok ? source_norm_bound(z + selected->count - 2) : INFINITY;
    long double y = ok ? source_norm_bound(z + selected->count - 1) : INFINITY;
    long double radius = family == 2 ? positive_sum(x, y) : family == 3 ? fmaxl(x, y) : 0;
    if (family == 4) {
        long double root_x = sqrtl(x) * (1 + 0x1p-60L), root_y = sqrtl(y) * (1 + 0x1p-60L);
        long double total = positive_sum(root_x, root_y);
        radius = positive_product(total, total);
    }
    /* Re(c)>3/4 gives |(c)_n|>=(3/4)^n*n!, contributing this conservative radius factor. */
    radius = positive_product(radius, positive_quotient(4, 3));
    long double upper_a = 1, upper_b = 1;
    if (ok && family == 3) {
        upper_a = fmaxl(1, positive_sum(source_norm_bound(z), source_norm_bound(z + 1)));
        upper_b = fmaxl(1, positive_sum(source_norm_bound(z + 2), source_norm_bound(z + 3)));
    } else if (ok) {
        upper_a = fmaxl(1, source_norm_bound(z));
        upper_b = family == 2 ?
            fmaxl(1, positive_sum(source_norm_bound(z + 1), source_norm_bound(z + 2))) :
            fmaxl(1, source_norm_bound(z + 1));
    }
    ok = ok && upper_a < 32 && upper_b < 32 &&
        (degree != SIZE_MAX || (radius > 0 && radius < 0.5L));
    long double majorant = 1, tail = INFINITY;
    bool converged = false;
    if (ok) {
        bool initialised = selected->initialise(&plan, family);
        if (!initialised && family == 3) {
            ok = third_convolution(z, degree, radius, upper_a, upper_b, working, &sum, &tail);
            converged = ok;
        } else {
            ok = initialised;
            for (unsigned k = 0; ok && k < 4; ++k) ok = replace(state + k, small(k == 0, working));
            if (ok) ok = replace(&sum, small(1, working));
        }
    }
    for (size_t n = 0; ok && !converged && n < 65536; ++n) {
        enclosure_t next[4] = {0};
        ok = selected->advance(&plan, state, n, next) && replace(&sum, binary(&sum, next, false, working));
        for (unsigned k = 0; k < 4; ++k) {
            if (ok) { clear(state + k); state[k] = next[k]; }
            else clear(next + k);
        }
        if (!ok) break;
        if (n + 1 == degree) { tail = 0; converged = true; break; }
        if (degree != SIZE_MAX) continue;
        long double first = positive_quotient(positive_sum(n, upper_a), n + 1);
        long double second = positive_quotient(positive_sum(n, upper_b), n + 1);
        majorant = positive_product(majorant, positive_product(radius, positive_product(first, second)));
        first = positive_sum(1, positive_quotient(upper_a - 1, n + 2));
        second = positive_sum(1, positive_quotient(upper_b - 1, n + 2));
        long double ratio = positive_product(radius, positive_product(first, second));
        if (ratio < 0.875L) {
            long double distance = (1 - ratio) * (1 - 0x1p-60L);
            tail = positive_quotient(positive_product(majorant, ratio), distance);
            long double goal = positive_product(norm_bound(&sum.value), power_bound(-(__int128)precision - 64));
            if (tail < goal) { converged = true; break; }
        }
    }
    numf_t *answer[2] = {0};
    if (ok && converged) {
        answer[0] = numf_clone(sum.value.part[0]);
        answer[1] = sum.value.part[1] ? numf_clone(sum.value.part[1]) : numf_small(0, working);
        ok = answer[0] && answer[1];
    } else ok = false;
    long double total_error = positive_sum(sum.error, tail);
    for (unsigned k = 0; k < selected->count; ++k) clear(z + k);
    for (unsigned k = 0; k < 4; ++k) clear(state + k);
    clear(&sum); clear(&plan.a); clear(&plan.c); clear(&plan.b); clear(&plan.d);
    clear(&plan.x); clear(&plan.y); clear(&plan.omega);
    if (!ok || !isfinite(total_error)) {
        int failure = errno == ENOMEM || errno == EOVERFLOW || errno == EINVAL ? errno : ERANGE;
        numf_clear(answer, 2); errno = failure; return false;
    }
    int exponent = 0;
    if (total_error) frexpl(total_error, &exponent);
    result[0] = answer[0]; result[1] = answer[1];
    *error = total_error ? exponent : INT64_MIN;
    errno = original_errno;
    return true;
}
