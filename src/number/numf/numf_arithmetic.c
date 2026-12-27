/**
 * @file numf_arithmetic.c
 * @brief Finite basic arithmetic and real roots with one exact final rounding decision.
 *
 * Immutable dyadic views feed the existing exact integer kernels. Widely separated additions retain only
 * a proved rounding-tail direction; they never allocate an integer proportional to an unbounded exponent
 * gap. Exact binary64 error-free operations provide the initial double-double fast path. General operands
 * use word arithmetic without reducing requested precision or changing the finite exponent policy.
 * Equal-width and rectangular products share bounded upper-word kernels and a single rounding certificate.
 * Fused pairs combine complete exact products before allocating and rounding one floating result.
 * Wide square roots round a normalised integer prefix directly, completing its exact remainder only
 * at ambiguous halfway boundaries rather than constructing general integer intermediates.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "qfloat-t.h"
#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"

/* Exact native-word coefficients enter the quotient kernel through canonical borrowed views. */
numf_t *numf_word_quotient(uint64_t numerator, uint64_t denominator, size_t precision)
{
    if (!denominator) { errno = EDOM; return NULL; }
    if (!num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    if (!numerator) return numf_small(0, precision);
    unsigned a_shift = (unsigned)__builtin_ctzll(numerator), b_shift = (unsigned)__builtin_ctzll(denominator);
    numerator >>= a_shift;
    denominator >>= b_shift;
    numf_view_t a = {.words = &numerator, .count = 1, .scale = a_shift};
    numf_view_t b = {.words = &denominator, .count = 1, .scale = b_shift};
    return numf_binary_views(&a, &b, NUMF_DIVIDE, precision);
}

/* Accumulate complete signed dyadics on one bounded common integer grid, then round only their difference. */
int numf_sum_work(const numf_t *const *sources, size_t count, size_t precision, numf_t **result)
{
    if ((!sources && count) || !result || !num_precision_valid(precision)) { errno = EINVAL; return -1; }
    if (count > 8192) return 0;
    int64_t common = INT64_MAX;
    __int128 top = INT64_MIN;
    for (size_t i = 0; i < count; ++i) {
        if (!sources[i]) continue;
        numf_view_t view;
        if (!numf_borrow(sources[i], &view)) return -1;
        if (!view.count) continue;
        if (view.scale < common) common = view.scale;
        __int128 exponent = numf_top(sources[i]);
        if (exponent > top) top = exponent;
    }
    if (top == INT64_MIN) {
        numf_t *zero = numf_small(0, precision);
        if (!zero) return -1;
        *result = zero; return 1;
    }
    unsigned allowance = count ? 65u - (unsigned)__builtin_clzll(count) : 1;
    __int128 span = top - common + allowance;
    if (span > 65536) return 0;
    /* A word shift may write one zero carry above its significant result. */
    size_t capacity = (size_t)((span + 63) / 64) + 1;
    uint64_t local[3072], *storage = capacity <= 1024 ? local : malloc(3 * capacity * sizeof(*storage));
    if (!storage) return -1;
    uint64_t *positive = storage, *negative = storage + capacity, *term = negative + capacity;
    memset(positive, 0, 2 * capacity * sizeof(*storage));
    bool ok = true;
    for (size_t i = 0; ok && i < count; ++i) {
        if (!sources[i]) continue;
        numf_view_t view;
        if (!numf_borrow(sources[i], &view)) { ok = false; break; }
        if (!view.count) continue;
        size_t added = (size_t)((__int128)view.scale - common);
        size_t used = num_integer_shift_left_span(term, view.words, view.count, added);
        memset(term + used, 0, (capacity - used) * sizeof(*term));
        if (num_integer_accumulate_words(view.negative ? negative : positive, term, capacity, false)) {
            errno = EOVERFLOW; ok = false;
        }
    }
    size_t a = capacity, b = capacity;
    while (a && !positive[a - 1]) --a;
    while (b && !negative[b - 1]) --b;
    numf_view_t left = {.words = positive, .count = a, .scale = common, .precision = precision};
    numf_view_t right = {.words = negative, .count = b, .scale = common, .precision = precision};
    numf_t *sum = ok ? numf_binary_views(&left, &right, NUMF_SUBTRACT, precision) : NULL;
    if (storage != local) free(storage);
    if (!sum) return -1;
    *result = sum; return 1;
}

static size_t significant_bits(const numf_view_t *view)
{
    return view->count ? (view->count - 1) * 64 + 64 - (unsigned)__builtin_clzll(view->words[view->count - 1]) : 0;
}

/* Four exact partial products retain both middle-word carries before dropping126 low bits. */
#if !defined(MARS_NUMF_PAIR_NATIVE)
unsigned __int128 numf_grid_product_126(unsigned __int128 left, unsigned __int128 right)
{
    uint64_t a0 = (uint64_t)left, a1 = (uint64_t)(left >> 64);
    uint64_t b0 = (uint64_t)right, b1 = (uint64_t)(right >> 64);
    unsigned __int128 p00 = (unsigned __int128)a0 * b0;
    unsigned __int128 p01 = (unsigned __int128)a0 * b1, p10 = (unsigned __int128)a1 * b0;
    unsigned __int128 middle = (p00 >> 64) + (uint64_t)p01 + (unsigned __int128)(uint64_t)p10;
    unsigned __int128 high = (unsigned __int128)a1 * b1 + (p01 >> 64) + (p10 >> 64) + (middle >> 64);
    return (high << 2) | ((uint64_t)middle >> 62);
}
#endif

/* Bounded source magnitudes prevent either native shift from exceeding four scratch words. */
static bool grid_magnitude(const numf_view_t *source, unsigned fractional, uint64_t words[4], size_t capacity)
{
    if (!source) {
        errno = EINVAL;
        return false;
    }
    if (!source->count) {
        return true;
    }
    if ((__int128)source->scale + significant_bits(source) > 2) {
        errno = EOVERFLOW;
        return false;
    }
    number_integer_view_t view = {.words = source->words, .count = source->count};
    __int128 shift = (__int128)source->scale + fractional;
    if (shift > SIZE_MAX || -shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    size_t count = shift < 0 ?
        num_integer_shift_right_words(words, &view, (size_t)-shift, NULL, NULL) :
        num_integer_shift_left_words(words, &view, (size_t)shift);
    if (count == SIZE_MAX || count > capacity) {
        if (count != SIZE_MAX)
            errno = EOVERFLOW;
        return false;
    }
    return true;
}

/* The public work interface retains transactional output while both grids share capture validation. */
bool numf_grid_magnitude_126(const numf_view_t *source, unsigned __int128 *value)
{
    if (!value) {
        errno = EINVAL;
        return false;
    }
    uint64_t words[4] = {0};
    if (!grid_magnitude(source, 126, words, 2))
        return false;
    *value = (unsigned __int128)words[0] | (unsigned __int128)words[1] << 64;
    return true;
}

/* The wider three-word grid shares the same exact source shift and validation. */
bool numf_grid_magnitude_160(const numf_view_t *source, uint64_t value[3])
{
    if (!value) {
        errno = EINVAL;
        return false;
    }
    uint64_t words[4] = {0};
    if (!grid_magnitude(source, 160, words, 3))
        return false;
    memcpy(value, words, 3 * sizeof(*value));
    return true;
}

/* Three-word operands use one full exact product, including source/output aliasing. */
bool numf_grid_product_160(uint64_t output[3], const uint64_t left[3], const uint64_t right[3])
{
    uint64_t product[6] = {0};
    if (left[2] && right[2]) {
        /* Each multiply-add is at most(2^64-1)^2+2*(2^64-1)=2^128-1.
         * Fixed three-word work needs neither general multiplication dispatch nor scratch owners. */
        for (unsigned row = 0; row < 3; ++row) {
            uint64_t carry = 0;
            for (unsigned column = 0; column < 3; ++column) {
                unsigned __int128 sum = (unsigned __int128)left[row] * right[column] +
                                        product[row + column] + carry;
                product[row + column] = sum;
                carry = sum >> 64;
            }
            product[row + 3] = carry;
        }
    } else {
        size_t left_count = left[2] ? 3 : left[1] ? 2 : left[0] != 0;
        size_t right_count = right[2] ? 3 : right[1] ? 2 : right[0] != 0;
        if (num_integer_product_span(product, left, left_count, right, right_count) == SIZE_MAX)
            return false;
    }
    for (unsigned word = 0; word < 3; ++word)
        output[word] = product[word + 2] >> 32 | product[word + 3] << 32;
    return true;
}

static bool exponent_difference(int64_t a, int64_t b, int64_t *result)
{
    if (__builtin_sub_overflow(a, b, result)) {
        errno = EOVERFLOW;
        return false;
    }
    return true;
}

/* Radius is below one eighth of the target spacing, including the smaller spacing below a binade.
 * For an inexact centre, the only nearby rounding boundary is the discarded-bit midpoint. Its
 * distance exceeds 2^error_bit if the intervening bits differ from the midpoint-side extension.
 * Canonical significands are odd: the strict comparison excludes equality at radius one, and
 * a sub-unit radius cannot reach a midpoint unless exactly one source bit would be discarded. */
static bool rounding_interior(const numf_view_t *view, size_t bits, size_t precision, unsigned error_bits)
{
    __int128 dropped = (__int128)bits - precision;
    __int128 error_bit = (__int128)bits - view->precision + error_bits;
    if (error_bit >= dropped - 2)
        return false;
    if (dropped <= 0)
        return true;
    if (dropped == 1)
        return false;
    if (error_bit < 0)
        return true;
    size_t halfway = (size_t)dropped - 1;
    bool above = (view->words[halfway / 64] >> (halfway % 64)) & 1;
    size_t first = error_bit > 0 ? (size_t)error_bit : 1;
    while (first < halfway) {
        unsigned offset = first % 64;
        size_t length = halfway - first;
        if (length > 64 - offset)
            length = 64 - offset;
        uint64_t mask = length == 64 ? UINT64_MAX : ((UINT64_C(1) << length) - 1) << offset;
        uint64_t retained = view->words[first / 64] & mask;
        if (above ? retained != 0 : retained != mask)
            return true;
        first += length;
    }
    return false;
}

/* Convert absolute certificates with the approximation's own precision before the shared endpoint check. */
int numf_round_absolute(const numf_t *value, __int128 error, size_t precision, numf_t **result)
{
    numf_view_t view;
    if (!result || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (!numf_borrow(value, &view))
        return -1;
    if (error < INT64_MIN || error > INT64_MAX) {
        errno = EOVERFLOW;
        return -1;
    }
    if (!view.count)
        return 0;
    __int128 top = (__int128)view.scale + significant_bits(&view);
    __int128 allowance = error - top + view.precision;
    if (allowance > UINT_MAX)
        return 0;
    return numf_round_relative(value, allowance < 0 ? 0 : (unsigned)allowance, precision, result);
}

/* The caller supplies the mathematical error bound; exact dyadic endpoints decide rounding. */
int numf_round_relative(const numf_t *value, unsigned error_bits, size_t precision, numf_t **result)
{
    numf_view_t view;
    if (!result || !num_precision_valid(precision) || !numf_borrow(value, &view)) {
        errno = EINVAL;
        return -1;
    }
    if (!view.count || view.precision <= (size_t)error_bits + 2)
        return 0;
    size_t bits = significant_bits(&view);
    __int128 error = (__int128)view.scale + bits - view.precision + error_bits;
    if (error < INT64_MIN || error > INT64_MAX) {
        errno = EOVERFLOW;
        return -1;
    }
    if (rounding_interior(&view, bits, precision, error_bits)) {
        numf_t *rounded = numf_from_words(view.words, view.count, view.scale, view.negative, precision);
        if (!rounded)
            return -1;
        *result = rounded;
        return 1;
    }
    int64_t scale = view.scale < error ? view.scale : (int64_t)error;
    size_t x_shift = (size_t)((__int128)view.scale - scale), e_shift = (size_t)(error - scale);
    if (view.count <= 2 && x_shift < 128 && significant_bits(&view) + x_shift <= 127 && e_shift < 127) {
        unsigned __int128 centre = view.words[0];
        if (view.count == 2)
            centre |= (unsigned __int128)view.words[1] << 64;
        centre <<= x_shift;
        unsigned __int128 radius = (unsigned __int128)1 << e_shift;
        unsigned __int128 low = centre - radius, high = centre + radius;
        uint64_t lower[2] = {(uint64_t)low, low >> 64}, upper[2] = {(uint64_t)high, high >> 64};
        return numf_round_interval_words(lower, upper, 2, scale, view.negative, precision, result);
    }
    size_t capacity = view.count + x_shift / 64 + 2;
    if (capacity > SIZE_MAX / sizeof(uint64_t) / 4) {
        errno = EOVERFLOW;
        return -1;
    }
    uint64_t local[256], *storage = capacity <= 64 ? local : malloc(4 * capacity * sizeof(uint64_t));
    if (!storage)
        return -1;
    memset(storage, 0, 4 * capacity * sizeof(uint64_t));
    uint64_t *centre = storage, *radius = centre + capacity, *lower = radius + capacity, *upper = lower + capacity;
    number_integer_view_t source = {.words = view.words, .count = view.count};
    size_t nc = num_integer_shift_left_words(centre, &source, x_shift);
    radius[e_shift / 64] = UINT64_C(1) << (e_shift % 64);
    number_integer_view_t x = {.words = centre, .count = nc};
    number_integer_view_t delta = {.words = radius, .count = e_shift / 64 + 1};
    bool negative;
    size_t nl = num_integer_sum_words(lower, &x, &delta, true, &negative);
    size_t nu = num_integer_sum_words(upper, &x, &delta, false, &negative);
    int status = nl != SIZE_MAX && nu != SIZE_MAX ?
        numf_round_interval_words(lower, upper, nu, scale, view.negative, precision, result) : -1;
    if (storage != local)
        free(storage);
    return status;
}

static numf_t *capture_integer(number_t integer, int64_t scale, bool negative, size_t precision)
{
    number_integer_view_t view;
    return num_integer_borrow(&integer, &view) ?
        numf_from_words(view.words, view.count, scale, negative, precision) : NULL;
}

static number_t shifted(number_t value, uint64_t shift)
{
    if (shift > LONG_MAX) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    return number_shl_floor(value, (long)shift);
}

/* Canonical finite spans share exact identity checks. Direct short comparisons avoid a library
 * scan; the remaining middle span is inspected only after both end words agree. */
static bool same_significand(const numf_view_t *a, const numf_view_t *b)
{
    if (a->count != b->count) return false;
    if (a->words == b->words) return true;
    size_t count = a->count;
    if (!count) return true;
    if (a->words[0] != b->words[0] || a->words[count - 1] != b->words[count - 1]) return false;
    if (count <= 2) return true;
    if (count <= 4) return a->words[1] == b->words[1] && a->words[count - 2] == b->words[count - 2];
    return !memcmp(a->words + 1, b->words + 1, (count - 2) * sizeof(*a->words));
}

/* Scalar and Cartesian captures share exact alignment and signed accumulation before owner allocation. */
static int sum_exact_views(const numf_view_t *a, const numf_view_t *b, bool subtract,
                            uint64_t *work, size_t capacity, numf_view_t *result)
{
    bool b_negative = b->negative != subtract;
    if (!a->count || !b->count) {
        *result = a->count ? *a : *b;
        result->negative = a->count ? a->negative : b->count ? b_negative : a->negative && b_negative;
        return 1;
    }
    if (a->scale == b->scale && same_significand(a, b)) {
        if (a->negative == b_negative && a->scale == INT64_MAX) { errno = EOVERFLOW; return -1; }
        *result = *a;
        if (a->negative != b_negative) {
            result->count = 0; result->scale = 0; result->negative = false;
        } else {
            ++result->scale;
        }
        return 1;
    }
    const numf_view_t *large_scale = a->scale >= b->scale ? a : b;
    uint64_t difference = a->scale >= b->scale ? (uint64_t)a->scale - (uint64_t)b->scale :
                                                (uint64_t)b->scale - (uint64_t)a->scale;
    if (large_scale->count > capacity || difference / 64 > capacity - large_scale->count)
        return 0;
    size_t shifted_capacity = large_scale->count + difference / 64 + (difference % 64 != 0);
    size_t unshifted_count = large_scale == a ? b->count : a->count;
    size_t result_capacity = (shifted_capacity > unshifted_count ? shifted_capacity : unshifted_count) + 1;
    if (shifted_capacity > capacity || result_capacity > capacity - shifted_capacity)
        return 0;
    number_integer_view_t x = {.words = a->words, .count = a->count, .negative = a->negative};
    number_integer_view_t y = {.words = b->words, .count = b->count, .negative = b_negative};
    number_integer_view_t *shift_view = large_scale == a ? &x : &y;
    size_t count = difference ? num_integer_shift_left_words(work, shift_view, difference) : shift_view->count;
    if (count == SIZE_MAX) return -1;
    if (difference) shift_view->words = work;
    shift_view->count = count;
    bool negative;
    count = num_integer_sum_words(work + shifted_capacity, &x, &y, false, &negative);
    if (count == SIZE_MAX) return -1;
    *result = (numf_view_t){.words = work + shifted_capacity, .count = count,
        .scale = a->scale < b->scale ? a->scale : b->scale, .negative = negative};
    return 1;
}

/* Both coordinates share the exact scalar rules within one owning-module call. */
int numf_sum_exact_pair_views(const numf_view_t sources[4], bool subtract,
                               uint64_t *work, size_t capacity, numf_view_t result[2])
{
    int status = sum_exact_views(sources, sources + 2, subtract, work, capacity, result);
    return status > 0 ? sum_exact_views(sources + 1, sources + 3, subtract,
                                        work ? work + capacity : NULL, capacity, result + 1) : status;
}

/* General exponent gaps retain their automatic alignment storage outside the fused neighbour path. */
static __attribute__((noinline)) numf_t *sum_separated(const numf_view_t *a, const numf_view_t *b,
                                                       bool subtract, size_t precision)
{
    bool b_negative = b->negative != subtract;
    const numf_view_t *large_scale = a->scale >= b->scale ? a : b;
    uint64_t difference = a->scale >= b->scale ? (uint64_t)a->scale - (uint64_t)b->scale :
                                                (uint64_t)b->scale - (uint64_t)a->scale;
    if (difference > precision + 4 && difference > significant_bits(a) + significant_bits(b) + precision + 4) {
        bool negative = large_scale == a ? a->negative : b_negative;
        int tail = a->negative == b_negative ? 1 : -1;
        return numf_round_tail(large_scale->words, large_scale->count, large_scale->scale,
                               negative, precision, tail);
    }
    size_t shifted_capacity = large_scale->count + difference / 64 + (difference % 64 != 0);
    size_t unshifted_count = large_scale == a ? b->count : a->count;
    size_t result_capacity = (shifted_capacity > unshifted_count ? shifted_capacity : unshifted_count) + 1;
    if (result_capacity > SIZE_MAX / sizeof(uint64_t) - shifted_capacity) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t capacity = shifted_capacity + result_capacity;
    uint64_t local[192], *work = capacity <= 192 ? local : malloc(capacity * sizeof(uint64_t));
    if (!work)
        return NULL;
    numf_view_t exact;
    numf_t *value = sum_exact_views(a, b, subtract, work, capacity, &exact) > 0 ?
        numf_from_words(exact.words, exact.count, exact.scale, exact.negative, precision) : NULL;
    if (work != local)
        free(work);
    return value;
}

static numf_t *sum_words(const numf_view_t *a, const numf_view_t *b, bool subtract, size_t precision)
{
    uint64_t difference = a->scale >= b->scale ? (uint64_t)a->scale - (uint64_t)b->scale :
                                                (uint64_t)b->scale - (uint64_t)a->scale;
    bool b_negative = b->negative != subtract;
    bool opposite = a->negative != b_negative;
    if (a->count == b->count && a->count <= 128 && difference && difference < 64) {
        bool left_high = a->scale >= b->scale;
        return numf_sum_shifted_views(left_high ? a : b, left_high ? b : a, (unsigned)difference,
                                       opposite, left_high ? a->negative : b_negative, precision);
    }
    return sum_separated(a, b, subtract, precision);
}

static numf_t *sum(const numf_view_t *a, const numf_view_t *b, bool subtract, size_t precision)
{
    bool b_negative = b->negative != subtract;
    if (!a->count && !b->count)
        return numf_from_words(NULL, 0, 0, a->negative && b_negative, precision);
    if (!a->count)
        return numf_from_words(b->words, b->count, b->scale, b_negative, precision);
    if (!b->count)
        return numf_from_words(a->words, a->count, a->scale, a->negative, precision);
    return sum_words(a, b, subtract, precision);
}

static numf_t *add(const numf_view_t *a, const numf_view_t *b, size_t precision)
{
    return sum(a, b, false, precision);
}

static numf_t *subtract(const numf_view_t *a, const numf_view_t *b, size_t precision)
{
    return sum(a, b, true, precision);
}

/* Every bounded product shares the same interval certificate and single accepted owning result. */
static int round_upper_product(uint64_t *lower, size_t used, unsigned position, uint64_t radius,
                                __int128 scale, bool negative, size_t precision, numf_t **result)
{
    if (scale < INT64_MIN || scale > INT64_MAX - (__int128)used * 64)
        return 0;
    size_t significant = used;
    while (significant && !lower[significant - 1])
        --significant;
    if (significant) {
        size_t bits = (significant - 1) * 64 + 64 - (unsigned)__builtin_clzll(lower[significant - 1]);
        size_t base = precision + position * 64;
        if (bits > base && bits - base <= 128) {
            unsigned dropped = (unsigned)(bits - base);
            unsigned __int128 tail = lower[position];
            if (dropped > 64)
                tail |= (unsigned __int128)lower[position + 1] << 64;
            unsigned __int128 half = (unsigned __int128)1 << (dropped - 1);
            tail &= half | (half - 1);
            if (radius < half && (tail > half || tail + radius < half)) {
                *result = numf_round_scaled_words(lower, significant, scale, negative, precision, 0);
                return *result ? 1 : -1;
            }
        }
    }
    uint64_t upper[used + 1];
    memcpy(upper, lower, used * sizeof(*upper));
    lower[used] = upper[used] = 0;
    uint64_t previous = upper[position];
    upper[position] += radius;
    if (upper[position] < previous) {
        size_t i = position + 1;
        while (!++upper[i])
            ++i;
    }
    return numf_round_interval_words(lower, upper, used + 1, (int64_t)scale, negative, precision, result);
}

/* Split A above its lowest n words. On the retained B^(n-1) grid, the high product
 * gains one low zero word. The shared recursive corner retains one further guard
 * word: discarding it leaves a deficit below four units, including truncation. */
static int multiply_rectangular_upper(const numf_view_t *a, const numf_view_t *b, __int128 scale,
                                       bool negative, size_t precision, numf_t **result)
{
    const numf_view_t *longer = a->count > b->count ? a : b;
    const numf_view_t *shorter = a->count > b->count ? b : a;
    size_t count = shorter->count;
    if (count < 32 || count > 96 || longer->count + 1 < 2 * count || longer->count > 2 * count + 1 ||
        !longer->words[count - 1])
        return 0;
    size_t dropped = (count - 1) * 64;
    unsigned margin = 66u - (unsigned)__builtin_clzll(2 * count);
    if (significant_bits(a) + significant_bits(b) < dropped + precision + margin)
        return 0;
    uint64_t high[longer->count + 2], lower[longer->count + 3], corner[count + 2];
    size_t high_count = num_integer_product_span(high + 1, longer->words + count,
                                                  longer->count - count, shorter->words, count);
    if (high_count == SIZE_MAX)
        return -1;
    high[0] = 0;
    ++high_count;
    if (!num_integer_product_block_upper_words(corner, longer->words, shorter->words, count, 2))
        return -1;
    size_t corner_count = count + 1;
    while (corner_count && !corner[corner_count])
        --corner_count;
    number_integer_view_t first = {.words = high, .count = high_count};
    number_integer_view_t second = {.words = corner + 1, .count = corner_count};
    bool sum_negative;
    size_t used = num_integer_sum_words(lower, &first, &second, false, &sum_negative);
    if (used == SIZE_MAX)
        return -1;
    return round_upper_product(lower, used, 0, 4, scale + dropped, negative, precision, result);
}

/* Short upper products retain one guard word with a2*n-unit deficit; the overlapping wider
 * block retains two or three guard words with a three-word-unit deficit. Identical endpoints prove rounding.
 * A close midpoint or an exceptional wide scale retains the ordinary complete product. */
static int multiply_upper(const numf_view_t *a, const numf_view_t *b, __int128 scale,
                           bool negative, size_t precision, numf_t **result)
{
    size_t count = a->count > b->count ? a->count : b->count;
    if (count < 16 || count > NUM_INTEGER_UPPER_PRODUCT_WORDS)
        return 0;
    if (count - a->count > 1 || count - b->count > 1)
        return multiply_rectangular_upper(a, b, scale, negative, precision, result);
    numf_view_t aligned_a = *a, aligned_b = *b;
    uint64_t aligned[count != a->count || count != b->count ? count : 1];
    if (a->count != b->count) {
        numf_view_t *shorter = a->count < b->count ? &aligned_a : &aligned_b;
        aligned[0] = 0;
        memcpy(aligned + 1, shorter->words, shorter->count * sizeof(*aligned));
        shorter->words = aligned;
        shorter->count = count;
        scale -= 64;
        a = &aligned_a;
        b = &aligned_b;
    }
    bool block = count >= 32;
    unsigned guards = block ? 2 : 1;
    size_t bits = significant_bits(a) + significant_bits(b);
    size_t margin = block ? 81 : 17;
    size_t discarded = (count - guards) * 64;
    if (block && bits < discarded + precision + margin) {
        ++guards;
        discarded -= 64;
    }
    if (bits < discarded + precision + margin)
        return 0;
    scale += discarded;
    if (scale < INT64_MIN || scale > INT64_MAX - (__int128)(count + guards) * 64)
        return 0;
    uint64_t lower[count + 4];
    if (block) {
        if (!num_integer_product_block_upper_words(lower, a->words, b->words, count, guards))
            return -1;
    } else
        num_integer_product_upper_words(lower, a->words, b->words, count);
    return round_upper_product(lower, count + guards, block ? 1 : 0, block ? 3 : 2 * count,
                                  scale, negative, precision, result);
}

static numf_t *multiply_words(const numf_view_t *a, const numf_view_t *b, size_t precision)
{
    bool negative = a->negative != b->negative;
    __int128 scale = (__int128)a->scale + b->scale;
    /* Independently captured equal significands admit the square kernel at every width.
     * Retain each scale and sign: opposite signs or different binary exponents still multiply normally. */
    bool square = same_significand(a, b);
    numf_view_t shared;
    if (square && a->count >= 16 && a->words != b->words) {
        shared = *b;
        shared.words = a->words;
        b = &shared;
    }
    numf_t *bounded = NULL;
    int status = multiply_upper(a, b, scale, negative, precision, &bounded);
    if (status)
        return bounded;
    size_t capacity = a->count + b->count;
    if (capacity > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return NULL;
    }
    uint64_t local[128], *work = capacity <= 128 ? local : malloc(capacity * sizeof(uint64_t));
    if (!work)
        return NULL;
    size_t count = num_integer_product_span(work, a->words, a->count, square ? a->words : b->words, b->count);
    numf_t *value = count != SIZE_MAX ? numf_round_scaled_words(work, count, scale, negative, precision, 0) : NULL;
    if (work != local)
        free(work);
    return value;
}

static numf_t *multiply(const numf_view_t *a, const numf_view_t *b, size_t precision)
{
    if (!a->count || !b->count)
        return numf_from_words(NULL, 0, 0, a->negative != b->negative, precision);
    return multiply_words(a, b, precision);
}

static bool ratio_exponent(number_t a, number_t b, size_t a_bits, size_t b_bits, int64_t *exponent)
{
    int64_t difference = (int64_t)a_bits - (int64_t)b_bits;
    number_t aligned = difference >= 0 ? shifted(b, (uint64_t)difference) : shifted(a, (uint64_t)-difference);
    if (!num_is_valid(aligned))
        return false;
    int comparison = difference >= 0 ? num_cmp(a, aligned) : num_cmp(aligned, b);
    *exponent = difference + (comparison >= 0);
    num_destroy(&aligned);
    return true;
}

static numf_t *divide_word(const numf_view_t *a, const numf_view_t *b, __int128 binary_scale, size_t precision)
{
    return numf_divide_word(a->words[0], b->words[0], binary_scale, a->negative != b->negative, precision);
}

/* B=2^64, U<D<B^2 and D>=B^2/2. Set L=B+m<=B^2/(d1+1), with deficit at most one.
 * k=floor(u1*L/B) underestimates U*B/D by less than eight. The exact upper residual
 * R=floor((U*B-k*D)/B) is therefore below 8*B. A second application of L gives
 * k*B+floor(R*L/B), a lower bound on U*B^2/D with deficit below 32:
 * R*(B^2/D-L/B) < 8*(B-D/(d1+1))+8*D/B^2 < 24; the omitted word adds <2,
 * and flooring adds <1. An interval wholly on one side of a midpoint decides rounding directly;
 * otherwise an exact four-word cross product compares against that single midpoint. There is no
 * second hardware divide or need to construct the complete low remainder. */
static void pair_product(uint64_t product[4], unsigned __int128 left, unsigned __int128 right)
{
    uint64_t m0 = left, m1 = left >> 64, d0 = right, d1 = right >> 64;
    unsigned __int128 p0 = (unsigned __int128)m0 * d0, p1 = (unsigned __int128)m0 * d1;
    unsigned __int128 p2 = (unsigned __int128)m1 * d0;
    unsigned __int128 middle = (p0 >> 64) + (uint64_t)p1 + (unsigned __int128)(uint64_t)p2;
    unsigned __int128 product_high = (p1 >> 64) + (p2 >> 64) + (unsigned __int128)m1 * d1 + (middle >> 64);
    product[0] = p0;
    product[1] = middle;
    product[2] = product_high;
    product[3] = product_high >> 64;
}

bool numf_divide_fraction_midpoint(unsigned __int128 numerator, unsigned __int128 divisor,
                                   unsigned __int128 rounded, size_t precision)
{
    uint64_t product[4];
    pair_product(product, 2 * rounded + 1, divisor);
    /* precision+1 lies in [65,121]; the low whole word is zero. */
    unsigned part = (unsigned)precision - 63;
    uint64_t low = numerator, high = numerator >> 64;
    uint64_t shifted[4] = {0, low << part, high << part | low >> (64 - part), high >> (64 - part)};
    int order = 0;
    for (size_t i = 4; i-- > 0 && !order;)
        order = (shifted[i] > product[i]) - (shifted[i] < product[i]);
    return order > 0 || (!order && (rounded & 1));
}

#if !defined(MARS_NUMF_PAIR_NATIVE)
static unsigned __int128 fraction_pair_lower(unsigned __int128 u, unsigned __int128 d, uint64_t *reciprocal)
{
    uint64_t high = d >> 64, low = d;
    uint64_t inverse = high == UINT64_MAX ? 0 :
        num_integer_divide_digit(~(high + 1), UINT64_MAX, high + 1).quotient;
    uint64_t first = (uint64_t)(u >> 64) + (uint64_t)(((u >> 64) * inverse) >> 64);
    unsigned __int128 low_product = (unsigned __int128)first * low;
    unsigned __int128 upper_product = (unsigned __int128)first * high + (low_product >> 64);
    unsigned __int128 residual = u - upper_product - ((uint64_t)low_product != 0);
    unsigned __int128 second = residual +
        (((unsigned __int128)(uint64_t)residual * inverse) >> 64) + (residual >> 64) * inverse;
    *reciprocal = inverse;
    return ((unsigned __int128)first << 64) + second;
}

/* The numerical kernel retains no exponent, sign, owner or publication arguments. */
unsigned __int128 numf_divide_fraction_pair(unsigned __int128 u, unsigned __int128 d, size_t precision)
{
    uint64_t inverse;
    unsigned __int128 lower = fraction_pair_lower(u, d, &inverse);
    unsigned dropped = 128 - (unsigned)precision;
    uint64_t remainder = (uint64_t)lower & (UINT64_MAX >> (64 - dropped));
    uint64_t halfway = UINT64_C(1) << (dropped - 1);
    unsigned __int128 rounded = lower >> dropped;
    bool increment = remainder > halfway;
    if (!increment && remainder + 32 >= halfway)
        increment = numf_divide_fraction_midpoint(u, d, rounded, precision);
    return rounded + increment;
}

/* The approximate quotient has deficit below32. Its exact residual R is therefore below32*D.
 * L=B+inverse is below B^3/D by less than5. Dropping R's low word and multiplying its high
 * words by L underestimates R/D by less than162/B<1, so one final subtraction suffices. */
unsigned __int128 numf_divide_fraction_full(unsigned __int128 u, unsigned __int128 d, uint64_t remainder[2])
{
    uint64_t inverse, product[4];
    unsigned __int128 quotient = fraction_pair_lower(u, d, &inverse);
    pair_product(product, quotient, d);
    unsigned __int128 low_product = (unsigned __int128)product[1] << 64 | product[0];
    unsigned __int128 high_product = (unsigned __int128)product[3] << 64 | product[2];
    unsigned __int128 residual = -low_product;
    uint64_t high = (uint64_t)(u - high_product - (low_product != 0));
    uint64_t middle = residual >> 64;
    unsigned __int128 folded = (unsigned __int128)high * inverse + middle +
                                 (((unsigned __int128)middle * inverse) >> 64);
    uint64_t correction = high + (uint64_t)(folded >> 64);
    unsigned __int128 correction_low = (unsigned __int128)correction * (uint64_t)d;
    unsigned __int128 correction_high = (unsigned __int128)correction * (uint64_t)(d >> 64) +
                                         (correction_low >> 64);
    unsigned __int128 subtrahend = correction_high << 64 | (uint64_t)correction_low;
    high -= (uint64_t)(correction_high >> 64) + (residual < subtrahend);
    residual -= subtrahend;
    quotient += correction;
    if (high || residual >= d) {
        residual -= d;
        ++quotient;
    }
    remainder[0] = residual;
    remainder[1] = residual >> 64;
    return quotient;
}
#endif

static __attribute__((noinline)) numf_t *divide_pair_exact(unsigned __int128 x, unsigned __int128 y,
                                                          int x_bits, int y_bits, __int128 scale,
                                                          bool negative, size_t precision)
{
    unsigned __int128 u = x << (128 - x_bits), d = y << (128 - y_bits);
    bool extra = u >= d;
    if (extra)
        u -= d;
    uint64_t remainder[2];
    unsigned __int128 quotient = numf_divide_fraction_full(u, d, remainder);
    unsigned __int128 residual = (unsigned __int128)remainder[1] << 64 | remainder[0];
    unsigned drop = 128 - (unsigned)precision + extra;
    unsigned __int128 magnitude = quotient >> drop;
    bool increment;
    if (drop) {
        bool guard = (quotient >> (drop - 1)) & 1;
        bool sticky = residual || (quotient & (((unsigned __int128)1 << (drop - 1)) - 1));
        increment = guard && (sticky || (magnitude & 1));
    } else {
        unsigned __int128 complement = d - residual;
        increment = residual > complement || (residual == complement && (magnitude & 1));
    }
    if (extra)
        magnitude += (unsigned __int128)1 << (precision - 1);
    scale += x_bits - y_bits + extra - (__int128)precision;
    if (increment && ++magnitude == 0)
        return numf_capture_word(1, scale + 128, negative, precision);
    return numf_capture_rounded_pair(magnitude, scale, negative, precision);
}

/* Full-width quotients retain their scratch frame outside the bounded reciprocal path. */
static __attribute__((noinline)) numf_t *divide_pair_full(unsigned __int128 x, unsigned __int128 y,
                                                        int x_bits, int y_bits, __int128 scale,
                                                        bool negative, size_t precision)
{
    uint64_t x_high = x >> 64;
    int exponent = x_bits - y_bits;
    bool above = exponent >= 0 ? x >= y << exponent : x << -exponent >= y;
    exponent += above;
    int shift = (int)precision - exponent;
    /* The shared shift may also write a zero carry above the four significant numerator words. */
    uint64_t input[5] = {0}, quotient[3] = {0}, remainder[2];
    size_t count;
    if (shift >= 0) {
        uint64_t words[2] = {(uint64_t)x, x_high};
        number_integer_view_t view = {.words = words, .count = x_high ? 2 : 1};
        count = num_integer_shift_left_words(input, &view, (size_t)shift);
    } else {
        input[0] = x;
        input[1] = x_high;
        count = x_high ? 2 : 1;
        y <<= -shift;
    }
    /* A precision-bit quotient is non-zero. With a two-word denominator, count is therefore at least two. */
    num_integer_divide_pair_words(quotient, remainder, input, count, y);
    unsigned __int128 rounded = quotient[0] | (unsigned __int128)quotient[1] << 64;
    unsigned __int128 rest = remainder[0] | (unsigned __int128)remainder[1] << 64;
    unsigned __int128 complement = y - rest;
    scale += exponent - (__int128)precision;
    if (rest > complement || (rest == complement && (rounded & 1))) {
        if (++rounded == 0)
            return numf_capture_word(1, scale + 128, negative, precision);
    }
    return numf_capture_rounded_pair(rounded, scale, negative, precision);
}

/* The scaled numerator needs at most precision + denominator_bits, hence at most four words. */
numf_t *numf_divide_pair(unsigned __int128 x, unsigned __int128 y, __int128 scale,
                        bool negative, size_t precision)
{
    uint64_t x_high = x >> 64, y_high = y >> 64;
    int x_bits = x_high ? 128 - __builtin_clzll(x_high) : 64 - __builtin_clzll((uint64_t)x);
    int y_bits = 128 - __builtin_clzll(y_high);
    if (precision > 64 && precision <= 120) {
        unsigned __int128 u = x << (128 - x_bits), d = y << (128 - y_bits);
        bool extra = u >= d;
        if (extra)
            u -= d;
        unsigned __int128 rounded = numf_divide_fraction_pair(u, d, precision - extra);
        if (extra)
            rounded += (unsigned __int128)1 << (precision - 1);
        return numf_capture_rounded_pair(rounded, scale + x_bits - y_bits + extra - precision, negative, precision);
    }
    if (precision > 120 && precision <= 128)
        return divide_pair_exact(x, y, x_bits, y_bits, scale, negative, precision);
    return divide_pair_full(x, y, x_bits, y_bits, scale, negative, precision);
}

static numf_t *divide_pair(const numf_view_t *a, const numf_view_t *b, __int128 binary_scale, size_t precision)
{
    unsigned __int128 x = a->words[0] | (a->count == 2 ? (unsigned __int128)a->words[1] << 64 : 0);
    unsigned __int128 y = b->words[0] | (unsigned __int128)b->words[1] << 64;
    return numf_divide_pair(x, y, binary_scale, a->negative != b->negative, precision);
}

static uint64_t normalised_word(const numf_view_t *value, size_t position, unsigned shift)
{
    if (position >= value->count)
        return 0;
    size_t index = value->count - 1 - position;
    return value->words[index] << shift | (shift && index ? value->words[index - 1] >> (64 - shift) : 0);
}

/* Equal leading words alone need a descending comparison of the remaining exact significands. */
int64_t numf_word_ratio_tail(const numf_view_t *a, const numf_view_t *b,
                             unsigned left_shift, unsigned right_shift, int64_t exponent)
{
    size_t count = a->count > b->count ? a->count : b->count;
    for (size_t i = 1; i < count; ++i) {
        uint64_t left = normalised_word(a, i, left_shift), right = normalised_word(b, i, right_shift);
        if (left != right)
            return exponent + (left > right);
    }
    return exponent + 1;
}

#if defined(MARS_NUMF_PAIR_NATIVE)
_Static_assert(offsetof(numf_view_t, words) == 0 && offsetof(numf_view_t, count) == 8,
               "The native quotient exponent reads the immutable word view only");
#else
/* Distinct leading words settle the exponent without entering the general comparison's loop frame. */
int64_t numf_word_ratio_exponent(const numf_view_t *a, const numf_view_t *b)
{
    uint64_t left = a->words[a->count - 1], right = b->words[b->count - 1];
    unsigned left_shift = (unsigned)__builtin_clzll(left), right_shift = (unsigned)__builtin_clzll(right);
    left <<= left_shift;
    right <<= right_shift;
    if (left_shift && a->count > 1)
        left |= a->words[a->count - 2] >> (64 - left_shift);
    if (right_shift && b->count > 1)
        right |= b->words[b->count - 2] >> (64 - right_shift);
    int64_t exponent = (int64_t)(a->count * 64 - left_shift) - (int64_t)(b->count * 64 - right_shift);
    if (left != right)
        return exponent + (left > right);
    return numf_word_ratio_tail(a, b, left_shift, right_shift, exponent);
}
#endif

static numf_t *divide_prepared(const numf_view_t *a, const numf_view_t *b, __int128 binary_scale,
                               size_t precision, bool bounded, uint64_t propagated_radius, int *status)
{
    *status = -1;
    size_t working = precision + (bounded ? 64 : 0);
    /* A unit over a multiword odd magnitude is strictly inside its leading binade.
     * Its exact exponent needs no aligned leading-word comparison. Unnormalised private
     * views and all other ratios retain the general comparison, including power-of-two ties. */
    bool unit = a->count == 1 && a->words[0] == 1 && b->count > 1 && (b->words[0] & 1);
    int64_t exponent = unit ? 1 - (int64_t)significant_bits(b) : numf_word_ratio_exponent(a, b);
    int64_t shift = (int64_t)working - exponent;
    __int128 result_scale = binary_scale + exponent - (__int128)working;
    if (bounded && (shift < 0 || result_scale < INT64_MIN || result_scale > INT64_MAX)) {
        *status = 0;
        return NULL;
    }
    bool prepared = shift >= 0 && b->count >= 3 && (bounded || b->count <= 16);
    unsigned normalise = prepared ? (unsigned)__builtin_clzll(b->words[b->count - 1]) : 0;
    size_t x_capacity = a->count + (shift > 0 ? (size_t)shift / 64 + 1 : 0) + 1 + prepared;
    size_t y_capacity = b->count + (shift < 0 ? (size_t)-shift / 64 + 1 : 0) + 1;
    size_t q_capacity = (working + 63) / 64 + 1 + 3 * bounded;
    if (y_capacity > SIZE_MAX / sizeof(uint64_t) / 2 ||
        x_capacity > SIZE_MAX / sizeof(uint64_t) - 2 * y_capacity - q_capacity) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t remainder_capacity = bounded ? 0 : y_capacity;
    size_t slots = x_capacity + y_capacity + remainder_capacity + q_capacity;
    /* The bounded local allocation follows the checked live span; moderate precision no longer
     * touches a full four-kilobyte frame. Wider quotients retain the checked heap workspace. */
    uint64_t local[slots <= 512 ? slots : 1];
    uint64_t *storage = slots <= 512 ? local : malloc(slots * sizeof(uint64_t));
    if (!storage)
        return NULL;
    uint64_t *x = storage, *y = x + x_capacity, *remainder = y + y_capacity;
    uint64_t *quotient = remainder + remainder_capacity;
    size_t nx = num_integer_shift_left_span(x, a->words, a->count,
                                           (shift > 0 ? (size_t)shift : 0) + normalise);
    size_t ny = shift < 0 ? num_integer_shift_left_span(y, b->words, b->count, (size_t)-shift) :
                normalise ? num_integer_shift_left_span(y, b->words, b->count, normalise) : b->count;
    const uint64_t *denominator = shift < 0 || normalise ? y : b->words;
    if (prepared)
        x[nx] = 0;
    numf_t *result = NULL;
    if (bounded) {
        bool automatic = nx <= NUM_INTEGER_BOUNDED_DIVIDEND_WORDS &&
                         ny <= NUM_INTEGER_BOUNDED_DIVISOR_WORDS;
        if (!automatic && (ny < 48 || nx < ny || nx - ny < 24)) {
            *status = 0;
            goto finish;
        }
        size_t nq = automatic ? num_integer_divide_bounded_words(quotient, x, nx, denominator, ny) :
            num_integer_divide_bounded_wide_words(quotient, x, nx, denominator, ny);
        if (nq == SIZE_MAX)
            goto finish;
        uint64_t radius = 2 * (nx - ny + 2) + 4;
        size_t quotient_bits = (nq - 1) * 64 + 64 - (unsigned)__builtin_clzll(quotient[nq - 1]);
        const uint64_t half = UINT64_C(1) << 63;
        if (quotient_bits == working &&
            (quotient[0] < half - 1 - propagated_radius || quotient[0] > half + radius + propagated_radius)) {
            /* Exactly one guard word is discarded. The true quotient lies in [Q-radius,Q+1].
             * A caller-proved source uncertainty widens both ends by propagated_radius.
             * Away from the guard midpoint every value in this interval rounds as Q does, even
             * if the interval crosses a retained integer boundary. Near a midpoint, retain the
             * complete endpoint proof below, including exact ties and carries to a new binade. */
            size_t used = nq - 1;
            if (quotient[0] > half) {
                size_t i = 1;
                while (i < nq && !++quotient[i])
                    ++i;
                if (i == nq) {
                    quotient[nq] = 1;
                    ++used;
                }
            }
            result = numf_capture_rounded_words(quotient + 1, used, result_scale + 64,
                                                a->negative != b->negative, precision);
            *status = result ? 1 : -1;
            goto finish;
        }
        /* Source uncertainty needs the expanded enclosure above. An unresolved result retains
         * its caller's ordinary guarded computation rather than dropping that uncertainty. */
        if (propagated_radius) {
            *status = 0;
            goto finish;
        }
        /* The short quotient is an upper bound within two units per digit; the extra unit
         * above Q includes the exact quotient's remaining fractional part. */
        memcpy(x, quotient, nq * sizeof(*x));
        uint64_t original = x[0];
        x[0] -= radius;
        bool borrow = original < radius;
        for (size_t i = 1; borrow && i < nq; ++i) {
            original = x[i];
            x[i] -= 1;
            borrow = !original;
        }
        x[nq] = 0;
        original = quotient[0];
        quotient[0] += 1;
        if (quotient[0] < original) {
            size_t i = 1;
            while (i < nq && !++quotient[i])
                ++i;
            if (i == nq)
                quotient[nq++] = 1;
        }
        *status = numf_round_interval_words(x, quotient, nq, (int64_t)result_scale,
                                             a->negative != b->negative, precision, &result);
        goto finish;
    }
    size_t nq;
    if (prepared)
        nq = num_integer_divide_normalised_words(quotient, x, nx, denominator, ny);
    else {
        number_integer_view_t left = {.words = x, .count = nx};
        number_integer_view_t right = {.words = denominator, .count = ny};
        nq = num_integer_divide_words(quotient, remainder, &left, &right);
    }
    const uint64_t *rest = prepared ? x : remainder;
    if (nq != SIZE_MAX) {
        int order = rest[ny - 1] >> 63;
        for (size_t i = ny; !order && i-- > 0;) {
            uint64_t twice = rest[i] << 1 | (i ? rest[i - 1] >> 63 : 0);
            order = (twice > denominator[i]) - (twice < denominator[i]);
        }
        if (order > 0 || (!order && (quotient[0] & 1))) {
            size_t i = 0;
            while (i < nq && !++quotient[i])
                ++i;
            if (i == nq)
                quotient[nq++] = 1;
        }
        result = numf_capture_rounded_words(quotient, nq, result_scale,
                                            a->negative != b->negative, precision);
        *status = result ? 1 : -1;
    }
finish:
    if (storage != local)
        free(storage);
    return result;
}

/* Keep a proved source-error radius in the quotient's guard word, allocating only an accepted result. */
int numf_quotient_enclosed(const numf_t *numerator, const numf_t *denominator, size_t relative_error_bits,
                            size_t precision, numf_t **result)
{
    if (!numerator || !denominator || !result || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    numf_view_t a, b;
    if (!numf_borrow(numerator, &a) || !numf_borrow(denominator, &b))
        return -1;
    if (!b.count) {
        errno = EDOM;
        return -1;
    }
    if (!a.count || precision < 384 || b.count < 6)
        return 0;
    /* The scaled exact quotient is below 2^(precision+64). Twice its relative error
     * therefore fits this integral radius; one unit also covers sub-unit radii. */
    __int128 power = (__int128)precision + 65 - relative_error_bits;
    if (power >= 62)
        return 0;
    uint64_t radius = UINT64_C(1) << (power > 0 ? (unsigned)power : 0);
    int status;
    numf_t *rounded = divide_prepared(&a, &b, (__int128)a.scale - b.scale, precision, true, radius, &status);
    if (status > 0)
        *result = rounded;
    return status;
}

/* One guard word encloses the triangular quotient error; exact endpoint rounding certifies acceptance. */
static numf_t *divide_general(const numf_view_t *a, const numf_view_t *b, __int128 scale, size_t precision)
{
    /* Equal canonical significands leave an exact power of two. Reject by end words before scanning. */
    if (same_significand(a, b))
        return numf_capture_word(1, scale, a->negative != b->negative, precision);
    int status;
    if (precision >= 384 && b->count >= 6) {
        numf_t *result = divide_prepared(a, b, scale, precision, true, 0, &status);
        if (status)
            return result;
    }
    return divide_prepared(a, b, scale, precision, false, 0, &status);
}

/* A word denominator needs only the retained numerator prefix and one scalar remainder. If the
 * numerator was shifted right, its guard/sticky suffix completes the comparison with half a divisor.
 * An odd divisor leaves a half-integer remainder threshold; an even divisor can have an exact one. */
static numf_t *divide_wide_word(const numf_view_t *a, const numf_view_t *b,
                               __int128 binary_scale, size_t precision)
{
    int64_t exponent = numf_word_ratio_exponent(a, b), shift = (int64_t)precision - exponent;
    size_t capacity = (precision + 63) / 64 + 2;
    if (capacity > SIZE_MAX / (2 * sizeof(uint64_t))) { errno = EOVERFLOW; return NULL; }
    size_t slots = 2 * capacity;
    uint64_t local[slots <= 512 ? slots : 1];
    uint64_t *storage = slots <= 512 ? local : malloc(slots * sizeof(uint64_t));
    if (!storage) return NULL;
    uint64_t *quotient = storage + capacity;
    bool guard = false, sticky = false;
    size_t count;
    if (shift >= 0) {
        count = num_integer_shift_left_span(storage, a->words, a->count, (size_t)shift);
    } else {
        number_integer_view_t source = {.words = a->words, .count = a->count};
        count = num_integer_shift_right_words(storage, &source, (size_t)-shift, &guard, &sticky);
    }
    numf_t *result = NULL;
    if (count == SIZE_MAX) goto finish;
    uint64_t divisor = b->words[0];
    uint64_t remainder = num_integer_divide_word_span(quotient, storage, count, divisor);
    uint64_t complement = divisor - remainder;
    int order = (remainder > complement) - (remainder < complement);
    if (!order && (guard || sticky)) order = 1;
    else if (order < 0 && complement - remainder == 1 && guard) order = sticky ? 1 : 0;
    size_t used = (precision + 63) / 64;
    if (order > 0 || (!order && (quotient[0] & 1))) {
        size_t i = 0;
        while (i < used && !++quotient[i]) ++i;
        if (i == used) quotient[used++] = 1;
    }
    result = numf_capture_rounded_words(quotient, used, binary_scale + exponent - (__int128)precision,
                                        a->negative != b->negative, precision);
finish:
    if (storage != local) free(storage);
    return result;
}

/* A bounded two-word divisor keeps its entire quotient and remainder in automatic spans.
 * Discarded numerator bits accompany a right shift, including the odd-divisor half-integer
 * boundary. This shares the exact remainder rule with wide word division, without preparing
 * a general multiword divisor or constructing numerical temporaries. */
static numf_t *divide_pair_span(const numf_view_t *a, const numf_view_t *b,
                                __int128 binary_scale, size_t precision)
{
    int64_t exponent = numf_word_ratio_exponent(a, b), shift = (int64_t)precision - exponent;
    uint64_t input[10], quotient[6] = {0}, remainder[2];
    bool guard = false, sticky = false;
    number_integer_view_t numerator = {.words = a->words, .count = a->count};
    size_t count = shift >= 0 ? num_integer_shift_left_span(input, a->words, a->count, (size_t)shift) :
        num_integer_shift_right_words(input, &numerator, (size_t)-shift, &guard, &sticky);
    if (count == SIZE_MAX) return NULL;
    unsigned __int128 divisor = (unsigned __int128)b->words[1] << 64 | b->words[0];
    size_t used = num_integer_divide_pair_words(quotient, remainder, input, count, divisor);
    if (used == SIZE_MAX) return NULL;
    unsigned __int128 rest = (unsigned __int128)remainder[1] << 64 | remainder[0];
    unsigned __int128 complement = divisor - rest;
    int order = (rest > complement) - (rest < complement);
    if (!order && (guard || sticky)) order = 1;
    else if (order < 0 && complement - rest == 1 && guard) order = sticky ? 1 : 0;
    if (order > 0 || (!order && (quotient[0] & 1))) {
        size_t i = 0;
        while (i < used && !++quotient[i]) ++i;
        if (i == used) quotient[used++] = 1;
    }
    return numf_capture_rounded_words(quotient, used, binary_scale + exponent - (__int128)precision,
                                     a->negative != b->negative, precision);
}

static numf_t *divide_scaled(const numf_view_t *a, const numf_view_t *b, __int128 binary_scale, size_t precision)
{
    if (!b->count) {
        errno = EDOM;
        return NULL;
    }
    if (!a->count)
        return numf_from_words(NULL, 0, 0, a->negative != b->negative, precision);
    if (b->count == 1 && b->words[0] == 1)
        return numf_round_scaled_words(a->words, a->count, binary_scale, a->negative != b->negative,
                                          precision, 0);
    typedef numf_t *(*kernel_t)(const numf_view_t *, const numf_view_t *, __int128, size_t);
    static const kernel_t kernels[] = {divide_general, divide_word, divide_pair, divide_wide_word, divide_pair_span};
    bool word = a->count == 1 && b->count == 1 && precision <= 128;
    bool pair = a->count <= 2 && b->count == 2 && precision <= 128;
    bool short_span = b->count == 1 && a->count <= 8 && precision <= 512;
    bool bounded_pair = b->count == 2 && a->count <= 4 && precision <= 256;
    return kernels[word ? 1 : pair ? 2 : short_span ? 3 : bounded_pair ? 4 : 0](a, b, binary_scale, precision);
}

static numf_t *divide(const numf_view_t *a, const numf_view_t *b, size_t precision)
{
    return divide_scaled(a, b, (__int128)a->scale - b->scale, precision);
}

/* Keep the scale outside exact quotient arithmetic and capture the rounded owner only once. */
numf_t *numf_from_scaled_fraction(number_t numerator, number_t denominator, __int128 scale, size_t precision)
{
    number_integer_view_t n, d;
    if (!num_precision_valid(precision) || !num_integer_borrow_pair(&numerator, &denominator, &n, &d)) {
        errno = EINVAL;
        return NULL;
    }
    numf_view_t a = {.words = n.words, .count = n.count, .negative = n.negative};
    numf_view_t b = {.words = d.words, .count = d.count, .negative = d.negative};
    if (!n.count && d.count)
        return numf_from_words(NULL, 0, 0, false, precision);
    return divide_scaled(&a, &b, scale, precision);
}

/* Exact fraction components enter the same quotient kernel as finite dyadic division. */
numf_t *numf_from_fraction(number_t numerator, number_t denominator, size_t precision)
{
    return numf_from_scaled_fraction(numerator, denominator, 0, precision);
}

/* Validated word views enter one direct operation column without probing short storage again. */
numf_t *numf_binary_views(const numf_view_t *left, const numf_view_t *right,
                         numf_operation_t operation, size_t precision)
{
    static numf_t *(*const operations[NUMF_OPERATION_COUNT])(const numf_view_t *, const numf_view_t *, size_t) = {
        [NUMF_ADD]      = add,
        [NUMF_SUBTRACT] = subtract,
        [NUMF_MULTIPLY] = multiply,
        [NUMF_DIVIDE]   = divide,
    };
    return operations[operation](left, right, precision);
}

/* Combine complete exact products before the sole finite result rounding and allocation. */
numf_t *numf_product_sum(const numf_t *a, const numf_t *b, const numf_t *c, const numf_t *d,
                         bool subtract_second, size_t precision)
{
    if (!a || !b || !c || !d || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    numf_view_t sources[4];
    if (!numf_borrow(a, sources) || !numf_borrow(b, sources + 1) ||
        !numf_borrow(c, sources + 2) || !numf_borrow(d, sources + 3)) return NULL;
    return numf_product_sum_views(sources, sources + 1, sources + 2, sources + 3, subtract_second, precision);
}

/* Coupled scalar outputs reuse their caller's original views instead of decoding the same inputs twice. */
numf_t *numf_product_sum_views(const numf_view_t *a, const numf_view_t *b,
                               const numf_view_t *c, const numf_view_t *d, bool subtract_second, size_t precision)
{
    const numf_view_t *sources[] = {a, b, c, d};
    size_t capacities[2], capacity;
    if (__builtin_add_overflow(a->count, b->count, capacities) ||
        __builtin_add_overflow(c->count, d->count, capacities + 1) ||
        __builtin_add_overflow(capacities[0], capacities[1], &capacity) || capacity > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return NULL;
    }
    uint64_t local[256], *storage = capacity <= 256 ? local : malloc(capacity * sizeof(*storage));
    if (!storage) return NULL;
    numf_view_t products[2] = {0};
    bool ok = true;
    for (unsigned index = 0; ok && index < 2; ++index) {
        const numf_view_t *left = sources[2 * index], *right = sources[2 * index + 1];
        bool left_power = left->count == 1 && left->words[0] == 1;
        bool right_power = right->count == 1 && right->words[0] == 1;
        if (!left->count || !right->count || left_power || right_power) {
            const numf_view_t *other = left_power ? right : left;
            size_t count = left->count && right->count ? other->count : 0;
            __int128 scale = count ? (__int128)left->scale + right->scale : 0;
            if (scale < INT64_MIN || scale > INT64_MAX) { errno = EOVERFLOW; ok = false; break; }
            products[index] = (numf_view_t){.words = count ? other->words : NULL, .count = count,
                .scale = (int64_t)scale, .precision = precision, .negative = left->negative != right->negative};
            continue;
        }
        uint64_t *words = storage + (index ? capacities[0] : 0);
        size_t count = num_integer_product_span(words, left->words, left->count, right->words, right->count);
        __int128 scale = count ? (__int128)left->scale + right->scale : 0;
        if (count == SIZE_MAX) { ok = false; break; }
        if (scale < INT64_MIN || scale > INT64_MAX) { errno = EOVERFLOW; ok = false; break; }
        products[index] = (numf_view_t){.words = words, .count = count, .scale = (int64_t)scale,
                                       .precision = precision, .negative = left->negative != right->negative};
    }
    numf_t *result = ok ? numf_binary_views(products, products + 1,
        subtract_second ? NUMF_SUBTRACT : NUMF_ADD, precision) : NULL;
    if (storage != local) free(storage);
    return result;
}

static bool root_rounds_up(const numf_view_t *input, int64_t shift, uint64_t low, int order)
{
    if (order || shift >= 0)
        return order > 0;
    size_t drop = (size_t)-shift;
    if (drop == 1)
        return true;
    bool half = (input->words[(drop - 1) / 64] >> ((drop - 1) % 64)) & 1;
    bool quarter = (input->words[(drop - 2) / 64] >> ((drop - 2) % 64)) & 1;
    /* Canonical magnitudes are odd, so a discarded bit below the quarter position is necessarily sticky. */
    return half || (quarter && (drop > 2 || (low & 1)));
}

static uint64_t root_word_at(const numf_view_t *input, size_t bit)
{
    size_t index = bit / 64;
    unsigned shift = (unsigned)(bit % 64);
    uint64_t word = index < input->count ? input->words[index] >> shift : 0;
    if (shift && index + 1 < input->count)
        word |= input->words[index + 1] << (64 - shift);
    return word;
}

/* At most 64 output bits need only a two-word radicand. The complete original discarded tail
 * still decides an exact quarter boundary; the integer root and its remainder are computed exactly. */
static numf_t *sqrt_pair_bounded(const numf_view_t *input, int64_t shift, int64_t scale, size_t precision)
{
    unsigned __int128 radicand;
    if (shift < 0) {
        size_t drop = (size_t)(-(__int128)shift);
        radicand = root_word_at(input, drop) | (unsigned __int128)root_word_at(input, drop + 64) << 64;
    } else {
        radicand = input->words[0] | (input->count > 1 ? (unsigned __int128)input->words[1] << 64 : 0);
        radicand <<= (unsigned)shift;
    }
    uint64_t root;
    unsigned __int128 remainder;
    if (precision == 1) {
        /* Normalisation bounds this positive radicand to [1,4), whose integer floor root is one. */
        root = 1;
        remainder = radicand - 1;
    } else if (precision <= 53) {
        /* The root fits 53 bits. A binary64 seed is cheap in every host mode; exact integer
         * squares correct both neighbours before any rounding decision uses that seed. */
        double point = (double)(uint64_t)(radicand >> 64) * 0x1p64 + (double)(uint64_t)radicand;
        root = (uint64_t)sqrt(point);
        unsigned __int128 square = (unsigned __int128)root * root;
        while (square > radicand) {
            --root;
            square -= 2 * root + 1;
        }
        remainder = radicand - square;
        while (remainder >= 2 * root + 1) {
            remainder -= 2 * root + 1;
            ++root;
        }
    } else {
        root = num_integer_sqrt_pair((uint64_t)radicand, radicand >> 64);
        remainder = radicand - (unsigned __int128)root * root;
    }
    int order = (remainder > root) - (remainder < root);
    unsigned __int128 rounded = (unsigned __int128)root + root_rounds_up(input, shift, root, order);
    return numf_capture_rounded_pair(rounded, scale, false, precision);
}

static numf_t *sqrt_bounded(const numf_view_t *input, int64_t shift, int64_t scale, size_t precision)
{
    if (precision <= 64)
        return sqrt_pair_bounded(input, shift, scale, precision);
    uint64_t scaled[17], root[9], remainder[16];
    number_integer_view_t source = {.words = input->words, .count = input->count};
    size_t ns = shift >= 0 ? num_integer_shift_left_words(scaled, &source, (size_t)shift) :
        num_integer_shift_right_words(scaled, &source, (size_t)-shift, NULL, NULL);
    if (ns == SIZE_MAX)
        return NULL;
    number_integer_view_t radicand = {.words = scaled, .count = ns};
    size_t nr = num_integer_sqrt_words(root, remainder, &radicand);
    if (nr == SIZE_MAX)
        return NULL;
    size_t rem = ns;
    while (rem && !remainder[rem - 1])
        --rem;
    int order = rem > nr ? 1 : rem < nr ? -1 : 0;
    for (size_t i = nr; !order && i-- > 0;)
        order = remainder[i] > root[i] ? 1 : remainder[i] < root[i] ? -1 : 0;
    if (root_rounds_up(input, shift, root[0], order)) {
        size_t i = 0;
        while (i < nr && !++root[i])
            ++i;
        if (i == nr)
            root[nr++] = 1;
    }
    return numf_capture_rounded_words(root, nr, scale, false, precision);
}

static numf_t *sqrt_guarded_words(const numf_view_t *input, size_t bits, bool odd,
                                   int64_t exponent, size_t precision, size_t root_bits)
{
    int64_t shift = 2 * (int64_t)(root_bits - 1) - (int64_t)(bits - 1) + odd;
    uint64_t scaled[17], root[8];
    if (root_bits == 128 && input->count <= 2) {
        unsigned __int128 normalised = input->words[0];
        if (input->count == 2)
            normalised |= (unsigned __int128)input->words[1] << 64;
        normalised <<= 128 - bits;
        scaled[0] = 0;
        scaled[1] = odd ? 0 : (uint64_t)normalised << 63;
        normalised >>= !odd;
        scaled[2] = (uint64_t)normalised;
        scaled[3] = normalised >> 64;
    } else {
        number_integer_view_t source = {.words = input->words, .count = input->count};
        size_t count = shift >= 0 ? num_integer_shift_left_words(scaled, &source, (size_t)shift) :
            num_integer_shift_right_words(scaled, &source, (size_t)-shift, NULL, NULL);
        if (count == SIZE_MAX)
            return NULL;
    }
    if (root_bits == 128) {
        unsigned drop = (unsigned)(128 - precision);
        bool coarse = drop >= 10;
        unsigned __int128 estimate = coarse ? num_integer_sqrt_quad_coarse(scaled) :
                                               num_integer_sqrt_quad_estimate(scaled);
        uint64_t radius = coarse ? 16 : 1;
        unsigned __int128 tail = estimate & (((unsigned __int128)1 << drop) - 1);
        unsigned __int128 half = (unsigned __int128)1 << (drop - 1);
        if (tail < half - radius || tail > half + radius)
            return numf_round_exact_pair(estimate, (__int128)exponent - 127, false, precision);
    }
    if (root_bits > 128) {
        unsigned drop = (unsigned)(root_bits - precision);
        uint64_t half = UINT64_C(1) << (drop - 1);
        num_integer_sqrt_normalised_estimate_words(root, scaled, root_bits / 32);
        uint64_t mask = drop == 64 ? UINT64_MAX : (UINT64_C(1) << drop) - 1;
        uint64_t tail = root[0] & mask;
        if (tail < half - 1 || tail > half + 1)
            return numf_round_scaled_words(root, root_bits / 64, (__int128)exponent - (root_bits - 1),
                                            false, precision, 0);
    }
    bool sticky = num_integer_sqrt_normalised_words(root, scaled, root_bits / 32) || shift < 0;
    /* At least one root bit is removed. Its fractional part is below one integer unit, so only
     * an exact dyadic midpoint can depend on that fraction; the exact remainder supplies its sign. */
    return numf_round_scaled_words(root, root_bits / 64, (__int128)exponent - (root_bits - 1),
                                    false, precision, sticky ? 1 : 0);
}

/* Medium exact word grids use the shared low-square enclosure without an extra root limb.
 * Other shapes keep at least eight low root bits to absorb the bounded quotient's surplus;
 * add a guard word only when the last word leaves too few bits. The shared kernel
 * accepts the complete integer enclosure;
 * ambiguous bounded quotients recompute exactly, while ordinary correction reuses its division state. */
static numf_t *sqrt_wide_words(const numf_view_t *input, size_t bits, bool odd,
                               int64_t exponent, size_t precision)
{
    size_t count = precision / 64 + 1;
    bool full_grid = precision <= 1024 && precision % 64 == 0 &&
                     (__int128)bits <= 2 * (__int128)precision - 1 + odd;
    if (full_grid)
        count = precision / 64;
    else if (count >= 16 && count * 64 - precision < 8)
        ++count;
    if (count > (SIZE_MAX / sizeof(uint64_t) - 2) / 3) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t root_bits = count * 64, capacity = 3 * count + 2;
    int64_t shift = 2 * (int64_t)(root_bits - 1) - (int64_t)(bits - 1) + odd;
    /* Keep moderate roots in bounded automatic storage without enlarging the wider-root frame. */
    bool automatic = count <= 128;
    uint64_t local[automatic ? capacity : 1];
    uint64_t *storage = automatic ? local : malloc(capacity * sizeof(*storage));
    if (!storage)
        return NULL;
    uint64_t *scaled = storage, *root = storage + 2 * count + 1;
    number_integer_view_t source = {.words = input->words, .count = input->count};
    size_t used = shift >= 0 ? num_integer_shift_left_words(scaled, &source, (size_t)shift) :
        num_integer_shift_right_words(scaled, &source, (size_t)-shift, NULL, NULL);
    numf_t *result = NULL;
    if (used != SIZE_MAX) {
        size_t retained = num_integer_sqrt_rounded_words(scaled, 2 * count,
                                                         (unsigned)(root_bits - precision), shift < 0, root);
        if (retained != SIZE_MAX)
            result = numf_capture_rounded_words(root, retained,
                (__int128)exponent - (precision - 1), false, precision);
    }
    if (storage != local)
        free(storage);
    return result;
}

/* Comparing the root remainder with the root settles the squared-midpoint relation without another product. */
numf_t *numf_sqrt_words(const numf_t *value, size_t precision)
{
    numf_view_t input;
    if (!numf_borrow(value, &input))
        return NULL;
    return numf_sqrt_view(&input, precision);
}

/* Complete one-word squares, alignment and their sum fit in registers when their actual carry permits.
 * Wider sums retain the same general integer kernels; this path never truncates a component. */
static bool short_norm_sum(const numf_view_t *a, const numf_view_t *b, uint64_t gap,
                            uint64_t *words, size_t *count)
{
    if (a->count > 1 || b->count > 1 || gap >= 64)
        return false;
    unsigned __int128 x = a->count ? (unsigned __int128)a->words[0] * a->words[0] : 0;
    unsigned __int128 y = b->count ? (unsigned __int128)b->words[0] * b->words[0] : 0;
    unsigned __int128 *higher = a->scale >= b->scale ? &x : &y;
    unsigned shift = 2 * (unsigned)gap;
    if (*higher > ~(unsigned __int128)0 >> shift)
        return false;
    *higher <<= shift;
    unsigned __int128 sum;
    if (__builtin_add_overflow(x, y, &sum))
        return false;
    words[0] = sum;
    words[1] = sum >> 64;
    *count = words[1] ? 2 : words[0] != 0;
    return true;
}

/* The finite norm shares integer products, alignment and exact root rounding without temporary owners. */
int numf_hypot_bounded(const numf_t *left, const numf_t *right, size_t precision, numf_t **result)
{
    numf_view_t a, b;
    if (!result || !num_precision_valid(precision) || !numf_borrow(left, &a) || !numf_borrow(right, &b)) {
        errno = EINVAL;
        return -1;
    }
    return numf_hypot_bounded_views(&a, &b, precision, result);
}

/* Reuse complete inspected views while sharing the same exact squares, exponent checks and final rounding. */
int numf_hypot_bounded_views(const numf_view_t *left, const numf_view_t *right, size_t precision, numf_t **result)
{
    if (!left || !right || !result || !num_precision_valid(precision) ||
        (left->count && !left->words) || (right->count && !right->words)) {
        errno = EINVAL;
        return -1;
    }
    const numf_view_t a = *left, b = *right;
    if (a.count > 32 || b.count > 32)
        return 0;
    uint64_t gap = a.scale >= b.scale ? (uint64_t)a.scale - (uint64_t)b.scale :
                                       (uint64_t)b.scale - (uint64_t)a.scale;
    if (gap > 2048)
        return 0;
    __int128 scale = (__int128)(a.scale < b.scale ? a.scale : b.scale) * 2;
    if (scale < INT64_MIN || scale > INT64_MAX)
        return 0;
    /* Complete squares need twice their source span. Alignment adds at most gap/32 whole
     * words; two further words contain its shift carry and the positive sum carry. Size the
     * bounded frame from the admitted operands so shorter roots retain their smaller footprint. */
    size_t longest = a.count > b.count ? a.count : b.count;
    size_t capacity = 2 * longest + gap / 32 + 2;
    uint64_t square_a[a.count ? 2 * a.count : 1], square_b[b.count ? 2 * b.count : 1];
    uint64_t shifted_square[capacity], total[capacity];
    number_integer_view_t x, y;
    size_t count, zero_words = 0;
    if (short_norm_sum(&a, &b, gap, total, &count))
        goto canonical;
    size_t na = num_integer_product_span(square_a, a.words, a.count, a.words, a.count);
    size_t nb = num_integer_product_span(square_b, b.words, b.count, b.words, b.count);
    if (na == SIZE_MAX || nb == SIZE_MAX)
        return -1;
    x = (number_integer_view_t){.words = square_a, .count = na};
    y = (number_integer_view_t){.words = square_b, .count = nb};
    number_integer_view_t *higher = a.scale >= b.scale ? &x : &y;
    if (gap) {
        size_t count = num_integer_shift_left_words(shifted_square, higher, 2 * gap);
        if (count == SIZE_MAX)
            return -1;
        higher->words = shifted_square;
        higher->count = count;
    }
    bool negative;
    count = num_integer_sum_words(total, &x, &y, false, &negative);
    if (count == SIZE_MAX)
        return -1;
canonical:
    while (zero_words < count && !total[zero_words])
        ++zero_words;
    unsigned trailing = count ? (unsigned)__builtin_ctzll(total[zero_words]) : 0;
    scale += zero_words * 64 + trailing;
    if (scale > INT64_MAX)
        return 0;
    numf_view_t radicand = {.words = total + zero_words, .count = count - zero_words,
                           .scale = (int64_t)scale, .precision = precision};
    if (trailing) {
        x = (number_integer_view_t){.words = radicand.words, .count = radicand.count};
        radicand.count = num_integer_shift_right_words(shifted_square, &x, trailing, NULL, NULL);
        if (radicand.count == SIZE_MAX)
            return -1;
        radicand.words = shifted_square;
    }
    if (radicand.count && scale + significant_bits(&radicand) - 1 > INT64_MAX)
        return 0;
    numf_t *answer = numf_sqrt_view(&radicand, precision);
    if (!answer)
        return -1;
    *result = answer;
    return 1;
}

/* On the root grid, the upper midpoint is r*r+r+1/4. An exact remainder therefore
 * decides its side without constructing another floating owner. The radius is below
 * r/4, which also proves that the lower midpoint cannot be reached from D>=r*r. */
int numf_sqrt_enclosed_view(const numf_view_t *source, __int128 error, size_t precision, numf_t **result)
{
    if (!source || !result) {
        errno = EINVAL;
        return -1;
    }
    if (source->negative) {
        errno = EDOM;
        return -1;
    }
    if (precision < 65 || precision > 512 || !source->count)
        return 0;
    size_t bits = significant_bits(source);
    __int128 top = (__int128)source->scale + bits - 1;
    __int128 exponent = (top - (top & 1)) / 2;
    __int128 grid = exponent - (precision - 1), shift = (__int128)source->scale - 2 * grid;
    __int128 radius = error - 2 * grid;
    radius = (radius > 0 ? radius : 0) + 2;
    if (radius >= precision - 3)
        return 0;
    if (grid < INT64_MIN || grid > INT64_MAX || shift > SIZE_MAX || -shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return -1;
    }
    uint64_t scaled[18], root[10], remainder[18], difference[11];
    number_integer_view_t input = {.words = source->words, .count = source->count};
    size_t count = shift >= 0 ? num_integer_shift_left_words(scaled, &input, (size_t)shift) :
        num_integer_shift_right_words(scaled, &input, (size_t)-shift, NULL, NULL);
    if (count == SIZE_MAX)
        return -1;
    input.words = scaled;
    input.count = count;
    size_t roots = num_integer_sqrt_words(root, remainder, &input);
    if (roots == SIZE_MAX)
        return -1;
    while (count && !remainder[count - 1])
        --count;
    number_integer_view_t rem = {.words = remainder, .count = count};
    number_integer_view_t integer = {.words = root, .count = roots};
    bool negative;
    count = num_integer_sum_words(difference, &rem, &integer, true, &negative);
    if (count == SIZE_MAX)
        return -1;
    size_t distance = count ? (count - 1) * 64 + 64 -
                              (unsigned)__builtin_clzll(difference[count - 1]) : 0;
    if ((__int128)distance <= radius + 1)
        return 0;
    if (!negative) {
        size_t i = 0;
        while (i < roots && !++root[i])
            ++i;
        if (i == roots)
            root[roots++] = 1;
    }
    *result = numf_from_words(root, roots, (int64_t)grid, false, precision);
    return *result ? 1 : -1;
}

/* The owning entry has already established the source's lifetime, canonical words and precision. */
numf_t *numf_sqrt_view(const numf_view_t *source, size_t precision)
{
    const numf_view_t input = *source;
    if (!input.count)
        return numf_from_words(NULL, 0, 0, input.negative, precision);
    if (input.negative) {
        errno = EDOM;
        return NULL;
    }
    if (input.count == 1 && input.words[0] == 1 && !(input.scale % 2))
        return numf_from_words(input.words, 1, input.scale / 2, false, precision);
    size_t bits = significant_bits(&input);
    __int128 top = (__int128)input.scale + bits - 1;
    bool odd = (top & 1) != 0;
    int64_t exponent = (int64_t)((top - odd) / 2);
    /* Short roots share the exact two-word remainder plan below. Lifting them to a
     * guarded 128-bit root adds work before the same final nearest-even decision. */
    if (precision > 64 && precision < 512 && (precision & (precision - 1))) {
        size_t root_bits = (precision / 64 + 1) * 64;
        return sqrt_guarded_words(&input, bits, odd, exponent, precision, root_bits);
    }
    if (precision > 512)
        return sqrt_wide_words(&input, bits, odd, exponent, precision);
    int64_t scale;
    if (!exponent_difference(exponent, (int64_t)(precision - 1), &scale))
        return NULL;
    int64_t shift = 2 * (int64_t)(precision - 1) - (int64_t)(bits - 1) + odd;
    if (shift < LONG_MIN || shift > LONG_MAX - 2) {
        errno = EOVERFLOW;
        return NULL;
    }
    return sqrt_bounded(&input, shift, scale, precision);
}

static numf_t *cube_root_view(const numf_view_t *input, size_t precision);

/* A correctly rounded half-precision seed bounds its relative error by 2^-seed_bits.
 * For y/r=1+e, exact Newton's relative error is below 2*e^2 when |e|<1/8.
 * At work=precision+16, rounded square, cube, residual quotient and sum
 * contribute less than eight relative units. Seed_bits=ceil((work+16)/2) makes the
 * squared seed error negligible. Thirty-two working-grid units enclose the result;
 * both exact dyadic endpoints must agree before acceptance. Other cases retain
 * the guarded integer kernel. Normalising x to [1,8) keeps every intermediate exponent bounded. */
static int wide_cube_refinement(const numf_view_t *input, size_t bits, int residue,
                                __int128 exponent, size_t precision, numf_t **result)
{
    if (precision < 6144 || precision > SIZE_MAX - 32 || !num_precision_valid(precision + 16))
        return 0;
    size_t work = precision + 16, seed_bits = (work + 17) / 2;
    numf_view_t normalised = *input;
    normalised.scale = residue - (int64_t)(bits - 1);
    normalised.negative = false;
    numf_t *seed = cube_root_view(&normalised, seed_bits);
    numf_t *square = seed ? numf_binary(seed, seed, NUMF_MULTIPLY, work) : NULL;
    numf_t *cube = square ? numf_binary(square, seed, NUMF_MULTIPLY, work) : NULL;
    numf_view_t cube_view;
    numf_t *difference = cube && numf_borrow(cube, &cube_view) ?
        numf_binary_views(&normalised, &cube_view, NUMF_SUBTRACT, work) : NULL;
    /* The denominator's relative error is multiplied by the half-precision residual.
     * At seed_bits+8 its extra contribution is below 2^(-work-20), so retaining
     * a full-working-precision denominator would calculate irrelevant digits. */
    numf_t *denominator = difference ? numf_with_long(square, 3, NUMF_MULTIPLY, seed_bits + 8) : NULL;
    /* |x-y^3|/y^3 < 6*2^-seed_bits. Eight additional correction bits therefore
     * bound its quotient rounding below one working unit in the final root. */
    size_t correction_bits = work - seed_bits + 8;
    numf_t *correction = denominator ? numf_binary(difference, denominator, NUMF_DIVIDE, correction_bits) : NULL;
    numf_t *root = correction ? numf_binary(seed, correction, NUMF_ADD, work) : NULL;
    int status = root ? numf_round_relative(root, 5, precision, result) : -1;
    numf_free(seed);
    numf_free(square);
    numf_free(cube);
    numf_free(difference);
    numf_free(denominator);
    numf_free(correction);
    numf_free(root);
    if (status > 0) {
        *result = numf_scaled_take(*result, (int64_t)exponent, input->negative);
        if (!*result)
            status = -1;
    }
    return status;
}

/* Scaling retains one exact root guard bit; the remainder and discarded source tail settle nearest-even rounding. */
static numf_t *root_significand(const numf_view_t *input, size_t bits, unsigned long degree,
                                int residue, __int128 exponent, size_t precision)
{
    unsigned guard = (degree == 3 && precision >= 384) || (degree >= 4 && precision >= 128) ? 16 : 1;
    size_t work = precision + guard - 1;
    if (work > (SIZE_MAX - degree - 63) / degree) {
        errno = EOVERFLOW;
        return NULL;
    }
    __int128 shift = degree * (__int128)work - (bits - 1) + residue;
    if (shift < LONG_MIN || shift > LONG_MAX) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t capacity = (degree * work + degree + 63) / 64;
    if (capacity > (SIZE_MAX / sizeof(uint64_t) - 1) / 2) {
        errno = EOVERFLOW;
        return NULL;
    }
    uint64_t local[2 * NUMBER_INTEGER_ROOT_WORDS + 1];
    uint64_t *storage = capacity <= NUMBER_INTEGER_ROOT_WORDS ? local :
        malloc((2 * capacity + 1) * sizeof(*storage));
    if (!storage)
        return NULL;
    uint64_t *radicand = storage, *root = radicand + capacity + 1;
    number_integer_view_t magnitude = {.words = input->words, .count = input->count};
    size_t count = shift >= 0 ?
        num_integer_shift_left_words(radicand, &magnitude, (size_t)shift) :
        num_integer_shift_right_words(radicand, &magnitude, (size_t)-shift, NULL, NULL);
    numf_t *result = NULL;
    if (count != SIZE_MAX) {
        number_integer_view_t scaled = {.words = radicand, .count = count};
        /* Canonical significands are odd, so a negative shift discards a non-zero tail.
         * A root fraction lies below one unit; only an exact guard midpoint depends on its witness. */
        bool sticky = shift < 0;
        if (guard > 1) {
            size_t used = num_integer_root_rounded_words(&scaled, degree, guard, sticky, root);
            if (used != SIZE_MAX)
                result = numf_capture_rounded_words(root, used, exponent - work + guard, input->negative, precision);
        } else {
            size_t used = num_integer_root_words(&scaled, degree, root, sticky ? NULL : &sticky);
            if (used != SIZE_MAX)
                result = numf_round_scaled_words(root, used, exponent - precision, input->negative, precision, sticky ? 1 : 0);
        }
    }
    if (storage != local)
        free(storage);
    return result;
}

/* Scale a cube root to p+1 integer bits. Integer truncation cannot cross an integer cube;
 * its exact root and remainder therefore give the guard bit and the complete sticky witness. */
static numf_t *cube_root_view(const numf_view_t *input, size_t precision)
{
    if (!input->count)
        return numf_from_words(NULL, 0, 0, input->negative, precision);
    if (input->count == 1 && input->words[0] == 1 && !(input->scale % 3))
        return numf_from_words(input->words, 1, input->scale / 3, input->negative, precision);
    size_t bits = significant_bits(input);
    __int128 top = (__int128)input->scale + bits - 1;
    int residue = (int)(top % 3);
    if (residue < 0)
        residue += 3;
    __int128 exponent = (top - residue) / 3;
    numf_t *enclosed = NULL;
    int enclosure = wide_cube_refinement(input, bits, residue, exponent, precision, &enclosed);
    if (enclosure)
        return enclosed;
    return root_significand(input, bits, 3, residue, exponent, precision);
}

/* Validate an owning source once; recursive cube work borrows the same immutable dyadic view. */
numf_t *numf_cube_root_work(const numf_t *value, size_t precision)
{
    numf_view_t input;
    if (!num_precision_valid(precision) || !numf_borrow(value, &input)) {
        errno = EINVAL;
        return NULL;
    }
    return cube_root_view(&input, precision);
}

/* Moderate root orders use exact integer guard/sticky evidence, with no intermediate floating result. */
numf_t *numf_root(const numf_t *value, unsigned long degree, size_t precision)
{
    if (degree == 2)
        return numf_sqrt(value, precision);
    if (degree == 3)
        return numf_cube_root_work(value, precision);
    numf_view_t input;
    if (degree < 2 || degree > 100 || !num_precision_valid(precision) || !numf_borrow(value, &input)) {
        errno = EINVAL;
        return NULL;
    }
    if (input.count && input.negative) {
        errno = EDOM;
        return NULL;
    }
    if (!input.count)
        return numf_from_words(NULL, 0, 0, input.negative && (degree & 1), precision);
    if (input.count == 1 && input.words[0] == 1 && !(input.scale % (int64_t)degree))
        return numf_from_words(input.words, 1, input.scale / (int64_t)degree, false, precision);
    bool integer_prefix = degree < 16 && (degree & (degree - 1)) && precision >= 128 && precision <= 1536;
    if (precision > 64 && (precision >= 192 || degree >= 16) && !integer_prefix) {
        numf_t *root = NULL;
        if (numf_root_refine_view(&input, degree, precision, &root))
            return root;
    }
    size_t bits = significant_bits(&input);
    __int128 top = (__int128)input.scale + bits - 1;
    int residue = (int)(top % degree);
    if (residue < 0)
        residue += (int)degree;
    __int128 exponent = (top - residue) / degree;
    return root_significand(&input, bits, degree, residue, exponent, precision);
}

/* An exact rational radicand is compared with the squared result midpoint before the single final rounding. */
numf_t *numf_sqrt_fraction(number_t numerator, number_t denominator, size_t precision)
{
    number_integer_view_t n, d;
    if (!num_precision_valid(precision) || !num_integer_borrow_pair(&numerator, &denominator, &n, &d)) {
        errno = EINVAL;
        return NULL;
    }
    if (!d.count || (n.count && n.negative != d.negative)) {
        errno = EDOM;
        return NULL;
    }
    if (!n.count)
        return numf_from_words(NULL, 0, 0, false, precision);
    number_t a = num_abs(numerator), b = num_abs(denominator);
    number_t scaled_n = {0}, scaled_d = {0}, quotient = {0}, remainder = {0}, root = {0};
    number_t twice = {0}, midpoint = {0}, square = {0}, left = {0}, right = {0};
    numf_t *result = NULL;
    if (!num_is_valid(a) || !num_is_valid(b))
        goto finish;
    int64_t exponent;
    if (!ratio_exponent(a, b, num_bit_length(a), num_bit_length(b), &exponent))
        goto finish;
    int64_t top = exponent - 1;
    int64_t root_top = (top - (top & 1)) / 2;
    int64_t scale, shift;
    if (!exponent_difference(root_top, (int64_t)(precision - 1), &scale))
        goto finish;
    if (__builtin_mul_overflow(scale, INT64_C(-2), &shift) || shift < LONG_MIN || shift > LONG_MAX) {
        errno = EOVERFLOW;
        goto finish;
    }
    scaled_n = shift >= 0 ? shifted(a, (uint64_t)shift) : num_clone(a);
    scaled_d = shift < 0 ? shifted(b, (uint64_t)-shift) : num_clone(b);
    if (!num_is_valid(scaled_n) || !num_is_valid(scaled_d) ||
        num_divmod(scaled_n, scaled_d, &quotient, &remainder) != 0)
        goto finish;
    root = num_isqrt(quotient);
    if (!num_is_valid(root))
        goto finish;
    twice = number_shl_floor(root, 1);
    if (!num_is_valid(twice))
        goto finish;
    midpoint = num_add_long(twice, 1);
    if (!num_is_valid(midpoint))
        goto finish;
    square = num_mul(midpoint, midpoint);
    if (!num_is_valid(square))
        goto finish;
    left = number_shl_floor(scaled_n, 2);
    right = num_mul(square, scaled_d);
    if (!num_is_valid(left) || !num_is_valid(right))
        goto finish;
    int comparison = num_cmp(left, right);
    number_integer_view_t view;
    if (!num_integer_borrow(&root, &view))
        goto finish;
    if (comparison > 0 || (!comparison && (view.words[0] & 1))) {
        number_t rounded = num_add_long(root, 1);
        if (!num_is_valid(rounded))
            goto finish;
        num_destroy(&root);
        root = rounded;
    }
    result = capture_integer(root, scale, false, precision);
finish:
    num_destroy(&a);
    num_destroy(&b);
    num_destroy(&scaled_n);
    num_destroy(&scaled_d);
    num_destroy(&quotient);
    num_destroy(&remainder);
    num_destroy(&root);
    num_destroy(&twice);
    num_destroy(&midpoint);
    num_destroy(&square);
    num_destroy(&left);
    num_destroy(&right);
    return result;
}

/* An exact quotient and exact integer-root remainder provide the guard bit and complete rational sticky witness. */
numf_t *numf_root_fraction(number_t numerator, number_t denominator, unsigned long degree, size_t precision)
{
    if (degree == 2)
        return numf_sqrt_fraction(numerator, denominator, precision);
    number_integer_view_t n, d;
    if (degree < 3 || degree > 100 || !num_precision_valid(precision) ||
        !num_integer_borrow_pair(&numerator, &denominator, &n, &d)) {
        errno = EINVAL;
        return NULL;
    }
    if (!d.count || (n.count && n.negative != d.negative)) {
        errno = EDOM;
        return NULL;
    }
    if (!n.count)
        return numf_from_words(NULL, 0, 0, false, precision);
    if (degree >= 4 && precision > 64 && (precision >= 192 || degree >= 16)) {
        numf_t *root = NULL;
        if (numf_root_refine_fraction(numerator, denominator, degree, precision, &root))
            return root;
    }
    number_t a = num_abs(numerator), b = num_abs(denominator);
    number_t scaled_n = {0}, scaled_d = {0}, quotient = {0}, remainder = {0}, root = {0}, root_remainder = {0};
    numf_t *result = NULL;
    int64_t exponent;
    if (!num_is_valid(a) || !num_is_valid(b) ||
        !ratio_exponent(a, b, num_bit_length(a), num_bit_length(b), &exponent))
        goto finish;
    __int128 top = (__int128)exponent - 1, residue = top % degree;
    if (residue < 0)
        residue += degree;
    __int128 root_top = (top - residue) / degree;
    __int128 scale = root_top - precision, shift = -(__int128)degree * scale;
    if (scale < INT64_MIN || scale > INT64_MAX || shift < LONG_MIN || shift > LONG_MAX) {
        errno = EOVERFLOW;
        goto finish;
    }
    scaled_n = shift >= 0 ? shifted(a, (uint64_t)shift) : num_clone(a);
    scaled_d = shift < 0 ? shifted(b, (uint64_t)-shift) : num_clone(b);
    if (!num_is_valid(scaled_n) || !num_is_valid(scaled_d) ||
        num_divmod(scaled_n, scaled_d, &quotient, &remainder) != 0 ||
        num_irootrem(quotient, degree, &root, &root_remainder) != 0)
        goto finish;
    number_integer_view_t digits;
    if (num_integer_borrow(&root, &digits)) {
        bool sticky = !num_is_zero(remainder) || !num_is_zero(root_remainder);
        result = numf_round_scaled_words(digits.words, digits.count, scale, false, precision, sticky ? 1 : 0);
    }
finish:
    num_destroy(&a);
    num_destroy(&b);
    num_destroy(&scaled_n);
    num_destroy(&scaled_d);
    num_destroy(&quotient);
    num_destroy(&remainder);
    num_destroy(&root);
    num_destroy(&root_remainder);
    return result;
}
