/**
 * @file numf_probability.c
 * @brief Native Gaussian density and inverse work with explicit real error enclosures.
 *
 * Density and log-density share their unrounded quadratic and immutable normalisation constants.
 * The two non-negative real inverses share a logarithmic radicand and a correctly rounded square
 * root. Source-capture, arithmetic and elementary-work radii decide final rounding and domain
 * separation; uncertain endpoints request wider original-source captures. No external numerical
 * backend, public intermediate answer or mutable coefficient storage is used.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <fenv.h>
#include <limits.h>
#include <math.h>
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
#define MARS_NUMF_NORMAL_INTERNAL_ACCESS
#include "numf_normal.h"

static __int128 larger(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static size_t fixed_import(uint64_t *output, const number_integer_view_t *source, __int128 shift)
{
    if (shift < 0 && -shift > SIZE_MAX)
        return 0;
    if (shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    return shift < 0 ? num_integer_shift_right_words(output, source, (size_t)-shift, NULL, NULL) :
                       num_integer_shift_left_words(output, source, (size_t)shift);
}

typedef struct {
    uint64_t wide_logarithm[4];
    unsigned __int128 prefix;
} normal_fixed_t;

static normal_fixed_t *normal_fixed[2];

/* Fixed-radix snapshots retain their publication lifetime and are released only at module shutdown. */
static void __attribute__((destructor(101))) shutdown_fixed(void)
{
    for (size_t i = 0; i < sizeof normal_fixed / sizeof *normal_fixed; ++i) {
        free(normal_fixed[i]);
        normal_fixed[i] = NULL;
    }
}

/* Cache independently requested fixed-radix views, with retryable first-use publication.
 * Each entry represents its existing growing constant; neither triggers the other's generation. */
static __attribute__((noinline)) const normal_fixed_t *normal_fixed_create(bool density)
{
    normal_fixed_t *cached = NULL;
    const numf_t *constant = numf_constant_borrow(density ? NUMF_CONST_INV_SQRT_2PI :
                                                          NUMF_CONST_LOG_SQRT_2PI, density ? 192 : 256);
    numf_view_t view;
    if (!constant || !numf_borrow(constant, &view))
        return NULL;
    uint64_t digits[5] = {0};
    number_integer_view_t normaliser = {.words = view.words, .count = view.count};
    __int128 shift = (__int128)view.scale + (density ? 126 : 248);
    size_t count = shift < 0 ?
        num_integer_shift_right_words(digits, &normaliser, (size_t)-shift, NULL, NULL) :
        num_integer_shift_left_words(digits, &normaliser, (size_t)shift);
    if (count == SIZE_MAX)
        return NULL;
    normal_fixed_t *created = malloc(sizeof(*created));
    if (!created)
        return NULL;
    unsigned first = density ? 0 : 2;
    *created = (normal_fixed_t){.prefix = digits[first] | (unsigned __int128)digits[first + 1] << 64};
    if (!density)
        memcpy(created->wide_logarithm, digits, sizeof(created->wide_logarithm));
    if (!__atomic_compare_exchange_n(normal_fixed + density, &cached, created, false,
                                     __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) {
        free(created);
        return cached;
    }
    return created;
}

static const normal_fixed_t *normal_fixed_borrow(bool density)
{
    normal_fixed_t *cached = __atomic_load_n(normal_fixed + density, __ATOMIC_ACQUIRE);
    return cached ? cached : normal_fixed_create(density);
}

static int normal_logpdf_round_word(unsigned __int128 centre, size_t precision,
                                     uint64_t *word, int64_t *scale)
{
    uint64_t high = (uint64_t)(centre >> 64), low = (uint64_t)centre;
    unsigned drop = 64u - (unsigned)__builtin_clzll(high) - (unsigned)precision;
    uint64_t halfway = UINT64_C(1) << (drop - 1);
    uint64_t tail = high & (halfway | (halfway - 1));
    /* Every admitted centre has at least120 bits, so the discarded field includes
     * the complete low word. Only its four neighbours can cross a high-word midpoint. */
    if ((tail == halfway && low <= 4) || (tail + 1 == halfway && low > UINT64_MAX - 4))
        return 0;
    uint64_t rounded = (high >> drop) + (tail >= halfway);
    unsigned trailing = (unsigned)__builtin_ctzll(rounded);
    *word = rounded >> trailing;
    *scale = (int64_t)drop - 56 + trailing;
    return 1;
}

/* Both the direct owning facade and borrowed-view kernel share the same exact one-word square. */
int numf_normal_logpdf_word(uint64_t source, int64_t scale, size_t precision,
                             uint64_t *word, int64_t *result_scale)
{
    if (!source || !precision || precision > 53 || scale < -60 || scale > 3 ||
        scale + 64 - (unsigned)__builtin_clzll(source) > 3)
        return 0;
    const normal_fixed_t *constant = normal_fixed_borrow(false);
    if (!constant)
        return -1;
    uint64_t argument = source << (unsigned)(scale + 60);
    unsigned __int128 square = (unsigned __int128)argument * argument >> 1;
    return normal_logpdf_round_word(square + constant->prefix, precision, word, result_scale);
}

/* A 120-bit fractional grid retains the full useful square of a bounded two-word dyadic.
 * The normaliser's 128-bit rounding and truncation contribute below two grid units;
 * truncating the exact square adds below one. Four units enclose the whole sum. */
static int normal_logpdf_short(const numf_view_t *input, size_t precision, numf_t **result)
{
    if (precision > 106 || !input->count || input->count > 2 || input->scale < -120 || input->scale > 3 ||
        (__int128)input->scale + (input->count - 1) * 64 + 64 -
            __builtin_clzll(input->words[input->count - 1]) > 3)
        return 0;
    const normal_fixed_t *constant = normal_fixed_borrow(false);
    if (!constant)
        return -1;
    unsigned __int128 square;
    if (input->count == 1 && input->scale >= -60) {
        uint64_t argument = input->words[0] << (unsigned)(input->scale + 60);
        square = (unsigned __int128)argument * argument >> 1;
    } else {
        uint64_t words[2] = {input->words[0], input->count == 2 ? input->words[1] : 0}, product[4];
        num_integer_multiply_pair_span(product, words, words);
        unsigned dropped = (unsigned)(-119 - 2 * input->scale);
        unsigned whole = dropped / 64, part = dropped % 64;
        uint64_t low = product[whole] >> part, high = product[whole + 1] >> part;
        if (part) {
            low |= product[whole + 1] << (64 - part);
            high |= product[whole + 2] << (64 - part);
        }
        square = low | (unsigned __int128)high << 64;
    }
    unsigned __int128 centre = square + constant->prefix;
    if (precision <= 53) {
        uint64_t word;
        int64_t scale;
        /* All admitted centres have at least120 bits. Four grid units cannot reach a
         * midpoint here; perform its one final rounding and capture the canonical word. */
        if (normal_logpdf_round_word(centre, precision, &word, &scale)) {
            *result = numf_capture_word(word, scale, true, precision);
            return *result ? 1 : -1;
        }
    }
    unsigned __int128 low = centre - 4, high = centre + 4;
    uint64_t lower[2] = {(uint64_t)low, (uint64_t)(low >> 64)};
    uint64_t upper[2] = {(uint64_t)high, (uint64_t)(high >> 64)};
    return numf_round_interval_words(lower, upper, 2, -120, true, precision, result);
}

/* Two-word coordinates retain complete squares on the existing248-bit normaliser grid. */
static int normal_logpdf_cartesian_pair(const numf_view_t *real, const numf_view_t *imaginary,
                                        size_t precision, numf_t **real_result, numf_t **imaginary_result)
{
    if (precision > 106)
        return 0;
    const numf_view_t *parts[2] = {real, imaginary};
    uint64_t squares[2][5] = {{0}}, product[4] = {0}, difference[6] = {0}, centre[7] = {0};
    number_integer_view_t views[2] = {{0}};
    for (unsigned i = 0; i < 2; ++i) {
        const numf_view_t *part = parts[i];
        views[i].words = squares[i];
        if (!part->count)
            continue;
        if (part->count > 2 || part->scale < -120 ||
            (__int128)part->scale + (part->count - 1) * 64 + 64 -
                __builtin_clzll(part->words[part->count - 1]) > 3)
            return 0;
        size_t count = num_integer_product_span(product, part->words, part->count, part->words, part->count);
        if (count == SIZE_MAX)
            return -1;
        number_integer_view_t square = {.words = product, .count = count};
        views[i].count = fixed_import(squares[i], &square, (__int128)part->scale * 2 + 247);
        if (views[i].count == SIZE_MAX)
            return -1;
    }
    const normal_fixed_t *constant = normal_fixed_borrow(false);
    if (!constant)
        return -1;
    bool negative;
    size_t count = num_integer_sum_words(difference, views + 1, views, true, &negative);
    if (count == SIZE_MAX)
        return -1;
    number_integer_view_t delta = {.words = difference, .count = count, .negative = negative};
    number_integer_view_t fixed = {.words = constant->wide_logarithm, .count = 4};
    count = num_integer_sum_words(centre, &delta, &fixed, true, &negative);
    if (count == SIZE_MAX)
        return -1;
    if (!count || (count == 1 && centre[0] <= 4))
        return 0;
    uint64_t lower[5], upper[5];
    memcpy(lower, centre, sizeof(lower));
    memcpy(upper, centre, sizeof(upper));
    uint64_t borrow = lower[0] < 4, carry = upper[0] > UINT64_MAX - 4;
    lower[0] -= 4;
    upper[0] += 4;
    for (size_t i = 1; i < 5 && (borrow || carry); ++i) {
        uint64_t a = lower[i], b = upper[i];
        lower[i] -= borrow;
        upper[i] += carry;
        borrow &= !a;
        carry &= b == UINT64_MAX;
    }
    numf_t *r = NULL;
    int status = numf_round_interval_words(lower, upper, 5, -248, negative, precision, &r);
    if (status <= 0)
        return status;
    count = num_integer_product_span(product, real->words, real->count, imaginary->words, imaginary->count);
    numf_t *i = count != SIZE_MAX ? numf_from_words(product, count, real->scale + imaginary->scale,
                                                    real->negative == imaginary->negative, precision) : NULL;
    if (!i) {
        numf_free(r);
        return -1;
    }
    *real_result = r;
    *imaginary_result = i;
    return 1;
}

/* Bounded exact coordinates share the existing120-bit normaliser grid. The real square
 * difference can cancel; its two same-sign enclosure endpoints still have to round identically. */
int numf_normal_logpdf_cartesian_short(const numf_view_t *real, const numf_view_t *imaginary,
                                      size_t precision, numf_t **real_result, numf_t **imaginary_result)
{
    if (precision > 53)
        return normal_logpdf_cartesian_pair(real, imaginary, precision, real_result, imaginary_result);
    const numf_view_t *parts[2] = {real, imaginary};
    uint64_t arguments[2] = {0};
    for (unsigned i = 0; i < 2; ++i) {
        const numf_view_t *part = parts[i];
        if (!part->count)
            continue;
        if (part->count > 1 || part->scale < -60 || part->scale > 3 ||
            (__int128)part->scale + 64 - __builtin_clzll(part->words[0]) > 3)
            return 0;
        arguments[i] = part->words[0] << (unsigned)(part->scale + 60);
    }
    const normal_fixed_t *constant = normal_fixed_borrow(false);
    if (!constant)
        return -1;
    __int128 square_a = (unsigned __int128)arguments[0] * arguments[0];
    __int128 square_b = (unsigned __int128)arguments[1] * arguments[1];
    __int128 centre = (square_b - square_a) / 2 - (__int128)constant->prefix;
    bool negative = centre < 0;
    unsigned __int128 magnitude = negative ? (unsigned __int128)-centre : (unsigned __int128)centre;
    if (magnitude <= 4)
        return 0;
    unsigned __int128 low = magnitude - 4, high = magnitude + 4;
    uint64_t lower[2] = {(uint64_t)low, low >> 64}, upper[2] = {(uint64_t)high, high >> 64};
    numf_t *r = NULL;
    int status = numf_round_interval_words(lower, upper, 2, -120, negative, precision, &r);
    if (status <= 0)
        return status;
    unsigned __int128 product = (unsigned __int128)arguments[0] * arguments[1];
    uint64_t words[2] = {(uint64_t)product, product >> 64};
    numf_t *i = numf_from_words(words, 2, -120, real->negative == imaginary->negative, precision);
    if (!i) {
        numf_free(r);
        return -1;
    }
    *real_result = r;
    *imaginary_result = i;
    return 1;
}

/* The admitted dyadic fits three words on this grid. Its low whole word is zero, so form
 * the signed difference directly and normalise it once, with no general temporary integer views. */
static bool inverse_normal_radicand(const numf_view_t *input, const uint64_t *constant,
                                    uint64_t *normalised, int *exponent)
{
    unsigned shift = (unsigned)(input->scale + 184), whole = shift / 64, part = shift % 64;
    uint64_t middle = 0, high;
    if (whole == 1) {
        middle = input->words[0] << part;
        high = part ? input->words[0] >> (64 - part) : 0;
        if (input->count == 2)
            high |= input->words[1] << part;
    } else
        high = input->words[0] << part;
    uint64_t words[3], difference;
    uint64_t borrow = __builtin_sub_overflow(UINT64_C(0), constant[0], words);
    uint64_t next = __builtin_sub_overflow(middle, constant[1], &difference);
    next |= __builtin_sub_overflow(difference, borrow, words + 1);
    borrow = __builtin_sub_overflow(high, constant[2], &difference);
    borrow |= __builtin_sub_overflow(difference, next, words + 2);
    if (borrow || !words[2])
        return false;
    unsigned bits = 192 - (unsigned)__builtin_clzll(words[2]);
    if (bits < 180 || bits > 187)
        return false;
    *exponent = ((int)bits - 184) / 2;
    if (bits < 184 && (((int)bits - 184) % 2))
        --*exponent;
    shift = (unsigned)(7 - 2 * *exponent);
    normalised[0] = 0;
    normalised[1] = words[0] << shift;
    normalised[2] = (words[1] << shift) | (words[0] >> (64 - shift));
    normalised[3] = (words[2] << shift) | (words[1] >> (64 - shift));
    return true;
}

/* The coarse integer root encloses the normalised radicand within sixteen root units.
 * The source is exact on the 184-bit grid. Truncating the borrowed 248-bit normaliser by one whole word,
 * including the constant's finer rounding, changes the squared root by less than 2^-182. The admitted
 * approximate root is at least 1/4, so the root error is below 2^-180, far below one 128-bit root-grid unit.
 * Seventeen units therefore enclose the complete mathematical answer. Borrowing the
 * existing constant's upper three words needs no extra table or rounded temporary.
 * Carry the factor two into normalisation: (x-C)*2^(71-2e) uses the same integer grid. */
static int normal_logpdfinv_pair(const numf_view_t *input, size_t precision, numf_t **result)
{
    if (precision > 106 || !input->count || input->count > 2 || !input->negative ||
        input->scale < -120 || (__int128)input->scale + (input->count - 1) * 64 + 64 -
                                  __builtin_clzll(input->words[input->count - 1]) > 3)
        return 0;
    const normal_fixed_t *constant = normal_fixed_borrow(false);
    if (!constant)
        return -1;
    uint64_t normalised[4];
    int exponent;
    if (!inverse_normal_radicand(input, constant->wide_logarithm + 1, normalised, &exponent))
        return 0;
    unsigned __int128 root = num_integer_sqrt_quad_coarse(normalised);
    if (root > ~(unsigned __int128)0 - 17)
        return 0;
    if (root >= ((unsigned __int128)1 << 127) + 17) {
        unsigned dropped = 128 - (unsigned)precision;
        unsigned __int128 halfway = (unsigned __int128)1 << (dropped - 1);
        unsigned __int128 tail = root & (((unsigned __int128)1 << dropped) - 1);
        if (tail + 17 < halfway || tail > halfway + 17) {
            *result = numf_round_exact_pair(root, exponent - 127, false, precision);
            return *result ? 1 : -1;
        }
    }
    unsigned __int128 low = root - 17, high = root + 17;
    uint64_t lower[2] = {(uint64_t)low, (uint64_t)(low >> 64)};
    uint64_t upper[2] = {(uint64_t)high, (uint64_t)(high >> 64)};
    return numf_round_interval_words(lower, upper, 2, exponent - 127, false, precision, result);
}

/* Exact source words and the finer normaliser share one grid. Their two truncations and
 * constant rounding fit within four grid units. The root's exact integer remainder then
 * proves final rounding without constructing floating subtraction or square-root work owners. */
static int normal_logpdfinv_dyadic(const numf_view_t *input, size_t precision, numf_t **result)
{
    if (precision > 512 || !input->count || !input->negative ||
        (__int128)input->scale + (input->count - 1) * 64 + 64 -
            __builtin_clzll(input->words[input->count - 1]) > 3)
        return 0;
    size_t fractional = precision + 64;
    const numf_t *constant = numf_constant_borrow(NUMF_CONST_LOG_SQRT_2PI, fractional + 8);
    numf_view_t fixed;
    if (!constant || !numf_borrow(constant, &fixed))
        return -1;
    uint64_t linear[12], normaliser[12], words[13];
    number_integer_view_t source = {.words = input->words, .count = input->count};
    number_integer_view_t logarithm = {.words = fixed.words, .count = fixed.count};
    source.count = fixed_import(linear, &source, (__int128)input->scale + fractional + 1);
    logarithm.count = fixed_import(normaliser, &logarithm, (__int128)fixed.scale + fractional + 1);
    if (source.count == SIZE_MAX || logarithm.count == SIZE_MAX)
        return -1;
    source.words = linear;
    logarithm.words = normaliser;
    bool negative;
    size_t count = num_integer_sum_words(words, &source, &logarithm, true, &negative);
    if (count == SIZE_MAX)
        return -1;
    if (!count || negative)
        return 0;
    size_t magnitude_bits = (count - 1) * 64 + 64u - (unsigned)__builtin_clzll(words[count - 1]);
    if ((__int128)magnitude_bits - fractional < 8 - (__int128)precision)
        return 0;
    numf_view_t radicand = {.words = words, .count = count, .scale = -(int64_t)fractional,
                            .precision = fractional};
    return numf_sqrt_enclosed_view(&radicand, -(__int128)fractional + 2, precision, result);
}

/* The native root is only a candidate. Exact squared midpoint boundaries prove binary64
 * rounding, including the smaller spacing below powers of two. Coarser requested budgets
 * retain a bounded Newton correction and the shared endpoint rounding policy. */
int numf_normal_logpdfinv_short(const numf_view_t *input, size_t precision, numf_t **result)
{
    if (precision > 106)
        return normal_logpdfinv_dyadic(input, precision, result);
    if (precision > 53)
        return normal_logpdfinv_pair(input, precision, result);
    if (input->count != 1 || !input->negative || input->scale < -60 || input->scale > 3 ||
        (__int128)input->scale + 64 - __builtin_clzll(input->words[0]) > 3 || fegetround() != FE_TONEAREST)
        return 0;
    const normal_fixed_t *constant = normal_fixed_borrow(false);
    if (!constant)
        return -1;
    unsigned __int128 linear = (unsigned __int128)input->words[0] << (unsigned)(input->scale + 121);
    unsigned __int128 normaliser = constant->prefix * 2;
    if (linear <= normaliser)
        return 0;
    unsigned __int128 radicand = linear - normaliser;
    if (radicand < (unsigned __int128)1 << 116 || radicand > (unsigned __int128)1 << 124)
        return 0;
    double seed = sqrt(ldexp((double)(uint64_t)(radicand >> 64), -56));
    uint64_t encoded;
    memcpy(&encoded, &seed, sizeof(encoded));
    uint64_t significand = (encoded & ((UINT64_C(1) << 52) - 1)) | (UINT64_C(1) << 52);
    int scale = (int)((encoded >> 52) & 2047) - 1023 - 52;
    if (precision == 53) {
        for (unsigned attempt = 0; attempt < 2; ++attempt) {
            significand = (encoded & ((UINT64_C(1) << 52) - 1)) | (UINT64_C(1) << 52);
            scale = (int)((encoded >> 52) & 2047) - 1023 - 52;
            bool power = significand == (UINT64_C(1) << 52);
            unsigned __int128 lower = power ? 4 * significand - 1 : 2 * significand - 1;
            unsigned __int128 upper = 2 * significand + 1;
            lower = (lower * lower) << (unsigned)(2 * scale + (power ? 116 : 118));
            upper = (upper * upper) << (unsigned)(2 * scale + 118);
            if (radicand - 4 > lower && radicand + 4 < upper) {
                unsigned trailing = (unsigned)__builtin_ctzll(significand);
                *result = numf_capture_short_value(significand >> trailing, 53 - trailing,
                                                    (int64_t)scale + trailing, false, precision);
                return *result ? 1 : -1;
            }
            if (radicand + 4 < lower)
                --encoded;
            else if (radicand - 4 > upper)
                ++encoded;
            else
                return 0;
        }
        return 0;
    }
    /* The corrected seed's squared error and correction rounding lie below 2^-94 relative;
     * the normaliser radius is smaller still. The 2^-92 enclosure is deliberately wider. */
    unsigned __int128 square = ((unsigned __int128)significand * significand) << (unsigned)(2 * scale + 120);
    __int128 residual = radicand >= square ? (__int128)(radicand - square) : -(__int128)(square - radicand);
    double correction = ldexp((double)residual, -120) / (2 * seed), high = seed + correction;
    qfloat_t value = {high, correction - (high - seed)};
    return numf_round_qfloat_interval(value, 92, precision, result);
}

/* Wide original dyadics retain their full square without imposing this scratch frame on short calls. */
static __attribute__((noinline)) int normal_logpdf_wide(const numf_view_t *input, size_t precision,
                                                       numf_t **result)
{
    if (precision > SIZE_MAX - 96 || input->count > SIZE_MAX / 2) {
        errno = EOVERFLOW;
        return -1;
    }
    size_t fractional = precision + 32;
    const numf_t *constant = numf_constant_borrow(NUMF_CONST_LOG_SQRT_2PI, fractional + 8);
    numf_view_t normaliser;
    if (!constant || !numf_borrow(constant, &normaliser))
        return -1;
    /* Whole-word trimming keeps the normaliser borrowed and fixes the common grid to its
     * existing radix. At least precision+32 bits remain; omitted low words add below one
     * grid unit, just as the preceding shifted import did. No rounded owner is created. */
    size_t bits = normaliser.count * 64 - (size_t)__builtin_clzll(normaliser.words[normaliser.count - 1]);
    size_t skip = bits > fractional ? (bits - fractional) / 64 : 0;
    normaliser.words += skip;
    normaliser.count -= skip;
    normaliser.scale += (int64_t)(skip * 64);
    if (-(__int128)normaliser.scale > fractional)
        fractional = (size_t)-(__int128)normaliser.scale;
    if (fractional > SIZE_MAX - 70) {
        errno = EOVERFLOW;
        return -1;
    }
    size_t count = (fractional + 7 + 63) / 64 + 1;
    size_t product_count = 2 * input->count;
    if (product_count > SIZE_MAX / sizeof(uint64_t) ||
        count > (SIZE_MAX / sizeof(uint64_t) - product_count) / 4) {
        errno = EOVERFLOW;
        return -1;
    }
    size_t capacity = product_count + 4 * count;
    uint64_t local[512], *storage = capacity <= 512 ? local : malloc(capacity * sizeof(*storage));
    if (!storage)
        return -1;
    uint64_t *left = storage + product_count, *right = left + count;
    uint64_t *lower = right + count, *upper = lower + count;
    int status = -1;
    __int128 square_scale = (__int128)input->scale * 2 - 1;
    size_t used;
    size_t product_shift = input->count >= 32 ? (input->count - 3) * 64 : 0;
    if (input->count >= 32 && input->count <= NUM_INTEGER_UPPER_PRODUCT_WORDS &&
        square_scale + product_shift + fractional <= -66) {
        /* The shared upper square omits less than3*2^64 of its lowest grid units.
         * Dropping at least66 further bits makes that deficit smaller than one common
         * grid unit. Truncation and the normaliser still fit the same four-unit radius. */
        if (!num_integer_product_block_upper_words(storage, input->words, input->words, input->count, 3))
            goto finish;
        used = input->count + 3;
        while (used && !storage[used - 1])
            --used;
        square_scale += product_shift;
    } else
        used = num_integer_product_span(storage, input->words, input->count, input->words, input->count);
    if (used == SIZE_MAX)
        goto finish;
    number_integer_view_t square = {.words = storage, .count = used};
    number_integer_view_t fixed = {.words = normaliser.words, .count = normaliser.count};
    square.count = fixed_import(left, &square, square_scale + fractional);
    if ((__int128)normaliser.scale + fractional) {
        fixed.count = fixed_import(right, &fixed, (__int128)normaliser.scale + fractional);
        fixed.words = right;
    }
    if (square.count == SIZE_MAX || fixed.count == SIZE_MAX)
        goto finish;
    square.words = left;
    bool negative;
    used = num_integer_sum_words(lower, &square, &fixed, false, &negative);
    if (used == SIZE_MAX)
        goto finish;
    size_t significant = (used - 1) * 64 + 64 - (unsigned)__builtin_clzll(lower[used - 1]);
    size_t discarded = significant > precision ? significant - precision : 0;
    if (discarded > 4 && discarded < 128) {
        unsigned __int128 tail = lower[0];
        if (discarded > 64)
            tail |= (unsigned __int128)lower[1] << 64;
        unsigned __int128 halfway = (unsigned __int128)1 << (discarded - 1);
        tail &= halfway | (halfway - 1);
        /* Four grid units cannot reach a rounding boundary when the centre is farther
         * than four from its nearest midpoint. A binade edge has at least eight grid
         * units of half-spacing under this guard. Retain the full endpoint fallback. */
        if (tail > halfway + 4 || tail + 4 < halfway) {
            *result = numf_round_tail(lower, used, -(int64_t)fractional, true, precision, 0);
            status = *result ? 1 : -1;
            goto finish;
        }
    }
    memcpy(upper, lower, used * sizeof(*upper));
    lower[used] = upper[used] = 0;
    uint64_t borrow = lower[0] < 4, carry = upper[0] > UINT64_MAX - 4;
    lower[0] -= 4;
    upper[0] += 4;
    for (size_t i = 1; i <= used && (borrow || carry); ++i) {
        uint64_t a = lower[i], b = upper[i];
        lower[i] -= borrow;
        upper[i] += carry;
        borrow &= !a;
        carry &= b == UINT64_MAX;
    }
    status = numf_round_interval_words(lower, upper, used + 1, -(int64_t)fractional, true, precision, result);
finish:
    if (storage != local)
        free(storage);
    return status;
}

/* Exact dyadics need no source-capture radius. The short grid and wide fallback retain the
 * same four-unit enclosure, constructing only the accepted final owner. */
int numf_normal_logpdf_dyadic(const numf_view_t *input, size_t precision, numf_t **result)
{
    if (!input->count || (__int128)input->scale + (input->count - 1) * 64 + 64 -
                             __builtin_clzll(input->words[input->count - 1]) > 3)
        return 0;
    if (precision <= 106) {
        int status = normal_logpdf_short(input, precision, result);
        if (status)
            return status;
    }
    return normal_logpdf_wide(input, precision, result);
}

/* Preserve the exact square in scratch and allocate only the combined negative quadratic. */
static numf_t *normal_quadratic(const numf_t *x, const numf_t *constant, size_t working)
{
    numf_view_t input, normaliser;
    if (!numf_borrow(x, &input) || !numf_borrow(constant, &normaliser))
        return NULL;
    __int128 scale = (__int128)input.scale * 2 - 1;
    if (scale < INT64_MIN || scale > INT64_MAX || input.count > SIZE_MAX / sizeof(uint64_t) / 2) {
        errno = EOVERFLOW;
        return NULL;
    }
    uint64_t local[128], *square = input.count <= 64 ? local : malloc(2 * input.count * sizeof(*square));
    if (!square)
        return NULL;
    size_t count = num_integer_product_span(square, input.words, input.count, input.words, input.count);
    numf_view_t product = {.words = square, .count = count, .scale = (int64_t)scale,
                           .negative = true, .precision = working};
    numf_t *result = count == SIZE_MAX ? NULL :
        numf_binary_views(&product, &normaliser, NUMF_SUBTRACT, working);
    if (square != local)
        free(square);
    return result;
}

/* The shared126-grid exponential already supplies a relative2^-121 enclosure. The normaliser
 * prefix and fixed-grid product fit the wider2^-120 radius: their relative errors are each
 * below2^-123 because the normaliser exceeds1/4 and the reduced product exceeds1/8. Original quadratic
 * uncertainty enters separately through exp's relative condition, with a factor16 allowance. */
static int normal_exp_pair(const numf_t *argument, __int128 error, size_t precision, numf_t **result)
{
    if (precision <= 53 || precision > 106 || error >= -4)
        return 0;
    uint64_t digits[2];
    int64_t scale;
    int status = numf_exponential_pair_value_work(argument, false, digits, &scale);
    if (status <= 0)
        return status;
    const normal_fixed_t *normaliser = normal_fixed_borrow(true);
    if (!normaliser)
        return -1;
    unsigned __int128 value = (unsigned __int128)digits[1] << 64 | digits[0];
    value = numf_grid_product_126(value, normaliser->prefix);
    unsigned bits = 128u - (unsigned)__builtin_clzll((uint64_t)(value >> 64));
    __int128 exponent = larger((__int128)bits - 120, error + bits + 4);
    if (exponent < 0 || exponent >= 127)
        return 0;
    unsigned __int128 radius = (unsigned __int128)1 << (unsigned)exponent;
    if (value < radius || value > (unsigned __int128)-1 - radius)
        return 0;
    unsigned __int128 low = value - radius, high = value + radius;
    uint64_t lower[2] = {(uint64_t)low, low >> 64}, upper[2] = {(uint64_t)high, high >> 64};
    return numf_round_interval_words(lower, upper, 2, scale, false, precision, result);
}

/* Preserve a genuinely short dyadic argument instead of making it dense by adding log(sqrt(2*pi)).
 * Exact binary reduction keeps |r|<1 and needs at most eight squares. Their relative amplification
 * is at most4^s. The existing elementary allowance, two normaliser/product roundings and original
 * quadratic uncertainty are included independently before the final common-rounding decision. */
static int normal_exp_sparse(const numf_t *argument, __int128 error, size_t working,
                              size_t precision, numf_t **result)
{
    __int128 top = numf_top(argument);
    if (top > 8 || error >= -4)
        return 0;
    unsigned squares = top > 0 ? (unsigned)top : 0;
    numf_t *reduced = squares ? numf_scaled(argument, -(int64_t)squares, false, working) : NULL;
    if (squares && !reduced)
        return -1;
    numf_t *value = numf_eval_work(NUMF_EXP, squares ? reduced : argument, working);
    numf_free(reduced);
    if (!value)
        return -1;
    for (unsigned i = 0; i < squares; ++i) {
        numf_t *square = numf_binary(value, value, NUMF_MULTIPLY, working);
        numf_free(value);
        value = square;
        if (!value)
            return -1;
    }
    const numf_t *normaliser = numf_constant_borrow(NUMF_CONST_INV_SQRT_2PI, working);
    numf_t *normalised = normaliser ? numf_binary(value, normaliser, NUMF_MULTIPLY, working) : NULL;
    numf_free(value);
    if (!normalised)
        return -1;
    unsigned logarithm = 64u - (unsigned)__builtin_clzll(working);
    __int128 radius = larger(error + working + 4, 2 * squares + 24 + logarithm);
    int status = radius <= UINT_MAX ? numf_round_relative(normalised, (unsigned)radius, precision, result) : 0;
    numf_free(normalised);
    return status;
}

/* Exact binary reduction enters the existing enclosed exponential series directly.
 * Each squaring amplifies the relative radius by at most four, including its own rounding.
 * Original argument uncertainty is restored after reconstruction, rather than rounded away. */
static int normal_exp_short(const numf_t *argument, __int128 error, size_t working,
                             size_t precision, numf_t **result)
{
    __int128 top = numf_top(argument);
    if (precision > 256 || top < -16 || top > 8)
        return 0;
    unsigned squares = top > 0 ? (unsigned)top : 0;
    size_t intermediate = precision + (working - precision) / 4 + 2 * squares;
    numf_t *reduced = squares ? numf_scaled(argument, -(int64_t)squares, false, working) : NULL;
    if (squares && !reduced)
        return -1;
    numf_t *value = NULL;
    int status = numf_series_certified(NUMF_EXP, squares ? reduced : argument, intermediate, &value);
    numf_free(reduced);
    if (status <= 0)
        return status;
    for (unsigned i = 0; i < squares; ++i) {
        numf_t *square = numf_binary(value, value, NUMF_MULTIPLY, intermediate);
        numf_free(value);
        value = square;
        if (!value)
            return -1;
    }
    const numf_t *normaliser = numf_constant_borrow(NUMF_CONST_INV_SQRT_2PI, intermediate);
    numf_t *normalised = normaliser ? numf_binary(value, normaliser, NUMF_MULTIPLY, intermediate) : NULL;
    numf_free(value);
    value = normalised;
    if (!value)
        return -1;
    __int128 radius = larger(2 * squares + 7, error + intermediate + 5);
    status = radius <= UINT_MAX ? numf_round_relative(value, (unsigned)radius, precision, result) : 0;
    numf_free(value);
    return status;
}

static int normal_forward(const numf_t *x, bool logarithmic, size_t working,
                           size_t precision, numf_t **result)
{
    bool sparse = !logarithmic && precision > 256 && numf_significand_bits(x) <= 128;
    if (!logarithmic && (precision <= 256 || sparse)) {
        numf_t *quadratic = numf_binary(x, x, NUMF_MULTIPLY, working);
        if (!quadratic)
            return -1;
        quadratic = numf_scaled_take(quadratic, -1, true);
        if (!quadratic)
            return -1;
        __int128 error = numf_top(quadratic) - working + 6;
        int status = sparse ? normal_exp_sparse(quadratic, error, working, precision, result) :
                                 normal_exp_pair(quadratic, error, precision, result);
        if (!status && !sparse)
            status = normal_exp_short(quadratic, error, working, precision, result);
        numf_free(quadratic);
        if (status)
            return status;
    }
    const numf_t *constant = numf_constant_borrow(NUMF_CONST_LOG_SQRT_2PI, working);
    numf_t *values[3] = {NULL, constant ? normal_quadratic(x, constant, working) : NULL, NULL};
    int status = -1;
    if (!values[1])
        goto finish;
    /* Squaring one relative input ulp contributes fewer than four product ulps.
     * Scaling is exact and the two negative summands cannot cancel. */
    __int128 error = numf_top(values[1]) - working + 6;
    if (logarithmic) {
        status = numf_round_relative(values[1], 7, precision, result);
        goto finish;
    }
    if (error >= -4) {
        status = 0;
        goto finish;
    }
    values[2] = numf_eval_work(NUMF_EXP, values[1], working);
    if (!values[2])
        goto finish;
    __int128 radius = larger(error + working + 3,
        numf_top(values[1]) + 20 + 64u - (unsigned)__builtin_clzll(working));
    status = radius >= 0 && radius <= UINT_MAX ?
        numf_round_relative(values[2], (unsigned)radius, precision, result) : 0;
finish:
    numf_clear(values, 3);
    return status;
}

static int normal_inverse(const numf_t *x, bool logarithmic, size_t working,
                           size_t precision, numf_t **result)
{
    numf_view_t input;
    if (!numf_borrow(x, &input))
        return -1;
    if (!logarithmic && (!input.count || input.negative)) {
        errno = EDOM;
        return -1;
    }
    const numf_t *constant = numf_constant_borrow(NUMF_CONST_LN_2PI, working);
    numf_t *values[3] = {constant && !logarithmic ? numf_eval_work(NUMF_LOG, x, working) : NULL};
    const numf_t *base = logarithmic ? x : values[0];
    int status = -1;
    numf_view_t linear, normaliser;
    if (!constant || !base || !numf_borrow(base, &linear) || !numf_borrow(constant, &normaliser))
        goto finish;
    __int128 error = logarithmic ? numf_top(x) - working + 1 :
        larger(0, numf_top(values[0])) - working + 18 + 64u - (unsigned)__builtin_clzll(working);
    if (linear.scale == INT64_MAX) {
        errno = EOVERFLOW;
        goto finish;
    }
    ++linear.scale;
    linear.negative = !linear.negative;
    values[1] = numf_binary_views(&linear, &normaliser, NUMF_SUBTRACT, working);
    if (!values[1])
        goto finish;
    __int128 peak = larger(numf_top(base) + 1, numf_top(constant));
    error = larger(error + 1, peak - working + 3) + 2;
    __int128 top = numf_top(values[1]);
    if (top <= error + 3) {
        status = 0;
        goto finish;
    }
    numf_view_t radicand;
    if (!numf_borrow(values[1], &radicand))
        goto finish;
    if (radicand.negative) {
        errno = EDOM;
        goto finish;
    }
    status = numf_sqrt_enclosed_view(&radicand, error, precision, result);
    if (status)
        goto finish;
    values[2] = numf_sqrt(values[1], working);
    if (!values[2]) {
        status = -1;
        goto finish;
    }
    /* The separated positive radicand exceeds eight error radii.
     * The root's relative perturbation is below twice that of the radicand. */
    __int128 allowance = larger(8, error + working - top + 4);
    status = allowance <= UINT_MAX ?
        numf_round_relative(values[2], (unsigned)allowance, precision, result) : 0;
finish:
    numf_clear(values, 3);
    return status;
}

/* Closed operation bits share forward and inverse mathematics without dispatch by function names. */
int numf_normal_enclosed(const numf_t *x, unsigned operation, size_t working,
                          size_t precision, numf_t **result)
{
    if (!x || operation > 3 || !result || working < 32 || working <= precision ||
        !num_precision_valid(working) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    return operation & 2 ? normal_inverse(x, (operation & 1) != 0, working, precision, result) :
                           normal_forward(x, (operation & 1) != 0, working, precision, result);
}
