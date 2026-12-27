/**
 * @file numf_series.c
 * @brief Shared fixed-point workspace for reduced exponential, logarithmic and trigonometric families.
 *
 * Each evaluation imports its argument once, reuses bounded word buffers for products and word quotients,
 * and allocates finite owners only at the final rounding checks. Compact circular and hyperbolic families
 * evaluate exact reciprocal-factorial digits by fixed-width Horner products, avoiding word division
 * within each polynomial step while retaining the same endpoint enclosure. Wider reduced polynomials
 * import maintained 1280-bit coefficients through the same shared word-shift kernels. Wide odd-power families
 * group their positive or alternating polynomial into blocks sharing a short table of powers, replacing hundreds of
 * full-width products with scalar quotients and roughly twice the square root of that product count.
 * Wide precision uses one workspace allocation. The family callers establish reduced intervals and retain
 * guarded refinement. Contracting integer polylogarithms reuse the same fixed-word Horner machinery
 * with immutable reciprocal-power coefficients and a separately bounded analytic tail. These kernels
 * do not claim a universal correct-rounding certificate. Integer multiplication and shifts use the same
 * controlled kernels as the rest of Number, without exposing concrete integer layouts.
 */
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS
#include "number_clausen.h"
#define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS
#include "number_polylog.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

/* Import the complete finite magnitude once before truncating it to the shared compact grid. */
bool numf_series_import_pair124(uint64_t output[2], const numf_view_t *source)
{
    number_integer_view_t input = {.words = source->words, .count = source->count};
    __int128 shift = (__int128)source->scale + 124;
    __int128 top = source->count ? (__int128)source->scale + 64 * (source->count - 1) +
        64 - __builtin_clzll(source->words[source->count - 1]) : 0;
    if (shift > SIZE_MAX || -shift > SIZE_MAX || top > 4) {
        errno = EOVERFLOW;
        return false;
    }
    uint64_t digits[4] = {0};
    size_t count = shift < 0 ? num_integer_shift_right_words(digits, &input, (size_t)-shift, NULL, NULL) :
                              num_integer_shift_left_words(digits, &input, (size_t)shift);
    if (count == SIZE_MAX || count > 2) {
        if (count != SIZE_MAX)
            errno = EOVERFLOW;
        return false;
    }
    output[0] = digits[0];
    output[1] = digits[1];
    return true;
}

/* Exact floor(2^128/n!) digits and a direct precision-bucket term count. Regenerate together
 * with tools/generate_numf_series.c; truncating these digits to a coarser grid remains exact. */
static const uint64_t even_inverse_factorials[17][2] = {
    [ 0] = {UINT64_C(0x0000000000000000), UINT64_C(0x8000000000000000)}, /* 1/2! */
    [ 1] = {UINT64_C(0xaaaaaaaaaaaaaaaa), UINT64_C(0x0aaaaaaaaaaaaaaa)}, /* 1/4! */
    [ 2] = {UINT64_C(0x05b05b05b05b05b0), UINT64_C(0x005b05b05b05b05b)}, /* 1/6! */
    [ 3] = {UINT64_C(0xa01a01a01a01a01a), UINT64_C(0x0001a01a01a01a01)}, /* 1/8! */
    [ 4] = {UINT64_C(0xd71cbbc05b4fa999), UINT64_C(0x0000049f93edde27)}, /* 1/10! */
    [ 5] = {UINT64_C(0x6c4bdaa26d4c3d67), UINT64_C(0x00000008f76c77fc)}, /* 1/12! */
    [ 6] = {UINT64_C(0x603e4e905d6f8a2e), UINT64_C(0x000000000c9cba54)}, /* 1/14! */
    [ 7] = {UINT64_C(0xf399dc0f88ec32b5), UINT64_C(0x00000000000d73f9)}, /* 1/16! */
    [ 8] = {UINT64_C(0x3c31dcbecbbdd802), UINT64_C(0x0000000000000b41)}, /* 1/18! */
    [ 9] = {UINT64_C(0x950ae900808941ea), UINT64_C(0x0000000000000007)}, /* 1/20! */
    [10] = {UINT64_C(0x04338e5b6dfe14a5), UINT64_C(0x0000000000000000)}, /* 1/22! */
    [11] = {UINT64_C(0x0001f2cf01972f57), UINT64_C(0x0000000000000000)}, /* 1/24! */
    [12] = {UINT64_C(0x000000c4742fe352), UINT64_C(0x0000000000000000)}, /* 1/26! */
    [13] = {UINT64_C(0x0000000042862898), UINT64_C(0x0000000000000000)}, /* 1/28! */
    [14] = {UINT64_C(0x000000000013932c), UINT64_C(0x0000000000000000)}, /* 1/30! */
    [15] = {UINT64_C(0x000000000000050d), UINT64_C(0x0000000000000000)}, /* 1/32! */
    [16] = {UINT64_C(0x0000000000000001), UINT64_C(0x0000000000000000)}, /* 1/34! */
};

static const uint64_t odd_inverse_factorials[17][2] = {
    [ 0] = {UINT64_C(0xaaaaaaaaaaaaaaaa), UINT64_C(0x2aaaaaaaaaaaaaaa)}, /* 1/3! */
    [ 1] = {UINT64_C(0x2222222222222222), UINT64_C(0x0222222222222222)}, /* 1/5! */
    [ 2] = {UINT64_C(0x00d00d00d00d00d0), UINT64_C(0x000d00d00d00d00d)}, /* 1/7! */
    [ 3] = {UINT64_C(0x671f5583911ca002), UINT64_C(0x00002e3bc74aad8e)}, /* 1/9! */
    [ 4] = {UINT64_C(0x138e3f9d1f92e0df), UINT64_C(0x0000006b99159fd5)}, /* 1/11! */
    [ 5] = {UINT64_C(0x43684be51c198e91), UINT64_C(0x00000000b092309d)}, /* 1/13! */
    [ 6] = {UINT64_C(0x399dc0f88ec32b58), UINT64_C(0x0000000000d73f9f)}, /* 1/15! */
    [ 7] = {UINT64_C(0x3b81856a53593028), UINT64_C(0x000000000000ca96)}, /* 1/17! */
    [ 8] = {UINT64_C(0xa4da340a0ab92650), UINT64_C(0x0000000000000097)}, /* 1/19! */
    [ 9] = {UINT64_C(0x5c6e3bdb73d5c62f), UINT64_C(0x0000000000000000)}, /* 1/21! */
    [10] = {UINT64_C(0x002ec368262c7033), UINT64_C(0x0000000000000000)}, /* 1/23! */
    [11] = {UINT64_C(0x000013f3ccdd165f), UINT64_C(0x0000000000000000)}, /* 1/25! */
    [12] = {UINT64_C(0x0000000746ac70b7), UINT64_C(0x0000000000000000)}, /* 1/27! */
    [13] = {UINT64_C(0x00000000024b3f31), UINT64_C(0x0000000000000000)}, /* 1/29! */
    [14] = {UINT64_C(0x000000000000a1a6), UINT64_C(0x0000000000000000)}, /* 1/31! */
    [15] = {UINT64_C(0x0000000000000027), UINT64_C(0x0000000000000000)}, /* 1/33! */
    [16] = {UINT64_C(0x0000000000000000), UINT64_C(0x0000000000000000)}, /* 1/35! */
};

static const unsigned char polynomial_terms[16] = {
    [ 0] =  2,
    [ 1] =  3,
    [ 2] =  5,
    [ 3] =  6,
    [ 4] =  7,
    [ 5] =  8,
    [ 6] =  9,
    [ 7] = 10,
    [ 8] = 11,
    [ 9] = 11,
    [10] = 12,
    [11] = 13,
    [12] = 14,
    [13] = 15,
    [14] = 16,
    [15] = 16,
};

typedef struct {
    size_t count;
    size_t fractional;
    uint64_t *product;
    const uint64_t *factor;
    number_integer_view_t factor_view;
    size_t factor_zeros;
} series_workspace_t;

static size_t word_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

static bool import_argument(series_workspace_t *work, uint64_t *argument, const numf_view_t *view)
{
    number_integer_view_t source = {.words = view->words, .count = view->count};
    __int128 shift = (__int128)view->scale + work->fractional;
    if (shift > SIZE_MAX || -shift > SIZE_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    size_t count = shift >= 0 ? num_integer_shift_left_words(work->product, &source, (size_t)shift) :
        num_integer_shift_right_words(work->product, &source, (size_t)-shift, NULL, NULL);
    if (count == SIZE_MAX || count > work->count)
        return false;
    memcpy(argument, work->product, count * sizeof(*argument));
    return true;
}

/* The recurrence factor is immutable until its last multiplication; cache its leading/trailing zero spans. */
static void fixed_factor(series_workspace_t *work, const uint64_t *factor)
{
    size_t count = word_count(factor, work->count), first = 0;
    while (first < count && !factor[first])
        ++first;
    work->factor = factor;
    work->factor_view = (number_integer_view_t){.words = factor + first, .count = count - first};
    work->factor_zeros = first;
}

static bool multiply(series_workspace_t *work, uint64_t *out, const uint64_t *a, const uint64_t *b)
{
    number_integer_view_t left = {.words = a, .count = word_count(a, work->count)};
    number_integer_view_t right;
    size_t first = 0, second = 0;
    while (first < left.count && !a[first])
        ++first;
    left.words += first;
    left.count -= first;
    if (b == work->factor) {
        right = work->factor_view;
        second = work->factor_zeros;
    } else {
        right = (number_integer_view_t){.words = b, .count = word_count(b, work->count)};
        while (second < right.count && !b[second])
            ++second;
        right.words += second;
        right.count -= second;
    }
    size_t zeros = (first + second) * 64, used;
    uint64_t *rounded = work->product;
    const number_integer_view_t *shifted = NULL;
    unsigned bit = 0;
    if (right.count == 1 && !(right.words[0] & (right.words[0] - 1))) {
        shifted = &left;
        bit = (unsigned)__builtin_ctzll(right.words[0]);
    } else if (left.count == 1 && !(left.words[0] & (left.words[0] - 1))) {
        shifted = &right;
        bit = (unsigned)__builtin_ctzll(left.words[0]);
    }
    if (shifted) {
        size_t power = zeros + bit;
        used = power <= work->fractional ?
            num_integer_shift_right_words(work->product, shifted, work->fractional - power, NULL, NULL) :
            num_integer_shift_left_words(work->product, shifted, power - work->fractional);
    } else {
        size_t count = num_integer_product_span(work->product, left.words, left.count, right.words, right.count);
        if (count == SIZE_MAX)
            return false;
        number_integer_view_t product = {.words = work->product, .count = count};
        if (zeros <= work->fractional) {
            size_t dropped = work->fractional - zeros;
            /* The full product is disjoint and complete before any recurrence operand is overwritten.
             * When the shifted span fits, write it straight into its final bounded term buffer. */
            if (count <= dropped / 64 || count - dropped / 64 <= work->count)
                rounded = out;
            used = num_integer_shift_right_words(rounded, &product, dropped, NULL, NULL);
        } else {
            rounded = work->product + work->count;
            used = num_integer_shift_left_words(work->product + work->count, &product, zeros - work->fractional);
        }
    }
    if (used == SIZE_MAX || used > work->count) {
        if (used != SIZE_MAX)
            errno = EOVERFLOW;
        return false;
    }
    if (rounded != out)
        memcpy(out, rounded, used * sizeof(*out));
    memset(out + used, 0, (work->count - used) * sizeof(*out));
    return true;
}

static void add(uint64_t *sum, const uint64_t *term, size_t count, bool subtract)
{
    (void)num_integer_accumulate_words(sum, term, count, subtract);
}

static void divide(uint64_t *out, const uint64_t *input, size_t count, uint64_t divisor)
{
    if (divisor == 1) {
        memmove(out, input, count * sizeof(*out));
        return;
    }
    size_t used = word_count(input, count);
    memset(out + used, 0, (count - used) * sizeof(*out));
    if (used <= 1) {
        if (used)
            out[0] = input[0] / divisor;
        return;
    }
    (void)num_integer_divide_word_span(out, input, used, divisor);
}

static bool negligible(const uint64_t *term, const uint64_t *sum, size_t count, size_t precision)
{
    size_t t = word_count(term, count), s = word_count(sum, count);
    if (!t)
        return true;
    size_t term_bits = t * 64 - __builtin_clzll(term[t - 1]);
    size_t sum_bits = s ? s * 64 - __builtin_clzll(sum[s - 1]) : 0;
    return sum_bits > term_bits && sum_bits - term_bits > precision + 16;
}

static numf_t *capture(series_workspace_t *work, const uint64_t *words, bool negative,
                       bool twice, size_t precision)
{
    return numf_from_words(words, word_count(words, work->count),
                            -(int64_t)work->fractional + twice, negative, precision);
}

/* Input truncation is <u and the squared step error is <3u, u=2^-fractional.
 * For |x|<1 the first exp term is the imported argument; subsequent terms contract by at most 1/2.
 * For |x|<1/2, atan powers contract by at most 1/4. Their error obeys
 * e_next <= e/4 + 4u, so remains below 6u; division adds less than one unit.
 * Each computed term therefore differs from its exact term by less than 8u. Once a
 * computed term vanishes, the true remaining tail is less than 16u. Integer summation is exact.
 * For atanh on |x|<7/8, the squared recurrence contracts by at most 49/64. Argument/step
 * truncation and product truncation give a power error below 18u, a term error below 19u
 * and a vanishing-term tail below 78u. Their accumulated bound is smaller than the same
 * 64*(iterations+2)^2*u radius, which also encloses expm1 cancellation. */
static numf_t *enclosed_bound(series_workspace_t *work, uint64_t *sum, uint64_t *scratch, bool negative,
                               size_t precision, unsigned __int128 bound, bool *ambiguous)
{
    if (bound > UINT64_MAX && work->count < 2) {
        *ambiguous = true;
        return NULL;
    }
    memset(scratch, 0, work->count * sizeof(*scratch));
    scratch[0] = (uint64_t)bound;
    if (work->count > 1)
        scratch[1] = (uint64_t)(bound >> 64);
    add(sum, scratch, work->count, true);
    memcpy(work->product, sum, work->count * sizeof(uint64_t));
    add(sum, scratch, work->count, false);
    add(sum, scratch, work->count, false);
    numf_t *result = NULL;
    int status = numf_round_interval_words(work->product, sum, work->count,
                                           -(int64_t)work->fractional, negative, precision, &result);
    *ambiguous = status == 0;
    return result;
}

static numf_t *enclosed(series_workspace_t *work, uint64_t *sum, uint64_t *scratch, bool negative,
                         size_t precision, uint64_t iterations, bool *ambiguous)
{
    unsigned __int128 terms = (unsigned __int128)iterations + 2;
    return enclosed_bound(work, sum, scratch, negative, precision, 64 * terms * terms, ambiguous);
}

/* Reuse r^j, r=x*x, within even-width blocks of an odd polynomial. Each positive or alternating block
 * is positive on |x|<1/2, so unsigned fixed-point sums cannot cancel across zero. Its powers have error below
 * 6u, scalar quotients below 7u, and block sums below 8*m*u. Horner contracts by r^m<=1/16;
 * including its rounded multiplier and final x product stays below 64*(N+2)^2*u, the existing
 * seed enclosure. The selected N also leaves an absolute tail below u/64.
 * Block i is later multiplied by r^(i*m), bounded by 2^(-2*exponent*i*m). Dropping at most that
 * many low coefficient bits before scalar division contributes less than u per final term.
 * Whole-word truncation also gives the shared product kernel shorter, zero-trimmed operands.
 * Roughly 2*sqrt(N) wide products replace N. Short blocks additionally share one common denominator. */
/* A short block's product of odd denominators fits at most two words. Multiplying each fixed-point power by
 * its exact complementary factor and dividing the final sum once removes its repeated word divisions.
 * One or two additional head words contain the common factor and the block sum (<4/3 of that factor).
 * Dropped low power words retain the same block-weight error bound; the final quotient adds <u,
 * replacing up to eight individual <u errors. The existing64*(N+2)^2 seed radius therefore remains valid. */
static int common_odd_block(uint64_t *part, uint64_t *term, const uint64_t *powers,
                             size_t count, size_t skipped, size_t offset, size_t length, bool alternating)
{
    unsigned __int128 prefixes[9] = {1}, factors[8];
    if (length > 8)
        return 0;
    unsigned __int128 denominator = 1;
    for (size_t j = 0; j < length; ++j) {
        unsigned __int128 next;
        if (__builtin_mul_overflow(denominator, (unsigned __int128)(2 * (offset + j) + 1), &next))
            return 0;
        denominator = next;
        prefixes[j + 1] = denominator;
    }
    /* Complementary products need no integer division and never exceed the proved common denominator. */
    unsigned __int128 suffix = 1;
    for (size_t j = length; j-- > 0;) {
        factors[j] = prefixes[j] * suffix;
        suffix *= 2 * (offset + j) + 1;
    }
    memset(part, 0, count * sizeof(*part));
    for (size_t j = 0; j < length; ++j) {
        uint64_t factor[2] = {(uint64_t)factors[j], factors[j] >> 64};
        const uint64_t *power = powers + j * count + skipped;
        size_t used = word_count(power, count - skipped);
        memset(term, 0, skipped * sizeof(*term));
        size_t output = num_integer_product_span(term + skipped, power, used, factor, factor[1] ? 2 : 1);
        if (output == SIZE_MAX)
            return -1;
        memset(term + skipped + output, 0, (count - skipped - output) * sizeof(*term));
        add(part, term, count, alternating && (j & 1));
    }
    if (denominator >> 64) {
        size_t used = word_count(part, count), quotient = 0;
        uint64_t remainder[2];
        if (used >= 2)
            quotient = num_integer_divide_pair_words(part, remainder, part, used, denominator);
        memset(part + quotient, 0, (count - quotient) * sizeof(*part));
    } else
        divide(part, part, count, (uint64_t)denominator);
    return 1;
}

static numf_t *odd_rectangular(const numf_t *x, size_t p, bool alternating, bool twice,
                               bool certify, bool *ambiguous)
{
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return NULL;
    size_t fractional = p + 64 + 64u - (unsigned)__builtin_clzll(p);
    unsigned exponent = (unsigned)-numf_top(x);
    size_t terms = (fractional + 8 + 2 * exponent - 1) / (2 * exponent) + 1;
    unsigned width = 64u - (unsigned)__builtin_clzll(terms);
    size_t block = (size_t)1 << ((width - 1) / 2);
    bool common_denominator = block <= 8;
    size_t head_words = common_denominator ? block * (width + 1) > 64 ? 2 : 1 : 0;
    size_t count = (fractional + 2) / 64 + 1 + head_words;
    if (count > SIZE_MAX / sizeof(uint64_t) / (block + 8)) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t slots = (block + 8) * count;
    uint64_t local[slots <= 1024 ? slots : 1];
    uint64_t *storage = slots <= 1024 ? local : calloc(slots, sizeof(*storage));
    if (!storage)
        return NULL;
    if (storage == local)
        memset(storage, 0, slots * sizeof(*storage));
    uint64_t *argument = storage, *powers = argument + count;
    uint64_t *term = powers + (block + 1) * count, *part = term + count, *sum = part + count;
    series_workspace_t work = {.count = count, .fractional = fractional, .product = sum + count};
    numf_t *result = NULL;
    if (!import_argument(&work, argument, &view) || !multiply(&work, powers + count, argument, argument))
        goto finish;
    powers[fractional / 64] = UINT64_C(1) << (fractional % 64);
    fixed_factor(&work, powers + count);
    for (size_t j = 2; j <= block; ++j)
        if (!multiply(&work, powers + j * count, powers + (j - 1) * count, powers + count))
            goto finish;
    fixed_factor(&work, powers + block * count);
    size_t blocks = (terms + block - 1) / block;
    for (size_t i = blocks; i-- > 0;) {
        size_t offset = i * block, length = terms - offset;
        size_t skipped = (2 * exponent * offset) / 64;
        if (skipped >= count)
            skipped = count - 1;
        if (length > block)
            length = block;
        int common = common_denominator ?
            common_odd_block(part, term, powers, count, skipped, offset, length, alternating) : 0;
        if (common < 0)
            goto finish;
        if (!common) {
            memset(part, 0, count * sizeof(*part));
            for (size_t j = 0; j < length; ++j) {
                memset(term, 0, skipped * sizeof(*term));
                divide(term + skipped, powers + j * count + skipped, count - skipped, 2 * (offset + j) + 1);
                add(part, term, count, alternating && (j & 1));
            }
        }
        if (i + 1 < blocks && !multiply(&work, sum, sum, powers + block * count))
            goto finish;
        add(sum, part, count, false);
    }
    if (!multiply(&work, sum, sum, argument))
        goto finish;
    result = certify ? enclosed(&work, sum, term, view.negative, p, terms, ambiguous) :
                       capture(&work, sum, view.negative, twice, p);
    if (result && certify && twice)
        result = numf_scaled_take(result, 1, false);
finish:
    if (storage != local)
        free(storage);
    return result;
}

static numf_t *series_work(numf_series_t series, const numf_t *x, size_t p, bool certify, bool *ambiguous)
{
    static const struct { bool square, one, alternating, twice; } policy[] = {
        [NUMF_SERIES_EXP]   = {false, true,  false, false},
        [NUMF_SERIES_EXPM1] = {false, false, false, false},
        [NUMF_SERIES_LOG]   = {true,  false, false, true },
        [NUMF_SERIES_ATAN]  = {true,  false, true,  false},
        [NUMF_SERIES_ATANH] = {true,  false, false, false},
    };
    if (policy[series].square && p >= 512) {
        __int128 top = numf_top(x);
        if (top >= -32 && top <= -1)
            return odd_rectangular(x, p, policy[series].alternating, policy[series].twice, certify, ambiguous);
    }
    bool reduced_difference = series == NUMF_SERIES_EXPM1;
    unsigned halves = series == NUMF_SERIES_EXP || reduced_difference ? (p < 128 ? 5 : 8) : 0;
    unsigned guard = certify ? (p >= 32 ? 24 : 32) + (reduced_difference ? 8 : 0) : 64;
    size_t fractional = p + guard + 64 - (unsigned)__builtin_clzll(p);
    size_t count = (fractional + 2) / 64 + 1, slots = count * 9;
    uint64_t local[slots <= 1024 ? slots : 1];
    uint64_t *storage = slots <= 1024 ? local : malloc(slots * sizeof(uint64_t));
    if (!storage)
        return NULL;
    memset(storage, 0, slots * sizeof(uint64_t));
    uint64_t *argument = storage, *step = argument + count, *power = step + count;
    uint64_t *term = power + count, *sum = term + count;
    series_workspace_t work = {.count = count, .fractional = fractional, .product = storage + 6 * count};
    numf_view_t view;
    numf_t *result = NULL;
    bool squared = policy[series].square;
    if (!numf_borrow(x, &view) || !import_argument(&work, argument, &view))
        goto finish;
    if (halves) {
        number_integer_view_t original = {.words = argument, .count = word_count(argument, count)};
        size_t used = num_integer_shift_right_words(argument, &original, halves, NULL, NULL);
        if (used == SIZE_MAX)
            goto finish;
        memset(argument + used, 0, (count - used) * sizeof(*argument));
    }
    bool negative = view.negative && squared;
    bool alternating = policy[series].alternating || (view.negative && !squared);
    if (squared) {
        if (!multiply(&work, step, argument, argument))
            goto finish;
        memcpy(power, argument, count * sizeof(uint64_t));
        memcpy(sum, argument, count * sizeof(uint64_t));
    } else {
        memcpy(step, argument, count * sizeof(uint64_t));
        power[fractional / 64] = UINT64_C(1) << (fractional % 64);
        if (policy[series].one)
            sum[fractional / 64] = UINT64_C(1) << (fractional % 64);
        /* A negative expm1 has negative magnitude throughout; accumulate its absolute series. */
        negative = view.negative && !policy[series].one;
    }
    fixed_factor(&work, step);
    uint64_t k;
    for (k = 1; ; ++k) {
        if (!multiply(&work, power, power, step))
            goto finish;
        uint64_t *next = squared ? term : power;
        divide(next, power, count, squared ? 2 * k + 1 : k);
        if (!word_count(next, count))
            break;
        bool subtract = alternating && ((k & 1) != 0);
        if (negative && !squared)
            subtract = !subtract;
        add(sum, next, count, subtract);
        if (!certify && negligible(next, sum, count, p))
            break;
    }
    for (unsigned i = 0; i < halves; ++i) {
        if (reduced_difference) {
            /* expm1(2x)=a*(2+a); for negative x its magnitude is |a|*(2-|a|).
             * Keep the small difference throughout, with no subtraction from a rounded one. */
            if (!multiply(&work, term, sum, sum))
                goto finish;
            add(sum, sum, count, false);
            add(sum, term, count, negative);
        } else if (!multiply(&work, sum, sum, sum))
            goto finish;
    }
    /* The exponential seed's term errors sum to less than16*(k+2)*u. With |x|<1,
     * the derivative of its repeated-power reconstruction is below e*2^halves;
     * successive square truncations contribute less than2^(halves+2)*u. The
     * factor2^(halves+3) covers both, without squaring the already linear seed bound. */
    if (certify && halves) {
        /* The difference seed retains the64*(k+2)^2 bound above. Reconstruction has derivative
         * below e*2^halves; each extra square contributes below2^(halves+2) grid units.
         * Doubling that seed radius and adding three guard powers contains both contributions. */
        unsigned __int128 terms = (unsigned __int128)k + 2;
        unsigned __int128 seed = reduced_difference ? 128 * terms * terms : 16 * terms;
        unsigned __int128 radius = seed << (halves + 3);
        result = enclosed_bound(&work, sum, term, negative, p, radius, ambiguous);
    } else
        result = certify ? enclosed(&work, sum, term, negative, p, k, ambiguous) :
                           capture(&work, sum, negative, policy[series].twice, p);
finish:
    if (storage != local)
        free(storage);
    return result;
}

numf_t *numf_series_work(numf_series_t series, const numf_t *x, size_t precision)
{
    return series_work(series, x, precision, false, NULL);
}

typedef struct {
    long binary_scale;
    unsigned argument_bound;
    unsigned outer_halves;
    bool subtract_one;
    bool paired;
    bool working_pair;
} pair_reconstruction_t;

static bool paired_work(const numf_t *x, size_t p, numf_t **sine, numf_t **cosine,
                         bool certify, bool *ambiguous, unsigned pairing, const pair_reconstruction_t *reconstruction);
static int scaled_exponential_certified(numf_math_t operation, const numf_t *source,
                                        size_t precision, numf_t **result);

typedef struct {
    const numf_t *source;
    size_t precision;
    unsigned pairing;
    int status;
    numf_t *result;
} scalar_pair_request_t;

/* Share the paired kernel's range and cancellation allowance with every public and scalar consumer. */
unsigned numf_pair_error_bits(__int128 input_top, __int128 output_top, bool hyperbolic, size_t working)
{
    bool bounded = input_top == INT64_MIN || (input_top >= -16 && input_top <= 0);
    bool moderate = input_top > 0 && input_top <= 8;
    if (!working || output_top == INT64_MIN || (!bounded && !moderate))
        return 0;
    unsigned radius = 14 + 64u - (unsigned)__builtin_clzll(working);
    if (moderate) {
        __int128 loss = hyperbolic || output_top >= 0 ? 0 : -output_top;
        if (loss > UINT_MAX - radius - (unsigned)input_top - 4)
            return 0;
        radius += (unsigned)input_top + (unsigned)loss + 4;
    }
    return radius;
}

/* A cosine-only seed needs no complementary root. Each later double angle uses one square.
 * Circular absolute error and hyperbolic relative error grow by at most four per step;2*h+4
 * internal guards contain that growth and the final requested-work rounding. Signed finite
 * owners preserve negative circular cosines and large hyperbolic exponents during reconstruction. */
static numf_t *scalar_cosine_work(const numf_t *source, size_t working, bool hyperbolic)
{
    __int128 top = numf_top(source);
    unsigned halves = top > 0 ? (unsigned)top : 0;
    size_t guarded = working + (halves ? 2 * halves + 4 : 0);
    numf_t *reduced = numf_scaled(source, -(int64_t)halves, false, guarded), *unused = NULL, *cosine = NULL;
    bool ok = reduced && paired_work(reduced, guarded, &unused, &cosine, false, NULL, hyperbolic ? 6 : 2, NULL);
    numf_free(reduced);
    numf_free(unused);
    for (unsigned i = 0; ok && i < halves; ++i) {
        numf_t *square = numf_binary(cosine, cosine, NUMF_MULTIPLY, guarded);
        numf_t *doubled = numf_scaled_take(square, 1, false);
        numf_t *next = doubled ? numf_with_long(doubled, -1, NUMF_ADD, guarded) : NULL;
        numf_free(doubled);
        numf_free(cosine);
        cosine = next;
        ok = cosine != NULL;
    }
    if (ok && guarded != working)
        ok = numf_replace(&cosine, numf_with_precision(cosine, working));
    if (!ok) {
        numf_free(cosine);
        cosine = NULL;
    }
    return cosine;
}

/* On 2^-17<=|x|<1, both wide factors retain the pair kernel's relative128*q-ulp contract.
 * The wider2^14*q radius includes source capture. A quotient of two such factors has at most
 * four times their relative error plus one rounded division ulp; eight times that radius suffices.
 * A reciprocal needs at most four times its factor radius. Only the final requested answer escapes
 * the workspace. Moderate arguments use the same binary-scaling and cancellation allowances as
 * public pairs. Declined intervals retain ordinary refinement, never a guessed rounding. */
static void *scalar_pair_workspace(void *context)
{
    scalar_pair_request_t *request = context;
    /* Moderate reconstruction adds input_top+4 radius bits, and reciprocals/quotients
     * add at most three more. Include that growth before choosing the initial budget;
     * otherwise its own radius can exceed the requested output ulp and force a decline.
     * Endpoint acceptance and ordinary refinement remain unchanged. */
    __int128 top = numf_top(request->source);
    size_t extra = 24 + 64u - (unsigned)__builtin_clzll(request->precision);
    if (top > 0) extra += (size_t)top + 8;
    size_t working = request->precision + extra;
    if (!num_precision_valid(working)) {
        errno = EOVERFLOW;
        request->status = -1;
        return NULL;
    }
    numf_t *factors[2] = {0};
    bool hyperbolic = (request->pairing & 4) != 0;
    unsigned kind = request->pairing & 3;
    size_t cosine_work = working + (top > 0 ? 2 * (size_t)top + 4 : 0);
    bool cosine_only = kind == 2 && cosine_work + 48 + 64u - (unsigned)__builtin_clzll(cosine_work) <
                                   NUMF_SERIES_COEFFICIENT_BITS;
    if (cosine_only) {
        factors[1] = scalar_cosine_work(request->source, working, hyperbolic);
        request->status = factors[1] ? 1 : -1;
    } else {
        request->status = kind == 3 ? 0 : numf_series_binary_factor(request->source, working, hyperbolic,
                                                                  kind == 2, factors + kind - 1);
        if (!request->status)
            request->status = numf_series_pair(request->source, working, hyperbolic, factors, factors + 1) ? 1 : -1;
    }
    if (request->status < 0)
        return NULL;
    unsigned radii[2] = {factors[0] ? numf_pair_error_bits(top, numf_top(factors[0]), hyperbolic, working) : 0,
                        factors[1] ? numf_pair_error_bits(top, numf_top(factors[1]), hyperbolic, working) : 0};
    unsigned radius = kind == 3 ? radii[0] > radii[1] ? radii[0] : radii[1] : radii[kind - 1];
    if (!radius || (kind == 3 && (!radii[0] || !radii[1]))) {
        numf_clear(factors, 2);
        request->status = 0;
        return NULL;
    }
    numf_t *value;
    if (kind == 3) {
        unsigned numerator = (request->pairing & 8) != 0;
        value = numf_binary(factors[numerator], factors[1 - numerator], NUMF_DIVIDE, working);
        radius += 3;
    } else {
        value = factors[kind - 1];
        factors[kind - 1] = NULL;
    }
    numf_clear(factors, 2);
    if (value && (request->pairing & 8) && kind != 3) {
        numf_t *one = numf_small(1, working);
        numf_t *reciprocal = one ? numf_binary(one, value, NUMF_DIVIDE, working) : NULL;
        numf_free(one);
        numf_free(value);
        value = reciprocal;
        radius += 2;
    }
    request->status = value ? numf_round_relative(value, radius, request->precision, &request->result) : -1;
    numf_free(value);
    if (request->status > 0 && !numf_escape(&request->result)) {
        numf_free(request->result);
        request->result = NULL;
        request->status = -1;
    }
    return request->status > 0 ? request : NULL;
}

static long double short_factorial_polynomial(long double square, bool cosine, unsigned terms)
{
    const uint64_t (*coefficients)[2] = cosine ? even_inverse_factorials : odd_inverse_factorials;
    long double polynomial = (long double)coefficients[terms - 1][1] * 0x1p-64L;
    for (unsigned k = terms - 1; k; --k)
        polynomial = (long double)coefficients[k - 1][1] * 0x1p-64L - square * polynomial;
    return polynomial;
}

/* Original binary64 significands and their one binary halving are exact in64-bit long double.
 * On |t|<1/2, the existing degree17/16 factorial polynomials omit less than2^-67 relative
 * error. Truncating their coefficients to64 bits loses less than one unit per coefficient;
 * weighted Horner majorants on |t*t|<1/4 keep each factor within8u, u=2^-63, in every host mode.
 * Sinh(t)+(cosh(t)-1) has cancellation factor below2. At most one expm1 doubling and the
 * optional unit addition for exp keep the complete relative error below64u. A128u radius,
 * represented by56 relative bits, contains those errors and the complete native centre.
 * Only identical final interval endpoints are accepted; close midpoints retain fixed-point work. */
static int short_exponential_enclosed(numf_math_t operation, const numf_t *source,
                                       size_t precision, numf_t **result)
{
    if (LDBL_MANT_DIG != 64 || precision > 53 || (operation != NUMF_EXP && operation != NUMF_EXPM1))
        return 0;
    numf_view_t view;
    if (!numf_borrow(source, &view)) return -1;
    if (view.count != 1 || 64u - (unsigned)__builtin_clzll(view.words[0]) > 53) return 0;
    __int128 top = (__int128)view.scale + 64u - (unsigned)__builtin_clzll(view.words[0]);
    if (top < -16 || top > 0) return 0;
    bool halved = top == 0;
    long double x = ldexpl((long double)view.words[0], (int)view.scale - halved);
    if (view.negative) x = -x;
    long double square = x * x;
    long double odd = short_factorial_polynomial(-square, false, 8);
    long double even = short_factorial_polynomial(-square, true, 8);
    long double value = x * (1 + square * odd) + square * even;
    if (halved) value *= 2 + value;
    if (operation == NUMF_EXP) value += 1;
    double high = (double)value, low = (double)(value - (long double)high);
    return numf_round_qfloat_interval((qfloat_t){high, low}, 56, precision, result);
}

int numf_series_certified(numf_math_t operation, const numf_t *x, size_t precision, numf_t **result)
{
    static const unsigned char selectors[NUMF_MATH_COUNT] = {
        [NUMF_EXP]   = NUMF_SERIES_EXP + 1,
        [NUMF_EXPM1] = NUMF_SERIES_EXPM1 + 1,
        [NUMF_ATAN]  = NUMF_SERIES_ATAN + 1,
        [NUMF_ATANH] = NUMF_SERIES_ATANH + 1,
    };
    /* Low bits select sine/cosine/quotient; bit two selects hyperbolic terms and bit three a reciprocal. */
    static const unsigned char pairings[NUMF_MATH_COUNT] = {
        [NUMF_SIN]    =  1,
        [NUMF_COS]    =  2,
        [NUMF_TAN]    =  3,
        [NUMF_SEC]    = 10,
        [NUMF_COSEC]  =  9,
        [NUMF_COT]    = 11,
        [NUMF_SINH]   =  5,
        [NUMF_COSH]   =  6,
        [NUMF_TANH]   =  7,
        [NUMF_SECH]   = 14,
        [NUMF_COSECH] = 13,
        [NUMF_COTH]   = 15,
    };
    if ((unsigned)operation >= NUMF_MATH_COUNT || (!selectors[operation] && !pairings[operation]))
        return 0;
    int native = short_exponential_enclosed(operation, x, precision, result);
    if (native) return native;
    __int128 top = numf_top(x);
    if (pairings[operation] && !(pairings[operation] & 4) && top > 8)
        return numf_circular_phase_enclosed(operation, x, precision, result);
    bool separate_reciprocal = (pairings[operation] & 8) && (pairings[operation] & 3) != 2;
    bool paired_quotient = (pairings[operation] & 3) == 3 && precision >= 256;
    if (separate_reciprocal && precision < 512 && !paired_quotient)
        return 0;
    /* The certified reconstruction subtracts one before interval rounding, so sources in [1/2,1)
     * retain the same absolute enclosure. Their non-zero ln(2) anchor can shorten the polynomial greatly. */
    bool scaled_exponent = top >= 1 || (top == 0 && precision >= 128);
    if ((operation == NUMF_EXP || operation == NUMF_EXPM1) && precision < 512 && scaled_exponent && top <= 3)
        return scaled_exponential_certified(operation, x, precision, result);
    if ((operation == NUMF_EXP || operation == NUMF_EXPM1) && precision >= 512 && top >= -15 && top <= 0)
        return 0;
    bool cosine_family = (pairings[operation] & 3) == 2;
    bool paired_precision = precision >= 512 || (cosine_family && precision >= 256) || paired_quotient;
    if (pairings[operation] && paired_precision && top >= -16 && top <= 8) {
        size_t logarithm = 64u - (unsigned)__builtin_clzll(precision);
        numf_view_t source;
        bool wide = precision + 24 + logarithm >= NUMF_SERIES_COEFFICIENT_BITS;
        if (wide || top > 0 || (numf_borrow(x, &source) && source.count > 2)) {
            scalar_pair_request_t request = {.source = x, .precision = precision, .pairing = pairings[operation]};
            numf_workspace_run(scalar_pair_workspace, &request);
            if (request.status > 0)
                *result = request.result;
            return request.status;
        }
    }
    /* Compact sine/tangent reciprocals retain their existing separately certified factor path. */
    if (separate_reciprocal)
        return 0;
    /* Beyond two output words, anchor reduction costs less than a longer direct atan recurrence. */
    int highest = operation == NUMF_ATAN ? (precision <= 128 ? -1 : -2) : 0;
    if (top < -16 || top > highest)
        return 0;
    if (operation == NUMF_ATANH && top == 0)
        return 0;
    bool ambiguous = false;
    numf_t *answer = NULL;
    if (pairings[operation] || operation == NUMF_EXP) {
        numf_t *s = NULL, *c = NULL;
        bool exponential = operation == NUMF_EXP;
        const pair_reconstruction_t recipe = {0};
        paired_work(x, precision, &s, &c, true, &ambiguous, exponential ? 4 : pairings[operation],
                    exponential ? &recipe : NULL);
        bool cosine = (pairings[operation] & 3) == 2;
        answer = cosine ? c : s;
        numf_free(cosine ? s : c);
    } else
        answer = series_work((numf_series_t)(selectors[operation] - 1), x, precision, true, &ambiguous);
    if (!answer)
        return ambiguous ? 0 : -1;
    *result = answer;
    return 1;
}

/* On |x|<1, either cosine is above .54 and either tangent is below 1.56 in magnitude.
 * If both series errors are bounded by E*u, the quotient error is below 5E*u. Finite
 * division and fixed-point import each add at most u. Sixteen times the original enclosure
 * therefore suffices; the reconstructed cosine uses the separate wider factor of sixty-four. */
static numf_t *quotient_enclosed(series_workspace_t *work, uint64_t *sine, const uint64_t *cosine,
                                 uint64_t *scratch, bool negative, size_t precision,
                                 unsigned __int128 bound, bool *ambiguous)
{
    number_integer_view_t numerator = {.words = sine, .count = word_count(sine, work->count)};
    number_integer_view_t denominator = {.words = cosine, .count = word_count(cosine, work->count)};
    size_t shifted = num_integer_shift_left_words(work->product, &numerator, work->fractional);
    if (shifted == SIZE_MAX)
        return NULL;
    number_integer_view_t dividend = {.words = work->product, .count = shifted};
    /* The exact quotient may overwrite its dividend. Scratch holds the remainder; both temporary
     * owners and a second floating-point rounding disappear. Truncation is still less than one u. */
    size_t used = num_integer_divide_words(work->product, scratch, &dividend, &denominator);
    if (used == SIZE_MAX)
        return NULL;
    if (used > work->count || (used == work->count && (work->product[used - 1] >> 63))) {
        if (used > 2 * work->count)
            return NULL;
        /* A reciprocal of a small sine needs more integer headroom than its bounded factor.
         * Keep the existing coefficient grid short and enlarge only the final interval. */
        size_t span = used + 1;
        uint64_t interval[3 * span];
        memset(interval, 0, sizeof(interval));
        memcpy(interval, work->product, used * sizeof(*interval));
        series_workspace_t wider = {.count = span, .fractional = work->fractional, .product = interval + 2 * span};
        return enclosed_bound(&wider, interval, interval + span, negative, precision, bound, ambiguous);
    }
    memset(sine, 0, work->count * sizeof(*sine));
    memcpy(sine, work->product, used * sizeof(*sine));
    return enclosed_bound(work, sine, scratch, negative, precision, bound, ambiguous);
}

/* Recover the positive complementary factor without another power series. Both radicands
 * use the same fixed grid: sqrt(floor((1 +/- s*s)*2^F)*2^F) has a sub-unit root truncation.
 * On |x|<1, cosine is above .54 and cosh above one, so its total error is below 4E*u when
 * the sine error is E*u. Quotients use a radius of 64E instead of 16E; paired working results
 * retain their wider relative-error contract without constructing intermediate numerical owners.
 * Reverse recovery uses sqrt(1-c*c) or sqrt(c*c-1), with its separately enlarged sine enclosure.
 * The exact integer root kernel needs no remainder output or intermediate numerical owner. */
static bool paired_complement(series_workspace_t *work, uint64_t *output, const uint64_t *input,
                               uint64_t *unit, uint64_t *square, bool hyperbolic, bool reverse)
{
    if (!multiply(work, square, input, input))
        return false;
    uint64_t *magnitude = unit;
    if (hyperbolic && reverse) {
        add(square, unit, work->count, true);
        magnitude = square;
    } else
        add(unit, square, work->count, !hyperbolic);
    number_integer_view_t source = {.words = magnitude, .count = word_count(magnitude, work->count)};
    size_t count = num_integer_shift_left_words(work->product, &source, work->fractional);
    if (count == SIZE_MAX)
        return false;
    number_integer_view_t radicand = {.words = work->product, .count = count};
    size_t used = num_integer_sqrt_floor_words(output, &radicand);
    if (used == SIZE_MAX)
        return false;
    memset(output + used, 0, (work->count - used) * sizeof(*output));
    return true;
}

/* The compact caller proves a two-word grid with 64<=F<=125. */
static unsigned __int128 polynomial_coefficient(series_workspace_t *work, const uint64_t coefficients[][2],
                                                 unsigned index)
{
    const uint64_t *digits = coefficients[index];
    return ((unsigned __int128)digits[1] << 64 | digits[0]) >> (128 - work->fractional);
}

/* Both factors fit below 2^(F+1); the complete shared four-word product is rounded down on the same grid. */
static unsigned __int128 polynomial_product(series_workspace_t *work, const uint64_t *left,
                                             const uint64_t *right)
{
    num_integer_multiply_pair_span(work->product, left, right);
    return numf_series_pair_floor(work->product, (unsigned)work->fractional);
}

/* With u=2^-F, every rounded coefficient and product contributes <u. On 0<=y<1, Horner's
 * error accumulates to <2*N*u. The omitted factorial tail is <2u, and the argument square's
 * <3u error contributes <2u because the derivative in y is at most sinh(1)/2<.6. Thus
 * Multiplication by the imported argument gives the odd polynomial, adding less than 4u.
 * Thus (2*N+8)*u fits the existing 16*(N+2)*u seed enclosure before double-angle reconstruction.
 * Cosine's alternating tails remain non-negative: each coefficient dominates its following
 * coefficient and the product contracts. Hyperbolic cosine uses the same coefficients with sums. */
static uint64_t paired_polynomial(series_workspace_t *work, uint64_t *sum, const uint64_t *argument,
                                   const uint64_t *square, bool hyperbolic, bool odd)
{
    const uint64_t (*coefficients)[2] = odd ? odd_inverse_factorials : even_inverse_factorials;
    unsigned terms = polynomial_terms[work->fractional / 8];
    unsigned __int128 value = polynomial_coefficient(work, coefficients, terms - 1);
    sum[0] = value;
    sum[1] = value >> 64;
    for (unsigned k = terms - 1; k; --k) {
        unsigned __int128 product = polynomial_product(work, sum, square);
        unsigned __int128 coefficient = polynomial_coefficient(work, coefficients, k - 1);
        value = hyperbolic ? coefficient + product : coefficient - product;
        sum[0] = value;
        sum[1] = value >> 64;
    }
    unsigned __int128 product = polynomial_product(work, sum, square);
    unsigned __int128 unit = (unsigned __int128)1 << work->fractional;
    value = hyperbolic ? unit + product : unit - product;
    sum[0] = value;
    sum[1] = value >> 64;
    if (odd) {
        value = polynomial_product(work, sum, argument);
        sum[0] = value;
        sum[1] = value >> 64;
    }
    return terms;
}

/* Exact grid extraction is shared by every finite family using maintained coefficient tables. */
void numf_series_copy_coefficient(uint64_t *output, size_t count, const uint64_t *digits,
                                  size_t digit_count, size_t fractional)
{
    size_t dropped = NUMF_SERIES_COEFFICIENT_BITS - fractional, whole = dropped / 64;
    unsigned part = dropped % 64;
    for (size_t i = 0; i < count; ++i) {
        size_t index = whole + i;
        uint64_t low = index < digit_count ? digits[index] : 0;
        uint64_t high = index + 1 < digit_count ? digits[index + 1] : 0;
        output[i] = low >> part | (part ? high << (64 - part) : 0);
    }
}

/* Truncating exact reciprocal-factorial digits to the work grid is an exact integer shift. */
static void wide_coefficient(series_workspace_t *work, uint64_t *output, unsigned index, bool odd)
{
    size_t count;
    const uint64_t *digits = numf_series_coefficient(index, odd, &count);
    /* A coefficient is below one, and its exact table grid is already known. Import the complete
     * fixed-width destination directly, including its high zeros, rather than validating, trimming
     * and zero-extending the same bounded shift at every Horner step. */
    numf_series_copy_coefficient(output, work->count, digits, count, work->fractional);
}

/* The compact Horner enclosure also covers this wider grid: each coefficient and product loses less
 * than one unit. The direct term table bounds the omitted tail below two units. Buffer exchange avoids
 * copying every alternating coefficient-minus-product result; only the final requested span is copied.
 * If |x|<2^-e, coefficient k is eventually multiplied by x^(2k+2). Its grid can lose 2e(k+1)
 * low bits while its final contribution still loses less than one original grid unit. Successive
 * Horner grids gain 2e bits; their product shift is always F-2e. Coefficient and product errors
 * therefore retain the same <2*N*u bound. The unit and final odd product use the original grid. */
static bool wide_paired_polynomial(series_workspace_t *work, uint64_t *sum, uint64_t *scratch,
                                    const uint64_t *argument, const uint64_t *square,
                                    bool hyperbolic, bool odd, unsigned terms, unsigned exponent)
{
    size_t fractional = work->fractional;
    size_t decay = 2 * (size_t)exponent;
    if (decay * terms >= fractional)
        decay = 0;
    uint64_t *destination = sum;
    work->fractional = fractional - decay * terms;
    wide_coefficient(work, sum, terms - 1, odd);
    for (unsigned k = terms - 1; k; --k) {
        work->fractional = fractional - decay;
        if (!multiply(work, sum, sum, square))
            goto fail;
        work->fractional = fractional - decay * k;
        wide_coefficient(work, scratch, k - 1, odd);
        add(scratch, sum, work->count, !hyperbolic);
        uint64_t *swap = sum;
        sum = scratch;
        scratch = swap;
    }
    work->fractional = fractional - decay;
    if (!multiply(work, sum, sum, square))
        goto fail;
    work->fractional = fractional;
    memset(scratch, 0, work->count * sizeof(*scratch));
    scratch[work->fractional / 64] = UINT64_C(1) << (work->fractional % 64);
    add(scratch, sum, work->count, !hyperbolic);
    if (odd && !multiply(work, scratch, scratch, argument))
        return false;
    if (scratch != destination)
        memcpy(destination, scratch, work->count * sizeof(*destination));
    return true;
fail:
    work->fractional = fractional;
    return false;
}

/* For either pair on |x|<1, exact terms have magnitude at most one. The squared-step error is <3u,
 * each recurrence contracts by at most 1/2, and product followed by integer division is a single
 * truncation of the exact quotient. Induction bounds each term error by 8u. After a computed term
 * vanishes the true tail is <16u. Thus 8*(k+2)*u bounds the seed sum. We use 16*(k+2)*u, leaving
 * another 2u for every later double-angle step: E_next < 8*E + 8u, hence 8^halves times this
 * larger seed bound suffices. This linear bound avoids applying an unrelated squared-series bound. */
/* Circular magnitudes remain below one; hyperbolic growth is bounded from each current fixed-grid
 * magnitude. Doubling products changes an absolute error E by less than8*max(1,|s|,|c|)*(E+4u).
 * Signed cosine differences stay exact integer differences. Only the final interval owners escape. */
/* B<2^(h-p+4+floor(log2(p))) bounds grid error by16*p centre ulps. Since p>=32,
 * the exact magnitude remains above2^(h-2); its128*p relative-ulp allowance is therefore
 * at least32*p centre ulps. Rounding adds at most half an ulp, still inside that allowance.
 * Separate component magnitudes retain cancellation loss, including a crossed binade boundary. */
static numf_t *working_grid_bound(series_workspace_t *work, uint64_t *words, uint64_t *scratch,
                                  bool negative, size_t precision, unsigned __int128 bound, bool *ambiguous)
{
    (void)scratch;
    size_t count = word_count(words, work->count);
    size_t magnitude_bits = count ? 64 * (count - 1) + 64 - (unsigned)__builtin_clzll(words[count - 1]) : 0;
    unsigned radius_bits = bound >> 64 ? 128 - (unsigned)__builtin_clzll((uint64_t)(bound >> 64)) :
                           bound ? 64 - (unsigned)__builtin_clzll((uint64_t)bound) : 0;
    __int128 allowance = (__int128)magnitude_bits - precision + 4 +
                         (63u - (unsigned)__builtin_clzll(precision));
    if (!count || (__int128)radius_bits > allowance) {
        *ambiguous = true;
        return NULL;
    }
    return numf_from_words(words, count, -(int64_t)work->fractional, negative, precision);
}

static bool reconstruct_grid_pair(series_workspace_t *seed, const uint64_t *sine, const uint64_t *cosine,
                                  unsigned halves, bool hyperbolic, bool negative, size_t precision,
                                  unsigned __int128 bound, bool working_pair, bool *ambiguous,
                                  numf_t **sine_out, numf_t **cosine_out)
{
    size_t count = hyperbolic ? (seed->fractional + 12) / 64 + 1 : seed->count;
    size_t stride = count + 1;
    uint64_t storage[9 * stride];
    memset(storage, 0, sizeof(storage));
    uint64_t *s = storage, *c = s + stride, *next_s = c + stride, *next_c = next_s + stride;
    uint64_t *unit = next_c + stride, *scratch = unit + stride;
    memcpy(s, sine, seed->count * sizeof(*s));
    memcpy(c, cosine, seed->count * sizeof(*c));
    unit[seed->fractional / 64] = UINT64_C(1) << (seed->fractional % 64);
    series_workspace_t work = {.count = count, .fractional = seed->fractional, .product = scratch + stride};
    bool sine_negative = false, cosine_negative = false;
    for (unsigned i = 0; i < halves; ++i) {
        unsigned growth = 3;
        if (hyperbolic) {
            size_t sc = word_count(s, count), cc = word_count(c, count);
            size_t sb = sc ? 64 * (sc - 1) + 64 - (unsigned)__builtin_clzll(s[sc - 1]) : 0;
            size_t cb = cc ? 64 * (cc - 1) + 64 - (unsigned)__builtin_clzll(c[cc - 1]) : 0;
            size_t largest = sb > cb ? sb : cb;
            if (largest > work.fractional) growth += (unsigned)(largest - work.fractional);
        }
        if (!multiply(&work, next_s, s, c) || !multiply(&work, next_c, c, c))
            return false;
        add(next_s, next_s, count, false);
        add(next_c, next_c, count, false);
        sine_negative ^= cosine_negative;
        if (hyperbolic)
            add(next_c, unit, count, true);
        else {
            number_integer_view_t a = {.words = next_c, .count = word_count(next_c, count)};
            number_integer_view_t b = {.words = unit, .count = word_count(unit, count)};
            size_t used = num_integer_sum_words(scratch, &a, &b, true, &cosine_negative);
            if (used == SIZE_MAX || used > count) return false;
            memcpy(next_c, scratch, used * sizeof(*next_c));
            memset(next_c + used, 0, (count - used) * sizeof(*next_c));
        }
        memcpy(s, next_s, count * sizeof(*s));
        memcpy(c, next_c, count * sizeof(*c));
        bound = ((bound + 4) << growth) + 8;
    }
    /* A sign cannot be certified when its magnitude interval touches zero. Leave that
     * component to the original guarded refinement instead of subtracting an unsigned radius. */
    const uint64_t *values[] = {s, c};
    for (unsigned i = 0; i < 2; ++i) {
        size_t used = word_count(values[i], count);
        unsigned __int128 magnitude = used > 2 ? 0 : used ? values[i][0] : 0;
        if (used == 2) magnitude |= (unsigned __int128)values[i][1] << 64;
        if (used <= 2 && magnitude <= bound) { *ambiguous = true; return false; }
    }
    static numf_t *(*const publish[])(series_workspace_t *, uint64_t *, uint64_t *, bool,
                                       size_t, unsigned __int128, bool *) = {enclosed_bound, working_grid_bound};
    numf_t *first = publish[working_pair](&work, s, scratch, negative != sine_negative, precision, bound, ambiguous);
    numf_t *second = first ? publish[working_pair](&work, c, scratch, cosine_negative, precision, bound, ambiguous) : NULL;
    if (!first || !second) { numf_free(first); numf_free(second); return false; }
    *sine_out = first; *cosine_out = second;
    return true;
}

static bool paired_work(const numf_t *x, size_t p, numf_t **sine, numf_t **cosine,
                         bool certify, bool *ambiguous, unsigned pairing, const pair_reconstruction_t *reconstruction)
{
    const pair_reconstruction_t *exponential = reconstruction && !reconstruction->paired ? reconstruction : NULL;
    unsigned kind = pairing & 3;
    unsigned profile = pairing >> 4;
    numf_view_t view;
    if (!numf_borrow(x, &view))
        return false;
    __int128 top = view.count ? (__int128)view.scale + (view.count - 1) * 64 +
        64 - (unsigned)__builtin_clzll(view.words[view.count - 1]) : INT64_MIN;
    /* The factorial and positive-root margins include |x|=1. Treat that exact endpoint as
     * the closed upper edge of the same reduced interval, without rounding any nearby source. */
    if (view.count == 1 && view.words[0] == 1 && !view.scale)
        top = 0;
    if (reconstruction && reconstruction->paired) {
        view.scale -= reconstruction->outer_halves;
        top -= reconstruction->outer_halves;
    }
    size_t logarithm = 64 - (unsigned)__builtin_clzll(p);
    /* Versines near zero lose roughly twice the input exponent in the unit subtraction.
     * Six existing spare guards cover moderate angles; retain the remaining distance on the grid. */
    unsigned profile_guard = profile && kind == 2 && !((profile - 1) & 1) && top < -3 ?
        (unsigned)(-2 * top - 6) : 0;
    size_t compact_fractional = p + 12 + logarithm + profile_guard;
    /* Reduced certified pairs can use the same spare bits without increasing their word span.
     * This resolves near-midpoint endpoints before a second, wider work evaluation is needed. */
    if ((reconstruction && reconstruction->paired) ||
        (certify && !exponential && !profile && !kind && compact_fractional >= 64 && compact_fractional <= 125)) {
        size_t words = (compact_fractional + 2) / 64 + 1;
        size_t spare = words * 64 - 3 - compact_fractional;
        compact_fractional += spare < 8 ? spare : 8;
    }
    /* Short circular reciprocals can amplify a small sine's absolute grid error. Spend
     * the existing phase-capture margin inside the same two-word polynomial span; its
     * single source-grid unit still fits the seed enclosure used by the final division. */
    bool short_reciprocal = certify && (pairing & 15) == 9 && p >= 32 && p <= 64 && top >= -8 && top <= 0;
    if (short_reciprocal)
        compact_fractional = p + 44 + logarithm;
    /* Short odd factors and tangents fit the same independently enclosed two-word polynomial.
     * Extra spare bits avoid a second evaluation near a rounding midpoint. The reciprocal
     * sine already retains its separate, larger phase-capture margin. */
    if (certify && (kind & 1) && !(pairing & 8) && p <= 64 && compact_fractional >= 64)
        compact_fractional += 8;
    bool compact_cosine = certify && kind == 2 && p >= 32 && compact_fractional <= 125;
    bool compact_pair = certify && !kind && compact_fractional >= 64 && compact_fractional <= 125;
    bool compact_polynomial = short_reciprocal || compact_pair || (certify && kind && compact_fractional >= 64 &&
        compact_fractional <= 125 && (kind == 2 || top >= -4));
    unsigned compact_halves = p <= 64 ? (top >= 0 ? 2 : 0) : p >= 96;
    /* Short results have spare room in their fixed-point word span. Match each double-angle
     * error amplification with three more guard bits, while wider compact spans retain their
     * existing enclosure and word count. The exact endpoint test still decides acceptance. */
    if (compact_cosine && p <= 64)
        compact_fractional += 3 * compact_halves;
    /* Internal pairs already promise a relative working error, rather than correctly rounded individual
     * factors. For 32..8192 bits, 16*(k+2) fixed-point units, the at-most-three double-angle steps and
     * |sin(x)|>=2^-18 require fewer than 32+bit_length(p) guard bits. The negligible-term stop adds
     * less than 1/128 working ulp. Larger precision keeps its original guard budget. */
    bool bounded_work = p >= 32 && p <= 8192 && top >= -16 && top <= 0;
    size_t guard = certify ? (p >= 32 ? 24 : 32) : bounded_work ? 32 : 64;
    /* In this narrower work rectangle, |sin(x)| and |sinh(x)| exceed2^-6 and
     * |cos(x)| exceeds1/2. The compact recurrence has fewer than32 terms, hence
     * its16*(k+2) grid radius is below2^10. Three internal double angles and
     * the existing complement allowance add at most2^15. Since returned factors
     * exceed2^-6, an F=p+16+bit_length(p) grid bounds the relative work error
     * below512 ulps, inside the existing128*p contract (at least8192 ulps).
     * Other source rectangles retain their previous guards. */
    if (!certify && p >= 64 && p <= 160 && top >= -4 && top <= 0 && kind != 3)
        guard = 16;
    size_t fractional = compact_cosine || compact_polynomial || (reconstruction && reconstruction->paired) ? compact_fractional :
        p + guard + logarithm + profile_guard;
    unsigned seed_halves = 0;
    unsigned root_guard = 0;
    bool cosine_seed = false;
    if (kind != 3 && p >= 256 && view.count > 2 && fractional < NUMF_SERIES_COEFFICIENT_BITS &&
        !(reconstruction && reconstruction->paired)) {
        while ((size_t)(seed_halves + 1) * (seed_halves + 1) <= p / 3)
            ++seed_halves;
        unsigned available = top >= 0 ? 16 : top > -16 ? 16 + (int)top : 0;
        if (seed_halves > available)
            seed_halves = available;
        root_guard = kind == 2 ? 0 : 4 + (unsigned)-top;
        size_t proposed = p + 14 + logarithm + 2 * seed_halves + root_guard + profile_guard;
        if (seed_halves && proposed < NUMF_SERIES_COEFFICIENT_BITS &&
            (!exponential || proposed <= fractional + 16)) {
            cosine_seed = true;
            fractional = proposed;
        }
    }
    if (!certify && p > 64 && fractional <= 125)
        compact_polynomial = true;
    /* Working pairs use the same bounded polynomial error as certified factors. Keeping their
     * existing guard budget preserves the relative-error contract used by complex recombination. */
    /* Coefficient precision limits the work grid, rather than the caller's requested budget.
     * Guarded reciprocals can need this three-word grid even below 128 requested bits. */
    bool wide_polynomial = fractional > 125 && fractional < NUMF_SERIES_COEFFICIENT_BITS;
    size_t count = (fractional + 2) / 64 + 1, slots = count * 9;
    uint64_t local[slots <= 1024 ? slots : 1];
    uint64_t *storage = slots <= 1024 ? local : malloc(slots * sizeof(uint64_t));
    if (!storage)
        return false;
    memset(storage, 0, slots * sizeof(uint64_t));
    uint64_t *argument = storage, *square = argument + count, *st = square + count, *ct = st + count;
    uint64_t *ss = ct + count, *cs = ss + count;
    series_workspace_t work = {.count = count, .fractional = fractional, .product = cs + count};
    numf_t *s = NULL, *c = NULL;
    bool reconstruct = (!exponential || p >= 128) && !cosine_seed && (count <= 8 || wide_polynomial) &&
        ((kind == 3 && !compact_polynomial) || (kind == 0 && p >= 64));
    if (reconstruction && reconstruction->paired && fractional <= 125) reconstruct = false;
    bool return_sine = kind != 2;
    bool compute_sine = return_sine && !cosine_seed, compute_cosine = (kind != 1 || cosine_seed) && !reconstruct;
    bool return_cosine = !exponential && kind != 1 && kind != 3;
    static const unsigned reductions[4] = {0, 0, 1, 2};
    unsigned halves = cosine_seed ? seed_halves : reconstruct ? 0 : compact_cosine ? compact_halves : compact_polynomial ? 0 :
        reductions[kind] + 2 * (kind == 2 && p >= 128);
    if (!import_argument(&work, argument, &view))
        goto finish;
    if (halves) {
        number_integer_view_t original = {.words = argument, .count = word_count(argument, count)};
        size_t used = num_integer_shift_right_words(argument, &original, halves, NULL, NULL);
        if (used == SIZE_MAX)
            goto finish;
        memset(argument + used, 0, (count - used) * sizeof(*argument));
    }
    if (!multiply(&work, square, argument, argument))
        goto finish;
    memcpy(st, argument, count * sizeof(uint64_t));
    memcpy(ss, argument, count * sizeof(uint64_t));
    ct[fractional / 64] = cs[fractional / 64] = UINT64_C(1) << (fractional % 64);
    /* Compact Horner products consume their fixed-width factors directly; only general products
     * need the dynamic leading/trailing-span cache. Double-angle products use other factors. */
    if (!compact_polynomial)
        fixed_factor(&work, square);
    uint64_t k;
    if (compact_polynomial) {
        k = 0;
        if (compute_cosine)
            k = paired_polynomial(&work, cs, argument, square, (pairing & 4) != 0, false);
        if (compute_sine)
            k = paired_polynomial(&work, ss, argument, square, (pairing & 4) != 0, true);
    } else if (wide_polynomial) {
        unsigned exponent = (unsigned)-top + halves;
        if (exponent > 16)
            exponent = 16;
        k = numf_series_polynomial_terms(fractional, exponent);
        if ((compute_cosine && !wide_paired_polynomial(&work, cs, ct, argument, square,
                                                       (pairing & 4) != 0, false, (unsigned)k, exponent)) ||
            (compute_sine && !wide_paired_polynomial(&work, ss, st, argument, square,
                                                     (pairing & 4) != 0, true, (unsigned)k, exponent)))
            goto finish;
    } else {
        for (k = 1; ; ++k) {
            if ((compute_sine && !multiply(&work, st, st, square)) ||
                (compute_cosine && !multiply(&work, ct, ct, square)))
                goto finish;
            bool subtract = !(pairing & 4) && (k & 1);
            if (compute_sine) {
                divide(st, st, count, (2 * k) * (2 * k + 1));
                add(ss, st, count, subtract);
            }
            if (compute_cosine) {
                divide(ct, ct, count, (2 * k - 1) * (2 * k));
                add(cs, ct, count, subtract);
            }
            bool sine_done = !compute_sine || (certify ? !word_count(st, count) : negligible(st, ss, count, p));
            bool cosine_done = !compute_cosine || (certify ? !word_count(ct, count) : negligible(ct, cs, count, p));
            if (sine_done && cosine_done)
                break;
        }
    }
    if (halves) {
        memset(ct, 0, count * sizeof(*ct));
        ct[fractional / 64] = UINT64_C(1) << (fractional % 64);
        for (unsigned h = 0; h < halves; ++h) {
            if (compute_sine) {
                if (!multiply(&work, st, ss, cs))
                    goto finish;
                add(st, st, count, false);
                memcpy(ss, st, count * sizeof(*ss));
            }
            if (!multiply(&work, cs, cs, cs))
                goto finish;
            add(cs, cs, count, false);
            add(cs, ct, count, true);
        }
    }
    /* Cosine-only reconstruction has total derivative below2*4^halves for |x|<1 in
     * either family: 2^halves*sin(x)/sin(x/2^halves), or its hyperbolic counterpart.
     * Four times the seed bound includes every truncated square and unit subtraction. */
    unsigned __int128 bound = ((unsigned __int128)16 * ((unsigned __int128)k + 2)) <<
        ((cosine_seed ? 2 : 3) * halves);
    if (cosine_seed)
        bound *= 4;
    if (certify && !kind)
        bound *= 2;
    if (reconstruct && !paired_complement(&work, cs, ss, ct, st, pairing & 4, false))
        goto finish;
    /* A cosine-first seed needs one square per doubling. Recovering sine can amplify its absolute
     * seed error by at most2^(3-top(x)). Four minus top(x) additional grid bits and the matching
     * explicit enclosure factor contain this loss for either mathematical family. */
    if (cosine_seed && return_sine && !paired_complement(&work, ss, cs, ct, st, pairing & 4, true))
        goto finish;
    if (reconstruction && reconstruction->paired) {
        if (reconstruct) bound = 64 * bound + 2;
        reconstruct_grid_pair(&work, ss, cs, reconstruction->outer_halves, (pairing & 4) != 0,
                               view.negative, p, bound, reconstruction->working_pair, ambiguous, &s, &c);
        goto finish;
    }
    if (exponential) {
        /* On |x|<=1, exp(x)=cosh(x)+sinh(x) stays above e^-1. Both polynomial
         * errors fit the existing absolute grid bound, including their shared argument
         * capture. One exact grid sum/difference adds no truncation. Twice the coupled
         * bound plus four units encloses the result before its sole final rounding. */
        add(cs, ss, count, view.negative);
        /* Root recovery uses the same sine-condition allowance as the paired result.
         * The reduced exponential admits at most16 further grid bits, leaving16 of its
         * independent range-capture guards before applying the additional64-unit bound. */
        if (cosine_seed) bound <<= root_guard;
        bound = (reconstruct ? 8 : 2) * bound + 8 + exponential->argument_bound;
        if (!exponential->subtract_one) {
            s = enclosed_bound(&work, cs, st, false, p, bound, ambiguous);
            s = numf_scaled_take(s, exponential->binary_scale, false);
        } else {
            /* Scaling changes the grid's binary scale, not its coefficient digits. The unit
             * subtraction is exact on that grid. Only the final integer span may need one
             * further head word for a negative argument; polynomial products stay compact. */
            size_t final_fractional = (size_t)((__int128)fractional - exponential->binary_scale);
            size_t final_count = final_fractional / 64 + 1;
            if (final_count < count) final_count = count;
            uint64_t final_storage[4 * final_count];
            memset(final_storage, 0, sizeof(final_storage));
            uint64_t *sum = final_storage, *right = sum + final_count;
            uint64_t *scratch = right + final_count, *product = scratch + final_count;
            bool negative = exponential->binary_scale < 0 || (!exponential->binary_scale && view.negative);
            uint64_t *unit = negative ? sum : right, *magnitude = negative ? right : sum;
            unit[final_fractional / 64] = UINT64_C(1) << (final_fractional % 64);
            memcpy(magnitude, cs, count * sizeof(*cs));
            add(sum, right, final_count, true);
            series_workspace_t final = {.count = final_count, .fractional = final_fractional, .product = product};
            s = enclosed_bound(&final, sum, scratch, negative, p, bound, ambiguous);
        }
    } else if (profile) {
        unsigned selected = profile - 1;
        bool cosine_profile = kind == 2;
        bool negative_factor = !cosine_profile && view.negative;
        uint64_t *factor = cosine_profile ? cs : ss;
        memset(ct, 0, count * sizeof(*ct));
        ct[fractional / 64] = UINT64_C(1) << (fractional % 64);
        add(ct, factor, count, !((selected & 1) != 0) != negative_factor);
        s = enclosed_bound(&work, ct, st, false, p,
                           (cosine_seed && !cosine_profile ? bound << root_guard : bound) + 4, ambiguous);
        if (s && selected >= 4)
            s = numf_scaled_take(s, -1, false);
        return_sine = true;
        return_cosine = false;
    } else if (kind == 3)
        s = quotient_enclosed(&work, ss, cs, st, view.negative, p, bound * (reconstruct ? 64 : 16), ambiguous);
    else if (return_sine && (pairing & 8)) {
        unsigned __int128 sine_bound = cosine_seed ? bound << root_guard : bound;
        size_t used = word_count(ss, count);
        size_t denominator_bits = used ? (used - 1) * 64 + 64 - __builtin_clzll(ss[used - 1]) : 0;
        __int128 denominator_top = used ? (__int128)denominator_bits - fractional : INT64_MIN;
        uint64_t high_bound = (uint64_t)(sine_bound >> 64);
        unsigned bound_bits = high_bound ? 128 - (unsigned)__builtin_clzll(high_bound) :
            64 - (unsigned)__builtin_clzll((uint64_t)sine_bound);
        if (denominator_top < -8 || denominator_bits <= bound_bits + 1) {
            *ambiguous = true;
            goto finish;
        }
        /* D>=2^(top-1). With the true denominator above D/2, reciprocal error
         * is at most B*2^(3-2*top) grid units, plus one unit for exact division. */
        unsigned shift = denominator_top < 0 ? 3 + (unsigned)(-2 * denominator_top) : 3;
        if (sine_bound > (~(unsigned __int128)0 - 2) >> shift)
            goto finish;
        memset(cs, 0, count * sizeof(*cs));
        cs[fractional / 64] = UINT64_C(1) << (fractional % 64);
        s = quotient_enclosed(&work, cs, ss, ct, view.negative, p, (sine_bound << shift) + 2, ambiguous);
    } else if (return_sine)
        s = certify ? enclosed_bound(&work, ss, st, view.negative, p,
                                      cosine_seed ? bound << root_guard : bound, ambiguous) :
                      capture(&work, ss, view.negative, false, p);
    if (!profile && return_cosine && (!return_sine || s)) {
        if (pairing & 8) {
            /* cos(x)>.54 and cosh(x)>=1. The established seed error E*u is below1/256,
             * so taking a reciprocal amplifies it by less than four. Exact fixed-point division
             * contributes below one more grid unit. No rounded factor or unit owner is needed. */
            memset(ss, 0, count * sizeof(*ss));
            ss[fractional / 64] = UINT64_C(1) << (fractional % 64);
            c = quotient_enclosed(&work, ss, cs, ct, false, p, 4 * bound + 2, ambiguous);
        } else
            c = certify ? enclosed_bound(&work, cs, ct, false, p, reconstruct ? 64 * bound + 2 : bound, ambiguous) :
                          capture(&work, cs, false, false, p);
    }
finish:
    if (storage != local)
        free(storage);
    if ((return_sine && !s) || (return_cosine && !c)) {
        numf_free(s);
        numf_free(c);
        return false;
    }
    *sine = s;
    *cosine = c;
    return true;
}

typedef struct {
    const numf_t *source;
    numf_t *result;
    numf_math_t operation;
    size_t precision;
    int status;
} scaled_exponential_request_t;

/* The binary64 quotient selects an integer identity only; all numerical reduction is native.
 * With |x|<8 its possible adjacent choice still leaves |r|<1. An F+32 capture bounds
 * x-k*ln(2) error below32*2^(-F-32);64 additional grid units conservatively propagate it
 * through exp(r). Binary rescaling and the expm1 unit subtraction remain exact until the
 * single final interval rounding, including every incoming hardware rounding direction. */
static void *scaled_exponential_workspace(void *context)
{
    scaled_exponential_request_t *request = context;
    size_t p = request->precision, logarithm = 64u - (unsigned)__builtin_clzll(p);
    size_t compact = p + 12 + logarithm;
    size_t fractional = compact >= 64 && compact <= 125 ? compact : p + (p >= 32 ? 24 : 32) + logarithm;
    size_t capture = fractional + 32;
    long scale = (long)(numf_to_double(request->source) * 1.4426950408889634074);
    const numf_t *ln2 = numf_constant_borrow(NUMF_CONST_LN2, capture + 32);
    numf_t *multiple = ln2 ? numf_with_long(ln2, scale, NUMF_MULTIPLY, capture) : NULL;
    numf_t *reduced = multiple ? numf_binary(request->source, multiple, NUMF_SUBTRACT, capture) : NULL;
    numf_t *answer = NULL, *unused = NULL;
    const pair_reconstruction_t recipe = {.binary_scale = scale, .argument_bound = 64,
        .subtract_one = request->operation == NUMF_EXPM1};
    bool ambiguous = false;
    bool ok = reduced && paired_work(reduced, p, &answer, &unused, true, &ambiguous, 4, &recipe);
    numf_free(multiple); numf_free(reduced); numf_free(unused);
    request->status = ok ? 1 : ambiguous ? 0 : -1;
    if (ok && !numf_escape(&answer)) { numf_free(answer); answer = NULL; request->status = -1; }
    request->result = answer;
    return request->status > 0 ? request : NULL;
}

static int scaled_exponential_certified(numf_math_t operation, const numf_t *source,
                                        size_t precision, numf_t **result)
{
    scaled_exponential_request_t request = {.source = source, .operation = operation, .precision = precision};
    numf_workspace_run_sized(scaled_exponential_workspace, &request, 4096);
    if (request.status > 0) *result = request.result;
    return request.status;
}

/* On |x|<1/2, truncating the existing coefficients to their high64 bits loses <2^-64 each;
 * their weighted sum is <4/3 units. Horner's coefficient majorants, rounded square and final
 * reconstruction contribute fewer than24 relative units in any host rounding mode. The first
 * omitted term contributes <2^-67 relatively. Thus a2^-59 relative radius safely contains the
 * entire result. The exact 64-bit long-double centre is split into two binary64 components only
 * for the existing integer endpoint decision; no libm transcendental approximation is used. */
int numf_circular_profile_native(const numf_t *source, unsigned profile, size_t precision, numf_t **result)
{
    if (LDBL_MANT_DIG != 64 || precision > 53 || profile >= 8)
        return 0;
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    if (view.count != 1 || 64u - (unsigned)__builtin_clzll(view.words[0]) > 53)
        return 0;
    __int128 top = (__int128)view.scale + 64u - (unsigned)__builtin_clzll(view.words[0]);
    if (top < -16 || top > -1)
        return 0;
    bool cosine = (profile & 2) == 0, positive = (profile & 1) != 0;
    long double x = ldexpl((long double)view.words[0], (int)view.scale);
    if (view.negative)
        x = -x;
    long double square = x * x;
    long double polynomial = short_factorial_polynomial(square, cosine, 8);
    long double value;
    if (cosine) {
        value = square * polynomial;
        if (positive)
            value = 2 - value;
    } else {
        long double sine = x * (1 - square * polynomial);
        value = positive ? 1 + sine : 1 - sine;
    }
    if (profile >= 4)
        value *= .5L;
    double high = (double)value;
    double low = (double)(value - (long double)high);
    return numf_round_qfloat_interval((qfloat_t){high, low}, 58, precision, result);
}

/* A two-word grid keeps the original106-bit source and the entire affine residual. The existing
 * compact polynomial contributes below64*2^-124 absolute error. A seed residual below2^-60
 * bounds its principal-angle error by3*2^-60. One Newton correction then has quadratic error
 * below2^-115. Independently bounded native derivative work contributes below2^-117, and
 * correction conversion loses below one grid unit. The larger2048-unit endpoint radius covers
 * these errors and pi reduction together. Native inverse functions provide seeds only. */
static int inverse_profile_two_words(const numf_t *source, unsigned profile, size_t precision, numf_t **result)
{
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    if (view.negative || !view.count || view.count > 2 ||
        (view.count - 1) * 64 + 64u - (unsigned)__builtin_clzll(view.words[view.count - 1]) > 106)
        return 0;
    __int128 top = (__int128)view.scale + (view.count - 1) * 64 +
                   64u - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    if (top < -2 || top > -1)
        return 0;
    uint64_t product[4] = {0}, digits[2] = {0}, argument[2] = {0}, square[2] = {0}, sum[2] = {0};
    series_workspace_t work = {.count = 2, .fractional = 124, .product = product};
    if (!import_argument(&work, digits, &view))
        return -1;
    unsigned __int128 unit = (unsigned __int128)1 << 124;
    unsigned __int128 x = (unsigned __int128)digits[1] << 64 | digits[0];
    unsigned __int128 t = profile >= 4 ? 2 * x : x;
    bool cosine = (profile & 2) == 0, positive = (profile & 1) != 0;
    long double native_t = (long double)t * 0x1p-124L;
    long double native_y = (long double)(unit - t) * 0x1p-124L;
    if (positive)
        native_y = -native_y;
    long double root = sqrtl(native_t * (2 - native_t));
    long double angle = cosine ? atan2l(root, native_y) : atan2l(native_y, root);
    if (!isfinite(angle) || (cosine ? angle < .5L || angle > 2.65L : fabsl(angle) > 1.1L))
        return 0;
    int exponent;
    long double fraction = frexpl(fabsl(angle), &exponent);
    if (exponent < -60)
        return 0;
    uint64_t significand = (uint64_t)ldexpl(fraction, 64);
    unsigned __int128 seed = (unsigned __int128)significand << (60 + exponent);
    bool negative_angle = signbit(angle) != 0;
    const numf_t *pi_2 = numf_constant_borrow(NUMF_CONST_PI_2, 128);
    numf_view_t pi_view;
    if (!pi_2 || !numf_borrow(pi_2, &pi_view) || !import_argument(&work, digits, &pi_view))
        return -1;
    unsigned __int128 pi = (unsigned __int128)digits[1] << 64 | digits[0];
    unsigned __int128 reduced = seed;
    bool odd = !cosine, negative_factor = negative_angle;
    if (cosine && seed > 3 * pi / 2) {
        reduced = 2 * pi - seed;
        negative_factor = true;
    } else if (seed > pi / 2) {
        reduced = seed < pi ? pi - seed : seed - pi;
        odd = cosine;
        negative_factor = cosine ? seed > pi : negative_angle;
    }
    if (reduced >= unit * 4 / 5)
        return 0;
    argument[0] = reduced;
    argument[1] = reduced >> 64;
    unsigned __int128 squared = polynomial_product(&work, argument, argument);
    square[0] = squared;
    square[1] = squared >> 64;
    paired_polynomial(&work, sum, argument, square, false, odd);
    unsigned __int128 magnitude = (unsigned __int128)sum[1] << 64 | sum[0];
    __int128 value = negative_factor ? -(__int128)magnitude : (__int128)magnitude;
    __int128 wanted = positive ? -(__int128)(unit - t) : (__int128)(unit - t);
    __int128 residual = value - wanted;
    unsigned __int128 absolute = residual < 0 ? (unsigned __int128)-residual : (unsigned __int128)residual;
    if (absolute >= (unsigned __int128)1 << 64)
        return 0;
    long double native_reduced = (long double)reduced * 0x1p-124L;
    long double native_square = native_reduced * native_reduced;
    long double derivative = 1 - native_square * short_factorial_polynomial(native_square, odd, 10);
    if (!odd)
        derivative *= native_reduced;
    if (derivative < .4L)
        return 0;
    __int128 correction = (__int128)((long double)residual / derivative);
    __int128 corrected = (negative_angle ? -(__int128)seed : (__int128)seed) + (cosine ? correction : -correction);
    magnitude = corrected < 0 ? (unsigned __int128)-corrected : (unsigned __int128)corrected;
    if (magnitude <= 2048)
        return 0;
    unsigned __int128 lower = magnitude - 2048, upper = magnitude + 2048;
    uint64_t lower_words[2] = {(uint64_t)lower, lower >> 64};
    uint64_t upper_words[2] = {(uint64_t)upper, upper >> 64};
    return numf_round_interval_words(lower_words, upper_words, 2, -124, corrected < 0, precision, result);
}

/* A native inverse supplies only a seed. Its independent residual is checked against a factorial
 * polynomial on |reduced|<.8. With u=2^-64, coefficient truncation contributes below1.78u;
 * the alternating Horner majorants bound its propagated roundings by.72u. Rounded squaring,
 * reconstruction and multiplication together contribute below2.32u. Quarter-turn subtraction
 * is exact by Sterbenz. The existing106-bit pi/2 has native capture error below2u; the twice-pi/2
 * branch has |sin(reduced)|<.71, so its propagated reduction error stays below2.84u. The actual
 * |reduced|<pi/4 majorants keep the combined residual below8u in every host mode. Unreduced sine
 * has a sharper8*|angle|*u bound.
 * The selected principal intervals have derivative magnitude above.45; three times the residual
 * encloses the true angle, independently of the quality of atan2l/sqrtl. Integer endpoint
 * decisions alone accept a result; unresolved midpoints and unsupported platforms fall back. */
int numf_inverse_circular_profile_native(const numf_t *source, unsigned profile, size_t precision, numf_t **result)
{
    if (LDBL_MANT_DIG != 64 || precision > 106 || profile >= 8)
        return 0;
    if (precision > 53)
        return inverse_profile_two_words(source, profile, precision, result);
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    if (view.negative || view.count != 1 || 64u - (unsigned)__builtin_clzll(view.words[0]) > 53)
        return 0;
    __int128 top = (__int128)view.scale + 64u - (unsigned)__builtin_clzll(view.words[0]);
    if (top < -2 || top > -1)
        return 0;
    bool cosine = (profile & 2) == 0, positive = (profile & 1) != 0;
    long double x = ldexpl((long double)view.words[0], (int)view.scale);
    long double t = profile >= 4 ? 2 * x : x;
    long double y = positive ? t - 1 : 1 - t;
    long double root = sqrtl(t * (2 - t));
    long double angle = cosine ? atan2l(root, y) : atan2l(y, root);
    if (!isfinite(angle) || (cosine ? angle < .5L || angle > 2.65L : fabsl(angle) > 1.1L))
        return 0;
    long double pi_2 = (long double)QF_PI_2.hi + (long double)QF_PI_2.lo;
    long double reduced = angle;
    bool reduced_cosine = cosine, negative = false;
    if (cosine && angle > 1.5L * pi_2) {
        reduced -= 2 * pi_2;
        negative = true;
    } else if (fabsl(angle) > .5L * pi_2) {
        reduced -= copysignl(pi_2, angle);
        reduced_cosine = !cosine;
        negative = cosine || signbit(angle);
    }
    if (fabsl(reduced) >= .8L)
        return 0;
    long double square = reduced * reduced;
    long double polynomial = short_factorial_polynomial(square, reduced_cosine, 10);
    long double value = 1 - square * polynomial;
    if (!reduced_cosine)
        value *= reduced;
    if (negative)
        value = -value;
    long double error = !cosine && reduced == angle ? 8 * fabsl(angle) * 0x1p-64L : 0x1p-61L;
    long double radius = 3 * (fabsl(value - y) + error);
    int angle_exponent, radius_exponent;
    frexpl(fabsl(angle), &angle_exponent);
    frexpl(radius, &radius_exponent);
    int bits = angle_exponent - 1 - radius_exponent;
    if (bits < (int)precision + 1 || bits > 120)
        return inverse_profile_two_words(source, profile, precision, result);
    double high = (double)angle, low = (double)(angle - (long double)high);
    int status = numf_round_qfloat_interval((qfloat_t){high, low}, (unsigned)bits, precision, result);
    return status ? status : inverse_profile_two_words(source, profile, precision, result);
}

/* Reduced circular profiles share every coefficient, polynomial and error bound with the existing pair.
 * Affine reconstruction stays on that integer grid, so no rounded factor or temporary finite owner is needed. */
int numf_series_circular_profile(const numf_t *source, unsigned profile, size_t precision, numf_t **result)
{
    int native = numf_circular_profile_native(source, profile, precision, result);
    if (native)
        return native;
    __int128 top = numf_top(source);
    if (profile >= 8 || top < -16 || top > 0)
        return 0;
    size_t logarithm = 64u - (unsigned)__builtin_clzll(precision);
    size_t loss = (profile & 2) == 0 && !(profile & 1) && top < -3 ? (size_t)(-2 * top - 6) : 0;
    if (precision + 32 + logarithm + loss >= NUMF_SERIES_COEFFICIENT_BITS)
        return 0;
    bool ambiguous = false;
    numf_t *answer = NULL, *unused = NULL;
    unsigned pairing = ((profile & 2) ? 1 : 2) | ((profile + 1) << 4);
    if (!paired_work(source, precision, &answer, &unused, true, &ambiguous, pairing, NULL))
        return ambiguous ? 0 : -1;
    *result = answer;
    return 1;
}

/* Two direct endpoint decisions avoid widening, publishing and rounding an unnecessary work pair. */
int numf_reduced_pair(const numf_t *x, bool hyperbolic, size_t precision, numf_t **sine, numf_t **cosine)
{
    if (!x || !sine || !cosine || sine == cosine || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    __int128 top = numf_top(x);
    size_t logarithm = 64 - (unsigned)__builtin_clzll(precision);
    numf_view_t view;
    if (top == 1 && numf_borrow(x, &view) && view.count == 1 && view.words[0] == 1 && !view.scale)
        top = 0;
    bool moderate = precision >= 32 && precision <= 256 && top > 0 && top <= 3;
    if (top < -16 || (top > 0 && !moderate) || precision + 24 + logarithm >= NUMF_SERIES_COEFFICIENT_BITS)
        return 0;
    bool ambiguous = false;
    numf_t *s = NULL, *c = NULL;
    const pair_reconstruction_t recipe = {.outer_halves = moderate ? (unsigned)top : 0, .paired = true};
    if (!paired_work(x, precision, &s, &c, true, &ambiguous, hyperbolic ? 4 : 0, moderate ? &recipe : NULL))
        return ambiguous ? 0 : -1;
    *sine = s;
    *cosine = c;
    return 1;
}

/* Working callers retain the original-source error separately; each returned factor meets its existing ulp budget. */
int numf_moderate_pair_work(const numf_t *x, bool hyperbolic, size_t precision, numf_t **sine, numf_t **cosine)
{
    if (!x || !sine || !cosine || sine == cosine || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    __int128 top = numf_top(x);
    if (precision < 32 || precision > 256 || top <= 0 || top > 3)
        return 0;
    bool ambiguous = false;
    numf_t *s = NULL, *c = NULL;
    const pair_reconstruction_t recipe = {.outer_halves = (unsigned)top, .paired = true, .working_pair = true};
    if (!paired_work(x, precision, &s, &c, true, &ambiguous, hyperbolic ? 4 : 0, &recipe))
        return ambiguous ? 0 : -1;
    *sine = s;
    *cosine = c;
    return 1;
}

/* Reconstruct the positive cosine from the sine once multiword series divisions cost more than a root.
 * Bounded polynomial grids share the exact floor-root kernel with tangent's raw workspace.
 * Wider recurrence grids retain the independently rounded root path, consuming its unique square in place.
 * On |x|<1, circular cosine exceeds .54 and hyperbolic cosine exceeds one. Squaring, the unit sum and
 * square root amplify the sine's absolute error by less than four; their own rounding adds below eight
 * working ulps. The existing 128*p bound for paired factors therefore contains this reconstruction. */
/* Truncating a reduced source to64 leading bits loses less than two relative native units.
 * On |x|<.8, ten reciprocal-factorial coefficients have tail below2^-76. Their high-word
 * truncations and Horner roundings, the rounded square and reconstruction contribute fewer
 * than32 relative2^-64 units, including the admitted source uncertainty.
 * The existing endpoint decision uses a radius of at least64 such units;
 * ambiguous endpoints retain the wider fixed-grid path. No native transcendental seed is used. */
static int circular_factor_native(const numf_t *source, bool cosine, size_t precision, numf_t **result)
{
    if (LDBL_MANT_DIG != 64 || precision > 53)
        return 0;
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return -1;
    size_t bits = (view.count - 1) * 64 + 64u - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    size_t drop = bits > 64 ? bits - 64 : 0, word = drop / 64;
    unsigned part = drop % 64;
    uint64_t head = view.words[word] >> part;
    if (part && word + 1 < view.count)
        head |= view.words[word + 1] << (64 - part);
    __int128 top = (__int128)view.scale + bits;
    long double x = ldexpl((long double)head, (int)(top - (bits > 64 ? 64 : bits)));
    if (x >= .8L)
        return 0;
    long double square = x * x;
    long double value = 1 - square * short_factorial_polynomial(square, cosine, 10);
    if (!cosine) {
        value *= x;
        if (view.negative)
            value = -value;
    }
    double high = (double)value;
    double low = (double)(value - (long double)high);
    return numf_round_qfloat_interval((qfloat_t){high, low}, 57, precision, result);
}

/* One extra source-grid unit fits the existing seed budget: the polynomial/recurrence
 * allowance grows from (2*k+8) to (2*k+9), still below16*(k+2). Existing half-angle and
 * complementary-root factors propagate that same seed bound. The largest eligible grid
 * has at most precision+44+bit_length(precision) fractional bits. */
int numf_series_circular_enclosed(const numf_t *source, numf_math_t operation, size_t precision,
                                   __int128 source_error, numf_t **result)
{
    static const unsigned char selectors[NUMF_MATH_COUNT] = {
        [NUMF_SIN]   = 1,
        [NUMF_COS]   = 2,
        [NUMF_TAN]   = 3,
        [NUMF_SEC]   = 10,
        [NUMF_COSEC] = 9,
    };
    __int128 top = numf_top(source);
    if ((unsigned)operation >= NUMF_MATH_COUNT || !selectors[operation] ||
        precision < 32 || precision > 256 || top < -16 || top > 0)
        return 0;
    size_t maximum_grid = precision + 44 + 64u - (unsigned)__builtin_clzll(precision);
    if (source_error > -(__int128)maximum_grid)
        return 0;
    unsigned pairing = selectors[operation];
    bool cosine = (pairing & 3) == 2;
    int native = pairing == 1 || pairing == 2 ? circular_factor_native(source, cosine, precision, result) : 0;
    if (native)
        return native;
    bool ambiguous = false;
    numf_t *sine = NULL, *cosine_value = NULL;
    if (!paired_work(source, precision, &sine, &cosine_value, true, &ambiguous, pairing, NULL))
        return ambiguous ? 0 : -1;
    *result = cosine ? cosine_value : sine;
    return 1;
}

/* One selected circular polynomial uses the same original-input grid and work error allowance. */
numf_t *numf_series_circular_factor(const numf_t *source, bool cosine, size_t precision)
{
    __int128 top = numf_top(source);
    if (precision < 32 || !num_precision_valid(precision) || top < -16 || top > 0) {
        errno = EINVAL;
        return NULL;
    }
    numf_t *sine = NULL, *cosine_value = NULL;
    if (!paired_work(source, precision, &sine, &cosine_value, false, NULL, cosine ? 2 : 1, NULL))
        return NULL;
    return cosine ? cosine_value : sine;
}

bool numf_series_pair(const numf_t *x, size_t p, bool hyperbolic, numf_t **sine, numf_t **cosine)
{
    size_t logarithm = 64 - (unsigned)__builtin_clzll(p);
    /* The fixed polynomial pair expects |x|<=1. Moderate arguments need binary reduction
     * even below the wide-product crossover; a newly admitted quotient must not bypass it. */
    if (p >= 512 || numf_top(x) > 0) {
        int binary = numf_series_binary_pair(x, p, hyperbolic, sine, cosine);
        if (binary)
            return binary > 0;
    }
    if (p < 64 || p + 32 + logarithm < NUMF_SERIES_COEFFICIENT_BITS)
        return paired_work(x, p, sine, cosine, false, NULL, hyperbolic ? 4 : 0, NULL);
    numf_t *s = NULL, *unused = NULL;
    if (!paired_work(x, p, &s, &unused, false, NULL, hyperbolic ? 5 : 1, NULL))
        return false;
    numf_t *square = numf_binary(s, s, NUMF_MULTIPLY, p);
    numf_t *signed_square = numf_take_scaled(&square, 0, !hyperbolic);
    numf_t *argument = signed_square ? numf_with_long(signed_square, 1, NUMF_ADD, p) : NULL;
    numf_t *c = argument ? numf_sqrt(argument, p) : NULL;
    numf_free(square);
    numf_free(signed_square);
    numf_free(argument);
    if (!c) {
        numf_free(s);
        return false;
    }
    *sine = s;
    *cosine = c;
    return true;
}

/* Prove an upper power-of-two bound for |x|^256. Eight rounded squares have relative error
 * below512 working64-grid units. A wider8192-unit gap check retains a strict upper exponent. */
bool numf_polylog_decay_work(const numf_t *source, bool uncertain, size_t *decay)
{
    numf_view_t view;
    if (!decay || !numf_borrow(source, &view)) { errno = EINVAL; return false; }
    if (!view.count) { *decay = 0; return true; }
    if (view.count == 1 && view.words[0] == 1 && view.scale < 0 && view.scale >= -65536) {
        *decay = (size_t)(-view.scale) * 256 - uncertain;
        return true;
    }
    numf_t *power = numf_scaled(source, 0, view.negative, 64);
    for (unsigned k = 0; power && k < 8; ++k)
        if (!numf_replace(&power, numf_binary(power, power, NUMF_MULTIPLY, 64))) {
            numf_free(power); return false;
        }
    if (!power) return false;
    __int128 bound = numf_top(power);
    numf_view_t result;
    bool safe = numf_borrow(power, &result) && result.count == 1;
    if (safe) {
        unsigned bits = 64u - (unsigned)__builtin_clzll(result.words[0]);
        unsigned __int128 gap = (((unsigned __int128)1 << bits) - result.words[0]) << (64 - bits);
        safe = gap >= (uncertain ? 65536u : 8192u);
    }
    numf_free(power);
    if (!safe) ++bound;
    *decay = bound < 0 ? (size_t)-bound : 0;
    return true;
}

static size_t polylog_terms(unsigned order, size_t fractional, size_t decay, size_t stride)
{
    size_t low = 1, high = (256 * (fractional + 48) + stride * decay - 1) / (stride * decay);
    while (low < high) {
        size_t middle = low + (high - low) / 2, base = stride * middle + 1;
        unsigned logarithm = 63u - (unsigned)__builtin_clzll(base);
        size_t bound = stride * decay * middle + (size_t)256 * order * logarithm;
        if (bound >= 256 * (fractional + 48)) high = middle;
        else low = middle + 1;
    }
    return low;
}

/* For |x|<1, each coefficient is at most one. A degree-N partial polynomial has derivative
 * below4*N*N after odd-power substitution; grid capture contributes fewer than12*N*N units.
 * Each product/coefficient truncation contributes fewer than two units propagated through factors
 * no larger than one. The256*(N+2)^2 radius encloses their sum, native coefficient rounding and
 * the original32-extra-bit source capture. The proved |x|^256 contraction bounds the omitted
 * geometric tail by less than2^(-fractional-32). Alternating descending coefficients stay positive.
 * This reuses the ordinary series word machinery; no per-term finite owner is constructed. */
int numf_polylog_series_work(unsigned order, const numf_t *source, bool odd, size_t working,
                              numf_t **result, __int128 *error)
{
    if (!order || order > 4096 || !source || !result || !error) { errno = EINVAL; return -1; }
    if (working < 128 || working > 2048) return 0;
    __int128 top = numf_top(source);
    if (top < -16 || top > 0) return 0;
    numf_view_t view;
    if (!numf_borrow(source, &view)) return -1;
    size_t decay;
    if (!numf_polylog_decay_work(source, false, &decay)) return -1;
    if (!decay) return 0;
    size_t fractional = working - 64, stride = odd ? 2 : 1;
    size_t terms = polylog_terms(order, fractional, decay, stride);
    if (terms > 22000 / stride) return 0;
    const numf_t *const *coefficients = numf_polylog_integer_coefficients(order, fractional,
                                                                         stride * (terms - 1) + 1);
    if (!coefficients) return -1;
    size_t count = (fractional + 2) / 64 + 1, slots = 6 * count;
    uint64_t local[slots];
    memset(local, 0, sizeof(local));
    uint64_t *argument = local, *variable = argument + count, *sum = variable + count;
    uint64_t *coefficient = sum + count;
    series_workspace_t work = {.count = count, .fractional = fractional, .product = coefficient + count};
    numf_t *value = NULL;
    int status = -1;
    if (!import_argument(&work, argument, &view)) goto finish;
    if (odd) { if (!multiply(&work, variable, argument, argument)) goto finish; }
    else memcpy(variable, argument, count * sizeof(*variable));
    fixed_factor(&work, variable);
    numf_view_t row;
    if (!numf_borrow(coefficients[stride * (terms - 1)], &row) || !import_argument(&work, sum, &row)) goto finish;
    for (size_t j = terms - 1; j; --j) {
        if (!multiply(&work, sum, sum, variable) || !numf_borrow(coefficients[stride * (j - 1)], &row)) goto finish;
        memset(coefficient, 0, count * sizeof(*coefficient));
        if (!import_argument(&work, coefficient, &row)) goto finish;
        if (!odd && view.negative) {
            add(coefficient, sum, count, true); memcpy(sum, coefficient, count * sizeof(*sum));
        } else add(sum, coefficient, count, false);
    }
    if (!multiply(&work, sum, sum, argument)) goto finish;
    value = capture(&work, sum, view.negative, false, fractional);
    if (!value) goto finish;
    *error = 10 + 2 * (64u - (unsigned)__builtin_clzll(terms + 2)) - (__int128)fractional;
    *result = value; value = NULL; status = 1;
 finish:
    numf_free(value);
    return status;
}
