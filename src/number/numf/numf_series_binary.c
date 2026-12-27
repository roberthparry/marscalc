/**
 * @file numf_series_binary.c
 * @brief Shared native integer splitting for dyadic trigonometric, exponential and logarithm seeds.
 *
 * Factorial and hypergeometric recurrences share exact products and paired leaves; powers of two
 * have explicit numerator and denominator weights. The alternating logarithm recurrence encloses
 * its omitted tail before final rounding. Ordinary exponential leaves need no complementary square root.
 * Oversized cached powers and sums retain leading words with an explicit error budget, using their
 * factorial decay and separate binary weights. One arena holds
 * the balanced tree and one bounded quotient supplies its sine seed; a positive root supplies cosine.
 * Paired work from4096 working bits uses two preliminary binary reductions. Scalar exponentials use eight at8192
 * or more working bits; guarded squaring reconstructs the result after the exact dyadic windows.
 * This avoids one full-width word division per term. Dense significands split into exact dyadic windows;
 * moderate short arguments use binary scaling instead of introducing a dense pi remainder.
 * Scalar exponential requests add immutable anchors directly and use a single positive exponential
 * recurrence for their smallest windows, without constructing unused hyperbolic components. A selected
 * circular or hyperbolic factor omits its unused last composition; cosine doubles independently. Only
 * independent native arithmetic is used; input values are never truncated.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct { uint64_t *words; size_t count; } word_span_t;

typedef struct {
    word_span_t product, denominator, sum;
    size_t scale, product_shift, sum_shift;
    bool product_negative, sum_negative;
} binary_block_t;

typedef struct {
    uint64_t *words;
    size_t capacity, used, unit_bits, binary_shift, retained_sum_words;
    word_span_t step;
    word_span_t powers[64];
    size_t power_shifts[64];
    uint64_t one;
    bool negative_step, log_two, exponential;
} binary_workspace_t;

static uint64_t *reserve(binary_workspace_t *work, size_t count)
{
    if (count > work->capacity - work->used) {
        errno = EOVERFLOW;
        return NULL;
    }
    uint64_t *result = work->words + work->used;
    work->used += count;
    return result;
}

static bool multiply(word_span_t *result, size_t capacity, word_span_t left, word_span_t right)
{
    if (left.count > capacity || right.count > capacity - left.count) {
        errno = EOVERFLOW;
        return false;
    }
    if (left.count == 1 && right.count == 1) {
        unsigned __int128 product = (unsigned __int128)left.words[0] * right.words[0];
        result->words[0] = (uint64_t)product;
        result->words[1] = product >> 64;
        result->count = result->words[1] ? 2 : result->words[0] != 0;
        return true;
    }
    if (left.count == 1 && left.words[0] == 1) {
        if (result->words != right.words)
            memcpy(result->words, right.words, right.count * sizeof(*right.words));
        result->count = right.count;
        return true;
    }
    if (right.count == 1 && right.words[0] == 1) {
        if (result->words != left.words)
            memcpy(result->words, left.words, left.count * sizeof(*left.words));
        result->count = left.count;
        return true;
    }
    result->count = num_integer_product_span(result->words, left.words, left.count, right.words, right.count);
    return result->count != SIZE_MAX;
}

/* Only the odd factorial factor needs stored words. Its exact power of two joins the
 * denominator's binary scale, shared by ordinary leaves and the fused adjacent pair. */
static word_span_t factorial_factor(size_t index, bool log_two, bool exponential,
                                    uint64_t words[2], unsigned *binary_shift)
{
    unsigned __int128 twice = (unsigned __int128)index * 2;
    unsigned __int128 factor = index ? log_two ? 4 * (twice + 1) : exponential ? index : twice * (twice + 1) : 1;
    *binary_shift = index ? log_two ? 2 : (exponential ? 0 : 1) + (unsigned)__builtin_ctzll(index) : 0;
    factor >>= *binary_shift;
    words[0] = (uint64_t)factor;
    words[1] = factor >> 64;
    return (word_span_t){words, words[1] ? 2 : 1};
}

static word_span_t leaf_product(binary_workspace_t *work, size_t index, bool needed)
{
    if (!needed) return (word_span_t){0};
    if (!work->log_two) return work->step;
    uint64_t *word = reserve(work, 1);
    if (word) *word = (index + 1) >> __builtin_ctzll(index + 1);
    return (word_span_t){word, 1};
}

/* The normalised two-term numerator is q_right*2^r +/- step. Its complete denominator
 * needs at most four words; neither unit leaf nor multiplication by one is materialised. */
static bool split_pair(binary_workspace_t *work, size_t begin, bool need_product, binary_block_t *result)
{
    size_t capacity = (2 * work->unit_bits + 63) / 64 + 4;
    uint64_t left_words[2], right_words[2];
    unsigned left_shift, right_shift;
    word_span_t left = factorial_factor(begin, work->log_two, work->exponential, left_words, &left_shift);
    word_span_t right = factorial_factor(begin + 1, work->log_two, work->exponential, right_words, &right_shift);
    size_t right_scale = work->binary_shift + right_shift;
    binary_block_t block = {.product = need_product ? work->log_two ?
                                   (word_span_t){reserve(work, 2), 0} : work->powers[1] : (word_span_t){0},
                               .denominator = {reserve(work, 4), 0},
                               .sum = {reserve(work, capacity), 0},
                               .scale = work->binary_shift * (begin ? 2 : 1) + left_shift + right_shift,
                               .product_shift = need_product && !work->log_two ? work->power_shifts[1] : 0};
    if (!block.denominator.words || !block.sum.words || (need_product && !block.product.words))
        return false;
    if (work->log_two && need_product) {
        unsigned left_twos = (unsigned)__builtin_ctzll(begin + 1);
        unsigned right_twos = (unsigned)__builtin_ctzll(begin + 2);
        unsigned __int128 product = (unsigned __int128)((begin + 1) >> left_twos) * ((begin + 2) >> right_twos);
        block.product.words[0] = (uint64_t)product; block.product.words[1] = product >> 64;
        block.product.count = block.product.words[1] ? 2 : 1;
        block.product_shift = left_twos + right_twos;
    }
    size_t retained = work->used;
    word_span_t shifted = {reserve(work, capacity), 0};
    if (!shifted.words || !multiply(&block.denominator, 4, left, right))
        return false;
    shifted.count = num_integer_shift_left_span(shifted.words, right.words, right.count, right_scale);
    number_integer_view_t a = {.words = shifted.words, .count = shifted.count};
    uint64_t ordinal = begin + 1;
    number_integer_view_t b = {.words = work->log_two ? &ordinal : work->step.words,
                                  .count = work->log_two ? 1 : work->step.count};
    block.sum.count = num_integer_sum_words(block.sum.words, &a, &b, work->negative_step, &block.sum_negative);
    if (block.sum.count == SIZE_MAX)
        return false;
    work->used = retained;
    *result = block;
    return true;
}

/* A block represents the sum of its successive prefix products divided by Q*2^scale.
 * Joining blocks gives T=T_left*Q_right*2^scale_right + P_left*T_right. The root needs
 * no final product; that omission also propagates down its right spine. */
static bool split_series(binary_workspace_t *work, size_t begin, size_t end,
                         bool need_product, binary_block_t *result)
{
    if (end - begin == 1) {
        if (!begin) {
            word_span_t one = {&work->one, 1};
            word_span_t product = leaf_product(work, begin, need_product);
            if (need_product && !product.words) return false;
            *result = (binary_block_t){.product = product,
                                        .denominator = one, .sum = one,
                                        .product_shift = 0,
                                        .product_negative = work->negative_step};
            return true;
        }
        uint64_t *digits = reserve(work, 2);
        if (!digits)
            return false;
        unsigned binary_shift;
        word_span_t denominator = factorial_factor(begin, work->log_two, work->exponential, digits, &binary_shift);
        word_span_t product = leaf_product(work, begin, need_product);
        if (need_product && !product.words) return false;
        *result = (binary_block_t){.product = product,
                                    .denominator = denominator, .sum = {&work->one, 1},
                                    .product_shift = need_product && work->log_two ?
                                        (unsigned)__builtin_ctzll(begin + 1) : 0,
                                    .scale = work->binary_shift + binary_shift,
                                    .product_negative = work->negative_step,
                                    .sum_negative = false};
        return true;
    }
    if (end - begin == 2)
        return split_pair(work, begin, need_product, result);
    /* Each term is below2^(length*(2*b+max_denominator_bits)); another length bits
     * cover summation. Four spare words include joins, shifts and the outgoing carry. */
    size_t length = end - begin;
    size_t capacity = (length * work->unit_bits + 63) / 64 + 4;
    word_span_t cached = need_product && !work->log_two && !(length & (length - 1)) ?
        work->powers[__builtin_ctzll(length)] : (word_span_t){0};
    binary_block_t combined = {.product = cached.words ? cached :
                                    (word_span_t){need_product ? reserve(work, capacity) : NULL, 0},
                                 .denominator = {reserve(work, capacity), 0},
                                 .sum = {reserve(work, capacity), 0},
                                 .product_shift = cached.words ? work->power_shifts[__builtin_ctzll(length)] : 0};
    if ((need_product && !combined.product.words) || !combined.denominator.words || !combined.sum.words)
        return false;
    size_t retained = work->used;
    size_t left_length = (size_t)1 << (63 - __builtin_clzll(length - 1));
    size_t middle = begin + left_length;
    binary_block_t left = {0}, right = {0};
    if (!split_series(work, begin, middle, true, &left) ||
        !split_series(work, middle, end, need_product && !cached.words, &right))
        return false;
    if (left.scale > SIZE_MAX - right.scale || right.scale > LONG_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    word_span_t first = {reserve(work, capacity + 4), 0}, second = {reserve(work, capacity + 4), 0};
    if (!first.words || !second.words || !multiply(&first, capacity + 4, left.sum, right.denominator))
        return false;
    size_t first_shift = right.scale + left.sum_shift;
    size_t second_shift = left.product_shift + right.sum_shift;
    combined.sum_shift = first_shift < second_shift ? first_shift : second_shift;
    first_shift -= combined.sum_shift;
    second_shift -= combined.sum_shift;
    size_t shift_words = first_shift / 64 + (first_shift % 64 != 0);
    if (first.count > capacity + 4 || shift_words > capacity + 4 - first.count) {
        errno = EOVERFLOW;
        return false;
    }
    second.count = num_integer_shift_left_span(second.words, first.words, first.count, first_shift);
    if (!multiply(&first, capacity + 4, left.product, right.sum))
        return false;
    word_span_t product = first;
    if (second_shift) {
        size_t shifted_words = second_shift / 64 + (second_shift % 64 != 0);
        if (shifted_words > capacity + 4 - first.count) {
            errno = EOVERFLOW;
            return false;
        }
        product.words = reserve(work, capacity + 4);
        if (!product.words)
            return false;
        product.count = num_integer_shift_left_span(product.words, first.words, first.count, second_shift);
    }
    if (product.count >= capacity || second.count >= capacity) {
        errno = EOVERFLOW;
        return false;
    }
    number_integer_view_t a = {.words = second.words, .count = second.count, .negative = left.sum_negative};
    number_integer_view_t b = {.words = product.words, .count = product.count,
                                  .negative = left.product_negative != right.sum_negative};
    combined.sum.count = num_integer_sum_words(combined.sum.words, &a, &b, false, &combined.sum_negative);
    if (combined.sum.count == SIZE_MAX || !multiply(&combined.denominator, capacity, left.denominator, right.denominator) ||
        (need_product && !cached.words && !multiply(&combined.product, capacity, left.product, right.product)))
        return false;
    /* Every non-leaf join sums positive blocks. A q+2*bit_length(q)+64 prefix loses
     * less than2^(-q-64)/q^2 relatively per join. With at most q terms, inherited
     * and fresh losses remain below2^(-q-64), inside the existing work enclosure.
     * The removed words keep their exact binary weight; paired alternating leaves stay exact. */
    if (combined.sum.count > work->retained_sum_words) {
        size_t removed = combined.sum.count - work->retained_sum_words;
        combined.sum.words += removed;
        combined.sum.count = work->retained_sum_words;
        combined.sum_shift += removed * 64;
    }
    combined.scale = left.scale + right.scale;
    if (need_product && !cached.words)
        combined.product_shift = left.product_shift + right.product_shift;
    /* Logarithm blocks have exact positive two-term leaves and positive non-leaf joins.
     * Retain the same guarded prefix in their other products: a floor loses at most one
     * retained ulp. Positive products and sums propagate fewer than4*N^2 such relative
     * errors through an N-term tree, inside the q+2*bit_length(q)+64 retained grid.
     * Explicit weights preserve the removed words' binary scales; endpoint rounding remains required. */
    if (work->log_two && combined.denominator.count > work->retained_sum_words) {
        size_t removed = combined.denominator.count - work->retained_sum_words;
        if (removed > (SIZE_MAX - combined.scale) / 64) {
            errno = EOVERFLOW;
            return false;
        }
        combined.denominator.words += removed;
        combined.denominator.count = work->retained_sum_words;
        combined.scale += removed * 64;
    }
    if (work->log_two && need_product && combined.product.count > work->retained_sum_words) {
        size_t removed = combined.product.count - work->retained_sum_words;
        if (removed > (SIZE_MAX - combined.product_shift) / 64) {
            errno = EOVERFLOW;
            return false;
        }
        combined.product.words += removed;
        combined.product.count = work->retained_sum_words;
        combined.product_shift += removed * 64;
    }
    combined.product_negative = left.product_negative != right.product_negative;
    work->used = retained;
    *result = combined;
    return true;
}

/* The integer lower bound for log2((2*n+1)!) bounds the first omitted term without using
 * machine logarithms. On |x|<1, the hyperbolic tail is below twice that term. At least96
 * extra tail bits also cover the smallest permitted source magnitude, |x|>=2^-17. */
static unsigned logarithm_lower(uint64_t value)
{
    unsigned exponent = 63u - (unsigned)__builtin_clzll(value);
    unsigned fraction = (unsigned)((((unsigned __int128)value - ((unsigned __int128)1 << exponent)) << 8) >> exponent);
    return exponent * 256 + fraction;
}

static size_t term_count(size_t precision, size_t loss, bool exponential)
{
    unsigned __int128 lower = 0, target = ((unsigned __int128)precision + 96) * 256;
    size_t terms = 1;
    unsigned stride = exponential ? 1 : 2;
    for (;;) {
        uint64_t factor = (uint64_t)terms * stride;
        lower += logarithm_lower(factor);
        if (!exponential) lower += logarithm_lower(factor + 1);
        if (lower + (unsigned __int128)stride * terms * loss * 256 >= target)
            return terms;
        ++terms;
    }
}

/* Quotient inputs keep at least p+16 leading bits. Dropping complete low words changes each
 * positive magnitude by less than2^(-p-16) relatively, while avoiding a division of the much
 * larger exact tree integers. Their binary scales retain the removed words' exact weight. */
static void quotient_view(numf_view_t *value, size_t precision)
{
    size_t keep = (precision + 79) / 64 + 1;
    if (value->count <= keep)
        return;
    size_t removed = value->count - keep;
    value->words += removed;
    value->count = keep;
    value->scale += (int64_t)(removed * 64);
}

/* Only cached positive powers may lose low words. Every non-leaf join has an even left
 * length, so its product is positive in either family; the alternating two-term leaves
 * remain exact. Their sum is at least five sixths of the leading term. Thus power errors
 * propagate through positive sums, rather than cancellation. With N<=p terms and a power
 * grid of at least p+2*bit_length(p)+32 bits, N^2 accumulated relative errors stay below
 * 2^(-p-32), contained by the existing128*p working-ulp enclosure. For a power of
 * length L, its first possible contribution is additionally divided by (2L-1)! and
 * multiplied by x^(2L). That integer lower decay bound may therefore reduce the
 * retained power precision. Decay is monotone with L; allowing N^2 errors still
 * covers inherited prefix losses and all later positive joins. */
static bool binary_seed(const numf_view_t *view, size_t terms, size_t bound, size_t precision, bool hyperbolic,
                         bool exponential,
                         binary_workspace_t *arena, numf_t **sine, numf_t **cosine)
{
    size_t denominator_bits = (size_t)-(__int128)view->scale;
    uint64_t squared_words[4];
    arena->used = 0;
    if (exponential)
        arena->step = (word_span_t){(uint64_t *)view->words, view->count};
    else {
        uint64_t *step_words = view->count <= 2 ? squared_words : reserve(arena, 2 * view->count);
        if (!step_words) return false;
        arena->step = (word_span_t){step_words, num_integer_product_span(step_words, view->words, view->count,
                                                                           view->words, view->count)};
    }
    if (arena->step.count == SIZE_MAX)
        return false;
    unsigned stride = exponential ? 1 : 2;
    arena->binary_shift = stride * denominator_bits;
    arena->exponential = exponential;
    arena->log_two = false;
    arena->negative_step = !hyperbolic;
    arena->powers[0] = arena->step;
    arena->power_shifts[0] = 0;
    size_t logarithm = 64 - (unsigned)__builtin_clzll(precision);
    arena->retained_sum_words = (precision + 2 * logarithm + 127) / 64 + 1;
    size_t source_bits = (view->count - 1) * 64 + 64 - __builtin_clzll(view->words[view->count - 1]);
    size_t loss = denominator_bits - source_bits, factorial_index = 1;
    unsigned __int128 factorial_decay = 0;
    for (unsigned level = 1; ((size_t)1 << level) <= terms - 1; ++level) {
        size_t length = (size_t)1 << level;
        while (factorial_index < stride * length)
            factorial_decay += logarithm_lower(factorial_index++);
        unsigned __int128 decay = factorial_decay / 256 + (unsigned __int128)stride * length * loss;
        size_t needed = decay < precision ? precision - (size_t)decay : 0;
        size_t keep = (needed + 2 * logarithm + 95) / 64 + 1;
        word_span_t previous = arena->powers[level - 1];
        size_t capacity = previous.count * 2;
        arena->powers[level] = (word_span_t){reserve(arena, capacity), 0};
        if (!arena->powers[level].words || !multiply(arena->powers + level, capacity, previous, previous))
            return false;
        arena->power_shifts[level] = arena->power_shifts[level - 1] * 2;
        if (arena->powers[level].count > keep) {
            size_t removed = arena->powers[level].count - keep;
            arena->powers[level].words += removed;
            arena->powers[level].count = keep;
            arena->power_shifts[level] += removed * 64;
        }
    }
    binary_block_t block = {0};
    numf_t *s = NULL, *c = NULL, *work[2] = {0};
    bool ok = false;
    if (!split_series(arena, 0, terms, false, &block))
        goto finish;
    __int128 sum_scale = (__int128)block.sum_shift - block.scale - (exponential ? 0 : denominator_bits);
    if (sum_scale < INT64_MIN || sum_scale > INT64_MAX) {
        errno = EOVERFLOW;
        goto finish;
    }
    word_span_t numerator = block.sum;
    if (!exponential) {
        numerator = (word_span_t){reserve(arena, bound + 8), 0};
        word_span_t argument = {(uint64_t *)view->words, view->count};
        if (!numerator.words || !multiply(&numerator, bound + 8, argument, block.sum)) goto finish;
    }
    numf_view_t n = {.words = numerator.words, .count = numerator.count,
                        .scale = (int64_t)sum_scale,
                        .negative = block.sum_negative};
    numf_view_t d = {.words = block.denominator.words, .count = block.denominator.count};
    quotient_view(&n, precision);
    quotient_view(&d, precision);
    s = numf_binary_views(&n, &d, NUMF_DIVIDE, precision);
    if (exponential) {
        if (s) { *sine = s; s = NULL; ok = true; }
        goto finish;
    }
    work[0] = s ? numf_binary(s, s, NUMF_MULTIPLY, precision) : NULL;
    work[0] = numf_scaled_take(work[0], 0, !hyperbolic);
    work[1] = work[0] ? numf_with_long(work[0], 1, NUMF_ADD, precision) : NULL;
    c = work[1] ? numf_sqrt(work[1], precision) : NULL;
    if (s && c) {
        *sine = s;
        *cosine = c;
        s = c = NULL;
        ok = true;
    }
finish:
    numf_free(s);
    numf_free(c);
    numf_clear(work, 2);
    return ok;
}

typedef struct {
    numf_view_t value;
    const numf_t *anchors[2];
    size_t terms, unit_bits, bound, loss;
} seed_plan_t;

/* Later dyadic windows are small corrections to an already non-zero pair. They need absolute
 * rather than relative seed accuracy. With |x|<2^-loss, sine uses q-loss+32 significant bits
 * and cos(x)-1 uses q-2*loss+32. At most six paired terms and their roundings contribute below
 * 2^(-q-20); the first omitted cos term is below2^(-q-64). The final unit sum adds half a work ulp.
 * A selected final factor keeps this cosine correction separate and adds its preceding base afterwards;
 * removing that unit rounding and adding one base rounding leaves the existing work allowance intact.
 * No input bits are dropped without this explicit absolute error allowance. */
static bool correction_seed(const numf_view_t *input, size_t loss, size_t precision, bool hyperbolic, bool difference,
                             numf_t **sine, numf_t **cosine)
{
    if (2 * loss >= precision + 64) {
        numf_t *s = numf_from_words(input->words, input->count, input->scale, false, precision);
        numf_t *c = s ? numf_small(difference ? 0 : 1, precision) : NULL;
        if (!s || !c) {
            numf_free(s);
            numf_free(c);
            return false;
        }
        *sine = s;
        *cosine = c;
        return true;
    }
    size_t sine_bits = precision > loss ? precision - loss + 32 : 32;
    size_t cosine_bits = precision > 2 * loss ? precision - 2 * loss + 32 : 32;
    numf_t *v[6] = {numf_from_words(input->words, input->count, input->scale, false, sine_bits)};
    if (v[0])
        v[1] = numf_binary(v[0], v[0], NUMF_MULTIPLY, cosine_bits);
    v[1] = numf_scaled_take(v[1], 0, !hyperbolic);
    v[2] = v[0] ? numf_with_precision(v[0], sine_bits) : NULL;
    v[3] = v[1] ? numf_scaled(v[1], -1, false, cosine_bits) : NULL;
    v[4] = v[3] ? numf_with_precision(v[3], cosine_bits) : NULL;
    bool ok = v[0] && v[1] && v[2] && v[3] && v[4];
    for (long n = 1; ok; ++n) {
        ok = numf_replace(v + 2, numf_binary(v[2], v[1], NUMF_MULTIPLY, sine_bits)) &&
             numf_replace(v + 2, numf_with_long(v[2], 2 * n, NUMF_DIVIDE, sine_bits)) &&
             numf_replace(v + 2, numf_with_long(v[2], 2 * n + 1, NUMF_DIVIDE, sine_bits)) &&
             numf_replace(v, numf_binary(v[0], v[2], NUMF_ADD, sine_bits));
        if (!ok || (size_t)(2 * n + 2) * loss >= precision + 64)
            break;
        ok = numf_replace(v + 3, numf_binary(v[3], v[1], NUMF_MULTIPLY, cosine_bits)) &&
             numf_replace(v + 3, numf_with_long(v[3], 2 * n + 1, NUMF_DIVIDE, cosine_bits)) &&
             numf_replace(v + 3, numf_with_long(v[3], 2 * n + 2, NUMF_DIVIDE, cosine_bits)) &&
             numf_replace(v + 4, numf_binary(v[4], v[3], NUMF_ADD, cosine_bits));
    }
    if (ok) {
        if (difference) { v[5] = v[4]; v[4] = NULL; }
        else v[5] = numf_with_long(v[4], 1, NUMF_ADD, precision);
    }
    if (ok && v[5]) {
        *sine = v[0];
        *cosine = v[5];
        v[0] = v[5] = NULL;
    } else
        ok = false;
    numf_clear(v, 6);
    return ok;
}

/* A later scalar window is positive and smaller than 2^-loss. Sum its exponential correction
 * directly, retaining q-loss+32 significant bits in x and every recurrence. With loss>=q/8,
 * at most eight terms occur; their capture and arithmetic errors total below2^(-q-26).
 * The omitted positive tail is below2^(-q-63). Adding the unit at q bits contributes the
 * ordinary half work ulp, comfortably inside the existing scalar relative-work allowance. */
static numf_t *exponential_correction_seed(const numf_view_t *input, size_t loss, size_t precision)
{
    size_t bits = precision > loss ? precision - loss + 32 : 32;
    numf_t *argument = numf_from_words(input->words, input->count, input->scale, false, bits);
    size_t last = (precision + 63) / loss;
    if (last < 2) {
        numf_t *result = argument ? numf_with_long(argument, 1, NUMF_ADD, precision) : NULL;
        numf_free(argument);
        return result;
    }
    numf_t *sum = argument ? numf_with_precision(argument, bits) : NULL;
    numf_t *term = sum ? numf_with_precision(argument, bits) : NULL;
    bool ok = argument && sum && term;
    for (size_t index = 2; ok && index <= last; ++index)
        ok = numf_replace(&term, numf_binary(term, argument, NUMF_MULTIPLY, bits)) &&
             numf_replace(&term, numf_with_long(term, (long)index, NUMF_DIVIDE, bits)) &&
             numf_replace(&sum, numf_binary(sum, term, NUMF_ADD, bits));
    numf_t *result = ok ? numf_with_long(sum, 1, NUMF_ADD, precision) : NULL;
    numf_free(argument); numf_free(sum); numf_free(term);
    return result;
}

/* Only a binary tree needs a term count and word arena. Anchors remain borrowed immutable
 * generations; correction seeds have their own bounded precision and require neither plan. */
static bool plan_seed(seed_plan_t *plan, size_t precision, size_t index, size_t count, bool hyperbolic,
                      bool exponential, bool anchors)
{
    const numf_view_t *view = &plan->value;
    size_t bits = (view->count - 1) * 64 + 64 - __builtin_clzll(view->words[view->count - 1]);
    size_t denominator_bits = (size_t)-(__int128)view->scale;
    plan->loss = denominator_bits - bits;
    plan->anchors[0] = plan->anchors[1] = NULL;
    plan->terms = plan->unit_bits = plan->bound = 0;
    unsigned anchor_bits = exponential ? 4 : 8;
    if (anchors && (count > 1 || exponential) && view->count == 1 && bits <= anchor_bits) {
        unsigned trailing = anchor_bits - (unsigned)bits;
        unsigned numerator = (unsigned)view->words[0] << trailing;
        int anchored = exponential ?
            numf_exponential_anchor_borrow(numerator, view->scale - trailing, precision, plan->anchors) :
            numf_pair_anchor_borrow(numerator, view->scale - trailing, hyperbolic, precision,
                                     plan->anchors, plan->anchors + 1);
        if (anchored < 0)
            return false;
        if (anchored)
            return true;
    }
    if (index && plan->loss >= precision / 8)
        return true;
    unsigned stride = exponential ? 1 : 2;
    plan->terms = term_count(precision, plan->loss, exponential);
    size_t factor_bits = stride * (64u - (unsigned)__builtin_clzll((uint64_t)plan->terms * stride + 1));
    plan->unit_bits = stride * denominator_bits + factor_bits + 1;
    unsigned __int128 bound = ((unsigned __int128)plan->terms * plan->unit_bits + 63) / 64 + 4;
    if (bound > (SIZE_MAX / sizeof(uint64_t) - 256) / 32) {
        errno = EOVERFLOW;
        return false;
    }
    plan->bound = (size_t)bound;
    return true;
}

/* The seed lies inside the unit interval. Doubling amplifies circular absolute errors and
 * hyperbolic relative errors by less than eight per step. Three guard bits per step plus
 * four further bits retain the existing work enclosure after final rounding. */
static bool reconstruct_exponential(numf_t **value, size_t working, size_t precision,
                                     unsigned halves, bool negative)
{
    for (unsigned h = 0; h < halves; ++h)
        if (!numf_replace(value, numf_binary(*value, *value, NUMF_MULTIPLY, working))) return false;
    if (negative) {
        numf_t *one = numf_small(1, working);
        numf_t *inverse = one ? numf_binary(one, *value, NUMF_DIVIDE, working) : NULL;
        numf_free(one);
        if (!numf_replace(value, inverse)) return false;
    }
    return working == precision || numf_replace(value, numf_with_precision(*value, precision));
}

static bool reconstruct_pair(numf_t **sine, numf_t **cosine, size_t working, size_t precision,
                              unsigned halves, bool hyperbolic, bool negative)
{
    for (unsigned h = 0; h < halves; ++h) {
        numf_t *product = numf_binary(*sine, *cosine, NUMF_MULTIPLY, working);
        numf_t *square = numf_binary(*sine, *sine, NUMF_MULTIPLY, working);
        product = numf_scaled_take(product, 1, false);
        square = numf_scaled_take(square, 1, !hyperbolic);
        numf_t *next_cosine = square ? numf_with_long(square, 1, NUMF_ADD, working) : NULL;
        numf_free(square);
        if (!product || !next_cosine) {
            numf_free(product);
            numf_free(next_cosine);
            return false;
        }
        numf_free(*sine);
        numf_free(*cosine);
        *sine = product;
        *cosine = next_cosine;
    }
    if (working != precision &&
        (!numf_replace(sine, numf_with_precision(*sine, precision)) ||
         !numf_replace(cosine, numf_with_precision(*cosine, precision))))
        return false;
    if (negative)
        *sine = numf_scaled_take(*sine, 0, true);
    return *sine && *cosine;
}

/* The cosine double-angle identity needs only its preceding cosine. Its absolute circular error
 * grows by at most four per step; hyperbolic relative error grows by at most four. The pair's
 * existing three guard bits per step and final cancellation allowance therefore still suffice. */
static bool reconstruct_cosine(numf_t **value, size_t working, size_t precision, unsigned halves)
{
    for (unsigned h = 0; h < halves; ++h) {
        numf_t *square = numf_binary(*value, *value, NUMF_MULTIPLY, working);
        square = numf_scaled_take(square, 1, false);
        numf_t *next = square ? numf_with_long(square, -1, NUMF_ADD, working) : NULL;
        numf_free(square);
        if (!numf_replace(value, next)) return false;
    }
    return working == precision || numf_replace(value, numf_with_precision(*value, precision));
}

/* Scalar exponential requests compose the positive seed values a+b with one product per piece.
 * Paired requests use three products giving ac, bd and (a+b)(c+d); their difference recovers ad+bc. This trades
 * one full-width product for additions. Extra guards include the original argument's absolute
 * sine scale, so cancellation in that difference retains the original relative work budget.
 * The circular cosine stays above cos(1); hyperbolic matrix norms grow by less than e.
 * A final selected factor needs only two products and their sum, with no larger rounding error.
 * When its correction has |x|<2^-loss, its products retain q-loss+32 and q-2*loss+32
 * significant bits. Since the preceding pair has magnitude below e, their combined absolute
 * rounding error is below 2^(-q-28), inside the existing work enclosure. */
static bool capture_plans(seed_plan_t *plans, size_t count, size_t working, size_t precision,
                           unsigned halves, bool hyperbolic, bool negative, bool anchors, unsigned factor,
                           numf_t **sine, numf_t **cosine)
{
    size_t bound = 0;
    for (size_t i = 0; i < count; ++i) {
        if (!plan_seed(plans + i, working, i, count, hyperbolic, !cosine, anchors))
            return false;
        if (plans[i].bound > bound)
            bound = plans[i].bound;
    }
    binary_workspace_t arena = {.capacity = bound ? bound * 32 + 256 : 0, .one = 1};
    arena.words = arena.capacity ? malloc(arena.capacity * sizeof(uint64_t)) : NULL;
    if (arena.capacity && !arena.words)
        return false;
    numf_t *s = NULL, *c = NULL;
    bool ok = true;
    for (size_t i = 0; i < count && ok; ++i) {
        numf_t *a = NULL, *b = NULL, *part = NULL, *v[6] = {0};
        const numf_view_t *piece = &plans[i].value;
        bool selected_final = i + 1 == count && factor && (!halves || factor == 2);
        bool short_final = selected_final && i && plans[i].loss >= working / 8 && !plans[i].anchors[0];
        if (plans[i].anchors[0]) {
            if (!cosine) {
                /* Scalar anchors already hold the positive exponential, independently of
                 * paired trigonometric work. Capture only the requested guarded precision. */
                part = numf_with_precision(plans[i].anchors[0], working);
                ok = part != NULL;
            } else {
                a = numf_with_precision(plans[i].anchors[0], working);
                b = a ? numf_with_precision(plans[i].anchors[1], working) : NULL;
                ok = a && b;
            }
        } else if (i && plans[i].loss >= working / 8) {
            if (cosine)
                ok = correction_seed(piece, plans[i].loss, working, hyperbolic, short_final, &a, &b);
            else {
                part = exponential_correction_seed(piece, plans[i].loss, working);
                ok = part != NULL;
            }
        }
        else {
            arena.unit_bits = plans[i].unit_bits;
            ok = binary_seed(piece, plans[i].terms, plans[i].bound, working, hyperbolic, !cosine, &arena, &a, &b);
            if (ok && !cosine) { part = a; a = NULL; }
        }
        if (ok && !cosine) {
            if (!part) part = numf_binary(a, b, NUMF_ADD, working);
            numf_free(a); numf_free(b);
            if (s && part) {
                numf_t *product = numf_binary(s, part, NUMF_MULTIPLY, working);
                numf_free(s); numf_free(part);
                s = product;
            } else {
                numf_free(s); s = part;
            }
            ok = s != NULL;
            continue;
        }
        if (ok && !s) {
            s = a;
            c = b;
            continue;
        }
        if (ok && selected_final) {
            bool selected_cosine = factor == 2;
            size_t sine_bits = working, cosine_bits = working;
            if (short_final) {
                size_t loss = plans[i].loss;
                sine_bits = (working > loss ? working - loss : 0) + 32;
                cosine_bits = (loss < working / 2 ? working - 2 * loss : 0) + 32;
            }
            v[0] = numf_binary(selected_cosine ? c : s, b, NUMF_MULTIPLY, cosine_bits);
            v[1] = numf_binary(selected_cosine ? s : c, a, NUMF_MULTIPLY, sine_bits);
            numf_t *selected = v[0] && v[1] ? numf_binary(v[0], v[1],
                selected_cosine && !hyperbolic ? NUMF_SUBTRACT : NUMF_ADD, working) : NULL;
            if (selected && short_final)
                (void)numf_replace(&selected, numf_binary(selected_cosine ? c : s, selected, NUMF_ADD, working));
            ok = selected != NULL;
            if (ok) {
                numf_free(s); numf_free(c);
                s = selected_cosine ? NULL : selected;
                c = selected_cosine ? selected : NULL;
            }
        } else if (ok) {
            v[0] = numf_binary(s, c, NUMF_ADD, working);
            v[1] = numf_binary(a, b, NUMF_ADD, working);
            v[2] = numf_binary(s, a, NUMF_MULTIPLY, working);
            v[3] = numf_binary(c, b, NUMF_MULTIPLY, working);
            ok = v[0] && v[1] && v[2] && v[3] &&
                 numf_replace(v, numf_binary(v[0], v[1], NUMF_MULTIPLY, working));
            v[4] = ok ? numf_binary(v[0], v[2], NUMF_SUBTRACT, working) : NULL;
            ok = v[4] && numf_replace(v + 4, numf_binary(v[4], v[3], NUMF_SUBTRACT, working));
            v[5] = ok ? numf_binary(v[3], v[2],
                                              hyperbolic ? NUMF_ADD : NUMF_SUBTRACT, working) : NULL;
            ok = v[4] && v[5];
            if (ok) {
                numf_free(s);
                numf_free(c);
                s = v[4];
                c = v[5];
                v[4] = v[5] = NULL;
            }
        }
        numf_free(a);
        numf_free(b);
        numf_clear(v, 6);
    }
    free(arena.words);
    if (ok && factor == 2) {
        numf_free(s); s = NULL;
        ok = reconstruct_cosine(&c, working, precision, halves);
    } else if (ok && factor == 1 && !halves) {
        numf_free(c); c = NULL;
        if (working != precision) ok = numf_replace(&s, numf_with_precision(s, precision));
        if (ok && negative) s = numf_scaled_take(s, 0, true);
    } else if (ok) {
        ok = cosine ? reconstruct_pair(&s, &c, working, precision, halves, hyperbolic, negative) :
                      reconstruct_exponential(&s, working, precision, halves, negative);
    }
    if (!ok || (!s && factor != 2) || (cosine && !c && factor != 1)) {
        numf_free(s);
        numf_free(c);
        return false;
    }
    *sine = s;
    if (cosine) *cosine = c;
    return true;
}

/* Disjoint dyadic windows cover every source bit. Their copied words are private scratch,
 * retained until all independent seed owners have been captured; no numerical value is truncated. */
static bool dense_pair(const numf_view_t *view, size_t precision, unsigned halves, bool hyperbolic, unsigned factor,
                        numf_t **sine, numf_t **cosine)
{
    if (view->count > SIZE_MAX / sizeof(uint64_t) - 64) {
        errno = EOVERFLOW;
        return false;
    }
    size_t slots = view->count + 64;
    uint64_t local[slots <= 1024 ? slots : 1];
    uint64_t *words = slots <= 1024 ? local : malloc(slots * sizeof(uint64_t));
    if (!words)
        return false;
    seed_plan_t plans[64];
    size_t bits = (view->count - 1) * 64 + 64 - __builtin_clzll(view->words[view->count - 1]);
    __int128 source_top = (__int128)view->scale + bits;
    bool nibble_seeds = source_top - halves >= -6;
    size_t seed_bits = cosine && nibble_seeds ? 8 : 4;
    size_t growth = precision >= 2048 && precision < 4096 ? 6 : 4;
    size_t previous = 0, count = 0, used = 0;
    while (previous < bits) {
        size_t next = previous ? nibble_seeds && previous < 16 ? previous + seed_bits :
                                     previous > bits / growth ? bits : previous * growth : seed_bits;
        if (next > bits)
            next = bits;
        size_t length = next - previous, low = bits - next, width = (length + 63) / 64;
        size_t first = low / 64;
        unsigned offset = low % 64;
        uint64_t *destination = words + used;
        for (size_t i = 0; i < width; ++i) {
            destination[i] = view->words[first + i] >> offset;
            if (offset && first + i + 1 < view->count)
                destination[i] |= view->words[first + i + 1] << (64 - offset);
        }
        if (length % 64)
            destination[width - 1] &= (UINT64_C(1) << (length % 64)) - 1;
        size_t significant = width;
        while (significant && !destination[significant - 1])
            --significant;
        if (significant) {
            size_t zeros = 0;
            while (!destination[zeros])
                ++zeros;
            uint64_t *normalised = destination + zeros;
            size_t length = significant - zeros;
            unsigned trailing = (unsigned)__builtin_ctzll(normalised[0]);
            if (trailing) {
                num_integer_shift_right_span(normalised, normalised, length, trailing);
                if (!normalised[length - 1])
                    --length;
            }
            plans[count++].value = (numf_view_t){.words = normalised, .count = length,
                                                   .scale = view->scale - (int64_t)halves +
                                                            (int64_t)(low + 64 * zeros + trailing)};
        }
        used += width;
        previous = next;
    }
    unsigned cancellation = halves + 2 > source_top ? (unsigned)(halves + 2 - source_top) : 0;
    size_t join_guard = count > 1 ? 8 + 64u - (unsigned)__builtin_clzll(count - 1) + cancellation : 0;
    size_t working = precision + join_guard + (halves ? 3 * halves + 4 : 0);
    bool ok = num_precision_valid(working);
    if (!ok)
        errno = EOVERFLOW;
    else
        ok = capture_plans(plans, count, working, precision, halves, hyperbolic, view->negative, true, factor,
                           sine, cosine);
    if (words != local)
        free(words);
    return ok;
}

/* Direct indexing is unnecessary here: one size test separates short exact dyadics from
 * dense significands. Both paths share the same seed, reconstruction and publication code. */
static int binary_value_work(const numf_t *x, size_t precision, bool hyperbolic, bool anchors, unsigned factor,
                              numf_t **sine, numf_t **cosine)
{
    numf_view_t view;
    if (!x || !sine || sine == cosine || (!cosine && !hyperbolic) ||
        !num_precision_valid(precision) || !numf_borrow(x, &view)) {
        errno = EINVAL;
        return -1;
    }
    __int128 top = numf_top(x);
    if (precision < 64 || !view.count || top < (anchors || cosine ? -16 : -22) || top > 8 ||
        (precision < 512 && top <= 0) || (!anchors && view.count != 1))
        return 0;
    size_t logarithm = 64 - (unsigned)__builtin_clzll(precision);
    if (cosine && top <= 0 && precision + 32 + logarithm < NUMF_SERIES_COEFFICIENT_BITS)
        return 0;
    unsigned reduction = precision >= 8192 && !cosine ? 8 : precision >= 4096 ? 2 : 0;
    unsigned halves = reduction + (top > 0 ? (unsigned)top : 0);
    size_t working = precision + (halves ? 3 * halves + 4 : 0);
    if (!num_precision_valid(working)) {
        errno = EOVERFLOW;
        return -1;
    }
    if (cosine && working + 32 + logarithm < NUMF_SERIES_COEFFICIENT_BITS) {
        numf_t *reduced = numf_scaled(x, -(int64_t)halves, false, working);
        numf_t *s = NULL, *c = NULL;
        bool ok = reduced && numf_series_pair(reduced, working, hyperbolic, &s, &c);
        numf_free(reduced);
        if (ok)
            ok = reconstruct_pair(&s, &c, working, precision, halves, hyperbolic, false);
        if (!ok) {
            numf_free(s);
            numf_free(c);
            return -1;
        }
        *sine = s;
        *cosine = c;
        return 1;
    }
    if (view.count > 2)
        return dense_pair(&view, precision, halves, hyperbolic, factor, sine, cosine) ? 1 : -1;
    view.scale -= halves;
    seed_plan_t plan = {.value = view};
    return capture_plans(&plan, 1, working, precision, halves, hyperbolic, view.negative,
                          anchors, factor, sine, cosine) ? 1 : -1;
}

/* The alternating identity ln(2)=3/4*sum((-1)^n*n!^2/(2^n*(2n+1)!)) has successive
 * term ratio -(n+1)/(4*(2n+3)), below1/8 in magnitude. The omitted tail is therefore
 * below2^(-3*N). The shared tree keeps positive two-term blocks and exact products;
 * guarded prefix quotients and final multiplication contribute below256 work ulps. */
numf_t *numf_series_binary_log_two(size_t precision)
{
    if (!num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    if (precision > SIZE_MAX - 256) { errno = EOVERFLOW; return NULL; }
    size_t working = precision + 64;
    for (;;) {
        if (working > SIZE_MAX - 128 || !num_precision_valid(working)) { errno = EOVERFLOW; return NULL; }
        size_t terms = (working + 98) / 3;
        unsigned logarithm = 64u - (unsigned)__builtin_clzll(working);
        unsigned unit_bits = 67u - (unsigned)__builtin_clzll(2 * terms + 1);
        unsigned __int128 proposed = ((unsigned __int128)terms * unit_bits + 63) / 64 + 4;
        if (proposed > (SIZE_MAX / sizeof(uint64_t) - 256) / 32) { errno = EOVERFLOW; return NULL; }
        binary_workspace_t arena = {.capacity = (size_t)proposed * 32 + 256, .unit_bits = unit_bits,
            .retained_sum_words = (working + 2 * logarithm + 127) / 64 + 1,
            .one = 1, .negative_step = true, .log_two = true};
        arena.words = malloc(arena.capacity * sizeof(*arena.words));
        if (!arena.words) return NULL;
        arena.step = (word_span_t){&arena.one, 1};
        binary_block_t block = {0};
        bool ok = split_series(&arena, 0, terms, false, &block);
        numf_t *value = NULL, *result = NULL;
        if (ok) {
            numf_view_t numerator = {.words = block.sum.words, .count = block.sum.count,
                .scale = (int64_t)((__int128)block.sum_shift - block.scale), .negative = block.sum_negative};
            numf_view_t denominator = {.words = block.denominator.words, .count = block.denominator.count};
            quotient_view(&numerator, working); quotient_view(&denominator, working);
            value = numf_binary_views(&numerator, &denominator, NUMF_DIVIDE, working);
            ok = value && numf_replace(&value, numf_with_long(value, 3, NUMF_MULTIPLY, working));
            if (ok) value = numf_scaled_take(value, -2, false);
            ok = ok && value != NULL;
        }
        int status = ok ? numf_round_relative(value, 8, precision, &result) : -1;
        numf_free(value); free(arena.words);
        if (status != 0) return result;
        if (working > SIZE_MAX - 64) { errno = EOVERFLOW; return NULL; }
        working += 64;
    }
}

/* Preserve the existing paired entry and its required independent output destinations. */
int numf_series_binary_pair(const numf_t *x, size_t precision, bool hyperbolic, numf_t **sine, numf_t **cosine)
{
    if (!cosine) { errno = EINVAL; return -1; }
    return binary_value_work(x, precision, hyperbolic, true, 0, sine, cosine);
}

/* A scalar consumer retains the pair's complete source capture and error allowance. */
int numf_series_binary_factor(const numf_t *x, size_t precision, bool hyperbolic, bool cosine, numf_t **value)
{
    if (!value) { errno = EINVAL; return -1; }
    numf_t *s = NULL, *c = NULL;
    int status = binary_value_work(x, precision, hyperbolic, true, cosine ? 2 : 1, &s, &c);
    if (status > 0) *value = cosine ? c : s;
    numf_free(cosine ? s : c);
    return status;
}

/* Ordinary exponentials reuse seed generation while omitting paired combination work. */
int numf_series_binary_exponential(const numf_t *source, size_t precision, numf_t **value)
{
    if (!source || !value || !num_precision_valid(precision)) { errno = EINVAL; return -1; }
    if (precision < 1152) return 0;
    return binary_value_work(source, precision, true, true, 0, value, NULL);
}

/* Cache construction selects the same scalar seed arithmetic without consulting immutable anchors. */
int numf_series_binary_exponential_uncached(const numf_t *source, size_t precision, numf_t **value)
{
    if (!source || !value || !num_precision_valid(precision)) { errno = EINVAL; return -1; }
    if (precision < 512) return 0;
    return binary_value_work(source, precision, true, false, 0, value, NULL);
}
