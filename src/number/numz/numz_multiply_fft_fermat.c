/**
 * @file numz_multiply_fft_fermat.c
 * @brief Exact integer convolution with power-of-two Fourier roots modulo2^K+1.
 *
 * Word blocks are transformed in a Fermat ring whose coefficients fit without
 * modular ambiguity. Multiplication by every root is a bounded negacyclic bit
 * rotation. Shared native or portable word kernels supply bit shifts, additions,
 * subtractions and independent point products. Only modular wrapping and its
 * correction remain local. Full carries reconstruct the exact integer.
 * Unit-root butterflies publish both outputs directly, without temporary copies.
 * All plans and scratch are private and caller-owned; nothing is allocated or
 * cached. The ordinary multiplication dispatcher selects this strategy for
 * sufficiently large balanced inputs; explicit split entry points support tuning.
 */
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_MULTIPLY_FFT_FERMAT_INTERNAL_ACCESS
#include "numz_multiply_fft_fermat.h"

typedef struct {
    size_t positions;
    size_t block;
    size_t words;
    size_t scratch;
    unsigned logarithm;
} fermat_plan_t;

/* General point products cost more than symmetric squares, so they benefit from a later increase in length. */
static const unsigned plan_balance[2] = {
    [false] = 20,
    [true]  = 24,
};

static bool plan_product(size_t left, size_t right, unsigned logarithm, bool square, fermat_plan_t *plan)
{
    const size_t limit = (size_t)1 << 20;
    if (left > limit || right > limit - left || (logarithm && (logarithm < 2 || logarithm > 12)))
        return false;
    size_t maximum = left > right ? left : right;
    if (!logarithm) {
        logarithm = 2;
        while (logarithm < 12 && ((size_t)1 << (2 * logarithm)) < plan_balance[square] * maximum)
            ++logarithm;
    }
    size_t positions = (size_t)1 << logarithm, half = positions / 2;
    size_t block = maximum / half + (maximum % half != 0);
    size_t quantum = half > 64 ? half : 64;
    size_t needed = 128 * block + logarithm + 1;
    size_t bits = (needed / quantum + (needed % quantum != 0)) * quantum;
    if (bits / 64 >= 256) {
        quantum *= 3;
        bits = (needed / quantum + (needed % quantum != 0)) * quantum;
    }
    size_t words = bits / 64, span = words + 1;
    size_t scratch = numz_multiply_fft_fermat_mod_workspace_words(words);
    if (scratch == SIZE_MAX)
        return false;
    size_t fixed = 2 * positions * span + 2 * span;
    if (fixed > SIZE_MAX / sizeof(uint64_t) || scratch > SIZE_MAX / sizeof(uint64_t) - fixed)
        return false;
    *plan = (fermat_plan_t){positions, block, words, fixed + scratch, logarithm};
    return true;
}

/* Cover both automatic point-product families without requiring the caller to disclose input pointer identity. */
size_t numz_multiply_fft_fermat_split_workspace_words(size_t left, size_t right, unsigned logarithm)
{
    if (!left || !right)
        return 0;
    fermat_plan_t plan;
    if (!plan_product(left, right, logarithm, false, &plan))
        return SIZE_MAX;
    size_t scratch = plan.scratch;
    if (!logarithm) {
        if (!plan_product(left, right, logarithm, true, &plan))
            return SIZE_MAX;
        if (plan.scratch > scratch)
            scratch = plan.scratch;
    }
    return scratch;
}

static uint64_t add_unit(uint64_t *value, size_t words)
{
    for (size_t i = 0; i < words; ++i) {
        if (++value[i])
            return 0;
    }
    return 1;
}

static uint64_t subtract_small(uint64_t *value, size_t words, uint64_t amount)
{
    uint64_t first = value[0];
    value[0] -= amount;
    if (first >= amount)
        return 0;
    for (size_t i = 1; i < words; ++i) {
        uint64_t old = value[i];
        --value[i];
        if (old)
            return 0;
    }
    return 1;
}

/* Canonical residues have a zero top word, except2^K itself, whose low words are all zero. */
static void ring_combine(uint64_t *left, const uint64_t *right, uint64_t *difference, size_t words)
{
    uint64_t high = left[words] + right[words];
    int64_t delta = (int64_t)left[words] - (int64_t)right[words];
    uint64_t flags = numz_words_butterfly(left, right, difference, words);
    high += flags & 1;
    delta -= (int64_t)(flags >> 1);
    left[words] = 0;
    if (high && subtract_small(left, words, high))
        left[words] = add_unit(left, words);
    difference[words] = delta < 0 ? add_unit(difference, words) : (uint64_t)delta;
}

static void ring_subtract(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t words)
{
    int64_t high = (int64_t)left[words] - (int64_t)right[words];
    high -= (int64_t)numz_words_sub(output, left, right, words);
    output[words] = high < 0 ? add_unit(output, words) : (uint64_t)high;
}

/* Shift into disjoint low/high spans, then correct only their boundary and the required negated span. */
static void ring_rotate(uint64_t *restrict output, const uint64_t *restrict input, size_t exponent,
                         size_t words, uint64_t *restrict wrapped)
{
    size_t bits = 64 * words, shift = exponent >= bits ? exponent - bits : exponent;
    if (!exponent) {
        memcpy(output, input, (words + 1) * sizeof(*output));
        return;
    }
    size_t whole = shift / 64;
    unsigned part = shift % 64;
    if (!part) {
        memcpy(output + whole, input, (words - whole) * sizeof(*output));
        memcpy(wrapped, input + words - whole, whole * sizeof(*wrapped));
        wrapped[whole] = 0;
    } else {
        uint64_t carry = numz_shift_left_words(output + whole, input, words - whole, part);
        wrapped[whole] = whole ? numz_shift_left_words(wrapped, input + words - whole, whole, part) : 0;
        wrapped[0] |= carry;
    }
    if (input[words])
        wrapped[whole] = UINT64_C(1) << part;
    bool reverse = exponent >= bits;
    uint64_t borrow = reverse ? 0 : numz_words_negate(output, wrapped, whole, 0);
    uint64_t left = reverse ? wrapped[whole] : output[whole];
    uint64_t right = reverse ? output[whole] : wrapped[whole];
    uint64_t difference = left - right;
    output[whole] = difference - borrow;
    borrow = (left < right) | (difference < borrow);
    size_t tail = words - whole - 1;
    if (reverse) {
        memcpy(output, wrapped, whole * sizeof(*output));
        borrow = numz_words_negate(output + whole + 1, output + whole + 1, tail, borrow);
    } else if (borrow && tail)
        borrow = subtract_small(output + whole + 1, tail, 1);
    output[words] = borrow ? add_unit(output, words) : 0;
}

static void import_blocks(uint64_t *output, const uint64_t *input, size_t count, const fermat_plan_t *plan)
{
    size_t span = plan->words + 1;
    memset(output, 0, plan->positions * span * sizeof(*output));
    for (size_t offset = 0, block = 0; offset < count; offset += plan->block, ++block) {
        size_t length = count - offset;
        if (length > plan->block)
            length = plan->block;
        memcpy(output + block * span, input + offset, length * sizeof(*input));
    }
}

static void forward(uint64_t *data, size_t input_words, const fermat_plan_t *plan,
                      uint64_t *difference, uint64_t *wrapped)
{
    size_t span = plan->words + 1, period = 128 * plan->words;
    size_t blocks = input_words / plan->block + (input_words % plan->block != 0);
    size_t first_half = plan->positions / 2, first_step = period / plan->positions;
    /* The first upper half is known zero from decomposition: retain each sum and only form its twiddled copy. */
    for (size_t i = 0; i < blocks; ++i)
        ring_rotate(data + (first_half + i) * span, data + i * span, i * first_step, plan->words, wrapped);
    for (size_t width = first_half; width > 1; width /= 2) {
        size_t half = width / 2, step = period / width;
        for (size_t start = 0; start < plan->positions; start += width) {
            uint64_t *first = data + start * span, *second = first + half * span;
            ring_combine(first, second, second, plan->words);
            for (size_t i = 1; i < half; ++i) {
                uint64_t *a = data + (start + i) * span, *b = a + half * span;
                ring_combine(a, b, difference, plan->words);
                ring_rotate(b, difference, i * step, plan->words, wrapped);
            }
        }
    }
}

static void inverse(uint64_t *data, const fermat_plan_t *plan, uint64_t *rotated, uint64_t *wrapped)
{
    size_t span = plan->words + 1, period = 128 * plan->words;
    for (size_t width = 2; width <= plan->positions; width *= 2) {
        size_t half = width / 2, step = period / width;
        for (size_t start = 0; start < plan->positions; start += width) {
            uint64_t *first = data + start * span, *second = first + half * span;
            ring_combine(first, second, second, plan->words);
            for (size_t i = 1; i < half; ++i) {
                uint64_t *a = data + (start + i) * span, *b = a + half * span;
                ring_rotate(rotated, b, period - i * step, plan->words, wrapped);
                ring_combine(a, rotated, b, plan->words);
            }
        }
    }
}

static size_t normalised_count(const uint64_t *input, size_t count)
{
    while (count && !input[count - 1])
        --count;
    return count;
}

/* Since the modulus is one modulo2^k, choose the exact low correction before a single right-shift pass. */
static void divide_transform_length(uint64_t *output, const uint64_t *input, const fermat_plan_t *plan)
{
    unsigned bits = plan->logarithm;
    uint64_t high = input[plan->words];
    uint64_t low = numz_shift_right_words(output, input, plan->words, bits) >> (64 - bits);
    uint64_t correction = low ? ((uint64_t)1 << bits) - low : 0;
    size_t words = plan->words;
    output[words - 1] |= (high + correction) << (64 - bits);
    output[words] = low ? add_unit(output, words) : 0;
}

static void pointwise(uint64_t *a, const uint64_t *b, const fermat_plan_t *plan, bool square,
                       uint64_t *workspace, uint64_t *zero)
{
    size_t words = plan->words, span = words + 1;
    for (size_t i = 0; i < plan->positions; ++i) {
        uint64_t *left = a + i * span;
        const uint64_t *right = b + i * span;
        if (left[words] || right[words]) {
            if (left[words] && right[words]) {
                memset(left, 0, span * sizeof(*left));
                left[0] = 1;
            } else {
                const uint64_t *source = left[words] ? right : left;
                memset(zero, 0, span * sizeof(*zero));
                ring_subtract(left, zero, source, words);
            }
            continue;
        }
        numz_multiply_fft_fermat_mod(left, left, right, words, square, workspace);
    }
}

/* Reconstruct complete integer words after exact convolution in the selected Fermat ring. */
size_t numz_multiply_fft_fermat_split(uint64_t *output, const uint64_t *left, size_t left_count,
                                      const uint64_t *right, size_t right_count, unsigned logarithm,
                                      uint64_t *workspace)
{
    if (!left_count || !right_count)
        return 0;
    fermat_plan_t plan;
    bool square = left == right && left_count == right_count;
    if (!plan_product(left_count, right_count, logarithm, square, &plan) || !output || !left || !right || !workspace)
        return SIZE_MAX;
    size_t span = plan.words + 1;
    uint64_t *a = workspace, *b = a + plan.positions * span;
    uint64_t *temporary = b + plan.positions * span, *wrapped = temporary + span;
    uint64_t *point_workspace = wrapped + span;
    import_blocks(a, left, left_count, &plan);
    forward(a, left_count, &plan, temporary, wrapped);
    if (!square) {
        import_blocks(b, right, right_count, &plan);
        forward(b, right_count, &plan, temporary, wrapped);
    }
    pointwise(a, square ? a : b, &plan, square, point_workspace, wrapped);
    inverse(a, &plan, temporary, wrapped);
    size_t count = left_count + right_count;
    memset(output, 0, count * sizeof(*output));
    for (size_t i = 0; i < plan.positions; ++i) {
        divide_transform_length(temporary, a + i * span, &plan);
        if (temporary[plan.words])
            abort();
        size_t used = normalised_count(temporary, plan.words), offset = i * plan.block;
        if (used) {
            if (offset >= count || used > count - offset)
                abort();
            numz_multiply_add_into(output + offset, count - offset, temporary, used);
        }
    }
    return count - (output[count - 1] == 0);
}

/* Select the private default split without allocating or retaining a plan. */
size_t numz_multiply_fft_fermat_workspace_words(size_t left_count, size_t right_count)
{
    return numz_multiply_fft_fermat_split_workspace_words(left_count, right_count, 0);
}

/* Each automatic split has increasing coefficient widths; include the last three-block reduction boundary too. */
size_t numz_multiply_fft_fermat_bound_workspace_words(size_t maximum_count)
{
    if (maximum_count > NUMZ_MULTIPLY_FFT_LIMIT)
        maximum_count = NUMZ_MULTIPLY_FFT_LIMIT;
    size_t bound = 0;
    for (unsigned logarithm = 3; logarithm <= 12; ++logarithm) {
        size_t lower = ((size_t)1 << (2 * (logarithm - 1))) / plan_balance[true] + 1;
        if (maximum_count < lower)
            break;
        size_t upper = logarithm == 12 ? maximum_count :
                           ((size_t)1 << (2 * logarithm)) / plan_balance[false];
        if (upper > maximum_count)
            upper = maximum_count;
        fermat_plan_t plan;
        if (!plan_product(upper, upper, logarithm, false, &plan))
            return SIZE_MAX;
        size_t scratch = plan.scratch;
        size_t words = plan.words - plan.words % 3;
        if (words) {
            size_t modular = numz_multiply_fft_fermat_mod_workspace_words(words);
            size_t current = numz_multiply_fft_fermat_mod_workspace_words(plan.words);
            if (modular > current)
                scratch += modular - current;
        }
        if (scratch > bound)
            bound = scratch;
    }
    return bound;
}

/* Keep the automatic developer entry aligned with the existing exact multiplication kernel contract. */
size_t numz_multiply_fft_fermat(uint64_t *output, const uint64_t *left, size_t left_count,
                                const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    return numz_multiply_fft_fermat_split(output, left, left_count, right, right_count, 0, workspace);
}
