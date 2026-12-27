/**
 * @file numz_multiply.c
 * @brief Independent recursive integer multiplication using bounded caller-owned workspace.
 *
 * Balanced products use Karatsuba's difference identity, keeping each middle
 * input within its original half-width even when adding the halves would carry.
 * Large supported balanced products use exact Fermat convolution. Smaller
 * four-by-two block products use exact five-product interpolation. Other unequal products
 * whose shorter operand fits the low half use two shifted recursive products.
 * Base cases delegate to the selected native or C word backend. Normalised span
 * lengths and cleared product gaps handle sparse and odd-length inputs without
 * reading uninitialised workspace. The owner can reuse spare destination storage
 * for workspace; this implementation allocates nothing. Equal even splits merge
 * both middle quadrants directly, sharing their common sum without a cross-term copy.
 * A separate controlled upper-product entry bounds its omitted lower triangle. Finite consumers
 * certify their requested rounding from both endpoints; ordinary integer products remain complete.
 */
#include <errno.h>
#include <stdlib.h>
#include <string.h>

#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_MULTIPLY_FFT_FERMAT_INTERNAL_ACCESS
#include "numz_multiply_fft_fermat.h"

/* Keep unbalanced products in recursive interpolation; the bounded transform's coefficient lengths stay smaller. */
static bool use_fft(size_t longer, size_t shorter)
{
    return longer >= NUMZ_MULTIPLY_FFT_WORDS && longer <= NUMZ_MULTIPLY_FFT_LIMIT &&
           shorter >= longer - longer / 4;
}

static size_t normalised_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

/* Each row keeps the boundary product's high word and every complete product above it.
 * The discarded boundary fraction is below one output unit, as is the complete lower row.
 * Summing these two strict bounds over count rows gives the independent 2*count enclosure. */
#if !defined(MARS_NUMZ_UPPER_PRODUCT_NATIVE)
void num_integer_product_upper_words(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count)
{
    output[0] = 0;
    for (size_t i = 0; i < count; ++i) {
        size_t first = count - 1 - i;
        uint64_t carry = first ? (uint64_t)(((unsigned __int128)left[i] * right[first - 1]) >> 64) : 0;
        size_t offset = 0;
        for (size_t j = first; j < count; ++j) {
            unsigned __int128 product = (unsigned __int128)left[i] * right[j] + output[offset] + carry;
            output[offset++] = (uint64_t)product;
            carry = product >> 64;
        }
        output[i + 1] = carry;
    }
}
#endif

/* Equal-length magnitude order requires inspecting the highest differing word. */
static bool magnitude_less(const uint64_t *left, size_t left_count, const uint64_t *right, size_t right_count)
{
    if (left_count != right_count)
        return left_count < right_count;
    size_t i = left_count;
    while (i && left[i - 1] == right[i - 1])
        --i;
    return i && left[i - 1] < right[i - 1];
}

/* Report the sign for product identities that need it, then subtract in magnitude order. */
size_t numz_multiply_difference(uint64_t *output, const uint64_t *left, size_t left_count,
                               const uint64_t *right, size_t right_count, bool *negative)
{
    *negative = magnitude_less(left, left_count, right, right_count);
    return *negative ? numz_words_sub_magnitude(output, right, left, right_count, left_count)
                     : numz_words_sub_magnitude(output, left, right, left_count, right_count);
}

static void zero_gap(uint64_t *output, size_t first, size_t count)
{
    if (first < count)
        memset(output + first, 0, (count - first) * sizeof(*output));
}

/* The middle quadrants share their original sum. Read both before publishing
 * either result, so the exact cross term never needs its own temporary span. */
static void merge_equal_halves(uint64_t *output, uint64_t *difference, size_t used, size_t half, bool add)
{
    zero_gap(difference, used, 2 * half);
    int64_t low_carry = 0, high_carry = 0;
    for (size_t i = 0; i < half; ++i) {
        __int128 common = (__int128)output[half + i] + output[2 * half + i];
        __int128 low = common + output[i] + low_carry;
        __int128 high = common + output[3 * half + i] + high_carry;
        if (add) {
            low += difference[i];
            high += difference[half + i];
        } else {
            low -= difference[i];
            high -= difference[half + i];
        }
        output[half + i] = (uint64_t)low;
        output[2 * half + i] = (uint64_t)high;
        low_carry = (int64_t)(low >> 64);
        high_carry = (int64_t)(high >> 64);
    }
    for (size_t i = 3 * half; high_carry && i < 4 * half; ++i) {
        __int128 value = (__int128)output[i] + high_carry;
        output[i] = (uint64_t)value;
        high_carry = (int64_t)(value >> 64);
    }
    for (size_t i = 2 * half; low_carry && i < 4 * half; ++i) {
        __int128 value = (__int128)output[i] + low_carry;
        output[i] = (uint64_t)value;
        low_carry = (int64_t)(value >> 64);
    }
    if (low_carry || high_carry)
        abort();
}

/* Add normalised borrowed spans for recursive evaluation and interpolation. */
size_t numz_multiply_add_spans(uint64_t *output, const uint64_t *left, size_t left_count,
                              const uint64_t *right, size_t right_count)
{
    if (left_count < right_count)
        return numz_words_add_magnitude(output, right, left, right_count, left_count);
    return numz_words_add_magnitude(output, left, right, left_count, right_count);
}

/* The product identity proves the sum fits its complete output span. Bound
 * propagation explicitly so an invalid internal carry cannot cross that span. */
void numz_multiply_add_into(uint64_t *output, size_t output_count, const uint64_t *input, size_t input_count)
{
    if (!input_count)
        return;
    uint64_t carry = numz_words_add(output, output, input, input_count);
    for (size_t i = input_count; carry && i < output_count; ++i) {
        uint64_t word = output[i] + 1;
        output[i] = word;
        carry = word == 0;
    }
}

/* Append guard_words-1 zero low words to each input conceptually, with B=2^64.
 * With N=count+guard_words-1, k=3*floor(N/4), l=N-k, retain the complete k-by-k high product and
 * both l-by-l outer corners. Their offsets meet at output word zero after division by B^(N-1).
 * Each omitted middle/low rectangle is below one B in that output scale; the omitted low square
 * and truncated complete block add less than two units. The two short-corner errors total below
 * 4*l units. Thus the complete lower approximation's deficit is below 2*B+4*l+2 < 3*B.
 * Dropping the conceptual zero words needs only the low l-word copies; high blocks stay borrowed. */
bool num_integer_product_block_upper_words(uint64_t *output, const uint64_t *left,
                                            const uint64_t *right, size_t count, unsigned guard_words)
{
    size_t zeros = guard_words - 1, expanded = count + zeros;
    size_t high = 3 * (expanded / 4), low = expanded - high;
    bool square = left == right;
    size_t needed = square ? numz_square_workspace_words(high) : numz_multiply_workspace_words(high, high);
    if (needed == SIZE_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    uint64_t workspace[needed ? needed : 1], product[2 * high];
    uint64_t left_low[low], right_low[low], corner[low + 1];
    memset(product, 0, 2 * high * sizeof(*product));
    if (square)
        (void)numz_multiply_square(product, left + low - zeros, high, workspace);
    else
        (void)numz_multiply_words(product, left + low - zeros, high, right + low - zeros, high, workspace);
    memcpy(output, product + high - low - 1, (count + guard_words) * sizeof(*output));
    memset(left_low, 0, zeros * sizeof(*left_low));
    memcpy(left_low + zeros, left, (low - zeros) * sizeof(*left_low));
    if (square) {
        /* The retained triangle and each truncated boundary product are symmetric in their operands.
         * Both square corners are therefore identical, including their bounded omitted terms. */
        num_integer_product_upper_words(corner, left + high - zeros, left_low, low);
        numz_multiply_add_into(output, count + guard_words, corner, low + 1);
    } else {
        memset(right_low, 0, zeros * sizeof(*right_low));
        memcpy(right_low + zeros, right, (low - zeros) * sizeof(*right_low));
        num_integer_product_upper_words(corner, left + high - zeros, right_low, low);
        numz_multiply_add_into(output, count + guard_words, corner, low + 1);
        num_integer_product_upper_words(corner, left_low, right + high - zeros, low);
    }
    numz_multiply_add_into(output, count + guard_words, corner, low + 1);
    return true;
}

/* Bound each level's local workspace and every possible smaller convolution or recursive child. */
size_t numz_multiply_workspace_words(size_t left_count, size_t right_count)
{
    size_t count = left_count > right_count ? left_count : right_count;
    size_t shorter = left_count < right_count ? left_count : right_count;
    if (shorter < NUMZ_MULTIPLY_RECURSIVE_WORDS)
        return 0;
    size_t words = 0, bound = 0;
    while (count >= NUMZ_MULTIPLY_RECURSIVE_WORDS) {
        if (count >= NUMZ_MULTIPLY_FFT_WORDS) {
            size_t transform = numz_multiply_fft_fermat_bound_workspace_words(count);
            if (transform == SIZE_MAX || transform > SIZE_MAX - words)
                return SIZE_MAX;
            if (words + transform > bound)
                bound = words + transform;
        }
        size_t capacity = count / 2 + count % 2 + 1;
        if (capacity > SIZE_MAX / 4)
            return SIZE_MAX;
        size_t local = capacity * 4;
        if (count >= NUMZ_MULTIPLY_TOOM3_WORDS) {
            size_t third = count / 3 + (count % 3 != 0) + 2;
            if (third > (SIZE_MAX - 10) / 12)
                return SIZE_MAX;
            if (12 * third + 10 > local)
                local = 12 * third + 10;
        }
        if (count >= NUMZ_MULTIPLY_TOOM42_WORDS) {
            size_t block_capacity = count / 4 + (count % 4 != 0) + 1;
            if (block_capacity > SIZE_MAX / 9)
                return SIZE_MAX;
            if (block_capacity * 9 > local)
                local = block_capacity * 9;
        }
        if (count >= NUMZ_MULTIPLY_TOOM6_WORDS) {
            size_t sixth = count / 6 + (count % 6 != 0) + 2;
            if (sixth > (SIZE_MAX - 18) / 20)
                return SIZE_MAX;
            if (20 * sixth + 18 > local)
                local = 20 * sixth + 18;
        }
        if (words > SIZE_MAX - local)
            return SIZE_MAX;
        words += local;
        count = capacity;
    }
    return words > bound ? words : bound;
}

/* Bound square recursion independently so ordinary product crossover/storage choices are unchanged. */
size_t numz_square_workspace_words(size_t count)
{
    if (count >= NUMZ_SQUARE_TOOM3_WORDS)
        return numz_multiply_workspace_words(count, count);
    size_t words = 0;
    while (count >= NUMZ_SQUARE_RECURSIVE_WORDS) {
        size_t capacity = count / 2 + count % 2 + 1;
        if (capacity > SIZE_MAX / 4 || words > SIZE_MAX - 4 * capacity)
            return SIZE_MAX;
        words += 4 * capacity;
        /* The cross term needs spare storage; each recursive square's INPUT
         * is still at most half-width, including the absolute difference. */
        count = capacity - 1;
    }
    return words;
}

/* The small public dispatcher checks empty/base cases before this larger recursive frame is entered. */
static __attribute__((noinline, flatten)) size_t multiply_recursive(uint64_t *output, const uint64_t *left, size_t left_count,
                                                         const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    if (use_fft(left_count, right_count))
        return numz_multiply_fft_fermat(output, left, left_count, right, right_count, workspace);
    size_t block = left_count / 4 + (left_count % 4 != 0);
    size_t third = numz_multiply_toom3_block_words(left_count);
    size_t sixth = left_count / 6 + (left_count % 6 != 0);
    if (left_count >= NUMZ_MULTIPLY_TOOM6_WORDS && right_count > 5 * sixth)
        return numz_multiply_toom6(output, left, left_count, right, right_count, workspace);
    if (left_count >= NUMZ_MULTIPLY_TOOM3_WORDS && right_count > 2 * third)
        return numz_multiply_toom3(output, left, left_count, right, right_count, workspace);
    if (left_count >= NUMZ_MULTIPLY_TOOM42_WORDS && left_count > 3 * block &&
        right_count > block && right_count <= 2 * block)
        return numz_multiply_toom42(output, left, left_count, right, right_count, workspace);
    size_t count = left_count + right_count;
    size_t half = left_count / 2 + left_count % 2;
    size_t capacity = half + 1;
    uint64_t *child_workspace = workspace + 4 * capacity;
    size_t low_left = normalised_count(left, half);
    if (right_count <= half) {
        size_t low = numz_multiply_words(output, left, low_left, right, right_count, child_workspace);
        zero_gap(output, low, half);
        size_t high = numz_multiply_words(workspace, left + half, left_count - half,
                                          right, right_count, child_workspace);
        /* The shorter operand fits within half words. Its upper overlap has
         * at most right_count words, while the normalised high product has
         * at least that many. Add only the overlap, then copy the untouched tail. */
        size_t overlap = low > half ? low - half : 0;
        size_t combined = numz_words_add_magnitude(output + half, workspace, output + half, high, overlap);
        size_t used = half + combined;
        zero_gap(output, used, count);
        return used;
    }
    size_t low_right = normalised_count(right, half);
    size_t low = numz_multiply_words(output, left, low_left, right, low_right, child_workspace);
    zero_gap(output, low, 2 * half);
    size_t high = numz_multiply_words(output + 2 * half, left + half, left_count - half,
                                      right + half, right_count - half, child_workspace);
    zero_gap(output + 2 * half, high, count - 2 * half);
    uint64_t *left_difference = workspace;
    uint64_t *right_difference = left_difference + capacity;
    uint64_t *middle = right_difference + capacity;
    bool negative_left, negative_right;
    size_t difference_left = numz_multiply_difference(left_difference, left, low_left,
                                                       left + half, left_count - half, &negative_left);
    size_t difference_right = numz_multiply_difference(right_difference, right, low_right,
                                                        right + half, right_count - half, &negative_right);
    size_t middle_count = numz_multiply_words(middle, left_difference, difference_left,
                                              right_difference, difference_right, child_workspace);
    if (left_count == 2 * half && right_count == left_count) {
        merge_equal_halves(output, middle, middle_count, half, negative_left != negative_right);
        return count - (output[count - 1] == 0);
    }
    /* The differences are dead: reuse their contiguous span for c0+c2, then
     * subtract the signed difference product to obtain the non-negative cross term. */
    size_t cross_count = numz_multiply_add_spans(workspace, output, low, output + 2 * half, high);
    if (negative_left != negative_right)
        cross_count = numz_multiply_add_spans(workspace, workspace, cross_count, middle, middle_count);
    else
        cross_count = numz_words_sub_magnitude(workspace, workspace, middle, cross_count, middle_count);
    numz_multiply_add_into(output + half, count - half, workspace, cross_count);
    return count - (output[count - 1] == 0);
}

/* Recombine independently evaluated products, keeping the recursive frame out of every base-case call. */
size_t numz_multiply_words(uint64_t *output, const uint64_t *left, size_t left_count,
                           const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    if (!left_count || !right_count)
        return 0;
    if (left_count < right_count)
        return numz_multiply_words(output, right, right_count, left, left_count, workspace);
    if (right_count < NUMZ_MULTIPLY_RECURSIVE_WORDS)
        return left_count + right_count - (numz_words_mul(output, left, left_count, right, right_count) == 0);
    return multiply_recursive(output, left, left_count, right, right_count, workspace);
}

/* Keep the recursive frame and its sign inspection out of every small square. */
static __attribute__((noinline, flatten)) size_t square_recursive(uint64_t *output, const uint64_t *input,
                                                       size_t count, uint64_t *workspace)
{
    size_t half = count / 2 + count % 2;
    size_t capacity = half + 1;
    uint64_t *child_workspace = workspace + 4 * capacity;
    size_t low_count = normalised_count(input, half);
    size_t low = numz_multiply_square(output, input, low_count, child_workspace);
    zero_gap(output, low, 2 * half);
    size_t high = numz_multiply_square(output + 2 * half, input + half, count - half, child_workspace);
    zero_gap(output + 2 * half, high, 2 * count - 2 * half);
    /* Squaring removes the difference's sign. Select its order directly without
     * creating an addressed sign object in every recursive frame. */
    size_t difference = magnitude_less(input, low_count, input + half, count - half)
                            ? numz_words_sub_magnitude(workspace, input + half, input, count - half, low_count)
                            : numz_words_sub_magnitude(workspace, input, input + half, low_count, count - half);
    uint64_t *middle = workspace + 2 * capacity;
    size_t middle_count = numz_multiply_square(middle, workspace, difference, child_workspace);
    if (count == 2 * half) {
        merge_equal_halves(output, middle, middle_count, half, false);
        return 2 * count - (output[2 * count - 1] == 0);
    }
    size_t cross = numz_multiply_add_spans(workspace, output, low, output + 2 * half, high);
    cross = numz_words_sub_magnitude(workspace, workspace, middle, cross, middle_count);
    numz_multiply_add_into(output + half, 2 * count - half, workspace, cross);
    return 2 * count - (output[2 * count - 1] == 0);
}

/* Dispatch empty/base squares before entering the larger recursive recombination frame. */
size_t numz_multiply_square(uint64_t *output, const uint64_t *input, size_t count, uint64_t *workspace)
{
    if (!count)
        return 0;
    if (count < NUMZ_SQUARE_RECURSIVE_WORDS)
        return 2 * count - (numz_words_square(output, input, count) == 0);
    if (use_fft(count, count))
        return numz_multiply_fft_fermat(output, input, count, input, count, workspace);
    if (count >= NUMZ_SQUARE_TOOM6_WORDS)
        return numz_multiply_toom6(output, input, count, input, count, workspace);
    if (count >= NUMZ_SQUARE_TOOM3_WORDS)
        return numz_multiply_toom3(output, input, count, input, count, workspace);
    return square_recursive(output, input, count, workspace);
}
