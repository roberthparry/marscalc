/**
 * @file numz_multiply_toom.c
 * @brief Exact Toom-3, Toom-4x2 and Toom-6 evaluation and interpolation.
 *
 * The multiplication dispatcher chooses these related recursive schemes.
 * Each uses borrowed bounded scratch, signed evaluations and exact small
 * divisions. Native doubled subtraction shares its carry-preserving word pass.
 * Product and square cutovers differ; three-way evaluation uses an odd block width
 * so carry extensions can use even recursive merges. The native basecase and FFT
 * implementations remain separate. All interpolation schemes share block-wise
 * recomposition, writing each overlap once through the selected word addition kernel.
 */
#include <stdlib.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"

/*
 * Independent balanced three-way integer products with exact five-point interpolation.
 *
 * Radix-polynomial operands are evaluated at zero, one, minus one, two and
 * infinity. Signed point products are interpolated into five non-negative
 * coefficient magnitudes. Exact halving and division by three avoid numerical
 * approximations. Output, point products and recursive scratch remain caller-owned.
 */
static size_t normalised_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

/* Reuse v(1): v(2)=2*(v(1)+a2)-a0. Native word operations retain all carries. */
static size_t evaluate_two_from_one(uint64_t *output, const uint64_t *input, size_t count,
                                    size_t block, size_t plus_count)
{
    size_t used = numz_multiply_add_spans(output, output, plus_count, input + 2 * block, count - 2 * block);
    if (used < block)
        memset(output + used, 0, (block - used) * sizeof(*output));
    uint64_t high = used > block ? output[block] : 0;
    int64_t carry = numz_words_twice_sub(output, input, block);
    output[block] = 2 * high + carry;
    return normalised_count(output, block + 1);
}

/* Form the common even part once, then share the native sum/difference packet.
 * The extra word makes the sign exact; a negative value is converted in place. */
static size_t toom3_evaluate_pair(uint64_t *plus, uint64_t *minus, const uint64_t *input, size_t count, size_t block,
                             size_t *minus_count, bool *negative)
{
    size_t used = numz_multiply_add_spans(plus, input, block, input + 2 * block, count - 2 * block);
    if (used <= block)
        memset(plus + used, 0, (block + 1 - used) * sizeof(*plus));
    uint64_t high = plus[block], flags = numz_words_butterfly(plus, input + block, minus, block);
    plus[block] = high + (flags & 1);
    minus[block] = high - (flags >> 1);
    *negative = (minus[block] >> 63) != 0;
    if (*negative)
        numz_words_negate(minus, minus, block + 1, 0);
    *minus_count = normalised_count(minus, block + 1);
    return normalised_count(plus, block + 1);
}

typedef uint64_t (*halved_combine_t)(uint64_t *, const uint64_t *, const uint64_t *, size_t);

static const halved_combine_t halved_combiners[] = {
    [false] = numz_words_add_halve,
    [true]  = numz_words_sub_halve,
};

/* Both operands are writable point-product buffers with capacity for the larger
 * span. Pad only their discarded high tails, then combine and halve in one pass.
 * Endpoint coefficients are borrowed and never enter this buffer-reuse helper. */
static size_t combine_halves(uint64_t *output, uint64_t *left, size_t left_count,
                              uint64_t *right, size_t right_count, bool subtract)
{
    size_t count = left_count > right_count ? left_count : right_count;
    if (left_count < count)
        memset(left + left_count, 0, (count - left_count) * sizeof(*left));
    if (right_count < count)
        memset(right + right_count, 0, (count - right_count) * sizeof(*right));
    if (halved_combiners[subtract](output, left, right, count))
        abort();
    return normalised_count(output, count);
}

/* Subtract an exact non-negative shifted coefficient without materialising the scaled input. */
static size_t subtract_scaled(uint64_t *output, size_t count, const uint64_t *input, size_t used, unsigned shift)
{
    if (shift == 1) {
        uint64_t carry = numz_words_sub_twice(output, input, used);
        for (size_t i = used; carry && i < count; ++i) {
            uint64_t old = output[i];
            output[i] = old - carry;
            carry = old < carry;
        }
        if (carry)
            abort();
        return normalised_count(output, count);
    }
    uint64_t borrow = 0, carry = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t value = i < used ? input[i] : 0;
        uint64_t scaled = shift ? (value << shift) | carry : value;
        carry = shift ? value >> (64 - shift) : 0;
        uint64_t old = output[i], difference = old - scaled;
        output[i] = difference - borrow;
        borrow = (old < scaled) | (difference < borrow);
    }
    if (borrow || carry)
        abort();
    return normalised_count(output, count);
}

/* Add the shared full block through the selected word kernel. A coefficient's
 * extra high word is small; repair that incoming increment over its bounded prefix. */
static uint64_t add_coefficient_block(uint64_t *output, const uint64_t *left, const uint64_t *right,
                                      size_t count, uint64_t increment)
{
    uint64_t carry = numz_words_add(output, left, right, count);
    for (size_t i = 0; increment && i < count; ++i) {
        uint64_t old = output[i];
        output[i] = old + increment;
        increment = output[i] < old;
    }
    return carry + increment;
}

/* Neighbouring polynomial coefficients overlap by one block. Publish that common
 * block once, rather than repeatedly adding whole two-block coefficients to output. */
static void recompose_coefficients(uint64_t *output, size_t count, uint64_t **points, const size_t *lengths,
                                    size_t interior, size_t block)
{
    for (unsigned j = 0; j < interior; ++j)
        if (lengths[j] < 2 * block + 1)
            memset(points[j] + lengths[j], 0, (2 * block + 1 - lengths[j]) * sizeof(uint64_t));
    uint64_t carry = 0;
    for (unsigned j = 1; j <= interior; ++j) {
        const uint64_t *low = points[j - 1], *high = j == 1 ? output + block : points[j - 2] + block;
        uint64_t *destination = output + j * block;
        carry = add_coefficient_block(destination, low, high, block, carry);
        if (j > 1)
            carry += points[j - 2][2 * block];
    }
    size_t tail = count - (interior + 1) * block, width = tail < block ? tail : block;
    uint64_t *last = output + (interior + 1) * block;
    carry = add_coefficient_block(last, last, points[interior - 1] + block, width, carry);
    carry += points[interior - 1][2 * block];
    for (size_t i = width; carry && i < tail; ++i) {
        __uint128_t value = (__uint128_t)last[i] + carry;
        last[i] = (uint64_t)value;
        carry = (uint64_t)(value >> 64);
    }
    if (carry)
        abort();
}

/* Interpolate p0..p4 from v(0), v(1), v(-1), v(2), v(infinity), retaining exact signs. */
size_t numz_multiply_toom3(uint64_t *output, const uint64_t *left, size_t left_count,
                          const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    bool square = left == right && left_count == right_count;
    size_t block = numz_multiply_toom3_block_words(left_count);
    size_t capacity = block + 2;
    size_t product_capacity = 2 * capacity + 2, count = left_count + right_count;
    uint64_t *a = workspace, *b = a + capacity, *one = b + capacity, *minus = one + product_capacity;
    uint64_t *two = minus + product_capacity, *recursive = two + product_capacity;
    uint64_t *minus_a = two, *minus_b = two + capacity;
    size_t n0 = normalised_count(left, block);
    size_t p0 = square ? numz_multiply_square(output, left, n0, recursive) :
                         numz_multiply_words(output, left, n0, right, normalised_count(right, block), recursive);
    if (p0 < 2 * block)
        memset(output + p0, 0, (2 * block - p0) * sizeof(*output));
    size_t p4 = square ? numz_multiply_square(output + 4 * block, left + 2 * block, left_count - 2 * block, recursive) :
                         numz_multiply_words(output + 4 * block, left + 2 * block, left_count - 2 * block,
                                             right + 2 * block, right_count - 2 * block, recursive);
    size_t minus_left, minus_right;
    bool negative_a, negative_b;
    size_t na = toom3_evaluate_pair(a, minus_a, left, left_count, block, &minus_left, &negative_a);
    size_t nb = square ? na : toom3_evaluate_pair(b, minus_b, right, right_count, block, &minus_right, &negative_b);
    size_t n1 = square ? numz_multiply_square(one, a, na, recursive) :
                         numz_multiply_words(one, a, na, b, nb, recursive);
    size_t nm = square ? numz_multiply_square(minus, minus_a, minus_left, recursive) :
                         numz_multiply_words(minus, minus_a, minus_left, minus_b, minus_right, recursive);
    bool negative = !square && (negative_a != negative_b);
    na = evaluate_two_from_one(a, left, left_count, block, na);
    nb = square ? na : evaluate_two_from_one(b, right, right_count, block, nb);
    size_t n2 = square ? numz_multiply_square(two, a, na, recursive) :
                         numz_multiply_words(two, a, na, b, nb, recursive);

    /* s=(v2-vminus)/3=p1+p2+3p3+5p4, e=v1-p0=p1+p2+p3+p4,
     * and d=(v1-vminus)/2=p1+p3. Every subtraction below is non-negative. */
    n2 = negative ? numz_multiply_add_spans(two, two, n2, minus, nm) :
                    numz_words_sub_magnitude(two, two, minus, n2, nm);
    n2 = numz_multiply_divide_three_exact(two, n2);
    size_t no = combine_halves(minus, one, n1, minus, nm, !negative); /* p1+p3 */
    size_t nmid = numz_words_sub_magnitude(one, one, output, n1, p0);
    n2 = combine_halves(two, two, n2, one, nmid, true);
    n2 = subtract_scaled(two, n2, output + 4 * block, p4, 1); /* p3 */
    nmid = numz_words_sub_magnitude(one, one, minus, nmid, no);
    nmid = numz_words_sub_magnitude(one, one, output + 4 * block, nmid, p4); /* p2 */
    no = numz_words_sub_magnitude(minus, minus, two, no, n2); /* p1 */
    uint64_t *points[] = {minus, one, two};
    const size_t lengths[] = {no, nmid, n2};
    recompose_coefficients(output, count, points, lengths, 3, block);
    return count - (output[count - 1] == 0);
}

/*
 * Exact five-product interpolation for a four-block by two-block integer product.
 *
 * The recursive dispatcher selects this method only for sufficiently large unequal
 * normalised magnitudes. Evaluation at zero, one, minus one, two and infinity
 * replaces six half-size Karatsuba products with five quarter-size products.
 * Signed evaluation at minus one uses unsigned magnitudes and a separate sign;
 * interpolation requires exact divisions by two and three only. All digit buffers
 * are borrowed from the caller's bounded workspace; interpolation allocates no
 * storage and uses exact integer arithmetic throughout.
 */
static size_t trim_block(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

/* The caller provides one spare word and a shift strictly between zero and 64 bits. */
static size_t shift_copy(uint64_t *output, const uint64_t *input, size_t count, unsigned bits)
{
    uint64_t carry = numz_shift_left_words(output, input, count, bits);
    if (carry)
        output[count++] = carry;
    return count;
}

/* Horner evaluation needs 2*x+y. Fuse the shift and addition without a temporary
 * copy or a second traversal; a carry may be zero, one or two. Exact aliases are safe. */
static size_t twice_add(uint64_t *output, const uint64_t *left, size_t left_count,
                         const uint64_t *right, size_t right_count)
{
    size_t common = left_count < right_count ? left_count : right_count;
    uint64_t carry = 0;
    size_t i = 0;
    for (; i < common; ++i) {
        __uint128_t sum = ((__uint128_t)left[i] << 1) + right[i] + carry;
        output[i] = (uint64_t)sum;
        carry = (uint64_t)(sum >> 64);
    }
    for (; i < left_count; ++i) {
        __uint128_t sum = ((__uint128_t)left[i] << 1) + carry;
        output[i] = (uint64_t)sum;
        carry = (uint64_t)(sum >> 64);
    }
    for (; i < right_count; ++i) {
        __uint128_t sum = (__uint128_t)right[i] + carry;
        output[i] = (uint64_t)sum;
        carry = (uint64_t)(sum >> 64);
    }
    if (carry)
        output[i++] = carry;
    return i;
}

/* Evaluation identities prove evenness; a non-zero discarded bit signals an internal arithmetic defect. */
static size_t halve_exact(uint64_t *words, size_t count)
{
    uint64_t carry = 0;
    for (size_t i = count; i; --i) {
        uint64_t word = words[i - 1];
        words[i - 1] = (word >> 1) | carry;
        carry = word << 63;
    }
    if (carry)
        abort();
    return trim_block(words, count);
}

/* Interpolate non-negative coefficient magnitudes, then add their shifted contributions into the full product. */
size_t numz_multiply_toom42(uint64_t *output, const uint64_t *left, size_t left_count,
                           const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    size_t count = left_count + right_count;
    size_t block = left_count / 4 + (left_count % 4 != 0);
    size_t capacity = block + 1;
    const uint64_t *a1 = left + block;
    const uint64_t *a2 = left + 2 * block;
    const uint64_t *a3 = left + 3 * block;
    size_t a0_count = trim_block(left, block);
    size_t a1_count = trim_block(a1, block);
    size_t a2_count = trim_block(a2, block);
    size_t a3_count = left_count - 3 * block;
    size_t b_low = trim_block(right, block);
    size_t b_high = right_count - block;

    uint64_t *at_one = workspace;
    uint64_t *at_minus = workspace + 2 * capacity;
    uint64_t *at_two = workspace + 4 * capacity;
    uint64_t *eval_left = workspace + 6 * capacity;
    uint64_t *eval_right = workspace + 7 * capacity;
    uint64_t *alternate = workspace + 8 * capacity;
    uint64_t *child_workspace = workspace + 9 * capacity;

    size_t low = numz_multiply_words(output, left, a0_count, right, b_low, child_workspace);
    if (low < 2 * block)
        memset(output + low, 0, (2 * block - low) * sizeof(*output));
    size_t high = numz_multiply_words(output + 4 * block, a3, a3_count, right + block, b_high, child_workspace);
    if (4 * block + high < count)
        memset(output + 4 * block + high, 0, (count - 4 * block - high) * sizeof(*output));

    size_t even = numz_multiply_add_spans(eval_left, left, a0_count, a2, a2_count);
    size_t odd = numz_multiply_add_spans(alternate, a1, a1_count, a3, a3_count);
    size_t eval_a = numz_multiply_add_spans(at_two, eval_left, even, alternate, odd);
    size_t eval_b = numz_multiply_add_spans(eval_right, right, b_low, right + block, b_high);
    size_t one_count = numz_multiply_words(at_one, at_two, eval_a, eval_right, eval_b, child_workspace);

    bool negative_a, negative_b;
    eval_a = numz_multiply_difference(eval_left, eval_left, even, alternate, odd, &negative_a);
    eval_b = numz_multiply_difference(eval_right, right, b_low, right + block, b_high, &negative_b);
    size_t minus_count = numz_multiply_words(at_minus, eval_left, eval_a, eval_right, eval_b, child_workspace);

    eval_a = twice_add(eval_left, a3, a3_count, a2, a2_count);
    eval_a = twice_add(eval_left, eval_left, eval_a, a1, a1_count);
    eval_a = twice_add(eval_left, eval_left, eval_a, left, a0_count);
    eval_b = twice_add(eval_right, right + block, b_high, right, b_low);
    size_t two_count = numz_multiply_words(at_two, eval_left, eval_a, eval_right, eval_b, child_workspace);

    /* D = (v(1) - v(-1))/2 = c1+c3; then S = v(1)-D = c0+c2+c4. */
    minus_count = combine_halves(at_minus, at_one, one_count, at_minus, minus_count, negative_a == negative_b);
    one_count = numz_words_sub_magnitude(at_one, at_one, at_minus, one_count, minus_count);
    one_count = numz_words_sub_magnitude(at_one, at_one, output, one_count, low);
    one_count = numz_words_sub_magnitude(at_one, at_one, output + 4 * block, one_count, high);

    /* ((v(2)-c0)/2 - 8*c4 - D - 2*c2)/3 = c3. The two evaluation buffers now form one wider span. */
    two_count = numz_words_sub_magnitude(at_two, at_two, output, two_count, low);
    two_count = halve_exact(at_two, two_count);
    size_t scaled = shift_copy(eval_left, output + 4 * block, high, 3);
    two_count = numz_words_sub_magnitude(at_two, at_two, eval_left, two_count, scaled);
    two_count = numz_words_sub_magnitude(at_two, at_two, at_minus, two_count, minus_count);
    scaled = shift_copy(eval_left, at_one, one_count, 1);
    two_count = numz_words_sub_magnitude(at_two, at_two, eval_left, two_count, scaled);
    two_count = numz_multiply_divide_three_exact(at_two, two_count);
    minus_count = numz_words_sub_magnitude(at_minus, at_minus, at_two, minus_count, two_count);

    uint64_t *points[] = {at_minus, at_one, at_two};
    const size_t lengths[] = {minus_count, one_count, two_count};
    recompose_coefficients(output, count, points, lengths, 3, block);
    return count - (output[count - 1] == 0);
}

/*
 * Exact six-way integer products using eleven polynomial evaluations.
 *
 * Evaluation at zero, plus/minus one through four, a scaled half, and infinity
 * determines the eleven coefficients. Positive Newton differences recover the
 * even coefficients; an exact rational inverse recovers the odd coefficients. Signed carries retain complete integer
 * numerators; powers of two and modular inverses divide their proved factors.
 * Positive evaluation weights use unsigned wide products; only the symmetric
 * differences and their carries require signed arithmetic. Point buffers are
 * disjoint from the interpolation metadata throughout each inverse transform.
 * Caller-owned storage contains all evaluations, products and recursive scratch.
 */
static const uint64_t pair_coefficients[4][6] = {
    {1, 1, 1, 1, 1, 1},
    {1, 2, 4, 8, 16, 32},
    {1, 3, 9, 27, 81, 243},
    {1, 4, 16, 64, 256, 1024},
};

static size_t normalised(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

/* Scale the half-point polynomial by 32 before multiplication, using exact shifts. */
static size_t evaluate_half(uint64_t *output, const uint64_t *input, size_t count, size_t block)
{
    uint64_t carry = 0;
    for (size_t i = 0; i < block; ++i) {
        __uint128_t value = ((__uint128_t)input[i] << 5) + ((__uint128_t)input[block + i] << 4) +
                            ((__uint128_t)input[2 * block + i] << 3) + ((__uint128_t)input[3 * block + i] << 2) +
                            ((__uint128_t)input[4 * block + i] << 1) + carry;
        if (5 * block + i < count)
            value += input[5 * block + i];
        output[i] = (uint64_t)value;
        carry = (uint64_t)(value >> 64);
    }
    output[block] = carry;
    return normalised(output, block + 1);
}

/* Share the six block loads and five weighted terms at each symmetric pair. */
static size_t toom6_evaluate_pair(uint64_t *plus, uint64_t *minus, const uint64_t *input, size_t count, size_t block,
                             unsigned point, size_t *minus_count, bool *negative)
{
    const uint64_t *factors = pair_coefficients[point];
    uint64_t plus_carry = 0;
    int64_t minus_carry = 0;
    for (size_t i = 0; i < block; ++i) {
        __uint128_t even = input[i] + (__uint128_t)input[2 * block + i] * factors[2] +
                           (__uint128_t)input[4 * block + i] * factors[4];
        __uint128_t odd = (__uint128_t)input[block + i] * factors[1] +
                          (__uint128_t)input[3 * block + i] * factors[3];
        if (5 * block + i < count)
            odd += (__uint128_t)input[5 * block + i] * factors[5];
        __uint128_t sum = even + odd + plus_carry;
        __int128 difference = (__int128)even - (__int128)odd + minus_carry;
        plus[i] = (uint64_t)sum;
        minus[i] = (uint64_t)difference;
        plus_carry = (uint64_t)(sum >> 64);
        minus_carry = (int64_t)(difference >> 64);
    }
    plus[block] = plus_carry;
    minus[block] = (uint64_t)minus_carry;
    *negative = minus_carry < 0;
    if (*negative)
        numz_words_negate(minus, minus, block + 1, 0);
    *minus_count = normalised(minus, block + 1);
    return normalised(plus, block + 1);
}

/* Exact division consumes the next original word before overwriting this quotient word. */
static size_t divide_exact(uint64_t *words, size_t count, unsigned shift, uint64_t divisor, uint64_t inverse)
{
    if (words[0] & (((uint64_t)1 << shift) - 1))
        abort();
    /* A power-of-two quotient uses the same bounded alias-safe shift as ordinary integer arithmetic. */
    if (divisor == 1) {
        if (shift)
            numz_shift_right_words_discard(words, words, count, shift);
        return normalised(words, count);
    }
    uint64_t carry = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t word = shift ? (words[i] >> shift) | (words[i + 1] << (64 - shift)) : words[i];
        uint64_t q = (word - carry) * inverse;
        carry = (uint64_t)(((__uint128_t)q * divisor) >> 64) + (word < carry);
        words[i] = q;
    }
    if (carry)
        abort();
    return normalised(words, count);
}

/* Separate even and odd coefficients at each symmetric point before interpolation. */
static void form_pair(uint64_t *even, size_t *ne, uint64_t *odd, size_t *no, bool negative,
                        const uint64_t *zero, size_t n0, const uint64_t *infinity, size_t n10, unsigned point)
{
    static const uint64_t top_factors[] = {2, 2048, 118098, 2097152};
    size_t count = *ne > *no ? *ne : *no;
    if (n0 > count)
        count = n0;
    if (n10 > count)
        count = n10;
    size_t old_even = *ne, old_odd = *no;
    int64_t ce = 0, co = 0;
    for (size_t i = 0; i < count; ++i) {
        __int128 a = i < old_even ? even[i] : 0, b = i < old_odd ? odd[i] : 0;
        __uint128_t v0 = i < n0 ? zero[i] : 0, v10 = i < n10 ? infinity[i] : 0;
        if (negative)
            b = -b;
        __int128 e = a + b - (__int128)(2 * v0 + top_factors[point] * v10) + ce;
        __int128 o = a - b + co;
        even[i] = (uint64_t)e;
        odd[i] = (uint64_t)o;
        ce = (int64_t)(e >> 64);
        co = (int64_t)(o >> 64);
    }
    if (ce < 0 || co < 0)
        abort();
    even[count] = (uint64_t)ce;
    odd[count] = (uint64_t)co;
    even[count + 1] = odd[count + 1] = 0;
    *ne = count + (ce != 0);
    *no = count + (co != 0);
    static const unsigned even_shifts[] = {1, 3, 1, 5}, odd_shifts[] = {1, 2, 1, 3};
    *ne = divide_exact(even, *ne, even_shifts[point], point == 2 ? 9 : 1,
                        point == 2 ? UINT64_C(0x8e38e38e38e38e39) : 1);
    *no = divide_exact(odd, *no, odd_shifts[point], point == 2 ? 3 : 1,
                        point == 2 ? UINT64_C(0xaaaaaaaaaaaaaaab) : 1);
}

/* Non-negative coefficient polynomials have non-negative divided differences at increasing positive nodes. */
static size_t difference_quotient(uint64_t *output, size_t count, const uint64_t *input, size_t used,
                                  unsigned shift, uint64_t divisor, uint64_t inverse)
{
    count = numz_words_sub_magnitude(output, output, input, count, used);
    output[count] = 0;
    return divide_exact(output, count, shift, divisor, inverse);
}

/* Subtract a proved smaller positive coefficient multiple, retaining only the significant carry span. */
static size_t subtract_multiple(uint64_t *output, size_t count, const uint64_t *input, size_t used, uint64_t factor)
{
    uint64_t carry = 0;
    for (size_t i = 0; i < used; ++i) {
        __uint128_t product = (__uint128_t)input[i] * factor + carry;
        uint64_t low = (uint64_t)product, word = output[i];
        output[i] = word - low;
        carry = (uint64_t)(product >> 64) + (word < low);
    }
    for (size_t i = used; carry; ++i) {
        if (i == count)
            abort();
        uint64_t word = output[i];
        output[i] = word - carry;
        carry = word < carry;
    }
    return normalised(output, count);
}

/* Newton differences at 1,4,9,16 avoid four dense rational inverse rows and their large weighted sums. */
static void interpolate_even(uint64_t **restrict points, size_t *restrict lengths)
{
    lengths[6] = difference_quotient(points[6], lengths[6], points[4], lengths[4], 0, 7,
                                    UINT64_C(0x6db6db6db6db6db7));
    lengths[4] = difference_quotient(points[4], lengths[4], points[2], lengths[2], 0, 5,
                                    UINT64_C(0xcccccccccccccccd));
    lengths[2] = difference_quotient(points[2], lengths[2], points[0], lengths[0], 0, 3,
                                    UINT64_C(0xaaaaaaaaaaaaaaab));
    lengths[6] = difference_quotient(points[6], lengths[6], points[4], lengths[4], 2, 3,
                                    UINT64_C(0xaaaaaaaaaaaaaaab));
    lengths[4] = difference_quotient(points[4], lengths[4], points[2], lengths[2], 3, 1, 1);
    lengths[6] = difference_quotient(points[6], lengths[6], points[4], lengths[4], 0, 15,
                                    UINT64_C(0xeeeeeeeeeeeeeeef));
    lengths[4] = subtract_multiple(points[4], lengths[4], points[6], lengths[6], 14);
    lengths[2] = subtract_multiple(points[2], lengths[2], points[4], lengths[4], 5);
    lengths[2] = subtract_multiple(points[2], lengths[2], points[6], lengths[6], 21);
    lengths[0] = numz_words_sub_magnitude(points[0], points[0], points[2], lengths[0], lengths[2]);
    lengths[0] = numz_words_sub_magnitude(points[0], points[0], points[4], lengths[0], lengths[4]);
    lengths[0] = numz_words_sub_magnitude(points[0], points[0], points[6], lengths[0], lengths[6]);
}

/* Pad discarded high tails once. Positive weighted groups avoid repeated signed
 * negation while the final difference and carry remain fully signed and exact. */
static void interpolate_odd(uint64_t **restrict points, size_t *restrict lengths)
{
    static const unsigned slots[] = {1, 3, 5, 7, 8};
    size_t count = 0;
    for (unsigned j = 0; j < 5; ++j)
        if (lengths[slots[j]] > count)
            count = lengths[slots[j]];
    for (unsigned j = 0; j < 5; ++j)
        if (lengths[slots[j]] < count)
            memset(points[slots[j]] + lengths[slots[j]], 0, (count - lengths[slots[j]]) * sizeof(uint64_t));
    int64_t carries[5] = {0};
    for (size_t i = 0; i < count; ++i) {
        __uint128_t v0 = points[1][i], v1 = points[3][i], v2 = points[5][i];
        __uint128_t v3 = points[7][i], v4 = points[8][i];
        __int128 c0 = (__int128)(588 * v1 + 5 * v3 + 64 * v4) - (__int128)(5880 * v0 + 72 * v2) + carries[0];
        points[1][i] = (uint64_t)c0;
        carries[0] = (int64_t)(c0 >> 64);
        __int128 c1 = (__int128)(187278 * v0 + 2754 * v2) - (__int128)(21903 * v1 + 193 * v3 + 656 * v4) + carries[1];
        points[3][i] = (uint64_t)c1;
        carries[1] = (int64_t)(c1 >> 64);
        __int128 c2 = (__int128)(9828 * v1 + 100 * v3 + 104 * v4) - (__int128)(35175 * v0 + 1377 * v2) + carries[2];
        points[5][i] = (uint64_t)c2;
        carries[2] = (int64_t)(c2 >> 64);
        __int128 c3 = (__int128)(5733 * v0 + 459 * v2) - (__int128)(2058 * v1 + 38 * v3 + 16 * v4) + carries[3];
        points[7][i] = (uint64_t)c3;
        carries[3] = (int64_t)(c3 >> 64);
        __int128 c4 = (__int128)(294 * v1 + 10 * v3 + 2 * v4) - (__int128)(735 * v0 + 81 * v2) + carries[4];
        points[8][i] = (uint64_t)c4;
        carries[4] = (int64_t)(c4 >> 64);
    }
    for (unsigned j = 0; j < 5; ++j) {
        if (carries[j] < 0)
            abort();
        points[slots[j]][count] = (uint64_t)carries[j];
        points[slots[j]][count + 1] = 0;
        lengths[slots[j]] = count + (carries[j] != 0);
    }
    lengths[1] = divide_exact(points[1], lengths[1], 0, 11025, UINT64_C(0x7db67c51d3be25f1));
    lengths[3] = divide_exact(points[3], lengths[3], 2, 19845, UINT64_C(0xf081d349e769a34d));
    lengths[5] = divide_exact(points[5], lengths[5], 3, 4725, UINT64_C(0x2554776998bbaddd));
    lengths[7] = divide_exact(points[7], lengths[7], 3, 6615, UINT64_C(0xd18579ddb63ce9e7));
    lengths[8] = divide_exact(points[8], lengths[8], 1, 99225, UINT64_C(0x634d2a41fb1520a9));
}

static void interpolate(uint64_t **points, size_t *lengths, const bool *signs,
                          const uint64_t *zero, size_t n0, const uint64_t *infinity, size_t n10)
{
    for (unsigned j = 0; j < 4; ++j)
        form_pair(points[2 * j], &lengths[2 * j], points[2 * j + 1], &lengths[2 * j + 1], signs[2 * j + 1],
                    zero, n0, infinity, n10, j);
    interpolate_even(points, lengths);
    size_t count = lengths[8];
    if (n0 > count)
        count = n0;
    if (n10 > count)
        count = n10;
    for (unsigned j = 0; j < 4; ++j)
        if (lengths[2 * j] > count)
            count = lengths[2 * j];
    int64_t carry = 0;
    size_t nh = lengths[8];
    for (size_t i = 0; i < count; ++i) {
        __uint128_t half = i < nh ? points[8][i] : 0, v0 = i < n0 ? zero[i] : 0, v10 = i < n10 ? infinity[i] : 0;
        __uint128_t e0 = i < lengths[0] ? points[0][i] : 0, e1 = i < lengths[2] ? points[2][i] : 0;
        __uint128_t e2 = i < lengths[4] ? points[4][i] : 0, e3 = i < lengths[6] ? points[6][i] : 0;
        __int128 value = (__int128)half - (__int128)(1024 * v0 + 256 * e0 + 64 * e1 + 16 * e2 + 4 * e3 + v10) + carry;
        points[8][i] = (uint64_t)value;
        carry = (int64_t)(value >> 64);
    }
    if (carry < 0)
        abort();
    points[8][count] = (uint64_t)carry;
    points[8][count + 1] = 0;
    lengths[8] = divide_exact(points[8], count + (carry != 0), 1, 1, 1);
    interpolate_odd(points, lengths);
    uint64_t *ordered[9];
    size_t sizes[9];
    for (unsigned j = 0; j < 4; ++j) {
        ordered[2 * j] = points[2 * j + 1];
        ordered[2 * j + 1] = points[2 * j];
        sizes[2 * j] = lengths[2 * j + 1];
        sizes[2 * j + 1] = lengths[2 * j];
    }
    ordered[8] = points[8];
    sizes[8] = lengths[8];
    memcpy(points, ordered, sizeof(ordered));
    memcpy(lengths, sizes, sizeof(sizes));
}

/* Reuse each finite point-product buffer for one interior coefficient after all word-local inputs were read. */
size_t numz_multiply_toom6(uint64_t *output, const uint64_t *left, size_t left_count,
                          const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    size_t block = left_count / 6 + (left_count % 6 != 0), capacity = block + 2;
    size_t product_capacity = 2 * capacity + 2, count = left_count + right_count;
    uint64_t *a = workspace, *b = a + capacity, *points[9];
    for (unsigned j = 0; j < 9; ++j)
        points[j] = b + capacity + j * product_capacity;
    uint64_t *recursive = points[8] + product_capacity;
    bool square = left == right && left_count == right_count;
    size_t low_left = normalised(left, block), low_right = square ? low_left : normalised(right, block);
    size_t n0 = square ? numz_multiply_square(output, left, low_left, recursive) :
                        numz_multiply_words(output, left, low_left, right, low_right, recursive);
    if (n0 < 2 * block)
        memset(output + n0, 0, (2 * block - n0) * sizeof(*output));
    size_t n10 = square ? numz_multiply_square(output + 10 * block, left + 5 * block,
                                              left_count - 5 * block, recursive) :
                         numz_multiply_words(output + 10 * block, left + 5 * block, left_count - 5 * block,
                                              right + 5 * block, right_count - 5 * block, recursive);
    size_t lengths[9];
    bool signs[9];
    for (unsigned j = 0; j < 4; ++j) {
        bool negative_a, negative_b;
        uint64_t *minus_a = points[8], *minus_b = minus_a + capacity;
        size_t ma, mb;
        size_t na = toom6_evaluate_pair(a, minus_a, left, left_count, block, j, &ma, &negative_a);
        size_t nb = square ? na : toom6_evaluate_pair(b, minus_b, right, right_count, block, j, &mb, &negative_b);
        signs[2 * j] = false;
        signs[2 * j + 1] = !square && (negative_a != negative_b);
        lengths[2 * j] = square ? numz_multiply_square(points[2 * j], a, na, recursive) :
                                 numz_multiply_words(points[2 * j], a, na, b, nb, recursive);
        lengths[2 * j + 1] = square ? numz_multiply_square(points[2 * j + 1], minus_a, ma, recursive) :
                                     numz_multiply_words(points[2 * j + 1], minus_a, ma, minus_b, mb, recursive);
    }
    size_t na = evaluate_half(a, left, left_count, block);
    size_t nb = square ? na : evaluate_half(b, right, right_count, block);
    signs[8] = false;
    lengths[8] = square ? numz_multiply_square(points[8], a, na, recursive) :
                         numz_multiply_words(points[8], a, na, b, nb, recursive);
    interpolate(points, lengths, signs, output, n0, output + 10 * block, n10);
    recompose_coefficients(output, count, points, lengths, 9, block);
    return count - (output[count - 1] == 0);
}
