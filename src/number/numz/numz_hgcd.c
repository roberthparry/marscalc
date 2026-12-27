/**
 * @file numz_hgcd.c
 * @brief Independent recursive leading-part half-GCD with exact unimodular transformations.
 *
 * High halves generate short transformations recursively. Complete-operand product
 * differences validate positivity, order and progress before a proposal is accepted.
 * Ambiguous prefixes use exact Lehmer or division steps instead. Non-negative inverse
 * matrices compose through the existing recursive multiplication kernels, using
 * seven products for large entries. Adaptive high parts reach the frame's target
 * without repeated shrinking proposals; an odd child's stopping bound retains
 * sufficient coefficient/error headroom. Scratch is caller-owned, bounded before
 * use, and reused between child reductions and products.
 */
#include <stdlib.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"

/* Measured crossover for recursively reducing the high part, in 64-bit words. */
enum { NUMZ_HGCD_RECURSIVE_WORDS = 192 };

static size_t normalised_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

static int compare(const uint64_t *a, size_t na, const uint64_t *b, size_t nb)
{
    if (na != nb)
        return na > nb ? 1 : -1;
    for (size_t i = na; i-- > 0;)
        if (a[i] != b[i])
            return a[i] > b[i] ? 1 : -1;
    return 0;
}

/* Each level includes two extra product spans for seven-product matrix composition. */
static size_t recursive_storage(size_t count)
{
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (count > (limit - 44) / 21)
        return SIZE_MAX;
    size_t local = 21 * (count + 2) + 2;
    size_t product = numz_multiply_workspace_words(count + 2, count + 2);
    size_t child = count >= NUMZ_HGCD_RECURSIVE_WORDS ? recursive_storage(count / 2) : 0;
    size_t tail = product > child ? product : child;
    if (tail == SIZE_MAX || tail > limit - local)
        return SIZE_MAX;
    return local + tail;
}

/* Include the returned matrix independently of the recursive working frame. */
size_t numz_hgcd_storage_words(size_t count)
{
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (count > (limit - 8) / 4)
        return SIZE_MAX;
    size_t matrix = 4 * (count + 2), scratch = recursive_storage(count);
    return scratch == SIZE_MAX || scratch > limit - matrix ? SIZE_MAX : matrix + scratch;
}

static size_t product(uint64_t *out, const uint64_t *a, size_t na,
                       const uint64_t *b, size_t nb, uint64_t *scratch)
{
    if (!na || !nb)
        return 0;
    if (nb == 1) {
        uint64_t carry = numz_words_mul_word(out, a, na, b[0]);
        out[na] = carry;
        return na + (carry != 0);
    }
    if (na == 1)
        return product(out, b, nb, a, na, scratch);
    return numz_multiply_words(out, a, na, b, nb, scratch);
}

/* Four dot products share the original matrix loads; bounded columns fit unsigned 128 bits. */
static void compose_word(numz_hgcd_view_t *left, const numz_hgcd_view_t *right,
                          size_t stride)
{
    uint64_t r[4], carry[4] = {0};
    size_t count = 0;
    for (size_t i = 0; i < 4; ++i) {
        r[i] = right->count[i] ? right->entry[i][0] : 0;
        if (left->count[i] > count)
            count = left->count[i];
    }
    if (count >= stride)
        abort();
    for (size_t i = 0; i < 4; ++i)
        memset((uint64_t *)left->entry[i] + left->count[i], 0, (count - left->count[i]) * sizeof(uint64_t));
    for (size_t i = 0; i < count; ++i) {
        uint64_t a = left->entry[0][i], b = left->entry[1][i];
        uint64_t c = left->entry[2][i], d = left->entry[3][i];
        __uint128_t v0 = (__uint128_t)a * r[0] + (__uint128_t)b * r[2] + carry[0];
        __uint128_t v1 = (__uint128_t)a * r[1] + (__uint128_t)b * r[3] + carry[1];
        __uint128_t v2 = (__uint128_t)c * r[0] + (__uint128_t)d * r[2] + carry[2];
        __uint128_t v3 = (__uint128_t)c * r[1] + (__uint128_t)d * r[3] + carry[3];
        ((uint64_t *)left->entry[0])[i] = (uint64_t)v0;
        ((uint64_t *)left->entry[1])[i] = (uint64_t)v1;
        ((uint64_t *)left->entry[2])[i] = (uint64_t)v2;
        ((uint64_t *)left->entry[3])[i] = (uint64_t)v3;
        carry[0] = (uint64_t)(v0 >> 64);
        carry[1] = (uint64_t)(v1 >> 64);
        carry[2] = (uint64_t)(v2 >> 64);
        carry[3] = (uint64_t)(v3 >> 64);
    }
    for (size_t i = 0; i < 4; ++i) {
        ((uint64_t *)left->entry[i])[count] = carry[i];
        left->count[i] = normalised_count(left->entry[i], count + 1);
    }
    left->negative ^= right->negative;
}

/* Signed temporary combinations are private to seven-product matrix composition. */
typedef struct {
    size_t count;
    bool negative;
} matrix_span_t;

typedef struct {
    unsigned char left_first, left_second;
    signed char left_sign;
    unsigned char right_first, right_second;
    signed char right_sign;
    signed char output[4];
} matrix_product_t;

/* Strassen's seven identities, in row-major output order; zero means no contribution. */
static const matrix_product_t matrix_products[7] = {
    {0, 3,  1, 0, 3,  1, { 1,  0,  0,  1}},
    {2, 3,  1, 0, 0,  0, { 0,  0,  1, -1}},
    {0, 0,  0, 1, 3, -1, { 0,  1,  0,  1}},
    {3, 3,  0, 2, 0, -1, { 1,  0,  1,  0}},
    {0, 1,  1, 3, 3,  0, {-1,  1,  0,  0}},
    {2, 0, -1, 0, 1,  1, { 0,  0,  0,  1}},
    {1, 3, -1, 2, 3,  1, { 1,  0,  0,  0}}
};

static matrix_span_t combine(uint64_t *out, const numz_hgcd_view_t *matrix,
                              size_t first, size_t second, int sign)
{
    if (!sign) {
        size_t n = matrix->count[first];
        memcpy(out, matrix->entry[first], n * sizeof(*out));
        return (matrix_span_t){n, false};
    }
    if (sign > 0)
        return (matrix_span_t){numz_multiply_add_spans(out, matrix->entry[first], matrix->count[first],
                                                      matrix->entry[second], matrix->count[second]), false};
    bool negative;
    size_t n = numz_multiply_difference(out, matrix->entry[first], matrix->count[first],
                                        matrix->entry[second], matrix->count[second], &negative);
    return (matrix_span_t){n, n && negative};
}

static void accumulate(uint64_t *out, matrix_span_t *span, const uint64_t *value, size_t count, bool negative)
{
    if (!count)
        return;
    if (!span->count) {
        memcpy(out, value, count * sizeof(*out));
        *span = (matrix_span_t){count, negative};
    } else if (span->negative == negative) {
        span->count = numz_multiply_add_spans(out, out, span->count, value, count);
    } else {
        bool reverse;
        span->count = numz_multiply_difference(out, out, span->count, value, count, &reverse);
        span->negative = span->count && (span->negative != reverse);
    }
}

/* Seven products replace eight for large matrix entries; all final entries remain positive. */
static void compose_seven(numz_hgcd_view_t *left, const numz_hgcd_view_t *right, size_t stride,
                           uint64_t *temporary, uint64_t *p, uint64_t *q, uint64_t *scratch)
{
    matrix_span_t output[4] = {{0}};
    uint64_t *multiply = scratch + 2 * stride;
    for (size_t i = 0; i < 7; ++i) {
        const matrix_product_t *term = matrix_products + i;
        matrix_span_t a = combine(p, left, term->left_first, term->left_second, term->left_sign);
        matrix_span_t b = combine(q, right, term->right_first, term->right_second, term->right_sign);
        size_t n = product(scratch, p, a.count, q, b.count, multiply);
        bool negative = a.negative != b.negative;
        for (size_t row = 0; row < 4; ++row) {
            if (term->output[row])
                accumulate(temporary + row * stride, output + row, scratch, n,
                             negative != (term->output[row] < 0));
        }
    }
    for (size_t row = 0; row < 4; ++row) {
        if (output[row].negative || output[row].count > stride)
            abort();
        memcpy((uint64_t *)left->entry[row], temporary + row * stride, output[row].count * sizeof(*p));
        left->count[row] = output[row].count;
    }
    left->negative ^= right->negative;
}

/* Every product sum is non-negative. Matrix entries fit the original operand. */
static void compose(numz_hgcd_view_t *left, const numz_hgcd_view_t *right, size_t stride,
                      uint64_t *temporary, uint64_t *p, uint64_t *q, uint64_t *scratch)
{
    if (right->count[0] <= 1 && right->count[1] <= 1 && right->count[2] <= 1 && right->count[3] <= 1) {
        compose_word(left, right, stride);
        return;
    }
    size_t left_max = 0, right_max = 0;
    for (size_t i = 0; i < 4; ++i) {
        if (left->count[i] > left_max)
            left_max = left->count[i];
        if (right->count[i] > right_max)
            right_max = right->count[i];
    }
    if (left_max >= 128 && right_max >= 128) {
        compose_seven(left, right, stride, temporary, p, q, scratch);
        return;
    }
    size_t counts[4];
    for (size_t row = 0; row < 2; ++row) {
        for (size_t column = 0; column < 2; ++column) {
            size_t index = 2 * row + column;
            size_t np = product(p, left->entry[2 * row], left->count[2 * row],
                                right->entry[column], right->count[column], scratch);
            size_t nq = product(q, left->entry[2 * row + 1], left->count[2 * row + 1],
                                right->entry[2 + column], right->count[2 + column], scratch);
            size_t n = numz_multiply_add_spans(p, p, np, q, nq);
            if (n > stride)
                abort();
            memcpy(temporary + index * stride, p, n * sizeof(*p));
            counts[index] = n;
        }
    }
    for (size_t i = 0; i < 4; ++i) {
        memcpy((uint64_t *)left->entry[i], temporary + i * stride, counts[i] * sizeof(*p));
        left->count[i] = counts[i];
    }
    left->negative ^= right->negative;
}

/* Reuse each recursively reduced high part; only discarded low words need products. */
static bool adjust_row(uint64_t *out, size_t *used, size_t high_count, size_t skip,
                        const uint64_t *positive, size_t positive_count, const uint64_t *a, size_t na,
                        const uint64_t *negative, size_t negative_count, const uint64_t *b, size_t nb,
                        bool negate, size_t limit, uint64_t *p, uint64_t *q, uint64_t *scratch)
{
    size_t np = product(p, positive, positive_count, a, na, scratch);
    size_t nq = product(q, negative, negative_count, b, nb, scratch);
    bool sign;
    np = numz_multiply_difference(p, p, np, q, nq, &sign);
    nq = high_count ? skip + high_count : 0;
    memset(q, 0, skip * sizeof(*q));
    memcpy(q + skip, out, high_count * sizeof(*q));
    size_t n;
    if (np && sign != negate) {
        n = numz_multiply_difference(p, q, nq, p, np, &sign);
        if (n && sign)
            return false;
    } else {
        n = numz_multiply_add_spans(p, p, np, q, nq);
    }
    if (n > limit)
        return false;
    memcpy(out, p, n * sizeof(*p));
    *used = n;
    return true;
}

/* Apply inverse rows only after proving their complete values have the required sign. */
static bool apply(const numz_hgcd_view_t *matrix, uint64_t *c, size_t *nc, uint64_t *d, size_t *nd, size_t skip,
                   const uint64_t *a, size_t na, const uint64_t *b, size_t nb,
                   uint64_t *p, uint64_t *q, uint64_t *scratch)
{
    size_t low_a = normalised_count(a, skip), low_b = normalised_count(b, nb < skip ? nb : skip);
    if (!adjust_row(c, nc, matrix->first_count, skip, matrix->entry[3], matrix->count[3], a, low_a,
                    matrix->entry[1], matrix->count[1], b, low_b, matrix->negative, na, p, q, scratch) ||
        !adjust_row(d, nd, matrix->second_count, skip, matrix->entry[0], matrix->count[0], b, low_b,
                    matrix->entry[2], matrix->count[2], a, low_a, matrix->negative, na, p, q, scratch))
        return false;
    return compare(c, *nc, d, *nd) >= 0 && compare(c, *nc, a, na) < 0 && compare(d, *nd, b, nb) < 0;
}

static numz_hgcd_view_t identity(uint64_t *storage, size_t stride)
{
    numz_hgcd_view_t matrix = {.count = {1, 0, 0, 1}};
    for (size_t i = 0; i < 4; ++i) {
        matrix.entry[i] = storage + i * stride;
        storage[i * stride] = i == 0 || i == 3;
    }
    return matrix;
}

static uint64_t absolute(int64_t value)
{
    return value < 0 ? (uint64_t)-value : (uint64_t)value;
}

static void reduce(uint64_t *first, uint64_t *second, const uint64_t *left, size_t count,
                     const uint64_t *right, size_t right_count, numz_hgcd_view_t *matrix, uint64_t *storage,
                     size_t stop)
{
    size_t stride = count + 2;
    uint64_t *a = storage, *b = a + stride, *c = b + stride, *d = c + stride;
    uint64_t *child_matrix = d + stride, *temporary = child_matrix + 4 * stride;
    uint64_t *p = temporary + 4 * stride, *q = p + 2 * stride;
    uint64_t *quotient = q + 2 * stride, *division = quotient + stride, *scratch = division + 2 * stride + 2;
    size_t na = count, nb = right_count;
    memcpy(a, left, na * sizeof(*a));
    memcpy(b, right, nb * sizeof(*b));
    while (nb > stop) {
        size_t nc = 0, nd = 0;
        numz_hgcd_view_t step;
        bool accepted = false;
        /* After the first quarter reduction, choose the next high part so its
         * halfway stopping point reaches this frame's target directly. */
        size_t skip = na <= count - count / 4 ? 2 * stop - na + 1 : stop;
        size_t high_count = na > skip ? na - skip : 0;
        if (count >= NUMZ_HGCD_RECURSIVE_WORDS && high_count >= 3 && nb > skip + 1) {
            step = identity(child_matrix, high_count + 2);
            reduce(c, d, a + skip, high_count, b + skip, nb - skip, &step, scratch, (high_count + 1) / 2 + 1);
            if (step.count[1])
                accepted = apply(&step, c, &nc, d, &nd, skip, a, na, b, nb, p, q, scratch);
        }
        if (!accepted) {
            numz_gcd_matrix_t word = numz_gcd_leading_matrix(a, na, b, nb);
            if (word.b) {
                numz_gcd_apply_matrix(c, d, a, na, b, nb, word);
                nc = normalised_count(c, na);
                nd = normalised_count(d, na);
                step = identity(child_matrix, stride);
                uint64_t entries[4] = {absolute(word.d), absolute(word.b), absolute(word.c), absolute(word.a)};
                for (size_t i = 0; i < 4; ++i) {
                    ((uint64_t *)step.entry[i])[0] = entries[i];
                    step.count[i] = entries[i] != 0;
                }
                step.negative = word.b > 0;
            } else {
                size_t nq = numz_divide_magnitudes(quotient, d, a, na, b, nb, division, &nd);
                memcpy(c, b, nb * sizeof(*c));
                nc = nb;
                step = identity(child_matrix, stride);
                memcpy((uint64_t *)step.entry[0], quotient, nq * sizeof(*quotient));
                step.count[0] = nq;
                ((uint64_t *)step.entry[1])[0] = 1;
                ((uint64_t *)step.entry[2])[0] = 1;
                step.count[1] = step.count[2] = 1;
                step.count[3] = 0;
                step.negative = true;
            }
        }
        compose(matrix, &step, stride, temporary, p, q, scratch);
        uint64_t *old_a = a, *old_b = b;
        a = c; b = d; c = old_a; d = old_b;
        na = nc; nb = nd;
    }
    memcpy(first, a, na * sizeof(*a));
    memcpy(second, b, nb * sizeof(*b));
    matrix->first_count = na;
    matrix->second_count = nb;
}

/* Return exact reduced values and an inverse transformation borrowed from scratch. */
numz_hgcd_view_t numz_hgcd_reduce(uint64_t *first, uint64_t *second,
                                 const uint64_t *left, size_t left_count,
                                 const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    size_t stride = left_count + 2;
    numz_hgcd_view_t matrix = identity(workspace, stride);
    reduce(first, second, left, left_count, right, right_count, &matrix, workspace + 4 * stride, left_count / 2 + 1);
    return matrix;
}

/* A short high-part matrix is sufficient for the outer GCD and coefficient loops. */
numz_hgcd_view_t numz_hgcd_step(uint64_t *first, uint64_t *second,
                               const uint64_t *left, size_t left_count,
                               const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    size_t skip = 2 * (left_count / 3) + 2 * (left_count % 3) / 3;
    size_t high = left_count - skip, stride = left_count + 2;
    numz_hgcd_view_t matrix = identity(workspace, high + 2);
    if (right_count <= skip + high / 2 + 1)
        return matrix;
    uint64_t *scratch = workspace + 4 * stride;
    reduce(first, second, left + skip, high, right + skip, right_count - skip, &matrix, scratch, (high + 1) / 2 + 1);
    if (matrix.count[1]) {
        size_t na, nb;
        if (apply(&matrix, first, &na, second, &nb, skip, left, left_count, right, right_count,
                   scratch, scratch + 2 * stride, scratch + 4 * stride)) {
            matrix.first_count = na;
            matrix.second_count = nb;
            return matrix;
        }
    }
    return identity(workspace, high + 2);
}
