/**
 * @file numz_gcdext.c
 * @brief Allocation-free extended Euclidean reduction using verified leading-word batches.
 *
 * Remainders and first-input coefficient magnitudes rotate through caller-owned
 * spans. Euclidean coefficient signs alternate, so each coefficient update is
 * an unsigned product sum. A proved leading-word matrix replaces many individual
 * divisions; recursive leading-part matrices reduce wide inputs, and ambiguous
 * prefixes fall back to exact division. Common powers of two are stripped once
 * and restored to the final GCD without changing its Bezout coefficients. No owning numerical
 * objects are constructed during the reduction, and all arithmetic is exact.
 */
#include <limits.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"

static size_t normalised_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

static int compare(const uint64_t *left, size_t na, const uint64_t *right, size_t nb)
{
    if (na != nb)
        return na > nb ? 1 : -1;
    for (size_t i = na; i-- > 0;)
        if (left[i] != right[i])
            return left[i] > right[i] ? 1 : -1;
    return 0;
}

static size_t multiply_word(uint64_t *output, const uint64_t *input, size_t count, uint64_t multiplier)
{
    if (!multiplier || !count)
        return 0;
    uint64_t carry = numz_words_mul_word(output, input, count, multiplier);
    output[count] = carry;
    return count + (carry != 0);
}

/* Opposite coefficient signs and opposite matrix signs make each row a magnitude sum. */
static size_t coefficient_row(uint64_t *output, uint64_t *temporary,
                                const uint64_t *left, size_t na, const uint64_t *right, size_t nb,
                                int64_t first, int64_t second)
{
    uint64_t a = first < 0 ? (uint64_t)-first : (uint64_t)first;
    uint64_t b = second < 0 ? (uint64_t)-second : (uint64_t)second;
    size_t n = multiply_word(output, left, na, a);
    size_t m = multiply_word(temporary, right, nb, b);
    return numz_multiply_add_spans(output, output, n, temporary, m);
}

/* Once both remainders fit one word, exact quotients can finish a whole coefficient batch. */
static numz_gcd_matrix_t word_matrix(uint64_t left, uint64_t right)
{
    numz_gcd_matrix_t matrix = {1, 0, 0, 1};
    while (right) {
        uint64_t difference = left - right;
        uint64_t quotient = difference < right ? 1 : left / right;
        uint64_t remainder = left - quotient * right;
        if (!remainder)
            return (numz_gcd_matrix_t){matrix.c, matrix.d, 0, 0};
        __int128 c = (__int128)matrix.a - (__int128)quotient * matrix.c;
        __int128 d = (__int128)matrix.b - (__int128)quotient * matrix.d;
        if (c < -INT64_MAX || c > INT64_MAX || d < -INT64_MAX || d > INT64_MAX)
            break;
        matrix = (numz_gcd_matrix_t){matrix.c, matrix.d, (int64_t)c, (int64_t)d};
        left = right;
        right = remainder;
    }
    return matrix;
}

/* Alternating coefficient magnitudes stay within the original right operand. */
numz_gcdext_word_t numz_gcdext_word(uint64_t left, uint64_t right)
{
    uint64_t u = 1, v = 0;
    bool negative_u = false, negative_v = false;
    if (left < right) {
        uint64_t temporary = left;
        left = right; right = temporary;
        u = 0; v = 1;
    }
    while (left > UINT32_MAX && right) {
        uint64_t difference = left - right;
        uint64_t quotient = difference < right ? 1 : left / right;
        uint64_t remainder = left - quotient * right;
        if (!remainder)
            return (numz_gcdext_word_t){right, v, v && negative_v};
        uint64_t next = u + quotient * v;
        bool negative_next = v ? !negative_v : negative_u;
        left = right; right = remainder;
        u = v; v = next;
        negative_u = negative_v; negative_v = negative_next;
    }
    uint32_t a = (uint32_t)left, b = (uint32_t)right;
    while (b) {
        uint32_t difference = a - b;
        uint32_t quotient = difference < b ? 1 : a / b;
        uint32_t remainder = a - quotient * b;
        if (!remainder)
            return (numz_gcdext_word_t){b, v, v && negative_v};
        uint64_t next = u + (uint64_t)quotient * v;
        bool negative_next = v ? !negative_v : negative_u;
        a = b; b = remainder;
        u = v; v = next;
        negative_u = negative_v; negative_v = negative_next;
    }
    return (numz_gcdext_word_t){left, u, u && negative_u};
}

/* Bound all rotating spans and the established recursive multiplication workspace. */
size_t numz_gcdext_storage_words(size_t count)
{
    if (count > (SIZE_MAX / sizeof(uint64_t) - 22) / 22)
        return SIZE_MAX;
    size_t words = 11 * (2 * count + 2), extra = numz_multiply_workspace_words(count, count);
    if (extra == SIZE_MAX || extra > SIZE_MAX / sizeof(uint64_t) - words)
        return SIZE_MAX;
    words += extra;
    if (count >= NUMZ_HGCD_DISPATCH_WORDS) {
        extra = numz_hgcd_storage_words(count);
        if (extra == SIZE_MAX || extra > SIZE_MAX / sizeof(uint64_t) - words)
            return SIZE_MAX;
        words += extra;
    }
    return words;
}

/* Keep g = a*u + original_right*y invariant through both batched and exact quotient steps. */
numz_gcdext_view_t numz_gcdext_magnitudes(uint64_t *storage, size_t left_count, size_t right_count)
{
    size_t count = left_count > right_count ? left_count : right_count, stride = 2 * count + 2;
    uint64_t *a = storage, *b = a + stride, *c = b + stride, *d = c + stride;
    uint64_t *u = d + stride, *v = u + stride, *w = v + stride, *z = w + stride;
    uint64_t *quotient = z + stride, *division = quotient + stride, *multiply = division + 2 * stride;
    size_t na = left_count, nb = right_count, nu = 1, nv = 0;
    bool negative_u = false, negative_v = false;
    unsigned common_bits = 0;
    size_t common_words = 0;
    if (na && nb && !((a[0] | b[0]) & 1))
        common_words = numz_gcd_strip_common(a, &na, b, &nb, &common_bits);
    u[0] = 1;
    while (nb) {
        if (na >= NUMZ_HGCD_DISPATCH_WORDS && nb > na / 2 + 1 && compare(a, na, b, nb) >= 0) {
            uint64_t *half = multiply + numz_multiply_workspace_words(count, count);
            numz_hgcd_view_t matrix = numz_hgcd_step(c, d, a, na, b, nb, half);
            if (matrix.count[1]) {
                size_t nw = numz_multiply_words(w, u, nu, matrix.entry[3], matrix.count[3], multiply);
                size_t temporary = numz_multiply_words(quotient, v, nv, matrix.entry[1], matrix.count[1], multiply);
                nw = numz_multiply_add_spans(w, w, nw, quotient, temporary);
                size_t nz = numz_multiply_words(z, u, nu, matrix.entry[2], matrix.count[2], multiply);
                temporary = numz_multiply_words(quotient, v, nv, matrix.entry[0], matrix.count[0], multiply);
                nz = numz_multiply_add_spans(z, z, nz, quotient, temporary);
                bool negative_w = nu && matrix.count[3] ? negative_u != matrix.negative :
                                                                        negative_v == matrix.negative;
                bool negative_z = nu && matrix.count[2] ? negative_u == matrix.negative :
                                                                        negative_v != matrix.negative;
                uint64_t *old_a = a, *old_b = b, *old_u = u, *old_v = v;
                a = c; b = d; c = old_a; d = old_b;
                u = w; v = z; w = old_u; z = old_v;
                na = matrix.first_count; nb = matrix.second_count; nu = nw; nv = nz;
                negative_u = negative_w; negative_v = negative_z;
                continue;
            }
        }
        if ((nb >= 2 || na == 1) && compare(a, na, b, nb) >= 0) {
            numz_gcd_matrix_t matrix = na == 1 ? word_matrix(a[0], b[0]) :
                                                numz_gcd_leading_matrix(a, na, b, nb);
            if (matrix.b) {
                numz_gcd_apply_matrix(c, d, a, na, b, nb, matrix);
                size_t nc = normalised_count(c, na), nd = normalised_count(d, na);
                size_t nw = coefficient_row(w, quotient, u, nu, v, nv, matrix.a, matrix.b);
                size_t nz = coefficient_row(z, quotient, u, nu, v, nv, matrix.c, matrix.d);
                bool negative_w = nu && matrix.a ? negative_u != (matrix.a < 0) : negative_v != (matrix.b < 0);
                bool negative_z = nu && matrix.c ? negative_u != (matrix.c < 0) : negative_v != (matrix.d < 0);
                uint64_t *old_a = a, *old_b = b, *old_u = u, *old_v = v;
                a = c; b = d; c = old_a; d = old_b;
                u = w; v = z; w = old_u; z = old_v;
                na = nc; nb = nd; nu = nw; nv = nz;
                negative_u = negative_w; negative_v = negative_z;
                continue;
            }
        }
        size_t nq = 0, nc = 0;
        if (compare(a, na, b, nb) < 0) {
            memcpy(c, a, na * sizeof(*c));
            nc = na;
        } else if (nb == 1) {
            uint64_t remainder = 0;
            for (size_t i = na; i-- > 0;) {
                numz_digit_division_t digit = numz_divide_digit(remainder, a[i], b[0]);
                quotient[i] = digit.quotient;
                remainder = digit.remainder;
            }
            nq = normalised_count(quotient, na);
            c[0] = remainder;
            nc = remainder != 0;
        } else {
            nq = numz_divide_magnitudes(quotient, c, a, na, b, nb, division, &nc);
        }
        if (!nc) {
            nb = numz_gcd_restore_common(b, b, nb, common_words, common_bits);
            return (numz_gcdext_view_t){b, v, nb, nv, nv && negative_v};
        }
        size_t nw = numz_multiply_words(w, quotient, nq, v, nv, multiply);
        nw = numz_multiply_add_spans(w, w, nw, u, nu);
        bool negative_w = nq && nv ? !negative_v : negative_u;
        uint64_t *old_a = a, *old_u = u;
        a = b; b = c; c = old_a;
        u = v; v = w; w = old_u;
        na = nb; nb = nc; nu = nv; nv = nw;
        negative_u = negative_v; negative_v = negative_w;
    }
    na = numz_gcd_restore_common(a, a, na, common_words, common_bits);
    return (numz_gcdext_view_t){a, u, na, nu, nu && negative_u};
}
