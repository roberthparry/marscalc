/**
 * @file number_number_theory.c
 * @brief Quadratic residue symbols and repeated exact factor removal.
 *
 * Binary reciprocity operates on positive odd denominators after extracting
 * powers of two and the denominator sign. Proved leading intervals batch wide
 * reductions while exact low bits retain the reciprocity signs. No factorisation or prime proof is
 * required by Kronecker or Jacobi; Legendre retains its prime precondition.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"
#if defined(MARS_NUMZ_SYMBOLS_NATIVE)
#define MARS_NUMZ_MODULAR_INTERNAL_ACCESS
#include "numz_modular.h"
#endif

/* Share allocation-free magnitude reduction with exact rational arithmetic. */
uint64_t num_integer_gcd_word(uint64_t left, uint64_t right)
{
    return numz_gcd_word(left, right);
}

/* Keep the two-word kernel's representation inside the integer implementation. */
unsigned __int128 num_integer_gcd_pair(unsigned __int128 left, unsigned __int128 right)
{
    if (!left || !right)
        return left | right;
    numz_gcd_pair_t result = numz_gcd_pair((uint64_t)left, left >> 64, (uint64_t)right, right >> 64);
    return (unsigned __int128)result.high << 64 | result.low;
}

/* Reuse the selected magnitude cancellation kernel without wrapping a temporary integer. */
uint64_t num_integer_gcd_span_word(const uint64_t *words, size_t count, uint64_t divisor)
{
    if (!divisor || (count && !words)) {
        errno = EINVAL;
        return 0;
    }
    return !count ? divisor : numz_gcd_span_word(words, count, divisor);
}

static unsigned trailing128(unsigned __int128 value)
{
    uint64_t low = (uint64_t)value;
    return low ? (unsigned)__builtin_ctzll(low) : 64u + (unsigned)__builtin_ctzll((uint64_t)(value >> 64));
}

static int jacobi_word(uint64_t a, uint64_t b, unsigned parity)
{
#if defined(MARS_NUMZ_SYMBOLS_NATIVE)
    return numz_jacobi_word_native(a, b, parity);
#else
    if (b == 1)
        return parity & 1 ? -1 : 1;
    if (!a)
        return 0;
    b >>= 1;
    unsigned twos = (unsigned)__builtin_ctzll(a);
    parity ^= twos & (unsigned)(b ^ (b >> 1));
    a = (a >> twos) >> 1;
    while (a) {
        uint64_t difference = a - b;
        if (!difference)
            return 0;
        uint64_t mask = 0 - (difference >> 63);
        parity ^= (unsigned)(mask & a & b);
        b += difference & mask;
        uint64_t magnitude = (difference ^ mask) - mask;
        twos = (unsigned)__builtin_ctzll(difference) + 1;
        parity ^= twos & (unsigned)(b ^ (b >> 1));
        a = magnitude >> twos;
    }
    return parity & 1 ? -1 : 1;
#endif
}

static int jacobi_pair(unsigned __int128 a, unsigned __int128 b, unsigned parity)
{
#if defined(MARS_NUMZ_SYMBOLS_NATIVE)
    return numz_jacobi_pair_native(a, b, parity);
#else
    if (!a)
        return b == 1 ? (parity & 1 ? -1 : 1) : 0;
    b >>= 1;
    unsigned twos = trailing128(a);
    parity ^= twos & (unsigned)(b ^ (b >> 1));
    a = (a >> twos) >> 1;
    while (a && b) {
        if (!((a | b) >> 63))
            return jacobi_word(2 * (uint64_t)a + 1, 2 * (uint64_t)b + 1, parity);
        unsigned __int128 difference = a - b;
        if (!difference)
            return 0;
        unsigned __int128 mask = 0 - (difference >> 127);
        parity ^= (unsigned)(mask & a & b);
        b += difference & mask;
        unsigned __int128 magnitude = (difference ^ mask) - mask;
        twos = trailing128(difference) + 1;
        parity ^= twos & (unsigned)(b ^ (b >> 1));
        a = twos == 128 ? 0 : magnitude >> twos;
    }
    return parity & 1 ? -1 : 1;
#endif
}

static size_t strip_twos(uint64_t *words, size_t *count)
{
    size_t whole = 0;
    while (whole < *count && !words[whole])
        ++whole;
    if (whole == *count) {
        *count = 0;
        return 0;
    }
    unsigned shift = (unsigned)__builtin_ctzll(words[whole]);
    *count -= whole;
    if (whole)
        memmove(words, words + whole, *count * sizeof(*words));
    if (shift) {
        numz_shift_right_words_discard(words, words, *count, shift);
        *count -= words[*count - 1] == 0;
    }
    return whole * 64 + shift;
}

static uint64_t symbol_prefix(const uint64_t *value, size_t count, size_t drop)
{
    size_t word = drop / 64;
    unsigned bits = (unsigned)(drop % 64);
    uint64_t result = word < count ? value[word] >> bits : 0;
    if (bits && word + 1 < count)
        result |= value[word + 1] << (64 - bits);
    return result;
}

/* Exact low bits supply reciprocity; enclosing leading intervals prove every ordering decision. */
static unsigned symbol_binary_batch(const uint64_t *a, size_t na, const uint64_t *b, size_t nb,
                                     numz_gcd_matrix_t *matrix, unsigned *parity)
{
    size_t count = na > nb ? na : nb;
    uint64_t top = (na == count ? a[count - 1] : 0) | (nb == count ? b[count - 1] : 0);
    size_t drop = (count - 1) * 64 + 1 - (unsigned)__builtin_clzll(top);
    uint64_t lower_a = symbol_prefix(a, na, drop), upper_a = lower_a;
    uint64_t lower_b = symbol_prefix(b, nb, drop), upper_b = lower_b;
    uint64_t low_a = a[0], low_b = b[0];
    numz_gcd_matrix_t m = {1, 0, 0, 1};
    unsigned shifted = 0, steps = 0, sign = *parity;
    for (;;) {
        if (lower_b > upper_a) {
            uint64_t swap = lower_a;
            lower_a = lower_b;
            lower_b = swap;
            swap = upper_a;
            upper_a = upper_b;
            upper_b = swap;
            swap = low_a;
            low_a = low_b;
            low_b = swap;
            numz_gcd_matrix_t swapped = {m.c, m.d, m.a, m.b};
            m = swapped;
            sign ^= (unsigned)((low_a & low_b) >> 1);
        } else if (lower_a <= upper_b) {
            break;
        }
        uint64_t difference = low_a - low_b;
        if (!difference)
            break;
        unsigned twos = (unsigned)__builtin_ctzll(difference);
        if (twos > 60 - shifted)
            break;
        uint64_t low = (lower_a - upper_b - 1) >> twos;
        upper_a = (upper_a - lower_b) >> twos;
        lower_a = low;
        low_a = difference >> twos;
        sign ^= twos & (unsigned)((low_b >> 1) ^ (low_b >> 2));
        int64_t scale = INT64_C(1) << twos;
        m = (numz_gcd_matrix_t){m.a - m.c, m.b - m.d, m.c * scale, m.d * scale};
        shifted += twos;
        ++steps;
        if (shifted == 60)
            break;
    }
    if (steps < 4)
        return 0;
    *matrix = m;
    *parity = sign;
    return shifted;
}

static int jacobi_spans(uint64_t *a, size_t na, uint64_t *b, size_t nb, unsigned parity,
                        uint64_t *first, uint64_t *second)
{
    while (na) {
        size_t twos = strip_twos(a, &na);
        parity ^= (unsigned)twos & ((unsigned)(b[0] >> 1) ^ (unsigned)(b[0] >> 2));
        if (nb <= 2) {
            if (nb == 1) {
                uint64_t remainder = na == 1 ? a[0] % b[0] : numz_remainder_word(a, na, b[0]);
                return jacobi_word(remainder, b[0], parity);
            }
            unsigned __int128 modulus = (unsigned __int128)b[0] | (unsigned __int128)b[1] << 64;
            unsigned __int128 remainder = na <= 2 ?
                ((unsigned __int128)a[0] | (na == 2 ? (unsigned __int128)a[1] << 64 : 0)) % modulus :
                numz_remainder_pair(a, na, modulus);
            return jacobi_pair(remainder, modulus, parity);
        }
        numz_gcd_matrix_t matrix;
        unsigned shift = symbol_binary_batch(a, na, b, nb, &matrix, &parity);
        if (shift) {
            size_t count = (na > nb ? na : nb) + 1;
            memset(a + na, 0, (count - na) * sizeof(*a));
            memset(b + nb, 0, (count - nb) * sizeof(*b));
            numz_gcd_apply_matrix(first, second, a, count, b, count, matrix);
            numz_shift_right_words_discard(first, first, count, shift);
            numz_shift_right_words_discard(second, second, count, shift);
            uint64_t *swap = a;
            a = first;
            first = swap;
            swap = b;
            b = second;
            second = swap;
            na = nb = count;
            while (na && !a[na - 1])
                --na;
            while (nb && !b[nb - 1])
                --nb;
            continue;
        }
        int order = (na > nb) - (na < nb);
        if (!order) {
            size_t i = na;
            while (i && a[i - 1] == b[i - 1])
                --i;
            order = i ? (a[i - 1] > b[i - 1] ? 1 : -1) : 0;
        }
        if (!order)
            return na == 1 && a[0] == 1 ? (parity & 1 ? -1 : 1) : 0;
        if (order < 0) {
            parity ^= (unsigned)((a[0] & b[0]) >> 1);
            uint64_t *swap = a;
            a = b;
            b = swap;
            size_t count = na;
            na = nb;
            nb = count;
        }
        na = numz_words_sub_magnitude(a, a, b, na, nb);
    }
    return nb == 1 && b[0] == 1 ? (parity & 1 ? -1 : 1) : 0;
}

static int wide_residue_symbol(const number_integer_view_t *left, const number_integer_view_t *right,
                                unsigned parity)
{
    size_t count = left->count > right->count ? left->count : right->count;
    if (count >= SIZE_MAX / (4 * sizeof(uint64_t))) {
        errno = EOVERFLOW;
        return 0;
    }
    ++count;
    uint64_t small[256], *storage = count <= 64 ? small : malloc(4 * count * sizeof(*storage));
    if (!storage)
        return 0;
    uint64_t *a = storage, *b = a + count;
    size_t na = left->count, nb = right->count;
    if (na)
        memcpy(a, left->words, na * sizeof(*a));
    memcpy(b, right->words, nb * sizeof(*b));
    size_t twos = strip_twos(b, &nb);
    int result;
    if (twos && (!na || !(a[0] & 1))) {
        result = 0;
    } else {
        uint64_t low = na ? a[0] : 0;
        parity ^= (unsigned)twos & ((unsigned)(low >> 1) ^ (unsigned)(low >> 2));
        if (left->negative)
            parity ^= (unsigned)(b[0] >> 1);
        result = jacobi_spans(a, na, b, nb, parity, b + count, b + 2 * count);
    }
    if (storage != small)
        free(storage);
    return result;
}

static int word_residue_symbol(const number_integer_view_t *left, const number_integer_view_t *right,
                                unsigned parity)
{
    uint64_t b = right->words[0], low = left->count ? left->words[0] : 0;
    unsigned twos = (unsigned)__builtin_ctzll(b);
    if (twos && !(low & 1))
        return 0;
    parity ^= twos & (unsigned)((low >> 1) ^ (low >> 2));
    b >>= twos;
    if (left->negative)
        parity ^= (unsigned)(b >> 1);
    if (b == 1)
        return parity & 1 ? -1 : 1;
    uint64_t remainder = left->count <= 1 ? low : numz_remainder_word(left->words, left->count, b);
    return jacobi_word(remainder, b, parity);
}

static int pair_residue_symbol(const number_integer_view_t *left, const number_integer_view_t *right,
                                unsigned parity)
{
    unsigned __int128 b = (unsigned __int128)right->words[0] | (unsigned __int128)right->words[1] << 64;
    unsigned twos = trailing128(b);
    uint64_t low = left->count ? left->words[0] : 0;
    if (twos && !(low & 1))
        return 0;
    parity ^= twos & (unsigned)((low >> 1) ^ (low >> 2));
    b >>= twos;
    if (left->negative)
        parity ^= (unsigned)(b >> 1);
    if (!(b >> 64)) {
        uint64_t remainder = left->count <= 1 ? low : numz_remainder_word(left->words, left->count, (uint64_t)b);
        return jacobi_word(remainder, (uint64_t)b, parity);
    }
    unsigned __int128 a = left->count <= 2 ? (unsigned __int128)low |
        (left->count == 2 ? (unsigned __int128)left->words[1] << 64 : 0) :
        numz_remainder_pair(left->words, left->count, b);
    return jacobi_pair(a, b, parity);
}

static int residue_symbol(number_t numerator, number_t denominator, bool positive_odd)
{
    number_integer_view_t left, right;
    if (!num_integer_borrow_pair(&numerator, &denominator, &left, &right)) {
        errno = EINVAL;
        return 0;
    }
    if (positive_odd && (right.negative || !right.count || !(right.words[0] & 1))) {
        errno = EDOM;
        return 0;
    }
    if (!right.count)
        return left.count == 1 && left.words[0] == 1;
    static int (*const kernels[3])(const number_integer_view_t *, const number_integer_view_t *, unsigned) = {
        [0] = word_residue_symbol,
        [1] = pair_residue_symbol,
        [2] = wide_residue_symbol
    };
    return kernels[right.count > 2 ? 2 : right.count - 1](&left, &right, left.negative && right.negative);
}

/* Borrow each magnitude once and retain raw scratch throughout binary reciprocity. */
#if defined(MARS_NUMZ_SYMBOLS_NATIVE)
int num_kronecker_fallback(number_t numerator, number_t denominator)
#else
int num_kronecker(number_t numerator, number_t denominator)
#endif
{
    return residue_symbol(numerator, denominator, false);
}

/* Jacobi restricts the general symbol to positive odd denominators. */
#if defined(MARS_NUMZ_SYMBOLS_NATIVE)
int num_jacobi_fallback(number_t numerator, number_t denominator)
#else
int num_jacobi(number_t numerator, number_t denominator)
#endif
{
    return residue_symbol(numerator, denominator, true);
}

/* Primality is the caller's mathematical precondition; residue evaluation shares Jacobi. */
int num_legendre(number_t numerator, number_t prime)
{
    return num_jacobi(numerator, prime);
}

/* Cancel odd word divisors from the low end and prove exactness with the final carry. */
static bool remove_odd_word(uint64_t *quotient, const uint64_t *input, size_t count,
                             uint64_t divisor, uint64_t inverse, size_t *used)
{
    uint64_t carry = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t digit = (input[i] - carry) * inverse;
        quotient[i] = digit;
        unsigned __int128 product = (unsigned __int128)digit * divisor + carry;
        carry = (uint64_t)(product >> 64);
    }
    if (carry)
        return false;
    while (count && !quotient[count - 1])
        --count;
    *used = count;
    return true;
}

/* Keep failed quotient candidates separate from the last exact magnitude. */
static int remove_word_factor(const number_integer_view_t *number, uint64_t divisor,
                               number_t *reduced, size_t *multiplicity)
{
    size_t count = number->count;
    if (count > SIZE_MAX / sizeof(uint64_t) / 2) {
        errno = EOVERFLOW;
        return -1;
    }
    uint64_t local[128], *storage = count <= 64 ? local : malloc(2 * count * sizeof(*storage));
    if (!storage)
        return -1;
    uint64_t *candidate = storage, *other = storage + count;
    const uint64_t *current = number->words;
    uint64_t inverse = 0;
    bool odd = divisor & 1;
    if (odd) {
        inverse = numz_odd_inverse_bytes[(divisor & 255) / 2];
        for (unsigned i = 0; i < 3; ++i)
            inverse *= 2 - divisor * inverse;
    }
    size_t removed = 0;
    for (;;) {
        size_t next;
        if (odd) {
            if (!remove_odd_word(candidate, current, count, divisor, inverse, &next))
                break;
        } else {
            numz_word_division_t division = numz_words_div_word(candidate, current, count, divisor);
            if (division.remainder)
                break;
            next = division.quotient_count;
        }
        ++removed;
        current = candidate;
        uint64_t *completed = candidate;
        candidate = other;
        other = completed;
        count = next;
    }
    number_t result = num_integer_from_words(current, count, number->negative);
    if (storage != local)
        free(storage);
    if (!num_is_valid(result))
        return -1;
    num_destroy(reduced);
    *reduced = result;
    *multiplicity = removed;
    return 0;
}

/* Preserve the input's sign while removing positive-magnitude factors transactionally. */
int num_remove_factor(number_t number, number_t factor, number_t *reduced, size_t *multiplicity)
{
    number_integer_view_t a, b;
    if (!reduced || !multiplicity || !num_integer_borrow_pair(&number, &factor, &a, &b) || !a.count ||
        !b.count || (b.count == 1 && b.words[0] == 1)) {
        errno = EDOM;
        return -1;
    }
    if (b.count == 1)
        return remove_word_factor(&a, b.words[0], reduced, multiplicity);
    number_t result = num_clone(number), magnitude = num_abs(factor);
    size_t count = 0;
    while (num_is_valid(result) && num_is_valid(magnitude)) {
        number_t q = {0}, r = {0};
        if (num_divmod(result, magnitude, &q, &r))
            goto fail;
        bool divides = num_is_zero(r);
        num_destroy(&r);
        if (!divides) {
            num_destroy(&q);
            num_destroy(&magnitude);
            num_destroy(reduced);
            *reduced = result;
            *multiplicity = count;
            return 0;
        }
        num_destroy(&result);
        result = q;
        if (count == SIZE_MAX) {
            errno = EOVERFLOW;
            goto fail;
        }
        ++count;
    }
fail:
    num_destroy(&result);
    num_destroy(&magnitude);
    return -1;
}
