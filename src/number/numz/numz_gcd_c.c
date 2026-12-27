/**
 * @file numz_gcd_c.c
 * @brief Portable word, pair, residue and Euclidean matrix GCD kernels.
 *
 * This complete C backend works on borrowed magnitudes without numerical
 * owners or approximation. Native builds select separate assembly entries;
 * the common GCD and extended-GCD orchestration is backend independent.
 */
#include <stdint.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"

/*
 * Independent portable single-word GCD with exact short-quotient reduction.
 *
 * An initial remainder handles strongly unequal magnitudes. Binary subtraction
 * then removes common powers of two and reduces odd operands, including zero
 * and full-width unsigned inputs. No storage is allocated or retained.
 */
/* Remove common powers of two and reduce odd magnitudes without allocating storage. */
uint64_t numz_gcd_word(uint64_t left, uint64_t right)
{
    if (!left)
        return right;
    if (!right)
        return left;
    if ((left >> 6) >= right) {
        if (right == 1)
            return 1;
        left %= right;
        if (!left)
            return right;
    } else if ((right >> 6) >= left) {
        if (left == 1)
            return 1;
        right %= left;
        if (!right)
            return left;
    }
    unsigned common = (unsigned)__builtin_ctzll(left | right);
    left >>= (unsigned)__builtin_ctzll(left);
    do {
        right >>= (unsigned)__builtin_ctzll(right);
        uint64_t smaller = left < right ? left : right;
        uint64_t difference = left < right ? right - left : left - right;
        left = smaller;
        right = difference;
        if (left == 1)
            break;
    } while (right);
    return left << common;
}

/* The portable backend keeps the same result contract through its complete unsigned word algorithm. */
uint64_t numz_gcd_finish_word(uint64_t divisor, uint64_t remainder)
{
    return numz_gcd_word(divisor, remainder);
}


/*
 * Independent allocation-free binary GCD for full two-word magnitudes.
 *
 * Both odd magnitudes remain explicit unsigned 128-bit integers. Each step
 * removes the smaller magnitude and the difference's trailing zeroes. Once
 * both fit one word, the established scalar kernel completes the reduction.
 * This portable GNU C path uses no numerical dependency, inline assembly or macros.
 */
static unsigned trailing_zeroes(__uint128_t value)
{
    uint64_t low = (uint64_t)value;
    return low ? (unsigned)__builtin_ctzll(low) : 64u + (unsigned)__builtin_ctzll((uint64_t)(value >> 64));
}

/* Reduce complete magnitudes by value, restoring their common power of two only at the end. */
numz_gcd_pair_t numz_gcd_pair(uint64_t left_low, uint64_t left_high, uint64_t right_low, uint64_t right_high)
{
    __uint128_t left = ((__uint128_t)left_high << 64) | left_low;
    __uint128_t right = ((__uint128_t)right_high << 64) | right_low;
    unsigned common = trailing_zeroes(left | right);
    left >>= trailing_zeroes(left);
    right >>= trailing_zeroes(right);
    while (((left | right) >> 64) && left != right) {
        __uint128_t smaller = left < right ? left : right;
        __uint128_t difference = left < right ? right - left : left - right;
        left = smaller;
        right = difference >> trailing_zeroes(difference);
    }
    __uint128_t gcd = left == right ? left : numz_gcd_word((uint64_t)left, (uint64_t)right);
    gcd <<= common;
    return (numz_gcd_pair_t){(uint64_t)gcd, (uint64_t)(gcd >> 64)};
}

/*
 * Exact low-to-high cancellation for reducing a magnitude against an odd word.
 *
 * An inverse modulo the word radix chooses each cancellation coefficient. Only
 * the high product and subtraction borrow pass to the next word. The resulting
 * scaled, negated residue preserves GCD without a division per input word.
 * This independent portable backend borrows all storage and allocates nothing.
 */
/* Cancel each low word exactly; the final carry stays strictly below the odd divisor. */
uint64_t numz_gcd_odd_residue(const uint64_t *words, size_t count, uint64_t divisor)
{
    uint64_t inverse = numz_odd_inverse_bytes[(divisor & 255) / 2];
    for (unsigned i = 0; i < 3; ++i)
        inverse *= 2 - divisor * inverse;
    uint64_t first = words[0] * inverse;
    uint64_t carry = (uint64_t)(((unsigned __int128)first * divisor) >> 64);
    for (size_t i = 1; i < count; ++i) {
        uint64_t word = words[i], difference = word - carry;
        uint64_t quotient = difference * inverse;
        carry = (uint64_t)(((unsigned __int128)quotient * divisor) >> 64) + (word < carry);
    }
    return carry;
}

/*
 * Portable exact two-word low-end cancellation for greatest-common-divisor reduction.
 *
 * An odd divisor has an inverse modulo the word radix. Cancelling successive
 * low words produces a bounded scaled negative residue with the same GCD.
 * The complete carry stays below the divisor; every intermediate therefore
 * fits unsigned 128-bit arithmetic. Inputs remain borrowed and unchanged.
 */
/* Keep the carry below the odd divisor after every exact low-word cancellation. */
unsigned __int128 numz_gcd_odd_pair_residue(const uint64_t *words, size_t count, unsigned __int128 divisor)
{
    uint64_t low = (uint64_t)divisor, high = (uint64_t)(divisor >> 64);
    uint64_t inverse = numz_odd_inverse_bytes[(low & 255) / 2];
    for (unsigned i = 0; i < 3; ++i)
        inverse *= 2 - low * inverse;
    unsigned __int128 carry = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t old_low = (uint64_t)carry, old_high = (uint64_t)(carry >> 64);
        uint64_t word = words[i], quotient = (word - old_low) * inverse;
        unsigned __int128 product = (unsigned __int128)quotient * low;
        carry = (unsigned __int128)quotient * high + (uint64_t)(product >> 64) + old_high + (word < old_low);
    }
    return carry;
}

/*
 * Independent C fallback for bounded two-word Euclidean transformation batches.
 *
 * Positive inverse-matrix columns accumulate exact quotient steps. Stopping with
 * both remainders and their separation above 2^65 bounds each coefficient below
 * 2^63 for 128-bit prefixes. This also dominates the omitted low-word errors.
 * The function owns no storage, uses no numerical dependencies and retains no state.
 */
/* Estimate a double-word quotient with one native divide; prove it by its complete product. */
static uint64_t prefix_quotient(__uint128_t large, __uint128_t small)
{
    uint64_t high = (uint64_t)(large >> 64);
    unsigned scale = 64u - (unsigned)__builtin_clzll(high);
    uint64_t divisor = (uint64_t)(small >> scale);
    if (!divisor)
        return 0;
    uint64_t q = (uint64_t)(large >> scale) / divisor;
    __uint128_t product;
    if (__builtin_mul_overflow(small, q, &product))
        return 0;
    if (product > large) {
        --q;
        product -= small;
    } else if (large - product >= small) {
        ++q;
        product += small;
    }
    return product <= large && large - product < small ? q : 0;
}

/* Alternating column additions avoid exchanging four coefficients at every quotient. */
numz_gcd_matrix_t numz_gcd_prefix_matrix(uint64_t left_low, uint64_t left_high,
                                        uint64_t right_low, uint64_t right_high)
{
    __uint128_t x = ((__uint128_t)left_high << 64) | left_low;
    __uint128_t y = ((__uint128_t)right_high << 64) | right_low;
    uint64_t a = 1, b = 0, c = 0, d = 1;
    const __uint128_t floor = (__uint128_t)1 << 65;
    if (x < floor || y < floor)
        return (numz_gcd_matrix_t){1, 0, 0, 1};
    if (x < y)
        goto reduce_y;
    for (;;) {
        __uint128_t next = x - y;
        if (next < y) {
            if (next < floor || y - next < floor)
                break;
            b += a;
            d += c;
        } else {
            uint64_t q = prefix_quotient(x, y);
            if (!q)
                break;
            next = x - q * y;
            if (next < floor || y - next < floor)
                break;
            b += q * a;
            d += q * c;
        }
        x = next;
reduce_y:
        next = y - x;
        if (next < x) {
            if (next < floor || x - next < floor)
                break;
            a += b;
            c += d;
        } else {
            uint64_t q = prefix_quotient(y, x);
            if (!q)
                break;
            next = y - q * x;
            if (next < floor || x - next < floor)
                break;
            a += q * b;
            c += q * d;
        }
        y = next;
    }
    if (x >= y)
        return (numz_gcd_matrix_t){(int64_t)d, -(int64_t)b, -(int64_t)c, (int64_t)a};
    return (numz_gcd_matrix_t){-(int64_t)c, (int64_t)a, (int64_t)d, -(int64_t)b};
}


/*
 * Exact C application of proved bounded Euclidean transformation rows.
 *
 * Opposite-signed coefficient products are accumulated with signed carries.
 * Every coefficient comes from a checked prefix reduction, so the complete
 * results are non-negative and fit the original larger magnitude. All spans
 * are borrowed; no storage is allocated or retained.
 */
/* Each row has opposite-signed coefficients and a non-negative full-width result. */
void numz_gcd_apply_matrix(uint64_t *first, uint64_t *second, const uint64_t *left, size_t left_count,
                          const uint64_t *right, size_t right_count, numz_gcd_matrix_t matrix)
{
    uint64_t ca = matrix.a < 0 ? (uint64_t)-matrix.a : (uint64_t)matrix.a;
    uint64_t cb = matrix.b < 0 ? (uint64_t)-matrix.b : (uint64_t)matrix.b;
    uint64_t cc = matrix.c < 0 ? (uint64_t)-matrix.c : (uint64_t)matrix.c;
    uint64_t cd = matrix.d < 0 ? (uint64_t)-matrix.d : (uint64_t)matrix.d;
    size_t count = left_count;
    if (matrix.b > 0) {
        const uint64_t *words = left;
        left = right;
        right = words;
        size_t n = left_count;
        left_count = right_count;
        right_count = n;
        uint64_t c = ca;
        ca = cb;
        cb = c;
        c = cc;
        cc = cd;
        cd = c;
    }
    int64_t carry_a = 0, carry_b = 0;
    for (size_t i = 0; i < count; ++i) {
        uint64_t x = i < left_count ? left[i] : 0, y = i < right_count ? right[i] : 0;
        __int128 a = (__int128)((__uint128_t)ca * x) - (__int128)((__uint128_t)cb * y) + carry_a;
        __int128 b = (__int128)((__uint128_t)cd * y) - (__int128)((__uint128_t)cc * x) + carry_b;
        first[i] = (uint64_t)a;
        second[i] = (uint64_t)b;
        carry_a = (int64_t)(a >> 64);
        carry_b = (int64_t)(b >> 64);
    }
    /* Valid Euclidean rows are non-negative and no larger than the original left
     * magnitude, so the final carries are zero and no extra result word is needed. */
}
