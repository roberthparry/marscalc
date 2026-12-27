/**
 * @file numz_root.c
 * @brief Exact modular odd roots and multiword square roots.
 *
 * Common root algorithms share multiplication and division kernels over
 * caller-owned scratch. Native/portable word seeds remain selected separately.
 * Bounded nth roots retain a separate unit for their libm seed dependency.
 * Root prefixes may omit low-block corrections and use a bounded quotient only when the complete
 * root enclosure settles final rounding. Integer clients requesting remainders retain exact correction.
 * Finite scratch dimensions and upper-root surpluses use a maintained immutable lookup; wider shapes
 * retain the complete general planners. No numerical inputs or results are cached.
 */
#include <errno.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_ROOT_WORKSPACE_INTERNAL_ACCESS
#include "numz_root_workspace_data.inc"

/*
 * Allocation-free odd roots modulo the native word radix.
 *
 * For odd input and degree, lifting an inverse root doubles the proved low-bit
 * precision at each step. The returned ordinary root is exact modulo 2^64;
 * callers must separately verify an integer power before accepting a perfect
 * power. No floating estimate, storage owner or optional instruction is used.
 */
static uint64_t low_power(uint64_t base, unsigned long exponent)
{
    uint64_t result = 1;
    while (exponent) {
        if (exponent & 1)
            result *= base;
        exponent >>= 1;
        if (exponent)
            base *= base;
    }
    return result;
}

/* Lift the unique odd root without constructing an integer owner or performing division. */
uint64_t numz_root_odd_word(uint64_t value, unsigned long degree)
{
    uint64_t inverse = 1;
    for (unsigned bits = 1; bits < 64; bits *= 2)
        inverse *= 2 - (uint64_t)degree * inverse;
    uint64_t reciprocal = value;
    /* Every odd value squared is one modulo eight, giving three initial bits. */
    for (unsigned bits = 3; bits < 64; bits *= 2) {
        uint64_t power = low_power(reciprocal * reciprocal, degree / 2 + 1);
        reciprocal = inverse * (((uint64_t)degree + 1) * reciprocal - value * power);
    }
    return value * low_power(reciprocal * reciprocal, degree / 2);
}

/*
 * Exact four-word square root from a two-word root, one division and a square correction.
 *
 * With B=2^64, split n into its high and low two-word halves. The high root s
 * and remainder r determine q=floor((r*B+a1)/(2*s)), clamped to one word.
 * Subtracting q^2 identifies the sole possible root decrement. Normalisation
 * proves s>=B/2, bounding that correction without iterative owning arithmetic.
 */
static unsigned __int128 quad_estimate(const uint64_t *input, unsigned __int128 *residual)
{
    uint64_t a1 = input[1], a2 = input[2], a3 = input[3];
    uint64_t s = numz_isqrt_pair(a2, a3), q;
    unsigned __int128 high = ((unsigned __int128)a3 << 64) | a2;
    unsigned __int128 r = high - (unsigned __int128)s * s, u;
    if (r >= (unsigned __int128)s * 2) {
        q = UINT64_MAX;
        u = (unsigned __int128)s * 2 + a1;
    } else {
        /* The denominator is even, so halving the numerator first preserves its quotient. */
        numz_digit_division_t part = numz_divide_digit((uint64_t)(r >> 1),
                                                       ((uint64_t)r << 63) | (a1 >> 1), s);
        q = part.quotient;
        u = (unsigned __int128)part.remainder * 2 + (a1 & 1);
    }
    if (residual)
        *residual = u;
    return (unsigned __int128)s << 64 | q;
}

/* The normalised quotient is already within one unit; floating callers prove final rounding separately. */
#if !defined(MARS_NUMZ_QUAD_ESTIMATE_NATIVE)
unsigned __int128 num_integer_sqrt_quad_estimate(const uint64_t *input)
{
    return quad_estimate(input, NULL);
}

/* The portable word kernel already supplies the stronger one-unit enclosure. */
unsigned __int128 num_integer_sqrt_quad_coarse(const uint64_t *input)
{
    return quad_estimate(input, NULL);
}

/* A missing least-significant source word changes the real root by less than one integer unit. */
unsigned __int128 num_integer_sqrt_quad_prefix(uint64_t low, uint64_t middle, uint64_t high)
{
    const uint64_t input[4] = {0, low, middle, high};
    return quad_estimate(input, NULL);
}
#endif

/* Recombine exact high-root and quotient information using unsigned carry/borrow arithmetic. */
void numz_isqrt_quad(const uint64_t *input, uint64_t *root, uint64_t *remainder)
{
    unsigned __int128 u, estimate = quad_estimate(input, &u);
    uint64_t a0 = input[0], q = (uint64_t)estimate, s = (uint64_t)(estimate >> 64);
    unsigned __int128 square = (unsigned __int128)q * q;
    uint64_t low = a0 - (uint64_t)square, borrow = a0 < (uint64_t)square;
    unsigned __int128 subtrahend = (square >> 64) + borrow;
    uint64_t middle = (uint64_t)u - (uint64_t)subtrahend;
    int top = (int)(u >> 64) - (int)(subtrahend >> 64) - ((uint64_t)u < (uint64_t)subtrahend);
    if (top < 0) {
        if (!q)
            --s;
        --q;
        if (remainder) {
            unsigned __int128 sum = (unsigned __int128)low + (q << 1) + 1;
            low = (uint64_t)sum;
            sum = (unsigned __int128)middle + ((s << 1) | (q >> 63)) + (sum >> 64);
            middle = (uint64_t)sum;
            top += (int)(s >> 63) + (int)(sum >> 64);
        }
    }
    root[0] = q;
    root[1] = s;
    if (remainder) {
        remainder[0] = low;
        remainder[1] = middle;
        remainder[2] = (uint64_t)top;
    }
}

/*
 * Exact eight-word square root using the existing four-word root and word-span kernels.
 *
 * The base is 2^128. One normalised division estimates the low two root words;
 * one two-word square and a bounded decrement complete the result. No owning
 * arithmetic, allocation or floating-point result enters the recombination.
 */
/* Reuse the exact high root and normalised division rather than iterating full-width quotients. */
void numz_isqrt_oct(const uint64_t *input, uint64_t *root, uint64_t *remainder)
{
    uint64_t a0 = input[0], a1 = input[1], a2 = input[2], a3 = input[3];
    uint64_t s[2], r[3], q[3], u[3];
    numz_isqrt_quad(input + 4, s, r);
    unsigned __int128 high_root = ((unsigned __int128)s[1] << 64) | s[0];
    unsigned __int128 high_rest = ((unsigned __int128)r[1] << 64) | r[0];
    if (r[2] && high_rest >= (high_root << 1)) {
        q[0] = q[1] = UINT64_MAX;
        unsigned __int128 sum = (unsigned __int128)(s[0] << 1) + a2;
        u[0] = (uint64_t)sum;
        sum = (unsigned __int128)((s[1] << 1) | (s[0] >> 63)) + a3 + (sum >> 64);
        u[1] = (uint64_t)sum;
        u[2] = (s[1] >> 63) + (uint64_t)(sum >> 64);
    } else {
        /* floor(N/(2*S)) equals floor(floor(N/2)/S), whose quotient fits two words. */
        uint64_t dividend[5] = {
            (a2 >> 1) | (a3 << 63), (a3 >> 1) | (r[0] << 63),
            (r[0] >> 1) | (r[1] << 63), (r[1] >> 1) | (r[2] << 63), 0
        };
        numz_divide_normalised(q, dividend, 4, s, 2);
        u[0] = (dividend[0] << 1) | (a2 & 1);
        u[1] = (dividend[1] << 1) | (dividend[0] >> 63);
        u[2] = dividend[1] >> 63;
    }
    uint64_t square[4] = {0}, residual[5] = {a0, a1, u[0], u[1], u[2]};
    numz_words_square(square, q, q[1] ? 2 : q[0] ? 1 : 0);
    int top = (int)u[2] - (int)numz_words_sub_inplace(residual, square, 4);
    root[0] = q[0];
    root[1] = q[1];
    root[2] = s[0];
    root[3] = s[1];
    if (top < 0) {
        for (size_t i = 0; i < 4; ++i)
            if (root[i]--)
                break;
        if (remainder) {
            uint64_t previous = 1, carry = 0;
            for (size_t i = 0; i < 4; ++i) {
                uint64_t term = (root[i] << 1) | previous;
                previous = root[i] >> 63;
                unsigned __int128 sum = (unsigned __int128)residual[i] + term + carry;
                residual[i] = (uint64_t)sum;
                carry = (uint64_t)(sum >> 64);
            }
            top += (int)previous + (int)carry;
        }
    }
    if (remainder) {
        for (size_t i = 0; i < 4; ++i)
            remainder[i] = residual[i];
        remainder[4] = (uint64_t)top;
    }
}

/* Share the selected exact two-word root without exposing the private integer module's interface. */
uint64_t num_integer_sqrt_pair(uint64_t low, uint64_t high)
{
    return numz_isqrt_pair(low, high);
}

/* Normalise once for the existing exact root kernels and retain no numerical owners. */
size_t num_integer_sqrt_words(uint64_t *root, uint64_t *remainder, const number_integer_view_t *input)
{
    if (!input || input->count > 16 || (input->count && (!input->words || !root || !remainder ||
                                                      !input->words[input->count - 1]))) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    size_t count = input->count;
    if (!count)
        return 0;
    if (!(count & 1) && input->words[count - 1] >= (UINT64_C(1) << 62)) {
        uint64_t workspace[64];
        memset(remainder, 0, count * sizeof(uint64_t));
        numz_isqrt_recursive(input->words, count, root, remainder, workspace);
        return count / 2;
    }
    if (count <= 2) {
        root[0] = numz_isqrt_pair(input->words[0], count == 2 ? input->words[1] : 0);
    } else {
        size_t capacity = (count + 1) & ~(size_t)1;
        size_t shift = (capacity - count) * 64 + ((unsigned)__builtin_clzll(input->words[count - 1]) & ~1u);
        /* The shared left shift may write one zero carry beyond the significant normalised span. */
        uint64_t normalised[17], expanded[8], workspace[64];
        num_integer_shift_left_words(normalised, input, shift);
        if (capacity == 4)
            numz_isqrt_quad(normalised, expanded, NULL);
        else if (capacity == 8)
            numz_isqrt_oct(normalised, expanded, NULL);
        else
            numz_isqrt_recursive(normalised, capacity, expanded, NULL, workspace);
        number_integer_view_t high = {.words = expanded, .count = capacity / 2};
        num_integer_shift_right_words(root, &high, shift / 2, NULL, NULL);
    }
    size_t nr = (count + 1) / 2;
    while (nr && !root[nr - 1])
        --nr;
    uint64_t square[16] = {0};
    numz_words_square(square, root, nr);
    numz_words_sub(remainder, input->words, square, count);
    return nr;
}

/* A fixed-grid caller needs only the floor root, so skip a second square and remainder owner. */
size_t num_integer_sqrt_floor_words(uint64_t *root, const number_integer_view_t *input)
{
    if (!input || (input->count && (!input->words || !root || !input->words[input->count - 1]))) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    size_t count = input->count;
    if (!count)
        return 0;
    if (count <= 2) {
        root[0] = numz_isqrt_pair(input->words[0], count == 2 ? input->words[1] : 0);
        return 1;
    }
    if (count >= SIZE_MAX - 1) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    size_t capacity = (count + 1) & ~(size_t)1, half = capacity / 2;
    size_t workspace_count = numz_root_workspace_words(capacity);
    if (capacity >= SIZE_MAX / sizeof(uint64_t) || half >= SIZE_MAX / sizeof(uint64_t) - capacity - 1 ||
        workspace_count > SIZE_MAX / sizeof(uint64_t) - capacity - half - 1) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    size_t slots = capacity + 1 + half + workspace_count;
    uint64_t local[slots <= 1024 ? slots : 1];
    uint64_t *storage = slots <= 1024 ? local : malloc(slots * sizeof(uint64_t));
    if (!storage)
        return SIZE_MAX;
    unsigned normalising = (unsigned)__builtin_clzll(input->words[count - 1]) & ~1u;
    size_t shift = (capacity - count) * 64 + normalising;
    const uint64_t *source = input->words;
    uint64_t *expanded = storage + capacity + 1, *scratch = expanded + half;
    bool ok = true;
    if (shift) {
        ok = num_integer_shift_left_words(storage, input, shift) != SIZE_MAX;
        source = storage;
    }
    if (ok) {
        numz_isqrt_recursive(source, capacity, shift ? expanded : root, NULL, scratch);
        if (shift) {
            number_integer_view_t view = {.words = expanded, .count = half};
            ok = num_integer_shift_right_words(root, &view, shift / 2, NULL, NULL) != SIZE_MAX;
        }
    }
    if (storage != local)
        free(storage);
    return ok ? half : SIZE_MAX;
}

/* Preserve the exact remainder witness already computed by the normalised root kernel. */
bool num_integer_sqrt_normalised_words(uint64_t *root, const uint64_t *input, size_t count)
{
    uint64_t remainder[9], workspace[64];
    numz_isqrt_recursive(input, count, root, remainder, workspace);
    uint64_t nonzero = 0;
    for (size_t i = 0; i <= count / 2; ++i)
        nonzero |= remainder[i];
    return nonzero != 0;
}

/*
 * Borrowed-span divide-and-recombine integer roots above the native base cases.
 *
 * Each level takes one root of the high half, divides its shifted remainder by
 * twice that root and squares the resulting low root block. Normalisation bounds
 * the final correction to one decrement. Workspace is planned once by the owner;
 * no recursive allocation or owning-number arithmetic is performed here.
 */
/* Parent-local arrays and child/square scratch have disjoint, independently checked bounds. */
size_t numz_root_workspace_general_words(size_t count)
{
    if (count < 2 || (count & 1))
        return SIZE_MAX;
    if (count == 2 || count == 4 || count == 8)
        return 0;
    size_t words = count / 2, block = words / 2, high = words - block;
    if (words > (SIZE_MAX - 4) / 3)
        return SIZE_MAX;
    size_t own = 3 * words + 4, child = numz_root_workspace_general_words(2 * high);
    size_t square = numz_square_workspace_words(block);
    size_t divided = numz_divide_recursive_selected(words, high) ? numz_divide_blocks_storage_words(words) : 0;
    if (child == SIZE_MAX || square == SIZE_MAX || divided == SIZE_MAX)
        return SIZE_MAX;
    size_t shared = child > square ? child : square;
    if (divided > shared)
        shared = divided;
    return own > SIZE_MAX - shared ? SIZE_MAX : own + shared;
}

/* Exact finite shape metadata avoids repeated recursive planning, including on the first call. */
size_t numz_root_workspace_words(size_t count)
{
    if (count < 2 || (count & 1))
        return SIZE_MAX;
    if (count == 2 || count == 4 || count == 8)
        return 0;
    return count <= NUMZ_ROOT_WORKSPACE_LIMIT ? root_plans[count / 2].workspace :
                                               numz_root_workspace_general_words(count);
}

/* The same upper-root surplus is used by admission and by the bounded quotient's final witness. */
static size_t root_quotient_radius(size_t count)
{
    if (count <= NUMZ_ROOT_WORKSPACE_LIMIT)
        return root_plans[count / 2].radius;
    size_t n = count / 2;
    return numz_divide_bounded_surplus(n, n - n / 2) + 1;
}

/* Count-two base cases retain the full exact remainder needed by a higher root level. */
static void root_pair(const uint64_t *input, uint64_t *root, uint64_t *remainder)
{
    uint64_t result = numz_isqrt_pair(input[0], input[1]);
    root[0] = result;
    if (remainder) {
        unsigned __int128 n = ((unsigned __int128)input[1] << 64) | input[0];
        unsigned __int128 rest = n - (unsigned __int128)result * result;
        remainder[0] = (uint64_t)rest;
        remainder[1] = (uint64_t)(rest >> 64);
    }
}

/* Complete the one possible low-block decrement using the already retained division remainder. */
static void finish_isqrt_blocks(const uint64_t *input, size_t count, uint64_t *root,
                                uint64_t *remainder, uint64_t *workspace)
{
    size_t n = count / 2, k = n / 2, h = n - k;
    uint64_t *high_rest = workspace, *dividend = high_rest + h + 1;
    uint64_t *quotient = dividend + n + 1, *square = quotient + k + 2;
    uint64_t *shared = square + n;
    size_t q_count = k;
    while (q_count && !quotient[q_count - 1])
        --q_count;
    numz_multiply_square(square, quotient, q_count, shared);
    memset(square + 2 * q_count, 0, (n - 2 * q_count) * sizeof(*square));
    uint64_t *rest = remainder ? remainder : dividend;
    memcpy(rest, input, k * sizeof(*rest));
    memcpy(rest + k, high_rest, (h + 1) * sizeof(*rest));
    int top = (int)high_rest[h] - (int)numz_words_sub_inplace(rest, square, n);
    if (top < 0) {
        for (size_t i = 0; i < n; ++i)
            if (root[i]--)
                break;
        if (remainder) {
            uint64_t previous = 1, carry = 0;
            for (size_t i = 0; i < n; ++i) {
                uint64_t term = (root[i] << 1) | previous;
                previous = root[i] >> 63;
                unsigned __int128 sum = (unsigned __int128)rest[i] + term + carry;
                rest[i] = (uint64_t)sum;
                carry = (uint64_t)(sum >> 64);
            }
            top += (int)previous + (int)carry;
        }
    }
    if (remainder)
        remainder[n] = (uint64_t)top;
}

/* Select the required enclosure before the division; exact integer callers retain full correction. */
typedef enum {
    ROOT_EXACT,
    ROOT_TERMINAL_ESTIMATE,
    ROOT_BOUNDED_QUOTIENT
} root_strategy_t;

/* Return the upper candidate's maximum integer surplus; exact remainder state exists only on exact division. */
static size_t isqrt_blocks(const uint64_t *input, size_t count, uint64_t *root,
                            uint64_t *remainder, uint64_t *workspace, root_strategy_t strategy)
{
    if (count == 2) {
        root_pair(input, root, remainder);
        return 0;
    }
    if (count == 4) {
        numz_isqrt_quad(input, root, remainder);
        return 0;
    }
    if (count == 8 && strategy == ROOT_EXACT) {
        numz_isqrt_oct(input, root, remainder);
        return 0;
    }
    size_t n = count / 2, k = n / 2, h = n - k;
    uint64_t *high_rest = workspace, *dividend = high_rest + h + 1;
    uint64_t *quotient = dividend + n + 1, *square = quotient + k + 2;
    uint64_t *shared = square + n, *s = root + k;
    numz_isqrt_recursive(input + 2 * k, 2 * h, s, high_rest, shared);
    bool clamp = high_rest[h] != 0;
    if (clamp) {
        for (size_t i = h; i-- > 0;) {
            uint64_t twice = (s[i] << 1) | (i ? s[i - 1] >> 63 : 0);
            if (high_rest[i] != twice) {
                clamp = high_rest[i] > twice;
                break;
            }
        }
    }
    if (clamp) {
        uint64_t carry = 0;
        for (size_t i = 0; i < h; ++i) {
            if (i < k)
                quotient[i] = UINT64_MAX;
            uint64_t twice = (s[i] << 1) | (i ? s[i - 1] >> 63 : 0);
            unsigned __int128 sum = (unsigned __int128)twice + (i < k ? input[k + i] : 0) + carry;
            high_rest[i] = (uint64_t)sum;
            carry = (uint64_t)(sum >> 64);
        }
        high_rest[h] = 1 + carry;
    } else {
        if (n >= 32) {
            /* Join the two independently shifted borrowed spans at their shared boundary.
             * The remainder's extra word is at most one, so its shifted top word is zero. */
            num_integer_shift_right_span(dividend, input + k, k, 1);
            dividend[k - 1] |= high_rest[0] << 63;
            num_integer_shift_right_span(dividend + k, high_rest, h + 1, 1);
        } else {
            /* Tiny recursive frames avoid three out-of-line shift calls. Keep the final
             * source boundary outside the loop, allowing ordinary adjacent-word loads. */
            for (size_t i = 0; i + 1 < k; ++i)
                dividend[i] = (input[k + i] >> 1) | (input[k + i + 1] << 63);
            dividend[k - 1] = (input[2 * k - 1] >> 1) | (high_rest[0] << 63);
            for (size_t i = 0; i < h; ++i)
                dividend[k + i] = (high_rest[i] >> 1) | (high_rest[i + 1] << 63);
        }
        dividend[n] = 0;
        if (strategy == ROOT_BOUNDED_QUOTIENT) {
            size_t used = h >= 48 && n - h >= 24 ?
                numz_divide_bounded_prepared(quotient, dividend, n, s, h, shared) :
                num_integer_divide_bounded_words(quotient, dividend, n, s, h);
            /* A surplus crossing the low-block radix is rare; retain the exact high-root representation. */
            if (used > k)
                return isqrt_blocks(input, count, root, remainder, workspace, ROOT_TERMINAL_ESTIMATE);
            memcpy(root, quotient, k * sizeof(*root));
            return root_quotient_radius(count);
        }
        if (numz_divide_recursive_selected(n, h))
            numz_divide_prepared_blocks(quotient, dividend, n, s, h, shared);
        else
            numz_divide_normalised(quotient, dividend, n, s, h);
        if (n >= 32) {
            high_rest[h] = numz_shift_left_words(high_rest, dividend, h, 1);
            high_rest[0] |= input[k] & 1;
        } else {
            uint64_t previous = input[k] & 1;
            for (size_t i = 0; i < h; ++i) {
                high_rest[i] = (dividend[i] << 1) | previous;
                previous = dividend[i] >> 63;
            }
            high_rest[h] = previous;
        }
    }
    memcpy(root, quotient, k * sizeof(*root));
    /* The divided remainder gives an upper root candidate requiring at most one decrement.
     * Floating callers can certify the whole one-unit enclosure without squaring this low block. */
    if (strategy != ROOT_EXACT)
        return 1;
    finish_isqrt_blocks(input, count, root, remainder, workspace);
    return 0;
}

/* Integer clients always request the complete final square comparison and exact remainder. */
void numz_isqrt_recursive(const uint64_t *input, size_t count, uint64_t *root,
                           uint64_t *remainder, uint64_t *workspace)
{
    (void)isqrt_blocks(input, count, root, remainder, workspace, ROOT_EXACT);
}

/* Only the terminal low-block correction is omitted; the high root and quotient remain exact. */
void num_integer_sqrt_normalised_estimate_words(uint64_t *root, const uint64_t *input, size_t count)
{
    uint64_t workspace[64];
    (void)isqrt_blocks(input, count, root, NULL, workspace, ROOT_TERMINAL_ESTIMATE);
}

static size_t adjust_root(uint64_t *root, size_t count, int direction)
{
    if (direction < 0) {
        for (size_t i = 0; i < count; ++i)
            if (root[i]--) break;
    } else if (direction > 0) {
        size_t i = 0;
        while (i < count && !++root[i]) ++i;
        if (i == count) root[count++] = 1;
    }
    return count;
}

/* Compare a signed three-word prefix with either sign of a non-zero two-word magnitude. */
static int root_prefix_order(int64_t high, unsigned __int128 low, unsigned __int128 magnitude, bool negative)
{
    int64_t other_high = negative ? -1 : 0;
    unsigned __int128 other_low = negative ? -magnitude : magnitude;
    return high != other_high ? (high > other_high ? 1 : -1) : (low > other_low) - (low < other_low);
}

/* Let S be the terminal upper root, q its low k-word block and T the retained divided remainder.
 * Then N-S*S=T-q*q. For even n, writing q=u*B^(k-1)+v bounds its square, in units B^(n-2),
 * between u*u and u*u+2*u+1. For odd n that prefix lies between floor(u*u/B) and that value+3.
 * T's discarded prefix is below one such unit. Two further endpoint units cover the prefix of S
 * and the quarter-unit in (S+/-1/2)^2. Thus separated signed-prefix intervals settle S-1, S or S+1
 * using just one word square. Ambiguous intervals retain the complete exact low-square correction.
 * This entry admits only integer radicands; a truncated fractional source uses the guarded path. */
static size_t root_unshifted(const uint64_t *input, size_t count, uint64_t *root,
                              uint64_t *remainder, uint64_t *workspace)
{
    size_t n = count / 2;
    bool estimate = count > 8;
    (void)isqrt_blocks(input, count, root, remainder, workspace,
                       estimate ? ROOT_TERMINAL_ESTIMATE : ROOT_EXACT);
    if (estimate) {
        size_t k = n / 2, h = n - k;
        const uint64_t *high_rest = workspace, *quotient = workspace + h + 1 + n + 1;
        unsigned __int128 word = quotient[k - 1], product = word * word;
        unsigned __int128 deficit = h == k ? 2 * word + 1 : 3;
        if (h != k) product >>= 64;
        unsigned __int128 prefix = (unsigned __int128)high_rest[h - 1] << 64 | high_rest[h - 2];
        unsigned __int128 centre = prefix - product;
        int64_t high = (int64_t)high_rest[h] - (prefix < product);
        unsigned __int128 lower = centre - (deficit + 2), upper = centre + 3;
        int64_t lower_high = high - (centre < deficit + 2), upper_high = high + (upper < centre);
        unsigned __int128 bound = (unsigned __int128)root[n - 1] << 64 | root[n - 2];
        if (root_prefix_order(upper_high, upper, bound, true) < 0)
            return adjust_root(root, n, -1);
        if (root_prefix_order(lower_high, lower, bound, false) > 0)
            return adjust_root(root, n, 1);
        if (root_prefix_order(lower_high, lower, bound, true) > 0 &&
            root_prefix_order(upper_high, upper, bound, false) < 0)
            return n;
        finish_isqrt_blocks(input, count, root, remainder, workspace);
    }
    int order = remainder[n] ? 1 : 0;
    for (size_t i = n; !order && i-- > 0;)
        order = (remainder[i] > root[i]) - (remainder[i] < root[i]);
    return adjust_root(root, n, order > 0);
}

/* Certify either a floor prefix or nearest-even result before spending work on an exact final remainder. */
static size_t root_prefix(const uint64_t *input, size_t count, unsigned discarded, bool source_tail,
                          uint64_t *root, bool nearest, uint64_t *remainder, uint64_t *scratch)
{
    size_t n = count / 2;
    bool bounded = count >= 32;
    size_t quotient_radius = bounded ? root_quotient_radius(count) : SIZE_MAX;
    root_strategy_t strategy = bounded &&
        (discarded > 64 || quotient_radius < (UINT64_C(1) << (discarded - 1))) ? ROOT_BOUNDED_QUOTIENT :
        count > 4 && count != 8 ? ROOT_TERMINAL_ESTIMATE : ROOT_EXACT;
    size_t radius = isqrt_blocks(input, count, root, remainder, scratch, strategy);
    unsigned whole = discarded / 64, part = discarded % 64;
    unsigned __int128 mask = discarded == 128 ? ~(unsigned __int128)0 :
                             ((unsigned __int128)1 << discarded) - 1;
    unsigned __int128 half = (unsigned __int128)1 << (discarded - 1);
    unsigned __int128 tail = ((unsigned __int128)(discarded > 64 ? root[1] : 0) << 64 | root[0]) & mask;
    bool upward = nearest && tail > half;
    size_t rounding_radius = radius ? radius : 1;
    bool ambiguous = nearest ? tail >= half - rounding_radius && tail <= half + rounding_radius : tail < radius;
    if (ambiguous) {
        if (strategy == ROOT_BOUNDED_QUOTIENT)
            (void)isqrt_blocks(input, count, root, remainder, scratch, ROOT_EXACT);
        else if (strategy == ROOT_TERMINAL_ESTIMATE)
            finish_isqrt_blocks(input, count, root, remainder, scratch);
        if (nearest) {
            bool inexact = source_tail;
            for (size_t i = 0; i <= n; ++i)
                inexact |= remainder[i] != 0;
            tail = ((unsigned __int128)(discarded > 64 ? root[1] : 0) << 64 | root[0]) & mask;
            bool odd = whole < n && ((root[whole] >> part) & 1);
            upward = tail > half || (tail == half && (odd || inexact));
        }
    }
    size_t used = n - whole;
    if (whole)
        memmove(root, root + whole, used * sizeof(*root));
    if (part)
        numz_shift_right_words_discard(root, root, used, part);
    while (used && !root[used - 1])
        --used;
    return adjust_root(root, used, upward);
}

/* The extra low root word certifies the floor prefix except at a bounded integer boundary. */
size_t numz_isqrt_floor_prefix(const uint64_t *input, size_t count, uint64_t *root, uint64_t *workspace)
{
    return root_prefix(input, count, 64, false, root, false, workspace, workspace + count / 2 + 1);
}

/* Reuse exact high-root state only when the bounded candidate cannot settle nearest-even rounding. */
size_t num_integer_sqrt_rounded_words(const uint64_t *input, size_t count, unsigned discarded,
                                      bool source_tail, uint64_t *root)
{
    if (!input || !root || count < 2 || (count & 1) || discarded > 128 || (!discarded && source_tail) ||
        (discarded > 64 && count < 4)) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    if (count > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    if (input[count - 1] < (UINT64_C(1) << 62)) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    size_t n = count / 2, work = numz_root_workspace_words(count);
    if (work == SIZE_MAX || n + 1 > SIZE_MAX / sizeof(uint64_t) ||
        work > SIZE_MAX / sizeof(uint64_t) - n - 1) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    size_t words = n + 1 + work;
    /* A moderate root and its shared division frame fit in sixteen KiB. Keep that complete
     * bounded frame automatic; wider roots retain one checked temporary allocation. */
    bool automatic = words <= 2048;
    uint64_t local[automatic ? words : 1];
    uint64_t *storage = automatic ? local : malloc(words * sizeof(*storage));
    if (!storage)
        return SIZE_MAX;
    size_t used = discarded ? root_prefix(input, count, discarded, source_tail, root, true, storage, storage + n + 1) :
                              root_unshifted(input, count, root, storage, storage + n + 1);
    if (storage != local)
        free(storage);
    return used;
}
