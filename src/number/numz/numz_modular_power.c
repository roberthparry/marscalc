/**
 * @file numz_modular_power.c
 * @brief Exact buffered modular exponentiation with odd-modulus Montgomery reduction.
 *
 * One conversion places the signed base in radix-scaled form. Squaring and
 * multiplication then reuse fixed residue and product spans, without division
 * or numerical ownership changes per exponent bit. Final cancellation restores
 * the ordinary residue. The owner supplies all workspace and constructs only
 * the final result; arbitrary-width exponents and leading zero residues remain exact.
 * Moduli2^k-1 instead keep ordinary residues and fold the high product at their exact binary
 * boundary. Their variable-time window schedule shares the same complete exponent traversal.
 */
#include <stdint.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_MODULAR_INTERNAL_ACCESS
#include "numz_modular.h"

typedef struct _modular_plan_t modular_plan_t;

struct _modular_plan_t {
    const uint64_t *modulus;
    size_t count;
    uint64_t inverse;
    uint64_t *product;
    uint64_t *multiply_workspace;
    unsigned boundary;
    bool folded;
    void (*multiply)(uint64_t *, const uint64_t *, const uint64_t *, const modular_plan_t *);
    void (*finish)(uint64_t *, const uint64_t *, const modular_plan_t *);
};

static size_t normalised_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

/* Reserve one conversion frame or one recursive product frame, whichever is larger. */
size_t numz_powmod_storage_words(size_t base_count, size_t modulus_count)
{
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (!modulus_count || modulus_count > (limit - 3) / 23)
        return SIZE_MAX;
    size_t retained = modulus_count > 2 ? 18 * modulus_count : 2 * modulus_count;
    if (base_count > (limit - retained - 3 * modulus_count - 3) / 3)
        return SIZE_MAX;
    size_t conversion = 3 * base_count + 3 * modulus_count + 3;
    size_t multiply = numz_multiply_workspace_words(modulus_count, modulus_count);
    size_t square = numz_square_workspace_words(modulus_count);
    if (square > multiply)
        multiply = square;
    if (multiply == SIZE_MAX || multiply > limit - retained - 2 * modulus_count - 2)
        return SIZE_MAX;
    size_t product = 2 * modulus_count + 2 + multiply;
    return retained + (conversion > product ? conversion : product);
}

static void cancel_product(uint64_t *output, const modular_plan_t *plan)
{
    numz_montgomery_reduce_relaxed(output, plan->product, plan->modulus, plan->count, plan->inverse);
}

static void residue_product(const uint64_t *left, const uint64_t *right, const modular_plan_t *plan)
{
    size_t na = normalised_count(left, plan->count), nb = normalised_count(right, plan->count);
    if (left == right)
        (void)numz_multiply_square(plan->product, left, na, plan->multiply_workspace);
    else
        (void)numz_multiply_words(plan->product, left, na, right, nb, plan->multiply_workspace);
    size_t written = na && nb ? na + nb : 0;
    memset(plan->product + written, 0, (2 * plan->count + 1 - written) * sizeof(uint64_t));
}

static void multiply_residue(uint64_t *output, const uint64_t *left, const uint64_t *right,
                              const modular_plan_t *plan)
{
    residue_product(left, right, plan);
    cancel_product(output, plan);
}

/* For M=2^k-1 and P<M^2, P mod M equals its low k bits plus its high bits. The
 * sum is below2^(k+1)-2, so folding its one excess bit leaves at most M. Only
 * equality with M needs a final zero reduction; no division or approximation occurs. */
static void multiply_folded(uint64_t *output, const uint64_t *left, const uint64_t *right,
                             const modular_plan_t *plan)
{
    residue_product(left, right, plan);
    const uint64_t *product = plan->product;
    size_t n = plan->count;
    unsigned part = plan->boundary;
    uint64_t carry = 0;
    for (size_t i = 0; i < n; ++i) {
        uint64_t high = part ? product[i + n - 1] >> part | product[i + n] << (64 - part) : product[i + n];
        uint64_t low = i + 1 == n ? product[i] & plan->modulus[i] : product[i];
        unsigned __int128 sum = (unsigned __int128)low + high + carry;
        output[i] = sum;
        carry = sum >> 64;
    }
    if (part) {
        carry = output[n - 1] >> part;
        output[n - 1] &= plan->modulus[n - 1];
    }
    for (size_t i = 0; carry && i < n; ++i) {
        uint64_t before = output[i];
        output[i] += carry;
        carry = output[i] < before;
    }
    for (size_t i = 0; i < n; ++i)
        if (output[i] != plan->modulus[i]) return;
    memset(output, 0, n * sizeof *output);
}

static void finish_folded(uint64_t *output, const uint64_t *residue, const modular_plan_t *plan)
{
    memcpy(output, residue, plan->count * sizeof *output);
}

static void multiply_pair(uint64_t *output, const uint64_t *left, const uint64_t *right,
                           const modular_plan_t *plan)
{
    numz_montgomery_pair(output, left, right, plan->modulus, plan->inverse);
}

static void multiply_base(uint64_t *output, const uint64_t *left, const uint64_t *right,
                           const modular_plan_t *plan)
{
    if (left == right)
        (void)numz_words_square(plan->product, left, plan->count);
    else
        (void)numz_words_mul(plan->product, left, plan->count, right, plan->count);
    plan->product[2 * plan->count] = 0;
    cancel_product(output, plan);
}

static void finish_residue(uint64_t *output, const uint64_t *residue, const modular_plan_t *plan)
{
    memcpy(plan->product, residue, plan->count * sizeof(*residue));
    memset(plan->product + plan->count, 0, (plan->count + 1) * sizeof(*plan->product));
    numz_montgomery_reduce(output, plan->product, plan->modulus, plan->count, plan->inverse);
}

static void finish_pair(uint64_t *output, const uint64_t *residue, const modular_plan_t *plan)
{
    numz_montgomery_pair_exit(output, residue, plan->modulus, plan->inverse);
}

static void convert_base(uint64_t *output, const uint64_t *base, size_t base_count,
                           const uint64_t *modulus, size_t n, uint64_t *workspace)
{
    if (n == 1) {
        uint64_t residue = numz_remainder_word(base, base_count, modulus[0]);
        output[0] = numz_divide_digit(residue, 0, modulus[0]).remainder;
        return;
    }
    size_t count = n + base_count;
    uint64_t *quotient = workspace + count, *division = quotient + base_count + 1;
    memset(workspace, 0, n * sizeof(*workspace));
    memcpy(workspace + n, base, base_count * sizeof(*base));
    if (n == 2) {
        unsigned __int128 divisor = ((unsigned __int128)modulus[1] << 64) | modulus[0];
        unsigned __int128 residue = numz_remainder_pair(workspace, count, divisor);
        output[0] = (uint64_t)residue;
        output[1] = (uint64_t)(residue >> 64);
        return;
    }
    size_t rest;
    (void)numz_divide_magnitudes(quotient, output, workspace, count, modulus, n, division, &rest);
}

/* Ordinary folded residues need no radix factor, including bases longer than the modulus. */
static void convert_folded_base(uint64_t *output, const uint64_t *base, size_t count,
                                 const uint64_t *modulus, size_t n, uint64_t *workspace)
{
    bool below = count < n;
    if (count == n) {
        size_t unmatched = n;
        while (unmatched && base[unmatched - 1] == modulus[unmatched - 1]) --unmatched;
        below = unmatched && base[unmatched - 1] < modulus[unmatched - 1];
    }
    if (below) {
        memcpy(output, base, count * sizeof *output);
        memset(output + count, 0, (n - count) * sizeof *output);
        return;
    }
    size_t remainder;
    (void)numz_divide_magnitudes(workspace, output, base, count, modulus, n,
                                  workspace + count - n + 1, &remainder);
    memset(output + remainder, 0, (n - remainder) * sizeof *output);
}

/* A single linear pass over public modulus words selects an exact reduction policy for all exponent bits. */
static bool binary_boundary_modulus(const uint64_t *modulus, size_t count)
{
    if (count < 3 || (modulus[count - 1] & (modulus[count - 1] + 1))) return false;
    for (size_t i = 0; i + 1 < count; ++i)
        if (modulus[i] != UINT64_MAX) return false;
    return true;
}

/* An ordinary one-word factor preserves a Montgomery residue's radix factor. Its exact product
 * needs at most one extra word and two quotient words. The unused window-table span supplies
 * disjoint normalisation scratch, without a full residue product or another cancellation. */
static void multiply_small(uint64_t *output, uint64_t factor, const modular_plan_t *plan, uint64_t *scratch)
{
    size_t n = plan->count;
    uint64_t *product = plan->product;
    if (factor > 1 && !(factor & (factor - 1)))
        product[n] = numz_shift_left_words(product, output, n, (unsigned)__builtin_ctzll(factor));
    else
        product[n] = numz_words_mul_word(product, output, n, factor);
    size_t count = normalised_count(product, n + 1), common = n;
    if (count == n)
        while (common && product[common - 1] == plan->modulus[common - 1]) --common;
    if (count < n || (count == n && common && product[common - 1] < plan->modulus[common - 1])) {
        memcpy(output, product, n * sizeof *output);
        return;
    }
    if (plan->modulus[n - 1] >= (UINT64_C(1) << 63)) {
        /* The product is already private, and an ordinary factor gives at most two quotient
         * words. Borrow the normalised modulus throughout the exponent traversal, retaining
         * disjoint quotient scratch instead of rebuilding its shift and copied divisor. */
        product[count] = 0;
        numz_divide_normalised(scratch, product, count, plan->modulus, n);
        memcpy(output, product, n * sizeof *output);
        return;
    }
    size_t remainder;
    (void)numz_divide_magnitudes(product + n + 1, output, product, count, plan->modulus, n, scratch, &remainder);
    memset(output + remainder, 0, (n - remainder) * sizeof *output);
}

/* Choose the widest complete odd-digit table whose ordinary powers all fit one machine word. */
static unsigned small_powers(uint64_t base, uint64_t powers[64])
{
    powers[0] = 1;
    unsigned count = 1;
    while (count < 64 && !__builtin_mul_overflow(powers[count - 1], base, powers + count)) ++count;
    return count >= 64 ? 6 : count >= 32 ? 5 : count >= 16 ? 4 : count >= 8 ? 3 : 0;
}

/* Both variable-time window policies read the same exact exponent digits and word-boundary zero runs. */
static size_t window_digit(const uint64_t *exponent, size_t remaining, unsigned width, unsigned *digit)
{
    size_t low = remaining > width ? remaining - width : 0;
    while (!((exponent[low / 64] >> (low % 64)) & 1)) ++low;
    *digit = 0;
    for (size_t bit = remaining; bit-- > low;)
        *digit = *digit * 2 + ((exponent[bit / 64] >> (bit % 64)) & 1);
    return low;
}

/* Keep the small-factor schedule separate so dense arbitrary bases retain their original hot loop. */
static bool small_window_power(uint64_t *result, uint64_t base, uint64_t *scratch,
                                const uint64_t *exponent, size_t bits, const modular_plan_t *plan)
{
    uint64_t powers[64];
    unsigned width = small_powers(base, powers);
    if (!width) return false;
    bool first = true;
    size_t remaining = bits;
    while (remaining) {
        size_t high = remaining - 1;
        if (!((exponent[high / 64] >> (high % 64)) & 1)) {
            plan->multiply(result, result, result, plan);
            --remaining;
            continue;
        }
        unsigned digit;
        size_t low = window_digit(exponent, remaining, width, &digit);
        if (first) {
            if (plan->folded) convert_folded_base(result, powers + digit, 1, plan->modulus, plan->count, scratch);
            else convert_base(result, powers + digit, 1, plan->modulus, plan->count, scratch);
            first = false;
        } else {
            for (size_t bit = low; bit < remaining; ++bit) plan->multiply(result, result, result, plan);
            multiply_small(result, powers[digit], plan, scratch);
        }
        remaining = low;
    }
    return true;
}

/* Variable-time public exponentiation groups adjacent exponent bits while sharing exact residue kernels. */
static void window_power(uint64_t *result, uint64_t *scaled, uint64_t *powers,
                           const uint64_t *exponent, size_t bits, const modular_plan_t *plan)
{
    unsigned width = bits >= 512 ? 5 : bits >= 128 ? 4 : 3;
    unsigned entries = 1u << (width - 1);
    memcpy(powers, scaled, plan->count * sizeof(*scaled));
    plan->multiply(scaled, scaled, scaled, plan);
    for (unsigned entry = 1; entry < entries; ++entry)
        plan->multiply(powers + entry * plan->count, powers + (entry - 1) * plan->count, scaled, plan);
    bool first = true;
    size_t remaining = bits;
    while (remaining) {
        size_t high = remaining - 1;
        if (!((exponent[high / 64] >> (high % 64)) & 1)) {
            plan->multiply(result, result, result, plan);
            --remaining;
            continue;
        }
        unsigned digit;
        size_t low = window_digit(exponent, remaining, width, &digit);
        const uint64_t *factor = powers + (digit / 2) * plan->count;
        if (first) {
            memcpy(result, factor, plan->count * sizeof(*result));
            first = false;
        } else {
            for (size_t bit = low; bit < remaining; ++bit) plan->multiply(result, result, result, plan);
            plan->multiply(result, result, factor, plan);
        }
        remaining = low;
    }
}

/* Consume every exponent bit in fixed buffers; only the final ordinary residue is published. */
size_t numz_powmod_odd_words(uint64_t *output, const uint64_t *base, size_t base_count, bool negative,
                             const uint64_t *exponent, size_t exponent_count,
                             const uint64_t *modulus, size_t modulus_count, uint64_t *workspace)
{
    size_t n = modulus_count;
    if (!exponent_count) {
        output[0] = 1;
        return 1;
    }
    if (!base_count)
        return 0;
    bool folded = binary_boundary_modulus(modulus, n);
    uint64_t *scaled = workspace, *result = scaled + n, *temporary = result + n;
    if (folded) convert_folded_base(scaled, base, base_count, modulus, n, temporary);
    else convert_base(scaled, base, base_count, modulus, n, temporary);
    if (!normalised_count(scaled, n))
        return 0;
    if (negative)
        (void)numz_words_sub(scaled, modulus, scaled, n);
    uint64_t *powers = temporary;
    if (n > 2) temporary += 16 * n;
    uint64_t inverse = numz_odd_inverse_bytes[(modulus[0] & 255) / 2];
    for (unsigned i = 0; i < 3; ++i)
        inverse *= 2 - modulus[0] * inverse;
    static const struct {
        void (*multiply)(uint64_t *, const uint64_t *, const uint64_t *, const modular_plan_t *);
        void (*finish)(uint64_t *, const uint64_t *, const modular_plan_t *);
    } methods[] = {
        [0] = {multiply_residue, finish_residue},
        [1] = {multiply_pair,    finish_pair   },
        [2] = {multiply_base,    finish_residue},
        [3] = {multiply_folded,  finish_folded },
    };
    unsigned method = folded ? 3 : n == 2 ? 1 : (n <= 9 ? 2 : 0);
    modular_plan_t plan = {.modulus = modulus, .count = n, .inverse = 0 - inverse, .product = temporary,
        .multiply_workspace = temporary + 2 * n + 2,
        .boundary = (64u - (unsigned)__builtin_clzll(modulus[n - 1])) % 64, .folded = folded,
        .multiply = methods[method].multiply, .finish = methods[method].finish};
    if (n > 2 && exponent_count <= SIZE_MAX / 64) {
        size_t bits = (exponent_count - 1) * 64 + 64 - (unsigned)__builtin_clzll(exponent[exponent_count - 1]);
        if (bits >= 64) {
            if (base_count != 1 || negative || !small_window_power(result, base[0], powers, exponent, bits, &plan))
                window_power(result, scaled, powers, exponent, bits, &plan);
            plan.finish(output, result, &plan);
            return normalised_count(output, n);
        }
    }
    memcpy(result, scaled, n * sizeof(*result));
    size_t word = exponent_count - 1;
    unsigned bit = 63 - (unsigned)__builtin_clzll(exponent[word]);
    while (bit || word) {
        if (bit)
            --bit;
        else {
            --word;
            bit = 63;
        }
        plan.multiply(result, result, result, &plan);
        if ((exponent[word] >> bit) & 1)
            plan.multiply(result, result, scaled, &plan);
    }
    plan.finish(output, result, &plan);
    return normalised_count(output, n);
}
