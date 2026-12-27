/**
 * @file numz_products.c
 * @brief Exact powers, factorial products and binomial product trees.
 *
 * Exponentiation and balanced factor products use the same selected
 * multiplication kernels and borrowed scratch. Binomial coefficients
 * finish with exact cancellation; owning result construction stays separate.
 * Large factorials square their halved odd parts and multiply the remaining prime swings.
 * Factorials restore their binary factors together with any requested extra
 * power of two, so even double factorials need no second owning result.
 */
#include <limits.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_PRODUCTS_INTERNAL_ACCESS
#include "numz_products.h"

/*
 * Left-to-right exact integer powers with a single borrowed scratch frame.
 *
 * Start with the base rather than one, saving a full multiply. Each square or
 * product alternates between disjoint buffers. Their initial order ensures the
 * last operation writes directly into the final owner without a copying pass.
 * All magnitude arithmetic uses the existing selected multiplication kernels.
 */
static size_t power_word(uint64_t *output, const uint64_t *base, unsigned long exponent,
                          unsigned top, uint64_t *temporary, uint64_t *workspace)
{
    uint64_t *next = top & 1 ? output : temporary;
    const uint64_t *current = base;
    size_t used = 1;
    for (unsigned bit = top; bit; --bit) {
        if (used == 1) {
            unsigned __int128 square = (unsigned __int128)current[0] * current[0];
            next[0] = (uint64_t)square;
            next[1] = (uint64_t)(square >> 64);
            used = 1 + (next[1] != 0);
        } else {
            used = numz_multiply_square(next, current, used, workspace);
        }
        if ((exponent >> (bit - 1)) & 1) {
            uint64_t carry = numz_words_mul_word(next, next, used, base[0]);
            if (carry)
                next[used++] = carry;
        }
        current = next;
        next = next == output ? temporary : output;
    }
    return used;
}

/* Fill the final output directly; the caller has checked the complete storage bound. */
size_t numz_power_words(uint64_t *output, const uint64_t *base, size_t count, unsigned long exponent,
                         uint64_t *temporary, uint64_t *workspace)
{
    unsigned top = sizeof(exponent) * CHAR_BIT - 1 - (unsigned)__builtin_clzl(exponent);
    if (count == 1)
        return power_word(output, base, exponent, top, temporary, workspace);
    unsigned operations = top + (unsigned)__builtin_popcountl(exponent) - 1;
    uint64_t *next = operations & 1 ? output : temporary;
    const uint64_t *current = base;
    size_t used = count;
    for (unsigned bit = top; bit; --bit) {
        used = numz_multiply_square(next, current, used, workspace);
        current = next;
        next = next == output ? temporary : output;
        if ((exponent >> (bit - 1)) & 1) {
            used = numz_multiply_words(next, current, used, base, count, workspace);
            current = next;
            next = next == output ? temporary : output;
        }
    }
    return used;
}

/*
 * Balanced borrowed-span products for exact factorials and binomial coefficients.
 *
 * A falling-factorial numerator and an ordinary factorial denominator each use
 * a balanced product tree. Reusable scratch holds every temporary magnitude;
 * one final exact division replaces repeated owning multiply/divide operations.
 * The owning bridge handles signs, symmetry, allocation and publication.
 * Ordinary factorials share the same balanced tree without forming a denominator.
 */
/* Bound both recursion's geometric frame sum and the largest final-division frame. */
size_t numz_binomial_storage_words(size_t upper_count, unsigned long terms)
{
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (!upper_count || !terms || terms > limit / upper_count)
        return SIZE_MAX;
    size_t capacity = upper_count * terms;
    size_t multiply = numz_multiply_workspace_words(capacity, capacity);
    if (capacity > (limit - 2) / 6 || multiply == SIZE_MAX || multiply > limit - 6 * capacity - 2)
        return SIZE_MAX;
    return 6 * capacity + multiply + 2;
}

static size_t product_tree(uint64_t *output, const uint64_t *upper, size_t count,
                            unsigned long offset, unsigned long terms, uint64_t *workspace)
{
    if (count == 1) {
        uint64_t first = upper[0] - offset;
        unsigned width = 64 - (unsigned)__builtin_clzll(first);
        if (terms <= 128 / width) {
            unsigned __int128 product = 1;
            for (unsigned long i = 0; i < terms; ++i)
                product *= first - i;
            output[0] = (uint64_t)product;
            uint64_t high = (uint64_t)(product >> 64);
            if (high)
                output[1] = high;
            return 1 + (high != 0);
        }
    }
    if (terms == 1) {
        memcpy(output, upper, count * sizeof(*output));
        uint64_t borrow = offset;
        size_t i = 0;
        while (borrow) {
            uint64_t word = output[i];
            output[i++] = word - borrow;
            borrow = word < borrow;
        }
        while (count && !output[count - 1])
            --count;
        return count;
    }
    unsigned long half = terms / 2;
    uint64_t *left = workspace, *right = left + count * half;
    uint64_t *temporary = workspace + count * terms;
    size_t na = product_tree(left, upper, count, offset, half, temporary);
    size_t nb = product_tree(right, upper, count, offset + half, terms - half, temporary);
    return numz_multiply_words(output, left, na, right, nb, temporary);
}

/* Reuse packed native factors without constructing an owning value for every tree node. */
size_t numz_factor_product_words(uint64_t *output, const uint64_t *factors, size_t count, uint64_t *workspace)
{
    if (count <= 3) {
        unsigned __int128 product = factors[0];
        if (count >= 2)
            product *= factors[1];
        if (count == 3) {
            unsigned __int128 low = (unsigned __int128)(uint64_t)product * factors[2];
            unsigned __int128 high = (product >> 64) * factors[2] + (low >> 64);
            output[0] = (uint64_t)low;
            output[1] = (uint64_t)high;
            uint64_t top = (uint64_t)(high >> 64);
            if (top)
                output[2] = top;
            return top ? 3 : 1 + (output[1] != 0);
        }
        output[0] = (uint64_t)product;
        uint64_t high = (uint64_t)(product >> 64);
        if (high)
            output[1] = high;
        return 1 + (high != 0);
    }
    size_t half = count / 2;
    uint64_t *right = workspace + half, *temporary = workspace + count;
    size_t na = numz_factor_product_words(workspace, factors, half, temporary);
    size_t nb = numz_factor_product_words(right, factors + half, count - half, temporary);
    return numz_multiply_words(output, workspace, na, right, nb, temporary);
}

/* If F(n) is the odd part of n!, F(n)=F(floor(n/2))^2*S(n). The exponent of an odd
 * prime p in S(n) is the number of odd quotients among floor(n/p), floor(n/p^2), ... .
 * Its complete prime power is at most n. Packing those powers before a balanced product
 * keeps the final square smaller than binary weighting of the full factorial exponents. */
static size_t factorial_prime_swing(uint64_t *output, unsigned long n, uint64_t *workspace)
{
    size_t prime_capacity = (size_t)n / 2 + 1;
    size_t sieve_words = (prime_capacity + 7) / 8;
    unsigned bits = 64u - (unsigned)__builtin_clzll(n);
    size_t value_capacity = ((size_t)n * bits + 63) / 64 + 1;
    size_t work = numz_multiply_workspace_words(prime_capacity, prime_capacity);
    size_t square_work = numz_square_workspace_words(value_capacity);
    if (square_work > work) work = square_work;
    size_t available = numz_binomial_storage_words(1, n - 1);
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (work == SIZE_MAX || sieve_words > limit - value_capacity ||
        prime_capacity > (limit - sieve_words - value_capacity) / 5) return 0;
    size_t fixed = sieve_words + value_capacity + 5 * prime_capacity;
    if (work > limit - fixed || fixed + work > available) return 0;
    unsigned char *composite = (unsigned char *)workspace;
    memset(composite, 0, prime_capacity);
    for (unsigned long prime = 3; prime <= n / prime; prime += 2) {
        if (composite[prime / 2]) continue;
        for (size_t index = (size_t)prime * prime / 2; index < prime_capacity; index += prime) composite[index] = 1;
    }
    uint64_t *records = workspace + sieve_words, *factors = records + prime_capacity;
    uint64_t *product = factors + prime_capacity, *temporary = product + prime_capacity;
    uint64_t *tree = temporary + value_capacity, *multiply_workspace = tree + 2 * prime_capacity;
    size_t prime_count = 0, odd_count = (size_t)n / 2 + (n & 1);
    for (size_t index = 1; index < odd_count; ++index) {
        if (composite[index]) continue;
        records[prime_count++] = 2 * index + 1;
    }
    const uint64_t *current = output;
    size_t used = 1;
    bool first = true;
    unsigned levels = bits;
    for (unsigned level = levels; level-- > 0;) {
        unsigned long part = n >> level;
        if (part < 3) continue;
        uint64_t batch = 1;
        size_t count = 0;
        for (size_t index = 0; index < prime_count && records[index] <= part; ++index) {
            uint64_t prime = records[index], power = 1, quotient = part / prime, next;
            do {
                if (quotient & 1) power *= prime;
                quotient /= prime;
            } while (quotient);
            if (power == 1) continue;
            if (__builtin_mul_overflow(batch, power, &next)) { factors[count++] = batch; batch = power; }
            else batch = next;
        }
        if (batch != 1) factors[count++] = batch;
        if (first) {
            used = numz_factor_product_words(output, factors, count, tree);
            if (used == SIZE_MAX) return SIZE_MAX;
            first = false;
            continue;
        }
        uint64_t *next = current == output ? temporary : output;
        used = numz_multiply_square(next, current, used, multiply_workspace);
        if (used == SIZE_MAX) return SIZE_MAX;
        current = next;
        if (count) {
            size_t product_count = numz_factor_product_words(product, factors, count, tree);
            if (product_count == SIZE_MAX) return SIZE_MAX;
            next = current == output ? temporary : output;
            used = numz_multiply_words(next, current, used, product, product_count, multiply_workspace);
            if (used == SIZE_MAX) return SIZE_MAX;
            current = next;
        }
    }
    if (current != output) memcpy(output, current, used * sizeof(*output));
    return used;
}

/* Pack short factorials directly; larger factorials share the prime-swing recurrence and its exact squares. */
size_t numz_factorial_words(uint64_t *output, unsigned long n, unsigned long extra_twos, uint64_t *workspace)
{
    size_t used, twos = extra_twos;
    used = n >= 1024 && n <= UINT32_MAX ? factorial_prime_swing(output, n, workspace) : 0;
    if (used) {
        twos += n - (unsigned)__builtin_popcountl(n);
    } else if (n <= UINT32_MAX) {
        size_t pairs = n / 2, count = 0;
        uint64_t batch = n & 1 ? n / 2 + 1 : 1, pair = n;
        batch >>= __builtin_ctzll(batch);
        for (size_t k = 1; k <= pairs; ++k) {
            uint64_t next, odd = pair >> __builtin_ctzll(pair);
            if (__builtin_mul_overflow(batch, odd, &next)) {
                workspace[count++] = batch;
                batch = odd;
            } else {
                batch = next;
            }
            pair += n - 2 * k;
        }
        workspace[count++] = batch;
        used = numz_factor_product_words(output, workspace, count, workspace + pairs + 1);
        twos += n - (unsigned)__builtin_popcountl(n);
    } else {
        uint64_t upper = n;
        used = product_tree(output, &upper, 1, 0, n - 1, workspace);
    }
    if (used == SIZE_MAX) return SIZE_MAX;
    size_t whole = twos / 64, length = used + whole;
    unsigned rest = (unsigned)(twos % 64);
    if (rest) {
        uint64_t carry = numz_shift_left_words(output + whole, output, used, rest);
        if (carry)
            output[length++] = carry;
    } else {
        memmove(output + whole, output, used * sizeof(*output));
    }
    memset(output, 0, whole * sizeof(*output));
    return length;
}

static size_t remove_twos(uint64_t *words, size_t count, size_t whole, unsigned bits)
{
    count -= whole;
    if (!bits) {
        memmove(words, words + whole, count * sizeof(*words));
        return count;
    }
    if (count == 1) {
        words[0] = words[whole] >> bits;
    } else if (count == 2) {
        uint64_t high = words[whole + 1];
        words[0] = (words[whole] >> bits) | (high << (64 - bits));
        words[1] = high >> bits;
    } else {
        numz_shift_right_words_discard(words, words + whole, count, bits);
    }
    return count - !words[count - 1];
}

static size_t divide_odd_exact(uint64_t *output, uint64_t *numerator, size_t na,
                                const uint64_t *denominator, size_t nb)
{
    if (nb == 1 && denominator[0] == 1) {
        memcpy(output, numerator, na * sizeof(*output));
        return na;
    }
    uint64_t inverse = numz_odd_inverse_bytes[(denominator[0] & 255) / 2];
    for (unsigned i = 0; i < 3; ++i)
        inverse *= 2 - denominator[0] * inverse;
    if (nb == 1) {
        /* Exactness is proved by the product tree; a one-word divisor needs only its carried high product. */
        uint64_t carry = 0;
        for (size_t i = 0; i < na; ++i) {
            uint64_t digit = (numerator[i] - carry) * inverse;
            uint64_t borrow = numerator[i] < carry;
            output[i] = digit;
            carry = (uint64_t)(((unsigned __int128)digit * denominator[0]) >> 64) + borrow;
        }
        return na - !output[na - 1];
    }
    numerator[na] = 0;
    return numz_divide_cancel(output, numerator, na, denominator, nb, inverse);
}

/* Keep numerator, denominator and the complete final quotient disjoint throughout division. */
size_t numz_binomial_words(uint64_t *output, const uint64_t *upper, size_t upper_count,
                            unsigned long terms, uint64_t *workspace)
{
    size_t capacity = upper_count * terms;
    uint64_t *numerator = workspace, *denominator = numerator + capacity + 1;
    uint64_t *remainder = denominator + terms, *temporary = remainder + terms;
    size_t na = product_tree(numerator, upper, upper_count, 0, terms, temporary);
    uint64_t last = terms;
    size_t nb = product_tree(denominator, &last, 1, 0, terms, temporary);
    size_t whole = 0;
    while (!denominator[whole])
        ++whole;
    unsigned bits = (unsigned)__builtin_ctzll(denominator[whole]);
    na = remove_twos(numerator, na, whole, bits);
    nb = remove_twos(denominator, nb, whole, bits);
    return divide_odd_exact(output, numerator, na, denominator, nb);
}
