/**
 * @file number_primes.c
 * @brief Integer primality evidence, neighbouring prime searches and complete factorisation.
 *
 * Seven strong witnesses establish deterministic primality for native words.
 * Larger candidates use Baillie--PSW followed by one additional reproducible
 * Miller--Rabin witness, without claiming a proof. Complete factorisation retains only proven factors, with exact trial
 * fallback when bounded native Pollard searches do not split a composite.
 * The seven-witness 64-bit bound is recorded by Forisek and Jancina:
 * https://ceur-ws.org/Vol-1326/020-Forisek.pdf. No implementation is copied.
 */
#include <errno.h>
#include <limits.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"

static uint64_t power_mod(uint64_t base, uint64_t exponent, uint64_t modulus)
{
    uint64_t result = 1;
    while (exponent) {
        if (exponent & 1)
            result = (uint64_t)((unsigned __int128)result * base % modulus);
        exponent >>= 1;
        if (exponent)
            base = (uint64_t)((unsigned __int128)base * base % modulus);
    }
    return result;
}

static bool word_prime(uint64_t value)
{
    if (value < 2)
        return false;
    if (!(value & 1))
        return value == 2;
    static const uint64_t witnesses[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    unsigned twos = (unsigned)__builtin_ctzll(value - 1);
    uint64_t odd = (value - 1) >> twos;
    for (size_t i = 0; i < sizeof(witnesses) / sizeof(*witnesses); ++i) {
        uint64_t base = witnesses[i] % value;
        if (!base)
            continue;
        uint64_t x = power_mod(base, odd, value);
        if (x == 1 || x == value - 1)
            continue;
        bool passed = false;
        for (unsigned j = 1; j < twos; ++j) {
            x = (uint64_t)((unsigned __int128)x * x % value);
            if (x == value - 1) {
                passed = true;
                break;
            }
        }
        if (!passed)
            return false;
    }
    return true;
}

/* Lucas--Lehmer proves primality for the complete bounded Mersenne family, rather than
 * repeating probabilistic witnesses. A square is folded at its exact bit boundary because
 * 2^p equals one modulo 2^p-1. The fixed bound limits automatic spans; other shapes and
 * larger exponents retain the documented witness path unchanged. */
static int mersenne_prime(const number_integer_view_t *value)
{
    size_t count = value->count;
    if (count < 2 || count > 128) return -2;
    uint64_t top = value->words[count - 1];
    if (top & (top + 1)) return -2;
    for (size_t i = 0; i + 1 < count; ++i)
        if (value->words[i] != UINT64_MAX) return -2;
    unsigned partial = 64u - (unsigned)__builtin_clzll(top);
    size_t exponent = (count - 1) * 64 + partial;
    if (!word_prime(exponent)) return 0;
    uint64_t state[count + 1], square[2 * count + 2], high[count + 1];
    memset(state, 0, sizeof state);
    state[0] = 4;
    size_t used = 1;
    for (size_t step = 0; step < exponent - 2; ++step) {
        size_t product = num_integer_product_span(square, state, used, state, used);
        if (product == SIZE_MAX) return -1;
        memset(square + product, 0, (2 * count + 2 - product) * sizeof *square);
        memset(high, 0, sizeof high);
        num_integer_shift_right_span(high, square + count - 1, count + 1, partial);
        memcpy(state, square, count * sizeof *state);
        state[count - 1] &= top;
        state[count] = 0;
        (void)num_integer_accumulate_words(state, high, count + 1, false);
        uint64_t carry = state[count - 1] >> partial;
        state[count - 1] &= top;
        for (size_t i = 0; carry && i < count; ++i) {
            uint64_t old = state[i];
            state[i] += carry;
            carry = state[i] < old;
        }
        if (!memcmp(state, value->words, count * sizeof *state)) memset(state, 0, count * sizeof *state);
        bool tiny = state[0] < 2;
        for (size_t i = 1; tiny && i < count; ++i) tiny = state[i] == 0;
        if (tiny) {
            uint64_t first = state[0];
            memcpy(state, value->words, count * sizeof *state);
            state[0] -= 2 - first;
        } else {
            uint64_t borrow = 2;
            for (size_t i = 0; borrow && i < count; ++i) {
                uint64_t old = state[i];
                state[i] -= borrow;
                borrow = old < borrow;
            }
        }
        used = count;
        while (used && !state[used - 1]) --used;
    }
    return used == 0;
}

/* A failed strong witness proves compositeness; allocation failure remains distinct from rejection. */
static int strong_witness(number_t number, number_t base, number_t odd, size_t twos, number_t last)
{
    number_t x = num_powmod(base, odd, number);
    int result = -1;
    if (!num_is_valid(x))
        return -1;
    if (num_is_one(x) || num_eq(x, last)) {
        num_destroy(&x);
        return 1;
    }
    for (size_t j = 1; j < twos; ++j) {
        number_t square = num_mul(x, x), reduced = num_is_valid(square) ? num_mod(square, number) : (number_t){0};
        num_destroy(&square);
        if (!num_integer_take(&x, reduced))
            goto finish;
        if (num_eq(x, last)) {
            result = 1;
            goto finish;
        }
        if (num_is_one(x))
            break;
    }
    result = 0;
finish:
    num_destroy(&x);
    return result;
}

/* Consume an exact intermediate while preserving the previously owned residue on failure. */
static bool prime_take_mod(number_t *destination, number_t value, number_t modulus)
{
    number_t reduced = num_is_valid(value) ? num_mod(value, modulus) : (number_t){0};
    num_destroy(&value);
    return num_integer_take(destination, reduced);
}

/* Division by two in an odd residue ring first chooses the even representative. */
static number_t prime_half_mod(number_t value, number_t modulus)
{
    number_t residue = {0};
    if (!prime_take_mod(&residue, value, modulus))
        return (number_t){0};
    if (num_test_bit(residue, 0) && !num_integer_take(&residue, num_add(residue, modulus))) {
        num_destroy(&residue);
        return (number_t){0};
    }
    number_t result = number_shr_floor(residue, 1);
    num_destroy(&residue);
    return result;
}

/* Selfridge's D=5,-7,9,-11,... selects Jacobi(D,n)=-1, with P=1 and Q=(1-D)/4.
 * For n+1=d*2^s, binary doubling computes U_d, V_d and Q^d modulo n. A set bit
 * applies the exact Lucas addition matrix, dividing its two coordinates by two in the odd ring.
 * The strong test requires U_d=0 or V_(d*2^r)=0 for some 0<=r<s. Squares are rejected
 * before searching D, so that search cannot cycle indefinitely on a square candidate. */
static int strong_lucas(number_t number)
{
    errno = 0;
    if (num_is_square(number)) return 0;
    if (errno) return -1;
    long discriminant;
    for (unsigned long magnitude = 5;; magnitude += 2) {
        discriminant = magnitude & 2 ? -(long)magnitude : (long)magnitude;
        number_t d = num_create_from_long(discriminant);
        errno = 0;
        int symbol = num_is_valid(d) ? num_jacobi(d, number) : 0;
        num_destroy(&d);
        if (errno) return -1;
        if (!symbol) return 0;
        if (symbol == -1) break;
        if (magnitude > LONG_MAX - 2) {
            errno = EOVERFLOW;
            return -1;
        }
    }
    long coefficient = discriminant < 0 ? 1 - discriminant / 4 : -(discriminant / 4);
    number_t next = num_add_long(number, 1), odd = {0};
    number_t u = num_create_from_long(1), v = num_create_from_long(1), q = num_create_from_long(coefficient);
    number_t q_power = {0}, d = num_create_from_long(discriminant);
    int result = -1;
    if (!num_is_valid(next) || !num_is_valid(u) || !num_is_valid(v) || !num_is_valid(q) || !num_is_valid(d))
        goto finish;
    size_t first = 0;
    while (!num_word(&next, first)) ++first;
    if (first > (size_t)LONG_MAX / 64) { errno = EOVERFLOW; goto finish; }
    size_t twos = first * 64 + (unsigned)__builtin_ctzll(num_word(&next, first));
    if (twos > LONG_MAX) { errno = EOVERFLOW; goto finish; }
    odd = number_shr_floor(next, (long)twos);
    if (!num_is_valid(odd) || !prime_take_mod(&q_power, num_clone(q), number))
        goto finish;
    number_integer_view_t exponent;
    if (!num_integer_borrow(&odd, &exponent)) goto finish;
    size_t bits = (exponent.count - 1) * 64 + 64 - (unsigned)__builtin_clzll(exponent.words[exponent.count - 1]);
    for (size_t bit = bits - 1; bit-- > 0;) {
        number_t square = num_mul(v, v);
        number_t difference = num_is_valid(square) ? num_submul(square, q_power, NUM_TWO) : (number_t){0};
        num_destroy(&square);
        if (!prime_take_mod(&u, num_mul(u, v), number)) {
            num_destroy(&difference);
            goto finish;
        }
        if (!prime_take_mod(&v, difference, number)) goto finish;
        if (!prime_take_mod(&q_power, num_mul(q_power, q_power), number)) goto finish;
        if ((exponent.words[bit / 64] >> (bit % 64)) & 1) {
            number_t a = prime_half_mod(num_add(u, v), number);
            number_t b = prime_half_mod(num_addmul(v, d, u), number);
            bool valid = num_is_valid(a) && num_is_valid(b);
            if (valid) {
                (void)num_integer_take(&u, a);
                (void)num_integer_take(&v, b);
            } else {
                num_destroy(&a); num_destroy(&b);
                goto finish;
            }
            if (!prime_take_mod(&q_power, num_mul(q_power, q), number)) goto finish;
        }
    }
    if (num_is_zero(u) || num_is_zero(v)) { result = 1; goto finish; }
    for (size_t step = 1; step < twos; ++step) {
        number_t square = num_mul(v, v);
        number_t difference = num_is_valid(square) ? num_submul(square, q_power, NUM_TWO) : (number_t){0};
        num_destroy(&square);
        if (!prime_take_mod(&v, difference, number)) goto finish;
        if (num_is_zero(v)) { result = 1; goto finish; }
        if (step + 1 < twos && !prime_take_mod(&q_power, num_mul(q_power, q_power), number)) goto finish;
    }
    result = 0;
finish:
    num_destroy(&next); num_destroy(&odd);
    num_destroy(&u); num_destroy(&v); num_destroy(&q); num_destroy(&q_power); num_destroy(&d);
    return result;
}

static int wide_probable(number_t number)
{
    if (!num_test_bit(number, 0))
        return 0;
    /* Each bounded word product screens a group of small divisors in one span remainder.
     * This proves compositeness only; surviving candidates retain the complete probable-prime policy. */
    static const uint64_t screens[] = {
        UINT64_C(3) * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47,
        UINT64_C(53) * 59 * 61 * 67 * 71 * 73 * 79 * 83 * 89 * 97,
        UINT64_C(101) * 103 * 107 * 109 * 113 * 127 * 131 * 137 * 139,
        UINT64_C(149) * 151 * 157 * 163 * 167 * 173 * 179 * 181,
        UINT64_C(191) * 193 * 197 * 199 * 211 * 223 * 227 * 229,
        UINT64_C(233) * 239 * 241 * 251 * 257 * 263 * 269 * 271
    };
    number_integer_view_t value;
    if (!num_integer_borrow(&number, &value)) return -1;
    int mersenne = mersenne_prime(&value);
    if (mersenne != -2) return mersenne;
    for (size_t screen = 0; screen < sizeof screens / sizeof *screens; ++screen)
        if (numz_gcd_span_word(value.words, value.count, screens[screen]) != 1) return 0;
    number_t last = num_add_long(number, -1), odd = {0};
    if (!num_is_valid(last))
        return -1;
    size_t first = 0;
    while (!num_word(&last, first))
        ++first;
    size_t twos = first * 64 + (unsigned)__builtin_ctzll(num_word(&last, first));
    if (twos > LONG_MAX) {
        errno = EOVERFLOW;
        num_destroy(&last);
        return -1;
    }
    odd = number_shr_floor(last, (long)twos);
    int result = num_is_valid(odd) ? strong_witness(number, NUM_TWO, odd, twos, last) : -1;
    if (result == 1) result = strong_lucas(number);
    if (result == 1) {
        /* One additional uniform pseudorandom witness follows the BPSW screen. A fresh
         * reproducible stream retains deterministic numerical behaviour, without an entropy
         * dependency or a cryptographic claim. The interval is [3,(n-1)/2]. */
        num_random_t *random = num_random_new(0);
        number_t width = num_add_long(number, -5), bound = {0}, base = {0};
        if (random && num_is_valid(width)) bound = number_shr_floor(width, 1);
        if (num_is_valid(bound)) base = num_random_below(random, bound);
        if (num_is_valid(base) && num_integer_take(&base, num_add_long(base, 3)))
            result = strong_witness(number, base, odd, twos, last);
        else
            result = -1;
        num_random_free(random);
        num_destroy(&width); num_destroy(&bound); num_destroy(&base);
    }
    num_destroy(&odd);
    num_destroy(&last);
    return result;
}

/* Report probable-prime evidence honestly when the candidate exceeds the deterministic word domain. */
bool num_is_prime(const number_t number)
{
    if (!num_integer_storage(number) || num_sign(number) <= 0)
        return false;
    return num_word_count(&number) <= 1 ? word_prime(num_word(&number, 0)) : wide_probable(number) == 1;
}

/* A successful probable-prime test is not promoted into a mathematical proof. */
number_primality_t num_prove_prime(const number_t number)
{
    if (!num_integer_storage(number))
        return NUMBER_PRIMALITY_UNKNOWN;
    if (num_sign(number) <= 0)
        return NUMBER_PRIMALITY_COMPOSITE;
    if (num_word_count(&number) <= 1)
        return word_prime(num_word(&number, 0)) ? NUMBER_PRIMALITY_PRIME : NUMBER_PRIMALITY_COMPOSITE;
    return wide_probable(number) == 0 ? NUMBER_PRIMALITY_COMPOSITE : NUMBER_PRIMALITY_UNKNOWN;
}

enum { NEIGHBOUR_SIEVE_LIMIT = 131072, NEIGHBOUR_SIEVE_CAPACITY = NEIGHBOUR_SIEVE_LIMIT / 3 + 2 };

typedef struct {
    uint64_t prime;
    uint64_t powers[5];
    uint64_t reciprocal;
    uint32_t half_powers[16];
} neighbour_sieve_prime_t;

/* Every prime above three belongs to one of two residue classes modulo six. This elementary
 * bound reserves the complete table without allocation; only generated prime rows are touched.
 * Once initialised, exact radix residues are immutable and shared by independent searches. */
static neighbour_sieve_prime_t neighbour_sieve_primes[NEIGHBOUR_SIEVE_CAPACITY];
static size_t neighbour_sieve_count;
static pthread_once_t neighbour_sieve_once = PTHREAD_ONCE_INIT;

static void prepare_neighbour_sieve(void)
{
    unsigned char composite[NEIGHBOUR_SIEVE_LIMIT / 2 + 1] = {0};
    for (size_t prime = 3; prime * prime <= NEIGHBOUR_SIEVE_LIMIT; prime += 2)
        if (!composite[prime / 2])
            for (size_t multiple = prime * prime; multiple <= NEIGHBOUR_SIEVE_LIMIT; multiple += 2 * prime)
                composite[multiple / 2] = 1;
    for (size_t prime = 3; prime <= NEIGHBOUR_SIEVE_LIMIT; prime += 2) {
        if (composite[prime / 2]) continue;
        neighbour_sieve_prime_t *entry = neighbour_sieve_primes + neighbour_sieve_count++;
        entry->prime = prime;
        entry->reciprocal = UINT64_MAX / prime;
        uint64_t residue = 1;
        for (size_t power = 0; power < sizeof(entry->half_powers) / sizeof(*entry->half_powers); ++power) {
            entry->half_powers[power] = (uint32_t)residue;
            if (power && !(power & 1) && power <= 10) entry->powers[power / 2 - 1] = residue;
            residue = (residue << 32) % prime;
        }
    }
}

/* Sieve complete bounded blocks of odd neighbours before invoking the unchanged primality
 * evidence. One exact remainder per small prime marks its entire progression. Wide candidates
 * exceed every sieve prime, so marking a multiple cannot discard a prime equal to that divisor. */
static int sieved_neighbour(number_t *candidate, bool descending)
{
    number_integer_view_t value;
    if (!num_integer_borrow(candidate, &value) || value.count < 2) return 0;
    size_t bits = (value.count - 1) * 64 + 64 - (unsigned)__builtin_clzll(value.words[value.count - 1]);
    size_t limit = bits >= 512 ? NEIGHBOUR_SIEVE_LIMIT : bits * bits / 2;
    size_t span = bits >= 1638 ? 8192 : 5 * bits;
    unsigned char excluded[span];
    (void)pthread_once(&neighbour_sieve_once, prepare_neighbour_sieve);
    for (;;) {
        if (!num_integer_borrow(candidate, &value)) return -1;
        if (value.count < 2) return 0;
        memset(excluded, 0, sizeof excluded);
        for (size_t row = 0; row < neighbour_sieve_count; ++row) {
            const neighbour_sieve_prime_t *entry = neighbour_sieve_primes + row;
            size_t prime = entry->prime;
            if (prime > limit) break;
            uint64_t remainder = value.count <= 8 ?
                numz_remainder_small_prepared(value.words, value.count, (uint32_t)prime,
                                             entry->half_powers, entry->reciprocal) :
                numz_remainder_folded_words(value.words, value.count, prime, entry->powers);
            size_t distance = descending ? remainder : remainder ? prime - remainder : 0;
            if (distance & 1) distance += prime;
            for (size_t index = distance / 2; index < span; index += prime) excluded[index] = 1;
        }
        size_t visited = 0;
        for (size_t index = 0; index < span; ++index) {
            if (excluded[index]) continue;
            long difference = (long)(2 * (index - visited));
            if (descending) difference = -difference;
            if (difference && !num_integer_take(candidate, num_add_long(*candidate, difference))) return -1;
            visited = index;
            errno = 0;
            if (num_is_prime(*candidate)) return 1;
            if (errno) return -1;
        }
        long difference = (long)(2 * (span - visited));
        if (descending) difference = -difference;
        if (!num_integer_take(candidate, num_add_long(*candidate, difference))) return -1;
    }
}

/* Search strictly upwards, retaining the documented probable-prime policy for large candidates. */
number_t num_next_prime(const number_t number)
{
    if (!num_integer_storage(number))
        return (number_t){0};
    number_t two = num_create_from_long(2);
    if (!num_is_valid(two) || num_lt(number, two))
        return two;
    num_destroy(&two);
    number_t candidate = num_add_long(number, 1);
    if (num_is_valid(candidate) && !num_test_bit(candidate, 0) &&
        !(num_word_count(&candidate) == 1 && num_word(&candidate, 0) == 2)) {
        if (!num_integer_take(&candidate, num_add_long(candidate, 1)))
            num_destroy(&candidate);
    }
    if (num_is_valid(candidate)) {
        int status = sieved_neighbour(&candidate, false);
        if (status > 0) return candidate;
        if (status < 0) { num_destroy(&candidate); return (number_t){0}; }
    }
    while (num_is_valid(candidate)) {
        errno = 0;
        if (num_is_prime(candidate))
            return candidate;
        if (errno || !num_integer_take(&candidate, num_add_long(candidate, 2)))
            break;
    }
    num_destroy(&candidate);
    return (number_t){0};
}

/* Search strictly downwards; two is the final admissible result. */
number_t num_prev_prime(const number_t number)
{
    if (!num_integer_storage(number))
        return (number_t){0};
    number_t two = num_create_from_long(2);
    if (!num_is_valid(two))
        return two;
    bool admissible = num_gt(number, two);
    num_destroy(&two);
    if (!admissible) {
        errno = EDOM;
        return (number_t){0};
    }
    number_t candidate = num_add_long(number, -1);
    if (num_is_valid(candidate) && !num_test_bit(candidate, 0) &&
        !(num_word_count(&candidate) == 1 && num_word(&candidate, 0) == 2)) {
        if (!num_integer_take(&candidate, num_add_long(candidate, -1)))
            num_destroy(&candidate);
    }
    if (num_is_valid(candidate)) {
        int status = sieved_neighbour(&candidate, true);
        if (status > 0) return candidate;
        if (status < 0) { num_destroy(&candidate); return (number_t){0}; }
    }
    while (num_is_valid(candidate)) {
        errno = 0;
        if (num_is_prime(candidate))
            return candidate;
        if (errno || !num_integer_take(&candidate, num_add_long(candidate, -2)))
            break;
    }
    num_destroy(&candidate);
    return (number_t){0};
}

static bool append(number_factors_t *factors, number_t prime, unsigned long exponent)
{
    size_t low = 0, high = factors->count;
    while (low < high) {
        size_t middle = low + (high - low) / 2;
        int order = num_cmp(factors->items[middle].prime, prime);
        if (order < 0)
            low = middle + 1;
        else
            high = middle;
    }
    if (low < factors->count && num_eq(factors->items[low].prime, prime)) {
        if (factors->items[low].exponent > ULONG_MAX - exponent) {
            errno = EOVERFLOW;
            return false;
        }
        factors->items[low].exponent += exponent;
        return true;
    }
    if (factors->count >= SIZE_MAX / sizeof(*factors->items) - 1) {
        errno = EOVERFLOW;
        return false;
    }
    number_t copy = num_clone(prime);
    if (!num_is_valid(copy))
        return false;
    number_factor_t *items = realloc(factors->items, (factors->count + 1) * sizeof(*items));
    if (!items) {
        num_destroy(&copy);
        return false;
    }
    factors->items = items;
    memmove(items + low + 1, items + low, (factors->count - low) * sizeof(*items));
    items[low] = (number_factor_t){copy, exponent};
    ++factors->count;
    return true;
}

static uint64_t rho_step(uint64_t value, uint64_t constant, uint64_t modulus)
{
    return (uint64_t)(((unsigned __int128)value * value + constant) % modulus);
}

static uint64_t split_word(uint64_t number)
{
    if (!(number & 1))
        return 2;
    for (uint64_t seed = 1; seed <= 32; ++seed) {
        uint64_t x = 2, y = 2;
        for (size_t work = 0; work < 262144; ++work) {
            if (!number_work_step("Integer factor search"))
                return 0;
            x = rho_step(x, seed, number);
            y = rho_step(rho_step(y, seed, number), seed, number);
            uint64_t divisor = numz_gcd_word(x > y ? x - y : y - x, number);
            if (divisor == number)
                break;
            if (divisor > 1)
                return divisor;
        }
    }
    for (uint64_t divisor = 3; divisor <= number / divisor; divisor += 2) {
        if (!number_work_step("Integer trial factors"))
            return 0;
        if (number % divisor == 0)
            return divisor;
    }
    return number;
}

static bool factor_word(number_factors_t *factors, uint64_t number)
{
    if (!number_work_step("Integer factors"))
        return false;
    if (number == 1)
        return true;
    if (word_prime(number)) {
        number_t prime = num_integer_from_words(&number, 1, false);
        bool ok = num_is_valid(prime) && append(factors, prime, 1);
        num_destroy(&prime);
        return ok;
    }
    uint64_t divisor = split_word(number);
    return divisor && factor_word(factors, divisor) && factor_word(factors, number / divisor);
}

/* Retain only complete, independently owned, mathematically proven prime factors. */
number_factors_t *num_factors(const number_t number)
{
    if (!number_work_poll())
        return NULL;
    if (!num_integer_storage(number) || num_sign(number) <= 0) {
        errno = EDOM;
        return NULL;
    }
    number_factors_t *factors = calloc(1, sizeof(*factors));
    if (!factors)
        return NULL;
    number_t remaining = num_clone(number), divisor = num_create_from_long(2);
    bool ok = num_is_valid(remaining) && num_is_valid(divisor);
    while (ok && !num_is_one(remaining)) {
        if (!number_work_step("Integer factors")) { ok = false; break; }
        if (num_word_count(&remaining) <= 1) {
            ok = factor_word(factors, num_word(&remaining, 0));
            break;
        }
        number_t quotient = {0}, remainder = {0};
        ok = num_divmod(remaining, divisor, &quotient, &remainder) == 0;
        if (ok && !num_sign(remainder)) {
            ok = append(factors, divisor, 1);
            if (ok)
                ok = num_integer_take(&remaining, num_clone(quotient));
        } else if (ok && num_lt(quotient, divisor)) {
            ok = append(factors, remaining, 1);
            num_destroy(&quotient);
            num_destroy(&remainder);
            break;
        } else if (ok) {
            long step = num_word_count(&divisor) == 1 && num_word(&divisor, 0) == 2 ? 1 : 2;
            ok = num_integer_take(&divisor, num_add_long(divisor, step));
        }
        num_destroy(&quotient);
        num_destroy(&remainder);
    }
    num_destroy(&remaining);
    num_destroy(&divisor);
    ok = ok && number_work_poll();
    if (!ok) {
        num_factors_free(factors);
        return NULL;
    }
    return factors;
}

/* Consume the result container and every owned prime handle. */
void num_factors_free(number_factors_t *factors)
{
    if (!factors)
        return;
    for (size_t i = 0; i < factors->count; ++i)
        num_destroy(&factors->items[i].prime);
    free(factors->items);
    free(factors);
}
