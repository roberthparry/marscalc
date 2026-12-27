/**
 * @file numz_multiply_fft.c
 * @brief Independent exact integer convolution through three prime-field Fourier transforms.
 *
 * Radix2^32 digits fit the combined three-prime range. Forward decimation in
 * frequency and inverse decimation in time share bit-reversed point products,
 * avoiding a separate permutation. Montgomery arithmetic keeps all field
 * operations integral. CRT reconstruction and full carries recover every bit.
 * Scratch is supplied by the caller and accessed as packed bytes, preserving
 * aliasing rules even when its declared storage consists of64-bit words.
 */
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#define MARS_NUMZ_MULTIPLY_FFT_INTERNAL_ACCESS
#include "numz_multiply_fft.h"

typedef struct {
    uint32_t modulus;
    uint32_t generator;
    uint32_t negative_inverse;
    uint32_t one;
    uint32_t square;
} fft_prime_t;

/* The primitive roots and Montgomery parameters are independently checked in the transform tests. */
static const fft_prime_t primes[] = {
    {469762049, 3, 469762047,  67108855, 460175152},
    {167772161, 3, 167772159, 100663271,  40265974},
    {377487361, 7, 377487359, 142606325,  97121569}
};

static uint32_t load_digit(const unsigned char *bytes, size_t index)
{
    uint32_t value;
    memcpy(&value, bytes + index * sizeof(value), sizeof(value));
    return value;
}

static void store_digit(unsigned char *bytes, size_t index, uint32_t value)
{
    memcpy(bytes + index * sizeof(value), &value, sizeof(value));
}

static uint32_t multiply(uint32_t left, uint32_t right, uint32_t modulus, uint32_t negative_inverse)
{
    uint64_t product = (uint64_t)left * right;
    uint32_t low = (uint32_t)product * negative_inverse;
    uint32_t value = (uint32_t)((product + (uint64_t)low * modulus) >> 32);
    return value >= modulus ? value - modulus : value;
}

static uint32_t power(uint32_t base, uint32_t exponent, uint32_t modulus)
{
    uint64_t value = 1, factor = base;
    while (exponent) {
        if (exponent & 1)
            value = value * factor % modulus;
        factor = factor * factor % modulus;
        exponent >>= 1;
    }
    return (uint32_t)value;
}

static size_t fft_length(size_t left_count, size_t right_count)
{
    const size_t maximum = (size_t)1 << 21;
    if (!left_count || !right_count)
        return 0;
    if (left_count > maximum / 2 || right_count > maximum / 2 - left_count)
        return SIZE_MAX;
    size_t count = 1, digits = 2 * (left_count + right_count);
    while (count < digits)
        count *= 2;
    return count;
}

/* Report scratch without allocation or floating-point size estimates. */
size_t numz_multiply_fft_workspace_words(size_t left_count, size_t right_count)
{
    size_t count = fft_length(left_count, right_count);
    if (count == SIZE_MAX || count > SIZE_MAX / 18)
        return SIZE_MAX;
    return count / 4 * 9;
}

/* Preserve native word order and explicit padding in the portable representation conversion. */
void numz_multiply_fft_import_c(unsigned char *output, size_t count, const uint64_t *input, size_t words,
                               uint32_t modulus, uint32_t negative_inverse, uint32_t square)
{
    if (!count)
        return;
    memset(output, 0, count * sizeof(uint32_t));
    for (size_t i = 0; i < 2 * words; ++i) {
        uint32_t digit = (uint32_t)(input[i / 2] >> (32 * (i % 2)));
        store_digit(output, i, multiply(digit, square, modulus, negative_inverse));
    }
}

/* Convert or scale a complete packed field span without exposing word layouts. */
void numz_multiply_fft_scale_c(unsigned char *data, size_t count, uint32_t factor,
                              uint32_t modulus, uint32_t negative_inverse)
{
    for (size_t i = 0; i < count; ++i)
        store_digit(data, i, multiply(load_digit(data, i), factor, modulus, negative_inverse));
}

/* Supply a simple exact reference for vector power generators and the portable transform. */
void numz_multiply_fft_powers_c(unsigned char *roots, size_t count, uint32_t root, uint32_t one,
                              uint32_t modulus, uint32_t negative_inverse)
{
    uint32_t value = one;
    for (size_t i = 0; i < count; ++i) {
        store_digit(roots, i, value);
        value = multiply(value, root, modulus, negative_inverse);
    }
}

static void prepare_roots(unsigned char *roots, size_t half, uint32_t root, const fft_prime_t *prime,
                           const numz_multiply_fft_methods_t *methods)
{
    root = multiply(root, prime->square, prime->modulus, prime->negative_inverse);
    methods->powers(roots, half, root, prime->one, prime->modulus, prime->negative_inverse);
}

/* Supply the portable stage to both the generic transform and short native stages. */
void numz_multiply_fft_forward_c(unsigned char *data, size_t count, size_t width, const unsigned char *roots,
                                uint32_t modulus, uint32_t negative_inverse)
{
    size_t half = width / 2;
    for (size_t start = 0; start < count; start += width) {
        for (size_t i = 0; i < half; ++i) {
            uint32_t a = load_digit(data, start + i), b = load_digit(data, start + half + i);
            if (a >= modulus)
                a -= modulus;
            if (b >= modulus)
                b -= modulus;
            uint32_t sum = a + b;
            if (sum >= modulus)
                sum -= modulus;
            uint32_t difference = a >= b ? a - b : a + modulus - b;
            store_digit(data, start + i, sum);
            store_digit(data, start + half + i, multiply(difference, load_digit(roots, i), modulus, negative_inverse));
        }
    }
}

/* Keep the inverse portable stage independent of the selected word backend. */
void numz_multiply_fft_inverse_c(unsigned char *data, size_t count, size_t width, const unsigned char *roots,
                                uint32_t modulus, uint32_t negative_inverse)
{
    size_t half = width / 2;
    for (size_t start = 0; start < count; start += width) {
        for (size_t i = 0; i < half; ++i) {
            uint32_t a = load_digit(data, start + i);
            if (a >= modulus)
                a -= modulus;
            uint32_t b = multiply(load_digit(data, start + half + i), load_digit(roots, i), modulus, negative_inverse);
            uint32_t sum = a + b;
            if (sum >= modulus)
                sum -= modulus;
            store_digit(data, start + i, sum);
            store_digit(data, start + half + i, a >= b ? a - b : a + modulus - b);
        }
    }
}

/* Multiply complete reduced spans without allocation or floating-point operations. */
void numz_multiply_fft_pointwise_c(unsigned char *left, const unsigned char *right, size_t count,
                                  uint32_t modulus, uint32_t negative_inverse)
{
    for (size_t i = 0; i < count; ++i)
        store_digit(left, i, multiply(load_digit(left, i), load_digit(right, i), modulus, negative_inverse));
}

/* Fold length scaling into the last inverse butterfly instead of a separate complete-buffer pass. */
void numz_multiply_fft_normalise_c(unsigned char *data, size_t count, size_t width, const unsigned char *roots,
                                  uint32_t modulus, uint32_t negative_inverse)
{
    (void)count;
    size_t half = width / 2;
    uint32_t scale = load_digit(roots, 0);
    for (size_t i = 0; i < half; ++i) {
        uint32_t a = multiply(load_digit(data, i), scale, modulus, negative_inverse);
        uint32_t b = multiply(load_digit(data, half + i), load_digit(roots, i), modulus, negative_inverse);
        uint32_t sum = a + b;
        store_digit(data, i, sum >= modulus ? sum - modulus : sum);
        store_digit(data, half + i, a >= b ? a - b : a + modulus - b);
    }
}

static const numz_multiply_fft_methods_t portable_methods = {
    numz_multiply_fft_forward_c, numz_multiply_fft_inverse_c, numz_multiply_fft_pointwise_c, numz_multiply_fft_powers_c,
    numz_multiply_fft_import_c, numz_multiply_fft_scale_c, numz_multiply_fft_normalise_c
};

static void forward(unsigned char *data, unsigned char *other, size_t count, unsigned char *roots, const fft_prime_t *prime,
                      const numz_multiply_fft_methods_t *methods)
{
    for (size_t width = count; width > 1; width /= 2) {
        size_t half = width / 2;
        uint32_t root = power(prime->generator, (prime->modulus - 1) / width, prime->modulus);
        prepare_roots(roots, half, root, prime, methods);
        methods->forward(data, count, width, roots, prime->modulus, prime->negative_inverse);
        if (other)
            methods->forward(other, count, width, roots, prime->modulus, prime->negative_inverse);
    }
}

static void inverse(unsigned char *data, size_t count, unsigned char *roots, const fft_prime_t *prime,
                      const numz_multiply_fft_methods_t *methods)
{
    for (size_t width = 2; width <= count; width *= 2) {
        size_t half = width / 2;
        uint32_t exponent = prime->modulus - 1 - (prime->modulus - 1) / width;
        uint32_t root = power(prime->generator, exponent, prime->modulus);
        if (width == count) {
            root = multiply(root, prime->square, prime->modulus, prime->negative_inverse);
            uint32_t scale = power((uint32_t)count, prime->modulus - 2, prime->modulus);
            methods->powers(roots, half, root, scale, prime->modulus, prime->negative_inverse);
            methods->normalise(data, count, width, roots, prime->modulus, prime->negative_inverse);
        } else {
            prepare_roots(roots, half, root, prime, methods);
            methods->inverse(data, count, width, roots, prime->modulus, prime->negative_inverse);
        }
    }
}

/* The independent first two fields recover the coefficient modulo their exact product. */
static uint64_t reconstruct(uint32_t first, uint32_t second)
{
    const uint32_t modulus = 167772161;
    uint32_t reduced = first % modulus;
    uint32_t difference = second >= reduced ? second - reduced : second + modulus - reduced;
    uint32_t factor = (uint64_t)difference * 130489458 % modulus;
    return first + UINT64_C(469762049) * factor;
}

/* Recover complete product words from three exact residue convolutions. */
size_t numz_multiply_fft(uint64_t *output, const uint64_t *left, size_t left_count,
                                const uint64_t *right, size_t right_count, uint64_t *workspace)
{
    size_t count = fft_length(left_count, right_count);
    if (!count)
        return 0;
    if (count == SIZE_MAX || numz_multiply_fft_workspace_words(left_count, right_count) == SIZE_MAX ||
        !output || !left || !right || !workspace)
        return SIZE_MAX;
    size_t output_count = left_count + right_count, digits = 2 * output_count;
    unsigned char *a = (unsigned char *)workspace, *b = a + count * sizeof(uint32_t);
    unsigned char *roots = b + count * sizeof(uint32_t), *saved = roots + count / 2 * sizeof(uint32_t);
    bool square = left == right && left_count == right_count;
    const numz_multiply_fft_methods_t *methods = &portable_methods;
#if defined(MARS_NUMZ_MULTIPLY_FFT_NATIVE)
    const numz_multiply_fft_methods_t *native = numz_multiply_fft_native_methods();
    if (native)
        methods = native;
#endif
    for (unsigned field = 0; field < 3; ++field) {
        const fft_prime_t *prime = &primes[field];
        methods->import(a, count, left, left_count, prime->modulus, prime->negative_inverse, prime->square);
        if (!square)
            methods->import(b, count, right, right_count, prime->modulus, prime->negative_inverse, prime->square);
        /* Pair roots while both working spans fit the measured native cache window. */
        if (!square && count > 131072) {
            forward(a, NULL, count, roots, prime, methods);
            forward(b, NULL, count, roots, prime, methods);
        } else {
            forward(a, square ? NULL : b, count, roots, prime, methods);
        }
        methods->pointwise(a, square ? a : b, count, prime->modulus, prime->negative_inverse);
        inverse(a, count, roots, prime, methods);
        if (!field) {
            memcpy(saved, a, digits * sizeof(uint32_t));
        } else if (field == 1) {
            /* Widen backwards because saved initially contains packed32-bit first residues. */
            for (size_t i = digits; i-- > 0;) {
                uint64_t coefficient = reconstruct(load_digit(saved, i), load_digit(a, i));
                memcpy(saved + i * sizeof(coefficient), &coefficient, sizeof(coefficient));
            }
        } else {
            const uint64_t pair_modulus = UINT64_C(78812994116517889);
            const uint32_t modulus = 377487361, pair_inverse = 308853288;
            __uint128_t carry = 0;
            uint64_t word = 0;
            for (size_t i = 0; i < digits; ++i) {
                uint64_t pair;
                memcpy(&pair, saved + i * sizeof(pair), sizeof(pair));
                uint32_t reduced = pair % modulus, residue = load_digit(a, i);
                uint32_t difference = residue >= reduced ? residue - reduced : residue + modulus - reduced;
                uint32_t factor = (uint64_t)difference * pair_inverse % modulus;
                __uint128_t coefficient = pair + (__uint128_t)pair_modulus * factor + carry;
                word |= (uint64_t)(uint32_t)coefficient << (32 * (i % 2));
                carry = coefficient >> 32;
                if (i % 2) {
                    output[i / 2] = word;
                    word = 0;
                }
            }
            if (carry)
                abort();
        }
    }
    return output_count - (output[output_count - 1] == 0);
}
