/**
 * @file numz_multiply_fft_x86_64.c
 * @brief Optional eight-lane exact finite-field transform operations for native x86-64 builds.
 *
 * AVX2 Montgomery products use paired32-bit halves of unsigned64-bit vector
 * products. The primes are below2^29. Within stages, residues stay below twice
 * their prime; a forward difference is below four times its prime. Its Montgomery
 * product with a canonical root is below twice the prime, without final reduction.
 * Imports, root powers and final normalisation remain canonical. Runtime processor
 * and operating-system checks select these complete stage kernels; other
 * machines use the portable implementation. No global ISA compiler flag is
 * required, and all scratch, inputs and output remain caller-owned.
 */
#include <immintrin.h>
#include <string.h>

#define MARS_NUMZ_MULTIPLY_FFT_INTERNAL_ACCESS
#include "numz_multiply_fft.h"

static __attribute__((target("avx2"))) __m256i multiply_lazy(__m256i left, __m256i right,
                                                            __m256i modulus, __m256i negative_inverse)
{
    __m256i even = _mm256_mul_epu32(left, right);
    __m256i odd = _mm256_mul_epu32(_mm256_srli_epi64(left, 32), _mm256_srli_epi64(right, 32));
    __m256i even_low = _mm256_mul_epu32(even, negative_inverse);
    __m256i odd_low = _mm256_mul_epu32(odd, negative_inverse);
    even = _mm256_srli_epi64(_mm256_add_epi64(even, _mm256_mul_epu32(even_low, modulus)), 32);
    odd = _mm256_srli_epi64(_mm256_add_epi64(odd, _mm256_mul_epu32(odd_low, modulus)), 32);
    return _mm256_or_si256(even, _mm256_slli_epi64(odd, 32));
}

static __attribute__((target("avx2"))) __m256i multiply_vectors(__m256i left, __m256i right,
                                                                __m256i modulus, __m256i negative_inverse)
{
    __m256i value = _mm256_sub_epi32(multiply_lazy(left, right, modulus, negative_inverse), modulus);
    return _mm256_add_epi32(value, _mm256_and_si256(_mm256_srai_epi32(value, 31), modulus));
}

/* Eight residue chains advance together by the eighth power of the common root. */
static __attribute__((target("avx2"))) void root_powers(unsigned char *roots, size_t count, uint32_t root,
                                                        uint32_t one, uint32_t modulus, uint32_t negative_inverse)
{
    if (count < 8) {
        numz_multiply_fft_powers_c(roots, count, root, one, modulus, negative_inverse);
        return;
    }
    unsigned char seeds[32];
    numz_multiply_fft_powers_c(seeds, 8, root, one, modulus, negative_inverse);
    __m256i p = _mm256_set1_epi32((int32_t)modulus), inverse = _mm256_set1_epi32((int32_t)negative_inverse);
    __m256i values = _mm256_loadu_si256((const __m256i_u *)(const void *)seeds);
    __m256i next = multiply_vectors(values, _mm256_set1_epi32((int32_t)root), p, inverse);
    __m256i step = _mm256_permutevar8x32_epi32(next, _mm256_set1_epi32(7));
    if (one != (UINT64_C(1) << 32) % modulus) {
        step = _mm256_set1_epi32((int32_t)root);
        for (unsigned i = 0; i < 3; ++i)
            step = multiply_vectors(step, step, p, inverse);
    }
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        _mm256_storeu_si256((__m256i_u *)(void *)(roots + 4 * i), values);
        values = multiply_vectors(values, step, p, inverse);
    }
    if (i < count) {
        _mm256_storeu_si256((__m256i_u *)(void *)seeds, values);
        memcpy(roots + 4 * i, seeds, 4 * (count - i));
    }
}

/* The width-two root is unity in both directions, so no modular product is needed. */
static __attribute__((target("avx2"))) void width_two(unsigned char *data, size_t count, __m256i modulus)
{
    for (size_t i = 0; i < count; i += 8) {
        __m256i input = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * i));
        __m256i a = _mm256_shuffle_epi32(input, 0xa0), b = _mm256_shuffle_epi32(input, 0xf5);
        __m256i sum = _mm256_sub_epi32(_mm256_add_epi32(a, b), modulus);
        sum = _mm256_add_epi32(sum, _mm256_and_si256(_mm256_srai_epi32(sum, 31), modulus));
        __m256i difference = _mm256_sub_epi32(a, b);
        difference = _mm256_add_epi32(difference, _mm256_and_si256(_mm256_srai_epi32(difference, 31), modulus));
        _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * i), _mm256_blend_epi32(sum, difference, 0xaa));
    }
}

/* Pack several short blocks into each vector instead of falling back to scalar residue chains. */
static __attribute__((target("avx2"))) void short_forward(unsigned char *data, size_t count, size_t width,
                                                          const unsigned char *roots, __m256i p, __m256i inverse)
{
    __m256i twice = _mm256_slli_epi32(p, 1);
    if (width == 2) {
        width_two(data, count, twice);
        return;
    }
    __m256i factors, mask;
    if (width == 4) {
        uint64_t pair;
        memcpy(&pair, roots, sizeof(pair));
        factors = _mm256_set1_epi64x((int64_t)pair);
        mask = _mm256_set_epi32(-1, -1, 0, 0, -1, -1, 0, 0);
    } else {
        factors = _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i_u *)(const void *)roots));
        mask = _mm256_set_epi32(-1, -1, -1, -1, 0, 0, 0, 0);
    }
    for (size_t i = 0; i < count; i += 8) {
        __m256i input = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * i));
        __m256i a, b;
        if (width == 4) {
            a = _mm256_shuffle_epi32(input, 0x44);
            b = _mm256_shuffle_epi32(input, 0xee);
        } else {
            a = _mm256_permute2x128_si256(input, input, 0x00);
            b = _mm256_permute2x128_si256(input, input, 0x11);
        }
        __m256i sum = _mm256_sub_epi32(_mm256_add_epi32(a, b), twice);
        sum = _mm256_add_epi32(sum, _mm256_and_si256(_mm256_srai_epi32(sum, 31), twice));
        __m256i difference = _mm256_sub_epi32(_mm256_add_epi32(a, twice), b);
        difference = multiply_lazy(difference, factors, p, inverse);
        _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * i), _mm256_blendv_epi8(sum, difference, mask));
    }
}

static __attribute__((target("avx2"))) void short_inverse(unsigned char *data, size_t count, size_t width,
                                                          const unsigned char *roots, __m256i p, __m256i inverse)
{
    __m256i twice = _mm256_slli_epi32(p, 1);
    if (width == 2) {
        width_two(data, count, twice);
        return;
    }
    __m256i factors, mask;
    if (width == 4) {
        uint64_t pair;
        memcpy(&pair, roots, sizeof(pair));
        factors = _mm256_set1_epi64x((int64_t)pair);
        mask = _mm256_set_epi32(-1, -1, 0, 0, -1, -1, 0, 0);
    } else {
        factors = _mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i_u *)(const void *)roots));
        mask = _mm256_set_epi32(-1, -1, -1, -1, 0, 0, 0, 0);
    }
    for (size_t i = 0; i < count; i += 8) {
        __m256i input = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * i));
        __m256i a, b;
        if (width == 4) {
            a = _mm256_shuffle_epi32(input, 0x44);
            b = _mm256_shuffle_epi32(input, 0xee);
        } else {
            a = _mm256_permute2x128_si256(input, input, 0x00);
            b = _mm256_permute2x128_si256(input, input, 0x11);
        }
        b = multiply_lazy(b, factors, p, inverse);
        __m256i sum = _mm256_sub_epi32(_mm256_add_epi32(a, b), twice);
        sum = _mm256_add_epi32(sum, _mm256_and_si256(_mm256_srai_epi32(sum, 31), twice));
        __m256i difference = _mm256_sub_epi32(a, b);
        difference = _mm256_add_epi32(difference, _mm256_and_si256(_mm256_srai_epi32(difference, 31), twice));
        _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * i), _mm256_blendv_epi8(sum, difference, mask));
    }
}

static __attribute__((target("avx2"))) void forward_stage(unsigned char *data, size_t count, size_t width,
                                                          const unsigned char *roots, uint32_t modulus,
                                                          uint32_t negative_inverse)
{
    if (count < 8) {
        numz_multiply_fft_forward_c(data, count, width, roots, modulus, negative_inverse);
        return;
    }
    __m256i p = _mm256_set1_epi32((int32_t)modulus), inverse = _mm256_set1_epi32((int32_t)negative_inverse);
    if (width < 16) {
        short_forward(data, count, width, roots, p, inverse);
        return;
    }
    __m256i twice = _mm256_slli_epi32(p, 1);
    size_t half = width / 2;
    for (size_t start = 0; start < count; start += width) {
        for (size_t i = 0; i < half; i += 8) {
            __m256i a = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * (start + i)));
            __m256i b = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * (start + half + i)));
            __m256i root = _mm256_loadu_si256((const __m256i_u *)(const void *)(roots + 4 * i));
            __m256i sum = _mm256_sub_epi32(_mm256_add_epi32(a, b), twice);
            sum = _mm256_add_epi32(sum, _mm256_and_si256(_mm256_srai_epi32(sum, 31), twice));
            __m256i difference = _mm256_sub_epi32(_mm256_add_epi32(a, twice), b);
            difference = multiply_lazy(difference, root, p, inverse);
            _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * (start + i)), sum);
            _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * (start + half + i)), difference);
        }
    }
}

static __attribute__((target("avx2"))) void inverse_stage(unsigned char *data, size_t count, size_t width,
                                                          const unsigned char *roots, uint32_t modulus,
                                                          uint32_t negative_inverse)
{
    if (count < 8) {
        numz_multiply_fft_inverse_c(data, count, width, roots, modulus, negative_inverse);
        return;
    }
    __m256i p = _mm256_set1_epi32((int32_t)modulus), inverse = _mm256_set1_epi32((int32_t)negative_inverse);
    if (width < 16) {
        short_inverse(data, count, width, roots, p, inverse);
        return;
    }
    __m256i twice = _mm256_slli_epi32(p, 1);
    size_t half = width / 2;
    for (size_t start = 0; start < count; start += width) {
        for (size_t i = 0; i < half; i += 8) {
            __m256i a = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * (start + i)));
            __m256i b = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * (start + half + i)));
            __m256i root = _mm256_loadu_si256((const __m256i_u *)(const void *)(roots + 4 * i));
            b = multiply_lazy(b, root, p, inverse);
            __m256i sum = _mm256_sub_epi32(_mm256_add_epi32(a, b), twice);
            sum = _mm256_add_epi32(sum, _mm256_and_si256(_mm256_srai_epi32(sum, 31), twice));
            __m256i difference = _mm256_sub_epi32(a, b);
            difference = _mm256_add_epi32(difference, _mm256_and_si256(_mm256_srai_epi32(difference, 31), twice));
            _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * (start + i)), sum);
            _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * (start + half + i)), difference);
        }
    }
}

static __attribute__((target("avx2"))) void pointwise(unsigned char *left, const unsigned char *right,
                                                      size_t count, uint32_t modulus, uint32_t negative_inverse)
{
    __m256i p = _mm256_set1_epi32((int32_t)modulus), inverse = _mm256_set1_epi32((int32_t)negative_inverse);
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        __m256i a = _mm256_loadu_si256((const __m256i_u *)(const void *)(left + 4 * i));
        __m256i b = _mm256_loadu_si256((const __m256i_u *)(const void *)(right + 4 * i));
        _mm256_storeu_si256((__m256i_u *)(void *)(left + 4 * i), multiply_lazy(a, b, p, inverse));
    }
    if (i < count)
        numz_multiply_fft_pointwise_c(left + 4 * i, right + 4 * i, count - i, modulus, negative_inverse);
}

/* Convert four native words per vector; the tail reads only its remaining complete words. */
static __attribute__((target("avx2"))) void import_words(unsigned char *output, size_t count, const uint64_t *input,
                                                        size_t words, uint32_t modulus, uint32_t negative_inverse,
                                                        uint32_t square)
{
    if (!count)
        return;
    memset(output, 0, 4 * count);
    __m256i p = _mm256_set1_epi32((int32_t)modulus), inverse = _mm256_set1_epi32((int32_t)negative_inverse);
    __m256i factor = _mm256_set1_epi32((int32_t)square);
    size_t i = 0;
    for (; i + 4 <= words; i += 4) {
        __m256i packed = _mm256_loadu_si256((const __m256i_u *)(const void *)(input + i));
        _mm256_storeu_si256((__m256i_u *)(void *)(output + 8 * i), multiply_vectors(packed, factor, p, inverse));
    }
    if (i < words)
        numz_multiply_fft_import_c(output + 8 * i, 2 * (words - i), input + i, words - i,
                                modulus, negative_inverse, square);
}

static __attribute__((target("avx2"))) void scale_words(unsigned char *data, size_t count, uint32_t factor,
                                                       uint32_t modulus, uint32_t negative_inverse)
{
    __m256i p = _mm256_set1_epi32((int32_t)modulus), inverse = _mm256_set1_epi32((int32_t)negative_inverse);
    __m256i multiplier = _mm256_set1_epi32((int32_t)factor);
    size_t i = 0;
    for (; i + 8 <= count; i += 8) {
        __m256i values = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * i));
        _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * i), multiply_vectors(values, multiplier, p, inverse));
    }
    if (i < count)
        numz_multiply_fft_scale_c(data + 4 * i, count - i, factor, modulus, negative_inverse);
}

/* The ordinary scaled twiddles remove both final normalisation factors in the final butterfly. */
static __attribute__((target("avx2"))) void normalise_stage(unsigned char *data, size_t count, size_t width,
                                                           const unsigned char *roots, uint32_t modulus,
                                                           uint32_t negative_inverse)
{
    if (count < 16) {
        numz_multiply_fft_normalise_c(data, count, width, roots, modulus, negative_inverse);
        return;
    }
    uint32_t factor;
    memcpy(&factor, roots, sizeof(factor));
    __m256i p = _mm256_set1_epi32((int32_t)modulus), inverse = _mm256_set1_epi32((int32_t)negative_inverse);
    __m256i scale = _mm256_set1_epi32((int32_t)factor);
    size_t half = width / 2;
    for (size_t i = 0; i < half; i += 8) {
        __m256i a = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * i));
        __m256i b = _mm256_loadu_si256((const __m256i_u *)(const void *)(data + 4 * (half + i)));
        __m256i root = _mm256_loadu_si256((const __m256i_u *)(const void *)(roots + 4 * i));
        a = multiply_vectors(a, scale, p, inverse);
        b = multiply_vectors(b, root, p, inverse);
        __m256i sum = _mm256_sub_epi32(_mm256_add_epi32(a, b), p);
        sum = _mm256_add_epi32(sum, _mm256_and_si256(_mm256_srai_epi32(sum, 31), p));
        __m256i difference = _mm256_sub_epi32(a, b);
        difference = _mm256_add_epi32(difference, _mm256_and_si256(_mm256_srai_epi32(difference, 31), p));
        _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * i), sum);
        _mm256_storeu_si256((__m256i_u *)(void *)(data + 4 * (half + i)), difference);
    }
}

static const numz_multiply_fft_methods_t native_methods = {
    forward_stage, inverse_stage, pointwise, root_powers, import_words, scale_words, normalise_stage
};

/* Select native stages once per transform without mutable configuration or unsupported instructions. */
const numz_multiply_fft_methods_t *numz_multiply_fft_native_methods(void)
{
    return __builtin_cpu_supports("avx2") ? &native_methods : NULL;
}
