/**
 * @file number_primitive_kernels.c
 * @brief Native union storage and arithmetic methods for eight concrete primitive integer types.
 *
 * One dense immutable table has a row per type and columns for its native operations.
 * The typed methods retain checked widening arithmetic.
 * Related native constructors stay together so widened products can construct
 * their results directly. The payload union is private; type coercion and pair
 * dispatch live separately in number_primitive.c.
 */
#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"
#if defined(MARS_NUMBER_PRIMITIVE_NATIVE)
#define MARS_NUMBER_NATIVE_INTERNAL_ACCESS
#include "number_native.h"
#endif

static number_t from_bits_u16(unsigned __int128 bits);
static number_t from_bits_i16(unsigned __int128 bits);
static number_t from_bits_u32(unsigned __int128 bits);
static number_t from_bits_i32(unsigned __int128 bits);
static number_t from_bits_u64(unsigned __int128 bits);
static number_t from_bits_i64(unsigned __int128 bits);
static number_t from_bits_u128(unsigned __int128 bits);
static number_t from_bits_i128(unsigned __int128 bits);

typedef union _primitive_payload_t {
    void *heap;
    uint16_t u16;
    int16_t i16;
    uint32_t u32;
    int32_t i32;
    uint64_t u64;
    int64_t i64;
    unsigned __int128 u128;
    __int128 i128;
    uint64_t words[2];
} primitive_payload_t;

_Static_assert(sizeof(primitive_payload_t) == 2 * sizeof(uintptr_t), "Native payload requires two 64-bit words");
_Static_assert(sizeof(number_t) == 3 * sizeof(uintptr_t), "Primitive handle requires a payload and dispatch tag");
_Static_assert(offsetof(number_t, storage[2]) == 16, "Native entry points read the dispatch tag at byte 16");
_Static_assert(offsetof(number_backend_t, owned_binary) == 0, "Native owning columns start at byte zero");
_Static_assert(offsetof(number_backend_t, kind) == 32, "Native mixed integer dispatch reads the kind at byte 32");
_Static_assert(offsetof(number_backend_t, primitive) == 37, "Native logical dispatch reads concrete storage at byte 37");
_Static_assert(offsetof(number_backend_t, primitive_signed) == 38 &&
               offsetof(number_backend_t, primitive_sign_shift) == 39,
               "Native bounded integer decoding reads the signed flag and shift at bytes 38 and 39");
_Static_assert(offsetof(number_backend_t, owned_bitwise) == 72, "Native logical columns start at byte 72");
_Static_assert(offsetof(number_backend_t, owned_binary[NUMBER_GCD]) == 24, "Native GCD reads its owning column at byte 24");
_Static_assert(offsetof(number_backend_t, sign) == 184, "Native sign queries read the concrete method at byte 184");
_Static_assert(offsetof(number_backend_t, binary) == 208, "Native reusable arithmetic columns start at byte 208");
_Static_assert(offsetof(number_backend_t, divmod) == 240, "Native division reads its concrete column at byte 240");
_Static_assert(offsetof(number_backend_t, exact) == 36 && offsetof(number_backend_t, multiply_pow10) == 248,
               "Native decimal dispatch reads exactness at byte36 and the scaling column at byte248");
_Static_assert(offsetof(number_backend_t, complement) == 96, "Native complement dispatch uses byte 96");
_Static_assert(offsetof(number_backend_t, shift_left) == 104, "Native left-shift dispatch uses byte 104");
_Static_assert(offsetof(number_backend_t, shift_right) == 112, "Native right-shift dispatch uses byte 112");
_Static_assert(offsetof(number_backend_t, with_sign) == 128, "Native absolute-value dispatch uses byte 128");
_Static_assert(NUMBER_SIGN_REVERSE == 0 && NUMBER_SIGN_POSITIVE == 1,
               "Native signed-copy dispatch agrees with its concrete action selectors");
_Static_assert(offsetof(number_backend_t, clone) == 160, "Native clone dispatch uses byte 160");
_Static_assert(NUMBER_BITWISE_AND == 0 && NUMBER_BITWISE_OR == 1 && NUMBER_BITWISE_XOR == 2,
               "Native logical entry selectors agree with the operation columns");
_Static_assert(sizeof(number_backend_t) == 256, "Native exact product widening requires a 256-byte dense row");
_Static_assert(NUMBER_U16 == 2 && NUMBER_I16 == 3 && NUMBER_U32 == 4 && NUMBER_I32 == 5 &&
                   NUMBER_U64 == 6 && NUMBER_I64 == 7 && NUMBER_U128 == 8 && NUMBER_I128 == 9,
               "Native magnitude construction indexes the dense concrete kind interval");
_Static_assert(sizeof(number_kind_t) == 4 && sizeof(unsigned __int128) == 16 &&
                   sizeof(number_primitive_widths) == 129 * 4 && sizeof(number_primitive_masks) == 8 * 16,
               "Native and C magnitude construction share the same table element sizes");
_Static_assert(NUMBER_ADD == 0 && NUMBER_SUBTRACT == 1 && NUMBER_MULTIPLY == 2 && NUMBER_GCD == 3,
               "Native owning entry selectors must agree with the operation columns");
_Static_assert(NUMBER_U128 - NUMBER_U16 == 6 && NUMBER_I128 - NUMBER_U16 == 7,
               "Native mixed products use the final two rows of the primitive table");

static unsigned __int128 primitive_pattern(const number_t *value, const number_backend_t *backend)
{
    unsigned __int128 bits = (unsigned __int128)value->storage[0] | (unsigned __int128)value->storage[1] << 64;
    if (backend->primitive_signed) {
        unsigned shift = backend->primitive_sign_shift;
        bits = (unsigned __int128)((__int128)(bits << shift) >> shift);
    }
    return bits;
}

static number_t primitive_complement(number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    unsigned __int128 bits = primitive_pattern(&number, backend);
    if (backend->primitive_signed && (__int128)bits < 0)
        return num_integer_from_u128((0 - bits) - 1, false);
    unsigned __int128 magnitude;
    if (__builtin_add_overflow(bits, (unsigned __int128)1, &magnitude)) {
        const uint64_t words[] = {0, 0, 1};
        return num_integer_from_words(words, 3, true);
    }
    return num_integer_from_u128(magnitude, true);
}

#if !defined(MARS_NUMBER_PRIMITIVE_NATIVE)
number_t num_primitive_unsigned_complement(number_t number)
{
    return primitive_complement(number);
}
#endif

static number_t primitive_shift(number_t number, unsigned long distance, bool left)
{
    const number_backend_t *backend = num_backend_of(&number);
    unsigned __int128 bits = primitive_pattern(&number, backend);
    bool negative = backend->primitive_signed && (__int128)bits < 0;
    unsigned __int128 magnitude = negative ? 0 - bits : bits;
    if (!magnitude)
        return num_new();
    if (left) {
        if (distance >= 128 || magnitude > (~(unsigned __int128)0 >> distance))
            return numz_shift_promoted(magnitude, distance, negative);
        return num_integer_from_u128(magnitude << distance, negative);
    }
    if (distance >= 128)
        return num_create_from_long(negative ? -1 : 0);
    unsigned __int128 result = magnitude >> distance;
    if (negative && distance && (magnitude & (((unsigned __int128)1 << distance) - 1)))
        ++result;
    return num_integer_from_u128(result, negative);
}

static number_t primitive_shift_left(number_t number, long bits)
{
    unsigned long distance = bits < 0 ? (unsigned long)(-(bits + 1)) + 1 : (unsigned long)bits;
    return primitive_shift(number, distance, bits >= 0);
}

static number_t primitive_shift_right(number_t number, long bits)
{
    unsigned long distance = bits < 0 ? (unsigned long)(-(bits + 1)) + 1 : (unsigned long)bits;
    return primitive_shift(number, distance, bits < 0);
}

#if !defined(MARS_NUMBER_PRIMITIVE_NATIVE)
/* Unsigned concrete rows have a complete magnitude already; no signed-width decoding is needed. */
number_t num_primitive_unsigned_shift_left(number_t number, long bits)
{
    unsigned __int128 magnitude = (unsigned __int128)number.storage[0] | (unsigned __int128)number.storage[1] << 64;
    if (bits < 0) {
        unsigned long distance = (unsigned long)(-(bits + 1)) + 1;
        return num_integer_from_u128(distance >= 128 ? 0 : magnitude >> distance, false);
    }
    if (!magnitude)
        return num_new();
    unsigned long distance = (unsigned long)bits;
    if (distance >= 128 || magnitude > (~(unsigned __int128)0 >> distance))
        return numz_shift_promoted(magnitude, distance, false);
    return num_integer_from_u128(magnitude << distance, false);
}

/* A negative right-shift distance selects the same unsigned widening operation as the left slot. */
number_t num_primitive_unsigned_shift_right(number_t number, long bits)
{
    unsigned __int128 magnitude = (unsigned __int128)number.storage[0] | (unsigned __int128)number.storage[1] << 64;
    if (bits >= 0)
        return num_integer_from_u128((unsigned long)bits >= 128 ? 0 : magnitude >> (unsigned long)bits, false);
    if (!magnitude)
        return num_new();
    unsigned long distance = (unsigned long)(-(bits + 1)) + 1;
    if (distance >= 128 || magnitude > (~(unsigned __int128)0 >> distance))
        return numz_shift_promoted(magnitude, distance, false);
    return num_integer_from_u128(magnitude << distance, false);
}

#endif

static number_t primitive_clone(number_t number)
{
    return number;
}

static void primitive_destroy(number_t *number)
{
    if (number)
        *number = (number_t){0};
}

static bool primitive_set_long(number_t *number, long value)
{
    *number = num_primitive_from_long(value);
    return true;
}

static bool primitive_copy(number_t *result, const number_t *number)
{
    *result = *number;
    return true;
}

#if !defined(MARS_NUMBER_PRIMITIVE_NATIVE)
/* Sign changes retain exact canonical widths, including full-width unsigned promotion. */
number_t num_primitive_with_sign(number_t number, number_sign_mode_t mode)
{
    const number_backend_t *backend = num_backend_of(&number);
    unsigned __int128 bits = primitive_pattern(&number, backend);
    unsigned __int128 magnitude = backend->primitive_signed && (__int128)bits < 0 ? 0 - bits : bits;
    bool negative = mode == NUMBER_SIGN_REVERSE ? magnitude &&
                       !(backend->primitive_signed && (__int128)bits < 0) : mode == NUMBER_SIGN_NEGATIVE;
    return num_integer_from_u128(magnitude, negative);
}
#endif

static char *primitive_to_text(const void *payload)
{
    const number_t *number = payload;
    const number_backend_t *backend = num_backend_of(number);
    unsigned __int128 bits = primitive_pattern(number, backend);
    bool negative = backend->primitive_signed && (__int128)bits < 0;
    unsigned __int128 magnitude = negative ? 0 - bits : bits;
    uint64_t words[] = {(uint64_t)magnitude, (uint64_t)(magnitude >> 64)};
    return numz_decimal_text(words, words[1] ? 2 : words[0] != 0, negative);
}

/* Native-width interpretation is described by the concrete row, without virtual reads or casts. */
static unsigned __int128 primitive_magnitude(const number_t *value, const number_backend_t *backend)
{
    unsigned __int128 bits = primitive_pattern(value, backend);
    return backend->primitive_signed && (__int128)bits < 0 ? 0 - bits : bits;
}

static number_t primitive_gcd_owned(const number_t *a, const number_t *b)
{
    const number_backend_t *av = num_backend_of(a), *bv = num_backend_of(b);
    unsigned __int128 left = primitive_magnitude(a, av), right = primitive_magnitude(b, bv);
    unsigned __int128 gcd;
    if (!(left >> 64) && !(right >> 64)) {
        gcd = numz_gcd_word((uint64_t)left, (uint64_t)right);
    } else if ((left >> 64) && (right >> 64)) {
        numz_gcd_pair_t pair = numz_gcd_pair((uint64_t)left, (uint64_t)(left >> 64),
                                            (uint64_t)right, (uint64_t)(right >> 64));
        gcd = ((unsigned __int128)pair.high << 64) | pair.low;
    } else {
        unsigned __int128 large = (left >> 64) ? left : right;
        uint64_t small = (uint64_t)((left >> 64) ? right : left);
        if (small) {
            uint64_t high = (uint64_t)(large >> 64);
            if (high >= small) {
                high -= small;
                if (high >= small)
                    high %= small;
            }
            uint64_t rest = numz_divide_digit(high, (uint64_t)large, small).remainder;
            gcd = numz_gcd_word(rest, small);
        } else {
            gcd = large;
        }
    }
    return num_integer_from_u128(gcd, false);
}

static bool primitive_gcd(const void *first, const void *second, void *output)
{
    number_t result = primitive_gcd_owned(first, second);
    if (!num_is_valid(result))
        return false;
    *(number_t *)output = result;
    return true;
}

static uint16_t read_u16(const number_t *number)
{
    return (uint16_t)number->storage[0];
}

static number_t from_bits_u16(unsigned __int128 bits)
{
    return (number_t){{(uint16_t)bits, 0,
                        (uintptr_t)&number_primitive_backends[NUMBER_U16 - NUMBER_U16]}};
}

static number_t create_u16(void)
{
    return from_bits_u16(0);
}

static unsigned __int128 native_bits_u16(const number_t *number)
{
    return (unsigned __int128)read_u16(number);
}

static int sign_u16(const number_t *number)
{
    uint16_t value = read_u16(number);
    return value != 0;
}

static size_t word_count_u16(const number_t *number)
{
    uint16_t value = read_u16(number);
    unsigned __int128 magnitude = value;
    return (magnitude >> 64) ? 2 : magnitude != 0;
}

static uint64_t word_u16(const number_t *number, size_t index)
{
    uint16_t value = read_u16(number);
    unsigned __int128 magnitude = value;
    return index < 2 ? (uint64_t)(magnitude >> (index * 64)) : 0;
}

static int compare_u16(const void *first, const void *second)
{
    uint16_t a = read_u16(first), b = read_u16(second);
    return (a > b) - (a < b);
}

static bool add_u16(const void *first, const void *second, void *output)
{
    uint16_t a = read_u16(first), b = read_u16(second), result;
    if (__builtin_add_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_ADD);
    *(number_t *)output = from_bits_u16((unsigned __int128)result);
    return true;
}

static bool sub_u16(const void *first, const void *second, void *output)
{
    uint16_t a = read_u16(first), b = read_u16(second), result;
    if (__builtin_sub_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_SUBTRACT);
    *(number_t *)output = from_bits_u16((unsigned __int128)result);
    return true;
}

static bool mul_u16(const void *first, const void *second, void *output)
{
    uint32_t a = (uint32_t)read_u16(first), b = (uint32_t)read_u16(second);
    *(number_t *)output = from_bits_u32((unsigned __int128)(a * b));
    return true;
}

static bool divmod_u16(const void *first, const void *second, void *quotient, void *remainder)
{
    uint16_t a = read_u16(first), b = read_u16(second);
    if (!b)
        return false;
    uint16_t q = (uint16_t)(a / b), r = (uint16_t)(a % b);
    *(number_t *)quotient = from_bits_u16((unsigned __int128)q);
    *(number_t *)remainder = from_bits_u16((unsigned __int128)r);
    return true;
}

static bool bit_and_u16(const void *first, const void *second, void *output)
{
    uint16_t a = read_u16(first), b = read_u16(second);
    *(number_t *)output = from_bits_u16((unsigned __int128)((uint16_t)(a & b)));
    return true;
}

static bool bit_or_u16(const void *first, const void *second, void *output)
{
    uint16_t a = read_u16(first), b = read_u16(second);
    *(number_t *)output = from_bits_u16((unsigned __int128)((uint16_t)(a | b)));
    return true;
}

static bool bit_xor_u16(const void *first, const void *second, void *output)
{
    uint16_t a = read_u16(first), b = read_u16(second);
    *(number_t *)output = from_bits_u16((unsigned __int128)((uint16_t)(a ^ b)));
    return true;
}

static int16_t read_i16(const number_t *number)
{
    return (int16_t)number->storage[0];
}

static number_t from_bits_i16(unsigned __int128 bits)
{
    return (number_t){{(uint16_t)bits, 0,
                        (uintptr_t)&number_primitive_backends[NUMBER_I16 - NUMBER_U16]}};
}

static number_t create_i16(void)
{
    return from_bits_i16(0);
}

static unsigned __int128 native_bits_i16(const number_t *number)
{
    return (unsigned __int128)read_i16(number);
}

static int sign_i16(const number_t *number)
{
    int16_t value = read_i16(number);
    return (value > 0) - (value < 0);
}

static size_t word_count_i16(const number_t *number)
{
    int16_t value = read_i16(number);
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    return (magnitude >> 64) ? 2 : magnitude != 0;
}

static uint64_t word_i16(const number_t *number, size_t index)
{
    int16_t value = read_i16(number);
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    return index < 2 ? (uint64_t)(magnitude >> (index * 64)) : 0;
}

static int compare_i16(const void *first, const void *second)
{
    int16_t a = read_i16(first), b = read_i16(second);
    return (a > b) - (a < b);
}

static bool add_i16(const void *first, const void *second, void *output)
{
    int16_t a = read_i16(first), b = read_i16(second), result;
    if (__builtin_add_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_ADD);
    *(number_t *)output = from_bits_i16((unsigned __int128)result);
    return true;
}

static bool sub_i16(const void *first, const void *second, void *output)
{
    int16_t a = read_i16(first), b = read_i16(second), result;
    if (__builtin_sub_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_SUBTRACT);
    *(number_t *)output = from_bits_i16((unsigned __int128)result);
    return true;
}

static bool mul_i16(const void *first, const void *second, void *output)
{
    int32_t a = (int32_t)read_i16(first), b = (int32_t)read_i16(second);
    *(number_t *)output = from_bits_i32((unsigned __int128)(a * b));
    return true;
}

static bool divmod_i16(const void *first, const void *second, void *quotient, void *remainder)
{
    int16_t a = read_i16(first), b = read_i16(second);
    if (!b)
        return false;
    if (a == INT16_MIN && b == -1)
        return numz_divmod_handles(first, second, quotient, remainder);
    int16_t q = (int16_t)(a / b), r = (int16_t)(a % b);
    *(number_t *)quotient = from_bits_i16((unsigned __int128)q);
    *(number_t *)remainder = from_bits_i16((unsigned __int128)r);
    return true;
}

static bool bit_and_i16(const void *first, const void *second, void *output)
{
    int16_t a = read_i16(first), b = read_i16(second);
    *(number_t *)output = from_bits_i16((unsigned __int128)((int16_t)(a & b)));
    return true;
}

static bool bit_or_i16(const void *first, const void *second, void *output)
{
    int16_t a = read_i16(first), b = read_i16(second);
    *(number_t *)output = from_bits_i16((unsigned __int128)((int16_t)(a | b)));
    return true;
}

static bool bit_xor_i16(const void *first, const void *second, void *output)
{
    int16_t a = read_i16(first), b = read_i16(second);
    *(number_t *)output = from_bits_i16((unsigned __int128)((int16_t)(a ^ b)));
    return true;
}

static uint32_t read_u32(const number_t *number)
{
    return (uint32_t)number->storage[0];
}

static number_t from_bits_u32(unsigned __int128 bits)
{
    return (number_t){{(uint32_t)bits, 0,
                        (uintptr_t)&number_primitive_backends[NUMBER_U32 - NUMBER_U16]}};
}

static number_t create_u32(void)
{
    return from_bits_u32(0);
}

static unsigned __int128 native_bits_u32(const number_t *number)
{
    return (unsigned __int128)read_u32(number);
}

static int sign_u32(const number_t *number)
{
    uint32_t value = read_u32(number);
    return value != 0;
}

static size_t word_count_u32(const number_t *number)
{
    uint32_t value = read_u32(number);
    unsigned __int128 magnitude = value;
    return (magnitude >> 64) ? 2 : magnitude != 0;
}

static uint64_t word_u32(const number_t *number, size_t index)
{
    uint32_t value = read_u32(number);
    unsigned __int128 magnitude = value;
    return index < 2 ? (uint64_t)(magnitude >> (index * 64)) : 0;
}

static int compare_u32(const void *first, const void *second)
{
    uint32_t a = read_u32(first), b = read_u32(second);
    return (a > b) - (a < b);
}

static bool add_u32(const void *first, const void *second, void *output)
{
    uint32_t a = read_u32(first), b = read_u32(second), result;
    if (__builtin_add_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_ADD);
    *(number_t *)output = from_bits_u32((unsigned __int128)result);
    return true;
}

static bool sub_u32(const void *first, const void *second, void *output)
{
    uint32_t a = read_u32(first), b = read_u32(second), result;
    if (__builtin_sub_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_SUBTRACT);
    *(number_t *)output = from_bits_u32((unsigned __int128)result);
    return true;
}

static bool mul_u32(const void *first, const void *second, void *output)
{
    uint64_t a = (uint64_t)read_u32(first), b = (uint64_t)read_u32(second);
    *(number_t *)output = from_bits_u64((unsigned __int128)(a * b));
    return true;
}

static bool divmod_u32(const void *first, const void *second, void *quotient, void *remainder)
{
    uint32_t a = read_u32(first), b = read_u32(second);
    if (!b)
        return false;
    uint32_t q = (uint32_t)(a / b), r = (uint32_t)(a % b);
    *(number_t *)quotient = from_bits_u32((unsigned __int128)q);
    *(number_t *)remainder = from_bits_u32((unsigned __int128)r);
    return true;
}

static bool bit_and_u32(const void *first, const void *second, void *output)
{
    uint32_t a = read_u32(first), b = read_u32(second);
    *(number_t *)output = from_bits_u32((unsigned __int128)((uint32_t)(a & b)));
    return true;
}

static bool bit_or_u32(const void *first, const void *second, void *output)
{
    uint32_t a = read_u32(first), b = read_u32(second);
    *(number_t *)output = from_bits_u32((unsigned __int128)((uint32_t)(a | b)));
    return true;
}

static bool bit_xor_u32(const void *first, const void *second, void *output)
{
    uint32_t a = read_u32(first), b = read_u32(second);
    *(number_t *)output = from_bits_u32((unsigned __int128)((uint32_t)(a ^ b)));
    return true;
}

static int32_t read_i32(const number_t *number)
{
    return (int32_t)number->storage[0];
}

static number_t from_bits_i32(unsigned __int128 bits)
{
    return (number_t){{(uint32_t)bits, 0,
                        (uintptr_t)&number_primitive_backends[NUMBER_I32 - NUMBER_U16]}};
}

static number_t create_i32(void)
{
    return from_bits_i32(0);
}

static unsigned __int128 native_bits_i32(const number_t *number)
{
    return (unsigned __int128)read_i32(number);
}

static int sign_i32(const number_t *number)
{
    int32_t value = read_i32(number);
    return (value > 0) - (value < 0);
}

static size_t word_count_i32(const number_t *number)
{
    int32_t value = read_i32(number);
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    return (magnitude >> 64) ? 2 : magnitude != 0;
}

static uint64_t word_i32(const number_t *number, size_t index)
{
    int32_t value = read_i32(number);
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    return index < 2 ? (uint64_t)(magnitude >> (index * 64)) : 0;
}

static int compare_i32(const void *first, const void *second)
{
    int32_t a = read_i32(first), b = read_i32(second);
    return (a > b) - (a < b);
}

static bool add_i32(const void *first, const void *second, void *output)
{
    int32_t a = read_i32(first), b = read_i32(second), result;
    if (__builtin_add_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_ADD);
    *(number_t *)output = from_bits_i32((unsigned __int128)result);
    return true;
}

static bool sub_i32(const void *first, const void *second, void *output)
{
    int32_t a = read_i32(first), b = read_i32(second), result;
    if (__builtin_sub_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_SUBTRACT);
    *(number_t *)output = from_bits_i32((unsigned __int128)result);
    return true;
}

static bool mul_i32(const void *first, const void *second, void *output)
{
    int64_t a = (int64_t)read_i32(first), b = (int64_t)read_i32(second);
    *(number_t *)output = from_bits_i64((unsigned __int128)(a * b));
    return true;
}

static bool divmod_i32(const void *first, const void *second, void *quotient, void *remainder)
{
    int32_t a = read_i32(first), b = read_i32(second);
    if (!b)
        return false;
    if (a == INT32_MIN && b == -1)
        return numz_divmod_handles(first, second, quotient, remainder);
    int32_t q = (int32_t)(a / b), r = (int32_t)(a % b);
    *(number_t *)quotient = from_bits_i32((unsigned __int128)q);
    *(number_t *)remainder = from_bits_i32((unsigned __int128)r);
    return true;
}

static bool bit_and_i32(const void *first, const void *second, void *output)
{
    int32_t a = read_i32(first), b = read_i32(second);
    *(number_t *)output = from_bits_i32((unsigned __int128)((int32_t)(a & b)));
    return true;
}

static bool bit_or_i32(const void *first, const void *second, void *output)
{
    int32_t a = read_i32(first), b = read_i32(second);
    *(number_t *)output = from_bits_i32((unsigned __int128)((int32_t)(a | b)));
    return true;
}

static bool bit_xor_i32(const void *first, const void *second, void *output)
{
    int32_t a = read_i32(first), b = read_i32(second);
    *(number_t *)output = from_bits_i32((unsigned __int128)((int32_t)(a ^ b)));
    return true;
}

static uint64_t read_u64(const number_t *number)
{
    return (uint64_t)number->storage[0];
}

static number_t from_bits_u64(unsigned __int128 bits)
{
    return (number_t){{(uint64_t)bits, 0,
                        (uintptr_t)&number_primitive_backends[NUMBER_U64 - NUMBER_U16]}};
}

static number_t create_u64(void)
{
    return from_bits_u64(0);
}

static unsigned __int128 native_bits_u64(const number_t *number)
{
    return (unsigned __int128)read_u64(number);
}

static int sign_u64(const number_t *number)
{
    uint64_t value = read_u64(number);
    return value != 0;
}

static size_t word_count_u64(const number_t *number)
{
    uint64_t value = read_u64(number);
    unsigned __int128 magnitude = value;
    return (magnitude >> 64) ? 2 : magnitude != 0;
}

static uint64_t word_u64(const number_t *number, size_t index)
{
    uint64_t value = read_u64(number);
    unsigned __int128 magnitude = value;
    return index < 2 ? (uint64_t)(magnitude >> (index * 64)) : 0;
}

static int compare_u64(const void *first, const void *second)
{
    uint64_t a = read_u64(first), b = read_u64(second);
    return (a > b) - (a < b);
}

static bool add_u64(const void *first, const void *second, void *output)
{
    uint64_t a = read_u64(first), b = read_u64(second), result;
    if (__builtin_add_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_ADD);
    *(number_t *)output = from_bits_u64((unsigned __int128)result);
    return true;
}

static bool sub_u64(const void *first, const void *second, void *output)
{
    uint64_t a = read_u64(first), b = read_u64(second), result;
    if (__builtin_sub_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_SUBTRACT);
    *(number_t *)output = from_bits_u64((unsigned __int128)result);
    return true;
}

static bool mul_u64(const void *first, const void *second, void *output)
{
    unsigned __int128 a = (unsigned __int128)read_u64(first), b = (unsigned __int128)read_u64(second);
    *(number_t *)output = from_bits_u128((unsigned __int128)(a * b));
    return true;
}

static bool divmod_u64(const void *first, const void *second, void *quotient, void *remainder)
{
    uint64_t a = read_u64(first), b = read_u64(second);
    if (!b)
        return false;
    uint64_t q = (uint64_t)(a / b), r = (uint64_t)(a % b);
    *(number_t *)quotient = from_bits_u64((unsigned __int128)q);
    *(number_t *)remainder = from_bits_u64((unsigned __int128)r);
    return true;
}

static bool bit_and_u64(const void *first, const void *second, void *output)
{
    uint64_t a = read_u64(first), b = read_u64(second);
    *(number_t *)output = from_bits_u64((unsigned __int128)((uint64_t)(a & b)));
    return true;
}

static bool bit_or_u64(const void *first, const void *second, void *output)
{
    uint64_t a = read_u64(first), b = read_u64(second);
    *(number_t *)output = from_bits_u64((unsigned __int128)((uint64_t)(a | b)));
    return true;
}

static bool bit_xor_u64(const void *first, const void *second, void *output)
{
    uint64_t a = read_u64(first), b = read_u64(second);
    *(number_t *)output = from_bits_u64((unsigned __int128)((uint64_t)(a ^ b)));
    return true;
}

static int64_t read_i64(const number_t *number)
{
    return (int64_t)number->storage[0];
}

static number_t from_bits_i64(unsigned __int128 bits)
{
    return (number_t){{(uint64_t)bits, 0,
                        (uintptr_t)&number_primitive_backends[NUMBER_I64 - NUMBER_U16]}};
}

static number_t create_i64(void)
{
    return from_bits_i64(0);
}

static unsigned __int128 native_bits_i64(const number_t *number)
{
    return (unsigned __int128)read_i64(number);
}

static int sign_i64(const number_t *number)
{
    int64_t value = read_i64(number);
    return (value > 0) - (value < 0);
}

static size_t word_count_i64(const number_t *number)
{
    int64_t value = read_i64(number);
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    return (magnitude >> 64) ? 2 : magnitude != 0;
}

static uint64_t word_i64(const number_t *number, size_t index)
{
    int64_t value = read_i64(number);
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    return index < 2 ? (uint64_t)(magnitude >> (index * 64)) : 0;
}

static int compare_i64(const void *first, const void *second)
{
    int64_t a = read_i64(first), b = read_i64(second);
    return (a > b) - (a < b);
}

static bool add_i64(const void *first, const void *second, void *output)
{
    int64_t a = read_i64(first), b = read_i64(second), result;
    if (__builtin_add_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_ADD);
    *(number_t *)output = from_bits_i64((unsigned __int128)result);
    return true;
}

static bool sub_i64(const void *first, const void *second, void *output)
{
    int64_t a = read_i64(first), b = read_i64(second), result;
    if (__builtin_sub_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_SUBTRACT);
    *(number_t *)output = from_bits_i64((unsigned __int128)result);
    return true;
}

static bool mul_i64(const void *first, const void *second, void *output)
{
    __int128 a = (__int128)read_i64(first), b = (__int128)read_i64(second);
    *(number_t *)output = from_bits_i128((unsigned __int128)(a * b));
    return true;
}

static bool divmod_i64(const void *first, const void *second, void *quotient, void *remainder)
{
    int64_t a = read_i64(first), b = read_i64(second);
    if (!b)
        return false;
    if (a == INT64_MIN && b == -1)
        return numz_divmod_handles(first, second, quotient, remainder);
    int64_t q = (int64_t)(a / b), r = (int64_t)(a % b);
    *(number_t *)quotient = from_bits_i64((unsigned __int128)q);
    *(number_t *)remainder = from_bits_i64((unsigned __int128)r);
    return true;
}

static bool bit_and_i64(const void *first, const void *second, void *output)
{
    int64_t a = read_i64(first), b = read_i64(second);
    *(number_t *)output = from_bits_i64((unsigned __int128)((int64_t)(a & b)));
    return true;
}

static bool bit_or_i64(const void *first, const void *second, void *output)
{
    int64_t a = read_i64(first), b = read_i64(second);
    *(number_t *)output = from_bits_i64((unsigned __int128)((int64_t)(a | b)));
    return true;
}

static bool bit_xor_i64(const void *first, const void *second, void *output)
{
    int64_t a = read_i64(first), b = read_i64(second);
    *(number_t *)output = from_bits_i64((unsigned __int128)((int64_t)(a ^ b)));
    return true;
}

static unsigned __int128 read_u128(const number_t *number)
{
    return (unsigned __int128)((unsigned __int128)number->storage[0] | ((unsigned __int128)number->storage[1] << 64));
}

static number_t from_bits_u128(unsigned __int128 bits)
{
    return (number_t){{(uint64_t)bits, (uint64_t)(bits >> 64),
                        (uintptr_t)&number_primitive_backends[NUMBER_U128 - NUMBER_U16]}};
}

static number_t create_u128(void)
{
    return from_bits_u128(0);
}

static unsigned __int128 native_bits_u128(const number_t *number)
{
    return (unsigned __int128)read_u128(number);
}

static int sign_u128(const number_t *number)
{
    unsigned __int128 value = read_u128(number);
    return value != 0;
}

static size_t word_count_u128(const number_t *number)
{
    unsigned __int128 value = read_u128(number);
    unsigned __int128 magnitude = value;
    return (magnitude >> 64) ? 2 : magnitude != 0;
}

static uint64_t word_u128(const number_t *number, size_t index)
{
    unsigned __int128 value = read_u128(number);
    unsigned __int128 magnitude = value;
    return index < 2 ? (uint64_t)(magnitude >> (index * 64)) : 0;
}

static int compare_u128(const void *first, const void *second)
{
    unsigned __int128 a = read_u128(first), b = read_u128(second);
    return (a > b) - (a < b);
}

static bool add_u128(const void *first, const void *second, void *output)
{
    unsigned __int128 a = read_u128(first), b = read_u128(second), result;
    if (__builtin_add_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_ADD);
    *(number_t *)output = from_bits_u128((unsigned __int128)result);
    return true;
}

static bool sub_u128(const void *first, const void *second, void *output)
{
    unsigned __int128 a = read_u128(first), b = read_u128(second), result;
    if (__builtin_sub_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_SUBTRACT);
    *(number_t *)output = from_bits_u128((unsigned __int128)result);
    return true;
}

static bool mul_u128(const void *first, const void *second, void *output)
{
    unsigned __int128 a = read_u128(first), b = read_u128(second), result;
    if (__builtin_mul_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_MULTIPLY);
    *(number_t *)output = from_bits_u128((unsigned __int128)result);
    return true;
}

static bool divmod_u128(const void *first, const void *second, void *quotient, void *remainder)
{
    unsigned __int128 a = read_u128(first), b = read_u128(second);
    if (!b)
        return false;
    unsigned __int128 q = (unsigned __int128)(a / b), r = (unsigned __int128)(a % b);
    *(number_t *)quotient = from_bits_u128((unsigned __int128)q);
    *(number_t *)remainder = from_bits_u128((unsigned __int128)r);
    return true;
}

static bool bit_and_u128(const void *first, const void *second, void *output)
{
    unsigned __int128 a = read_u128(first), b = read_u128(second);
    *(number_t *)output = from_bits_u128((unsigned __int128)((unsigned __int128)(a & b)));
    return true;
}

static bool bit_or_u128(const void *first, const void *second, void *output)
{
    unsigned __int128 a = read_u128(first), b = read_u128(second);
    *(number_t *)output = from_bits_u128((unsigned __int128)((unsigned __int128)(a | b)));
    return true;
}

static bool bit_xor_u128(const void *first, const void *second, void *output)
{
    unsigned __int128 a = read_u128(first), b = read_u128(second);
    *(number_t *)output = from_bits_u128((unsigned __int128)((unsigned __int128)(a ^ b)));
    return true;
}

static __int128 read_i128(const number_t *number)
{
    return (__int128)((unsigned __int128)number->storage[0] | ((unsigned __int128)number->storage[1] << 64));
}

static number_t from_bits_i128(unsigned __int128 bits)
{
    return (number_t){{(uint64_t)bits, (uint64_t)(bits >> 64),
                        (uintptr_t)&number_primitive_backends[NUMBER_I128 - NUMBER_U16]}};
}

static number_t create_i128(void)
{
    return from_bits_i128(0);
}

static unsigned __int128 native_bits_i128(const number_t *number)
{
    return (unsigned __int128)read_i128(number);
}

static int sign_i128(const number_t *number)
{
    __int128 value = read_i128(number);
    return (value > 0) - (value < 0);
}

static size_t word_count_i128(const number_t *number)
{
    __int128 value = read_i128(number);
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    return (magnitude >> 64) ? 2 : magnitude != 0;
}

static uint64_t word_i128(const number_t *number, size_t index)
{
    __int128 value = read_i128(number);
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    return index < 2 ? (uint64_t)(magnitude >> (index * 64)) : 0;
}

static int compare_i128(const void *first, const void *second)
{
    __int128 a = read_i128(first), b = read_i128(second);
    return (a > b) - (a < b);
}

static bool add_i128(const void *first, const void *second, void *output)
{
    __int128 a = read_i128(first), b = read_i128(second), result;
    if (__builtin_add_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_ADD);
    *(number_t *)output = from_bits_i128((unsigned __int128)result);
    return true;
}

static bool sub_i128(const void *first, const void *second, void *output)
{
    __int128 a = read_i128(first), b = read_i128(second), result;
    if (__builtin_sub_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_SUBTRACT);
    *(number_t *)output = from_bits_i128((unsigned __int128)result);
    return true;
}

static bool mul_i128(const void *first, const void *second, void *output)
{
    __int128 a = read_i128(first), b = read_i128(second), result;
    if (__builtin_mul_overflow(a, b, &result))
        return num_primitive_promote(first, second, output, NUMBER_MULTIPLY);
    *(number_t *)output = from_bits_i128((unsigned __int128)result);
    return true;
}

static bool divmod_i128(const void *first, const void *second, void *quotient, void *remainder)
{
    __int128 a = read_i128(first), b = read_i128(second);
    if (!b)
        return false;
    if (a == (-(__int128)(((unsigned __int128)1 << 127) - 1) - 1) && b == -1)
        return numz_divmod_handles(first, second, quotient, remainder);
    __int128 q = (__int128)(a / b), r = (__int128)(a % b);
    *(number_t *)quotient = from_bits_i128((unsigned __int128)q);
    *(number_t *)remainder = from_bits_i128((unsigned __int128)r);
    return true;
}

static bool bit_and_i128(const void *first, const void *second, void *output)
{
    __int128 a = read_i128(first), b = read_i128(second);
    *(number_t *)output = from_bits_i128((unsigned __int128)((__int128)(a & b)));
    return true;
}

static bool bit_or_i128(const void *first, const void *second, void *output)
{
    __int128 a = read_i128(first), b = read_i128(second);
    *(number_t *)output = from_bits_i128((unsigned __int128)((__int128)(a | b)));
    return true;
}

static bool bit_xor_i128(const void *first, const void *second, void *output)
{
    __int128 a = read_i128(first), b = read_i128(second);
    *(number_t *)output = from_bits_i128((unsigned __int128)((__int128)(a ^ b)));
    return true;
}

static number_t root_u16(number_t number)
{
    return from_bits_u16(numz_isqrt_word(read_u16(&number)));
}

static number_t root_i16(number_t number)
{
    int16_t value = read_i16(&number);
    if (value < 0) {
        errno = EDOM;
        return (number_t){0};
    }
    return from_bits_u16(numz_isqrt_word((uint64_t)value));
}

static number_t root_u32(number_t number)
{
    return from_bits_u16(numz_isqrt_word(read_u32(&number)));
}

static number_t root_i32(number_t number)
{
    int32_t value = read_i32(&number);
    if (value < 0) {
        errno = EDOM;
        return (number_t){0};
    }
    return from_bits_u16(numz_isqrt_word((uint64_t)value));
}

static number_t root_u64(number_t number)
{
    return from_bits_u32(numz_isqrt_word(read_u64(&number)));
}

static number_t root_i64(number_t number)
{
    int64_t value = read_i64(&number);
    if (value < 0) {
        errno = EDOM;
        return (number_t){0};
    }
    return from_bits_u32(numz_isqrt_word((uint64_t)value));
}

static number_t root_u128(number_t number)
{
    unsigned __int128 value = read_u128(&number);
    return from_bits_u64(numz_isqrt_pair((uint64_t)value, (uint64_t)(value >> 64)));
}

static number_t root_i128(number_t number)
{
    __int128 value = read_i128(&number);
    if (value < 0) {
        errno = EDOM;
        return (number_t){0};
    }
    return from_bits_u64(numz_isqrt_pair((uint64_t)value, (uint64_t)((unsigned __int128)value >> 64)));
}

/* Return directly into the caller's owning slot; only checked overflow enters the materialisation helper. */
#if !defined(MARS_NUMBER_PRIMITIVE_NATIVE)
static number_t owned_add_u16(const number_t *left, const number_t *right)
{
    uint16_t a = (uint16_t)read_u16(left), b = (uint16_t)read_u16(right);
    uint16_t result = (uint16_t)(a + b);
    if (result < a)
        return num_primitive_promote_owned(left, right, NUMBER_ADD);
    return from_bits_u16((unsigned __int128)result);
}

static number_t owned_sub_u16(const number_t *left, const number_t *right)
{
    uint16_t a = (uint16_t)read_u16(left), b = (uint16_t)read_u16(right);
    uint16_t result = (uint16_t)(a - b);
    if (a < b)
        return num_primitive_promote_owned(left, right, NUMBER_SUBTRACT);
    return from_bits_u16((unsigned __int128)result);
}

static number_t owned_mul_u16(const number_t *left, const number_t *right)
{
    uint32_t a = (uint32_t)read_u16(left), b = (uint32_t)read_u16(right);
    return from_bits_u32((unsigned __int128)(a * b));
}

static number_t owned_add_i16(const number_t *left, const number_t *right)
{
    uint16_t a = (uint16_t)read_i16(left), b = (uint16_t)read_i16(right);
    uint16_t result = (uint16_t)(a + b);
    if (((a ^ result) & (b ^ result)) & ((uint16_t)1 << 15))
        return num_primitive_promote_owned(left, right, NUMBER_ADD);
    return from_bits_i16((unsigned __int128)result);
}

static number_t owned_sub_i16(const number_t *left, const number_t *right)
{
    uint16_t a = (uint16_t)read_i16(left), b = (uint16_t)read_i16(right);
    uint16_t result = (uint16_t)(a - b);
    if (((a ^ b) & (a ^ result)) & ((uint16_t)1 << 15))
        return num_primitive_promote_owned(left, right, NUMBER_SUBTRACT);
    return from_bits_i16((unsigned __int128)result);
}

static number_t owned_mul_i16(const number_t *left, const number_t *right)
{
    int32_t a = (int32_t)read_i16(left), b = (int32_t)read_i16(right);
    return from_bits_i32((unsigned __int128)(a * b));
}

static number_t owned_add_u32(const number_t *left, const number_t *right)
{
    uint32_t a = (uint32_t)read_u32(left), b = (uint32_t)read_u32(right);
    uint32_t result = (uint32_t)(a + b);
    if (result < a)
        return num_primitive_promote_owned(left, right, NUMBER_ADD);
    return from_bits_u32((unsigned __int128)result);
}

static number_t owned_sub_u32(const number_t *left, const number_t *right)
{
    uint32_t a = (uint32_t)read_u32(left), b = (uint32_t)read_u32(right);
    uint32_t result = (uint32_t)(a - b);
    if (a < b)
        return num_primitive_promote_owned(left, right, NUMBER_SUBTRACT);
    return from_bits_u32((unsigned __int128)result);
}

static number_t owned_mul_u32(const number_t *left, const number_t *right)
{
    uint64_t a = (uint64_t)read_u32(left), b = (uint64_t)read_u32(right);
    return from_bits_u64((unsigned __int128)(a * b));
}

static number_t owned_add_i32(const number_t *left, const number_t *right)
{
    uint32_t a = (uint32_t)read_i32(left), b = (uint32_t)read_i32(right);
    uint32_t result = (uint32_t)(a + b);
    if (((a ^ result) & (b ^ result)) & ((uint32_t)1 << 31))
        return num_primitive_promote_owned(left, right, NUMBER_ADD);
    return from_bits_i32((unsigned __int128)result);
}

static number_t owned_sub_i32(const number_t *left, const number_t *right)
{
    uint32_t a = (uint32_t)read_i32(left), b = (uint32_t)read_i32(right);
    uint32_t result = (uint32_t)(a - b);
    if (((a ^ b) & (a ^ result)) & ((uint32_t)1 << 31))
        return num_primitive_promote_owned(left, right, NUMBER_SUBTRACT);
    return from_bits_i32((unsigned __int128)result);
}

static number_t owned_mul_i32(const number_t *left, const number_t *right)
{
    int64_t a = (int64_t)read_i32(left), b = (int64_t)read_i32(right);
    return from_bits_i64((unsigned __int128)(a * b));
}

static number_t owned_add_u64(const number_t *left, const number_t *right)
{
    uint64_t a = (uint64_t)read_u64(left), b = (uint64_t)read_u64(right);
    uint64_t result = (uint64_t)(a + b);
    if (result < a)
        return num_primitive_promote_owned(left, right, NUMBER_ADD);
    return from_bits_u64((unsigned __int128)result);
}

static number_t owned_sub_u64(const number_t *left, const number_t *right)
{
    uint64_t a = (uint64_t)read_u64(left), b = (uint64_t)read_u64(right);
    uint64_t result = (uint64_t)(a - b);
    if (a < b)
        return num_primitive_promote_owned(left, right, NUMBER_SUBTRACT);
    return from_bits_u64((unsigned __int128)result);
}

static number_t owned_mul_u64(const number_t *left, const number_t *right)
{
    unsigned __int128 a = (unsigned __int128)read_u64(left), b = (unsigned __int128)read_u64(right);
    return from_bits_u128((unsigned __int128)(a * b));
}

static number_t owned_add_i64(const number_t *left, const number_t *right)
{
    uint64_t a = (uint64_t)read_i64(left), b = (uint64_t)read_i64(right);
    uint64_t result = (uint64_t)(a + b);
    if (((a ^ result) & (b ^ result)) & ((uint64_t)1 << 63))
        return num_primitive_promote_owned(left, right, NUMBER_ADD);
    return from_bits_i64((unsigned __int128)result);
}

static number_t owned_sub_i64(const number_t *left, const number_t *right)
{
    uint64_t a = (uint64_t)read_i64(left), b = (uint64_t)read_i64(right);
    uint64_t result = (uint64_t)(a - b);
    if (((a ^ b) & (a ^ result)) & ((uint64_t)1 << 63))
        return num_primitive_promote_owned(left, right, NUMBER_SUBTRACT);
    return from_bits_i64((unsigned __int128)result);
}

static number_t owned_mul_i64(const number_t *left, const number_t *right)
{
    __int128 a = (__int128)read_i64(left), b = (__int128)read_i64(right);
    return from_bits_i128((unsigned __int128)(a * b));
}

static number_t owned_add_u128(const number_t *left, const number_t *right)
{
    unsigned __int128 a = (unsigned __int128)read_u128(left), b = (unsigned __int128)read_u128(right);
    unsigned __int128 result = (unsigned __int128)(a + b);
    if (result < a) {
        number_t output;
        numz_owned_triple(&output, (uint64_t)result, (uint64_t)(result >> 64), 1, false);
        return output;
    }
    return from_bits_u128((unsigned __int128)result);
}

static number_t owned_sub_u128(const number_t *left, const number_t *right)
{
    unsigned __int128 a = (unsigned __int128)read_u128(left), b = (unsigned __int128)read_u128(right);
    unsigned __int128 result = (unsigned __int128)(a - b);
    if (a < b)
        return num_integer_from_u128(b - a, true);
    return from_bits_u128((unsigned __int128)result);
}

#endif

/* Known wide products bypass checked arithmetic and capture their final storage directly. */
#if defined(MARS_NUMBER_PRIMITIVE_NATIVE)
number_t owned_mul_u128_fallback(const number_t *left, const number_t *right)
#else
static number_t owned_mul_u128(const number_t *left, const number_t *right)
#endif
{
    unsigned __int128 a = read_u128(left), b = read_u128(right), result;
    if ((a >> 64) && (b >> 64))
        return numz_product_u128_owned(a, b, false);
    if (__builtin_mul_overflow(a, b, &result))
        return num_primitive_promote_owned(left, right, NUMBER_MULTIPLY);
    return from_bits_u128((unsigned __int128)result);
}

#if !defined(MARS_NUMBER_PRIMITIVE_NATIVE)
static number_t owned_add_i128(const number_t *left, const number_t *right)
{
    unsigned __int128 a = (unsigned __int128)read_i128(left), b = (unsigned __int128)read_i128(right);
    unsigned __int128 result = (unsigned __int128)(a + b);
    if (((a ^ result) & (b ^ result)) & ((unsigned __int128)1 << 127)) {
        if ((__int128)a >= 0)
            return from_bits_u128(result);
        unsigned __int128 magnitude = 0 - result;
        number_t output;
        if (magnitude)
            numz_owned_negative_pair(&output, (uint64_t)magnitude, (uint64_t)(magnitude >> 64));
        else
            numz_owned_triple(&output, 0, 0, 1, true);
        return output;
    }
    return from_bits_i128((unsigned __int128)result);
}

static number_t owned_sub_i128(const number_t *left, const number_t *right)
{
    unsigned __int128 a = (unsigned __int128)read_i128(left), b = (unsigned __int128)read_i128(right);
    unsigned __int128 result = (unsigned __int128)(a - b);
    if (((a ^ b) & (a ^ result)) & ((unsigned __int128)1 << 127)) {
        if ((__int128)a >= 0)
            return from_bits_u128(result);
        unsigned __int128 magnitude = 0 - result;
        number_t output;
        numz_owned_negative_pair(&output, (uint64_t)magnitude, (uint64_t)(magnitude >> 64));
        return output;
    }
    return from_bits_i128((unsigned __int128)result);
}

#endif

static number_t owned_mul_i128(const number_t *left, const number_t *right)
{
    __int128 a = read_i128(left), b = read_i128(right), result;
    unsigned __int128 ma = a < 0 ? 0 - (unsigned __int128)a : (unsigned __int128)a;
    unsigned __int128 mb = b < 0 ? 0 - (unsigned __int128)b : (unsigned __int128)b;
    if ((ma >> 64) && (mb >> 64))
        return numz_product_u128_owned(ma, mb, (a < 0) != (b < 0));
    if (__builtin_mul_overflow(a, b, &result))
        return num_primitive_promote_owned(left, right, NUMBER_MULTIPLY);
    return from_bits_i128((unsigned __int128)result);
}

/* Rows are concrete types; the named fields are operation columns, with no empty type slots. */
const number_backend_t number_primitive_backends[NUMBER_I128 - NUMBER_U16 + 1] = {
    /* NUMBER_U16 */
    {
        .kind = NUMBER_U16,
        .owned_binary = {
            [NUMBER_ADD]      = owned_add_u16,
            [NUMBER_SUBTRACT] = owned_sub_u16,
            [NUMBER_MULTIPLY] = owned_mul_u16,
            [NUMBER_GCD]      = primitive_gcd_owned,
        },
        .exact = true,
        .primitive = true,
        .from_bits = from_bits_u16,
        .native_bits = native_bits_u16,
        .word_count = word_count_u16,
        .word = word_u16,
        .compare = compare_u16,
        .bitwise = {
            [NUMBER_BITWISE_AND] = bit_and_u16,
            [NUMBER_BITWISE_OR]  = bit_or_u16,
            [NUMBER_BITWISE_XOR] = bit_xor_u16,
        },
        .complement = num_primitive_unsigned_complement,
        .shift_left = num_primitive_unsigned_shift_left,
        .shift_right = num_primitive_unsigned_shift_right,
        .with_sign = num_primitive_with_sign,
        .create = create_u16,
        .from_long = num_primitive_from_long,
        .from_string = num_primitive_from_string,
        .clone = primitive_clone,
        .destroy = primitive_destroy,
        .set_long = primitive_set_long,
        .sign = sign_u16,
        .to_text = primitive_to_text,
        .copy = primitive_copy,
        .binary = {
            [NUMBER_ADD]      = add_u16,
            [NUMBER_SUBTRACT] = sub_u16,
            [NUMBER_MULTIPLY] = mul_u16,
            [NUMBER_GCD]      = primitive_gcd,
        },
        .divmod = divmod_u16,
        .integer_root = root_u16,
    },
    /* NUMBER_I16 */
    {
        .kind = NUMBER_I16,
        .primitive_signed = true,
        .primitive_sign_shift = 128 - 16,
        .owned_binary = {
            [NUMBER_ADD]      = owned_add_i16,
            [NUMBER_SUBTRACT] = owned_sub_i16,
            [NUMBER_MULTIPLY] = owned_mul_i16,
            [NUMBER_GCD]      = primitive_gcd_owned,
        },
        .exact = true,
        .primitive = true,
        .from_bits = from_bits_i16,
        .native_bits = native_bits_i16,
        .word_count = word_count_i16,
        .word = word_i16,
        .compare = compare_i16,
        .bitwise = {
            [NUMBER_BITWISE_AND] = bit_and_i16,
            [NUMBER_BITWISE_OR]  = bit_or_i16,
            [NUMBER_BITWISE_XOR] = bit_xor_i16,
        },
        .complement = primitive_complement,
        .shift_left = primitive_shift_left,
        .shift_right = primitive_shift_right,
        .with_sign = num_primitive_with_sign,
        .create = create_i16,
        .from_long = num_primitive_from_long,
        .from_string = num_primitive_from_string,
        .clone = primitive_clone,
        .destroy = primitive_destroy,
        .set_long = primitive_set_long,
        .sign = sign_i16,
        .to_text = primitive_to_text,
        .copy = primitive_copy,
        .binary = {
            [NUMBER_ADD]      = add_i16,
            [NUMBER_SUBTRACT] = sub_i16,
            [NUMBER_MULTIPLY] = mul_i16,
            [NUMBER_GCD]      = primitive_gcd,
        },
        .divmod = divmod_i16,
        .integer_root = root_i16,
    },
    /* NUMBER_U32 */
    {
        .kind = NUMBER_U32,
        .owned_binary = {
            [NUMBER_ADD]      = owned_add_u32,
            [NUMBER_SUBTRACT] = owned_sub_u32,
            [NUMBER_MULTIPLY] = owned_mul_u32,
            [NUMBER_GCD]      = primitive_gcd_owned,
        },
        .exact = true,
        .primitive = true,
        .from_bits = from_bits_u32,
        .native_bits = native_bits_u32,
        .word_count = word_count_u32,
        .word = word_u32,
        .compare = compare_u32,
        .bitwise = {
            [NUMBER_BITWISE_AND] = bit_and_u32,
            [NUMBER_BITWISE_OR]  = bit_or_u32,
            [NUMBER_BITWISE_XOR] = bit_xor_u32,
        },
        .complement = num_primitive_unsigned_complement,
        .shift_left = num_primitive_unsigned_shift_left,
        .shift_right = num_primitive_unsigned_shift_right,
        .with_sign = num_primitive_with_sign,
        .create = create_u32,
        .from_long = num_primitive_from_long,
        .from_string = num_primitive_from_string,
        .clone = primitive_clone,
        .destroy = primitive_destroy,
        .set_long = primitive_set_long,
        .sign = sign_u32,
        .to_text = primitive_to_text,
        .copy = primitive_copy,
        .binary = {
            [NUMBER_ADD]      = add_u32,
            [NUMBER_SUBTRACT] = sub_u32,
            [NUMBER_MULTIPLY] = mul_u32,
            [NUMBER_GCD]      = primitive_gcd,
        },
        .divmod = divmod_u32,
        .integer_root = root_u32,
    },
    /* NUMBER_I32 */
    {
        .kind = NUMBER_I32,
        .primitive_signed = true,
        .primitive_sign_shift = 128 - 32,
        .owned_binary = {
            [NUMBER_ADD]      = owned_add_i32,
            [NUMBER_SUBTRACT] = owned_sub_i32,
            [NUMBER_MULTIPLY] = owned_mul_i32,
            [NUMBER_GCD]      = primitive_gcd_owned,
        },
        .exact = true,
        .primitive = true,
        .from_bits = from_bits_i32,
        .native_bits = native_bits_i32,
        .word_count = word_count_i32,
        .word = word_i32,
        .compare = compare_i32,
        .bitwise = {
            [NUMBER_BITWISE_AND] = bit_and_i32,
            [NUMBER_BITWISE_OR]  = bit_or_i32,
            [NUMBER_BITWISE_XOR] = bit_xor_i32,
        },
        .complement = primitive_complement,
        .shift_left = primitive_shift_left,
        .shift_right = primitive_shift_right,
        .with_sign = num_primitive_with_sign,
        .create = create_i32,
        .from_long = num_primitive_from_long,
        .from_string = num_primitive_from_string,
        .clone = primitive_clone,
        .destroy = primitive_destroy,
        .set_long = primitive_set_long,
        .sign = sign_i32,
        .to_text = primitive_to_text,
        .copy = primitive_copy,
        .binary = {
            [NUMBER_ADD]      = add_i32,
            [NUMBER_SUBTRACT] = sub_i32,
            [NUMBER_MULTIPLY] = mul_i32,
            [NUMBER_GCD]      = primitive_gcd,
        },
        .divmod = divmod_i32,
        .integer_root = root_i32,
    },
    /* NUMBER_U64 */
    {
        .kind = NUMBER_U64,
        .owned_binary = {
            [NUMBER_ADD]      = owned_add_u64,
            [NUMBER_SUBTRACT] = owned_sub_u64,
            [NUMBER_MULTIPLY] = owned_mul_u64,
            [NUMBER_GCD]      = primitive_gcd_owned,
        },
        .exact = true,
        .primitive = true,
        .from_bits = from_bits_u64,
        .native_bits = native_bits_u64,
        .word_count = word_count_u64,
        .word = word_u64,
        .compare = compare_u64,
        .bitwise = {
            [NUMBER_BITWISE_AND] = bit_and_u64,
            [NUMBER_BITWISE_OR]  = bit_or_u64,
            [NUMBER_BITWISE_XOR] = bit_xor_u64,
        },
        .complement = num_primitive_unsigned_complement,
        .shift_left = num_primitive_unsigned_shift_left,
        .shift_right = num_primitive_unsigned_shift_right,
        .with_sign = num_primitive_with_sign,
        .create = create_u64,
        .from_long = num_primitive_from_long,
        .from_string = num_primitive_from_string,
        .clone = primitive_clone,
        .destroy = primitive_destroy,
        .set_long = primitive_set_long,
        .sign = sign_u64,
        .to_text = primitive_to_text,
        .copy = primitive_copy,
        .binary = {
            [NUMBER_ADD]      = add_u64,
            [NUMBER_SUBTRACT] = sub_u64,
            [NUMBER_MULTIPLY] = mul_u64,
            [NUMBER_GCD]      = primitive_gcd,
        },
        .divmod = divmod_u64,
        .integer_root = root_u64,
    },
    /* NUMBER_I64 */
    {
        .kind = NUMBER_I64,
        .primitive_signed = true,
        .primitive_sign_shift = 128 - 64,
        .owned_binary = {
            [NUMBER_ADD]      = owned_add_i64,
            [NUMBER_SUBTRACT] = owned_sub_i64,
            [NUMBER_MULTIPLY] = owned_mul_i64,
            [NUMBER_GCD]      = primitive_gcd_owned,
        },
        .exact = true,
        .primitive = true,
        .from_bits = from_bits_i64,
        .native_bits = native_bits_i64,
        .word_count = word_count_i64,
        .word = word_i64,
        .compare = compare_i64,
        .bitwise = {
            [NUMBER_BITWISE_AND] = bit_and_i64,
            [NUMBER_BITWISE_OR]  = bit_or_i64,
            [NUMBER_BITWISE_XOR] = bit_xor_i64,
        },
        .complement = primitive_complement,
        .shift_left = primitive_shift_left,
        .shift_right = primitive_shift_right,
        .with_sign = num_primitive_with_sign,
        .create = create_i64,
        .from_long = num_primitive_from_long,
        .from_string = num_primitive_from_string,
        .clone = primitive_clone,
        .destroy = primitive_destroy,
        .set_long = primitive_set_long,
        .sign = sign_i64,
        .to_text = primitive_to_text,
        .copy = primitive_copy,
        .binary = {
            [NUMBER_ADD]      = add_i64,
            [NUMBER_SUBTRACT] = sub_i64,
            [NUMBER_MULTIPLY] = mul_i64,
            [NUMBER_GCD]      = primitive_gcd,
        },
        .divmod = divmod_i64,
        .integer_root = root_i64,
    },
    /* NUMBER_U128 */
    {
        .kind = NUMBER_U128,
        .owned_binary = {
            [NUMBER_ADD]      = owned_add_u128,
            [NUMBER_SUBTRACT] = owned_sub_u128,
            [NUMBER_MULTIPLY] = owned_mul_u128,
            [NUMBER_GCD]      = primitive_gcd_owned,
        },
        .exact = true,
        .primitive = true,
        .from_bits = from_bits_u128,
        .native_bits = native_bits_u128,
        .word_count = word_count_u128,
        .word = word_u128,
        .compare = compare_u128,
        .bitwise = {
            [NUMBER_BITWISE_AND] = bit_and_u128,
            [NUMBER_BITWISE_OR]  = bit_or_u128,
            [NUMBER_BITWISE_XOR] = bit_xor_u128,
        },
        .complement = num_primitive_unsigned_complement,
        .shift_left = num_primitive_unsigned_shift_left,
        .shift_right = num_primitive_unsigned_shift_right,
        .with_sign = num_primitive_with_sign,
        .create = create_u128,
        .from_long = num_primitive_from_long,
        .from_string = num_primitive_from_string,
        .clone = primitive_clone,
        .destroy = primitive_destroy,
        .set_long = primitive_set_long,
        .sign = sign_u128,
        .to_text = primitive_to_text,
        .copy = primitive_copy,
        .binary = {
            [NUMBER_ADD]      = add_u128,
            [NUMBER_SUBTRACT] = sub_u128,
            [NUMBER_MULTIPLY] = mul_u128,
            [NUMBER_GCD]      = primitive_gcd,
        },
        .divmod = divmod_u128,
        .integer_root = root_u128,
    },
    /* NUMBER_I128 */
    {
        .kind = NUMBER_I128,
        .primitive_signed = true,
        .primitive_sign_shift = 128 - 128,
        .owned_binary = {
            [NUMBER_ADD]      = owned_add_i128,
            [NUMBER_SUBTRACT] = owned_sub_i128,
            [NUMBER_MULTIPLY] = owned_mul_i128,
            [NUMBER_GCD]      = primitive_gcd_owned,
        },
        .exact = true,
        .primitive = true,
        .from_bits = from_bits_i128,
        .native_bits = native_bits_i128,
        .word_count = word_count_i128,
        .word = word_i128,
        .compare = compare_i128,
        .bitwise = {
            [NUMBER_BITWISE_AND] = bit_and_i128,
            [NUMBER_BITWISE_OR]  = bit_or_i128,
            [NUMBER_BITWISE_XOR] = bit_xor_i128,
        },
        .complement = primitive_complement,
        .shift_left = primitive_shift_left,
        .shift_right = primitive_shift_right,
        .with_sign = num_primitive_with_sign,
        .create = create_i128,
        .from_long = num_primitive_from_long,
        .from_string = num_primitive_from_string,
        .clone = primitive_clone,
        .destroy = primitive_destroy,
        .set_long = primitive_set_long,
        .sign = sign_i128,
        .to_text = primitive_to_text,
        .copy = primitive_copy,
        .binary = {
            [NUMBER_ADD]      = add_i128,
            [NUMBER_SUBTRACT] = sub_i128,
            [NUMBER_MULTIPLY] = mul_i128,
            [NUMBER_GCD]      = primitive_gcd,
        },
        .divmod = divmod_i128,
        .integer_root = root_i128,
    },
};
