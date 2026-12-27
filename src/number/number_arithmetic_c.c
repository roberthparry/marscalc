/**
 * @file number_arithmetic_c.c
 * @brief Portable owning arithmetic, logical and sign entry points with direct concrete dispatch.
 *
 * Homogeneous integer operands use their table's owning column, avoiding a
 * temporary destination and its subsequent copy. Mixed operands retain the
 * existing exact coercion path. This independent C implementation is used
 * when complete x86-64 entry points are not selected.
 */
#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"

/* A non-negative native word always has an allocation-free unsigned representation. */
number_t num_integer_from_u64(uint64_t magnitude)
{
    return num_primitive_from_bits(num_primitive_kind(magnitude, false), magnitude);
}

/* Select the same exact width policy as the native entry and capture only the final owning result. */
number_t num_integer_from_u128(unsigned __int128 magnitude, bool negative)
{
    number_kind_t kind = num_primitive_kind(magnitude, negative);
    if (kind != NUMBER_INTEGER)
        return num_primitive_from_bits(kind, negative ? 0 - magnitude : magnitude);
    number_t result;
    /* Every non-negative native magnitude fits U128; only a negative promotion reaches this owner. */
    numz_owned_negative_pair(&result, (uint64_t)magnitude, (uint64_t)(magnitude >> 64));
    return result;
}

/* Share canonical magnitude construction when a caller already selected the negative sign. */
number_t num_integer_from_negative_u128(unsigned __int128 magnitude)
{
    return num_integer_from_u128(magnitude, true);
}

/* Clone with the source representation while keeping ownership independent. */
number_t num_clone(number_t value)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (num_immortal_handle(&value))
        return value;
    return backend ? backend->clone(value) : (number_t){0};
}

/* Copy the exact magnitude without an intermediate numerical conversion. */
number_t num_abs(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    return backend ? backend->with_sign(number, NUMBER_SIGN_POSITIVE) : (number_t){0};
}

/* Reverse the concrete sign without a separate sign query and second dispatch. */
number_t num_neg(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    return backend ? backend->with_sign(number, NUMBER_SIGN_REVERSE) : (number_t){0};
}

/* Intersect exact infinite bit sequences, retaining each input's sign extension. */
number_t num_bit_and(const number_t a, const number_t b)
{
    return num_primitive_bitwise(&a, &b, NUMBER_BITWISE_AND);
}

/* Unite exact infinite bit sequences without fixed-width truncation. */
number_t num_bit_or(const number_t a, const number_t b)
{
    return num_primitive_bitwise(&a, &b, NUMBER_BITWISE_OR);
}

/* Apply exclusive OR to two unbounded signed integer bit sequences. */
number_t num_bit_xor(const number_t a, const number_t b)
{
    return num_primitive_bitwise(&a, &b, NUMBER_BITWISE_XOR);
}

/* Every registered representation supplies its concrete or explicit fallback complement method. */
number_t number_complement(const number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    return backend ? backend->complement(number) : num_complement_span(number);
}

/* Negative left-shift distances use arithmetic right shift without negating LONG_MIN. */
number_t number_shl_floor(const number_t number, long bits)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (backend)
        return backend->shift_left(number, bits);
    unsigned long distance = bits < 0 ? (unsigned long)(-(bits + 1)) + 1 : (unsigned long)bits;
    return num_shift_span(number, distance, bits >= 0);
}

/* Negative right-shift distances multiply by the corresponding exact power of two. */
number_t number_shr_floor(const number_t number, long bits)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (backend)
        return backend->shift_right(number, bits);
    unsigned long distance = bits < 0 ? (unsigned long)(-(bits + 1)) + 1 : (unsigned long)bits;
    return num_shift_span(number, distance, bits < 0);
}

/* Set one bit with exact signed two's-complement semantics. */
number_t num_set_bit(const number_t number, size_t bit_index)
{
    return numz_change_bit_owned(number, bit_index, true);
}

/* Clear one bit with exact signed two's-complement semantics. */
number_t num_clear_bit(const number_t number, size_t bit_index)
{
    return numz_change_bit_owned(number, bit_index, false);
}

/* Read sign from a borrowed by-value handle through its concrete row. */
int num_sign(const number_t value)
{
    return num_sign_of(&value);
}

/* Return native sums directly, preserving checked promotion and mixed-operand semantics. */
number_t num_add(const number_t left, const number_t right)
{
    const number_backend_t *backend = num_backend_of(&left);
    if (backend && backend == num_backend_of(&right))
        return backend->owned_binary[NUMBER_ADD](&left, &right);
    return num_primitive_owned(&left, &right, NUMBER_ADD);
}

/* Return native differences directly, preserving signed results and exact overflow. */
number_t num_sub(const number_t left, const number_t right)
{
    const number_backend_t *backend = num_backend_of(&left);
    if (backend && backend == num_backend_of(&right))
        return backend->owned_binary[NUMBER_SUBTRACT](&left, &right);
    return num_primitive_owned(&left, &right, NUMBER_SUBTRACT);
}

/* Return native products directly, retaining the existing exact widening policy. */
number_t num_mul(const number_t left, const number_t right)
{
    const number_backend_t *backend = num_backend_of(&left);
    if (backend && backend == num_backend_of(&right))
        return backend->owned_binary[NUMBER_MULTIPLY](&left, &right);
    return num_primitive_owned(&left, &right, NUMBER_MULTIPLY);
}

/* Return exact non-negative GCDs through the same owning concrete column as arithmetic. */
number_t num_gcd(const number_t left, const number_t right)
{
    const number_backend_t *backend = num_backend_of(&left);
    if (backend && backend == num_backend_of(&right))
        return backend->owned_binary[NUMBER_GCD](&left, &right);
    return num_primitive_owned(&left, &right, NUMBER_GCD);
}
