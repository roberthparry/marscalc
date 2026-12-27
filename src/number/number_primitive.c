/**
 * @file number_primitive.c
 * @brief Compact concrete-type coercion matrices and owning integer dispatch.
 *
 * Pair tables select native methods without growing chains of type conditions.
 * Overflow promotion has its own indexed table; arbitrary-width methods borrow
 * native values through a declaration-only bridge. Canonical native captures
 * share the existing concrete rows; operation kernels belong to number_primitive_kernels.c.
 * Portable fixed arithmetic entries live beside coercion dispatch so the compiler
 * can specialise their known operation. Native entries retain the same C path for
 * mixed representations, with complete homogeneous validation in their selected backend.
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
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

typedef bool (*binary_t)(const void *, const void *, void *);

/* Arithmetic requires the common representation; magnitude GCD accepts mixed native inputs directly. */
static const bool binary_coercion[NUMBER_INTEGER_OPERATION_COUNT] = {
    [NUMBER_ADD]      = true,
    [NUMBER_SUBTRACT] = true,
    [NUMBER_MULTIPLY] = true,
    [NUMBER_GCD]      = false
};

static binary_t binary_operation(const number_backend_t *backend, number_integer_operation_t operation)
{
    return backend->binary[operation];
}

static const number_kind_t common_kinds[NUMBER_RATIONAL][NUMBER_RATIONAL] = {
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_U16,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_I32,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_U32,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_I32,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_U64,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_U128,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_I32,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_I16,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_I32,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_U32,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_U32,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_U64,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_U128,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_I32,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_I32,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_I32,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_U64,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_U64,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_U64,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_U128,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_I64,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_U128,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_U128,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_U128,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_U128,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_INTEGER,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_I128,
    [NUMBER_INTEGER - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_U16 - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_I16 - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_U32 - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_I32 - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_U64 - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_I64 - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_U128 - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_I128 - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_INTEGER - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_U16 - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_I16 - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_U32 - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_I32 - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_U64 - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_I64 - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_U128 - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_I128 - NUMBER_INTEGER] = NUMBER_RATIONAL,
    [NUMBER_RATIONAL - NUMBER_INTEGER][NUMBER_RATIONAL - NUMBER_INTEGER] = NUMBER_RATIONAL,
};

static const number_kind_t promotions[NUMBER_GCD][NUMBER_I128 - NUMBER_U16 + 1] = {
    [NUMBER_ADD][NUMBER_U16 - NUMBER_U16] = NUMBER_U32,
    [NUMBER_ADD][NUMBER_I16 - NUMBER_U16] = NUMBER_I32,
    [NUMBER_ADD][NUMBER_U32 - NUMBER_U16] = NUMBER_U64,
    [NUMBER_ADD][NUMBER_I32 - NUMBER_U16] = NUMBER_I64,
    [NUMBER_ADD][NUMBER_U64 - NUMBER_U16] = NUMBER_U128,
    [NUMBER_ADD][NUMBER_I64 - NUMBER_U16] = NUMBER_I128,
    [NUMBER_ADD][NUMBER_U128 - NUMBER_U16] = NUMBER_INTEGER,
    [NUMBER_ADD][NUMBER_I128 - NUMBER_U16] = NUMBER_INTEGER,
    [NUMBER_SUBTRACT][NUMBER_U16 - NUMBER_U16] = NUMBER_I32,
    [NUMBER_SUBTRACT][NUMBER_I16 - NUMBER_U16] = NUMBER_I32,
    [NUMBER_SUBTRACT][NUMBER_U32 - NUMBER_U16] = NUMBER_I64,
    [NUMBER_SUBTRACT][NUMBER_I32 - NUMBER_U16] = NUMBER_I64,
    [NUMBER_SUBTRACT][NUMBER_U64 - NUMBER_U16] = NUMBER_I128,
    [NUMBER_SUBTRACT][NUMBER_I64 - NUMBER_U16] = NUMBER_I128,
    [NUMBER_SUBTRACT][NUMBER_U128 - NUMBER_U16] = NUMBER_INTEGER,
    [NUMBER_SUBTRACT][NUMBER_I128 - NUMBER_U16] = NUMBER_INTEGER,
    [NUMBER_MULTIPLY][NUMBER_U16 - NUMBER_U16] = NUMBER_U32,
    [NUMBER_MULTIPLY][NUMBER_I16 - NUMBER_U16] = NUMBER_I32,
    [NUMBER_MULTIPLY][NUMBER_U32 - NUMBER_U16] = NUMBER_U64,
    [NUMBER_MULTIPLY][NUMBER_I32 - NUMBER_U16] = NUMBER_I64,
    [NUMBER_MULTIPLY][NUMBER_U64 - NUMBER_U16] = NUMBER_U128,
    [NUMBER_MULTIPLY][NUMBER_I64 - NUMBER_U16] = NUMBER_I128,
    [NUMBER_MULTIPLY][NUMBER_U128 - NUMBER_U16] = NUMBER_INTEGER,
    [NUMBER_MULTIPLY][NUMBER_I128 - NUMBER_U16] = NUMBER_INTEGER,
};

static number_t cast_primitive(const number_t *value, const number_backend_t *target)
{
    if (num_backend_of(value) == target)
        return *value;
    return target->from_bits(num_backend_of(value)->native_bits(value));
}

/* Native and portable construction share one exact bit-length-to-width policy. */
const number_kind_t number_primitive_widths[129] = {
    [0 ... 16]   = NUMBER_U16,
    [17 ... 32]  = NUMBER_U32,
    [33 ... 64]  = NUMBER_U64,
    [65 ... 128] = NUMBER_U128,
};

/* Select the smallest exact native representation by a direct bit-length table. */
number_kind_t num_primitive_kind(unsigned __int128 magnitude, bool negative)
{
    unsigned __int128 bound = negative && magnitude ? magnitude - 1 : magnitude;
    unsigned bits = (bound >> 64) ? 128u - (unsigned)__builtin_clzll((uint64_t)(bound >> 64)) :
                    bound ? 64u - (unsigned)__builtin_clzll((uint64_t)bound) : 0;
    if (negative && magnitude) {
        if (bits == 128)
            return NUMBER_INTEGER;
        ++bits;
        return (number_kind_t)(number_primitive_widths[bits] + 1);
    }
    return number_primitive_widths[bits];
}

/* Canonical payload masks match the eight concrete constructors, including negative narrow patterns. */
const unsigned __int128 number_primitive_masks[8] = {
    UINT16_MAX, UINT16_MAX, UINT32_MAX, UINT32_MAX, UINT64_MAX, UINT64_MAX,
    (unsigned __int128)-1, (unsigned __int128)-1
};

/* Capture native bits directly after selecting and validating their concrete representation. */
number_t num_primitive_from_bits(number_kind_t kind, unsigned __int128 bits)
{
    const number_backend_t *backend = num_backend_for_kind(kind);
    if (!backend || !backend->primitive)
        return (number_t){0};
    bits &= number_primitive_masks[kind - NUMBER_U16];
    return (number_t){{(uint64_t)bits, (uint64_t)(bits >> 64), (uintptr_t)backend}};
}

/* Capture all native long values without parsing or allocating a numerical payload. */
#if !defined(MARS_NUMBER_PRIMITIVE_NATIVE)
number_t num_primitive_from_long(long value)
{
    unsigned __int128 magnitude = value < 0 ? 0 - (unsigned __int128)value : (unsigned __int128)value;
    number_kind_t kind = num_primitive_kind(magnitude, value < 0);
    return num_primitive_from_bits(kind, (unsigned __int128)value);
}
#endif

/* Parse a native candidate once; only overflow requires the arbitrary-width constructor. */
number_t num_primitive_from_string(const char *text)
{
    if (!text || !*text) {
        errno = EINVAL;
        return (number_t){0};
    }
    const char *digits = text;
    bool negative = false;
    if (*digits == '+' || *digits == '-') {
        negative = *digits == '-';
        ++digits;
    }
    if (!*digits) {
        errno = EINVAL;
        return (number_t){0};
    }
    unsigned __int128 value = 0;
    for (const char *p = digits; *p; ++p) {
        if (*p < '0' || *p > '9') {
            errno = EINVAL;
            return (number_t){0};
        }
        unsigned __int128 next;
        if (__builtin_mul_overflow(value, (unsigned __int128)10, &next) ||
            __builtin_add_overflow(next, (unsigned __int128)(*p - '0'), &value))
            return number_numz_backend.from_string(text);
    }
    number_kind_t kind = num_primitive_kind(value, negative);
    if (kind == NUMBER_INTEGER) {
        const uint64_t words[] = {(uint64_t)value, (uint64_t)(value >> 64)};
        return numz_owned_words(words, 2, negative);
    }
    return num_primitive_from_bits(kind, negative ? 0 - value : value);
}

/* Promote checked native overflow using the operation/type table, never a narrowing or wrapping cast. */
bool num_primitive_promote(const number_t *left, const number_t *right, number_t *result,
                            number_integer_operation_t operation)
{
    number_kind_t kind = promotions[operation][num_backend_of(left)->kind - NUMBER_U16];
    const number_backend_t *target = num_backend_for_kind(kind);
    if (!target->primitive)
        return numz_binary_handles(left, right, result, operation);
    number_t a = cast_primitive(left, target), b = cast_primitive(right, target), output = target->create();
    if (!binary_operation(target, operation)(num_payload(&a), num_payload(&b), num_payload(&output)))
        return false;
    *result = output;
    return true;
}

/* Keep checked overflow materialisation outside the direct-return native kernel's ordinary frame. */
__attribute__((cold, noinline)) number_t num_primitive_promote_owned(const number_t *left, const number_t *right,
                                                                    number_integer_operation_t operation)
{
    number_t result = *left;
    return num_primitive_promote(left, right, &result, operation) ? result : (number_t){0};
}

/* Operations on magnitudes borrow mixed native bits directly; arithmetic uses its existing coercion matrix. */
static const number_backend_t *binary_target(const number_backend_t *a, const number_backend_t *b,
                                              number_integer_operation_t operation)
{
    if (a == b)
        return a;
    if (operation == NUMBER_GCD && (a->kind == NUMBER_RATIONAL || b->kind == NUMBER_RATIONAL))
        return NULL;
    if (!binary_coercion[operation])
        return a->primitive ? b : a;
    return num_backend_for_kind(common_kinds[a->kind - NUMBER_INTEGER][b->kind - NUMBER_INTEGER]);
}

/* Mixed representations require conversion storage; keep that frame out of homogeneous dispatch. */
static __attribute__((noinline)) bool primitive_binary_mixed(const number_t *left, const number_t *right,
                                                            number_t *result, number_integer_operation_t operation)
{
    const number_backend_t *a = num_backend_of(left), *b = num_backend_of(right), *destination = num_backend_of(result);
    const number_backend_t *target = binary_target(a, b, operation);
    if (!target)
        return false;
    if (destination->primitive && !target->primitive && operation == NUMBER_GCD) {
        number_t value = target->owned_binary[operation](left, right);
        if (!num_is_valid(value))
            return false;
        *result = value;
        return true;
    }
    if (!target->primitive || !destination->primitive)
        return numz_binary_handles(left, right, result, operation);
    if (!binary_coercion[operation])
        return binary_operation(target, operation)(num_payload(left), num_payload(right), num_payload(result));
    number_t first = cast_primitive(left, target), second = cast_primitive(right, target);
    return binary_operation(target, operation)(num_payload(&first), num_payload(&second), num_payload(result));
}

/* Validated homogeneous rows share one storage policy; choose it once before the tail dispatch. */
bool num_primitive_binary(const number_t *left, const number_t *right, number_t *result,
                           number_integer_operation_t operation)
{
    const number_backend_t *a = num_backend_of(left), *b = num_backend_of(right), *destination = num_backend_of(result);
    if (!a || !b || !destination || (unsigned)operation >= NUMBER_INTEGER_OPERATION_COUNT)
        return false;
    if (a->kind >= NUMBER_RATIONAL || b->kind >= NUMBER_RATIONAL || destination->kind >= NUMBER_RATIONAL) {
        number_t value = num_primitive_owned(left, right, operation);
        return num_integer_take(result, value);
    }
    if (a == b && (destination == a || (a->primitive && destination->primitive))) {
        binary_t dispatch = binary_operation(a, operation);
        if (a->primitive)
            return dispatch(left, right, result);
        return dispatch((void *)left->storage[0], (void *)right->storage[0], (void *)result->storage[0]);
    }
    return primitive_binary_mixed(left, right, result, operation);
}

/* Mixed coercion owns temporary handles; homogeneous division must not enter that scratch frame. */
static __attribute__((noinline)) bool primitive_divmod_mixed(const number_t *dividend, const number_t *divisor,
                                                           number_t *quotient, number_t *remainder)
{
    const number_backend_t *a = num_backend_of(dividend), *b = num_backend_of(divisor);
    const number_backend_t *q = num_backend_of(quotient), *r = num_backend_of(remainder);
    if (num_live_payload(quotient) == num_live_payload(remainder))
        return false;
    const number_backend_t *target = num_backend_for_kind(common_kinds[a->kind - NUMBER_INTEGER][b->kind - NUMBER_INTEGER]);
    if (!target)
        return false;
    if (!target->primitive || !q->primitive || !r->primitive)
        return numz_divmod_handles(dividend, divisor, quotient, remainder);
    number_t first = cast_primitive(dividend, target), second = cast_primitive(divisor, target);
    return target->divmod(num_live_payload(&first), num_live_payload(&second),
                          num_live_payload(quotient), num_live_payload(remainder));
}

/* Validate handles before reading their tags; concrete rows own numerical domain checks. */
bool num_primitive_divmod_fallback(const number_t *dividend, const number_t *divisor,
                                    number_t *quotient, number_t *remainder)
{
    if (!dividend || !divisor || !quotient || !remainder || quotient == remainder)
        return false;
    const number_backend_t *a = num_backend_of(dividend), *b = num_backend_of(divisor);
    const number_backend_t *q = num_backend_of(quotient), *r = num_backend_of(remainder);
    if (!a || !b || !q || !r)
        return false;
    if (a->kind >= NUMBER_RATIONAL || b->kind >= NUMBER_RATIONAL ||
        q->kind >= NUMBER_RATIONAL || r->kind >= NUMBER_RATIONAL) {
        errno = EDOM;
        return false;
    }
    if (a == b) {
        if (a->primitive && q->primitive && r->primitive)
            return a->divmod(dividend, divisor, quotient, remainder);
        if (a == q && a == r) {
            void *q_payload = (void *)quotient->storage[0], *r_payload = (void *)remainder->storage[0];
            return q_payload != r_payload &&
                   a->divmod((const void *)dividend->storage[0], (const void *)divisor->storage[0],
                              q_payload, r_payload);
        }
    }
    return primitive_divmod_mixed(dividend, divisor, quotient, remainder);
}

#if !defined(MARS_NUMBER_PRIMITIVE_NATIVE)
/* The portable entry retains the same complete validation and concrete dispatch. */
bool num_primitive_divmod(const number_t *dividend, const number_t *divisor,
                           number_t *quotient, number_t *remainder)
{
    return num_primitive_divmod_fallback(dividend, divisor, quotient, remainder);
}
#endif

/* Compare through the same coercion matrix used by arithmetic, with borrowed views for wide combinations. */
int num_primitive_compare(const number_t *left, const number_t *right)
{
    const number_backend_t *a = num_backend_of(left), *b = num_backend_of(right);
    if (!a || !b)
        return 0;
    if (a->kind >= NUMBER_FLOAT || b->kind >= NUMBER_FLOAT) {
        int order = 0;
        num_numeric_compare(*left, *right, &order);
        return order;
    }
    if (a->kind == NUMBER_RATIONAL || b->kind == NUMBER_RATIONAL) {
        int order = 0;
        num_rational_compare(*left, *right, &order);
        return order;
    }
    if (a == b)
        return a->compare(num_payload(left), num_payload(right));
    const number_backend_t *target = num_backend_for_kind(common_kinds[a->kind - NUMBER_INTEGER][b->kind - NUMBER_INTEGER]);
    if (!target)
        return 0;
    if (!target->primitive)
        return numz_compare_handles(left, right);
    number_t first = cast_primitive(left, target), second = cast_primitive(right, target);
    return target->compare(num_payload(&first), num_payload(&second));
}


/* Return native results without constructing a heap owner or re-entering reusable-destination dispatch. */
number_t num_primitive_owned(const number_t *left, const number_t *right, number_integer_operation_t operation)
{
    const number_backend_t *a = num_backend_of(left), *b = num_backend_of(right);
    if (!a || !b || (unsigned)operation >= NUMBER_INTEGER_OPERATION_COUNT)
        return (number_t){0};
    if (operation < NUMBER_GCD && (a->clone == num_display_clone || b->clone == num_display_clone))
        return num_display_binary(left, right, (unsigned)operation);
    if (a->kind >= NUMBER_FLOAT || b->kind >= NUMBER_FLOAT) {
        if (operation == NUMBER_GCD) {
            errno = EDOM;
            return (number_t){0};
        }
        return num_numeric_binary(left, right, (numr_operation_t)operation);
    }
    const number_backend_t *target = binary_target(a, b, operation);
    if (!target)
        return (number_t){0};
    if (a == b || !target->primitive || !binary_coercion[operation])
        return target->owned_binary[operation](left, right);
    number_t first = cast_primitive(left, target), second = cast_primitive(right, target);
    return target->owned_binary[operation](&first, &second);
}

/* Keep native conversion temporaries out of the arbitrary-width dispatch frame. */
static __attribute__((noinline)) number_t primitive_bitwise_owned(const number_t *left, const number_t *right,
                                                                 const number_backend_t *target,
                                                                 number_bitwise_operation_t operation)
{
    const number_backend_t *a = num_backend_of(left), *b = num_backend_of(right);
    number_t result = {{0, 0, (uintptr_t)target}};
    if (a == b) {
        if (!target->bitwise[operation](num_payload(left), num_payload(right), num_payload(&result)))
            num_destroy(&result);
    } else {
        number_t first = cast_primitive(left, target), second = cast_primitive(right, target);
        if (!target->bitwise[operation](num_payload(&first), num_payload(&second), num_payload(&result)))
            num_destroy(&result);
    }
    return result;
}

/* Dispatch owning logical operations directly to the selected owner without copying borrowed handles. */
number_t num_primitive_bitwise(const number_t *left, const number_t *right, number_bitwise_operation_t operation)
{
    const number_backend_t *a = num_backend_of(left), *b = num_backend_of(right);
    if (!a || !b || (unsigned)operation >= NUMBER_BITWISE_COUNT)
        return (number_t){0};
    if (a->kind >= NUMBER_RATIONAL || b->kind >= NUMBER_RATIONAL) {
        errno = EDOM;
        return (number_t){0};
    }
    if (!a->primitive || !b->primitive)
        return a == b ? a->owned_bitwise[operation](left, right) : numz_bitwise_handles(left, right, operation);
    const number_backend_t *target = a == b ? a :
        num_backend_for_kind(common_kinds[a->kind - NUMBER_INTEGER][b->kind - NUMBER_INTEGER]);
    if (!target)
        return (number_t){0};
    if (!target->primitive)
        return a == b ? target->owned_bitwise[operation](left, right) : numz_bitwise_handles(left, right, operation);
    return primitive_bitwise_owned(left, right, target, operation);
}


#ifndef MARS_NUMBER_PRIMITIVE_NATIVE
/* Add through the compatible primitive table without converting either input. */
bool num_add_into(const number_t *left, const number_t *right, number_t *result)
{
    return num_primitive_binary(left, right, result, NUMBER_ADD);
}

/* Subtract through the compatible primitive table without converting either input. */
bool num_sub_into(const number_t *left, const number_t *right, number_t *result)
{
    return num_primitive_binary(left, right, result, NUMBER_SUBTRACT);
}

/* Multiply through the compatible primitive table, retaining backend-specific alias handling. */
bool num_mul_into(const number_t *left, const number_t *right, number_t *result)
{
    return num_primitive_binary(left, right, result, NUMBER_MULTIPLY);
}

/* Compute an exact GCD through the compatible integer primitive table. */
bool num_gcd_into(const number_t *left, const number_t *right, number_t *result)
{
    return num_primitive_binary(left, right, result, NUMBER_GCD);
}
#endif
