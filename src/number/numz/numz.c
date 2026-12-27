/**
 * @file numz.c
 * @brief Independent signed integer storage and arithmetic with a selected word backend.
 *
 * Fresh integer owners keep digits beside a compact control prefix; the narrow
 * one-KiB allocation-class boundary uses separately owned spans. Reusable
 * destinations initially reserve four words and may grow independently. Arithmetic
 * uses unsigned 128-bit intermediates and an interchangeable word backend. Short
 * operands use dedicated word kernels for arithmetic, propagation and tail copying;
 * this file retains integer ownership, capacity and signed-value dispatch. The common
 * number facade validates handles before passing opaque payloads to this backend.
 * Integer layouts remain in an implementation-only storage header. Caller-owned
 * descriptors borrow stack or arena digits; growth owns only the new digit span.
 * Owning bounded products fill their final independent allocation directly; proved
 * wide primitive products avoid repeating checked arithmetic through promotion.
 * Schoolbook multiplication initialises its first row directly, then accumulates
 * subsequent rows without a separate clearing pass.
 * Multiword division selects a normalised quotient kernel, while exact powers
 * of two use shifts and masks with every supported destination/input alias.
 * GCD uses exact leading-word Euclidean batches and the same private scratch policy;
 * word-sized power-of-two operands reduce through their lowest set bit directly.
 * Bit updates use concrete primitive patterns or one final heap owner; only
 * genuinely widened primitive results construct a temporary magnitude view.
 * Native factorials avoid the large product-tree scratch frame; only multiword
 * factorials enter its separate checked allocation and workspace path.
 */
#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_CONSTANTS_INTERNAL_ACCESS
#include "number_constants.h"
#define MARS_NUMZ_ARENA_INTERNAL_ACCESS
#include "numz_arena.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_ARITHMETIC_INTERNAL_ACCESS
#include "numz_arithmetic.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMZ_BITS_INTERNAL_ACCESS
#include "numz_bits.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_SEQUENCES_INTERNAL_ACCESS
#include "numz_sequences.h"
#define MARS_NUMZ_MODULAR_INTERNAL_ACCESS
#include "numz_modular.h"
#define MARS_NUMZ_PRODUCTS_INTERNAL_ACCESS
#include "numz_products.h"
#define MARS_NUMZ_STORAGE_INTERNAL_ACCESS
#include "numz_storage_internal.h"

#if defined(MARS_NUMZ_TEST_FIXTURES)
#define MARS_NUMZ_TEST_INTERNAL_ACCESS
#include "numz_test.h"
#endif

#if defined(MARS_NUMZ_SHIFT_VALUE_NATIVE)
/* Loader selection keeps CPU feature queries outside every exact alignment operation. */
typedef uint64_t (*shifted_addition_t)(uint64_t *, const uint64_t *, const uint64_t *, size_t, unsigned);

static shifted_addition_t shifted_addition_resolve(void)
{
    __builtin_cpu_init();
    return __builtin_cpu_supports("bmi2") ? numz_add_shifted_words_bmi2 : numz_add_shifted_words_x86_64;
}

/* Both native choices preserve the controlled complete-span and carry contract. */
uint64_t num_integer_add_shifted_words(uint64_t *, const uint64_t *, const uint64_t *, size_t, unsigned)
    __attribute__((ifunc("shifted_addition_resolve")));
#endif

struct _numz_value_t {
    number_arena_t *arena;
    numz_t integer;
};

/* Shared exact descriptors borrow permanent digits; no ordinary owner may mutate or free them. */
static const uint64_t constant_zero_word = UINT64_C(0);
static const numz_value_t constant_zero = {
    .integer = {.words = (uint64_t *)&constant_zero_word, .used = 0, .sign = 0}
};
const number_t NUM_ZERO = {{(uintptr_t)&constant_zero, NUM_CONST_ZERO,
    (uintptr_t)&number_numz_backend}};

static const uint64_t constant_one_word = UINT64_C(1);
static const numz_value_t constant_one = {
    .integer = {.words = (uint64_t *)&constant_one_word, .used = 1, .sign = 1}
};
const number_t NUM_ONE = {{(uintptr_t)&constant_one, NUM_CONST_ONE,
    (uintptr_t)&number_numz_backend}};

static const uint64_t constant_neg_one_word = UINT64_C(1);
static const numz_value_t constant_neg_one = {
    .integer = {.words = (uint64_t *)&constant_neg_one_word, .used = 1, .sign = -1}
};
const number_t NUM_NEG_ONE = {{(uintptr_t)&constant_neg_one, NUM_CONST_NEG_ONE,
    (uintptr_t)&number_numz_backend}};

static const uint64_t constant_two_word = UINT64_C(2);
static const numz_value_t constant_two = {
    .integer = {.words = (uint64_t *)&constant_two_word, .used = 1, .sign = 1}
};
const number_t NUM_TWO = {{(uintptr_t)&constant_two, NUM_CONST_TWO,
    (uintptr_t)&number_numz_backend}};

static const uint64_t constant_ten_word = UINT64_C(10);
static const numz_value_t constant_ten = {
    .integer = {.words = (uint64_t *)&constant_ten_word, .used = 1, .sign = 1}
};
const number_t NUM_TEN = {{(uintptr_t)&constant_ten, NUM_CONST_TEN,
    (uintptr_t)&number_numz_backend}};




/* Exact integer-valued physical definitions share the integer family rather than denominator-one fractions. */
static const uint64_t constant_speed_of_light_words[] = {UINT64_C(0x11de784a)};
static const numz_value_t constant_speed_of_light = {
    .integer = {.words = (uint64_t *)constant_speed_of_light_words, .used = 1, .sign = 1}
};
const number_t NUM_SPEED_OF_LIGHT = {{(uintptr_t)&constant_speed_of_light, NUM_CONST_SPEED_OF_LIGHT,
    (uintptr_t)&number_numz_backend}};

static const uint64_t constant_avogadro_words[] = {UINT64_C(0x17295f145cc60000), UINT64_C(0x7f86)};
static const numz_value_t constant_avogadro = {
    .integer = {.words = (uint64_t *)constant_avogadro_words, .used = 2, .sign = 1}
};
const number_t NUM_AVOGADRO = {{(uintptr_t)&constant_avogadro, NUM_CONST_AVOGADRO,
    (uintptr_t)&number_numz_backend}};

static const uint64_t constant_astronomical_unit_words[] = {UINT64_C(0x22d4ba5a6c)};
static const numz_value_t constant_astronomical_unit = {
    .integer = {.words = (uint64_t *)constant_astronomical_unit_words, .used = 1, .sign = 1}
};
const number_t NUM_ASTRONOMICAL_UNIT = {{(uintptr_t)&constant_astronomical_unit, NUM_CONST_ASTRONOMICAL_UNIT,
    (uintptr_t)&number_numz_backend}};

static const uint64_t constant_julian_year_words[] = {UINT64_C(0x1e187e0)};
static const numz_value_t constant_julian_year = {
    .integer = {.words = (uint64_t *)constant_julian_year_words, .used = 1, .sign = 1}
};
const number_t NUM_JULIAN_YEAR = {{(uintptr_t)&constant_julian_year, NUM_CONST_JULIAN_YEAR,
    (uintptr_t)&number_numz_backend}};

/* Lend stack descriptors to read-only arithmetic while retaining independent result ownership. */
number_t num_integer_apply_views(const number_integer_view_t views[4],
                                  number_integer_views_fn operation, bool option)
{
    if (!views || !operation) {
        errno = EINVAL;
        return (number_t){0};
    }
    numz_value_t storage[4] = {0};
    number_t values[4];
    for (size_t i = 0; i < 4; ++i) {
        const number_integer_view_t *view = views + i;
        if (view->count && !view->words) {
            errno = EINVAL;
            return (number_t){0};
        }
        unsigned __int128 magnitude = view->count && view->count <= 2 ? view->words[0] : 0;
        if (view->count == 2)
            magnitude |= (unsigned __int128)view->words[1] << 64;
        if (view->count <= 2 && (!view->negative || magnitude <= (unsigned __int128)1 << 127)) {
            values[i] = num_integer_from_u128(magnitude, view->negative);
        } else {
            storage[i].integer = (numz_t){.words = (uint64_t *)view->words, .used = view->count,
                                          .capacity = view->count, .sign = view->negative ? -1 : 1};
            values[i] = (number_t){{(uintptr_t)(storage + i), 0, (uintptr_t)&number_numz_backend}};
        }
    }
    return operation(values, views, option);
}

/* Byte bounds leave three bits for ownership and sign without enlarging the descriptor or moving native fields. */
_Static_assert((SIZE_MAX >> 3) >= SIZE_MAX / sizeof(uint64_t), "capacity fits beside digit ownership and sign");
_Static_assert(sizeof(size_t) != 8 || sizeof(numz_value_t) == 32, "compact 64-bit owner has aligned digit storage");
_Static_assert(_Alignof(numz_value_t) <= 8, "dedicated control storage preserves the owning prefix alignment");
_Static_assert(sizeof(size_t) != 8 || (offsetof(numz_value_t, integer.words) == 8 &&
               offsetof(numz_value_t, integer.used) == 16 && sizeof(numz_t) == 24),
               "native integer arithmetic owner offsets and packed final metadata word");
#if defined(MARS_NUMZ_SHIFT_VALUE_NATIVE) || defined(MARS_NUMZ_BITS_VALUE_NATIVE)
_Static_assert(sizeof(numz_value_t) == 32 && EOVERFLOW == 75 && EDOM == 33,
               "native owning callbacks use the 32-byte owner and Linux overflow status");
_Static_assert(NUMBER_BITWISE_AND == 0 && NUMBER_BITWISE_OR == 1 && NUMBER_BITWISE_XOR == 2 &&
               NUMBER_BITWISE_COUNT == 3, "native owning logical methods index the existing three operation columns");
_Static_assert(offsetof(number_backend_t, primitive) == 37 &&
               offsetof(number_backend_t, primitive_signed) == 38 &&
               offsetof(number_backend_t, primitive_sign_shift) == 39,
               "native bounded logical dispatch shares the concrete type metadata");
_Static_assert(offsetof(number_backend_t, clone) == 160,
               "native unchanged heap updates use the concrete owning clone column");
_Static_assert(NUMBER_SIGN_NEGATIVE == -1 && NUMBER_SIGN_REVERSE == 0 && NUMBER_SIGN_POSITIVE == 1,
               "native owning signed copies share the declared sign actions");
_Static_assert(sizeof(number_integer_view_t) == 40 && offsetof(number_integer_view_t, words) == 0 &&
               offsetof(number_integer_view_t, count) == 8 && offsetof(number_integer_view_t, negative) == 16,
               "native integer views share the declaration-only borrowed span layout");
#endif

typedef struct _numz_borrow_t {
    numz_value_t value;
    uint64_t words[2];
} numz_borrow_t;

static inline uint64_t *owned_words(numz_value_t *value) {
    return (uint64_t *)(value + 1);
}

/* Only the concrete integer row calls these payload accessors; generic entry points validate its handles first. */
static inline numz_value_t *integer_payload(const number_t *value) {
    return (numz_value_t *)value->storage[0];
}

static numz_value_t *value_new_with_arena(number_arena_t *arena);
static bool value_copy(numz_value_t *result, const numz_value_t *value);
static bool copy_reserved_value(numz_value_t *result, const numz_value_t *value, size_t count);
static bool value_add(const numz_value_t *left, const numz_value_t *right, numz_value_t *result);
static bool value_sub(const numz_value_t *left, const numz_value_t *right, numz_value_t *result);
static bool value_mul(const numz_value_t *left, const numz_value_t *right, numz_value_t *result);
static number_t shift_magnitude(const numz_t *input, unsigned long distance, bool left);

/* Only unseparated adjacent digits prove the allocation's usable size; grown controls retain ordinary release. */
static void release_control(numz_value_t *value)
{
    if (!value->arena && !value->integer.owns_words && value->integer.words == owned_words(value) &&
        value->integer.capacity <= (NUMZ_ADJACENT_CACHE_LIMIT - sizeof(*value)) / sizeof(uint64_t))
        numz_adjacent_release(value, sizeof(*value) + value->integer.capacity * sizeof(uint64_t));
    else
        numz_control_release(value);
}

/* Scoped construction needs an addressable handle; ordinary constructors need neither its frame nor its copies. */
static __attribute__((cold, noinline)) numz_value_t *register_scoped_value(numz_value_t *value)
{
    if (num_scope_register(num_wrap(value, &number_numz_backend)))
        return value;
    if (value->integer.owns_words)
        free(value->integer.words);
    if (value->arena)
        num_arena_free(value->arena);
    release_control(value);
    return NULL;
}

static bool reserve(numz_t *value, size_t count)
{
    return count <= value->capacity || numz_reserve(value, count);
}

/* Retry with unchanged operands after rare growth, keeping allocator state out of the ordinary path. */
static __attribute__((cold, noinline)) bool grow_and_combine(numz_value_t *output, const numz_value_t *left,
                                                           const numz_value_t *right, size_t count, bool subtract)
{
    if (!numz_reserve(&output->integer, count))
        return false;
    return subtract ? value_sub(left, right, output) : value_add(left, right, output);
}

static __attribute__((cold, noinline)) bool grow_and_multiply(numz_value_t *output, const numz_value_t *left,
                                                            const numz_value_t *right, size_t count)
{
    if (!numz_reserve(&output->integer, count))
        return false;
    return value_mul(left, right, output);
}

/* Establish full capacity after an insufficient low-part proof, then finish copying without a retry. */
static __attribute__((cold, noinline)) bool grow_and_copy(numz_value_t *output, const numz_value_t *input, size_t count)
{
    if (!numz_reserve(&output->integer, count))
        return false;
    return copy_reserved_value(output, input, count);
}

/* Construct an owning zero with four adjacent reserved words. */
static numz_value_t *value_new(void)
{
    return value_new_with_arena(NULL);
}

/* Checked callers share adjacent construction without repeating capacity admission. */
static numz_value_t *value_new_adjacent_sized(size_t capacity, size_t count, int sign)
{
    numz_value_t *value = numz_adjacent_allocate(sizeof(*value) + capacity * sizeof(uint64_t));
    if (!value)
        return NULL;
    value->arena = NULL;
    value->integer = (numz_t){.words = owned_words(value), .used = sign ? count : 0,
                             .capacity = capacity, .sign = count ? sign : 0};
    return num_scope_current ? register_scoped_value(value) : value;
}

/* Digit storage follows a compact owner prefix; no fixed-size array is extended beyond its C bounds. */
static numz_value_t *value_new_sized_signed(size_t count, int sign)
{
    size_t capacity = count > 2 ? count : 2;
    if (capacity > (SIZE_MAX - sizeof(numz_value_t)) / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return NULL;
    }
    /* A one-KiB digit allocation can remain in the small allocation classes when its
     * control prefix would cross their boundary. Other capacities retain one allocation. */
    const size_t small_bytes = 1024 + sizeof(size_t);
    if (sizeof(size_t) == 8 && capacity <= small_bytes / sizeof(uint64_t) &&
        capacity > (small_bytes - sizeof(numz_value_t)) / sizeof(uint64_t)) {
        numz_value_t *value = numz_value_new_split((unsigned)capacity);
        if (!value)
            return NULL;
        value->integer.used = sign ? count : 0;
        value->integer.sign = count ? sign : 0;
        return num_scope_current ? register_scoped_value(value) : value;
    }
    return value_new_adjacent_sized(capacity, count, sign);
}

/* Digits retain independent ownership; only one empty control may be reused after its previous digits are released. */
numz_value_t *numz_value_new_split(unsigned capacity)
{
    size_t bytes;
    if (capacity < 2 || __builtin_mul_overflow((size_t)capacity, sizeof(uint64_t), &bytes)) {
        errno = capacity < 2 ? EINVAL : EOVERFLOW;
        return NULL;
    }
    numz_value_t *value = numz_control_idle;
    if ((uintptr_t)value > 1)
        numz_control_idle = NULL;
    else
        value = numz_control_allocate(sizeof(*value));
    if (!value)
        return NULL;
    uint64_t *words = malloc(bytes);
    if (!words) {
        numz_control_release(value);
        errno = ENOMEM;
        return NULL;
    }
    value->arena = NULL;
    value->integer.words = words;
    value->integer.used = 0;
    value->integer.capacity = capacity;
    value->integer.owns_words = true;
    value->integer.sign = 0;
    return value;
}

/* Arithmetic reserves an initially empty magnitude; signed-copy construction knows its final span already. */
static numz_value_t *value_new_sized(size_t count)
{
    return value_new_sized_signed(count, 0);
}

/* Retain an optional shared scratch arena while allocating independent value storage. */
static numz_value_t *value_new_with_arena(number_arena_t *arena)
{
    numz_value_t *value = num_owned_allocate(sizeof(*value) + 4 * sizeof(uint64_t));
    if (!value)
        return NULL;
    memset(value, 0, sizeof(*value) + 4 * sizeof(uint64_t));
    if (!numz_arena_retain(arena)) {
        numz_control_release(value);
        return NULL;
    }
    value->integer.words = owned_words(value);
    value->integer.capacity = 4;
    value->arena = arena;
    return num_scope_current ? register_scoped_value(value) : value;
}

/* Release the integer and its owning value. */
static __attribute__((noinline)) void value_free(numz_value_t *value)
{
    if (!value)
        return;
    if (num_scope_current)
        num_scope_forget(value);
    if (value->integer.owns_words)
        free(value->integer.words);
    if (value->arena)
        num_arena_free(value->arena);
    release_control(value);
}

/* Inspect persistent capacity independently of any associated scratch arena. */
static size_t value_capacity_words(const numz_value_t *value)
{
    return value ? value->integer.capacity : 0;
}

/* Import exact binary magnitude words without decimal parsing. */
static bool value_set_words(numz_value_t *value, const uint64_t *words, size_t count, bool negative)
{
    if (!value || (!words && count))
        return false;
    while (count && !words[count - 1])
        --count;
    numz_t *integer = &value->integer;
    if (!reserve(integer, count))
        return false;
    if (count)
        memcpy(integer->words, words, count * sizeof(*words));
    integer->used = count;
    integer->sign = count ? (negative ? -1 : 1) : 0;
    return true;
}

/* Keep short exact copies local; larger spans retain the selected word backend's copy policy. */
static bool copy_words(uint64_t *destination, const uint64_t *source, size_t count)
{
    if (count <= 3) {
        if (count >= 2)
            memcpy(destination, source, 2 * sizeof(*source));
        else if (count)
            destination[0] = source[0];
        if (count == 3)
            destination[2] = source[2];
    } else if (count <= 8) {
        /* These fixed-width copies remain within the owning call: no backend
         * dispatch is needed, and odd tails never overwrite vector stores. */
        memcpy(destination, source, 4 * sizeof(*source));
        if (count >= 6)
            memcpy(destination + 4, source + 4, 2 * sizeof(*source));
        if (count == 8)
            memcpy(destination + 6, source + 6, 2 * sizeof(*source));
        else if (count & 1)
            destination[count - 1] = source[count - 1];
    } else {
        return numz_words_copy(destination, source, count);
    }
    return true;
}

/* Share publication and exact-span copying between the hot proof and complete capacity fallback. */
static bool copy_reserved_value(numz_value_t *result, const numz_value_t *value, size_t count)
{
    int sign = value->integer.sign;
    result->integer.used = count;
    result->integer.sign = sign;
    return copy_words(result->integer.words, value->integer.words, count);
}

/* Duplicate a value using a sufficient low-part capacity proof and a complete rare fallback. */
static bool value_copy(numz_value_t *result, const numz_value_t *value)
{
    if (result == value)
        return true;
    size_t count = value->integer.used;
    if ((uint32_t)result->integer.capacity < count)
        return grow_and_copy(result, value, count);
    return copy_reserved_value(result, value, count);
}

/* Report the normalised magnitude size. */
static size_t value_word_count(const numz_value_t *value)
{
    return value ? value->integer.used : 0;
}

/* Read a magnitude word through the opaque interface. */
static uint64_t value_word(const numz_value_t *value, size_t index)
{
    return value && index < value->integer.used ? value->integer.words[index] : 0;
}

static int compare_magnitude(const numz_t *left, const numz_t *right)
{
    if (left->used != right->used)
        return left->used > right->used ? 1 : -1;
    for (size_t i = left->used; i; --i) {
        if (left->words[i - 1] != right->words[i - 1])
            return left->words[i - 1] > right->words[i - 1] ? 1 : -1;
    }
    return 0;
}

static bool add_one_word(numz_value_t *output, const numz_value_t *left, const numz_value_t *right, bool subtract)
{
    uint64_t a = left->integer.used ? left->integer.words[0] : 0;
    uint64_t b = right->integer.used ? right->integer.words[0] : 0;
    int left_sign = left->integer.sign;
    int right_sign = subtract ? -right->integer.sign : right->integer.sign;
    __uint128_t magnitude;
    int sign;
    if (left_sign == right_sign) {
        magnitude = (__uint128_t)a + b;
        sign = left_sign;
    } else if (a >= b) {
        magnitude = a - b;
        sign = left_sign;
    } else {
        magnitude = b - a;
        sign = right_sign;
    }
    uint64_t low = (uint64_t)magnitude;
    uint64_t high = (uint64_t)(magnitude >> 64);
    output->integer.words[0] = low;
    output->integer.words[1] = high;
    output->integer.used = high ? 2 : low ? 1 : 0;
    output->integer.sign = output->integer.used ? sign : 0;
    return true;
}

/* Complete portable combination also handles rare growth before the native bounded path retries. */
bool numz_add_pair_values_fallback(void *destination, const void *first, const void *second, int right_sign)
{
    numz_value_t *output = destination;
    const numz_value_t *left = first, *right = second;
    int left_sign = left->integer.sign;
    if (left_sign == right_sign && output->integer.capacity < 3)
        return grow_and_combine(output, left, right, 3, right_sign != right->integer.sign);
    __uint128_t a = left->integer.used == 2
                       ? ((__uint128_t)left->integer.words[1] << 64) | left->integer.words[0]
                       : left->integer.used ? left->integer.words[0] : 0;
    __uint128_t b = right->integer.used == 2
                       ? ((__uint128_t)right->integer.words[1] << 64) | right->integer.words[0]
                       : right->integer.used ? right->integer.words[0] : 0;
    __uint128_t magnitude;
    int sign;
    if (left_sign == right_sign) {
        magnitude = a + b;
        /* Publish the carry case immediately: no materialised boolean or
         * later join is needed on the ordinary two-word result path. */
        if (magnitude < a) {
            output->integer.words[0] = (uint64_t)magnitude;
            output->integer.words[1] = (uint64_t)(magnitude >> 64);
            output->integer.words[2] = 1;
            output->integer.used = 3;
            output->integer.sign = left_sign;
            return true;
        }
        sign = left_sign;
    } else if (a >= b) {
        magnitude = a - b;
        sign = left_sign;
    } else {
        magnitude = b - a;
        sign = right_sign;
    }
    uint64_t low = (uint64_t)magnitude;
    uint64_t high = (uint64_t)(magnitude >> 64);
    output->integer.words[0] = low;
    output->integer.words[1] = high;
    output->integer.used = high ? 2 : low ? 1 : 0;
    output->integer.sign = output->integer.used ? sign : 0;
    return true;
}

/* Retain checked growth and the portable signed policy for two three-word inputs. */
bool numz_add_triple_values_fallback(void *destination, const void *first, const void *second, int right_sign)
{
    numz_value_t *output = destination;
    const numz_value_t *left = first, *right = second;
    int left_sign = left->integer.sign;
    size_t capacity = 3 + (left_sign == right_sign);
    if (output->integer.capacity < capacity)
        return grow_and_combine(output, left, right, capacity, right_sign != right->integer.sign);
    __uint128_t a = ((__uint128_t)left->integer.words[1] << 64) | left->integer.words[0];
    __uint128_t b = ((__uint128_t)right->integer.words[1] << 64) | right->integer.words[0];
    uint64_t ah = left->integer.words[2];
    uint64_t bh = right->integer.words[2];
    __uint128_t low;
    __uint128_t high;
    int sign;
    if (left_sign == right_sign) {
        low = a + b;
        high = (__uint128_t)ah + bh + (low < a);
        sign = left_sign;
    } else if (ah > bh || (ah == bh && a >= b)) {
        low = a - b;
        high = ah - bh - (a < b);
        sign = left_sign;
    } else {
        low = b - a;
        high = bh - ah - (b < a);
        sign = right_sign;
    }
    uint64_t w0 = (uint64_t)low;
    uint64_t w1 = (uint64_t)(low >> 64);
    uint64_t w2 = (uint64_t)high;
    uint64_t w3 = (uint64_t)(high >> 64);
    size_t used = w3 ? 4 : w2 ? 3 : w1 ? 2 : w0 ? 1 : 0;
    numz_t *result = &output->integer;
    result->words[0] = w0;
    result->words[1] = w1;
    if (used >= 3)
        result->words[2] = w2;
    if (w3)
        result->words[3] = w3;
    result->used = used;
    result->sign = used ? sign : 0;
    return true;
}


static bool add_short_to_large(numz_value_t *output, const numz_value_t *large, const numz_value_t *small)
{
    int sign = large->integer.sign;
    return numz_combine_short_values(output, large, small, sign, sign == small->integer.sign, small->integer.used);
}

/* Ordered magnitudes are shared by both subtraction operand orders. Their result
 * sign and operation are already known; no virtual negated value is constructed. */

/* Keep allocator arguments and retries out of the warmed magnitude path. */
static __attribute__((cold, noinline)) bool grow_and_combine_short(numz_value_t *output, const numz_value_t *large,
                                                                 const numz_value_t *small, size_t capacity,
                                                                 int sign, bool add)
{
    if (!numz_reserve(&output->integer, capacity))
        return false;
    return numz_combine_short_values(output, large, small, sign, add, small->integer.used);
}

static __attribute__((noinline)) bool copy_with_sign(numz_value_t *output, const numz_value_t *input, int sign)
{
    if (!value_copy(output, input))
        return false;
    output->integer.sign = sign;
    return true;
}

/* Retain capacity growth and exact zero-input copying for selected unequal magnitudes. */
bool numz_combine_short_values_fallback(void *destination, const void *first, const void *second,
                                       int sign, bool add, size_t small_count)
{
    numz_value_t *output = destination;
    const numz_value_t *large = first, *small = second;
    size_t count = large->integer.used;
    if (!small_count)
        return copy_with_sign(output, large, sign);
    if (output->integer.capacity < count + add)
        return grow_and_combine_short(output, large, small, count + add, sign, add);
    output->integer.sign = sign;
    output->integer.used = add ? numz_words_add_short(output->integer.words, large->integer.words,
                                                      small->integer.words, count, small_count)
                               : numz_words_sub_short(output->integer.words, large->integer.words,
                                                      small->integer.words, count, small_count);
    return true;
}

static bool subtract_short_to_large(numz_value_t *output, const numz_value_t *left,
                                     const numz_value_t *right, bool left_large)
{
    /* Count dispatch proves the ordering; only signed arithmetic remains. */
    int left_sign = left->integer.sign;
    int right_sign = right->integer.sign;
    return left_large ? numz_combine_short_values(output, left, right, left_sign, left_sign != right_sign,
                                                 right->integer.used)
                      : numz_combine_short_values(output, right, left, -right_sign, left_sign != right_sign,
                                                 left->integer.used);
}

/* Keep complete capacity checks and original-order retries shared with portable sums. */
bool numz_add_equal_signs_values_fallback(void *destination, const void *first, const void *second, int sign)
{
    numz_value_t *output = destination;
    const numz_value_t *a = first, *b = second;
    numz_t *result = &output->integer;
    const numz_t *left = &a->integer;
    const numz_t *right = &b->integer;
    size_t left_count = left->used;
    size_t right_count = right->used;
    size_t count = left_count > right_count ? left_count : right_count;
    if (count == (size_t)-1)
        return false;
    if (result->capacity < count + 1)
        return grow_and_combine(output, a, b, count + 1, sign != b->integer.sign);
    if (a == b) {
        result->sign = left_count ? sign : 0;
        result->used = numz_words_double_magnitude(result->words, left->words, left_count);
        return true;
    }
    if (left_count < right_count) {
        const numz_t *swap = left;
        left = right;
        right = swap;
        size_t size_swap = left_count;
        left_count = right_count;
        right_count = size_swap;
    }
    result->sign = count ? sign : 0;
    result->used = numz_words_add_magnitude(result->words, left->words, right->words, left_count, right_count);
    return true;
}

/* Retain comparison, cancellation and transactional growth when native capacity is unproved. */
bool numz_add_different_signs_values_fallback(void *destination, const void *first, const void *second, int right_sign)
{
    numz_value_t *output = destination;
    const numz_value_t *a = first, *b = second;
    numz_t *result = &output->integer;
    const numz_t *left = &a->integer;
    const numz_t *right = &b->integer;
    int order = compare_magnitude(left, right);
    if (!order) {
        result->used = 0;
        result->sign = 0;
        return true;
    }
    const numz_t *large = order > 0 ? left : right;
    const numz_t *small = order > 0 ? right : left;
    int sign = order > 0 ? left->sign : right_sign;
    size_t count = large->used;
    size_t small_count = small->used;
    if (result->capacity < count)
        return grow_and_combine(output, a, b, count, right_sign != b->integer.sign);
    result->sign = sign;
    result->used = numz_words_sub_magnitude(result->words, large->words, small->words, count, small_count);
    return true;
}

/* An effective right sign expresses addition and subtraction without a negated
 * temporary. Separate magnitude paths keep unrelated live state out of each call. */
static bool add_signed(numz_value_t *output, const numz_value_t *left, const numz_value_t *right, int right_sign)
{
    return left->integer.sign == right_sign ? numz_add_equal_signs_values(output, left, right, right_sign)
                                            : numz_add_different_signs_values(output, left, right, right_sign);
}

/* Add magnitudes or subtract them according to their signs. */
static bool value_add(const numz_value_t *left, const numz_value_t *right, numz_value_t *result)
{
    size_t right_count = right->integer.used;
    if (right_count <= 2) {
        size_t left_count = left->integer.used;
        if (left_count <= 2) {
            /* Both counts are bounded by two; their union selects the pair with one test. */
            if ((left_count | right_count) <= 1)
                return add_one_word(result, left, right, false);
            return numz_add_pair_values(result, left, right, right->integer.sign);
        }
        return add_short_to_large(result, left, right);
    }
    if (left->integer.used <= 2)
        return add_short_to_large(result, right, left);
    if (left->integer.used == 3 && right_count == 3)
        return numz_add_triple_values(result, left, right, right->integer.sign);
    if (right_count == 3)
        return add_short_to_large(result, left, right);
    if (left->integer.used == 3)
        return add_short_to_large(result, right, left);
    return add_signed(result, left, right, right->integer.sign);
}

/* Subtract without constructing or allocating a negated operand. */
static bool value_sub(const numz_value_t *left, const numz_value_t *right, numz_value_t *result)
{
    /* The identical integer object cancels at every width, including zero;
     * neither digit reads nor writes are needed, and either output alias is safe. */
    if (left == right) {
        result->integer.used = 0;
        result->integer.sign = 0;
        return true;
    }
    size_t right_count = right->integer.used;
    if (right_count <= 2) {
        size_t left_count = left->integer.used;
        if (left_count <= 2) {
            if ((left_count | right_count) <= 1)
                return add_one_word(result, left, right, true);
            return numz_add_pair_values(result, left, right, -right->integer.sign);
        }
        return subtract_short_to_large(result, left, right, true);
    }
    if (left->integer.used <= 2)
        return subtract_short_to_large(result, left, right, false);
    if (right_count == 3) {
        if (left->integer.used == 3)
            return numz_add_triple_values(result, left, right, -right->integer.sign);
        return subtract_short_to_large(result, left, right, true);
    }
    if (left->integer.used == 3)
        return subtract_short_to_large(result, left, right, false);
    return add_signed(result, left, right, -right->integer.sign);
}

/* Combine the established signs without changing either non-zero operand. */
static int product_sign(int left, int right)
{
    return left * right;
}

/* Retain checked growth and the portable policy for products with a two-word larger input. */
bool numz_multiply_pair_values_fallback(const void *left_value, const void *right_value, void *result)
{
    const numz_value_t *left = left_value, *right = right_value;
    numz_value_t *output = result;
    const numz_t *large = &left->integer;
    const numz_t *small = &right->integer;
    size_t small_count = small->used;
    if (output->integer.capacity < 2 + small_count)
        return grow_and_multiply(output, left, right, 2 + small_count);
    int sign = product_sign(left->integer.sign, right->integer.sign);
    if (small_count == 2) {
        output->integer.sign = sign;
        output->integer.used = 4;
        if (!numz_words_mul_pair(output->integer.words, large->words, small->words))
            --output->integer.used;
        return true;
    }
    uint64_t a0 = large->words[0];
    uint64_t a1 = large->words[1];
    uint64_t b0 = small->words[0];
    __uint128_t first = (__uint128_t)a0 * b0;
    __uint128_t second = (__uint128_t)a1 * b0 + (first >> 64);
    uint64_t w0 = (uint64_t)first;
    uint64_t w1 = (uint64_t)second;
    uint64_t w2 = (uint64_t)(second >> 64);
    size_t used = w2 ? 3 : 2;
    uint64_t *words = output->integer.words;
    words[0] = w0;
    words[1] = w1;
    words[2] = w2;
    output->integer.used = used;
    output->integer.sign = sign;
    return true;
}

/* Unit magnitudes need only a copy; capture the sign choice before an aliased copy can replace it. */
static __attribute__((noinline)) bool multiply_by_unit(numz_value_t *output, const numz_value_t *large,
                                                     const numz_value_t *unit)
{
    if (unit->integer.sign > 0)
        return value_copy(output, large);
    if (!value_copy(output, large))
        return false;
    output->integer.sign = -output->integer.sign;
    return true;
}

static __attribute__((noinline)) bool multiply_by_word(numz_value_t *output, const numz_value_t *large,
                                                       const numz_value_t *small)
{
    uint64_t multiplier = small->integer.words[0];
    if (multiplier == 1)
        return multiply_by_unit(output, large, small);
    size_t count = large->integer.used;
    if (output->integer.capacity < count + 1)
        return grow_and_multiply(output, large, small, count + 1);
    int sign = product_sign(large->integer.sign, small->integer.sign);
    output->integer.sign = sign;
    output->integer.used = count + 1;
    if (!numz_words_mul_word(output->integer.words, large->integer.words, count, multiplier))
        --output->integer.used;
    return true;
}

static bool multiply_by_two_words(numz_value_t *output, const numz_value_t *large, const numz_value_t *small)
{
    size_t count = large->integer.used;
    if (output->integer.capacity < count + 2)
        return grow_and_multiply(output, large, small, count + 2);
    int sign = product_sign(large->integer.sign, small->integer.sign);
    output->integer.sign = sign;
    return numz_words_mul_two(output->integer.words, large->integer.words, count,
                              small->integer.words, &output->integer.used);
}

static __attribute__((noinline)) bool multiply_by_three_words(numz_value_t *output, const numz_value_t *large,
                                                              const numz_value_t *small)
{
    size_t count = large->integer.used;
    if (output->integer.capacity < count + 3)
        return grow_and_multiply(output, large, small, count + 3);
    int sign = product_sign(large->integer.sign, small->integer.sign);
    output->integer.sign = sign;
    output->integer.used = count + 3;
    uint64_t high = numz_words_mul_three(output->integer.words, large->integer.words, count, small->integer.words);
    if (!high)
        --output->integer.used;
    return true;
}

static __attribute__((noinline)) bool multiply_four_words(numz_value_t *output, const numz_value_t *left,
                                                         const numz_value_t *right)
{
    if (output->integer.capacity < 8)
        return grow_and_multiply(output, left, right, 8);
    output->integer.sign = product_sign(left->integer.sign, right->integer.sign);
    output->integer.used = 8;
    if (!numz_words_mul_four(output->integer.words, left->integer.words, right->integer.words))
        --output->integer.used;
    return true;
}

/* A disjoint base product needs neither recursive workspace nor an aliased-product suffix. */
static bool multiply_disjoint_base(numz_value_t *output, const numz_value_t *left, const numz_value_t *right)
{
    size_t n = left->integer.used;
    size_t m = right->integer.used;
    if (n > SIZE_MAX / sizeof(uint64_t) - m)
        return false;
    if (output->integer.capacity < n + m)
        return grow_and_multiply(output, left, right, n + m);
    output->integer.sign = product_sign(left->integer.sign, right->integer.sign);
    output->integer.used = n + m;
    if (!numz_words_mul(output->integer.words, left->integer.words, n, right->integer.words, m))
        --output->integer.used;
    return true;
}

/* Arena-backed products preserve at most one overwritten input, then write
 * directly to persistent result storage. Recursive work uses the same scope. */
static __attribute__((noinline)) bool multiply_arena(numz_value_t *output, const numz_value_t *left,
                                                    const numz_value_t *right, size_t n, size_t m,
                                                    size_t workspace_words)
{
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    size_t saved_count = output == left ? n : output == right ? m : 0;
    if (n > limit - m || workspace_words > limit || saved_count > limit - workspace_words)
        return false;
    size_t count = n + m;
    int sign = product_sign(left->integer.sign, right->integer.sign);
    if (!reserve(&output->integer, count))
        return false;
    numz_arena_scope_t scope = {0};
    if (!numz_arena_acquire(output->arena, saved_count + workspace_words, &scope))
        return false;
    const uint64_t *left_words = left->integer.words;
    const uint64_t *right_words = right->integer.words;
    if (saved_count) {
        numz_words_copy(scope.words, output->integer.words, saved_count);
        if (output == left)
            left_words = scope.words;
        if (output == right)
            right_words = scope.words;
    }
    uint64_t *workspace = workspace_words ? scope.words + saved_count : NULL;
    size_t used;
    if (left == right)
        used = numz_multiply_square(output->integer.words, left_words, n, workspace);
    else if (workspace_words)
        used = numz_multiply_words(output->integer.words, left_words, n, right_words, m, workspace);
    else
        used = count - (numz_words_mul(output->integer.words, left_words, n, right_words, m) == 0);
    output->integer.used = used;
    output->integer.sign = sign;
    (void)numz_arena_release(&scope);
    return true;
}

/* Ordinary base-case aliases retain their independently owned product suffix. */
static __attribute__((noinline)) bool multiply_aliased_base(numz_value_t *output, const numz_value_t *left,
                                                         const numz_value_t *right)
{
    size_t n = left->integer.used;
    size_t m = right->integer.used;
    if (output->arena)
        return multiply_arena(output, left, right, n, m, 0);
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (n > limit - m)
        return false;
    size_t count = n + m;
    if (count > limit / 2)
        return false;
    if (output->integer.capacity < 2 * count)
        return grow_and_multiply(output, left, right, 2 * count);
    output->integer.sign = product_sign(left->integer.sign, right->integer.sign);
    uint64_t *product = output->integer.words + count;
    uint64_t high = numz_words_mul(product, left->integer.words, n, right->integer.words, m);
    output->integer.used = count - (high == 0);
    numz_words_copy(output->integer.words, product, count);
    return true;
}

/* The public dispatcher supplies non-zero operands in descending length order.
 * Retain input words when a general product aliases an operand. */
static __attribute__((noinline)) bool multiply_general(numz_value_t *output, const numz_value_t *a, const numz_value_t *b)
{
    numz_t *result = &output->integer;
    const numz_t *left = &a->integer;
    const numz_t *right = &b->integer;
    if (left->used > (size_t)-1 / sizeof(uint64_t) - right->used)
        return false;
    size_t count = left->used + right->used;
    size_t workspace_words = right->used >= NUMZ_MULTIPLY_RECURSIVE_WORDS
                                 ? numz_multiply_workspace_words(left->used, right->used) : 0;
    if (output->arena)
        return multiply_arena(output, a, b, left->used, right->used, workspace_words);
    int sign = product_sign(left->sign, right->sign);
    bool alias = output == a || output == b;
    size_t temporary_words = alias ? count : 0;
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (temporary_words > limit - count)
        return false;
    size_t required = count + temporary_words;
    if (workspace_words > limit - required)
        return false;
    required += workspace_words;
    if (!reserve(result, required))
        return false;
    result->sign = sign;
    /* Aliased inputs remain in the numeric prefix while a disjoint suffix holds
     * the product. Both that suffix and recursive workspace survive for reuse. */
    uint64_t *words = result->words + temporary_words;
    size_t used;
    if (workspace_words)
        used = numz_multiply_words(words, left->words, left->used, right->words, right->used, words + count);
    else
        used = count - (numz_words_mul(words, left->words, left->used, right->words, right->used) == 0);
    result->used = used;
    if (alias)
        numz_words_copy(result->words, words, count);
    return true;
}

/* Through nine words the native kernels cache every input; longer base squares
 * enter here only when their output is disjoint. Neither path needs scratch. */
static __attribute__((noinline)) bool multiply_square_small(numz_value_t *output, const numz_value_t *input,
                                                          size_t count)
{
    if (output->integer.capacity < 2 * count)
        return grow_and_multiply(output, input, input, 2 * count);
    output->integer.sign = 1;
    output->integer.used = 2 * count;
    if (!numz_words_square(output->integer.words, input->integer.words, count))
        --output->integer.used;
    return true;
}

/* If h_i=ceil(h_(i-1)/2), then sum(h_i)<=n-h_k+k. Each level needs4(h_i+1) words.
 * Recursion stops with h_k>=10 and k<=bit_width(n)-4, so W<=4n+8bit_width(n)-72.
 * Below20 the actual workspace is zero and the same bound is non-negative for n>=10. */
size_t numz_square_storage_words(size_t count, bool alias)
{
    if (count < 10)
        return SIZE_MAX;
    if (count >= NUMZ_MULTIPLY_TOOM3_WORDS) {
        size_t limit = SIZE_MAX / sizeof(uint64_t), factor = alias ? 4 : 2;
        size_t workspace = numz_square_workspace_words(count);
        if (count > limit / factor || workspace == SIZE_MAX || workspace > limit - factor * count)
            return SIZE_MAX;
        return factor * count + workspace;
    }
    size_t extra = 8 * (size_t)(64 - __builtin_clzll(count));
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (count > (limit + 72 - extra) / 8)
        return SIZE_MAX;
    return (alias ? 8 : 6) * count + extra - 72;
}

/* Same-object products use half as many base multiplications and one recursive difference. */
static __attribute__((noinline)) bool multiply_square(numz_value_t *output, const numz_value_t *input)
{
    size_t count = input->integer.used;
    if (output->arena) {
        size_t required = numz_square_storage_words(count, false);
        if (required == SIZE_MAX)
            return false;
        return multiply_arena(output, input, input, count, count, required - 2 * count);
    }
    bool alias = output == input;
    size_t required = numz_square_storage_words(count, alias);
    if (required == SIZE_MAX || !reserve(&output->integer, required))
        return false;
    size_t product_count = 2 * count;
    size_t temporary_count = alias ? product_count : 0;
    uint64_t *product = output->integer.words + temporary_count;
    size_t used = numz_multiply_square(product, input->integer.words, count, product + product_count);
    output->integer.sign = 1;
    output->integer.used = used;
    if (temporary_count)
        numz_words_copy(output->integer.words, product, product_count);
    return true;
}

/* Multiply exactly, handling inline-sized products without the general scratch frame. */
static bool value_mul(const numz_value_t *left, const numz_value_t *right, numz_value_t *output)
{
    size_t left_count = left->integer.used;
    size_t right_count = right->integer.used;
    if (!left_count || !right_count) {
        output->integer.used = 0;
        output->integer.sign = 0;
        return true;
    }
    /* Both counts are positive: their bitwise union is one exactly when both
     * inputs fit one word. This product requires no operand-order dispatch. */
    if ((left_count | right_count) == 1) {
        /* Every value has capacity for two words, and two non-zero words have
         * a non-zero 128-bit product. Capture all inputs before either alias is written. */
        __uint128_t product = (__uint128_t)left->integer.words[0] * right->integer.words[0];
        int sign = product_sign(left->integer.sign, right->integer.sign);
        uint64_t high = (uint64_t)(product >> 64);
        output->integer.words[0] = (uint64_t)product;
        output->integer.words[1] = high;
        output->integer.used = high ? 2 : 1;
        output->integer.sign = sign;
        return true;
    }
    /* A same-object product has no operand-order choice. Reach the alias-safe
     * short square directly, retaining the known length instead of reloading it
     * through the general square owner. Larger squares retain disjoint scratch. */
    if (left == right) {
        if (left_count == 2)
            return numz_multiply_pair_values(left, right, output);
        if (left_count <= 9 || (left_count < NUMZ_SQUARE_RECURSIVE_WORDS && output != left))
            return multiply_square_small(output, left, left_count);
        return multiply_square(output, left);
    }
    if (left_count < right_count) {
        const numz_value_t *swap = left;
        left = right;
        right = swap;
        size_t count = left_count;
        left_count = right_count;
        right_count = count;
    }
    if (right_count == 1)
        return left_count == 2 ? numz_multiply_pair_values(left, right, output) : multiply_by_word(output, left, right);
    if (right_count == 2) {
        if (left_count == 2)
            return numz_multiply_pair_values(left, right, output);
        return multiply_by_two_words(output, left, right);
    }
    if (right_count == 3) {
        return multiply_by_three_words(output, left, right);
    }
    if (left_count == 4)
        return multiply_four_words(output, left, right);
    if (right_count < NUMZ_MULTIPLY_RECURSIVE_WORDS) {
        if (output != left && output != right)
            return multiply_disjoint_base(output, left, right);
        return multiply_aliased_base(output, left, right);
    }
    return multiply_general(output, left, right);
}

/* Unit division needs only an owning copy and signed publication. */
static __attribute__((noinline)) bool divide_by_unit(numz_value_t *quotient, numz_value_t *remainder,
                                                    const numz_value_t *dividend, int sign)
{
    if (!value_copy(quotient, dividend))
        return false;
    quotient->integer.sign = sign;
    remainder->integer.used = 0;
    remainder->integer.sign = 0;
    return true;
}

static bool divide_by_word(numz_value_t *quotient, numz_value_t *remainder, const numz_value_t *dividend,
                            uint64_t divisor, int quotient_sign, int remainder_sign);

/* Retain allocator arguments only for the rare storage-growth retry. */
static __attribute__((cold, noinline)) bool grow_and_divide_word(numz_value_t *quotient, numz_value_t *remainder,
                                                               const numz_value_t *dividend, uint64_t divisor,
                                                               int quotient_sign, int remainder_sign)
{
    if (!numz_reserve(&quotient->integer, dividend->integer.used))
        return false;
    return divide_by_word(quotient, remainder, dividend, divisor, quotient_sign, remainder_sign);
}

/* The backend consumes all input digits before returning the remainder. Publish
 * known signs first, retaining only the two result owners across that call. */
static __attribute__((noinline)) bool divide_by_word(numz_value_t *quotient, numz_value_t *remainder,
                                                    const numz_value_t *dividend, uint64_t divisor,
                                                    int quotient_sign, int remainder_sign)
{
    if (divisor == 1)
        return divide_by_unit(quotient, remainder, dividend, quotient_sign);
    size_t count = dividend->integer.used;
    if (quotient->integer.capacity < count)
        return grow_and_divide_word(quotient, remainder, dividend, divisor, quotient_sign, remainder_sign);
    quotient->integer.sign = quotient_sign;
    remainder->integer.sign = remainder_sign;
    numz_word_division_t division = numz_words_div_word(quotient->integer.words, dividend->integer.words,
                                                       count, divisor);
    quotient->integer.used = division.quotient_count;
    if (!division.quotient_count)
        quotient->integer.sign = 0;
    uint64_t rest = division.remainder;
    remainder->integer.words[0] = rest;
    remainder->integer.used = rest != 0;
    if (!rest)
        remainder->integer.sign = 0;
    return true;
}

/* Both normalised input copies live in a shared scope, never in the quotient's capacity. */
static __attribute__((noinline)) bool divide_arena(numz_value_t *quotient, numz_value_t *remainder,
                                                  const numz_value_t *dividend, const numz_value_t *divisor,
                                                  number_arena_t *arena)
{
    size_t na = dividend->integer.used, nb = divisor->integer.used;
    numz_divide_plan_t plan = numz_divide_plan(na, nb);
    if (plan.workspace_words == SIZE_MAX)
        return false;
    int dividend_sign = dividend->integer.sign;
    int quotient_sign = dividend_sign * divisor->integer.sign;
    if (!reserve(&quotient->integer, na - nb + 1) || !reserve(&remainder->integer, nb))
        return false;
    numz_arena_scope_t scope = {0};
    if (!numz_arena_acquire(arena, plan.workspace_words, &scope))
        return false;
    size_t rest_count;
    size_t used = plan.execute(quotient->integer.words, remainder->integer.words,
                               dividend->integer.words, na, divisor->integer.words, nb, scope.words, &rest_count);
    quotient->integer.used = used;
    quotient->integer.sign = used ? quotient_sign : 0;
    remainder->integer.used = rest_count;
    remainder->integer.sign = rest_count ? dividend_sign : 0;
    (void)numz_arena_release(&scope);
    return true;
}

static size_t power_two_quotient(uint64_t *output, const uint64_t *input, size_t count,
                                 size_t low_words, unsigned shift)
{
    size_t used = count - low_words;
    if (!shift) {
        memmove(output, input + low_words, used * sizeof(*output));
    } else {
        for (size_t i = 0; i < used; ++i)
            output[i] = (input[low_words + i] >> shift) |
                        (i + 1 < used ? input[low_words + i + 1] << (64 - shift) : 0);
    }
    return used - (output[used - 1] == 0);
}

static size_t power_two_remainder(uint64_t *output, const uint64_t *input, size_t low_words, unsigned shift)
{
    memmove(output, input, low_words * sizeof(*output));
    size_t used = low_words;
    if (shift)
        output[used++] = input[low_words] & ((UINT64_C(1) << shift) - 1);
    while (used && !output[used - 1])
        --used;
    return used;
}

/* Exact powers of two require only a shift and mask, including every quotient/remainder input alias. */
static __attribute__((noinline)) bool divide_power_two(numz_value_t *quotient, numz_value_t *remainder,
                                                       const numz_value_t *dividend, size_t low_words,
                                                       unsigned shift, int quotient_sign)
{
    size_t count = dividend->integer.used;
    int remainder_sign = dividend->integer.sign;
    if (!reserve(&quotient->integer, count - low_words) ||
        !reserve(&remainder->integer, low_words + (shift != 0)))
        return false;
    const uint64_t *input = dividend->integer.words;
    uint64_t *q = quotient->integer.words, *r = remainder->integer.words;
    size_t q_used, r_used;
    if (quotient == dividend) {
        r_used = power_two_remainder(r, input, low_words, shift);
        q_used = power_two_quotient(q, input, count, low_words, shift);
    } else {
        q_used = power_two_quotient(q, input, count, low_words, shift);
        r_used = power_two_remainder(r, input, low_words, shift);
    }
    quotient->integer.used = q_used;
    quotient->integer.sign = q_used ? quotient_sign : 0;
    remainder->integer.used = r_used;
    remainder->integer.sign = r_used ? remainder_sign : 0;
    return true;
}

/* A two-word dividend/divisor pair needs no normalisation buffers; capture both before aliased publication. */
static __attribute__((noinline)) bool divide_pair_values(numz_value_t *quotient, numz_value_t *remainder,
                                                        const numz_value_t *dividend, const numz_value_t *divisor)
{
    uint64_t a_low = dividend->integer.words[0], a_high = dividend->integer.words[1];
    uint64_t b_low = divisor->integer.words[0], b_high = divisor->integer.words[1];
    __uint128_t a = ((__uint128_t)a_high << 64) | a_low, b = ((__uint128_t)b_high << 64) | b_low;
    int remainder_sign = dividend->integer.sign;
    if (a < b) {
        if (!reserve(&remainder->integer, 2))
            return false;
        remainder->integer.words[0] = a_low;
        remainder->integer.words[1] = a_high;
        remainder->integer.used = 2;
        remainder->integer.sign = remainder_sign;
        quotient->integer.used = 0;
        quotient->integer.sign = 0;
        return true;
    }
    if (!reserve(&quotient->integer, 1) || !reserve(&remainder->integer, 2))
        return false;
    uint64_t q;
    __uint128_t r;
    if (b_high >> 63) {
        q = 1;
        r = a - b;
    } else if (!b_low && !(b_high & (b_high - 1))) {
        q = a_high >> (unsigned)__builtin_ctzll(b_high);
        r = ((__uint128_t)(a_high & (b_high - 1)) << 64) | a_low;
    } else {
        q = (uint64_t)(a / b);
        r = a % b;
    }
    int quotient_sign = product_sign(remainder_sign, divisor->integer.sign);
    quotient->integer.words[0] = q;
    quotient->integer.used = 1;
    quotient->integer.sign = quotient_sign;
    remainder->integer.words[0] = (uint64_t)r;
    remainder->integer.words[1] = (uint64_t)(r >> 64);
    remainder->integer.used = (r >> 64) ? 2 : r != 0;
    remainder->integer.sign = r ? remainder_sign : 0;
    return true;
}

/* Short two-word divisors stream directly, retaining only the persistent result spans. */
static __attribute__((noinline)) bool divide_pair_span(numz_value_t *quotient, numz_value_t *remainder,
                                                       const numz_value_t *dividend, const numz_value_t *divisor)
{
    size_t count = dividend->integer.used;
    uint64_t low = divisor->integer.words[0], high = divisor->integer.words[1];
    int sign = dividend->integer.sign, quotient_sign = sign * divisor->integer.sign;
    if (!low && !(high & (high - 1)))
        return divide_power_two(quotient, remainder, dividend, 1, (unsigned)__builtin_ctzll(high), quotient_sign);
    unsigned __int128 denominator = (unsigned __int128)high << 64 | low;
    if (!reserve(&quotient->integer, count - 1) || !reserve(&remainder->integer, 2))
        return false;
    size_t used = numz_divide_pair_words(quotient->integer.words, remainder->integer.words,
                                         dividend->integer.words, count, denominator);
    quotient->integer.used = used;
    quotient->integer.sign = used ? quotient_sign : 0;
    size_t rest = remainder->integer.words[1] ? 2 : remainder->integer.words[0] != 0;
    remainder->integer.used = rest;
    remainder->integer.sign = rest ? sign : 0;
    return true;
}

/* General division owns the normalisation/workspace frame; word division does not enter it. */
static __attribute__((noinline)) bool divide_general(numz_value_t *quotient, numz_value_t *remainder,
                                                     const numz_value_t *dividend, const numz_value_t *divisor)
{
    const numz_t *a = &dividend->integer;
    const numz_t *b = &divisor->integer;
    size_t na = a->used, nb = b->used;
    int dividend_sign = a->sign;
    int quotient_sign = dividend_sign * b->sign;
    if (compare_magnitude(a, b) < 0) {
        /* Copy first: quotient may be the original dividend. */
        if (!value_copy(remainder, dividend))
            return false;
        quotient->integer.used = 0;
        quotient->integer.sign = 0;
        return true;
    }
    uint64_t top = b->words[nb - 1];
    if (!(top & (top - 1))) {
        /* A one-bit high word is a candidate; every lower word must also be zero. */
        size_t low_words = 0;
        while (low_words + 1 < nb && !b->words[low_words])
            ++low_words;
        if (low_words + 1 == nb)
            return divide_power_two(quotient, remainder, dividend, low_words,
                                      (unsigned)__builtin_ctzll(top), quotient_sign);
    }
    number_arena_t *arena = quotient->arena ? quotient->arena : remainder->arena;
    if (arena)
        return divide_arena(quotient, remainder, dividend, divisor, arena);
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    numz_divide_plan_t plan = numz_divide_plan(na, nb);
    if (plan.workspace_words > limit || na > limit - plan.workspace_words)
        return false;
    size_t required = na + plan.workspace_words;
    if (!reserve(&quotient->integer, required) || !reserve(&remainder->integer, nb))
        return false;
    /* Keep the full aliased dividend intact until both scratch copies exist. */
    uint64_t *workspace = quotient->integer.words + na;
    size_t rest_count;
    size_t used = plan.execute(quotient->integer.words, remainder->integer.words,
                               a->words, na, b->words, nb, workspace, &rest_count);
    quotient->integer.used = used;
    quotient->integer.sign = used ? quotient_sign : 0;
    remainder->integer.used = rest_count;
    remainder->integer.sign = rest_count ? dividend_sign : 0;
    return true;
}

/* Publish both exact signed division results after consuming every aliased input. */
static bool value_divmod(const numz_value_t *dividend, const numz_value_t *divisor,
                    numz_value_t *quotient, numz_value_t *remainder)
{
    if (quotient == remainder || !divisor->integer.used)
        return false;
    if (!dividend->integer.used) {
        quotient->integer.used = remainder->integer.used = 0;
        quotient->integer.sign = remainder->integer.sign = 0;
        return true;
    }
    if (dividend == divisor) {
        quotient->integer.words[0] = 1;
        quotient->integer.used = 1;
        quotient->integer.sign = 1;
        remainder->integer.used = 0;
        remainder->integer.sign = 0;
        return true;
    }
    if (divisor->integer.used == 1) {
        int sign = dividend->integer.sign;
        return divide_by_word(quotient, remainder, dividend, divisor->integer.words[0],
                               sign * divisor->integer.sign, sign);
    }
    /* Both counts are positive and the divisor has at least two words. */
    if ((dividend->integer.used | divisor->integer.used) == 2)
        return divide_pair_values(quotient, remainder, dividend, divisor);
    if (divisor->integer.used == 2 && dividend->integer.used > 2 && dividend->integer.used <= 8)
        return divide_pair_span(quotient, remainder, dividend, divisor);
    return divide_general(quotient, remainder, dividend, divisor);
}

/* Construct an owning handle without exposing its storage policy. */
static number_t integer_new(void)
{
    return num_wrap(value_new(), &number_numz_backend);
}

/* Construct a private arena-associated handle for internal algorithms and measurements. */
number_t num_new_with_arena(number_arena_t *arena)
{
    return num_wrap(value_new_with_arena(arena), &number_numz_backend);
}

/* Release the payload and invalidate the caller's handle, as num_destroy() does. */
void numz_destroy_owned_fallback(number_t *value)
{
    if (value) {
        numz_value_t *owner = integer_payload(value);
        *value = (number_t){0};
        if (!owner)
            return;
        if (num_scope_current || owner->arena || owner->integer.owns_words)
            value_free(owner);
        else
            release_control(owner);
    }
}

/* Capture all native long values exactly, including LONG_MIN without signed overflow. */
static bool integer_set_long(number_t *number, long value)
{
    if (!integer_payload(number))
        return false;
    uint64_t magnitude = value < 0 ? (uint64_t)(-(value + 1)) + 1 : (uint64_t)value;
    return value_set_words(integer_payload(number), &magnitude, magnitude != 0, value < 0);
}

/* Construct an independent exact signed integer. */
static number_t integer_from_long(long value)
{
    number_t result = integer_new();
    if (num_payload(&result))
        (void)integer_set_long(&result, value);
    return result;
}

/* Capture decimal integer text in native-word chunks without a competitor parser. */
static number_t integer_from_string(const char *text)
{
    if (!text || !*text)
        return (number_t){0};
    bool negative = *text == '-';
    if (*text == '-' || *text == '+')
        ++text;
    if (!*text)
        return (number_t){0};
    const char *end = text;
    while (*end >= '0' && *end <= '9')
        ++end;
    if (*end)
        return (number_t){0};
    uint64_t bounded[64];
    numz_value_t local = {0};
    numz_init_buffer(&local.integer, bounded, sizeof(bounded) / sizeof(*bounded));
    numz_value_t *integer = &local;
    size_t capacity = (size_t)(end - text) / 19 + 2;
    if (!reserve(&integer->integer, capacity))
        return (number_t){0};
    while (text != end) {
        uint64_t chunk = 0, factor = 1;
        size_t count = (size_t)(end - text);
        if (count > 19)
            count = 19;
        for (size_t i = 0; i < count; ++i) {
            chunk = 10 * chunk + (unsigned)(*text++ - '0');
            factor *= 10;
        }
        uint64_t digit_word = factor;
        numz_value_t digit = {0};
        digit.integer = (numz_t){.words = &digit_word, .used = 1, .capacity = 1, .sign = 1};
        if (!value_mul(integer, &digit, integer)) {
            numz_clear(&integer->integer);
            return (number_t){0};
        }
        digit_word = chunk;
        digit.integer.used = chunk != 0;
        digit.integer.sign = chunk != 0;
        if (!value_add(integer, &digit, integer)) {
            numz_clear(&integer->integer);
            return (number_t){0};
        }
    }
    if (negative)
        integer->integer.sign = -integer->integer.sign;
    number_t result = numz_owned_words(integer->integer.words, integer->integer.used, integer->integer.sign < 0);
    numz_clear(&integer->integer);
    return result;
}

#if !defined(MARS_NUMZ_SIGN_NATIVE)
/* Clone persistent digits independently, without copying a private scratch association. */
number_t numz_clone_owned(number_t value)
{
    if (!integer_payload(&value))
        return (number_t){0};
    const numz_t *input = &integer_payload(&value)->integer;
    return numz_owned_words(input->words, input->used, input->sign < 0);
}
#endif

/* Copy into a reusable destination while preserving its private storage policy. */
bool numz_copy_values_fallback(number_t *result, const number_t *value)
{
    return value_copy(integer_payload(result), integer_payload(value));
}

/* Import a private test or algorithm magnitude through the shared internal declaration. */
bool numz_import_words(number_t *value, const uint64_t *words, size_t count, bool negative)
{
    return num_backend_of(value) == &number_numz_backend &&
           value_set_words(integer_payload(value), words, count, negative);
}

/* Inspect significant words through an internal read-only view. */
static size_t integer_word_count(const number_t *value)
{
    return value_word_count(integer_payload(value));
}

/* Inspect one magnitude word without exposing persistent storage. */
static uint64_t integer_word(const number_t *value, size_t index)
{
    return value_word(integer_payload(value), index);
}

/* Inspect persistent capacity independently of scratch storage. */
size_t numz_value_capacity_words(const number_t *value)
{
    return num_backend_of(value) == &number_numz_backend ? value_capacity_words(integer_payload(value)) : 0;
}

/* Report the public numerical sign without exposing its representation. */
#if !defined(MARS_NUMZ_SIGN_NATIVE)
int numz_sign_handle(const number_t *value)
{
    return integer_payload(value)->integer.sign;
}
#endif

/* Add exact values through borrowed handles and a reusable destination. */
static bool integer_add(const void *left, const void *right, void *result)
{
    return value_add(left, right, result);
}

/* Subtract exact values through borrowed handles and a reusable destination. */
static bool integer_sub(const void *left, const void *right, void *result)
{
    return value_sub(left, right, result);
}

/* Retain transactional growth and general multiplication for unsupported native short products. */
bool numz_multiply_values_fallback(const void *left, const void *right, void *result)
{
    return value_mul(left, right, result);
}

#if !defined(MARS_NUMZ_PAIR_NATIVE)
/* Portable concrete dispatch uses the same exact multiplication and ownership policy. */
bool numz_multiply_values(const void *left, const void *right, void *result)
{
    return numz_multiply_values_fallback(left, right, result);
}
#endif

/* Divide exact values while retaining both destinations on numerical or allocation failure. */
static bool integer_divmod(const void *dividend, const void *divisor, void *quotient, void *remainder)
{
    return value_divmod(dividend, divisor, quotient, remainder);
}

/* Keep the wide scratch frame out of the scalar and two-word ownership paths. */
static __attribute__((noinline)) bool gcd_large_values(const numz_value_t *left, const numz_value_t *right,
                                                       numz_value_t *output)
{
    size_t na = left->integer.used, nb = right->integer.used;
    size_t maximum = na > nb ? na : nb, minimum = na < nb ? na : nb;
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    size_t scratch = numz_gcd_storage_words(maximum);
    if (scratch == SIZE_MAX || maximum > limit - scratch)
        return false;
    numz_arena_scope_t scope = {0};
    uint64_t *workspace;
    if (output->arena) {
        if (!reserve(&output->integer, minimum) ||
            !numz_arena_acquire(output->arena, scratch, &scope))
            return false;
        workspace = scope.words;
    } else {
        if (!reserve(&output->integer, maximum + scratch))
            return false;
        workspace = output->integer.words + maximum;
    }
    size_t used = numz_gcd_magnitudes(output->integer.words, left->integer.words, na,
                                      right->integer.words, nb, workspace);
    output->integer.used = used;
    output->integer.sign = 1;
    if (scope.arena)
        (void)numz_arena_release(&scope);
    return true;
}

static void gcd_short_remainder(const numz_t *left, const numz_t *right, numz_t *output)
{
    const numz_t *large = left->used > 2 ? left : right;
    const numz_t *small = left->used > 2 ? right : left;
    uint64_t low = small->words[0], high = small->words[1];
    if (large->used >= NUMZ_GCD_PAIR_CANCELLATION_WORDS) {
        numz_gcd_pair_t gcd = numz_gcd_span_pair(large->words, large->used, low, high);
        low = gcd.low;
        high = gcd.high;
    } else {
        unsigned __int128 divisor = ((unsigned __int128)high << 64) | low;
        unsigned __int128 residue = numz_remainder_pair(large->words, large->used, divisor);
        if (residue >> 64) {
            numz_gcd_pair_t gcd = numz_gcd_pair(low, high, (uint64_t)residue, (uint64_t)(residue >> 64));
            low = gcd.low;
            high = gcd.high;
        } else if (residue) {
            low = numz_gcd_span_word(small->words, 2, (uint64_t)residue);
            high = 0;
        }
    }
    output->words[0] = low;
    output->words[1] = high;
    output->used = high ? 2 : 1;
    output->sign = 1;
}

/* Compute first into private workspace, leaving every aliased input intact until publication. */
static bool integer_gcd(const void *first, const void *second, void *result)
{
    const numz_value_t *left = first, *right = second;
    numz_value_t *output = result;
    size_t na = left->integer.used, nb = right->integer.used;
    if (!na || !nb || left == right) {
        if (!value_copy(output, na ? left : right))
            return false;
        output->integer.sign = output->integer.used ? 1 : 0;
        return true;
    }
    if (na == 1 || nb == 1) {
        const numz_t *large = na == 1 ? &right->integer : &left->integer;
        uint64_t divisor = na == 1 ? left->integer.words[0] : right->integer.words[0];
        output->integer.words[0] = divisor == 1 ? 1 : numz_gcd_span_word(large->words, large->used, divisor);
        output->integer.used = 1;
        output->integer.sign = 1;
        return true;
    }
    if (na == 2 && nb == 2) {
        numz_gcd_pair_t gcd = numz_gcd_pair(left->integer.words[0], left->integer.words[1],
                                           right->integer.words[0], right->integer.words[1]);
        output->integer.words[0] = gcd.low;
        output->integer.words[1] = gcd.high;
        output->integer.used = gcd.high ? 2 : 1;
        output->integer.sign = 1;
        return true;
    }
    if ((na == 2 && nb <= NUMZ_GCD_PAIR_REMAINDER_WORDS) || (nb == 2 && na <= NUMZ_GCD_PAIR_REMAINDER_WORDS)) {
        gcd_short_remainder(&left->integer, &right->integer, &output->integer);
        return true;
    }
    return gcd_large_values(left, right, output);
}

static int integer_compare(const void *first, const void *second)
{
    const numz_t *left = &((const numz_value_t *)first)->integer;
    const numz_t *right = &((const numz_value_t *)second)->integer;
    if (left->sign != right->sign)
        return (left->sign > right->sign) - (left->sign < right->sign);
    return left->sign * compare_magnitude(left, right);
}

#if !defined(MARS_NUMZ_SIGN_NATIVE)
/* Copy through the ordinary constructor, retaining automatic temporary ownership. */
number_t numz_with_sign_owned(number_t value, number_sign_mode_t mode)
{
    const numz_t *input = &integer_payload(&value)->integer;
    bool negative = mode == NUMBER_SIGN_REVERSE ? input->sign > 0 : mode == NUMBER_SIGN_NEGATIVE;
    return numz_owned_words(input->words, input->used, negative);
}
#endif

static char *integer_to_text(const void *payload)
{
    const numz_t *value = &((const numz_value_t *)payload)->integer;
    return numz_decimal_text(value->words, value->used, value->sign < 0);
}

static number_t integer_root_oct(const numz_t *value)
{
    unsigned shift = (unsigned)((8 - value->used) * 64) +
                     ((unsigned)__builtin_clzll(value->words[value->used - 1]) & ~1u);
    number_t result = integer_new();
    if (!num_is_valid(result))
        return result;
    numz_t *output = &((numz_value_t *)num_payload(&result))->integer;
    size_t count = (value->used + 1) / 2;
    if (!reserve(output, count)) {
        numz_destroy_owned_fallback(&result);
        return result;
    }
    if (!shift) {
        numz_isqrt_oct(value->words, output->words, NULL);
        output->used = 4;
        output->sign = 1;
        return result;
    }
    unsigned whole = shift / 64, bits = shift % 64;
    uint64_t normalised[8] = {0}, root[4];
    if (bits) {
        uint64_t carry = 0;
        for (size_t i = 0; i < value->used; ++i) {
            uint64_t word = value->words[i];
            normalised[i + whole] = (word << bits) | carry;
            carry = word >> (64 - bits);
        }
    } else {
        memcpy(normalised + whole, value->words, value->used * sizeof(*normalised));
    }
    numz_isqrt_oct(normalised, root, NULL);
    whole = (shift / 2) / 64;
    bits = (shift / 2) % 64;
    count = 4 - whole;
    for (size_t i = 0; i < count; ++i)
        output->words[i] = (root[i + whole] >> bits) |
                           (bits && i + whole + 1 < 4 ? root[i + whole + 1] << (64 - bits) : 0);
    while (count && !output->words[count - 1])
        --count;
    output->used = count;
    output->sign = count != 0;
    return result;
}

static number_t integer_root_large(const numz_t *value)
{
    bool guarded = value->used > 16;
    size_t count = value->used + (value->used & 1) + (guarded ? 2 : 0);
    if (count < value->used) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t work_count = numz_root_workspace_words(count), whole = count - value->used;
    unsigned bits = (unsigned)__builtin_clzll(value->words[value->used - 1]) & ~1u;
    bool normalise = whole || bits;
    size_t prefix = normalise ? count : 0;
    size_t extra = guarded ? count + 2 : 0;
    if (work_count == SIZE_MAX || prefix > SIZE_MAX - work_count ||
        extra > SIZE_MAX - prefix - work_count ||
        prefix + work_count + extra > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t storage_count = prefix + extra + work_count;
    uint64_t bounded[512];
    uint64_t *storage = storage_count <= 512 ? bounded : malloc(storage_count * sizeof(*storage));
    if (!storage)
        return (number_t){0};
    const uint64_t *input = value->words;
    if (normalise) {
        memset(storage, 0, whole * sizeof(*storage));
        uint64_t carry = 0;
        for (size_t i = 0; i < value->used; ++i) {
            uint64_t word = value->words[i];
            storage[whole + i] = (word << bits) | carry;
            carry = bits ? word >> (64 - bits) : 0;
        }
        input = storage;
    }
    number_t result = integer_new();
    if (!num_is_valid(result)) {
        if (storage != bounded)
            free(storage);
        return result;
    }
    numz_t *output = &((numz_value_t *)num_payload(&result))->integer;
    size_t used = (value->used + 1) / 2;
    if (!reserve(output, used)) {
        numz_destroy_owned_fallback(&result);
    } else {
        uint64_t *root = guarded ? storage + prefix : output->words;
        size_t available = count / 2;
        if (guarded)
            available = numz_isqrt_floor_prefix(input, count, root, root + available + 1);
        else
            numz_isqrt_recursive(input, count, root, NULL, storage + prefix);
        size_t low_word = whole / 2 - guarded;
        unsigned low_bits = (unsigned)(whole & 1) * 32 + bits / 2;
        if (normalise) {
            for (size_t i = 0; i < used; ++i)
                output->words[i] = (root[i + low_word] >> low_bits) |
                    (low_bits && i + low_word + 1 < available ?
                     root[i + low_word + 1] << (64 - low_bits) : 0);
        }
        output->used = used;
        output->sign = 1;
    }
    if (storage != bounded)
        free(storage);
    return result;
}

static number_t integer_root(number_t number)
{
    const numz_t *value = &integer_payload(&number)->integer;
    if (value->sign < 0) {
        errno = EDOM;
        return (number_t){0};
    }
    if (value->used <= 2) {
        uint64_t root = numz_isqrt_pair(value->used ? value->words[0] : 0,
                                        value->used == 2 ? value->words[1] : 0);
        return num_integer_from_u128(root, false);
    }
    if (value->used > 4 && value->used <= 8)
        return integer_root_oct(value);
    if (value->used > 8)
        return integer_root_large(value);
    unsigned shift = (unsigned)((4 - value->used) * 64) +
                     ((unsigned)__builtin_clzll(value->words[value->used - 1]) & ~1u);
    unsigned whole = shift / 64, bits = shift % 64;
    uint64_t normalised[4] = {0}, root[2];
    if (!shift) {
        numz_isqrt_quad(value->words, root, NULL);
        return num_primitive_from_bits(NUMBER_U128, ((unsigned __int128)root[1] << 64) | root[0]);
    }
    if (bits) {
        uint64_t carry = 0;
        for (size_t i = 0; i < value->used; ++i) {
            uint64_t word = value->words[i];
            normalised[i + whole] = (word << bits) | carry;
            carry = word >> (64 - bits);
        }
    } else {
        memcpy(normalised + whole, value->words, value->used * sizeof(*normalised));
    }
    numz_isqrt_quad(normalised, root, NULL);
    unsigned unscale = shift / 2;
    unsigned __int128 result = ((unsigned __int128)root[1] << 64) | root[0];
    return num_primitive_from_bits(NUMBER_U128, result >> unscale);
}

/* Materialise only the final GCD, through this representation's owning operation slot. */
static number_t integer_gcd_owned(const number_t *left, const number_t *right);

#if !defined(MARS_NUMZ_BITS_VALUE_NATIVE)
/* Select the portable concrete complement slot without an intermediate numerical owner. */
number_t numz_complement_value(number_t number)
{
    return numz_complement_fallback(number);
}
#endif

/* Preserve every signed-distance and scoped-owner case for the native callback's cold fallback. */
number_t numz_shift_left_fallback(number_t number, long bits)
{
    unsigned long distance = bits < 0 ? (unsigned long)(-(bits + 1)) + 1 : (unsigned long)bits;
    const numz_t *input = &((numz_value_t *)number.storage[0])->integer;
    return shift_magnitude(input, distance, bits >= 0);
}

/* Floor rounding remains shared with the portable backend and unusual native cases. */
number_t numz_shift_right_fallback(number_t number, long bits)
{
    unsigned long distance = bits < 0 ? (unsigned long)(-(bits + 1)) + 1 : (unsigned long)bits;
    const numz_t *input = &((numz_value_t *)number.storage[0])->integer;
    return shift_magnitude(input, distance, bits < 0);
}

#if !defined(MARS_NUMZ_SHIFT_VALUE_NATIVE)
/* Select the portable implementation of the concrete left-shift slot. */
number_t numz_shift_left_value(number_t number, long bits)
{
    return numz_shift_left_fallback(number, bits);
}

/* Select the portable implementation of the concrete floor-rounded right-shift slot. */
number_t numz_shift_right_value(number_t number, long bits)
{
    return numz_shift_right_fallback(number, bits);
}
#endif

/* Mixed or unbounded inputs retain the shared conversion, narrowing and workspace policy. */
__attribute__((noinline)) number_t numz_mul_general_owned(const number_t *left, const number_t *right)
{
    number_t result = {{0, 0, (uintptr_t)&number_primitive_backends[NUMBER_U16 - NUMBER_U16]}};
    if (!numz_binary_handles(left, right, &result, NUMBER_MULTIPLY))
        num_destroy(&result);
    return result;
}

/* Proved wide bounded products write straight into their final owner; narrowing cases retain the shared policy. */
number_t numz_mul_owned_fallback(const number_t *left, const number_t *right)
{
    if (num_backend_of(left)->primitive || num_backend_of(right)->primitive)
        return numz_mul_general_owned(left, right);
    const numz_value_t *a = integer_payload(left), *b = integer_payload(right);
    size_t n = a->integer.used, m = b->integer.used;
    if (n >= 2 && n <= 8 && m >= 2 && m <= 8) {
        if (n < m) {
            const numz_value_t *swap = a;
            a = b;
            b = swap;
            size_t count = n;
            n = m;
            m = count;
        }
        numz_value_t *output = value_new_sized_signed(n + m, product_sign(a->integer.sign, b->integer.sign));
        if (!output)
            return (number_t){0};
        uint64_t high = a == b && n > 2
                            ? numz_words_square(output->integer.words, a->integer.words, n)
                            : numz_words_mul(output->integer.words, a->integer.words, n, b->integer.words, m);
        output->integer.used -= high == 0;
        return num_wrap(output, &number_numz_backend);
    }
    return numz_mul_general_owned(left, right);
}

const number_backend_t number_numz_backend = {
    .owned_bitwise = {
        [NUMBER_BITWISE_AND] = numz_and_owned,
        [NUMBER_BITWISE_OR]  = numz_or_owned,
        [NUMBER_BITWISE_XOR] = numz_xor_owned,
    },
    .owned_binary = {
        [NUMBER_ADD]      = numz_add_owned,
        [NUMBER_SUBTRACT] = numz_sub_owned,
        [NUMBER_MULTIPLY] = numz_mul_owned,
        [NUMBER_GCD]      = integer_gcd_owned,
    },
    .complement = numz_complement_value,
    .shift_left = numz_shift_left_value,
    .shift_right = numz_shift_right_value,
    .kind = NUMBER_INTEGER,
    .exact = true,
    .compare = integer_compare,
    .with_sign = numz_with_sign_owned,
    .word_count = integer_word_count,
    .word = integer_word,
    .create = integer_new,
    .from_long = integer_from_long,
    .from_string = integer_from_string,
    .clone = numz_clone_owned,
#if defined(MARS_NUMZ_PAIR_NATIVE)
    .destroy = numz_destroy_owned,
#else
    .destroy = numz_destroy_owned_fallback,
#endif
    .set_long = integer_set_long,
    .sign = numz_sign_handle,
    .to_text = integer_to_text,
#if defined(MARS_NUMZ_SIGN_NATIVE)
    .copy = numz_copy_values,
#else
    .copy = numz_copy_values_fallback,
#endif
    .binary = {
        [NUMBER_ADD]      = integer_add,
        [NUMBER_SUBTRACT] = integer_sub,
        [NUMBER_MULTIPLY] = numz_multiply_values,
        [NUMBER_GCD]      = integer_gcd,
    },
    .divmod = integer_divmod,
    .integer_root = integer_root,
};

static unsigned __int128 primitive_magnitude(const number_t *number, const number_backend_t *backend,
                                             bool *negative)
{
    unsigned __int128 bits = (unsigned __int128)number->storage[0] | (unsigned __int128)number->storage[1] << 64;
    *negative = false;
    if (backend->primitive_signed) {
        unsigned shift = backend->primitive_sign_shift;
        bits = (unsigned __int128)((__int128)(bits << shift) >> shift);
        *negative = (__int128)bits < 0;
    }
    return *negative ? 0 - bits : bits;
}

static const numz_value_t *borrow_integer(const number_t *number, numz_borrow_t *view)
{
    const number_backend_t *backend = num_backend_of(number);
    if (!backend->primitive)
        return num_payload(number);
    bool negative;
    unsigned __int128 magnitude = primitive_magnitude(number, backend, &negative);
    int sign = magnitude ? (negative ? -1 : 1) : 0;
    view->words[0] = (uint64_t)magnitude;
    view->words[1] = (uint64_t)(magnitude >> 64);
    view->value = (numz_value_t){.integer = {.words = view->words, .used = view->words[1] ? 2 : magnitude != 0,
                                             .capacity = 2, .sign = sign}};
    return &view->value;
}

static void capture_heap_integer_view(const number_t *number, number_integer_view_t *view)
{
    const numz_value_t *value = num_payload(number);
    view->count = value->integer.used;
    view->negative = value->integer.sign < 0;
    view->words = value->integer.words;
}

static void capture_integer_view(const number_t *number, const number_backend_t *backend,
                                  number_integer_view_t *view)
{
    if (backend->primitive) {
        if (!backend->primitive_signed) {
            view->words = number->storage;
            view->count = number->storage[1] ? 2 : number->storage[0] != 0;
            view->negative = false;
            return;
        }
        unsigned __int128 magnitude = primitive_magnitude(number, backend, &view->negative);
        view->native[0] = (uint64_t)magnitude;
        view->native[1] = (uint64_t)(magnitude >> 64);
        view->count = view->native[1] ? 2 : magnitude != 0;
        view->words = view->native;
    } else
        capture_heap_integer_view(number, view);
}

/* Keep recursive product scratch local and release any oversized workspace before returning. */
static __attribute__((noinline)) size_t integer_product_workspace(uint64_t *output,
    const uint64_t *left, size_t left_count, const uint64_t *right, size_t right_count, size_t words)
{
    uint64_t local[128], *scratch = words > 128 ? malloc(words * sizeof(uint64_t)) : local;
    if (!scratch)
        return SIZE_MAX;
    size_t count = left == right && left_count == right_count ?
        numz_multiply_square(output, left, left_count, scratch) :
        numz_multiply_words(output, left, left_count, right, right_count, scratch);
    if (scratch != local)
        free(scratch);
    return count;
}

/* Validated two-word spans retain their specialised square or product without generic view preparation. */
size_t num_integer_product_pair(uint64_t *output, const uint64_t *left, const uint64_t *right)
{
    uint64_t high = left == right ? numz_words_square(output, left, 2) : numz_words_mul_pair(output, left, right);
    return 4 - (high == 0);
}

/* Fixed-radix callers need every output word, including leading zeros, rather than a significant length. */
void num_integer_multiply_pair_span(uint64_t *output, const uint64_t *left, const uint64_t *right)
{
    (void)numz_words_mul_pair(output, left, right);
}

/* Validated magnitudes share the exact product selection without constructing descriptor objects. */
size_t num_integer_product_span(uint64_t *output, const uint64_t *left, size_t left_count,
                                const uint64_t *right, size_t right_count)
{
    bool square = left == right && left_count == right_count;
    if (square && left_count < NUMZ_SQUARE_RECURSIVE_WORDS)
        return left_count ? 2 * left_count - (numz_words_square(output, left, left_count) == 0) : 0;
    if (left_count == 2 && right_count == 2)
        return num_integer_product_pair(output, left, right);
    if (left_count == 4 && right_count == 4)
        return 8 - (numz_words_mul_four(output, left, right) == 0);
    if (right_count == 1) {
        uint64_t carry = numz_words_mul_word(output, left, left_count, right[0]);
        output[left_count] = carry;
        return left_count + (carry != 0);
    }
    if (left_count == 1) {
        uint64_t carry = numz_words_mul_word(output, right, right_count, left[0]);
        output[right_count] = carry;
        return right_count + (carry != 0);
    }
    size_t words = square ? numz_square_workspace_words(left_count) :
                           numz_multiply_workspace_words(left_count, right_count);
    if (words > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    return words ? integer_product_workspace(output, left, left_count, right, right_count, words) :
        numz_multiply_words(output, left, left_count, right, right_count, NULL);
}

/* Finite powers reuse the integer recurrence and one scratch frame, rather than owning every product. */
size_t num_integer_power_span(uint64_t *output, const uint64_t *base, size_t count, unsigned long exponent)
{
    size_t capacity, limit = SIZE_MAX / sizeof(uint64_t);
    if (__builtin_mul_overflow(count, exponent, &capacity) || capacity >= limit) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    ++capacity;
    size_t multiply = numz_multiply_workspace_words(capacity, count);
    size_t square = numz_square_workspace_words(capacity);
    size_t scratch = multiply > square ? multiply : square;
    if (scratch > limit - capacity) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    size_t words = capacity + scratch;
    uint64_t local[128], *work = words <= 128 ? local : malloc(words * sizeof(uint64_t));
    if (!work)
        return SIZE_MAX;
    size_t used = numz_power_words(output, base, count, exponent, work, work + capacity);
    if (work != local)
        free(work);
    return used;
}

/* Checked descriptors and validated raw spans use the same exact product and workspace policy. */
size_t num_integer_product_words(uint64_t *output, const number_integer_view_t *left,
                                 const number_integer_view_t *right)
{
    if (!left || !right || !output || (left->count && !left->words) || (right->count && !right->words)) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    return num_integer_product_span(output, left->words, left->count, right->words, right->count);
}

/* Fixed-width consumers share native carry/borrow propagation without repeating an owner policy. */
uint64_t num_integer_accumulate_words(uint64_t *value, const uint64_t *right, size_t count, bool subtract)
{
    return subtract ? numz_words_sub_inplace(value, right, count) : numz_words_add(value, value, right, count);
}

/* Borrowed spans already have their capacity, so select the word kernels without owner descriptors. */
size_t num_integer_sum_words(uint64_t *output, const number_integer_view_t *left,
                             const number_integer_view_t *right, bool subtract, bool *negative)
{
    if (!output || !left || !right || !negative || (left->count && !left->words) ||
        (right->count && !right->words)) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    size_t count = left->count > right->count ? left->count : right->count;
    if (count >= SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    bool left_negative = left->count && left->negative;
    bool right_negative = right->count && (right->negative != subtract);
    const number_integer_view_t *large = left, *small = right;
    if (left->count < right->count) {
        large = right;
        small = left;
    }
    if (left_negative == right_negative) {
        *negative = count && left_negative;
        return numz_words_add_magnitude(output, large->words, small->words, large->count, small->count);
    }
    if (left->count == right->count) {
        size_t unmatched = count;
        while (unmatched && left->words[unmatched - 1] == right->words[unmatched - 1])
            --unmatched;
        if (!unmatched) {
            *negative = false;
            return 0;
        }
        if (left->words[unmatched - 1] < right->words[unmatched - 1]) {
            large = right;
            small = left;
        }
    }
    *negative = large == left ? left_negative : right_negative;
    return numz_words_sub_magnitude(output, large->words, small->words, large->count, small->count);
}

/* Expose a read-only magnitude without transferring concrete storage. */
bool num_integer_borrow(const number_t *number, number_integer_view_t *view)
{
    const number_backend_t *backend = num_backend_of(number);
    if (!view || !backend || backend->kind > NUMBER_I128)
        return false;
    capture_integer_view(number, backend, view);
    return true;
}

/* Capture two validated operands without copying either owning handle through another call frame. */
bool num_integer_borrow_pair(const number_t *left, const number_t *right,
                               number_integer_view_t *first, number_integer_view_t *second)
{
    if (!first || !second || first == second)
        return false;
    const number_backend_t *a = num_backend_of(left), *b = num_backend_of(right);
    if (!a || !b || a->kind > NUMBER_I128 || b->kind > NUMBER_I128)
        return false;
    /* Two wide owners need no primitive conversion frame. The same captures remain available
     * to mixed pairs through the general representation dispatch below. */
    if (!a->primitive && !b->primitive) {
        capture_heap_integer_view(left, first);
        capture_heap_integer_view(right, second);
        return true;
    }
    capture_integer_view(left, a, first);
    capture_integer_view(right, b, second);
    return true;
}

/* Shared borrowed descriptors retain the owning GCD's width and scratch policy. */
static number_t gcd_borrowed(const numz_value_t *a, const numz_value_t *b)
{
    size_t na = a->integer.used, nb = b->integer.used;
    if (!na || !nb || a == b)
        return num_integer_from_words(na ? a->integer.words : b->integer.words, na ? na : nb, false);
    if (na == 1 || nb == 1 || (na == 2 && nb <= NUMZ_GCD_PAIR_REMAINDER_WORDS) ||
        (nb == 2 && na <= NUMZ_GCD_PAIR_REMAINDER_WORDS)) {
        uint64_t words[4];
        numz_value_t local = {0};
        numz_init_buffer(&local.integer, words, 4);
        if (!integer_gcd(a, b, &local)) {
            numz_clear(&local.integer);
            return (number_t){0};
        }
        number_t result = num_integer_from_words(local.integer.words, local.integer.used, false);
        numz_clear(&local.integer);
        return result;
    }
    size_t maximum = na > nb ? na : nb, minimum = na < nb ? na : nb;
    uint64_t small_output[16], small_scratch[6 * 17];
    if (maximum <= 16) {
        size_t used = numz_gcd_magnitudes(small_output, a->integer.words, na,
                                          b->integer.words, nb, small_scratch);
        return num_integer_from_words(small_output, used, false);
    }
    size_t scratch = numz_gcd_storage_words(maximum);
    if (scratch == SIZE_MAX || minimum > SIZE_MAX / sizeof(uint64_t) - scratch) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    uint64_t *storage = malloc((minimum + scratch) * sizeof(*storage));
    if (!storage)
        return (number_t){0};
    size_t used = numz_gcd_magnitudes(storage, a->integer.words, na,
                                      b->integer.words, nb, storage + minimum);
    number_t result = num_integer_from_words(storage, used, false);
    free(storage);
    return result;
}

/* Most GCD results fit natively; avoid constructing and discarding an intermediate heap number. */
static number_t integer_gcd_owned(const number_t *left, const number_t *right)
{
    numz_borrow_t left_view, right_view;
    const numz_value_t *a = borrow_integer(left, &left_view), *b = borrow_integer(right, &right_view);
    return gcd_borrowed(a, b);
}

/* Reuse the same GCD implementation when the caller already holds immutable component spans. */
number_t num_integer_gcd_views(const number_integer_view_t *left, const number_integer_view_t *right)
{
    if (!left || !right || (left->count && !left->words) || (right->count && !right->words)) {
        errno = EINVAL;
        return (number_t){0};
    }
    numz_value_t a = {.integer = {.words = (uint64_t *)left->words, .used = left->count,
                                   .capacity = left->count, .sign = left->count ? 1 : 0}};
    numz_value_t b = {.integer = {.words = (uint64_t *)right->words, .used = right->count,
                                   .capacity = right->count, .sign = right->count ? 1 : 0}};
    return gcd_borrowed(&a, &b);
}

/* Only bounded results need primitive selection and owner release; keep that frame off the wide path. */
static __attribute__((noinline)) number_t compact_small_integer(numz_value_t *owner)
{
    const numz_t *value = &owner->integer;
    unsigned __int128 magnitude = value->used ? value->words[0] : 0;
    if (value->used == 2)
        magnitude |= (unsigned __int128)value->words[1] << 64;
    number_kind_t kind = num_primitive_kind(magnitude, value->sign < 0);
    if (kind == NUMBER_INTEGER)
        return num_wrap(owner, &number_numz_backend);
    number_t native = num_primitive_from_bits(kind, value->sign < 0 ? 0 - magnitude : magnitude);
    number_t number = num_wrap(owner, &number_numz_backend);
    numz_destroy_owned_fallback(&number);
    return native;
}

/* The owning module already knows this representation; wide results need no handle decoding or temporary copy. */
static number_t compact_integer(numz_value_t *owner)
{
    return owner->integer.used > 2 ? num_wrap(owner, &number_numz_backend) : compact_small_integer(owner);
}

/* Normalised bounded division fills its final owners directly. The mutable dividend is also the
 * remainder's allocation: no separate remainder copy or quotient capture survives the kernel. */
bool numz_divmod_normalised_owned(const number_integer_view_t *left, const number_integer_view_t *right,
                                    number_round_t rounding, number_t *quotient, number_t *remainder)
{
    size_t na = left->count, nb = right->count, nq = na - nb + 1;
    numz_value_t *q = value_new_adjacent_sized(nq, 0, 0);
    numz_value_t *r = q ? value_new_adjacent_sized(na + 1, 0, 0) : NULL;
    if (!r) {
        value_free(q);
        return false;
    }
    memcpy(r->integer.words, left->words, na * sizeof(uint64_t));
    r->integer.words[na] = 0;
    numz_divide_normalised(q->integer.words, r->integer.words, na, right->words, nb);
    /* A normalised divisor leaves at most one unused high quotient word. The admitted
     * length difference also proves that its remaining magnitude has at least three words. */
    nq -= q->integer.words[nq - 1] == 0;
    size_t nr = nb;
    while (nr && !r->integer.words[nr - 1]) --nr;
    bool negative = left->negative != right->negative, remainder_negative = left->negative;
    if (nr && ((rounding == NUMBER_FLOOR && negative) || (rounding == NUMBER_CEILING && !negative))) {
        /* A normalised divisor bounds the quotient below 2*B^(na-nb). Incrementing it
         * therefore still fits the na-nb+1 reserved words, including an all-ones carry. */
        nq = numz_words_increment(q->integer.words, q->integer.words, nq);
        nr = numz_words_sub_magnitude(r->integer.words, right->words, r->integer.words, nb, nr);
        remainder_negative = right->negative != (rounding == NUMBER_CEILING);
    }
    q->integer.used = nq;
    q->integer.sign = negative ? -1 : 1;
    r->integer.used = nr;
    r->integer.sign = nr ? remainder_negative ? -1 : 1 : 0;
    *quotient = num_wrap(q, &number_numz_backend);
    *remainder = compact_integer(r);
    return true;
}

/* One final allocation retains the exact product while the signed sum overwrites only its own span. */
int numz_accumulate_owned(const number_t *accumulator, const number_t *left, const number_t *right,
                           bool subtract, number_t *result)
{
    numz_borrow_t views[3];
    const numz_value_t *a = borrow_integer(accumulator, views);
    const numz_value_t *b = borrow_integer(left, views + 1), *c = borrow_integer(right, views + 2);
    size_t product;
    if (__builtin_add_overflow(b->integer.used, c->integer.used, &product)) {
        errno = EOVERFLOW;
        *result = (number_t){0};
        return -1;
    }
    size_t count = a->integer.used > product ? a->integer.used : product;
    if (count <= 2) return 0;
    numz_value_t *output = count == SIZE_MAX ? NULL : value_new_sized(count + 1);
    if (count == SIZE_MAX) errno = EOVERFLOW;
    if (output && (!value_mul(b, c, output) ||
                  !(subtract ? value_sub(a, output, output) : value_add(a, output, output)))) {
        value_free(output);
        output = NULL;
    }
    *result = output ? compact_integer(output) : (number_t){0};
    return num_is_valid(*result) ? 1 : -1;
}

/* Complete ownership transfer after native arithmetic, including narrow-result owner release. */
number_t numz_compact_owned(void *owner)
{
    return compact_integer(owner);
}

/* Bounded owning arithmetic keeps magnitudes in registers instead of constructing a reusable payload. */
static __attribute__((noinline)) number_t combine_small_owned(const numz_value_t *left,
                                                              const numz_value_t *right, bool subtract)
{
    const numz_t *a = &left->integer, *b = &right->integer;
    unsigned __int128 first = a->used ? a->words[0] : 0, second = b->used ? b->words[0] : 0;
    if (a->used == 2)
        first |= (unsigned __int128)a->words[1] << 64;
    if (b->used == 2)
        second |= (unsigned __int128)b->words[1] << 64;
    bool negative = a->sign < 0, right_negative = (b->sign < 0) != subtract;
    unsigned __int128 magnitude;
    if (negative == right_negative) {
        magnitude = first + second;
        if (magnitude < first) {
            number_t output;
            numz_owned_triple(&output, (uint64_t)magnitude, (uint64_t)(magnitude >> 64), 1, negative);
            return output;
        }
    } else if (first >= second) {
        magnitude = first - second;
    } else {
        magnitude = second - first;
        negative = right_negative;
    }
    return num_integer_from_u128(magnitude, negative);
}

/* Allocate the final span once, preserving ordinary temporary ownership and exact cancellation. */
static __attribute__((noinline)) number_t combine_integer_owned(const numz_value_t *left,
                                                                const numz_value_t *right, bool subtract)
{
    if (subtract && left == right)
        return num_new();
    size_t count = left->integer.used > right->integer.used ? left->integer.used : right->integer.used;
    if (count <= 2)
        return combine_small_owned(left, right, subtract);
    numz_value_t *output = value_new_sized(count + 1);
    if (!output)
        return (number_t){0};
    if (!(subtract ? value_sub(left, right, output) : value_add(left, right, output))) {
        value_free(output);
        return (number_t){0};
    }
    return compact_integer(output);
}

/* Native views remain on the mixed path's stack, outside the ordinary heap-only call frame. */
static __attribute__((noinline)) number_t combine_mixed_owned(const number_t *left,
                                                              const number_t *right, bool subtract)
{
    numz_borrow_t left_view, right_view;
    const numz_value_t *a = borrow_integer(left, &left_view), *b = borrow_integer(right, &right_view);
    return combine_integer_owned(a, b, subtract);
}

/* Retain direct portable construction and the complete mixed-input coercion policy. */
number_t numz_add_owned_fallback(const number_t *left, const number_t *right)
{
    if (left->storage[2] == (uintptr_t)&number_numz_backend && right->storage[2] == left->storage[2])
        return combine_integer_owned(integer_payload(left), integer_payload(right), false);
    return combine_mixed_owned(left, right, false);
}

/* Retain portable subtraction and all scoped lifetime bookkeeping. */
number_t numz_sub_owned_fallback(const number_t *left, const number_t *right)
{
    if (left->storage[2] == (uintptr_t)&number_numz_backend && right->storage[2] == left->storage[2])
        return combine_integer_owned(integer_payload(left), integer_payload(right), true);
    return combine_mixed_owned(left, right, true);
}

/* General division uses one borrowed scratch block; only the final residue acquires numerical ownership. */
static __attribute__((noinline)) number_t modulus_long(const numz_t *dividend, const numz_t *modulus)
{
    size_t na = dividend->used, nb = modulus->used;
    if (na > (SIZE_MAX / sizeof(uint64_t) - 3) / 2) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t scratch_count = 2 * na + 3, quotient_count = na - nb + 1;
    uint64_t bounded[512];
    uint64_t *scratch = scratch_count <= 512 ? bounded : malloc(scratch_count * sizeof(*scratch));
    if (!scratch)
        return (number_t){0};
    numz_value_t *output = value_new_sized(nb);
    if (output) {
        size_t count;
        if (modulus->words[nb - 1] >= (UINT64_C(1) << 63)) {
            uint64_t *remainder = scratch + quotient_count;
            memcpy(remainder, dividend->words, na * sizeof(*remainder));
            remainder[na] = 0;
            numz_divide_normalised(scratch, remainder, na, modulus->words, nb);
            count = nb;
            while (count && !remainder[count - 1]) --count;
            copy_words(output->integer.words, remainder, count);
        } else
            (void)numz_divide_magnitudes(scratch, output->integer.words, dividend->words, na,
                                           modulus->words, nb, scratch + quotient_count, &count);
        if (count && dividend->sign < 0)
            count = numz_words_sub_magnitude(output->integer.words, modulus->words,
                                              output->integer.words, nb, count);
        output->integer.used = count;
        output->integer.sign = count != 0;
    }
    if (scratch != bounded)
        free(scratch);
    return output ? compact_integer(output) : (number_t){0};
}

/* Short residues stay in registers; a same-width normalised divisor needs at most one subtraction. */
static number_t modulus_borrowed(const numz_t *a, const numz_t *b)
{
    if (!b->used) {
        errno = EDOM;
        return (number_t){0};
    }
    if (!a->used)
        return num_new();
    if (b->used == 1) {
        uint64_t divisor = b->words[0];
        uint64_t rest = a->used == 1 ? a->words[0] % divisor :
                                      numz_remainder_word(a->words, a->used, divisor);
        return num_integer_from_u128(rest && a->sign < 0 ? divisor - rest : rest, false);
    }
    if (b->used == 2) {
        unsigned __int128 divisor = ((unsigned __int128)b->words[1] << 64) | b->words[0];
        unsigned __int128 rest = numz_remainder_pair(a->words, a->used, divisor);
        return num_integer_from_u128(rest && a->sign < 0 ? divisor - rest : rest, false);
    }
    int order = compare_magnitude(a, b);
    if (!order)
        return num_new();
    if (order < 0 && a->sign > 0)
        return num_integer_from_words(a->words, a->used, false);
    if (order > 0 && (a->used != b->used || !(b->words[b->used - 1] >> 63)))
        return modulus_long(a, b);
    numz_value_t *output = value_new_sized(b->used);
    if (!output)
        return (number_t){0};
    size_t count;
    if (order < 0) {
        count = numz_words_sub_magnitude(output->integer.words, b->words, a->words, b->used, a->used);
    } else {
        count = numz_words_sub_magnitude(output->integer.words, a->words, b->words, a->used, b->used);
        if (count && a->sign < 0)
            count = numz_words_sub_magnitude(output->integer.words, b->words, output->integer.words, b->used, count);
    }
    output->integer.used = count;
    output->integer.sign = count != 0;
    return compact_integer(output);
}

/* Primitive coercion scratch stays outside the homogeneous heap entry's frame. */
static __attribute__((noinline)) number_t modulus_mixed_owned(number_t number, number_t modulus)
{
    numz_borrow_t number_view, modulus_view;
    const numz_t *a = &borrow_integer(&number, &number_view)->integer;
    const numz_t *b = &borrow_integer(&modulus, &modulus_view)->integer;
    return modulus_borrowed(a, b);
}

/* Existing heap magnitudes need no coercion, temporary descriptors or repeated representation dispatch. */
number_t numz_mod_owned(number_t number, number_t modulus)
{
    if (number.storage[2] == (uintptr_t)&number_numz_backend && modulus.storage[2] == number.storage[2])
        return modulus_borrowed(&integer_payload(&number)->integer, &integer_payload(&modulus)->integer);
    return modulus_mixed_owned(number, modulus);
}

/* Wider pairs retain the established exact operations, outside the bounded magnitude path's call frame. */
static __attribute__((noinline)) number_t lcm_large_owned(number_t left, number_t right)
{
    number_t gcd = num_gcd(left, right), quotient = {0}, remainder = {0};
    if (!num_is_valid(gcd) || num_divmod(left, gcd, &quotient, &remainder) != 0) {
        num_destroy(&gcd);
        return (number_t){0};
    }
    number_t product = num_mul(quotient, right), result = num_abs(product);
    num_destroy(&product);
    num_destroy(&gcd);
    num_destroy(&quotient);
    num_destroy(&remainder);
    return result;
}

/* Native cofactors and borrowed spans avoid quotient, remainder and signed-product owners. */
number_t numz_lcm_owned(number_t left, number_t right)
{
    numz_borrow_t left_view, right_view;
    const numz_t *a = &borrow_integer(&left, &left_view)->integer;
    const numz_t *b = &borrow_integer(&right, &right_view)->integer;
    if (!a->used || !b->used)
        return num_new();
    if (a->used == 1 || b->used == 1) {
        const numz_t *large = a->used == 1 ? b : a;
        uint64_t small = a->used == 1 ? a->words[0] : b->words[0];
        uint64_t gcd = numz_gcd_span_word(large->words, large->used, small), factor = small / gcd;
        if (large->used == 1)
            return num_integer_from_u128((unsigned __int128)large->words[0] * factor, false);
        if (factor == 1)
            return num_integer_from_words(large->words, large->used, false);
        numz_value_t *output = value_new_sized(large->used + 1);
        if (!output)
            return (number_t){0};
        uint64_t high = numz_words_mul_word(output->integer.words, large->words, large->used, factor);
        output->integer.used = large->used + (high != 0);
        output->integer.sign = 1;
        return compact_integer(output);
    }
    if (a->used == 2 && b->used == 2) {
        numz_gcd_pair_t gcd = numz_gcd_pair(a->words[0], a->words[1], b->words[0], b->words[1]);
        unsigned __int128 divisor = ((unsigned __int128)gcd.high << 64) | gcd.low;
        unsigned __int128 magnitude = ((unsigned __int128)a->words[1] << 64) | a->words[0];
        unsigned __int128 quotient = divisor == 1 ? magnitude : magnitude / divisor;
        uint64_t reduced[] = {(uint64_t)quotient, (uint64_t)(quotient >> 64)}, product[4];
        size_t count;
        if (reduced[1])
            count = numz_words_mul_pair(product, reduced, b->words) ? 4 : 3;
        else
            count = 2 + (numz_words_mul_word(product, b->words, 2, reduced[0]) != 0);
        return num_integer_from_words(product, count, false);
    }
    return lcm_large_owned(left, right);
}

/* Preserve exact sign changes, narrow results and scoped ownership for both concrete backends. */
number_t numz_complement_fallback(number_t number)
{
    const numz_t *input = &integer_payload(&number)->integer;
    bool subtract = input->sign < 0;
    if (input->used <= 2) {
        unsigned __int128 magnitude = input->used ? input->words[0] : 0;
        if (input->used == 2)
            magnitude |= (unsigned __int128)input->words[1] << 64;
        if (subtract || magnitude != ~(unsigned __int128)0)
            return num_integer_from_u128(subtract ? magnitude - 1 : magnitude + 1, !subtract);
        const uint64_t carry[] = {0, 0, 1};
        return num_integer_from_words(carry, 3, true);
    }
    size_t count = input->used;
    if (!subtract) {
        bool possible_carry = input->words[count - 1] == UINT64_MAX;
        numz_value_t *output = value_new_sized_signed(count + possible_carry, -1);
        if (!output)
            return (number_t){0};
        output->integer.used = numz_words_increment(output->integer.words, input->words, count);
        return num_wrap(output, &number_numz_backend);
    }
    numz_value_t *output = value_new_sized_signed(count, 1);
    if (!output)
        return (number_t){0};
    output->integer.used = numz_words_decrement(output->integer.words, input->words, count);
    return compact_integer(output);
}

/* Changing a negative two's-complement bit subtracts or adds its weight to the stored magnitude. */
static number_t change_bit_integer(const number_t *number, const numz_t *input, size_t bit_index, unsigned operation)
{
    size_t whole = bit_index / 64;
    uint64_t mask = UINT64_C(1) << (bit_index % 64);
    uint64_t word = whole < input->used ? input->words[whole] : 0;
    bool negative = input->sign < 0;
    if (negative) {
        size_t first = 0;
        while (first < whole && first < input->used && !input->words[first])
            ++first;
        word = ~(word - (first == whole));
    }
    bool set = operation == 2 ? !(word & mask) : operation != 0;
    if (((word & mask) != 0) == set)
        return num_clone(*number);
    if (input->used <= 2 && whole < 2) {
        unsigned __int128 magnitude = input->used ? input->words[0] : 0;
        if (input->used == 2)
            magnitude |= (unsigned __int128)input->words[1] << 64;
        unsigned __int128 bit = (unsigned __int128)mask << (whole * 64), result;
        if (!negative)
            return num_integer_from_u128(set ? magnitude | bit : magnitude & ~bit, false);
        if (set)
            return num_integer_from_u128(magnitude - bit, true);
        if (!__builtin_add_overflow(magnitude, bit, &result))
            return num_integer_from_u128(result, true);
    }
    if (whole >= SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t count = input->used > whole ? input->used : whole + 1;
    bool extend = false;
    if (negative && !set && whole < input->used && (input->words[whole] & (0 - mask)) == 0 - mask) {
        size_t i = whole + 1;
        while (i < input->used && input->words[i] == UINT64_MAX)
            ++i;
        extend = i == input->used;
    }
    numz_value_t *output = value_new_sized(count + extend);
    if (!output)
        return (number_t){0};
    uint64_t *words = output->integer.words;
    copy_words(words, input->words, input->used);
    if (count > input->used)
        memset(words + input->used, 0, (count - input->used) * sizeof(*words));
    if (negative) {
        uint64_t carry = mask;
        for (size_t i = whole; carry && i < count; ++i) {
            uint64_t old = words[i], next = set ? old - carry : old + carry;
            words[i] = next;
            carry = set ? old < carry : next < old;
        }
        if (carry)
            words[count++] = carry;
    } else {
        words[whole] = set ? words[whole] | mask : words[whole] & ~mask;
    }
    while (count && !words[count - 1])
        --count;
    output->integer.used = count;
    output->integer.sign = count ? (negative ? -1 : 1) : 0;
    return compact_integer(output);
}

/* A proved heap handle needs no primitive view or repeated kind/validity checks. */
number_t numz_change_bit_heap_owned(number_t number, size_t bit_index, bool set)
{
    return change_bit_integer(&number, &integer_payload(&number)->integer, bit_index, set);
}

/* Only a genuinely widened primitive result needs a stack magnitude descriptor. */
static __attribute__((noinline)) number_t change_bit_primitive_wide(number_t number, size_t bit_index, bool set)
{
    numz_borrow_t view;
    return change_bit_integer(&number, &borrow_integer(&number, &view)->integer, bit_index, set);
}

/* Primitive bit patterns use their concrete decoder, preserving infinite sign extension without a boxed view. */
static number_t change_bit_primitive(number_t number, const number_backend_t *backend,
                                      size_t bit_index, unsigned operation)
{
    unsigned __int128 bits = backend->native_bits(&number);
    bool negative = backend->primitive_signed && (__int128)bits < 0;
    if (bit_index >= 128) {
        bool set = operation == 2 ? !negative : operation != 0;
        return set == negative ? number : change_bit_primitive_wide(number, bit_index, set);
    }
    unsigned __int128 mask = (unsigned __int128)1 << bit_index;
    unsigned __int128 changed = operation == 2 ? bits ^ mask : operation ? bits | mask : bits & ~mask;
    if (changed == bits)
        return number;
    if (negative && !changed) {
        const uint64_t magnitude[] = {0, 0, 1};
        return num_integer_from_words(magnitude, 3, true);
    }
    return num_integer_from_u128(negative ? 0 - changed : changed, negative);
}

/* Validate the concrete source once before selecting its native-pattern or borrowed-span update. */
number_t numz_change_bit_fallback(number_t number, size_t bit_index, bool set)
{
    if (!num_is_valid(number))
        return (number_t){0};
    const number_backend_t *backend = num_backend_of(&number);
    if (backend->kind > NUMBER_I128) {
        errno = EDOM;
        return (number_t){0};
    }
    return backend->primitive ? change_bit_primitive(number, backend, bit_index, set) :
                               numz_change_bit_heap_owned(number, bit_index, set);
}

/* Capture the original bit in the owning implementation without constructing a second public view. */
#if defined(MARS_NUMZ_BITS_VALUE_NATIVE)
number_t numz_toggle_bit_fallback(number_t number, size_t bit_index)
#else
number_t numz_toggle_bit_owned(number_t number, size_t bit_index)
#endif
{
    if (!num_is_valid(number))
        return (number_t){0};
    const number_backend_t *backend = num_backend_of(&number);
    if (backend->kind > NUMBER_I128) {
        errno = EDOM;
        return (number_t){0};
    }
    if (!backend->primitive)
        return change_bit_integer(&number, &integer_payload(&number)->integer, bit_index, 2);
    return change_bit_primitive(number, backend, bit_index, 2);
}

#if !defined(MARS_NUMZ_BITS_VALUE_NATIVE)
/* Portable bit updates share the complete transactional ownership and compaction implementation. */
number_t numz_change_bit_owned(number_t number, size_t bit_index, bool set)
{
    return numz_change_bit_fallback(number, bit_index, set);
}
#endif

/* Shift one borrowed magnitude into the final owner, without an intermediate view or word-array allocation. */
/* Up to four low zero words need only bounded stores, without a general string-fill setup. */
static void clear_shift_prefix(uint64_t *words, size_t count)
{
    if (count > 4)
        memset(words, 0, count * sizeof(*words));
    else if (count > 2) {
        memset(words, 0, 2 * sizeof(*words));
        memset(words + count - 2, 0, 2 * sizeof(*words));
    }
    else {
        if (count)
            words[0] = 0;
        if (count == 2)
            words[1] = 0;
    }
}

static number_t shift_magnitude(const numz_t *input, unsigned long distance, bool left)
{
    if (!input->used)
        return num_new();
    size_t whole = distance / 64;
    unsigned rest = (unsigned)(distance % 64);
    bool negative = input->sign < 0;
    size_t count;
    bool discarded = false;
    uint64_t carry = 0;
    if (left) {
        carry = rest ? input->words[input->used - 1] >> (64 - rest) : 0;
        if (whole > SIZE_MAX / sizeof(uint64_t) - (carry != 0) ||
            input->used > SIZE_MAX / sizeof(uint64_t) - whole - (carry != 0)) {
            errno = EOVERFLOW;
            return (number_t){0};
        }
        count = input->used + whole + (carry != 0);
    } else {
        if (whole >= input->used)
            return num_create_from_long(negative ? -1 : 0);
        count = input->used - whole;
        if (negative) {
            for (size_t i = 0; i < whole && !discarded; ++i)
                discarded = input->words[i] != 0;
            discarded |= rest && (input->words[whole] << (64 - rest)) != 0;
        }
        if (count <= 2) {
            unsigned __int128 magnitude = input->words[whole];
            if (count == 2)
                magnitude |= (unsigned __int128)input->words[whole + 1] << 64;
            magnitude >>= rest;
            if (!discarded || magnitude != ~(unsigned __int128)0)
                return num_integer_from_u128(magnitude + discarded, negative);
        }
    }
    /* A whole-word negative division may round an all-ones quotient into an extra word. */
    bool extend = false;
    if (!left && discarded && !rest) {
        size_t i = whole;
        while (i < input->used && input->words[i] == UINT64_MAX)
            ++i;
        extend = i == input->used;
    }
    numz_value_t *output = value_new_sized(count + extend);
    if (!output)
        return (number_t){0};
    uint64_t *words = output->integer.words;
    if (left) {
        clear_shift_prefix(words, whole);
        if (rest)
            numz_shift_left_words(words + whole, input->words, input->used, rest);
        else
            copy_words(words + whole, input->words, input->used);
        if (carry)
            words[count - 1] = carry;
    } else {
        if (rest)
            numz_shift_right_words_discard(words, input->words + whole, count, rest);
        else
            copy_words(words, input->words + whole, count);
        uint64_t increment = discarded;
        for (size_t i = 0; increment && i < count; ++i) {
            ++words[i];
            increment = words[i] == 0;
        }
        if (increment)
            words[count++] = increment;
        while (count && !words[count - 1])
            --count;
    }
    output->integer.used = count;
    output->integer.sign = count ? input->sign : 0;
    return compact_integer(output);
}

/* Primitive methods already know the magnitude and result width; allocate only its final promoted span. */
#if defined(MARS_NUMZ_SHIFT_VALUE_NATIVE)
number_t numz_shift_promoted_fallback(unsigned __int128 magnitude, unsigned long distance, bool negative)
#else
number_t numz_shift_promoted(unsigned __int128 magnitude, unsigned long distance, bool negative)
#endif
{
    uint64_t low = (uint64_t)magnitude, high = (uint64_t)(magnitude >> 64);
    size_t whole = distance / 64, used = high ? 2 : 1;
    unsigned rest = (unsigned)(distance % 64);
    uint64_t top = high ? high : low, carry = rest ? top >> (64 - rest) : 0;
    size_t tail = used + (carry != 0);
    if (whole > (SIZE_MAX - sizeof(numz_value_t)) / sizeof(uint64_t) - tail) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t count = whole + tail;
    numz_value_t *output = value_new_sized_signed(count, negative ? -1 : 1);
    if (!output)
        return (number_t){0};
    uint64_t *words = output->integer.words;
    clear_shift_prefix(words, whole);
    words[whole] = low << rest;
    if (high)
        words[whole + 1] = (high << rest) | (rest ? low >> (64 - rest) : 0);
    if (carry)
        words[count - 1] = carry;
    return num_wrap(output, &number_numz_backend);
}

/* Primitive promotion needs a bounded borrowed view; concrete heap callbacks bypass this frame. */
number_t numz_shift_owned(number_t number, unsigned long distance, bool left)
{
    if (!num_is_valid(number))
        return (number_t){0};
    numz_borrow_t view;
    const numz_t *input = &borrow_integer(&number, &view)->integer;
    return shift_magnitude(input, distance, left);
}

/* Keep every intermediate power in two disjoint buffers, publishing one final owner. */
number_t numz_power_unsigned_owned(number_t base, unsigned long power)
{
    numz_borrow_t a_view;
    const numz_t *a = &borrow_integer(&base, &a_view)->integer;
    if (!power)
        return num_create_from_long(1);
    if (!a->used)
        return num_new();
    bool odd = power & 1;
    if (a->used == 1 && a->words[0] == 1)
        return num_create_from_long(a->sign < 0 && odd ? -1 : 1);
    if (power == 1)
        return num_clone(base);
    if (power == 2)
        return num_mul(base, base);
    size_t bits = (a->used - 1) * 64 + 64 - (unsigned)__builtin_clzll(a->words[a->used - 1]);
    if (power > (SIZE_MAX - 63) / bits) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    if (bits * power <= 128) {
        unsigned __int128 magnitude = a->words[0], factor = magnitude;
        unsigned top = 63 - (unsigned)__builtin_clzl(power);
        for (unsigned bit = top; bit; --bit) {
            magnitude *= magnitude;
            if ((power >> (bit - 1)) & 1)
                magnitude *= factor;
        }
        return num_integer_from_u128(magnitude, a->sign < 0 && odd);
    }
    size_t capacity = (bits * power + 63) / 64 + 1;
    size_t square = numz_square_workspace_words(capacity);
    size_t multiply = numz_multiply_workspace_words(capacity, capacity);
    size_t work = square > multiply ? square : multiply;
    if (work == SIZE_MAX || capacity > SIZE_MAX / sizeof(uint64_t) - work) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t needed = capacity + work;
    uint64_t small[512];
    uint64_t *scratch = needed <= sizeof(small) / sizeof(*small) ? small : malloc(needed * sizeof(*scratch));
    if (!scratch)
        return (number_t){0};
    numz_value_t *output = value_new_sized(capacity);
    if (!output) {
        if (scratch != small)
            free(scratch);
        return (number_t){0};
    }
    output->integer.used = numz_power_words(output->integer.words, a->words, a->used, power,
                                             scratch, scratch + capacity);
    output->integer.sign = a->sign < 0 && odd ? -1 : 1;
    if (scratch != small)
        free(scratch);
    return compact_integer(output);
}

/* Decode a borrowed exponent once; non-unit multiword exponents cannot have addressable results. */
number_t numz_power_owned(number_t base, number_t exponent)
{
    numz_borrow_t e_view;
    const numz_t *e = &borrow_integer(&exponent, &e_view)->integer;
    if (e->used <= 1)
        return numz_power_unsigned_owned(base, e->used ? e->words[0] : 0);
    numz_borrow_t a_view;
    const numz_t *a = &borrow_integer(&base, &a_view)->integer;
    if (!a->used)
        return num_new();
    if (a->used == 1 && a->words[0] == 1)
        return num_create_from_long(a->sign < 0 && (e->words[0] & 1) ? -1 : 1);
    errno = EOVERFLOW;
    return (number_t){0};
}

/* Borrow all concrete integer representations and allocate only a final modular-power owner. */
number_t numz_powmod_odd_owned(number_t base, number_t exponent, number_t modulus)
{
    numz_borrow_t a_view, e_view, m_view;
    const numz_t *a = &borrow_integer(&base, &a_view)->integer;
    const numz_t *e = &borrow_integer(&exponent, &e_view)->integer;
    const numz_t *m = &borrow_integer(&modulus, &m_view)->integer;
    if (m->used == 1 && m->words[0] == 1)
        return num_create_from_long(0);
    if (!e->used)
        return num_create_from_long(1);
    if (!a->used)
        return num_create_from_long(0);
    if (m->used == 1) {
        uint64_t divisor = m->words[0];
        uint64_t residue = a->used == 1 && a->words[0] < divisor ? a->words[0] :
                                                                   numz_remainder_word(a->words, a->used, divisor);
        if (residue && a->sign < 0)
            residue = divisor - residue;
        residue = numz_powmod_word_odd(residue, e->words, e->used, divisor);
        return num_integer_from_u128(residue, false);
    }
    size_t scratch = numz_powmod_storage_words(a->used, m->used), limit = SIZE_MAX / sizeof(uint64_t);
    if (scratch == SIZE_MAX || m->used > limit - scratch) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t count = scratch + m->used;
    uint64_t small[192];
    uint64_t *storage = count <= sizeof(small) / sizeof(*small) ? small : malloc(count * sizeof(*storage));
    if (!storage)
        return (number_t){0};
    size_t used = numz_powmod_odd_words(storage, a->words, a->used, a->sign < 0,
                                        e->words, e->used, m->words, m->used, storage + m->used);
    number_t result = num_integer_from_words(storage, used, false);
    if (storage != small)
        free(storage);
    return result;
}

/* Only wide factorials need a product-tree scratch frame and checked owner allocation. */
static __attribute__((noinline)) number_t factorial_large_owned(unsigned long n, unsigned long extra_twos)
{
    size_t bits = 64 - (unsigned)__builtin_clzl(n);
    if (n > (SIZE_MAX - 63) / bits || extra_twos > SIZE_MAX - 63 - n * bits) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t capacity = (n * bits + extra_twos + 63) / 64 + 1;
    size_t work = numz_binomial_storage_words(1, n - 1);
    if (work == SIZE_MAX) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    uint64_t small[512];
    uint64_t *scratch = work <= sizeof(small) / sizeof(*small) ? small : malloc(work * sizeof(*scratch));
    if (!scratch)
        return (number_t){0};
    numz_value_t *output = value_new_sized(capacity);
    if (!output) {
        if (scratch != small)
            free(scratch);
        return (number_t){0};
    }
    output->integer.used = numz_factorial_words(output->integer.words, n, extra_twos, scratch);
    if (output->integer.used == SIZE_MAX) {
        int failure = errno ? errno : EOVERFLOW;
        output->integer.used = 0;
        value_free(output);
        if (scratch != small) free(scratch);
        errno = failure;
        return (number_t){0};
    }
    output->integer.sign = 1;
    if (scratch != small)
        free(scratch);
    return num_wrap(output, &number_numz_backend);
}

/* Native factorials avoid the wide product-tree frame; only the final result owns storage. */
number_t numz_factorial_owned(unsigned long n)
{
    if (n <= 34) {
        unsigned __int128 result = 1;
        for (unsigned long i = 2; i <= n; ++i)
            result *= i;
        return num_integer_from_u128(result, false);
    }
    return factorial_large_owned(n, 0);
}

/* Restore the factorial's and even progression's binary factors in the same final owner. */
number_t numz_even_double_factorial_owned(unsigned long n)
{
    unsigned long half = n / 2;
    if (half <= 28) {
        unsigned __int128 result = 1;
        for (unsigned long i = 2; i <= half; ++i)
            result *= i;
        return num_integer_from_u128(result << half, false);
    }
    return factorial_large_owned(half, half);
}

/* Borrow the upper argument once; all factors and their denominator share one bounded scratch frame. */
number_t numz_binomial_owned(number_t upper, number_t lower)
{
    numz_borrow_t view, lower_view;
    const numz_t *a = &borrow_integer(&upper, &view)->integer;
    const numz_t *b = &borrow_integer(&lower, &lower_view)->integer;
    if (b->sign < 0 || (a->sign >= 0 && compare_magnitude(a, b) < 0))
        return num_create_from_long(0);
    if (!b->used)
        return num_create_from_long(1);
    uint64_t terms = b->words[0];
    bool wide = b->used > 1;
    if (a->sign >= 0) {
        uint64_t borrow = 0, low = 0, high = 0;
        for (size_t i = 0; i < a->used; ++i) {
            uint64_t word = a->words[i], sub = i < b->used ? b->words[i] : 0;
            uint64_t difference = word - sub, next = difference - borrow;
            borrow = (word < sub) | (difference < borrow);
            if (i)
                high |= next;
            else
                low = next;
        }
        if (!high && (wide || low < terms)) {
            terms = low;
            wide = false;
        }
    }
    if (wide || terms > ULONG_MAX) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    if (!terms)
        return num_create_from_long(1);
    bool negative = a->sign < 0 && (terms & 1);
    unsigned long effective = terms;
    if (a->sign < 0 && a->used == 1 && a->words[0] - 1 < effective)
        effective = a->words[0] - 1;
    if (!effective)
        return num_create_from_long(negative ? -1 : 1);
    size_t count = a->used + (a->sign < 0);
    size_t required = numz_binomial_storage_words(count, effective), limit = SIZE_MAX / sizeof(uint64_t);
    if (required == SIZE_MAX || count > limit - required || count * effective > limit - required - count) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    size_t capacity = count * effective, total = required + count + capacity;
    uint64_t small[512];
    uint64_t *storage = total <= sizeof(small) / sizeof(*small) ? small : malloc(total * sizeof(*storage));
    if (!storage)
        return (number_t){0};
    uint64_t *base = storage, *output = base + count, *workspace = output + capacity;
    memcpy(base, a->words, a->used * sizeof(*base));
    if (a->sign < 0) {
        uint64_t carry = terms - 1;
        for (size_t i = 0; i < a->used; ++i) {
            uint64_t word = base[i];
            base[i] = word + carry;
            carry = base[i] < word;
        }
        base[a->used] = carry;
        count -= !carry;
    }
    size_t used = numz_binomial_words(output, base, count, effective, workspace);
    number_t result = num_integer_from_words(output, used, negative);
    if (storage != small)
        free(storage);
    return result;
}

/* Capture a normalised bounded logical magnitude through the common native constructor. */
static number_t bits_short_value(const uint64_t *words, size_t used, bool negative)
{
    unsigned __int128 magnitude = used ? words[0] : 0;
    if (used == 2)
        magnitude |= (unsigned __int128)words[1] << 64;
    return num_integer_from_u128(magnitude, negative);
}

/* A bounded exact result can be constructed without allocating and then discarding an integer owner. */
static __attribute__((noinline)) number_t positive_bits_short(const numz_t *a, const numz_t *b, size_t count,
                                                             numz_positive_bit_method_t method)
{
    uint64_t words[2];
    size_t used = method(words, a->words, a->used < count ? a->used : count,
                         b->words, b->used < count ? b->used : count);
    return bits_short_value(words, used, false);
}

/* The operation has already proved the exact result length and its non-negative sign. */
static number_t positive_bits_owned(const numz_t *a, const numz_t *b, size_t count,
                                     numz_positive_bit_method_t method)
{
    if (count <= 2)
        return positive_bits_short(a, b, count, method);
    numz_value_t *output = value_new_sized_signed(count, 1);
    if (!output)
        return (number_t){0};
    method(output->integer.words, a->words, a->used < count ? a->used : count,
           b->words, b->used < count ? b->used : count);
    return num_wrap(output, &number_numz_backend);
}

static size_t positive_and_count(const numz_t *a, const numz_t *b)
{
    size_t count = a->used < b->used ? a->used : b->used;
    while (count && !(a->words[count - 1] & b->words[count - 1]))
        --count;
    return count;
}

static size_t positive_or_count(const numz_t *a, const numz_t *b)
{
    return a->used > b->used ? a->used : b->used;
}

static size_t positive_xor_count(const numz_t *a, const numz_t *b)
{
    size_t count = a->used > b->used ? a->used : b->used;
    if (a->used == b->used)
        while (count && !(a->words[count - 1] ^ b->words[count - 1]))
            --count;
    return count;
}

/* Exact sign-specific bounds avoid allocating a heap owner for a proved primitive result. */
static __attribute__((noinline)) number_t signed_bits_short(const numz_t *a, const numz_t *b,
                                                            const numz_dense_bit_plan_t *plan)
{
    uint64_t words[3];
    size_t used = plan->general(words, a->words, a->used, b->words, b->used);
    return bits_short_value(words, used, plan->sign < 0);
}

/* Resolve sign cases once, leaving dense tails as ordinary word operations. */
static number_t signed_bits_magnitudes(const numz_t *a, const numz_t *b, number_bitwise_operation_t operation)
{
    bool negative_a = a->sign < 0, negative_b = b->sign < 0;
    const numz_dense_bit_plan_t *plan = &numz_dense_bit_plans[operation][negative_a + 2 * negative_b - 1];
    if (plan->reverse) {
        const numz_t *swap = a;
        a = b;
        b = swap;
    }
    const size_t widths[] = {
        [NUMZ_BIT_WIDTH_MAXIMUM] = a->used > b->used ? a->used : b->used,
        [NUMZ_BIT_WIDTH_LEFT]    = a->used,
        [NUMZ_BIT_WIDTH_RIGHT]   = b->used,
        [NUMZ_BIT_WIDTH_MINIMUM] = a->used < b->used ? a->used : b->used,
    };
    size_t count = widths[plan->width], capacity = count + plan->extra;
    bool dense = count && count <= a->used && count <= b->used &&
                 (a->sign >= 0 || a->words[0]) && (b->sign >= 0 || b->words[0]);
    if (capacity <= 2)
        return signed_bits_short(a, b, plan);
    numz_value_t *output = value_new_sized_signed(capacity, plan->sign);
    if (!output)
        return (number_t){0};
    output->integer.used = dense ? plan->method(output->integer.words, a->words, count, b->words, count) :
                                  plan->general(output->integer.words, a->words, a->used, b->words, b->used);
    if (output->integer.used > 2)
        return num_wrap(output, &number_numz_backend);
    return compact_integer(output);
}

/* Mixed concrete inputs and owning callbacks share the same logical result and capacity policy. */
static number_t bitwise_magnitudes(const numz_t *a, const numz_t *b, number_bitwise_operation_t operation)
{
    static size_t (*const positive[NUMBER_BITWISE_COUNT])(const numz_t *, const numz_t *) = {
        [NUMBER_BITWISE_AND] = positive_and_count,
        [NUMBER_BITWISE_OR]  = positive_or_count,
        [NUMBER_BITWISE_XOR] = positive_xor_count,
    };
    if (a->sign >= 0 && b->sign >= 0)
        return positive_bits_owned(a, b, positive[operation](a, b), numz_positive_bit_methods[operation].general);
    return signed_bits_magnitudes(a, b, operation);
}

/* Known heap inputs need no temporary mixed-concrete views. */
number_t numz_bitwise_signed_handles(const number_t *left, const number_t *right,
                                      number_bitwise_operation_t operation)
{
    return signed_bits_magnitudes(&integer_payload(left)->integer, &integer_payload(right)->integer, operation);
}

#if !defined(MARS_NUMZ_BITS_VALUE_NATIVE)
/* Concrete owning columns borrow their known magnitudes without repeating common-type selection. */
number_t numz_and_owned(const number_t *left, const number_t *right)
{
    const numz_t *a = &integer_payload(left)->integer, *b = &integer_payload(right)->integer;
    if (a->sign < 0 || b->sign < 0)
        return numz_bitwise_signed_handles(left, right, NUMBER_BITWISE_AND);
    return positive_bits_owned(a, b, positive_and_count(a, b), numz_bitwise_positive_and);
}

/* Inclusive disjunction uses the already-proved positive length or the shared signed policy. */
number_t numz_or_owned(const number_t *left, const number_t *right)
{
    const numz_t *a = &integer_payload(left)->integer, *b = &integer_payload(right)->integer;
    if (a->sign < 0 || b->sign < 0)
        return numz_bitwise_signed_handles(left, right, NUMBER_BITWISE_OR);
    return positive_bits_owned(a, b, positive_or_count(a, b), numz_bitwise_positive_or);
}

/* Exclusive disjunction determines leading cancellation before constructing its independent result. */
number_t numz_xor_owned(const number_t *left, const number_t *right)
{
    const numz_t *a = &integer_payload(left)->integer, *b = &integer_payload(right)->integer;
    if (a->sign < 0 || b->sign < 0)
        return numz_bitwise_signed_handles(left, right, NUMBER_BITWISE_XOR);
    return positive_bits_owned(a, b, positive_xor_count(a, b), numz_bitwise_positive_xor);
}
#endif

/* Only primitive pairs requiring arbitrary-width coercion need two addressed magnitude views. */
static __attribute__((noinline)) number_t bits_primitive_pair(const number_t *left, const number_t *right,
                                                              number_bitwise_operation_t operation)
{
    numz_borrow_t left_view, right_view;
    const numz_t *a = &borrow_integer(left, &left_view)->integer;
    const numz_t *b = &borrow_integer(right, &right_view)->integer;
    return bitwise_magnitudes(a, b, operation);
}

/* Bounded logical results need only the low 128 two's-complement bits of an arbitrary-width input. */
static unsigned __int128 bits_low_pair(const numz_t *value)
{
    unsigned __int128 magnitude = value->used ? value->words[0] : 0;
    if (value->used > 1)
        magnitude |= (unsigned __int128)value->words[1] << 64;
    return value->sign < 0 ? 0 - magnitude : magnitude;
}

/* A non-negative primitive bounds every bit that can survive conjunction. */
static number_t bits_bounded_and(const numz_t *heap, const numz_t *primitive)
{
    return num_integer_from_u128(bits_low_pair(heap) & bits_low_pair(primitive), false);
}

/* A negative primitive supplies every high one bit, bounding the negative disjunction magnitude. */
static number_t bits_bounded_or(const numz_t *heap, const numz_t *primitive)
{
    return num_integer_from_u128(0 - (bits_low_pair(heap) | bits_low_pair(primitive)), true);
}

/* Logical operations commute, so one known heap input and one borrowed primitive share one small frame. */
#if defined(MARS_NUMZ_BITS_VALUE_NATIVE)
number_t numz_bitwise_handles_fallback(const number_t *left, const number_t *right,
                                        number_bitwise_operation_t operation)
#else
number_t numz_bitwise_handles(const number_t *left, const number_t *right,
                               number_bitwise_operation_t operation)
#endif
{
    if (num_backend_of(left)->primitive) {
        if (num_backend_of(right)->primitive)
            return bits_primitive_pair(left, right, operation);
        const number_t *swap = left;
        left = right;
        right = swap;
    }
    numz_borrow_t view;
    const numz_t *a = &integer_payload(left)->integer;
    if (!num_backend_of(right)->primitive)
        return bitwise_magnitudes(a, &integer_payload(right)->integer, operation);
    const numz_value_t *small = borrow_integer(right, &view);
    static number_t (*const bounded[NUMBER_BITWISE_COUNT][2])(const numz_t *, const numz_t *) = {
        [NUMBER_BITWISE_AND] = {bits_bounded_and, NULL           },
        [NUMBER_BITWISE_OR]  = {NULL,             bits_bounded_or},
        [NUMBER_BITWISE_XOR] = {NULL,             NULL           },
    };
    if (bounded[operation][small->integer.sign < 0])
        return bounded[operation][small->integer.sign < 0](a, &small->integer);
    /* A callback borrows this stack descriptor for this call only; it never owns or releases either input. */
    const number_t borrowed = {{(uintptr_t)small, 0, (uintptr_t)&number_numz_backend}};
    return number_numz_backend.owned_bitwise[operation](left, &borrowed);
}

/* Import a proved normalised magnitude directly, without constructing and replacing a temporary zero. */
#if defined(MARS_NUMZ_SIGN_NATIVE)
number_t numz_owned_words_fallback(const uint64_t *words, size_t count, bool negative)
#else
number_t numz_owned_words(const uint64_t *words, size_t count, bool negative)
#endif
{
    numz_value_t *output = value_new_sized_signed(count, negative ? -1 : 1);
    if (!output)
        return (number_t){0};
    copy_words(output->integer.words, words, count);
    return num_wrap(output, &number_numz_backend);
}

/* Proved native overflow fills the final independent allocation once, retaining ordinary temporary scopes. */
number_t numz_product_u128_owned_fallback(unsigned __int128 left, unsigned __int128 right, bool negative)
{
    numz_value_t *output = value_new_sized_signed(4, negative ? -1 : 1);
    if (!output)
        return (number_t){0};
    const uint64_t a[2] = {(uint64_t)left, (uint64_t)(left >> 64)};
    const uint64_t b[2] = {(uint64_t)right, (uint64_t)(right >> 64)};
    uint64_t high = numz_words_mul_pair(output->integer.words, a, b);
    output->integer.used -= high == 0;
    return num_wrap(output, &number_numz_backend);
}

/* Negative pairs share one final owner for primitive promotions and existing heap copies. */
#if defined(MARS_NUMZ_PAIR_NATIVE)
number_t *numz_owned_negative_pair_fallback(number_t *result, uint64_t low, uint64_t high)
#else
number_t *numz_owned_negative_pair(number_t *result, uint64_t low, uint64_t high)
#endif
{
    numz_value_t *owner = value_new_sized_signed(2, -1);
    if (owner) {
        owner->integer.words[0] = low;
        owner->integer.words[1] = high;
    }
    result->storage[0] = (uintptr_t)owner;
    result->storage[1] = 0;
    result->storage[2] = owner ? (uintptr_t)&number_numz_backend : 0;
    return result;
}

/* Capture a checked three-word result directly, without re-entering arithmetic or borrowing temporary handles. */
number_t *numz_owned_triple(number_t *result, uint64_t low, uint64_t middle, uint64_t high, bool negative)
{
    numz_value_t *owner = value_new_sized_signed(3, negative ? -1 : 1);
    if (owner) {
        owner->integer.words[0] = low;
        owner->integer.words[1] = middle;
        owner->integer.words[2] = high;
    }
    result->storage[0] = (uintptr_t)owner;
    result->storage[1] = 0;
    result->storage[2] = owner ? (uintptr_t)&number_numz_backend : 0;
    return result;
}

/* Let the sequence kernel fill its final owning allocation without a temporary-result copy. */
number_t numz_fibonacci_owned(unsigned long n)
{
    size_t capacity = numz_fibonacci_storage_words(n);
    numz_value_t *output = value_new_sized(capacity);
    if (!output)
        return (number_t){0};
    size_t count = numz_fibonacci_words(n, output->integer.words);
    if (!count) {
        value_free(output);
        return (number_t){0};
    }
    output->integer.used = count;
    output->integer.sign = 1;
    return num_wrap(output, &number_numz_backend);
}

/* Proved wide exact quotients write directly to their one unpublished persistent allocation. */
#if defined(MARS_NUMZ_EXACT_VALUE_NATIVE)
number_t numz_divexact_span_owned_fallback(const number_integer_view_t *left,
                                           const number_integer_view_t *right)
#else
number_t numz_divexact_span_owned(const number_integer_view_t *left, const number_integer_view_t *right)
#endif
{
    size_t capacity = left->count - right->count + 2;
    int sign = left->negative != right->negative ? -1 : 1;
    numz_value_t *output = value_new_sized_signed(capacity, sign);
    if (!output)
        return (number_t){0};
    size_t count = numz_divexact_words(output->integer.words, left, right);
    if (!count) {
        int failure = errno;
        value_free(output);
        errno = failure;
        return (number_t){0};
    }
    output->integer.used = count;
    return num_wrap(output, &number_numz_backend);
}

/* Complete bounded arithmetic before materialising its only persistent owner. */
static __attribute__((noinline)) bool binary_temporary(const numz_value_t *a, const numz_value_t *b,
                                                       number_t *result,
                                                       bool (*operation)(const void *, const void *, void *))
{
    uint64_t words[64];
    numz_value_t local = {0};
    numz_init_buffer(&local.integer, words, sizeof(words) / sizeof(*words));
    bool ok = operation(a, b, &local);
    number_t captured = ok ? num_integer_from_words(local.integer.words, local.integer.used,
                                                      local.integer.sign < 0) : (number_t){0};
    numz_clear(&local.integer);
    if (!num_is_valid(captured))
        return false;
    *result = captured;
    return true;
}

/* Borrow native bits and caller-owned bounded destinations, retaining existing wide-owner and arena policies. */
bool numz_binary_handles(const number_t *left, const number_t *right, number_t *result,
                         number_integer_operation_t operation)
{
    static bool (*const operations[NUMBER_INTEGER_OPERATION_COUNT])(const void *, const void *, void *) = {
        [NUMBER_ADD]      = integer_add,
        [NUMBER_SUBTRACT] = integer_sub,
        [NUMBER_MULTIPLY] = numz_multiply_values,
        [NUMBER_GCD]      = integer_gcd,
    };
    numz_borrow_t left_view, right_view;
    const numz_value_t *a = borrow_integer(left, &left_view), *b = borrow_integer(right, &right_view);
    if (!num_backend_of(result)->primitive)
        return operations[operation](a, b, num_payload(result));
    if (num_backend_of(left)->primitive && num_backend_of(right)->primitive) {
        /* Native promotion needs at most four digits and cannot grow this borrowed span. */
        uint64_t words[4];
        numz_value_t local = {0};
        numz_init_buffer(&local.integer, words, 4);
        if (!operations[operation](a, b, &local))
            return false;
        number_t captured = num_integer_from_words(local.integer.words, local.integer.used, local.integer.sign < 0);
        if (!num_is_valid(captured))
            return false;
        *result = captured;
        return true;
    }
    if (a->integer.used <= 8 && b->integer.used <= 8)
        return binary_temporary(a, b, result, operations[operation]);
    number_t temporary = integer_new();
    if (!num_is_valid(temporary) || !operations[operation](a, b, num_payload(&temporary))) {
        numz_destroy_owned_fallback(&temporary);
        return false;
    }
    *result = compact_integer(integer_payload(&temporary));
    return true;
}

/* Caller-owned quotient/remainder descriptors retain bounded workspace until both results are captured. */
static __attribute__((noinline)) bool divide_temporary_views(const numz_value_t *dividend, const numz_value_t *divisor,
                                                            number_t *quotient, number_t *remainder)
{
    /* Up to32-word operands use normalised division: na output words plus na+nb+2 scratch words.
     * Keep two spare digits for the short-divisor paths and capture only the finished significant spans. */
    uint64_t quotient_words[100], remainder_words[32];
    numz_value_t q = {0}, r = {0};
    numz_init_buffer(&q.integer, quotient_words, sizeof(quotient_words) / sizeof(*quotient_words));
    numz_init_buffer(&r.integer, remainder_words, sizeof(remainder_words) / sizeof(*remainder_words));
    if (!value_divmod(dividend, divisor, &q, &r)) {
        numz_clear(&q.integer);
        numz_clear(&r.integer);
        return false;
    }
    number_t q_value = num_integer_from_words(q.integer.words, q.integer.used, q.integer.sign < 0);
    number_t r_value = num_is_valid(q_value)
                           ? num_integer_from_words(r.integer.words, r.integer.used, r.integer.sign < 0)
                           : (number_t){0};
    numz_clear(&q.integer);
    numz_clear(&r.integer);
    if (!num_is_valid(q_value) || !num_is_valid(r_value)) {
        num_destroy(&q_value);
        return false;
    }
    *quotient = q_value;
    *remainder = r_value;
    return true;
}

/* Preserve transactional division, borrowing native workspace before materialising any required wide owner. */
bool numz_divmod_handles(const number_t *dividend, const number_t *divisor,
                         number_t *quotient, number_t *remainder)
{
    numz_borrow_t left_view, right_view;
    const numz_value_t *a = borrow_integer(dividend, &left_view), *b = borrow_integer(divisor, &right_view);
    bool native_q = num_backend_of(quotient)->primitive, native_r = num_backend_of(remainder)->primitive;
    if (native_q && native_r && a->integer.used <= 32 && b->integer.used <= 32)
        return divide_temporary_views(a, b, quotient, remainder);
    number_t q = native_q ? integer_new() : (number_t){0};
    number_t r = native_r ? integer_new() : (number_t){0};
    if ((native_q && !num_is_valid(q)) || (native_r && !num_is_valid(r))) {
        numz_destroy_owned_fallback(&q);
        numz_destroy_owned_fallback(&r);
        return false;
    }
    bool ok = value_divmod(a, b, native_q ? num_payload(&q) : num_payload(quotient),
                           native_r ? num_payload(&r) : num_payload(remainder));
    if (ok) {
        if (native_q) {
            *quotient = compact_integer(integer_payload(&q));
            q = (number_t){0};
        }
        if (native_r) {
            *remainder = compact_integer(integer_payload(&r));
            r = (number_t){0};
        }
    }
    numz_destroy_owned_fallback(&q);
    numz_destroy_owned_fallback(&r);
    return ok;
}

/* Compare borrowed primitive/heap views without materialising either integer on the heap. */
int numz_compare_handles(const number_t *left, const number_t *right)
{
    numz_borrow_t left_view, right_view;
    return integer_compare(borrow_integer(left, &left_view), borrow_integer(right, &right_view));
}

/* Keep a reusable arbitrary-width owner's arena and capacity while copying any exact integer representation. */
bool numz_copy_handle(const number_t *source, number_t *result)
{
    numz_borrow_t view;
    return value_copy(num_payload(result), borrow_integer(source, &view));
}

#if defined(MARS_NUMZ_TEST_FIXTURES)
/* Expose observations and an independently captured value, never a caller-owned descriptor address. */
bool numz_test_storage_lifecycle(const numz_test_span_t *source, size_t capacity, size_t first, size_t second,
                                 bool allocate, numz_test_storage_report_t *report, number_t *result)
{
    if (!source || !report || !result || source->count > 4 || source->count > capacity ||
        capacity > SIZE_MAX / sizeof(uint64_t) || (capacity && !source->words))
        return false;
    *report = (numz_test_storage_report_t){0};
    *result = (number_t){0};
    numz_t local;
    numz_t *value = allocate ? numz_alloc() : &local;
    if (!value)
        return true;
    report->created = true;
    if (capacity)
        numz_init_buffer(value, (uint64_t *)source->words, capacity);
    else
        numz_init(value);
    value->used = source->count;
    value->sign = source->count ? source->negative ? -1 : 1 : 0;
    const size_t requested[] = {first, second};
    for (size_t round = 0; round < 2; ++round) {
        numz_test_storage_state_t *state = &report->states[round];
        errno = 0;
        state->reserved = numz_reserve(value, requested[round]);
        state->error = errno;
        state->used = value->used;
        state->capacity = value->capacity;
        state->sign = value->sign;
        state->owns_words = value->owns_words;
        for (size_t i = 0; i < value->used; ++i)
            state->words[i] = value->words[i];
    }
    *result = num_integer_from_words(value->words, value->used, value->sign < 0);
    report->captured = num_is_valid(*result);
    numz_clear(value);
    report->cleared = !value->words && !value->used && !value->capacity && !value->owns_words && !value->sign;
    numz_clear(value);
    report->cleared_again = !value->words && !value->used && !value->capacity && !value->owns_words && !value->sign;
    if (allocate)
        numz_free(value);
    return true;
}

/* Build transient bounded views without making their private layout part of the checking code. */
static bool test_combine_with_capacity(const numz_test_span_t *left, const numz_test_span_t *right,
                                      uint64_t *output, size_t *used, int *sign, size_t capacity)
{
    if (!left || !right || !output || !used || !sign || left->count > 129 || right->count > 129 ||
        (left->count < 2 && right->count < 2) ||
        (left->count && !left->words) ||
        (right->count && !right->words))
        return false;
    numz_value_t a = {0}, b = {0}, result = {0};
    a.integer = (numz_t){.words = (uint64_t *)left->words, .used = left->count, .capacity = left->count,
                         .sign = left->count ? left->negative ? -1 : 1 : 0};
    b.integer = (numz_t){.words = (uint64_t *)right->words, .used = right->count, .capacity = right->count,
                         .sign = right->count ? right->negative ? -1 : 1 : 0};
    if (!capacity)
        capacity = (left->count > right->count ? left->count : right->count) + 1;
    result.integer = (numz_t){.words = output, .capacity = capacity};
    if (!value_add(&a, &b, &result))
        return false;
    *used = result.integer.used;
    *sign = result.integer.sign;
    return true;
}

/* Construct bounded views inside their owning module; the ordinary library omits this fixture entry. */
bool numz_test_combine_bounded(const numz_test_span_t *left, const numz_test_span_t *right,
                               uint64_t *output, size_t *used, int *sign)
{
    return test_combine_with_capacity(left, right, output, used, sign, 0);
}

/* Probe capacity metadata without writing beyond the independent arithmetic result bound. */
bool numz_test_combine_capacity(const numz_test_span_t *left, const numz_test_span_t *right,
                               uint64_t *output, size_t capacity, size_t *used, int *sign)
{
    if (!left || !right || capacity > SIZE_MAX / sizeof(uint64_t) ||
        capacity <= left->count || capacity <= right->count)
        return false;
    return test_combine_with_capacity(left, right, output, used, sign, capacity);
}

/* Exercise short products with exact external spans without exposing the owner's representation to tests. */
bool numz_test_product_bounded(const numz_test_span_t *left, const numz_test_span_t *right,
                               uint64_t *output, size_t *used, int *sign)
{
    if (!left || !right || !output || !used || !sign || !left->count || !right->count ||
        left->count > 129 || right->count > 129 || (left->count > 2 && right->count > 2) ||
        !left->words || !right->words)
        return false;
    numz_value_t a = {0}, b = {0}, result = {0};
    a.integer = (numz_t){.words = (uint64_t *)left->words, .used = left->count, .capacity = left->count,
                         .sign = left->negative ? -1 : 1};
    b.integer = (numz_t){.words = (uint64_t *)right->words, .used = right->count, .capacity = right->count,
                         .sign = right->negative ? -1 : 1};
    result.integer = (numz_t){.words = output, .capacity = left->count + right->count};
    if (!numz_multiply_values(&a, &b, &result))
        return false;
    *used = result.integer.used;
    *sign = result.integer.sign;
    return true;
}

/* Bounded borrowed copies exercise the owner policy without exposing its storage representation. */
bool numz_test_copy_bounded(const numz_test_span_t *source, uint64_t *output, size_t *used, int *sign)
{
    if (!source || !output || !used || !sign || source->count > 9 || (source->count && !source->words))
        return false;
    numz_value_t input = {0}, result = {0};
    input.integer = (numz_t){.words = (uint64_t *)source->words, .used = source->count, .capacity = source->count,
                             .sign = source->count ? source->negative ? -1 : 1 : 0};
    result.integer = (numz_t){.words = output, .capacity = source->count};
    if (!value_copy(&result, &input))
        return false;
    *used = result.integer.used;
    *sign = result.integer.sign;
    return true;
}

/* The fixture dispatcher adapts only the complement's missing index; all numerical work stays in real callbacks. */
static number_t test_complement_at(number_t value, size_t bit_index)
{
    (void)bit_index;
    return number_complement(value);
}

/* Keep private layouts in their owning implementation, never in the guarded test translation unit. */
number_t numz_test_owned_bits(const numz_test_span_t *source, numz_test_owned_bit_t operation, size_t bit_index)
{
    static number_t (*const methods[NUMZ_TEST_OWNED_BIT_COUNT])(number_t, size_t) = {
        [NUMZ_TEST_COMPLEMENT] = test_complement_at,
        [NUMZ_TEST_SET_BIT]    = num_set_bit,
        [NUMZ_TEST_CLEAR_BIT]  = num_clear_bit,
    };
    if (!source || source->count > 9 || (source->count && !source->words) ||
        (unsigned)operation >= NUMZ_TEST_OWNED_BIT_COUNT) {
        errno = EINVAL;
        return (number_t){0};
    }
    numz_value_t input = {0};
    input.integer = (numz_t){.words = (uint64_t *)source->words, .used = source->count, .capacity = source->count,
                             .sign = source->count ? source->negative ? -1 : 1 : 0};
    return methods[operation](num_wrap(&input, &number_numz_backend), bit_index);
}
#endif
