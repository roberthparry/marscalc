/**
 * @file numf.c
 * @brief Independent floating ownership, classified limits, nearest-even rounding and binary64 observations.
 *
 * Integer kernels preserve all source bits until the final guard/sticky decision. Canonical significands
 * are odd, with their removed binary factors retained in a checked signed exponent. Small eligible values
 * cache an exact binary64 operand alongside its canonical word for native and certified qfloat operations.
 * Longer significands stay in words, avoiding repeated encoding and decoding for word arithmetic.
 * Ordinary finite binary64 values through53 bits and discrete zero/unit results through65536 bits
 * may instead occupy the public handle itself. Borrowed
 * views point to those complete value bits; general owner kernels expand them only into local storage.
 * Collective real components copy inline values rather than retaining the facade's temporary address.
 * Owning storage also retains named-constant identities. Binary64 conversion encodes normal/subnormal rounding
 * directly and reuses exact native caches without changing the host mode. Shared descriptors are immortal; explicit snapshots
 * own their digits and regenerate their named value when their precision changes.
 * Quiet NaNs and signed infinities have explicit storage classes. Discrete elementary limits and
 * catalogue-angle Cartesian results initialise their final owning storage directly, preserving each
 * component's precision without disposable floating owners or finite recurrence workspaces.
 * Short-lived mathematical owners share bounded automatic storage; published values and cache generations
 * acquire independent persistent ownership before that storage expires. Released temporary owners rejoin
 * private size classes in their thread's active frame, avoiding repeated heap fallback during recurrences.
 * Integer rounding reads canonical guard bits directly, retaining floating precision and zero signs
 * without expanding separate binary exponents into large exact rational intermediates.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#include "qfloat-t.h"
#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_CONSTANTS_INTERNAL_ACCESS
#include "number_constants.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"
#define MARS_NUMF_NORMAL_INTERNAL_ACCESS
#include "numf_normal.h"

#define MARS_NUMF_STORAGE_INTERNAL_ACCESS
#include "numf_storage.h"

_Static_assert(NUMF_NAMED < 4 && NUMF_SPECIAL_INFINITY == 4 && NUMF_SPECIAL_NAN == 5,
               "The cold arithmetic classification bit must exclude every finite storage form");

typedef union {
    max_align_t alignment;
    unsigned char bytes[sizeof(numf_t) + 2 * sizeof(uint64_t)];
} inline_scratch_t;

/* The count's high bit cannot occur in an allocated significand. In a short public handle it
 * identifies two complete numerical words: canonical magnitude, then precision/scale/sign. */
static uint64_t inline_metadata(const numf_t *value)
{
    uint64_t metadata = 0;
    if (value && sizeof(uintptr_t) == sizeof(uint64_t))
        memcpy(&metadata, (const unsigned char *)value + sizeof(uint64_t), sizeof(metadata));
    return metadata >> 63 ? metadata : 0;
}

static uint64_t inline_magnitude(const numf_t *value)
{
    uint64_t magnitude;
    memcpy(&magnitude, value, sizeof(magnitude));
    return magnitude;
}

static size_t inline_precision(uint64_t metadata)
{
    return (metadata & UINT64_C(0xffff)) + 1;
}

static int64_t inline_scale(uint64_t metadata)
{
    return (int64_t)((metadata >> 16) & UINT64_C(0xfff)) - 2048;
}

static double exact_component(uint64_t magnitude, int64_t scale, unsigned bits);

static double inline_double(const numf_t *value, uint64_t metadata)
{
    uint64_t word = inline_magnitude(value);
    double point = 0;
    if (word) {
        int64_t scale = inline_scale(metadata);
        if (scale >= -1022) {
            /* Admission limits the magnitude to53 bits and proves a finite representable
             * product. Both conversion and scaling are exact in every host rounding mode. */
            uint64_t power_bits = (uint64_t)(scale + 1023) << 52;
            double power;
            memcpy(&power, &power_bits, sizeof(power));
            point = (double)(int64_t)word * power;
        } else
            point = exact_component(word, scale, 64u - (unsigned)__builtin_clzll(word));
    }
    return metadata & (UINT64_C(1) << 62) ? -point : point;
}

/* Automatic full views exist only while the receiving operation runs; borrowed word views
 * instead point directly to the inline magnitude and never return this automatic storage. */
static const numf_t *expand_inline(const numf_t *value, inline_scratch_t *scratch)
{
    uint64_t metadata = inline_metadata(value);
    if (!metadata)
        return value;
    uint64_t word = inline_magnitude(value);
    unsigned bits = word ? 64u - (unsigned)__builtin_clzll(word) : 0;
    int64_t scale = inline_scale(metadata);
    numf_t *expanded = (numf_t *)scratch->bytes;
    *expanded = (numf_t){.precision = inline_precision(metadata), .count = word != 0, .scale = scale,
        .negative = (metadata >> 62) & 1, .short_bits = (unsigned char)bits, .lifetime = NUMF_EMBEDDED};
    expanded->digits[0] = word;
    expanded->digits[1] = 0;
    if (word) {
        int64_t top = scale + bits - 1;
        expanded->storage = top >= -400 && top <= 400 ? NUMF_EXACT_DOUBLE : NUMF_QFLOAT;
        double native = exact_component(word, scale, bits);
        memcpy(expanded->digits, &native, sizeof(native));
        expanded->digits[1] = word;
    }
    return expanded;
}

static const number_backend_t *inline_backend;

/* Ordinary owners share their existing scope-escape and inline-publication boundary. */
static number_t publish_ordinary_float(numf_t *value);

/* Public ordinary copies require persistent storage regardless of any enclosing temporary region. */
static number_t copy_public_float(const numf_t *source, bool negative);

static number_t inline_handle(uint64_t word, int64_t scale, bool negative, size_t precision)
{
    const number_backend_t *backend = __atomic_load_n(&inline_backend, __ATOMIC_ACQUIRE);
    if (!backend) {
        backend = num_float_inline_dispatch();
        __atomic_store_n(&inline_backend, backend, __ATOMIC_RELEASE);
    }
    uint64_t metadata = UINT64_C(1) << 63 | (uint64_t)negative << 62 |
                        (uint64_t)(scale + 2048) << 16 | (precision - 1);
    return (number_t){{word, metadata, (uintptr_t)backend}};
}

static number_t inline_native(double point, size_t precision)
{
    int64_t scale;
    bool negative;
    uint64_t word = numf_double_parts(point, &scale, &negative);
    return inline_handle(word, word ? scale : 0, negative, precision);
}

/* A real collective component may copy these complete value bits without retaining a facade's address. */
number_t num_float_inline_copy(const numf_t *value)
{
    uint64_t metadata = inline_metadata(value);
    return metadata ? inline_handle(inline_magnitude(value), inline_scale(metadata), (metadata >> 62) & 1,
                                     inline_precision(metadata)) : (number_t){0};
}

/* Sign changes on independent inline copies need no numerical owner or conversion. */
#if defined(MARS_NUMF_COPY_NATIVE)
number_t num_float_with_sign_fallback(number_t number, number_sign_mode_t mode)
#else
number_t num_float_with_sign(number_t number, number_sign_mode_t mode)
#endif
{
    const numf_t *source = num_payload(&number);
    uint64_t metadata = inline_metadata(source);
    bool original_negative = metadata ? (metadata >> 62) & 1 : source->negative;
    bool negative = mode == NUMBER_SIGN_REVERSE ? !original_negative : mode == NUMBER_SIGN_NEGATIVE;
    if (metadata) {
        number.storage[1] = (metadata & ~(UINT64_C(1) << 62)) | (uint64_t)negative << 62;
        return number;
    }
    if (source && !source->constant_id && source->storage < NUMF_NAMED) {
        return source->precision > 53 ? copy_public_float(source, negative) :
            publish_ordinary_float(numf_scaled(source, 0, original_negative != negative, source->precision));
    }
    if (source && source->constant_id && source->constant_id <= NUMF_PI_RECIPE &&
        numf_signbit(source) == negative)
        return num_clone(number);
    numf_view_t view;
    if (!numf_borrow(source, &view)) {
        numf_class_t classification = numf_classification(source);
        if (classification != NUMF_CLASS_INFINITY && classification != NUMF_CLASS_NAN)
            return (number_t){0};
        errno = 0;
        return num_float_publish(numf_special(classification, negative, numf_precision(source)));
    }
    return num_float_publish(numf_scaled(source, 0, view.negative != negative, view.precision));
}

/* These permanent descriptors own no digits; the unused short width records their identity. */
static const numf_t constant_nan = {
    .storage = NUMF_SPECIAL_NAN, .short_bits = NUM_CONST_NAN,
    .constant_id = UINT8_MAX, .lifetime = NUMF_IMMORTAL
};
static const numf_t constant_inf = {
    .storage = NUMF_SPECIAL_INFINITY, .short_bits = NUM_CONST_INF,
    .constant_id = UINT8_MAX, .lifetime = NUMF_IMMORTAL
};
static const numf_t constant_neg_inf = {
    .storage = NUMF_SPECIAL_INFINITY, .short_bits = NUM_CONST_NEG_INF,
    .constant_id = UINT8_MAX, .lifetime = NUMF_IMMORTAL, .negative = true
};

const number_t NUM_NAN = {{(uintptr_t)&constant_nan, NUM_CONST_NAN, (uintptr_t)&number_numf_backend}};
const number_t NUM_INF = {{(uintptr_t)&constant_inf, NUM_CONST_INF, (uintptr_t)&number_numf_backend}};
const number_t NUM_NINF = {{(uintptr_t)&constant_neg_inf, NUM_CONST_NEG_INF, (uintptr_t)&number_numf_backend}};

/* Classification never asks a finite named constant to generate any digits. */
numf_class_t numf_classification(const numf_t *value)
{
    if (!value) return NUMF_CLASS_INVALID;
    if (inline_metadata(value)) return NUMF_CLASS_FINITE;
    if (value->storage < NUMF_SPECIAL_INFINITY) return NUMF_CLASS_FINITE;
    return value->storage == NUMF_SPECIAL_INFINITY ? NUMF_CLASS_INFINITY : NUMF_CLASS_NAN;
}

/* Endpoint classification and optional source precision share one representation-local inspection. */
static numf_endpoint_t endpoint_parts(const numf_t *value, size_t *precision)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata) {
        if (precision) *precision = inline_precision(metadata);
        uint64_t word = inline_magnitude(value);
        if (!word) return NUMF_ENDPOINT_ZERO;
        if (word != 1) return NUMF_ENDPOINT_COUNT;
        int64_t scale = inline_scale(metadata);
        bool negative = (metadata >> 62) & 1;
        if (!scale) return negative ? NUMF_ENDPOINT_NEG_ONE : NUMF_ENDPOINT_ONE;
        return scale == 1 && !negative ? NUMF_ENDPOINT_TWO : NUMF_ENDPOINT_COUNT;
    }
    if (!value)
        return NUMF_ENDPOINT_COUNT;
    if (precision)
        *precision = numf_is_immortal(value) ?
                     num_get_default_prec_bits() : value->precision;
    if (value->storage >= NUMF_SPECIAL_INFINITY)
        return value->storage == NUMF_SPECIAL_NAN ? NUMF_ENDPOINT_NAN :
               value->negative ? NUMF_ENDPOINT_NEG_INF : NUMF_ENDPOINT_INF;
    if (value->constant_id)
        return NUMF_ENDPOINT_COUNT;
    if (!value->count)
        return NUMF_ENDPOINT_ZERO;
    if (value->count != 1 || value->scale < 0 || value->scale > 1 ||
        value->digits[value->storage != NUMF_WORDS] != 1)
        return NUMF_ENDPOINT_COUNT;
    return value->scale ? value->negative ? NUMF_ENDPOINT_COUNT : NUMF_ENDPOINT_TWO :
                          value->negative ? NUMF_ENDPOINT_NEG_ONE : NUMF_ENDPOINT_ONE;
}

/* Finite named identities never become rounded endpoints; no source precision is requested. */
numf_endpoint_t numf_endpoint_kind(const numf_t *value)
{
    return endpoint_parts(value, NULL);
}

/* The limit coordinator can read the source budget without repeating metadata or generating digits. */
numf_endpoint_t numf_endpoint_info(const numf_t *value, size_t *precision)
{
    return endpoint_parts(value, precision);
}

/* Named finite signs need generated digits; all other signs are immediate metadata. */
int numf_sign(const numf_t *value)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata) return inline_magnitude(value) ? metadata & (UINT64_C(1) << 62) ? -1 : 1 : 0;
    if (!value || value->storage == NUMF_SPECIAL_NAN) return 0;
    if (value->storage == NUMF_NAMED) {
        numf_view_t view;
        return numf_borrow(value, &view) && view.count ? view.negative ? -1 : 1 : 0;
    }
    return value->count || value->storage == NUMF_SPECIAL_INFINITY ? value->negative ? -1 : 1 : 0;
}

/* Canonical NaNs have no negative sign; signed zero and infinity retain theirs. */
bool numf_signbit(const numf_t *value)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata) return (metadata >> 62) & 1;
    if (!value) return false;
    if (value->storage == NUMF_NAMED) {
        numf_view_t view;
        return numf_borrow(value, &view) && view.negative;
    }
    return value->negative;
}

/* All named finite constants are non-zero; no special value is an empty finite span. */
bool numf_is_zero(const numf_t *value)
{
    if (inline_metadata(value)) return !inline_magnitude(value);
    return value && value->storage < NUMF_NAMED && !value->count;
}

static double stored_native(const numf_t *value)
{
    double native;
    memcpy(&native, value->digits, sizeof(native));
    return native;
}

static void store_native(numf_t *value, double native)
{
    memcpy(value->digits, &native, sizeof(native));
}

static size_t owner_words(size_t count)
{
    return count > 2 ? count : 2;
}

typedef struct _finite_block_t {
    _Alignas(max_align_t) struct _finite_block_t *next;
    unsigned bucket;
} finite_block_t;

enum { NUMF_WORKSPACE_BUCKETS = 16 };

typedef struct {
    unsigned char *storage;
    size_t used;
    size_t capacity;
    finite_block_t *available[NUMF_WORKSPACE_BUCKETS];
} finite_workspace_t;

/* The native library already reserves static TLS for numerical scope access. Keep its
 * same-sized workspace pointer in that model too, avoiding a resolver call per temporary. */
static _Thread_local finite_workspace_t *active_workspace
#if defined(__x86_64__) && defined(__linux__)
    __attribute__((tls_model("initial-exec")))
#endif
    ;

/* Reuse released size-class blocks within the current thread's bounded temporary frame. */
static void *numf_workspace_allocate(size_t bytes, bool *temporary)
{
    *temporary = false;
    if (active_workspace && bytes <= SIZE_MAX - sizeof(finite_block_t)) {
        size_t required = bytes + sizeof(finite_block_t);
        unsigned bucket = required <= 64 ? 0 : 64u - (unsigned)__builtin_clzll(required - 1) - 6;
        finite_block_t *block = bucket < NUMF_WORKSPACE_BUCKETS ? active_workspace->available[bucket] : NULL;
        if (block) {
            active_workspace->available[bucket] = block->next;
            *temporary = true;
            return block + 1;
        }
        size_t span = bucket < NUMF_WORKSPACE_BUCKETS ? (size_t)64 << bucket : 0;
        if (span && span <= active_workspace->capacity - active_workspace->used) {
            block = (finite_block_t *)(active_workspace->storage + active_workspace->used);
            active_workspace->used += span;
            block->bucket = bucket;
            *temporary = true;
            return block + 1;
        }
    }
    return num_owned_allocate(bytes);
}

/* Automatic raw storage is maximally aligned; its bounded capacity never limits numerical work. */
void *numf_workspace_run_sized(numf_workspace_callback_t evaluate, void *context, size_t capacity)
{
    if (!evaluate || !capacity || capacity > 512u * 1024u) {
        errno = EINVAL;
        return NULL;
    }
    if (active_workspace)
        return evaluate(context);
    /* Nested work reuses this one bounded frame. A coupled recurrence should not exhaust
     * its ordinary temporary region before the first tail terms and fall back to heap owners. */
    finite_workspace_t work = {.storage = __builtin_alloca(capacity), .capacity = capacity};
    active_workspace = &work;
    void *result = evaluate(context);
    active_workspace = NULL;
    return result;
}

/* Reusable recurrence blocks normally fit a small frame; wider explicit work retains its own budget. */
void *numf_workspace_run(numf_workspace_callback_t evaluate, void *context)
{
    return numf_workspace_run_sized(evaluate, context, 64u * 1024u);
}

/* A final numerical result can acquire its persistent allocation directly, avoiding a temporary copy. */
int numf_round_absolute_persistent(const numf_t *value, __int128 error, size_t precision, numf_t **result)
{
    finite_workspace_t *previous = active_workspace;
    active_workspace = NULL;
    int status = numf_round_absolute(value, error, precision, result);
    active_workspace = previous;
    return status;
}

/* These descriptors are permanent identities; mutable numerical generations live in the owning cache. */
static const numf_t named_constants[NUMF_CONST_COUNT] = {
    [NUMF_CONST_PI]                     = {.constant_id = NUMF_CONST_PI + 1,                     .storage = NUMF_NAMED},
    [NUMF_CONST_LN2]                    = {.constant_id = NUMF_CONST_LN2 + 1,                    .storage = NUMF_NAMED},
    [NUMF_CONST_LN10]                   = {.constant_id = NUMF_CONST_LN10 + 1,                   .storage = NUMF_NAMED},
    [NUMF_CONST_E]                      = {.constant_id = NUMF_CONST_E + 1,                      .storage = NUMF_NAMED},
    [NUMF_CONST_2PI]                    = {.constant_id = NUMF_CONST_2PI + 1,                    .storage = NUMF_NAMED},
    [NUMF_CONST_PI_2]                   = {.constant_id = NUMF_CONST_PI_2 + 1,                   .storage = NUMF_NAMED},
    [NUMF_CONST_NEG_PI_2]               = {.constant_id = NUMF_CONST_NEG_PI_2 + 1,               .storage = NUMF_NAMED},
    [NUMF_CONST_PI_4]                   = {.constant_id = NUMF_CONST_PI_4 + 1,                   .storage = NUMF_NAMED},
    [NUMF_CONST_3PI_4]                  = {.constant_id = NUMF_CONST_3PI_4 + 1,                  .storage = NUMF_NAMED},
    [NUMF_CONST_PI_6]                   = {.constant_id = NUMF_CONST_PI_6 + 1,                   .storage = NUMF_NAMED},
    [NUMF_CONST_PI_3]                   = {.constant_id = NUMF_CONST_PI_3 + 1,                   .storage = NUMF_NAMED},
    [NUMF_CONST_2_PI]                   = {.constant_id = NUMF_CONST_2_PI + 1,                   .storage = NUMF_NAMED},
    [NUMF_CONST_INV_E]                  = {.constant_id = NUMF_CONST_INV_E + 1,                  .storage = NUMF_NAMED},
    [NUMF_CONST_NEG_INV_E]              = {.constant_id = NUMF_CONST_NEG_INV_E + 1,              .storage = NUMF_NAMED},
    [NUMF_CONST_INVLN2]                 = {.constant_id = NUMF_CONST_INVLN2 + 1,                 .storage = NUMF_NAMED},
    [NUMF_CONST_EULER_MASCHERONI]       = {.constant_id = NUMF_CONST_EULER_MASCHERONI + 1,       .storage = NUMF_NAMED},
    [NUMF_CONST_PHI]                    = {.constant_id = NUMF_CONST_PHI + 1,                    .storage = NUMF_NAMED},
    [NUMF_CONST_CATALAN]                = {.constant_id = NUMF_CONST_CATALAN + 1,                .storage = NUMF_NAMED},
    [NUMF_CONST_APERY]                  = {.constant_id = NUMF_CONST_APERY + 1,                  .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT_HALF]              = {.constant_id = NUMF_CONST_SQRT_HALF + 1,              .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT2]                  = {.constant_id = NUMF_CONST_SQRT2 + 1,                  .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT3]                  = {.constant_id = NUMF_CONST_SQRT3 + 1,                  .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT2_OVER_TWO]         = {.constant_id = NUMF_CONST_SQRT2_OVER_TWO + 1,         .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT3_OVER_TWO]         = {.constant_id = NUMF_CONST_SQRT3_OVER_TWO + 1,         .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT_2PI]               = {.constant_id = NUMF_CONST_SQRT_2PI + 1,               .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT_PI]                = {.constant_id = NUMF_CONST_SQRT_PI + 1,                .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT_PI_OVER_TWO]       = {.constant_id = NUMF_CONST_SQRT_PI_OVER_TWO + 1,       .storage = NUMF_NAMED},
    [NUMF_CONST_SQRT1ONPI]              = {.constant_id = NUMF_CONST_SQRT1ONPI + 1,              .storage = NUMF_NAMED},
    [NUMF_CONST_2_SQRTPI]               = {.constant_id = NUMF_CONST_2_SQRTPI + 1,               .storage = NUMF_NAMED},
    [NUMF_CONST_NEG_TWO_OVER_SQRT_PI]   = {.constant_id = NUMF_CONST_NEG_TWO_OVER_SQRT_PI + 1,   .storage = NUMF_NAMED},
    [NUMF_CONST_INV_SQRT_2PI]           = {.constant_id = NUMF_CONST_INV_SQRT_2PI + 1,           .storage = NUMF_NAMED},
    [NUMF_CONST_LOG_SQRT_2PI]           = {.constant_id = NUMF_CONST_LOG_SQRT_2PI + 1,           .storage = NUMF_NAMED},
    [NUMF_CONST_LN_2PI]                 = {.constant_id = NUMF_CONST_LN_2PI + 1,                 .storage = NUMF_NAMED},
    [NUMF_CONST_PI_SQUARED]             = {.constant_id = NUMF_CONST_PI_SQUARED + 1,             .storage = NUMF_NAMED},
    [NUMF_CONST_2PI_CUBED]              = {.constant_id = NUMF_CONST_2PI_CUBED + 1,              .storage = NUMF_NAMED},
    [NUMF_CONST_LN_PI]                  = {.constant_id = NUMF_CONST_LN_PI + 1,                  .storage = NUMF_NAMED},
    [NUMF_CONST_NEG_LOG_SQRT_2PI]        = {.constant_id = NUMF_CONST_NEG_LOG_SQRT_2PI + 1,        .storage = NUMF_NAMED},
};

const number_t NUM_PI = {{(uintptr_t)&named_constants[NUMF_CONST_PI], NUM_CONST_PI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_LN2 = {{(uintptr_t)&named_constants[NUMF_CONST_LN2], NUM_CONST_LN2,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_LN10 = {{(uintptr_t)&named_constants[NUMF_CONST_LN10], NUM_CONST_LN10,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_E = {{(uintptr_t)&named_constants[NUMF_CONST_E], NUM_CONST_E,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_2PI = {{(uintptr_t)&named_constants[NUMF_CONST_2PI], NUM_CONST_2PI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_PI_2 = {{(uintptr_t)&named_constants[NUMF_CONST_PI_2], NUM_CONST_PI_2,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_NEG_PI_2 = {{(uintptr_t)&named_constants[NUMF_CONST_NEG_PI_2], NUM_CONST_NEG_PI_2,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_PI_4 = {{(uintptr_t)&named_constants[NUMF_CONST_PI_4], NUM_CONST_PI_4,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_3PI_4 = {{(uintptr_t)&named_constants[NUMF_CONST_3PI_4], NUM_CONST_3PI_4,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_PI_6 = {{(uintptr_t)&named_constants[NUMF_CONST_PI_6], NUM_CONST_PI_6,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_PI_3 = {{(uintptr_t)&named_constants[NUMF_CONST_PI_3], NUM_CONST_PI_3,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_2_PI = {{(uintptr_t)&named_constants[NUMF_CONST_2_PI], NUM_CONST_2_PI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_INV_E = {{(uintptr_t)&named_constants[NUMF_CONST_INV_E], NUM_CONST_INV_E,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_NEG_INV_E = {{(uintptr_t)&named_constants[NUMF_CONST_NEG_INV_E], NUM_CONST_NEG_INV_E,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_INVLN2 = {{(uintptr_t)&named_constants[NUMF_CONST_INVLN2], NUM_CONST_INVLN2,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_EULER_MASCHERONI = {{(uintptr_t)&named_constants[NUMF_CONST_EULER_MASCHERONI], NUM_CONST_EULER_MASCHERONI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_PHI = {{(uintptr_t)&named_constants[NUMF_CONST_PHI], NUM_CONST_PHI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_CATALAN = {{(uintptr_t)&named_constants[NUMF_CONST_CATALAN], NUM_CONST_CATALAN,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_APERY = {{(uintptr_t)&named_constants[NUMF_CONST_APERY], NUM_CONST_APERY,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT_HALF = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT_HALF], NUM_CONST_SQRT_HALF,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT2 = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT2], NUM_CONST_SQRT2,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT3 = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT3], NUM_CONST_SQRT3,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT2_OVER_TWO = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT2_OVER_TWO], NUM_CONST_SQRT2_OVER_TWO,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT3_OVER_TWO = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT3_OVER_TWO], NUM_CONST_SQRT3_OVER_TWO,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT_2PI = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT_2PI], NUM_CONST_SQRT_2PI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT_PI = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT_PI], NUM_CONST_SQRT_PI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT_PI_OVER_TWO = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT_PI_OVER_TWO], NUM_CONST_SQRT_PI_OVER_TWO,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_SQRT1ONPI = {{(uintptr_t)&named_constants[NUMF_CONST_SQRT1ONPI], NUM_CONST_SQRT1ONPI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_2_SQRTPI = {{(uintptr_t)&named_constants[NUMF_CONST_2_SQRTPI], NUM_CONST_2_SQRTPI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_NEG_TWO_OVER_SQRT_PI = {{
    (uintptr_t)&named_constants[NUMF_CONST_NEG_TWO_OVER_SQRT_PI], NUM_CONST_NEG_TWO_OVER_SQRT_PI,
    (uintptr_t)&number_numf_backend
}};

const number_t NUM_INV_SQRT_2PI = {{(uintptr_t)&named_constants[NUMF_CONST_INV_SQRT_2PI], NUM_CONST_INV_SQRT_2PI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_LOG_SQRT_2PI = {{(uintptr_t)&named_constants[NUMF_CONST_LOG_SQRT_2PI], NUM_CONST_LOG_SQRT_2PI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_LN_2PI = {{(uintptr_t)&named_constants[NUMF_CONST_LN_2PI], NUM_CONST_LN_2PI,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_PI_SQUARED = {{(uintptr_t)&named_constants[NUMF_CONST_PI_SQUARED], NUM_CONST_PI_SQUARED,
    (uintptr_t)&number_numf_backend}};

const number_t NUM_2PI_CUBED = {{(uintptr_t)&named_constants[NUMF_CONST_2PI_CUBED], NUM_CONST_2PI_CUBED,
    (uintptr_t)&number_numf_backend}};

static const numf_t *materialised(const numf_t *value, size_t precision)
{
    if (inline_metadata(value)) return value;
    if (!value || !value->constant_id || value->storage >= NUMF_SPECIAL_INFINITY) return value;
    if (value->constant_id == NUMF_PI_RECIPE)
        return numf_pi_borrow(value, precision);
    if (value->storage == NUMF_NAMED || precision > value->precision)
        return numf_constant_borrow((numf_constant_t)(value->constant_id - 1), precision);
    return value;
}

/* Only ordinary dyadic owners prove this identity; a rounded named generation is not an exact binary power. */
int numf_binary_logarithm_exact(const numf_t *value, size_t precision, numf_t **result)
{
    inline_scratch_t inline_value;
    value = expand_inline(value, &inline_value);
    if (value->constant_id || value->negative || value->count != 1 ||
        value->digits[value->storage != NUMF_WORDS] != 1)
        return 0;
    bool negative = value->scale < 0;
    uint64_t magnitude = negative ? 0 - (uint64_t)value->scale : (uint64_t)value->scale;
    *result = numf_round_exact_pair(magnitude, 0, negative, precision);
    return *result ? 1 : -1;
}

_Static_assert(sizeof(double) == sizeof(uint64_t) && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024,
               "The native double and qfloat paths require IEEE binary64 components");
_Static_assert(NUMF_CONST_COUNT <= UINT8_MAX, "Named snapshot identity fits the unused descriptor byte");
#if defined(MARS_NUMF_PAIR_ROUND_NATIVE)
_Static_assert(offsetof(numf_t, count) == 8 && offsetof(numf_t, scale) == 16 &&
               offsetof(numf_t, negative) == 24 && sizeof(bool) == 1 && offsetof(numf_t, storage) == 25 &&
               offsetof(numf_t, short_bits) == 26 && offsetof(numf_t, constant_id) == 27 &&
               offsetof(numf_t, lifetime) == 28 && NUMF_PERSISTENT == 0 && NUMF_POOLED_PERSISTENT == 4 &&
               offsetof(numf_t, digits) == 32 && NUMF_WORDS == 0 && NUMF_QFLOAT == 1 && NUMF_EXACT_DOUBLE == 2,
               "The native bounded root follows the finite owner's private layout");
_Static_assert(offsetof(number_backend_t, inline_payload) == 39 && sizeof(number_t) == 24 &&
               offsetof(number_t, storage[0]) == 0 && offsetof(number_t, storage[2]) == 16,
               "The native root owner follows the validated floating row and public handle");
#endif
#if defined(MARS_NUMF_INTEGRAL_NATIVE)
_Static_assert(offsetof(numf_t, lifetime) == 28 && NUMF_PERSISTENT == 0 && NUMF_POOLED_PERSISTENT == 4,
               "The native integer publisher reads only the established lifetime byte");
_Static_assert(offsetof(number_backend_t, inline_payload) == 39,
               "The native floating integer-rounding entry reads the inline-storage selector at byte39");
#endif
#if defined(MARS_NUMF_COPY_NATIVE)
_Static_assert(offsetof(numf_t, lifetime) == 28 && NUMF_POOLED_PERSISTENT == 4,
               "Native floating copies mark the allocation's managed persistent lifetime");
_Static_assert(NUMBER_SIGN_NEGATIVE == -1 && NUMBER_SIGN_REVERSE == 0 && NUMBER_SIGN_POSITIVE == 1,
               "Native floating sign copies follow the concrete sign-action values");
#endif

/* Encode an already representable dyadic component; no floating rounding or range inference is required. */
static double exact_component(uint64_t magnitude, int64_t scale, unsigned bits)
{
    int64_t exponent = scale + (bits - 1);
    uint64_t encoded;
    if (exponent < -1022)
        encoded = magnitude << (unsigned)(scale + 1074);
    else {
        uint64_t significand = bits <= 53 ? magnitude << (53 - bits) : magnitude >> (bits - 53);
        encoded = (uint64_t)(exponent + 1023) << 52 | (significand & UINT64_C(0xfffffffffffff));
    }
    double value;
    memcpy(&value, &encoded, sizeof(value));
    return value;
}

static bool add_scale(int64_t *scale, size_t bits)
{
    if (bits > INT64_MAX || *scale > INT64_MAX - (int64_t)bits) {
        errno = EOVERFLOW;
        return false;
    }
    *scale += (int64_t)bits;
    return true;
}

static numf_t *allocate_owner(size_t count, int64_t scale, bool negative, size_t precision)
{
    size_t extra = owner_words(count);
    if (extra > (SIZE_MAX - sizeof(numf_t)) / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return NULL;
    }
    bool temporary;
    numf_t *value = numf_workspace_allocate(sizeof(*value) + extra * sizeof(uint64_t), &temporary);
    if (!value)
        return NULL;
    value->precision = precision;
    value->count = count;
    value->scale = count ? scale : 0;
    value->negative = negative;
    value->storage = NUMF_WORDS;
    value->constant_id = 0;
    value->short_bits = 0;
    value->lifetime = temporary ? NUMF_TEMPORARY : NUMF_POOLED_PERSISTENT;
    return value;
}

/* A special value needs its classified owner directly, without rounding an artificial finite zero. */
numf_t *numf_special(numf_class_t classification, bool negative, size_t precision)
{
    if ((classification != NUMF_CLASS_INFINITY && classification != NUMF_CLASS_NAN) ||
        !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    numf_t *value = allocate_owner(0, 0, classification == NUMF_CLASS_INFINITY && negative, precision);
    if (value)
        value->storage = classification == NUMF_CLASS_INFINITY ? NUMF_SPECIAL_INFINITY : NUMF_SPECIAL_NAN;
    return value;
}

/* Construction and already-rounded native results share one canonical-word/cache storage policy. */
static void cache_native_word(numf_t *value, uint64_t word, unsigned bits, double native)
{
    int64_t top = value->scale + (int64_t)bits - 1;
    value->storage = top >= -400 && top <= 400 ? NUMF_EXACT_DOUBLE : NUMF_QFLOAT;
    value->short_bits = (unsigned char)bits;
    store_native(value, native);
    value->digits[1] = word;
}

/* Bounded canonical digits stay in registers until the destination owner exists. */
numf_t *numf_capture_short_value(unsigned __int128 magnitude, size_t bits, int64_t scale,
                              bool negative, size_t precision)
{
    if (bits && scale > INT64_MAX - (int64_t)(bits - 1)) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t count = bits > 64 ? 2 : bits != 0;
    numf_t *value = allocate_owner(count, scale, negative, precision);
    if (!value)
        return NULL;
    value->short_bits = (unsigned char)bits;
    bool quick = count && bits <= 53 && scale >= -1074 && scale + (int64_t)(bits - 1) <= 1022;
    if (quick) {
        cache_native_word(value, (uint64_t)magnitude, (unsigned)bits,
                            exact_component((uint64_t)magnitude, scale, (unsigned)bits));
    } else if (count) {
        value->digits[0] = magnitude;
        value->digits[1] = magnitude >> 64;
    }
    return value;
}

static numf_t *capture(const uint64_t *words, size_t count, int64_t scale, bool negative, size_t precision)
{
    size_t bits = count ? (count - 1) * 64 + 64 - (unsigned)__builtin_clzll(words[count - 1]) : 0;
    if (count <= 2) {
        unsigned __int128 magnitude = count ? words[0] : 0;
        if (count == 2)
            magnitude |= (unsigned __int128)words[1] << 64;
        return numf_capture_short_value(magnitude, bits, scale, negative, precision);
    }
    if (scale > INT64_MAX - (int64_t)(bits - 1)) {
        errno = EOVERFLOW;
        return NULL;
    }
    numf_t *value = allocate_owner(count, scale, negative, precision);
    if (value)
        memcpy(value->digits, words, count * sizeof(uint64_t));
    return value;
}

/* Arithmetic kernels use this only after proving the result is fully rounded and canonical. */
numf_t *numf_capture_word(uint64_t word, __int128 scale, bool negative, size_t precision)
{
    if (scale < INT64_MIN || scale > INT64_MAX) {
        errno = EOVERFLOW;
        return NULL;
    }
    return capture(&word, 1, (int64_t)scale, negative, precision);
}

/* Translate the persistent signed exponent interval to [0,UINT64_MAX]. The unsigned wide addition
 * cannot falsely wrap into that interval: delta is at most 128, far below the gap to either wide limit. */
static bool round_pair_scale(__int128 *scale, size_t delta)
{
    unsigned __int128 translated = (unsigned __int128)*scale + delta + ((unsigned __int128)1 << 63);
    if (translated > UINT64_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    *scale = (__int128)(uint64_t)translated - ((__int128)1 << 63);
    return true;
}

/* Numerical rounding precedes this shared exact trailing-zero and exponent normalisation. */
static size_t canonical_pair_words(uint64_t *words, unsigned __int128 magnitude, __int128 *scale, size_t dropped)
{
    if (!magnitude) {
        *scale = 0;
        return 0;
    }
    uint64_t low = magnitude;
    size_t trailing = low ? (unsigned)__builtin_ctzll(low) :
                           64 + (unsigned)__builtin_ctzll((uint64_t)(magnitude >> 64));
    if (!round_pair_scale(scale, dropped + trailing))
        return SIZE_MAX;
    magnitude >>= trailing;
    words[0] = (uint64_t)magnitude;
    words[1] = magnitude >> 64;
    return words[1] ? 2 : 1;
}

/* Owning arithmetic and non-owning enclosure endpoints share one canonical short rounding plan. */
static size_t rounded_pair(uint64_t *words, unsigned __int128 magnitude, __int128 *scale,
                            size_t precision, int tail)
{
    if (!magnitude) {
        *scale = 0;
        return 0;
    }
    uint64_t high = magnitude >> 64;
    if (!high) {
        uint64_t word = magnitude;
        size_t bits = 64 - (unsigned)__builtin_clzll(word);
        size_t drop = bits > precision ? bits - precision : 0;
        if (drop) {
            bool guard = (word >> (drop - 1)) & 1;
            bool sticky = (word & ((UINT64_C(1) << (drop - 1)) - 1)) != 0;
            word >>= drop;
            if (guard && (sticky || (tail ? tail > 0 : (word & 1))))
                ++word;
        }
        unsigned trailing = (unsigned)__builtin_ctzll(word);
        if (!round_pair_scale(scale, drop + trailing))
            return SIZE_MAX;
        words[0] = word >> trailing;
        return 1;
    }
    size_t bits = 128 - (unsigned)__builtin_clzll(high);
    size_t drop = bits > precision ? bits - precision : 0;
    if (drop) {
        bool guard, sticky;
        if (drop <= 64) {
            uint64_t low = magnitude;
            guard = (low >> (drop - 1)) & 1;
            sticky = (low & ((UINT64_C(1) << (drop - 1)) - 1)) != 0;
            magnitude = drop == 64 ? high :
                ((unsigned __int128)(high >> drop) << 64) | (low >> drop) | (high << (64 - drop));
        } else {
            guard = (high >> (drop - 65)) & 1;
            sticky = (uint64_t)magnitude || (high & ((UINT64_C(1) << (drop - 65)) - 1));
            magnitude = high >> (drop - 64);
        }
        if (guard && (sticky || (tail ? tail > 0 : (magnitude & 1))))
            ++magnitude;
    }
    return canonical_pair_words(words, magnitude, scale, drop);
}

#if !defined(MARS_NUMF_PAIR_ROUND_NATIVE)
/* Complete exact intermediates use the same plan without a seventh stack argument. */
numf_t *numf_round_exact_pair(unsigned __int128 magnitude, __int128 scale, bool negative, size_t precision)
{
    uint64_t words[2] = {0};
    size_t count = rounded_pair(words, magnitude, &scale, precision, 0);
    return count == SIZE_MAX ? NULL : capture(words, count, (int64_t)scale, negative, precision);
}

/* Fixed-width arithmetic allocates only after its canonical rounding plan has succeeded. */
numf_t *numf_round_pair(unsigned __int128 magnitude, __int128 scale, bool negative, size_t precision, int tail)
{
    uint64_t words[2] = {0};
    size_t count = rounded_pair(words, magnitude, &scale, precision, tail);
    return count == SIZE_MAX ? NULL : capture(words, count, (int64_t)scale, negative, precision);
}
#else
/* Native arithmetic shares the same thread-local exponent-overflow policy as ordinary owner capture. */
numf_t *numf_capture_overflow(void)
{
    errno = EOVERFLOW;
    return NULL;
}
#endif

/* A quotient kernel has already settled every rounding bit, including a carry to the next binade. */
#if !defined(MARS_NUMF_PAIR_ROUND_NATIVE)
numf_t *numf_capture_rounded_pair(unsigned __int128 magnitude, __int128 scale, bool negative, size_t precision)
{
    uint64_t words[2] = {0};
    size_t count = canonical_pair_words(words, magnitude, &scale, 0);
    if (count == SIZE_MAX)
        return NULL;
    size_t bits = count ? (count - 1) * 64 + 64 - (unsigned)__builtin_clzll(words[count - 1]) : 0;
    magnitude = (unsigned __int128)words[1] << 64 | words[0];
    return numf_capture_short_value(magnitude, bits, (int64_t)scale, negative, precision);
}
#endif

/* A two-word quotient needs three significant numerator words; the fourth is a zero shift carry. */
static numf_t *divide_word_pair(uint64_t x, uint64_t y, unsigned shift, __int128 scale,
                               bool negative, size_t precision)
{
    uint64_t input[4] = {0};
    unsigned whole = shift / 64, part = shift % 64;
    input[whole] = x << part;
    if (part)
        input[whole + 1] = x >> (64 - part);
    number_digit_division_t high = num_integer_divide_digit(input[2], input[1], y);
    number_digit_division_t low = num_integer_divide_digit(high.remainder, input[0], y);
    unsigned __int128 quotient = (unsigned __int128)high.quotient << 64 | low.quotient;
    uint64_t complement = y - low.remainder;
    if (low.remainder > complement || (low.remainder == complement && (quotient & 1))) {
        if (++quotient == 0)
            return numf_capture_word(1, scale + 128, negative, precision);
    }
    return numf_capture_rounded_pair(quotient, scale, negative, precision);
}

/* Stored-word and exact-ratio callers share the same bounded quotient, remainder and capture policy. */
#if defined(MARS_NUMF_PAIR_ROUND_NATIVE)
numf_t *numf_divide_word_wide(uint64_t x, uint64_t y, __int128 scale, bool negative, size_t precision)
#else
numf_t *numf_divide_word(uint64_t x, uint64_t y, __int128 scale, bool negative, size_t precision)
#endif
{
    if (y == 1)
        return numf_round_exact_pair(x, scale, negative, precision);
    if (x == y)
        return numf_capture_word(1, scale, negative, precision);
    int exponent = (int)__builtin_clzll(y) - (int)__builtin_clzll(x);
    bool above = exponent >= 0 ? (unsigned __int128)x >= (unsigned __int128)y << exponent :
                                 (unsigned __int128)x << -exponent >= y;
    exponent += above;
    int shift = (int)precision - exponent;
    if (precision > 64)
        return divide_word_pair(x, y, (unsigned)shift, scale + exponent - precision, negative, precision);
    unsigned __int128 numerator = x;
    uint64_t denominator = y;
    if (shift >= 0)
        numerator <<= shift;
    else
        denominator <<= -shift;
    number_digit_division_t digit = num_integer_divide_digit(numerator >> 64, (uint64_t)numerator, denominator);
    unsigned __int128 quotient = digit.quotient;
    uint64_t complement = denominator - digit.remainder;
    if (digit.remainder > complement || (digit.remainder == complement && (quotient & 1)))
        ++quotient;
    uint64_t low = (uint64_t)quotient;
    unsigned trailing = low ? (unsigned)__builtin_ctzll(low) : 64;
    return numf_capture_word((uint64_t)(quotient >> trailing), scale + exponent - precision + trailing,
                             negative, precision);
}

/* Once a guard is clear, discarded words cannot change nearest rounding. With a set guard, the
 * first non-zero discarded fragment proves the direction; scanning later fragments repeats that proof. */
static bool word_rounding_increment(const uint64_t *words, size_t drop, uint64_t retained_low, int tail)
{
    if (!drop)
        return false;
    size_t guard_word = (drop - 1) / 64;
    unsigned guard_bit = (drop - 1) % 64;
    if (!((words[guard_word] >> guard_bit) & 1))
        return false;
    if (words[guard_word] & ((UINT64_C(1) << guard_bit) - 1))
        return true;
    for (size_t i = 0; i < guard_word; ++i) {
        if (words[i])
            return true;
    }
    return tail ? tail > 0 : (retained_low & 1);
}

/* A product of two two-word significands needs only four source words and a two-word rounded result. */
static size_t rounded_short_span(uint64_t *output, const uint64_t *words, size_t count,
                                  __int128 *scale, size_t precision, int tail)
{
    size_t bits = (count - 1) * 64 + 64 - (unsigned)__builtin_clzll(words[count - 1]);
    size_t drop = bits - precision, whole = drop / 64;
    unsigned part = drop % 64;
    uint64_t low = words[whole] >> part;
    uint64_t high = whole + 1 < count ? words[whole + 1] >> part : 0;
    if (part) {
        if (whole + 1 < count)
            low |= words[whole + 1] << (64 - part);
        if (whole + 2 < count)
            high |= words[whole + 2] << (64 - part);
    }
    unsigned __int128 rounded = low | (unsigned __int128)high << 64;
    __int128 result_scale = *scale + drop;
    if (word_rounding_increment(words, drop, low, tail)) {
        if (++rounded == 0) {
            *scale = result_scale + 128;
            return rounded_pair(output, 1, scale, precision, 0);
        }
    }
    /* The guard/sticky decision already rounded this value. A carry can only produce an exact
     * power of two, so canonicalisation suffices; a second precision-rounding plan repeats work. */
    return canonical_pair_words(output, rounded, scale, drop);
}

static numf_t *round_short_span(const uint64_t *words, size_t count, __int128 scale,
                               bool negative, size_t precision, int tail)
{
    uint64_t output[2];
    __int128 exponent = scale;
    size_t used = rounded_short_span(output, words, count, &exponent, precision, tail);
    if (used == SIZE_MAX)
        return NULL;
    if (used > 2) {
        errno = EOVERFLOW;
        return NULL;
    }
    return capture(output, used, (int64_t)exponent, negative, precision);
}

static uint64_t shifted_word(const uint64_t *words, size_t count, size_t index, unsigned part)
{
    return index < count ? words[index] >> part |
        (part && index + 1 < count ? words[index + 1] << (64 - part) : 0) : 0;
}

typedef struct {
    size_t dropped;
    size_t bits;
    int64_t scale;
    bool increment;
} word_rounding_plan_t;

/* A whole zero/all-one low word is unusual; only this case needs to inspect further retained words. */
static __attribute__((noinline, cold)) size_t word_trailing_scan(const uint64_t *words, size_t count,
                                                               size_t whole, unsigned part, bool increment)
{
    size_t offset = 0;
    uint64_t candidate;
    do {
        ++offset;
        uint64_t word = shifted_word(words, count, whole + offset, part);
        candidate = increment ? ~word : word;
    } while (!candidate);
    return offset * 64 + (unsigned)__builtin_ctzll(candidate);
}

/* A decided rounding direction shares one canonical retained-span plan across arithmetic and integers. */
static bool canonical_word_plan(const uint64_t *words, size_t count, int64_t scale,
                                size_t drop, bool increment, word_rounding_plan_t *plan)
{
    size_t bits = (count - 1) * 64 + 64 - (unsigned)__builtin_clzll(words[count - 1]);
    size_t whole = drop / 64;
    unsigned part = drop % 64;
    uint64_t low = shifted_word(words, count, whole, part);
    /* Without an increment, remove the retained value's low zeros. With an increment, its low ones
     * become zeros and the next zero becomes one. All surviving higher bits remain unchanged: find
     * this position in the source, shift once, then set that one bit without a carry chain. */
    uint64_t candidate = increment ? ~low : low;
    size_t trailing = candidate ? (unsigned)__builtin_ctzll(candidate) :
        word_trailing_scan(words, count, whole, part, increment);
    if (!add_scale(&scale, drop + trailing))
        return false;
    size_t removed = drop + trailing;
    *plan = (word_rounding_plan_t){.dropped = removed, .bits = bits > removed ? bits - removed : 1,
                                   .scale = scale, .increment = increment};
    return true;
}

/* Decide rounding and canonical length without materialising the retained digits. */
static bool word_rounding_plan(const uint64_t *words, size_t count, int64_t scale,
                               size_t precision, int tail, word_rounding_plan_t *plan)
{
    size_t bits = (count - 1) * 64 + 64 - (unsigned)__builtin_clzll(words[count - 1]);
    size_t drop = bits > precision ? bits - precision : 0;
    uint64_t low = shifted_word(words, count, drop / 64, drop % 64);
    return canonical_word_plan(words, count, scale, drop,
                               word_rounding_increment(words, drop, low, tail), plan);
}

static size_t apply_word_plan(uint64_t *output, const uint64_t *words, size_t count,
                              const word_rounding_plan_t *plan)
{
    /* The plan already proves the final canonical span. Copy its shifted digits directly, including
     * the carry-to-power-of-two case, rather than validating and trimming an integer shift again. Exact
     * and lower-address aliases use forward movement; aligned spans retain memmove semantics. */
    size_t used = (plan->bits + 63) / 64, whole = plan->dropped / 64;
    unsigned part = plan->dropped % 64;
    if (whole >= count)
        output[0] = 0;
    else if (!part)
        memmove(output, words + whole, used * sizeof(uint64_t));
    else if (used >= 12) {
        bool following = whole + used < count;
        uint64_t last = following ? shifted_word(words, count, whole + used - 1, part) : 0;
        num_integer_shift_right_span(output, words + whole, used, part);
        if (following)
            output[used - 1] = last;
    } else {
        bool final = whole + used == count;
        size_t paired = used - final;
        for (size_t i = 0; i < paired; ++i)
            output[i] = words[whole + i] >> part | words[whole + i + 1] << (64 - part);
        if (final)
            output[used - 1] = words[count - 1] >> part;
    }
    if (plan->increment)
        output[0] |= 1;
    return used;
}

/* Every accepted word plan shares allocation, exponent checking and canonical movement. */
static numf_t *capture_word_plan(const uint64_t *words, size_t count, const word_rounding_plan_t *plan,
                                 bool negative, size_t precision)
{
    if (plan->scale > INT64_MAX - (int64_t)(plan->bits - 1)) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t retained = (plan->bits + 63) / 64;
    if (retained <= 2) {
        uint64_t work[2];
        size_t used = apply_word_plan(work, words, count, plan);
        return capture(work, used, plan->scale, negative, precision);
    }
    numf_t *result = allocate_owner(retained, plan->scale, negative, precision);
    if (result)
        apply_word_plan(result->digits, words, count, plan);
    return result;
}

/* Arithmetic callers have already proved a non-zero significant wide span and valid precision. */
static numf_t *round_prepared_wide(const uint64_t *words, size_t count, int64_t scale,
                                   bool negative, size_t precision, int tail)
{
    word_rounding_plan_t plan;
    return word_rounding_plan(words, count, scale, precision, tail, &plan) ?
        capture_word_plan(words, count, &plan, negative, precision) : NULL;
}

/* Complete quotient/remainder rounding needs only trailing-zero canonicalisation and capture. */
numf_t *numf_capture_rounded_words(const uint64_t *words, size_t count, __int128 scale,
                                   bool negative, size_t precision)
{
    if (count <= 2) {
        unsigned __int128 magnitude = words[0];
        if (count == 2)
            magnitude |= (unsigned __int128)words[1] << 64;
        return numf_capture_rounded_pair(magnitude, scale, negative, precision);
    }
    size_t whole = 0;
    while (!words[whole])
        ++whole;
    size_t trailing = whole * 64 + (unsigned)__builtin_ctzll(words[whole]);
    if (__builtin_add_overflow(scale, (__int128)trailing, &scale) || scale < INT64_MIN || scale > INT64_MAX) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t bits = (count - 1) * 64 + 64 - (unsigned)__builtin_clzll(words[count - 1]) - trailing;
    word_rounding_plan_t plan = {.dropped = trailing, .bits = bits, .scale = (int64_t)scale};
    return capture_word_plan(words, count, &plan, negative, precision);
}

/* Round exact source bits once and retain every binary factor in the checked exponent. */
numf_t *numf_round_tail(const uint64_t *words, size_t count, int64_t scale, bool negative, size_t precision, int tail)
{
    if ((!words && count) || !num_precision_valid(precision) || count > (size_t)INT64_MAX / 64 || tail < -1 || tail > 1) {
        errno = EINVAL;
        return NULL;
    }
    while (count && !words[count - 1])
        --count;
    if (!count)
        return capture(NULL, 0, 0, negative, precision);
    if (count <= 2) {
        unsigned __int128 magnitude = words[0];
        if (count == 2)
            magnitude |= (unsigned __int128)words[1] << 64;
        return numf_round_pair(magnitude, scale, negative, precision, tail);
    }
    if (count <= 4 && precision <= 128)
        return round_short_span(words, count, scale, negative, precision, tail);
    return round_prepared_wide(words, count, scale, negative, precision, tail);
}

/* Views and owning operands share the same exact accumulation and final canonicalisation. */
static numf_t *finish_shifted_sum(numf_t *result, const uint64_t *high, const uint64_t *low, unsigned shift)
{
    size_t count = result->count - 1;
    uint64_t top = num_integer_add_shifted_words(result->digits, high, low, count, shift);
    result->digits[count] = top;
    count += top != 0;
    word_rounding_plan_t plan;
    if (!word_rounding_plan(result->digits, count, result->scale, result->precision, 0, &plan)) {
        numf_free(result);
        return NULL;
    }
    if (plan.scale > INT64_MAX - (int64_t)(plan.bits - 1)) {
        errno = EOVERFLOW;
        numf_free(result);
        return NULL;
    }
    result->count = apply_word_plan(result->digits, result->digits, count, &plan);
    result->scale = plan.scale;
    result->short_bits = plan.bits <= 128 ? (unsigned char)plan.bits : 0;
    if (plan.bits <= 53 && plan.scale >= -1074 && plan.scale + (int64_t)(plan.bits - 1) <= 1022) {
        uint64_t word = result->digits[0];
        cache_native_word(result, word, (unsigned)plan.bits, exact_component(word, plan.scale, (unsigned)plan.bits));
    }
    return result;
}

/* Positive magnitudes can accumulate in their unique destination before its metadata is published. */
static numf_t *sum_shifted_owned(const numf_view_t *high, const numf_view_t *low, unsigned shift,
                                bool negative, size_t precision)
{
    numf_t *result = allocate_owner(high->count + 1, low->scale, negative, precision);
    return result ? finish_shifted_sum(result, high->words, low->words, shift) : NULL;
}

/* Cancellation keeps its bounded scratch separate from the monotone owning addition path. */
static __attribute__((noinline)) numf_t *sum_shifted_scratch(const numf_view_t *high, const numf_view_t *low,
                                                            unsigned shift, bool subtract, bool negative,
                                                            size_t precision)
{
    uint64_t words[129];
    uint64_t top = high->words[high->count - 1] >> (64 - shift);
    if (!subtract) {
        top = num_integer_add_shifted_words(words, high->words, low->words, high->count, shift);
    } else {
        bool reverse = false;
        if (!top) {
            int order = 0;
            for (size_t i = high->count; !order && i-- > 0;) {
                uint64_t aligned = high->words[i] << shift | (i ? high->words[i - 1] >> (64 - shift) : 0);
                order = (aligned > low->words[i]) - (aligned < low->words[i]);
            }
            if (!order)
                return capture(NULL, 0, 0, false, precision);
            reverse = order < 0;
            negative ^= reverse;
        }
        top = num_integer_subtract_shifted_words(words, high->words, low->words, high->count, shift, reverse);
    }
    words[high->count] = top;
    size_t count = high->count + (top != 0);
    while (count && !words[count - 1])
        --count;
    return count > 2 && precision > 128 ?
        round_prepared_wide(words, count, low->scale, negative, precision, 0) :
        numf_round_tail(words, count, low->scale, negative, precision, 0);
}

/* Fused neighbour sums round at the owning boundary, without validating their proved span again. */
numf_t *numf_sum_shifted_views(const numf_view_t *high, const numf_view_t *low, unsigned shift,
                               bool subtract, bool negative, size_t precision)
{
    if (!subtract && high->count > 2 && precision > 128)
        return sum_shifted_owned(high, low, shift, negative, precision);
    return sum_shifted_scratch(high, low, shift, subtract, negative, precision);
}

static unsigned pair_bits(unsigned __int128 value)
{
    uint64_t high = value >> 64;
    return high ? 128 - (unsigned)__builtin_clzll(high) : 64 - (unsigned)__builtin_clzll((uint64_t)value);
}

/* Compare canonical rounding plans directly; allocate and copy only the single accepted result. */
static __attribute__((noinline)) int round_interval_wide(const uint64_t *lower, const uint64_t *upper, size_t count,
                                                        int64_t scale, bool negative, size_t precision, numf_t **result)
{
    if (count > (size_t)INT64_MAX / 64) {
        errno = EOVERFLOW;
        return -1;
    }
    size_t na = count, nb = count;
    while (na && !lower[na - 1])
        --na;
    while (nb && !upper[nb - 1])
        --nb;
    if (!na || !nb) {
        if (na != nb)
            return 0;
        numf_t *answer = capture(NULL, 0, 0, negative, precision);
        if (!answer)
            return -1;
        *result = answer;
        return 1;
    }
    word_rounding_plan_t a, b;
    if (!word_rounding_plan(lower, na, scale, precision, 0, &a))
        return -1;
    size_t bits = (nb - 1) * 64 + 64 - (unsigned)__builtin_clzll(upper[nb - 1]);
    size_t drop = bits > precision ? bits - precision : 0, whole = drop / 64;
    unsigned part = drop % 64;
    if (na == nb && !((lower[whole] ^ upper[whole]) >> part) &&
        !memcmp(lower + whole + 1, upper + whole + 1, (na - whole - 1) * sizeof(uint64_t))) {
        /* The unrounded retained integers agree, so equal guard/sticky decisions prove equal
         * rounded endpoints without building a second canonical plan or a second digit span. */
        if (a.increment != word_rounding_increment(upper, drop, upper[whole] >> part, 0))
            return 0;
        goto accepted;
    }
    if (!word_rounding_plan(upper, nb, scale, precision, 0, &b))
        return -1;
    if (a.bits != b.bits || a.scale != b.scale)
        return 0;
    size_t used = (a.bits + 63) / 64, aw = a.dropped / 64, bw = b.dropped / 64;
    unsigned ap = a.dropped % 64, bp = b.dropped % 64;
    if (na == nb && a.dropped == b.dropped && a.increment == b.increment) {
        /* Equal plans retain the same contiguous source bits. An increment replaces their
         * lowest surviving bit by one, so omit that bit from the equality check as well. */
        size_t start = a.dropped + a.increment, whole = start / 64;
        unsigned part = start % 64;
        if (whole < na && (((lower[whole] ^ upper[whole]) >> part) ||
            memcmp(lower + whole + 1, upper + whole + 1, (na - whole - 1) * sizeof(uint64_t))))
            return 0;
    } else {
        for (size_t i = 0; i < used; ++i) {
            uint64_t left = shifted_word(lower, na, aw + i, ap) | (!i && a.increment);
            uint64_t right = shifted_word(upper, nb, bw + i, bp) | (!i && b.increment);
            if (left != right)
                return 0;
        }
    }
accepted:
    if (a.scale > INT64_MAX - (int64_t)(a.bits - 1)) {
        errno = EOVERFLOW;
        return -1;
    }
    size_t accepted_words = (a.bits + 63) / 64;
    numf_t *answer;
    if (accepted_words <= 2) {
        uint64_t words[2];
        apply_word_plan(words, lower, na, &a);
        answer = capture(words, accepted_words, a.scale, negative, precision);
    } else {
        answer = allocate_owner(accepted_words, a.scale, negative, precision);
        if (answer)
            apply_word_plan(answer->digits, lower, na, &a);
    }
    if (!answer)
        return -1;
    *result = answer;
    return 1;
}

/* Equal-width short endpoints share a quantisation grid; canonicalise only the accepted result. */
int numf_round_interval_words(const uint64_t *lower, const uint64_t *upper, size_t count, int64_t scale,
                               bool negative, size_t precision, numf_t **result)
{
    if (!result || (!lower && count) || (!upper && count) || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (count <= 2 && scale <= INT64_MAX - 127) {
        unsigned __int128 a = count ? lower[0] : 0, b = count ? upper[0] : 0;
        if (count == 2) {
            a |= (unsigned __int128)lower[1] << 64;
            b |= (unsigned __int128)upper[1] << 64;
        }
        __int128 exponent = scale;
        if (a != b) {
            unsigned bits = b ? pair_bits(b) : 0;
            if (!a || !b || pair_bits(a) != bits)
                return round_interval_wide(lower, upper, count, scale, negative, precision, result);
            if (bits <= precision)
                return 0;
            unsigned drop = bits - (unsigned)precision;
            unsigned __int128 half = (unsigned __int128)1 << (drop - 1), mask = half | (half - 1);
            unsigned __int128 ra = a & mask, rb = b & mask;
            a >>= drop;
            b >>= drop;
            a += ra > half || (ra == half && (a & 1));
            b += rb > half || (rb == half && (b & 1));
            if (a != b)
                return 0;
            exponent += drop;
            /* Agreement has already completed nearest-even rounding. Canonicalise the accepted
             * digits directly, without asking the exact-pair kernel to round the same value again. */
            uint64_t low = (uint64_t)a, high = (uint64_t)(a >> 64);
            unsigned trailing = low ? (unsigned)__builtin_ctzll(low) :
                                      64u + (unsigned)__builtin_ctzll(high);
            a >>= trailing;
            exponent += trailing;
            if (exponent > INT64_MAX) {
                errno = EOVERFLOW;
                return -1;
            }
            numf_t *answer = numf_capture_short_value(a, pair_bits(a), (int64_t)exponent, negative, precision);
            if (!answer)
                return -1;
            *result = answer;
            return 1;
        }
        numf_t *answer = numf_round_exact_pair(a, exponent, negative, precision);
        if (!answer)
            return -1;
        *result = answer;
        return 1;
    }
    return round_interval_wide(lower, upper, count, scale, negative, precision, result);
}

/* Exceptional exponent cancellation shares normal rounding; ordinary scales retain the narrow fast path. */
numf_t *numf_round_scaled_words(const uint64_t *words, size_t count, __int128 scale,
                               bool negative, size_t precision, int tail)
{
    if (scale >= INT64_MIN && scale <= INT64_MAX)
        return numf_round_tail(words, count, (int64_t)scale, negative, precision, tail);
    numf_t *rounded = numf_round_tail(words, count, 0, negative, precision, tail);
    if (!rounded || !rounded->count)
        return rounded;
    if (__builtin_add_overflow(scale, (__int128)rounded->scale, &scale) || scale < INT64_MIN || scale > INT64_MAX) {
        numf_free(rounded);
        errno = EOVERFLOW;
        return NULL;
    }
    numf_view_t view;
    numf_borrow(rounded, &view);
    numf_t *result = capture(view.words, view.count, (int64_t)scale, negative, precision);
    numf_free(rounded);
    return result;
}

/* Ordinary construction uses unbiased ties-to-even rounding. */
numf_t *numf_from_words(const uint64_t *words, size_t count, int64_t scale, bool negative, size_t precision)
{
    return numf_round_tail(words, count, scale, negative, precision, 0);
}

/* Stored native inputs may contain more supplied digits than their subsequent arithmetic budget. */
numf_t *numf_capture_words(const uint64_t *words, size_t count, int64_t scale, bool negative, size_t precision)
{
    if (!num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    if (count > SIZE_MAX / 64) { errno = EOVERFLOW; return NULL; }
    size_t capture = count * 64 > precision ? count * 64 : precision;
    numf_t *result = numf_from_words(words, count, scale, negative, capture);
    if (result) result->precision = precision;
    return result;
}

/* Numerical seeds share a two-word estimate; each owning mathematical family still certifies its result. */
double numf_trial_value(const numf_view_t *source)
{
    if (!source->count)
        return source->negative ? -0.0 : 0.0;
    __int128 scale = (__int128)source->scale + 64 * (source->count - 1);
    if (scale < -1200)
        return source->negative ? -0.0 : 0.0;
    if (scale > 1000)
        return source->negative ? -INFINITY : INFINITY;
    double value = ldexp((double)source->words[source->count - 1], (int)scale);
    if (source->count > 1)
        value += ldexp((double)source->words[source->count - 2], (int)scale - 64);
    return source->negative ? -value : value;
}

/* Share exact finite binary64 decoding with allocation-free mathematical coefficient views. */
uint64_t numf_double_parts(double number, int64_t *scale, bool *negative)
{
    uint64_t encoded;
    memcpy(&encoded, &number, sizeof(encoded));
    unsigned exponent = (encoded >> 52) & 2047;
    uint64_t magnitude = (encoded & UINT64_C(0xfffffffffffff)) | (exponent ? UINT64_C(1) << 52 : 0);
    *negative = encoded >> 63;
    *scale = exponent ? (int64_t)exponent - 1023 - 52 : -1074;
    if (magnitude) {
        unsigned trailing = __builtin_ctzll(magnitude);
        *scale += trailing;
        magnitude >>= trailing;
    }
    return magnitude;
}

/* The owning entry has already materialised and validated this finite source. */
static void stored_view(const numf_t *value, numf_view_t *view)
{
    view->words = value->digits + (value->storage != NUMF_WORDS);
    view->count = value->count;
    view->precision = value->precision;
    view->scale = value->scale;
    view->negative = value->negative;
    view->qfloat = value->storage != NUMF_WORDS;
}

/* Constant generation and invalid arguments stay outside ordinary read-only borrowing frames. */
static __attribute__((noinline, cold)) bool borrow_materialised(const numf_t *value, size_t precision,
                                                               numf_view_t *view)
{
    if (!value || !view) {
        errno = EINVAL;
        return false;
    }
    bool named = numf_is_immortal(value);
    value = materialised(value, precision);
    if (!value)
        return false;
    if (numf_classification(value) != NUMF_CLASS_FINITE) { errno = EDOM; return false; }
    stored_view(value, view);
    if (named)
        view->precision = precision;
    return true;
}

/* Reading the default belongs with shared-identity generation, outside the ordinary leaf entry. */
static __attribute__((noinline, cold)) bool borrow_current(const numf_t *value, numf_view_t *view)
{
    return borrow_materialised(value, numf_precision(value), view);
}

/* Ordinary owners and named snapshots already contain every bit required at their own stored precision. */
bool numf_borrow(const numf_t *value, numf_view_t *view)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata && view) {
        *view = (numf_view_t){.words = (const uint64_t *)value, .count = inline_magnitude(value) != 0,
            .precision = inline_precision(metadata), .scale = inline_scale(metadata),
            .negative = (metadata >> 62) & 1, .qfloat = true};
        return true;
    }
    if (value && view && value->storage < NUMF_NAMED) {
        stored_view(value, view);
        return true;
    }
    return borrow_current(value, view);
}

/* Only ordinary captured digits enter the non-generating concrete arithmetic boundary. */
static bool borrow_ordinary_view(const numf_t *value, numf_view_t *view)
{
    if (inline_metadata(value)) return numf_borrow(value, view);
    if (!value || !view || value->constant_id || value->storage >= NUMF_NAMED) return false;
    stored_view(value, view);
    return true;
}

/* Single and Cartesian borrowing use the same non-generating representation admission. */
bool numf_borrow_ordinary(const numf_t *value, numf_view_t *view)
{
    return borrow_ordinary_view(value, view);
}

/* Four captures share one concrete entry without retaining any intermediate real envelope. */
bool numf_borrow_ordinary_four(const numf_t *const values[4], numf_view_t views[4])
{
    return borrow_ordinary_view(values[0], views) && borrow_ordinary_view(values[1], views + 1) &&
           borrow_ordinary_view(values[2], views + 2) && borrow_ordinary_view(values[3], views + 3);
}

/* Only a shared identity or a named snapshot widened beyond its capture requires constant generation. */
bool numf_borrow_prec(const numf_t *value, size_t precision, numf_view_t *view)
{
    if (inline_metadata(value)) return numf_borrow(value, view);
    if (value && view && value->storage < NUMF_NAMED && (!value->constant_id ||
        (value->storage != NUMF_NAMED && precision <= value->precision))) {
        stored_view(value, view);
        return true;
    }
    return borrow_materialised(value, precision, view);
}

/* Keep lazy constant generation outside ordinary metadata-query frames. */
static __attribute__((noinline, cold)) const numf_t *observation_materialised(const numf_t *value)
{
    return materialised(value, numf_precision(value));
}

/* Native output requests enough digits from a shared identity; explicit snapshots remain ordinary stored inputs. */
static __attribute__((noinline, cold)) const numf_t *native_materialised(const numf_t *value, size_t minimum)
{
    size_t precision = numf_precision(value);
    return materialised(value, precision < minimum ? minimum : precision);
}

/* Short owners already retain their exact canonical width, including zero. */
size_t numf_significand_bits(const numf_t *value)
{
    if (inline_metadata(value)) {
        uint64_t word = inline_magnitude(value);
        return word ? 64u - (unsigned)__builtin_clzll(word) : 0;
    }
    if (!value) return 0;
    if (value->storage == NUMF_NAMED) value = observation_materialised(value);
    if (!value) return 0;
    if (value->count <= 2) return value->short_bits;
    unsigned high = 64u - (unsigned)__builtin_clzll(value->digits[value->count - 1]);
    if (value->count - 1 > (SIZE_MAX - high) / 64) { errno = EOVERFLOW; return 0; }
    return (value->count - 1) * 64 + high;
}

/* Read the canonical word beside its optional exact binary64 cache, preserving failed outputs. */
bool numf_significand_u64(const numf_t *value, uint64_t *mantissa)
{
    if (inline_metadata(value)) {
        uint64_t word = inline_magnitude(value);
        if (!word || !mantissa) return false;
        *mantissa = word;
        return true;
    }
    if (!value || !mantissa) return false;
    if (value->storage == NUMF_NAMED) value = observation_materialised(value);
    if (!value || value->count != 1) return false;
    *mantissa = value->digits[value->storage != NUMF_WORDS];
    return true;
}

/* Compare discarded source bits with the exact halfway point, without any hardware rounding. */
static bool round_binary64_up(const uint64_t *words, int64_t shift, uint64_t retained)
{
    if (shift <= 0) return false;
    size_t guard_index = (size_t)((shift - 1) / 64);
    unsigned guard_offset = (unsigned)((shift - 1) % 64);
    /* Every non-zero owner has an odd significand, so any suffix below the guard is non-zero. */
    return ((words[guard_index] >> guard_offset) & 1) && (shift > 1 || (retained & 1));
}

/* Encode normal and subnormal IEEE results directly, including signed zero and overflow ties. */
static double dyadic_double(const uint64_t *words, size_t count, int64_t scale, bool negative, size_t short_bits)
{
    _Static_assert(sizeof(double) == sizeof(uint64_t) && DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024,
                   "This conversion requires IEEE binary64");
    uint64_t encoded = negative ? UINT64_C(1) << 63 : 0;
    if (count) {
        /* Valid owner precision bounds the significand below INT64_MAX/4. Only its scale can overflow. */
        int64_t bits = count <= 2 ? (int64_t)short_bits :
            (int64_t)((count - 1) * 64 + 64 - __builtin_clzll(words[count - 1]));
        int64_t exponent;
        if (__builtin_add_overflow(scale, bits - 1, &exponent) || exponent > 1023) {
            encoded |= UINT64_C(0x7ff0000000000000);
        } else if (exponent >= -1075) {
            bool normal = exponent >= -1022;
            int64_t shift = normal ? bits - 53 : -1074 - scale;
            uint64_t leading = 0;
            if (shift < 0) {
                leading = words[0] << (unsigned)-shift;
            } else if (shift < bits) {
                size_t index = (size_t)(shift / 64);
                unsigned offset = (unsigned)(shift % 64);
                leading = words[index] >> offset;
                if (offset && index + 1 < count)
                    leading |= words[index + 1] << (64 - offset);
            }
            if (round_binary64_up(words, shift, leading)) ++leading;
            if (normal) {
                if (leading == (UINT64_C(1) << 53)) { leading >>= 1; ++exponent; }
                encoded |= exponent > 1023 ? UINT64_C(0x7ff0000000000000) :
                    ((uint64_t)(exponent + 1023) << 52) | (leading & UINT64_C(0x000fffffffffffff));
            } else {
                encoded |= leading;
            }
        }
    }
    double result;
    memcpy(&result, &encoded, sizeof(result));
    return result;
}

/* Reuse an exact native cache when available; wider owners retain their original guard and sticky bits. */
__attribute__((flatten)) double numf_to_double(const numf_t *value)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata) return inline_double(value, metadata);
    if (!value) { errno = EINVAL; return NAN; }
    if (value->storage >= NUMF_SPECIAL_INFINITY)
        return value->storage == NUMF_SPECIAL_NAN ? NAN : value->negative ? -INFINITY : INFINITY;
    if (value->storage == NUMF_NAMED) value = native_materialised(value, 53);
    if (!value) return NAN;
    if (value->storage == NUMF_EXACT_DOUBLE || value->storage == NUMF_QFLOAT) {
        double native = stored_native(value);
        return value->negative ? -native : native;
    }
    return dyadic_double(value->digits, value->count, value->scale, value->negative, value->short_bits);
}

/* A jammed canonical word shares the same normal/subnormal encoder as a complete finite owner. */
double numf_word_to_double(uint64_t magnitude, int64_t scale, bool negative)
{
    size_t bits = magnitude ? 64u - (unsigned)__builtin_clzll(magnitude) : 0;
    return dyadic_double(&magnitude, magnitude != 0, scale, negative, bits);
}

/* Keep view storage and the general binary64 encoder outside the ordinary native-pair entry's frame. */
static __attribute__((noinline)) qfloat_t general_qfloat(const numf_t *value)
{
    double high = numf_to_double(value);
    if (!value->count || !isfinite(high)) return (qfloat_t){high, 0};
    numf_view_t source;
    stored_view(value, &source);
    return numf_view_to_qfloat(&source, high);
}

/* Exact native caches need no residual work; other original digits enter the shared virtual-tail splitter. */
qfloat_t numf_to_qfloat(const numf_t *value)
{
    if (inline_metadata(value)) return (qfloat_t){numf_to_double(value), 0};
    if (!value) { errno = EINVAL; return QF_NAN; }
    if (value->storage >= NUMF_SPECIAL_INFINITY) return (qfloat_t){numf_to_double(value), 0};
    if (value->storage == NUMF_NAMED) value = native_materialised(value, 128);
    if (!value) return QF_NAN;
    if (value->storage != NUMF_WORDS) {
        double high = stored_native(value);
        return (qfloat_t){value->negative ? -high : high, 0};
    }
    if (value->scale > 1023) {
        uint64_t encoded = (uint64_t)value->negative << 63 | UINT64_C(0x7ff0000000000000);
        double high;
        memcpy(&high, &encoded, sizeof(high));
        return (qfloat_t){high, 0};
    }
    /* Short normal pairs have at most one discarded word: split it directly, without rebuilding a view. */
    if (value->short_bits > 53 && value->short_bits <= 106 &&
        (uint64_t)value->scale + 1022 <= 2045u - value->short_bits) {
        unsigned dropped = value->short_bits - 53;
        uint64_t leading = value->digits[0] >> dropped;
        if (value->count == 2) leading |= value->digits[1] << (64 - dropped);
        uint64_t mask = (UINT64_C(1) << dropped) - 1;
        uint64_t tail = value->digits[0] & mask;
        bool upwards = ((tail >> (dropped - 1)) & 1) & ((dropped > 1) | (leading & 1));
        leading += upwards;
        int64_t exponent = value->scale + value->short_bits - 1;
        /* Keeping the implicit bit in the addition also propagates a rounding carry into the exponent. */
        uint64_t encoded = (uint64_t)value->negative << 63 |
                           (((uint64_t)(exponent + 1022) << 52) + leading);
        double high;
        memcpy(&high, &encoded, sizeof(high));
        uint64_t residual = upwards ? -tail & mask : tail;
        /* At most53 bits make this signed conversion exact in every hardware rounding mode. The
         * proven normal output range permits an exact exponent adjustment without a floating multiply. */
        double native = (double)(int64_t)residual;
        memcpy(&encoded, &native, sizeof(encoded));
        encoded += (uint64_t)value->scale << 52;
        encoded |= (uint64_t)(value->negative != upwards) << 63;
        double low;
        memcpy(&low, &encoded, sizeof(low));
        return (qfloat_t){high, low};
    }
    return general_qfloat(value);
}

/* Ordinary leading exponents need no temporary view; shared identities retain materialisation. */
__int128 numf_top(const numf_t *x)
{
    uint64_t metadata = inline_metadata(x);
    if (metadata) {
        uint64_t word = inline_magnitude(x);
        return word ? inline_scale(metadata) + 64 - (unsigned)__builtin_clzll(word) : INT64_MIN;
    }
    if (x && x->storage != NUMF_NAMED) {
        if (!x->count) return INT64_MIN;
        const uint64_t *words = x->digits + (x->storage != NUMF_WORDS);
        return (__int128)x->scale + (x->count - 1) * 64 + 64 - __builtin_clzll(words[x->count - 1]);
    }
    numf_view_t v;
    if (!numf_borrow(x, &v) || !v.count)
        return INT64_MIN;
    return (__int128)v.scale + (v.count - 1) * 64 + 64 - __builtin_clzll(v.words[v.count - 1]);
}

static uint64_t leading_word_unchecked(const numf_view_t *value, unsigned shift, size_t offset)
{
    size_t index = value->count - 1 - offset;
    return value->words[index] << shift |
           (shift && index ? value->words[index - 1] >> (64 - shift) : 0);
}

static uint64_t leading_word(const numf_view_t *value, unsigned shift, size_t offset)
{
    return offset < value->count ? leading_word_unchecked(value, shift, offset) : 0;
}

/* Inspect only the shared leading bits, avoiding a rounded subtraction and its temporary owner. */
size_t numf_common_prefix(const numf_t *x, const numf_t *y, size_t limit)
{
    numf_view_t a, b;
    if (!numf_borrow(x, &a) || !numf_borrow(y, &b) || !a.count || !b.count || a.negative != b.negative)
        return 0;
    unsigned shift_a = (unsigned)__builtin_clzll(a.words[a.count - 1]);
    unsigned shift_b = (unsigned)__builtin_clzll(b.words[b.count - 1]);
    __int128 top_a = (__int128)a.scale + a.count * 64 - shift_a;
    __int128 top_b = (__int128)b.scale + b.count * 64 - shift_b;
    if (top_a != top_b)
        return 0;
    size_t count = a.count > b.count ? a.count : b.count;
    for (size_t i = 0; i < count && i * 64 < limit; ++i) {
        uint64_t difference = leading_word(&a, shift_a, i) ^ leading_word(&b, shift_b, i);
        if (difference) {
            size_t common = i * 64 + (unsigned)__builtin_clzll(difference);
            return common < limit ? common : limit;
        }
    }
    return limit;
}

/* Borrowed finite views share the same exact leading-word comparison as owning operands. */
int numf_order_views(const numf_view_t *left, const numf_view_t *right)
{
    int sa = left->count ? left->negative ? -1 : 1 : 0;
    int sb = right->count ? right->negative ? -1 : 1 : 0;
    if (sa != sb || !sa)
        return (sa > sb) - (sa < sb);
    size_t ba = (left->count - 1) * 64 + 64 - __builtin_clzll(left->words[left->count - 1]);
    size_t bb = (right->count - 1) * 64 + 64 - __builtin_clzll(right->words[right->count - 1]);
    __int128 top_a = (__int128)left->scale + ba, top_b = (__int128)right->scale + bb;
    if (top_a != top_b)
        return sa * ((top_a > top_b) - (top_a < top_b));
    size_t common = left->count < right->count ? left->count : right->count;
    unsigned shift_a = (64 - ba % 64) % 64, shift_b = (64 - bb % 64) % 64;
    for (size_t i = 0; i < common; ++i) {
        uint64_t a = leading_word_unchecked(left, shift_a, i);
        uint64_t b = leading_word_unchecked(right, shift_b, i);
        if (a != b)
            return sa * ((a > b) - (a < b));
    }
    if (left->count != right->count) {
        bool left_longer = left->count > right->count;
        const numf_view_t *longer = left_longer ? left : right;
        unsigned shift = left_longer ? shift_a : shift_b;
        int direction = left_longer ? sa : -sa;
        /* An odd low word proves a non-zero unexamined suffix; integer views may be even. */
        if (longer->words[0] & 1) return direction;
        for (size_t i = common; i < longer->count; ++i)
            if (leading_word_unchecked(longer, shift, i)) return direction;
    }
    return 0;
}

/* Keep the shared view comparison inside this hot owner query without duplicating its source. */
/* Cache generations may contain guard bits; numerical comparison observes each handle's declared point precision. */
static __attribute__((noinline, cold)) int order_constant_points(const numf_t *x, const numf_t *y,
                                                               const numf_view_t *a, const numf_view_t *b)
{
    const numf_t *sources[] = {x, y};
    numf_view_t views[] = {*a, *b};
    numf_t *rounded[2] = {0};
    bool ok = true;
    for (unsigned i = 0; ok && i < 2; ++i)
        if (sources[i]->storage == NUMF_NAMED) {
            rounded[i] = numf_from_words(views[i].words, views[i].count, views[i].scale, views[i].negative,
                                         numf_precision(sources[i]));
            ok = rounded[i] && numf_borrow(rounded[i], views + i);
        }
    int order = ok ? numf_order_views(views, views + 1) : 0;
    numf_free(rounded[1]);
    numf_free(rounded[0]);
    return order;
}

__attribute__((flatten)) int numf_order(const numf_t *x, const numf_t *y)
{
    inline_scratch_t inline_x;
    x = expand_inline(x, &inline_x);
    inline_scratch_t inline_y;
    y = expand_inline(y, &inline_y);
    if (x && y && x->constant_id && x->constant_id <= NUMF_CONST_COUNT && x->constant_id == y->constant_id)
        return 0;
    if (x && y && x->constant_id && y->constant_id &&
        ((x->constant_id == NUMF_CONST_SQRT_HALF + 1 && y->constant_id == NUMF_CONST_SQRT2_OVER_TWO + 1) ||
         (y->constant_id == NUMF_CONST_SQRT_HALF + 1 && x->constant_id == NUMF_CONST_SQRT2_OVER_TWO + 1)))
        return 0;
    numf_view_t a, b;
    if (!numf_borrow(x, &a) || !numf_borrow(y, &b)) {
        numf_class_t first = numf_classification(x), second = numf_classification(y);
        if (first == NUMF_CLASS_NAN || second == NUMF_CLASS_NAN) { errno = EDOM; return 0; }
        if (first == NUMF_CLASS_INVALID || second == NUMF_CLASS_INVALID) { errno = EINVAL; return 0; }
        bool left_infinite = first == NUMF_CLASS_INFINITY, right_infinite = second == NUMF_CLASS_INFINITY;
        if (!left_infinite && !right_infinite) return 0;
        errno = 0;
        if (left_infinite && right_infinite) return (int)y->negative - (int)x->negative;
        return left_infinite ? x->negative ? -1 : 1 : y->negative ? 1 : -1;
    }
    if (x->storage == NUMF_NAMED || y->storage == NUMF_NAMED)
        return order_constant_points(x, y, &a, &b);
    return numf_order_views(&a, &b);
}

/* Ordinary values retain their bits; named snapshots regenerate instead of padding an old approximation. */
numf_t *numf_with_precision(const numf_t *value, size_t precision)
{
    inline_scratch_t inline_value;
    value = expand_inline(value, &inline_value);
    if (value && value->storage >= NUMF_SPECIAL_INFINITY) {
        numf_t *copy = numf_special(numf_classification(value), value->negative, precision);
        if (copy) copy->short_bits = value->short_bits;
        return copy;
    }
    if (value && value->constant_id == NUMF_PI_RECIPE)
        return numf_pi_clone(value, precision);
    if (value && value->constant_id)
        return numf_constant_work((numf_constant_t)(value->constant_id - 1), precision);
    if (value && value->precision == precision)
        return numf_clone(value);
    numf_view_t view;
    return numf_borrow(value, &view) ? numf_from_words(view.words, view.count, view.scale, view.negative, precision) : NULL;
}

/* Scaling preserves proven angles before ordinary canonical words undergo an exact exponent change. */
numf_t *numf_scaled(const numf_t *source, int64_t shift, bool negate, size_t precision)
{
    inline_scratch_t inline_value;
    source = expand_inline(source, &inline_value);
    if (!shift && !negate) return numf_with_precision(source, precision);
    if (source && source->constant_id && source->storage < NUMF_SPECIAL_INFINITY) {
        numf_t *result = NULL;
        if (numf_pi_scaled(source, shift, negate, precision, &result)) return result;
    }
    if (source && !source->constant_id && precision == source->precision)
        return numf_scaled_take(numf_clone(source), shift, negate);
    numf_view_t view;
    if (!numf_borrow(source, &view)) {
        numf_class_t kind = numf_classification(source);
        if (kind != NUMF_CLASS_INFINITY && kind != NUMF_CLASS_NAN) return NULL;
        errno = 0;
        return numf_special(kind, numf_signbit(source) != negate, precision);
    }
    return numf_round_scaled_words(view.words, view.count, (__int128)view.scale + shift,
                                    view.negative != negate, precision, 0);
}

/* Materialised constants own their rounded digits while retaining the identity needed for regeneration. */
numf_t *numf_constant_work(numf_constant_t constant, size_t precision)
{
    const numf_t *cached = numf_constant_borrow(constant, precision);
    numf_view_t view;
    if (!cached || !numf_borrow(cached, &view))
        return NULL;
    numf_t *copy = numf_from_words(view.words, view.count, view.scale, view.negative, precision);
    if (copy)
        copy->constant_id = (unsigned char)(constant + 1);
    return copy;
}

/* Persistent owners return to their allocator; temporary owners rejoin their frame's size class. */
void numf_free(numf_t *value)
{
    if (inline_metadata(value)) return;
    if (value && value->constant_id == NUMF_PI_RECIPE)
        numf_pi_clear(value);
    if (value && value->lifetime == NUMF_TEMPORARY && active_workspace) {
        finite_block_t *block = (finite_block_t *)value - 1;
        block->next = active_workspace->available[block->bucket];
        active_workspace->available[block->bucket] = block;
    } else if (value && value->lifetime == NUMF_POOLED_PERSISTENT)
        num_owned_release(value);
    else if (value && value->lifetime == NUMF_PERSISTENT && !numf_is_immortal(value))
        free(value);
}

/* Scope bookkeeping retains its borrowed payload until removal, outside ordinary release's tail path. */
static __attribute__((noinline)) void destroy_scoped_float(numf_t *payload)
{
    num_scope_forget(payload);
    numf_free(payload);
}

/* Clear the handle before release so the ordinary persistent path can tail-call its allocator. */
void num_float_destroy(number_t *value)
{
    numf_t *payload = (numf_t *)value->storage[0];
    *value = (number_t){0};
    if (num_scope_current)
        destroy_scoped_float(payload);
    else
        numf_free(payload);
}

static size_t embedded_word_size(size_t count)
{
    size_t extra = owner_words(count), alignment = _Alignof(max_align_t);
    if (extra > (SIZE_MAX - sizeof(numf_t) - alignment + 1) / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return 0;
    }
    size_t bytes = sizeof(numf_t) + extra * sizeof(uint64_t);
    return (bytes + alignment - 1) / alignment * alignment;
}

/* The floating implementation alone determines its component byte layout and alignment. */
size_t numf_embedded_size(const numf_t *value)
{
    inline_scratch_t inline_value;
    value = expand_inline(value, &inline_value);
    if (!value || numf_is_immortal(value)) {
        errno = EINVAL;
        return 0;
    }
    return embedded_word_size(value->count);
}

static numf_t *copy_embedded(const numf_t *value, void *storage)
{
    inline_scratch_t inline_value;
    value = expand_inline(value, &inline_value);
    numf_t *result;
    if (value->constant_id == NUMF_PI_RECIPE) {
        result = storage;
        *result = (numf_t){.precision = value->precision, .count = value->count, .negative = value->negative,
            .storage = NUMF_NAMED, .short_bits = value->short_bits, .constant_id = NUMF_PI_RECIPE,
            .lifetime = NUMF_EMBEDDED};
        result->digits[0] = value->digits[0];
        result->digits[1] = value->digits[1];
        result->digits[2] = 0;
        memcpy(result->digits + 3, value->digits + 3, (value->count - 3) * sizeof(uint64_t));
        return result;
    }
    if (value->count <= 2)
        result = memcpy(storage, value, sizeof(numf_t) + 2 * sizeof(uint64_t));
    else
        result = memcpy(storage, value, sizeof(numf_t) + value->count * sizeof(uint64_t));
    result->lifetime = NUMF_EMBEDDED;
    return result;
}

static void initialise_literal(numf_t *value, numf_literal_t literal, size_t precision, numf_lifetime_t lifetime)
{
    bool finite = literal.classification == NUMF_CLASS_FINITE;
    *value = (numf_t){.precision = precision, .count = finite && literal.magnitude,
        .scale = finite && literal.magnitude == 2,
        .negative = literal.classification != NUMF_CLASS_NAN && literal.negative,
        .storage = finite ? literal.magnitude ? NUMF_EXACT_DOUBLE : NUMF_WORDS :
                   literal.classification == NUMF_CLASS_NAN ? NUMF_SPECIAL_NAN : NUMF_SPECIAL_INFINITY,
        .short_bits = finite && literal.magnitude, .lifetime = lifetime};
    value->digits[0] = 0;
    value->digits[1] = 0;
    if (finite && literal.magnitude) {
        store_native(value, (double)literal.magnitude);
        value->digits[1] = 1;
    }
}

static unsigned char *allocate_pair_storage(size_t *prefix, size_t real_bytes, size_t imaginary_bytes)
{
    size_t alignment = _Alignof(max_align_t);
    if (*prefix > SIZE_MAX - alignment + 1) {
        errno = EOVERFLOW;
        return NULL;
    }
    *prefix = (*prefix + alignment - 1) / alignment * alignment;
    if (real_bytes > SIZE_MAX - *prefix || imaginary_bytes > SIZE_MAX - *prefix - real_bytes) {
        errno = EOVERFLOW;
        return NULL;
    }
    return num_owned_allocate(*prefix + real_bytes + imaginary_bytes);
}

static void *capture_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                           const numf_literal_t *literals, size_t precision, size_t r_bytes, size_t i_bytes,
                           numf_t **real_copy, numf_t **imaginary_copy)
{
    unsigned char *parent = allocate_pair_storage(&prefix, r_bytes, i_bytes);
    if (!parent)
        return NULL;
    numf_t *r = real && !r_bytes ? (numf_t *)real : (numf_t *)(parent + prefix);
    numf_t *i = imaginary && !i_bytes ? (numf_t *)imaginary : (numf_t *)(parent + prefix + r_bytes);
    if (real) {
        if (r_bytes) copy_embedded(real, r);
    } else initialise_literal(r, literals[0], precision, NUMF_EMBEDDED);
    if (imaginary) {
        if (i_bytes) copy_embedded(imaginary, i);
    } else initialise_literal(i, literals[1], precision, NUMF_EMBEDDED);
    *real_copy = r;
    *imaginary_copy = i;
    return parent;
}

/* Embedded floats borrow their parent allocation, while all digits are copied away from the source. */
numf_t *numf_copy_embedded(const numf_t *value, void *storage, size_t capacity)
{
    size_t required = numf_embedded_size(value);
    if (!required)
        return NULL;
    if (!storage || (uintptr_t)storage % _Alignof(max_align_t) || capacity < required) {
        errno = EINVAL;
        return NULL;
    }
    return copy_embedded(value, storage);
}

/* Keep private component sizing, allocation and embedding together; the parent owns the returned block. */
void *numf_allocate_embedded_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                                  numf_t **real_copy, numf_t **imaginary_copy, bool *release_components)
{
    if (!real_copy || !imaginary_copy || real_copy == imaginary_copy) {
        errno = EINVAL;
        return NULL;
    }
    size_t r_bytes = numf_embedded_size(real);
    if (!r_bytes)
        return NULL;
    size_t i_bytes = numf_embedded_size(imaginary);
    if (!i_bytes)
        return NULL;
    void *result = capture_pair(prefix, real, imaginary, NULL, 0, r_bytes, i_bytes, real_copy, imaginary_copy);
    if (result && release_components)
        *release_components = numf_is_pi_recipe(real) || numf_is_pi_recipe(imaginary);
    return result;
}

/* Zero coordinates finish before any non-zero rounding plans or embedding frame are created. */
static int sum_pair_zero(const numf_view_t sums[2], size_t precision, numf_literal_t zeros[2])
{
    if (sizeof(uintptr_t) == sizeof(uint64_t) && precision <= 65536 && !sums[0].count && !sums[1].count) {
        zeros[0] = (numf_literal_t){.classification = NUMF_CLASS_FINITE, .negative = sums[0].negative};
        zeros[1] = (numf_literal_t){.classification = NUMF_CLASS_FINITE, .negative = sums[1].negative};
        return 2;
    }
    return 0;
}

/* Already exact coordinate sums round directly into their one persistent Cartesian parent. */
static int capture_sum_pair(size_t prefix, const numf_view_t sources[4], const numf_view_t sums[2], size_t precision,
                            void **parent, numf_t **real, numf_t **imaginary)
{
    word_rounding_plan_t plans[2] = {0};
    bool copies[2] = {false, false};
    size_t bytes[2];
    for (unsigned part = 0; part < 2; ++part) {
        const numf_view_t *sum = sums + part;
        if (sum->count) {
            size_t bits = (sum->count - 1) * 64 + 64 - (unsigned)__builtin_clzll(sum->words[sum->count - 1]);
            copies[part] = (sum->words == sources[part].words || sum->words == sources[part + 2].words) &&
                (sum->words[0] & 1) && bits <= precision;
            if (copies[part]) plans[part] = (word_rounding_plan_t){.bits = bits, .scale = sum->scale};
            else if (!word_rounding_plan(sum->words, sum->count, sum->scale, precision, 0, plans + part)) return -1;
        }
        if (sum->count && plans[part].scale > INT64_MAX - (int64_t)(plans[part].bits - 1)) {
            errno = EOVERFLOW;
            return -1;
        }
        bytes[part] = embedded_word_size((plans[part].bits + 63) / 64);
        if (!bytes[part]) return -1;
    }
    unsigned char *owner = allocate_pair_storage(&prefix, bytes[0], bytes[1]);
    if (!owner) return -1;
    numf_t *parts[2] = {(numf_t *)(owner + prefix), (numf_t *)(owner + prefix + bytes[0])};
    for (unsigned part = 0; part < 2; ++part) {
        numf_t *value = parts[part];
        const word_rounding_plan_t *plan = plans + part;
        *value = (numf_t){.precision = precision, .count = (plan->bits + 63) / 64, .scale = plan->scale,
            .negative = sums[part].negative, .storage = NUMF_WORDS,
            .short_bits = plan->bits <= 128 ? (unsigned char)plan->bits : 0, .lifetime = NUMF_EMBEDDED};
        value->digits[0] = value->digits[1] = 0;
        if (value->count) {
            if (copies[part]) memcpy(value->digits, sums[part].words, value->count * sizeof(uint64_t));
            else apply_word_plan(value->digits, sums[part].words, sums[part].count, plan);
            if (plan->bits <= 53 && plan->scale >= -1074 && plan->scale + (int64_t)plan->bits - 1 <= 1022)
                cache_native_word(value, value->digits[0], (unsigned)plan->bits,
                                    exact_component(value->digits[0], plan->scale, (unsigned)plan->bits));
        }
    }
    *parent = owner; *real = parts[0]; *imaginary = parts[1];
    return 1;
}

/* Non-trivial alignment alone reserves scratch. Source-preserving sums retain their original views. */
static __attribute__((noinline)) int sum_pair_scratch(size_t prefix, const numf_view_t sources[4], bool subtract,
                                                      size_t precision, numf_view_t sums[2],
                                                      void **parent, numf_t **real, numf_t **imaginary,
                                                      numf_literal_t zeros[2])
{
    uint64_t scratch[520];
    int status = numf_sum_exact_pair_views(sources, subtract, scratch, 260, sums);
    if (status < 1) return status;
    int literal = sum_pair_zero(sums, precision, zeros);
    return literal ? literal : capture_sum_pair(prefix, sources, sums, precision, parent, real, imaginary);
}

/* Coordinate alignment and rounding finish before a single persistent allocation is requested. */
int numf_allocate_sum_pair(size_t prefix, const numf_view_t sources[4], bool subtract, size_t precision,
                            void **parent, numf_t **real, numf_t **imaginary, numf_literal_t zeros[2])
{
    numf_view_t sums[2];
    int status = numf_sum_exact_pair_views(sources, subtract, NULL, 0, sums);
    if (status < 0) return -1;
    if (!status)
        return sum_pair_scratch(prefix, sources, subtract, precision, sums, parent, real, imaginary, zeros);
    int literal = sum_pair_zero(sums, precision, zeros);
    return literal ? literal : capture_sum_pair(prefix, sources, sums, precision, parent, real, imaginary);
}

/* A clone may retain only genuinely permanent descriptors; all other source bytes enter the parent. */
void *numf_allocate_cloned_pair(size_t prefix, const numf_t *real, const numf_t *imaginary, unsigned signs,
                                numf_t **real_copy, numf_t **imaginary_copy, bool *release_components)
{
    inline_scratch_t inline_real;
    real = expand_inline(real, &inline_real);
    inline_scratch_t inline_imaginary;
    imaginary = expand_inline(imaginary, &inline_imaginary);
    if (!real || !imaginary || !real_copy || !imaginary_copy || real_copy == imaginary_copy) {
        errno = EINVAL;
        return NULL;
    }
    bool r_shared = !signs && numf_is_immortal(real), i_shared = !signs && numf_is_immortal(imaginary);
    size_t r_bytes = r_shared ? 0 : embedded_word_size(real->count);
    size_t i_bytes = i_shared ? 0 : embedded_word_size(imaginary->count);
    if ((!r_shared && !r_bytes) || (!i_shared && !i_bytes)) return NULL;
    void *result = capture_pair(prefix, real, imaginary, NULL, 0, r_bytes, i_bytes, real_copy, imaginary_copy);
    if (result && signs) {
        (*real_copy)->negative ^= (signs & 1) != 0;
        (*imaginary_copy)->negative ^= (signs & 2) != 0;
    }
    if (result && release_components)
        *release_components = real->constant_id == NUMF_PI_RECIPE || imaginary->constant_id == NUMF_PI_RECIPE;
    return result;
}

/* Native coordinates decide their values first, then initialise their final embedded storage once. */
static __attribute__((noinline)) int decimal_pair_native(size_t prefix, const numf_t *real, const numf_t *imaginary,
                                                        int exponent, size_t precision, numf_decimal_pair_t *result)
{
    if (!real || !imaginary || !result) { errno = EINVAL; return -1; }
    const numf_t *sources[] = {real, imaginary};
    bool zero[2] = {false, false};
    double native[2] = {0, 0};
    for (unsigned part = 0; part < 2; ++part) {
        const numf_t *source = sources[part];
        if (source->storage >= NUMF_SPECIAL_INFINITY) continue;
        if (source->storage < NUMF_NAMED && !source->count) zero[part] = true;
        else {
            if (source->constant_id) return 0;
            numf_view_t view;
            stored_view(source, &view);
            if (!numf_decimal_native_result(&view, exponent, precision, native + part)) return 0;
        }
    }
    size_t stride = embedded_word_size(0);
    unsigned char *parent = allocate_pair_storage(&prefix, stride, stride);
    if (!parent) return -1;
    numf_t *snapshots[] = {(numf_t *)(parent + prefix), (numf_t *)(parent + prefix + stride)};
    for (unsigned part = 0; part < 2; ++part) {
        const numf_t *source = sources[part];
        numf_t *snapshot = snapshots[part];
        if (source->storage >= NUMF_SPECIAL_INFINITY) {
            numf_literal_t literal = {.classification = source->storage == NUMF_SPECIAL_INFINITY ?
                NUMF_CLASS_INFINITY : NUMF_CLASS_NAN, .negative = source->negative};
            initialise_literal(snapshot, literal, precision, NUMF_EMBEDDED);
        } else if (zero[part]) {
            initialise_literal(snapshot, (numf_literal_t){.negative = source->negative},
                                 numf_precision(source), NUMF_EMBEDDED);
        } else {
            int64_t scale;
            bool negative;
            uint64_t word = numf_double_parts(native[part], &scale, &negative);
            *snapshot = (numf_t){.precision = precision, .count = word != 0, .scale = scale,
                .negative = negative, .storage = NUMF_WORDS, .lifetime = NUMF_EMBEDDED};
            snapshot->digits[0] = snapshot->digits[1] = 0;
            if (word) cache_native_word(snapshot, word, 64u - (unsigned)__builtin_clzll(word), fabs(native[part]));
        }
    }
    *result = (numf_decimal_pair_t){.parent = parent, .real = snapshots[0], .imaginary = snapshots[1],
                                  .real_zero = zero[0], .imaginary_zero = zero[1]};
    return 1;
}

/* Literal coordinates initialise final storage directly, rather than copying two temporary headers. */
int numf_allocate_decimal_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                               int exponent, size_t precision, numf_decimal_pair_t *result)
{
    inline_scratch_t inline_real;
    real = expand_inline(real, &inline_real);
    inline_scratch_t inline_imaginary;
    imaginary = expand_inline(imaginary, &inline_imaginary);
    if (!real || !imaginary || !result) { errno = EINVAL; return -1; }
    if (!precision) precision = numf_pair_precision(real, imaginary);
    bool r_zero = real->storage < NUMF_NAMED && !real->count;
    bool i_zero = imaginary->storage < NUMF_NAMED && !imaginary->count;
    if ((!r_zero && real->storage < NUMF_SPECIAL_INFINITY) ||
        (!i_zero && imaginary->storage < NUMF_SPECIAL_INFINITY))
        return decimal_pair_native(prefix, real, imaginary, exponent, precision, result);
    const numf_literal_t literals[] = {{0, numf_classification(real), real->negative},
                                      {0, numf_classification(imaginary), imaginary->negative}};
    numf_decimal_pair_t captured = {.real_zero = r_zero, .imaginary_zero = i_zero};
    captured.parent = numf_allocate_literal_pair(prefix, literals, precision, &captured.real, &captured.imaginary);
    if (!captured.parent) return -1;
    if (r_zero) captured.real->precision = numf_precision(real);
    if (i_zero) captured.imaginary->precision = numf_precision(imaginary);
    *result = captured;
    return 1;
}

static size_t result_component_size(const numf_t *value, numf_literal_t literal, size_t precision)
{
    if (value) {
        if (value->precision == precision)
            return numf_embedded_size(value);
    } else if ((literal.classification == NUMF_CLASS_FINITE && literal.magnitude <= 2) ||
               literal.classification == NUMF_CLASS_INFINITY || literal.classification == NUMF_CLASS_NAN) {
        return embedded_word_size(0);
    }
    errno = EINVAL;
    return 0;
}

/* Limit recipes acquire their final embedded storage directly, without disposable component owners. */
void *numf_allocate_result_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                                const numf_literal_t literals[2], size_t precision,
                                numf_t **real_copy, numf_t **imaginary_copy)
{
    inline_scratch_t inline_real;
    real = expand_inline(real, &inline_real);
    inline_scratch_t inline_imaginary;
    imaginary = expand_inline(imaginary, &inline_imaginary);
    if (!literals || !real_copy || !imaginary_copy || real_copy == imaginary_copy || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    size_t r_bytes = result_component_size(real, literals[0], precision);
    if (!r_bytes)
        return NULL;
    size_t i_bytes = result_component_size(imaginary, literals[1], precision);
    if (!i_bytes)
        return NULL;
    return capture_pair(prefix, real, imaginary, literals, precision, r_bytes, i_bytes, real_copy, imaginary_copy);
}

/* The mathematical dispatcher has already proved the two short recipes and original precision budget. */
void *numf_allocate_literal_pair(size_t prefix, const numf_literal_t literals[2], size_t precision,
                                  numf_t **real_copy, numf_t **imaginary_copy)
{
    size_t stride = embedded_word_size(0);
    return capture_pair(prefix, NULL, NULL, literals, precision, stride, stride, real_copy, imaginary_copy);
}

/* A catalogue coordinate shares the ordinary nearest-even word plan and writes into its final parent span. */
void *numf_allocate_constant_pair(size_t prefix, numf_literal_t literal, numf_constant_t constant,
                                   unsigned constant_part, bool negative, size_t precision,
                                   numf_t **real_copy, numf_t **imaginary_copy)
{
    const numf_t *cached = numf_constant_borrow(constant, precision);
    numf_view_t view;
    word_rounding_plan_t plan;
    if (!cached || !numf_borrow(cached, &view) || !view.count ||
        !word_rounding_plan(view.words, view.count, view.scale, precision, 0, &plan))
        return NULL;
    if (plan.scale > INT64_MAX - (int64_t)(plan.bits - 1)) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t retained = (plan.bits + 63) / 64;
    size_t constant_bytes = embedded_word_size(retained), literal_bytes = embedded_word_size(0);
    if (!constant_bytes)
        return NULL;
    size_t real_bytes = constant_part ? literal_bytes : constant_bytes;
    size_t imaginary_bytes = constant_part ? constant_bytes : literal_bytes;
    unsigned char *parent = allocate_pair_storage(&prefix, real_bytes, imaginary_bytes);
    if (!parent)
        return NULL;
    numf_t *real = (numf_t *)(parent + prefix), *imaginary = (numf_t *)(parent + prefix + real_bytes);
    numf_t *angle = constant_part ? imaginary : real, *discrete = constant_part ? real : imaginary;
    *angle = (numf_t){.precision = precision, .count = retained, .scale = plan.scale,
        .negative = view.negative != negative, .storage = NUMF_WORDS,
        .short_bits = retained <= 2 ? plan.bits : 0,
        .constant_id = negative ? 0 : (unsigned char)(constant + 1), .lifetime = NUMF_EMBEDDED};
    apply_word_plan(angle->digits, view.words, view.count, &plan);
    if (retained == 1 && plan.bits <= 53 && plan.scale >= -1074 && plan.scale + (int64_t)plan.bits - 1 <= 1022)
        cache_native_word(angle, angle->digits[0], (unsigned)plan.bits,
                            exact_component(angle->digits[0], plan.scale, (unsigned)plan.bits));
    initialise_literal(discrete, literal, precision, NUMF_EMBEDDED);
    *real_copy = real;
    *imaginary_copy = imaginary;
    return parent;
}

/* Escaping mathematical results and cache generations must never retain automatic storage. */
bool numf_escape(numf_t **value)
{
    if (!value || !*value) {
        errno = EINVAL;
        return false;
    }
    if (inline_metadata(*value)) {
        numf_t *copy = numf_clone(*value);
        if (!copy) return false;
        *value = copy;
        return true;
    }
    if ((*value)->lifetime != NUMF_TEMPORARY)
        return true;
    size_t extra = owner_words((*value)->count);
    size_t bytes = sizeof(numf_t) + extra * sizeof(uint64_t);
    numf_t *persistent = num_owned_allocate(bytes);
    if (!persistent)
        return false;
    memcpy(persistent, *value, bytes);
    persistent->lifetime = NUMF_POOLED_PERSISTENT;
    *value = persistent;
    return true;
}

/* Keep uncommon release dispatch separate from the known malloc span of a fresh literal. */
static __attribute__((noinline, cold)) void release_unregistered_float(numf_t *value)
{
    numf_free(value);
}

/* Only an active scope needs an addressable handle and the registration failure frame. */
static __attribute__((noinline)) number_t register_persistent_float(numf_t *value)
{
    number_t result = num_wrap(value, &number_numf_backend);
    if (!num_scope_register(result)) {
        release_unregistered_float(value);
        return (number_t){0};
    }
    return result;
}

/* Detached owners publish their three value words without creating a registration scratch handle. */
static number_t publish_persistent_float(numf_t *value)
{
    return num_scope_current ? register_persistent_float(value) : num_wrap(value, &number_numf_backend);
}

/* Copy directly into final lifetime storage instead of allocating temporary storage and escaping it. */
static number_t copy_public_float(const numf_t *source, bool negative)
{
    size_t bytes = sizeof(*source) + owner_words(source->count) * sizeof(uint64_t);
    numf_t *copy = num_owned_allocate(bytes);
    if (!copy) return (number_t){0};
    memcpy(copy, source, bytes);
    copy->negative = negative;
    copy->lifetime = NUMF_POOLED_PERSISTENT;
    return publish_persistent_float(copy);
}

/* Scope registration and workspace escape need a frame; detached persistent owners do not. */
static __attribute__((noinline)) number_t publish_float_fallback(numf_t *value)
{
    if (!value)
        return (number_t){0};
    if (numf_is_immortal(value))
        return numf_immortal_handle(value);
    if (value->lifetime != NUMF_PERSISTENT && value->lifetime != NUMF_POOLED_PERSISTENT && !numf_escape(&value)) {
        numf_free(value);
        return (number_t){0};
    }
    return publish_persistent_float(value);
}

/* Ordinary arithmetic has already excluded permanent descriptors; retain its complete escape/scope policy. */
static __attribute__((noinline)) number_t publish_inline_owner(numf_t *value, uint64_t word, int64_t scale)
{
    number_t result = inline_handle(word, scale, value->negative, value->precision);
    numf_free(value);
    return result;
}

/* Ordinary arithmetic has already excluded permanent descriptors; retain its complete escape/scope policy. */
static number_t publish_ordinary_float(numf_t *value)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata)
        return num_float_inline_copy(value);
    if (value && sizeof(uintptr_t) == sizeof(uint64_t) && !value->constant_id &&
        value->storage < NUMF_NAMED && value->precision <= 53 && value->count <= 1) {
        uint64_t word = value->count ? value->digits[value->storage != NUMF_WORDS] : 0;
        unsigned bits = word ? 64u - (unsigned)__builtin_clzll(word) : 0;
        if (!word || (bits <= 53 && value->scale >= -1074 && value->scale <= 1024 - (int64_t)bits))
            return publish_inline_owner(value, word, word ? value->scale : 0);
    }
    if (value && (value->lifetime == NUMF_PERSISTENT || value->lifetime == NUMF_POOLED_PERSISTENT) && !num_scope_current)
        return num_wrap(value, &number_numf_backend);
    return publish_float_fallback(value);
}

/* Ordinary clones preserve captured digits without re-querying their precision or named policy. */
#if defined(MARS_NUMF_COPY_NATIVE)
number_t num_float_clone_fallback(number_t number)
#else
number_t num_float_clone(number_t number)
#endif
{
    const numf_t *source = num_payload(&number);
    if (inline_metadata(source)) return number;
    if (source && !source->constant_id && source->storage < NUMF_NAMED && source->precision > 53)
        return copy_public_float(source, source->negative);
    return source && !source->constant_id ? publish_ordinary_float(numf_clone(source)) :
        num_float_publish(numf_with_precision(source, numf_precision(source)));
}

/* A validated discrete recipe has no finite rounding, named identity or workspace escape to repeat. */
number_t num_float_literal(const numf_literal_t *literal, size_t precision)
{
    if (sizeof(uintptr_t) == sizeof(uint64_t) && precision <= 65536 &&
        literal->classification == NUMF_CLASS_FINITE)
        return inline_handle(literal->magnitude != 0, literal->magnitude == 2, literal->negative, precision);
    numf_t *value = malloc(sizeof(*value) + 2 * sizeof(uint64_t));
    if (!value)
        return (number_t){0};
    initialise_literal(value, *literal, precision, NUMF_PERSISTENT);
    return publish_persistent_float(value);
}

/* Representation dispatch enters here once; private metadata avoids repeated scalar classification calls. */
number_t num_float_unary(number_t number, numf_math_t operation)
{
    inline_scratch_t inline_value;
    const numf_t *value = expand_inline(num_payload(&number), &inline_value);
    size_t precision = numf_is_immortal(value) ? num_get_default_prec_bits() : value->precision;
    if (value->constant_id && value->constant_id <= NUMF_PI_RECIPE) {
        bool handled = false;
        number_t result = numf_named_circular(value, operation, precision, &handled);
        return handled ? result : num_numeric_real_unary(number, operation, precision);
    }
    bool principal_cube = operation == NUMF_CUBRT && value->negative &&
                            (value->count || value->storage == NUMF_SPECIAL_INFINITY);
    if (value->storage >= NUMF_SPECIAL_INFINITY) {
        errno = 0;
        numf_class_t classification = value->storage == NUMF_SPECIAL_INFINITY ? NUMF_CLASS_INFINITY : NUMF_CLASS_NAN;
        numf_literal_t literal;
        if (!principal_cube && numf_elementary_literal_parts(operation, classification, value->negative, &literal))
            return num_float_literal(&literal, precision);
        /* The remaining real infinity limits are catalogue angles; all other declines are Cartesian. */
        if (operation != NUMF_ATAN && operation != NUMF_ASEC && operation != NUMF_ACOT) {
            literal = (numf_literal_t){0, classification, value->negative};
            return num_complex_publish(numc_elementary_nonfinite(value, literal, false, operation, precision));
        }
    }
    if (!principal_cube) {
        errno = 0;
        numf_t *result = numf_elementary(operation, value, precision);
        if (result || errno != EDOM)
            return publish_ordinary_float(result);
    }
    numr_t source = num_real_borrow(number);
    return num_complex_publish(numc_elementary_real(&source, operation, precision));
}

/* General construction also accepts permanent named descriptors, which retain their shared public identity. */
number_t num_float_publish(numf_t *value)
{
    return value && numf_is_immortal(value) ? publish_float_fallback(value) : publish_ordinary_float(value);
}

/* Named clones share a permanent identity; ordinary floats continue to own independent digits. */
numf_t *numf_clone(const numf_t *value)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata) {
        uint64_t word = inline_magnitude(value);
        return numf_from_words(&word, word != 0, inline_scale(metadata), (metadata >> 62) & 1,
                                 inline_precision(metadata));
    }
    if (!value) {
        errno = EINVAL;
        return NULL;
    }
    if (value->lifetime == NUMF_IMMORTAL) return (numf_t *)value;
    if (value->constant_id == NUMF_PI_RECIPE)
        return numf_pi_clone(value, value->precision);
    if (value->constant_id)
        return numf_is_immortal(value) ? (numf_t *)value :
            numf_constant_work((numf_constant_t)(value->constant_id - 1), value->precision);
    size_t bytes = sizeof(*value) + owner_words(value->count) * sizeof(uint64_t);
    bool temporary;
    numf_t *copy = numf_workspace_allocate(bytes, &temporary);
    if (copy) {
        memcpy(copy, value, bytes);
        copy->lifetime = temporary ? NUMF_TEMPORARY : NUMF_POOLED_PERSISTENT;
    }
    return copy;
}

/* Storage classification never demands numerical generation. */
bool numf_is_immortal(const numf_t *value)
{
    if (inline_metadata(value)) return false;
    return value && ((value->storage == NUMF_NAMED && value->constant_id <= NUMF_CONST_COUNT) ||
                     value->lifetime == NUMF_IMMORTAL);
}

/* Typed fast consumers must not copy the shorter permanent descriptors as ordinary owning storage. */
bool numf_is_ordinary(const numf_t *value)
{
    if (inline_metadata(value)) return true;
    return value && !value->constant_id && value->lifetime != NUMF_IMMORTAL;
}

/* Named snapshots retain the same generation policy without being shared owners themselves. */
bool numf_is_named(const numf_t *value)
{
    if (inline_metadata(value)) return false;
    return value && value->constant_id && value->constant_id <= NUMF_PI_RECIPE;
}

/* Auxiliary angle generations belong only to explicit recipes, never short inline payloads. */
bool numf_is_pi_recipe(const numf_t *value)
{
    if (inline_metadata(value)) return false;
    return value && value->constant_id == NUMF_PI_RECIPE;
}

/* A homogeneous numerical dispatcher can classify its ordinary argument without copying a word view. */
bool numf_positive_ordinary_precision(const numf_t *value, __int128 maximum_top, size_t *precision)
{
    inline_scratch_t inline_value;
    value = expand_inline(value, &inline_value);
    if (!value || !precision || value->constant_id || value->negative || !value->count ||
        numf_top(value) > maximum_top) return false;
    *precision = value->precision;
    return true;
}

/* Canonical ordinary significands are odd; an integral value therefore has no negative scale. */
bool numf_is_integer(const numf_t *value)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata) return !inline_magnitude(value) || inline_scale(metadata) >= 0;
    return value && value->storage < NUMF_NAMED && !value->constant_id && (!value->count || value->scale >= 0);
}

/* Inspect the source identity without materialising a rounded constant generation. */
bool numf_constant_identity(const numf_t *value, numf_constant_t *constant)
{
    if (inline_metadata(value)) return false;
    if (!value || !constant || !value->constant_id || value->constant_id > NUMF_CONST_COUNT)
        return false;
    *constant = (numf_constant_t)(value->constant_id - 1);
    return true;
}

/* Map the private descriptor identity back to its canonical public handle. */
number_t numf_immortal_handle(const numf_t *value)
{
    if (inline_metadata(value)) return (number_t){0};
    if (value && value->storage >= NUMF_SPECIAL_INFINITY && value->short_bits)
        return num_constant_handle((num_constant_id_t)value->short_bits);
    static const num_constant_id_t identities[NUMF_CONST_COUNT] = {
        [NUMF_CONST_PI]                     = NUM_CONST_PI,
        [NUMF_CONST_LN2]                    = NUM_CONST_LN2,
        [NUMF_CONST_LN10]                   = NUM_CONST_LN10,
        [NUMF_CONST_E]                      = NUM_CONST_E,
        [NUMF_CONST_2PI]                    = NUM_CONST_2PI,
        [NUMF_CONST_PI_2]                   = NUM_CONST_PI_2,
        [NUMF_CONST_NEG_PI_2]               = NUM_CONST_NEG_PI_2,
        [NUMF_CONST_PI_4]                   = NUM_CONST_PI_4,
        [NUMF_CONST_3PI_4]                  = NUM_CONST_3PI_4,
        [NUMF_CONST_PI_6]                   = NUM_CONST_PI_6,
        [NUMF_CONST_PI_3]                   = NUM_CONST_PI_3,
        [NUMF_CONST_2_PI]                   = NUM_CONST_2_PI,
        [NUMF_CONST_INV_E]                  = NUM_CONST_INV_E,
        [NUMF_CONST_NEG_INV_E]              = NUM_CONST_NEG_INV_E,
        [NUMF_CONST_INVLN2]                 = NUM_CONST_INVLN2,
        [NUMF_CONST_EULER_MASCHERONI]       = NUM_CONST_EULER_MASCHERONI,
        [NUMF_CONST_PHI]                    = NUM_CONST_PHI,
        [NUMF_CONST_CATALAN]                = NUM_CONST_CATALAN,
        [NUMF_CONST_APERY]                  = NUM_CONST_APERY,
        [NUMF_CONST_SQRT_HALF]              = NUM_CONST_SQRT_HALF,
        [NUMF_CONST_SQRT2]                  = NUM_CONST_SQRT2,
        [NUMF_CONST_SQRT3]                  = NUM_CONST_SQRT3,
        [NUMF_CONST_SQRT2_OVER_TWO]         = NUM_CONST_SQRT2_OVER_TWO,
        [NUMF_CONST_SQRT3_OVER_TWO]         = NUM_CONST_SQRT3_OVER_TWO,
        [NUMF_CONST_SQRT_2PI]               = NUM_CONST_SQRT_2PI,
        [NUMF_CONST_SQRT_PI]                = NUM_CONST_SQRT_PI,
        [NUMF_CONST_SQRT_PI_OVER_TWO]       = NUM_CONST_SQRT_PI_OVER_TWO,
        [NUMF_CONST_SQRT1ONPI]              = NUM_CONST_SQRT1ONPI,
        [NUMF_CONST_2_SQRTPI]               = NUM_CONST_2_SQRTPI,
        [NUMF_CONST_NEG_TWO_OVER_SQRT_PI]   = NUM_CONST_NEG_TWO_OVER_SQRT_PI,
        [NUMF_CONST_INV_SQRT_2PI]           = NUM_CONST_INV_SQRT_2PI,
        [NUMF_CONST_LOG_SQRT_2PI]           = NUM_CONST_LOG_SQRT_2PI,
        [NUMF_CONST_LN_2PI]                 = NUM_CONST_LN_2PI,
        [NUMF_CONST_PI_SQUARED]             = NUM_CONST_PI_SQUARED,
        [NUMF_CONST_2PI_CUBED]              = NUM_CONST_2PI_CUBED,
        [NUMF_CONST_LN_PI]                  = NUM_CONST_NONE,
        [NUMF_CONST_NEG_LOG_SQRT_2PI]        = NUM_CONST_NONE,
    };
    size_t identity = value && value->constant_id ? value->constant_id - 1u : NUMF_CONST_COUNT;
    if (identity < NUMF_CONST_COUNT)
        return num_constant_handle(identities[identity]);
    return (number_t){0};
}

/* Precision is independent of the value's current significant non-zero bits. */
size_t numf_precision(const numf_t *value)
{
    uint64_t metadata = inline_metadata(value);
    if (metadata) return inline_precision(metadata);
    return numf_is_immortal(value) ? num_get_default_prec_bits() : value ? value->precision : 0;
}

/* Cartesian precision reads both private scalar policies in one representation-local query. */
size_t numf_pair_precision(const numf_t *real, const numf_t *imaginary)
{
    uint64_t r_inline = inline_metadata(real), i_inline = inline_metadata(imaginary);
    if (r_inline || i_inline) {
        size_t r = r_inline ? inline_precision(r_inline) : numf_precision(real);
        size_t i = i_inline ? inline_precision(i_inline) : numf_precision(imaginary);
        return r > i ? r : i;
    }
    bool r_shared = numf_is_immortal(real), i_shared = numf_is_immortal(imaginary);
    size_t shared = r_shared || i_shared ? num_get_default_prec_bits() : 0;
    size_t r = r_shared ? shared : real ? real->precision : 0;
    size_t i = i_shared ? shared : imaginary ? imaginary->precision : 0;
    return r > i ? r : i;
}

/* Axis admission returns semantic metadata once; an exact zero imaginary component has no negative sign. */
const numf_t *numf_nonfinite_axis(const numf_t *real, const numf_t *imaginary,
                                  numf_literal_t *literal, bool *imaginary_negative)
{
    if (!real || inline_metadata(real) || !literal || !imaginary_negative || real->storage < NUMF_SPECIAL_INFINITY ||
        (imaginary && !numf_is_zero(imaginary)))
        return NULL;
    *literal = (numf_literal_t){0, real->storage == NUMF_SPECIAL_INFINITY ? NUMF_CLASS_INFINITY : NUMF_CLASS_NAN,
                               real->storage == NUMF_SPECIAL_INFINITY && real->negative};
    *imaginary_negative = imaginary && numf_signbit(imaginary);
    return real;
}

typedef struct {
    double (*native)(double, double);
    double (*residual)(double, double, double);
} short_operation_t;

static double native_add(double x, double y)
{
    return x + y;
}

static double native_subtract(double x, double y)
{
    return x - y;
}

static double native_multiply(double x, double y)
{
    return x * y;
}

static double native_divide(double x, double y)
{
    return x / y;
}

static double sum_residual(double x, double y, double rounded)
{
    double part = rounded - x;
    return (x - (rounded - part)) + (y - part);
}

static double subtract_residual(double x, double y, double rounded)
{
    return sum_residual(x, -y, rounded);
}

static double product_residual(double x, double y, double rounded)
{
    return fma(x, y, -rounded);
}

static double quotient_residual(double x, double y, double rounded)
{
    double remainder = fma(-rounded, y, x);
    /* Only the direction of exact quotient minus rounded is required, so no second division is needed. */
    return signbit(y) ? -remainder : remainder;
}

static const short_operation_t short_operations[NUMF_OPERATION_COUNT] = {
    [NUMF_ADD]      = {native_add, sum_residual},
    [NUMF_SUBTRACT] = {native_subtract, subtract_residual},
    [NUMF_MULTIPLY] = {native_multiply, product_residual},
    [NUMF_DIVIDE]   = {native_divide, quotient_residual},
};

static numf_t *capture_native(double rounded, double residual, size_t precision)
{
    /* Eligible operands bound every non-zero result to the normal binary64 range. A correctly
     * rounded native value can cross a coarser rounding boundary only when it is exactly that
     * midpoint; the exact residual direction settles that case before canonical decoding. */
    if (precision < 53) {
        uint64_t encoded;
        memcpy(&encoded, &rounded, sizeof(encoded));
        unsigned drop = 53 - (unsigned)precision;
        uint64_t mask = (UINT64_C(1) << drop) - 1, half = UINT64_C(1) << (drop - 1);
        uint64_t discarded = encoded & mask;
        int direction = (residual > 0.0) - (residual < 0.0);
        if (encoded >> 63)
            direction = -direction;
        /* At one significant bit the retained digit is the implicit leading one, not the exponent's low bit. */
        bool increment = discarded > half ||
            (discarded == half && (direction ? direction > 0 : (precision == 1 || ((encoded >> drop) & 1))));
        encoded = (encoded & ~mask) + ((uint64_t)increment << drop);
        memcpy(&rounded, &encoded, sizeof(rounded));
    }
    int64_t scale;
    bool negative;
    uint64_t word = numf_double_parts(rounded, &scale, &negative);
    numf_t *value = allocate_owner(word != 0, scale, negative, precision);
    if (value && word)
        cache_native_word(value, word, 64 - (unsigned)__builtin_clzll(word), fabs(rounded));
    return value;
}

/* A proved native enclosure already supplied the final point and precision; retain the same owner capture. */
numf_t *numf_capture_native_rounded(double value, size_t precision)
{
    return capture_native(value, 0.0, precision);
}

/* Automatic full views and owning work remain outside direct native result publication. */
static __attribute__((noinline)) number_t normal_float_owned(number_t number, unsigned operation)
{
    const numf_t *source = num_payload(&number);
    if (operation < 2 && numf_is_zero(source))
        return num_normal_fallback(number, operation);
    inline_scratch_t inline_source;
    source = expand_inline(source, &inline_source);
    if (operation == 1 && !source->constant_id && source->storage < NUMF_SPECIAL_INFINITY &&
        source->count == 1 && source->precision <= 53) {
        uint64_t word;
        int64_t scale;
        int status = numf_normal_logpdf_word(source->digits[source->storage != NUMF_WORDS], source->scale,
                                           source->precision, &word, &scale);
        if (status > 0) {
            if (sizeof(uintptr_t) == sizeof(uint64_t))
                return inline_handle(word, scale, true, source->precision);
            numf_t *value = malloc(sizeof(*value) + 2 * sizeof(uint64_t));
            if (!value) {
                return (number_t){0};
            }
            unsigned bits = 64u - (unsigned)__builtin_clzll(word);
            *value = (numf_t){.precision = source->precision, .count = 1, .scale = scale,
                               .negative = true, .lifetime = NUMF_PERSISTENT};
            cache_native_word(value, word, bits, exact_component(word, scale, bits));
            return publish_ordinary_float(value);
        }
        if (status < 0)
            return (number_t){0};
    }
    numf_t *value = NULL;
    int status = operation == 4 ? numf_normal_cdf_short(source, &value) :
                                   numf_normal_family_short(source, operation, &value);
    return status ? num_float_publish(value) : num_normal_fallback(number, operation);
}

/* Validated floating dispatch writes its independent result directly into the caller's return destination. */
number_t num_float_normal(number_t number, unsigned operation)
{
    const number_backend_t *backend = num_backend_of(&number);
    const numf_t *source = backend->inline_payload ? (const void *)&number : (const void *)number.storage[0];
    uint64_t metadata = inline_metadata(source);
    if (metadata && operation == 1) {
        uint64_t word;
        int64_t scale;
        int status = numf_normal_logpdf_word(inline_magnitude(source), inline_scale(metadata),
                                              inline_precision(metadata), &word, &scale);
        if (status)
            return status > 0 ? inline_handle(word, scale, true, inline_precision(metadata)) : (number_t){0};
    }
    bool native = metadata ? inline_precision(metadata) == 53 :
        !source->constant_id && source->precision == 53 &&
        (source->storage == NUMF_EXACT_DOUBLE || source->storage == NUMF_QFLOAT);
    if (native && (operation == 0 || operation == 4)) {
        double input = metadata ? inline_double(source, metadata) :
                                     source->negative ? -stored_native(source) : stored_native(source);
        double point;
        bool accepted = operation == 4 ? numf_normal_cdf_native_value(input, &point) :
                                         input != 0 && numf_normal_pdf_native_value(input, &point);
        if (accepted)
            return inline_native(point, 53);
    }
    return normal_float_owned(number, operation);
}

/* Ordinary bounded Gaussian work reads its source once; non-finite and named sources retain family policy. */
int numf_normal_family_short(const numf_t *source, unsigned operation, numf_t **result)
{
    inline_scratch_t inline_source;
    source = expand_inline(source, &inline_source);
    if (!source || !result || operation > 3) {
        errno = EINVAL;
        return -1;
    }
    if (source->constant_id || source->storage >= NUMF_SPECIAL_INFINITY)
        return 0;
    if (operation == 0) {
        if (source->precision > 106)
            return 0;
        if (source->precision > 53)
            return numf_normal_enclosed(source, operation, source->precision + 64, source->precision, result);
        if (source->storage == NUMF_WORDS)
            return 0;
        return numf_normal_pdf_point(stored_native(source), source->precision, result);
    }
    if (!(operation & 1))
        return 0;
    numf_view_t input;
    stored_view(source, &input);
    return operation == 1 ? numf_normal_logpdf_dyadic(&input, source->precision, result) :
                            numf_normal_logpdfinv_short(&input, source->precision, result);
}

/* The concrete owner supplies precision, source classification and native bits without repeated view dispatch. */
int numf_normal_cdf_short(const numf_t *source, numf_t **result)
{
    inline_scratch_t inline_source;
    source = expand_inline(source, &inline_source);
    if (!source || !result) {
        errno = EINVAL;
        return -1;
    }
    if (source->constant_id || source->storage >= NUMF_SPECIAL_INFINITY)
        return 0;
    size_t precision = source->precision;
    if (!source->count || (source->count == 1 &&
        source->scale < -(int64_t)precision - source->short_bits - 4)) {
        *result = numf_capture_word(1, -1, false, precision);
        return *result ? 1 : -1;
    }
    if (precision > 53) {
        if (precision > 106)
            return 0;
        int status = numf_normal_cdf_pair(source, precision, result);
        return status ? status : numf_normal_cdf_tail(source, precision, result);
    }
    if (!source->negative && source->scale >= 4) {
        *result = capture_native(1.0, 0.0, precision);
        return *result ? 1 : -1;
    }
    if (source->storage == NUMF_WORDS)
        return 0;
    double input = stored_native(source);
    int status = numf_normal_cdf_point(source->negative ? -input : input, precision, result);
    return status ? status : numf_normal_cdf_pair(source, precision, result);
}

/* Keep general views and their scratch call frames outside every bounded owner path. */
static __attribute__((noinline)) numf_t *binary_word_views(const numf_t *left, const numf_t *right,
                                                          numf_operation_t operation, size_t precision)
{
    numf_view_t a, b;
    stored_view(left, &a);
    stored_view(right, &b);
    if (operation <= NUMF_SUBTRACT && a.count && a.count == b.count && a.count <= 128) {
        bool left_high = a.scale >= b.scale;
        uint64_t difference = left_high ? (uint64_t)a.scale - (uint64_t)b.scale :
                                          (uint64_t)b.scale - (uint64_t)a.scale;
        if (difference && difference < 64) {
            bool b_negative = b.negative != (operation == NUMF_SUBTRACT);
            return numf_sum_shifted_views(left_high ? &a : &b, left_high ? &b : &a, (unsigned)difference,
                                           a.negative != b_negative, left_high ? a.negative : b_negative, precision);
        }
    }
    return numf_binary_views(&a, &b, operation, precision);
}

/* The complete fixed-column square family extends through nineteen source words. */
enum { BOUNDED_PRODUCT_WORDS = 19 };

/* Retain the complete bounded product until one final rounding, without a second borrowed-view dispatch. */
static __attribute__((noinline)) numf_t *multiply_bounded_owners(const numf_t *left, const numf_t *right,
                                                               size_t precision)
{
    uint64_t product[2 * BOUNDED_PRODUCT_WORDS];
    const uint64_t *a = left->digits + (left->storage != NUMF_WORDS);
    const uint64_t *b = right->digits + (right->storage != NUMF_WORDS);
    /* Equal stored magnitudes share the square kernel even when the public operands
     * own separate snapshots. Zero has no significand words to compare. */
    if (a != b && left->count && left->count == right->count && a[0] == b[0] &&
        a[left->count - 1] == b[right->count - 1] &&
        !memcmp(a, b, left->count * sizeof *a)) b = a;
    size_t count = num_integer_product_span(product, a, left->count, b, right->count);
    return count == SIZE_MAX ? NULL :
        numf_round_scaled_words(product, count, (__int128)left->scale + right->scale,
                                  left->negative != right->negative, precision, 0);
}

/* Materialised bounded products and wide monotone neighbours omit borrowed-view construction. */
static numf_t *binary_words(const numf_t *left, const numf_t *right,
                            numf_operation_t operation, size_t precision)
{
    if (operation == NUMF_MULTIPLY && left->count <= BOUNDED_PRODUCT_WORDS && right->count <= BOUNDED_PRODUCT_WORDS)
        return multiply_bounded_owners(left, right, precision);
    if (operation <= NUMF_SUBTRACT && left->count > 2 && left->count == right->count &&
        left->count <= 128 && precision > 128 && left->negative == (right->negative != (operation == NUMF_SUBTRACT))) {
        const numf_t *high = left->scale >= right->scale ? left : right;
        const numf_t *low = high == left ? right : left;
        uint64_t difference = (uint64_t)high->scale - (uint64_t)low->scale;
        if (difference && difference < 64) {
            numf_t *result = allocate_owner(high->count + 1, low->scale, left->negative, precision);
            return result ? finish_shifted_sum(result, high->digits, low->digits, (unsigned)difference) : NULL;
        }
    }
    return binary_word_views(left, right, operation, precision);
}

static unsigned __int128 stored_pair(const numf_t *value)
{
    if (value->count == 2)
        return (unsigned __int128)value->digits[1] << 64 | value->digits[0];
    return value->digits[value->storage != NUMF_WORDS];
}

/* The caller proves a neighbouring non-zero shift below one word and checks the outgoing high bits. */
static unsigned __int128 shifted_near_pair(unsigned __int128 value, unsigned shift)
{
    uint64_t low = value, high = value >> 64;
    return (unsigned __int128)(high << shift | low >> (64 - shift)) << 64 | low << shift;
}

static numf_t *sum_short(const numf_t *a, const numf_t *b, bool subtract, size_t precision)
{
    numf_operation_t operation = subtract ? NUMF_SUBTRACT : NUMF_ADD;
    /* The owning dispatcher has already bounded both counts to two words. */
    if (!a->count || !b->count)
        return binary_words(a, b, operation, precision);
    unsigned __int128 x = stored_pair(a), y = stored_pair(b);
    uint64_t gap = a->scale >= b->scale ? (uint64_t)a->scale - (uint64_t)b->scale :
                                        (uint64_t)b->scale - (uint64_t)a->scale;
    if (gap >= 64)
        return binary_words(a, b, operation, precision);
    int64_t scale = a->scale < b->scale ? a->scale : b->scale;
    if (a->scale > b->scale) {
        if (a->short_bits + gap > 128)
            return binary_words(a, b, operation, precision);
        x = shifted_near_pair(x, (unsigned)gap);
    } else if (b->scale > a->scale) {
        if (b->short_bits + gap > 128)
            return binary_words(a, b, operation, precision);
        y = shifted_near_pair(y, (unsigned)gap);
    }
    bool negative = a->negative, b_negative = b->negative != subtract;
    unsigned __int128 magnitude;
    /* The processor's exact carry/borrow replaces conservative bit-count rejection. Opposite
     * signs can use the entire span; a genuine alignment or addition overflow retains word arithmetic. */
    if (negative == b_negative) {
        if (__builtin_add_overflow(x, y, &magnitude))
            return binary_words(a, b, operation, precision);
    } else if (__builtin_sub_overflow(x, y, &magnitude)) {
        magnitude = -magnitude;
        negative = b_negative;
    }
    return numf_round_exact_pair(magnitude, scale, magnitude && negative, precision);
}

static numf_t *add_short(const numf_t *a, const numf_t *b, size_t precision)
{
    return sum_short(a, b, false, precision);
}

static numf_t *subtract_short(const numf_t *a, const numf_t *b, size_t precision)
{
    return sum_short(a, b, true, precision);
}

/* Mixed one/two-word spans retain their complete product scratch outside the prepared-pair frame. */
static __attribute__((noinline)) numf_t *multiply_mixed_short(const numf_t *a, const numf_t *b, size_t precision)
{
    __int128 scale = (__int128)a->scale + b->scale;
    bool negative = a->negative != b->negative;
    if (a->count && b->count && a->count <= 2 && b->count <= 2) {
        uint64_t words[4];
        size_t count = num_integer_product_span(words, a->digits + (a->storage != NUMF_WORDS), a->count,
                                                 b->digits + (b->storage != NUMF_WORDS), b->count);
        if (count != SIZE_MAX && count > 2 && precision <= 128)
            return round_short_span(words, count, scale, negative, precision, 0);
        return count != SIZE_MAX ? numf_round_scaled_words(words, count, scale, negative, precision, 0) : NULL;
    }
    return binary_words(a, b, NUMF_MULTIPLY, precision);
}

static numf_t *multiply_short(const numf_t *a, const numf_t *b, size_t precision)
{
    __int128 scale = (__int128)a->scale + b->scale;
    bool negative = a->negative != b->negative;
    if (a->count == 1 && b->count == 1)
        return numf_round_exact_pair(stored_pair(a) * stored_pair(b), scale, negative, precision);
    if (a->count == 2 && b->count == 2) {
        uint64_t words[4];
        size_t count = num_integer_product_pair(words, a->digits, b->digits);
        return precision <= 128 ? round_short_span(words, count, scale, negative, precision, 0) :
                                  numf_round_scaled_words(words, count, scale, negative, precision, 0);
    }
    return multiply_mixed_short(a, b, precision);
}

/* A common normalised high word leaves a one-word distance from a power-of-two quotient.
 * At s<=120, the six-guard-bit estimate q=floor(delta*2^(s-58)/d_high) is below d_high.
 * Restoring d_low/2^64 decreases that estimate by less than q/d_high<1. Thus only
 * a guard remainder exactly32 can straddle the nearest-integer midpoint. */
static __attribute__((noinline)) numf_t *divide_near_pair(const numf_t *a, const numf_t *b, size_t precision,
                                                        uint64_t left, uint64_t right, uint64_t high)
{
    bool above = left >= right;
    uint64_t delta = above ? left - right : right - left;
    unsigned bits = (unsigned)precision - above;
    number_digit_division_t estimate = num_integer_divide_digit(delta >> (122 - bits), delta << (bits - 58), high);
    uint64_t offset = estimate.quotient >> 6;
    uint64_t guard = estimate.quotient & 63;
    bool increment = guard > 32;
    if (guard == 32) {
        unsigned __int128 divisor = (unsigned __int128)high << 64 | right;
        increment = numf_divide_fraction_midpoint(delta, divisor, offset, bits);
    }
    offset += increment;
    unsigned __int128 base = (unsigned __int128)1 << bits;
    unsigned __int128 rounded = above ? base + offset : base - offset;
    __int128 scale = (__int128)a->scale - b->scale + a->short_bits - b->short_bits - bits;
    return numf_capture_rounded_pair(rounded, scale, a->negative != b->negative, precision);
}

/* Keep pair-normalisation scratch outside the common one-word owner's dispatch frame. */
static __attribute__((noinline)) numf_t *divide_other_short(const numf_t *a, const numf_t *b, size_t precision)
{
    if (a->count == 2 && b->count == 2 && precision > 64 && precision <= 120) {
        unsigned left_shift = 128 - a->short_bits;
        unsigned right_shift = 128 - b->short_bits;
        uint64_t left_high = a->digits[1] << left_shift, right_high = b->digits[1] << right_shift;
        if (left_shift)
            left_high |= a->digits[0] >> (64 - left_shift);
        if (right_shift)
            right_high |= b->digits[0] >> (64 - right_shift);
        if (left_high == right_high)
            return divide_near_pair(a, b, precision, a->digits[0] << left_shift, b->digits[0] << right_shift,
                                    right_high);
        unsigned __int128 u = (unsigned __int128)left_high << 64 | a->digits[0] << left_shift;
        unsigned __int128 d = (unsigned __int128)right_high << 64 | b->digits[0] << right_shift;
        bool extra = u >= d;
        if (extra)
            u -= d;
        unsigned __int128 rounded = numf_divide_fraction_pair(u, d, precision - extra);
        if (extra)
            rounded += (unsigned __int128)1 << (precision - 1);
        __int128 scale = (__int128)a->scale - b->scale + right_shift - left_shift + extra - precision;
        return numf_capture_rounded_pair(rounded, scale, a->negative != b->negative, precision);
    }
    if (a->count && a->count <= 2 && b->count == 2 && precision <= 128)
        return numf_divide_pair(stored_pair(a), stored_pair(b), (__int128)a->scale - b->scale,
                                 a->negative != b->negative, precision);
    return binary_words(a, b, NUMF_DIVIDE, precision);
}

static numf_t *divide_short(const numf_t *a, const numf_t *b, size_t precision)
{
    if (a->count == 1 && b->count == 1 && precision <= 128)
        return numf_divide_word(a->digits[a->storage != NUMF_WORDS], b->digits[b->storage != NUMF_WORDS],
                                 (__int128)a->scale - b->scale, a->negative != b->negative, precision);
    return divide_other_short(a, b, precision);
}

static numf_t *nonfinite_sum(const numf_t *left, const numf_t *right, bool subtract, size_t precision)
{
    bool a = left->storage == NUMF_SPECIAL_INFINITY, b = right->storage == NUMF_SPECIAL_INFINITY;
    bool right_negative = right->negative != subtract;
    bool indeterminate = a && b && left->negative != right_negative;
    return numf_special(indeterminate ? NUMF_CLASS_NAN : NUMF_CLASS_INFINITY,
                        a ? left->negative : right_negative, precision);
}

static numf_t *nonfinite_add(const numf_t *left, const numf_t *right, size_t precision)
{
    return nonfinite_sum(left, right, false, precision);
}

static numf_t *nonfinite_subtract(const numf_t *left, const numf_t *right, size_t precision)
{
    return nonfinite_sum(left, right, true, precision);
}

static numf_t *nonfinite_multiply(const numf_t *left, const numf_t *right, size_t precision)
{
    bool indeterminate = numf_is_zero(left) || numf_is_zero(right);
    return numf_special(indeterminate ? NUMF_CLASS_NAN : NUMF_CLASS_INFINITY,
                        left->negative != right->negative, precision);
}

static numf_t *nonfinite_divide(const numf_t *left, const numf_t *right, size_t precision)
{
    bool a = left->storage == NUMF_SPECIAL_INFINITY, b = right->storage == NUMF_SPECIAL_INFINITY;
    if (a && b) return numf_special(NUMF_CLASS_NAN, false, precision);
    bool negative = left->negative != right->negative;
    return a ? numf_special(NUMF_CLASS_INFINITY, negative, precision) :
        numf_round_exact_pair(0, 0, negative, precision);
}

/* Only the non-finite bit in the stored classification reaches this cold operation table. */
static __attribute__((cold, noinline)) numf_t *nonfinite_binary(const numf_t *left, const numf_t *right,
                                                               numf_operation_t operation, size_t precision)
{
    if (left->storage == NUMF_SPECIAL_NAN || right->storage == NUMF_SPECIAL_NAN)
        return numf_special(NUMF_CLASS_NAN, false, precision);
    static numf_t *(*const operations[NUMF_OPERATION_COUNT])(const numf_t *, const numf_t *, size_t) = {
        [NUMF_ADD]      = nonfinite_add,
        [NUMF_SUBTRACT] = nonfinite_subtract,
        [NUMF_MULTIPLY] = nonfinite_multiply,
        [NUMF_DIVIDE]   = nonfinite_divide,
    };
    return operations[operation](left, right, precision);
}

/* Word and short-significand arithmetic share one operation column without a native-floating frame. */
static numf_t *binary_uncached(const numf_t *left, const numf_t *right,
                               numf_operation_t operation, size_t precision)
{
    if (__builtin_expect(((left->storage | right->storage) & 4) != 0, 0))
        return nonfinite_binary(left, right, operation, precision);
    if (operation == NUMF_DIVIDE && !right->count)
        return numf_special(left->count ? NUMF_CLASS_INFINITY : NUMF_CLASS_NAN,
                            left->negative != right->negative, precision);
    if (left->count > 2 || right->count > 2)
        return binary_words(left, right, operation, precision);
    static numf_t *(*const operations[NUMF_OPERATION_COUNT])(const numf_t *, const numf_t *, size_t) = {
        [NUMF_ADD]      = add_short,
        [NUMF_SUBTRACT] = subtract_short,
        [NUMF_MULTIPLY] = multiply_short,
        [NUMF_DIVIDE]   = divide_short,
    };
    return operations[operation](left, right, precision);
}

/* Keep rounding-mode calls and qfloat aggregate scratch outside arbitrary-precision word arithmetic. */
static __attribute__((noinline)) numf_t *binary_cached(const numf_t *left, const numf_t *right,
                                                       numf_operation_t operation, size_t precision)
{
    const short_operation_t *policy = short_operations + operation;
    if (fegetround() == FE_TONEAREST) {
        double x = left->negative ? -stored_native(left) : stored_native(left);
        double y = right->negative ? -stored_native(right) : stored_native(right);
        double rounded = policy->native(x, y);
        double residual = precision < 53 ? policy->residual(x, y, rounded) : 0.0;
        return capture_native(rounded, residual, precision);
    }
    return binary_uncached(left, right, operation, precision);
}

/* Cached native results retain their exact already-rounded bits; wider values keep word arithmetic. */
static numf_t *binary_materialised(const numf_t *left, const numf_t *right,
                                   numf_operation_t operation, size_t precision)
{
    if (FLT_EVAL_METHOD == 0 && precision <= 53 && left->storage == NUMF_EXACT_DOUBLE &&
        right->storage == NUMF_EXACT_DOUBLE)
        return binary_cached(left, right, operation, precision);
    return binary_uncached(left, right, operation, precision);
}

/* An ordinary zero or unit can preserve a named source exactly; rounded named digits cannot prove an endpoint. */
static const numf_t *neutral_named_source(const numf_t *left, const numf_t *right, numf_operation_t operation)
{
    static const numf_endpoint_t neutral[NUMF_OPERATION_COUNT][2] = {
        [NUMF_ADD]      = {NUMF_ENDPOINT_ZERO, NUMF_ENDPOINT_ZERO},
        [NUMF_SUBTRACT] = {NUMF_ENDPOINT_ZERO, NUMF_ENDPOINT_COUNT},
        [NUMF_MULTIPLY] = {NUMF_ENDPOINT_ONE,  NUMF_ENDPOINT_ONE},
        [NUMF_DIVIDE]   = {NUMF_ENDPOINT_ONE,  NUMF_ENDPOINT_COUNT},
    };
    if (left->constant_id && left->constant_id <= NUMF_PI_RECIPE &&
        neutral[operation][0] != NUMF_ENDPOINT_COUNT && numf_endpoint_kind(right) == neutral[operation][0])
        return left;
    if (right->constant_id && right->constant_id <= NUMF_PI_RECIPE &&
        neutral[operation][1] != NUMF_ENDPOINT_COUNT && numf_endpoint_kind(left) == neutral[operation][1])
        return right;
    return NULL;
}

/* Validate an arbitrary working precision once, before entering the concrete arithmetic column. */
numf_t *numf_binary(const numf_t *left, const numf_t *right, numf_operation_t operation, size_t precision)
{
    inline_scratch_t inline_left;
    left = expand_inline(left, &inline_left);
    inline_scratch_t inline_right;
    right = expand_inline(right, &inline_right);
    if (!left || !right || (unsigned)operation >= NUMF_OPERATION_COUNT || !precision ||
        (precision != left->precision && precision != right->precision && !num_precision_valid(precision))) {
        errno = EINVAL;
        return NULL;
    }
    if (left->constant_id || right->constant_id) {
        const numf_t *named = neutral_named_source(left, right, operation);
        if (named)
            return numf_with_precision(named, precision);
        if (operation == NUMF_DIVIDE) {
            numf_t *reciprocal = NULL;
            int status = numf_named_reciprocal(left, right, precision, &reciprocal);
            if (status) return status > 0 ? reciprocal : NULL;
        }
        number_t factor = {0};
        bool angular = false;
        int identity = numf_pi_binary_factor(left, right, operation, &factor, &angular);
        if (identity < 0) return NULL;
        if (identity) {
            numf_t *result;
            if (angular) result = numf_from_pi_factor(factor, precision);
            else {
                number_t n = {0}, d = {0};
                result = num_get_fraction_parts(factor, &n, &d) ? numf_from_fraction(n, d, precision) : NULL;
                num_destroy(&n); num_destroy(&d);
            }
            num_destroy(&factor);
            return result;
        }
    }
    /* Shared identities follow the working budget; owned snapshots contribute their captured binary digits. */
    left = materialised(left, left->storage == NUMF_NAMED ? precision : left->precision);
    right = materialised(right, right->storage == NUMF_NAMED ? precision : right->precision);
    return left && right ? binary_materialised(left, right, operation, precision) : NULL;
}

/* Shared identities and snapshots retain their generation policy outside ordinary operands' call frame. */
static __attribute__((noinline)) number_t named_binary(const numf_t *x, const numf_t *y,
                                                       numf_operation_t operation)
{
    size_t p = numf_precision(x), q = numf_precision(y);
    size_t precision = p > q ? p : q;
    number_t factor = {0};
    bool angular = false;
    int identity = numf_pi_binary_factor(x, y, operation, &factor, &angular);
    if (identity < 0) return (number_t){0};
    if (identity) {
        if (!angular || num_is_zero(factor))
            return number_with_display(factor, NUM_DISPLAY_FLOATING);
        numf_t *result = numf_from_pi_factor(factor, precision);
        num_destroy(&factor);
        return num_float_publish(result);
    }
    return num_float_publish(numf_binary(x, y, operation, precision));
}

/* Owning floating columns already established the representation; ordinary precision is stored directly. */
number_t num_float_binary(const number_t *left, const number_t *right, numf_operation_t operation)
{
    const numf_t *first = num_payload(left), *second = num_payload(right);
    uint64_t first_inline = inline_metadata(first), second_inline = inline_metadata(second);
    /* Exact cancellation of non-zero inline dyadics needs neither native conversion nor rounding.
     * Zero operands retain the ordinary signed-zero rules, including under a changed host mode. */
    if (operation <= NUMF_SUBTRACT && first_inline && second_inline &&
        (((first_inline ^ second_inline) >> 62) & 1) != (operation == NUMF_SUBTRACT) &&
        inline_magnitude(first) && inline_magnitude(first) == inline_magnitude(second) &&
        inline_scale(first_inline) == inline_scale(second_inline)) {
        size_t p = inline_precision(first_inline), q = inline_precision(second_inline);
        return inline_handle(0, 0, false, p > q ? p : q);
    }
    /* Equal canonical magnitudes cover x+x, x-x and their signed variants. Resolve the
     * algebra before allocating alignment scratch; separate equal owners are admitted too. */
    if (operation <= NUMF_SUBTRACT && !first_inline && !second_inline &&
        !first->constant_id && !second->constant_id && first->storage == NUMF_WORDS &&
        second->storage == NUMF_WORDS && first->count > 2 && first->count == second->count &&
        first->scale == second->scale && !memcmp(first->digits, second->digits, first->count * sizeof(uint64_t))) {
        size_t precision = first->precision > second->precision ? first->precision : second->precision;
        if (first->negative != (second->negative != (operation == NUMF_SUBTRACT)))
            return num_float_literal(&(numf_literal_t){0}, precision);
        size_t bits = first->count * 64 - (unsigned)__builtin_clzll(first->digits[first->count - 1]);
        if ((__int128)first->scale + bits > INT64_MAX) {
            errno = EOVERFLOW;
            return (number_t){0};
        }
        const numf_t *source = first->precision == precision ? first : second;
        number_t result = copy_public_float(source, first->negative);
        if (num_is_valid(result)) ((numf_t *)result.storage[0])->scale += 1;
        return result;
    }
    if (first_inline && second_inline && inline_precision(first_inline) == 53 &&
        inline_precision(second_inline) == 53 && fegetround() == FE_TONEAREST) {
        double a = inline_double(first, first_inline), b = inline_double(second, second_inline);
        double point = short_operations[operation].native(a, b);
        bool exact_zero = operation == NUMF_ADD || operation == NUMF_SUBTRACT || a == 0 || b == 0;
        if (isfinite(point) && (fabs(point) >= DBL_MIN || (point == 0 && exact_zero)))
            return inline_native(point, 53);
    }
    inline_scratch_t inline_x, inline_y;
    const numf_t *x = expand_inline(first, &inline_x);
    const numf_t *y = expand_inline(second, &inline_y);
    if (x->constant_id || y->constant_id)
        return named_binary(x, y, operation);
    size_t precision = x->precision > y->precision ? x->precision : y->precision;
    return publish_ordinary_float(binary_materialised(x, y, operation, precision));
}

/* The concrete addition column keeps its constant operation beside finite arithmetic and publication. */
number_t num_float_add(const number_t *left, const number_t *right)
{
    return num_float_binary(left, right, NUMF_ADD);
}

/* The concrete subtraction column shares the same named-generation and ownership policy. */
number_t num_float_subtract(const number_t *left, const number_t *right)
{
    return num_float_binary(left, right, NUMF_SUBTRACT);
}

/* The concrete product column can specialise its operation without a cross-module wrapper. */
number_t num_float_multiply(const number_t *left, const number_t *right)
{
    const numf_t *a = num_payload(left), *b = num_payload(right);
    if (a->count > 2 && a->count <= BOUNDED_PRODUCT_WORDS &&
        b->count > 2 && b->count <= BOUNDED_PRODUCT_WORDS &&
        a->storage == NUMF_WORDS && b->storage == NUMF_WORDS && !a->constant_id && !b->constant_id) {
        size_t precision = a->precision > b->precision ? a->precision : b->precision;
        return publish_ordinary_float(multiply_bounded_owners(a, b, precision));
    }
    return num_float_binary(left, right, NUMF_MULTIPLY);
}

/* Inline expansion, named identities and non-finite cases keep their larger frame outside word-only squares. */
static __attribute__((noinline)) number_t square_other_storage(const numf_t *source, uint64_t metadata)
{
    if (metadata && inline_precision(metadata) == 53 && fegetround() == FE_TONEAREST) {
        double point = inline_double(source, metadata), square = point * point;
        if (isfinite(square) && (fabs(square) >= DBL_MIN || point == 0)) return inline_native(square, 53);
    }
    inline_scratch_t storage;
    source = expand_inline(source, &storage);
    if (source->constant_id) return named_binary(source, source, NUMF_MULTIPLY);
    return publish_ordinary_float(binary_materialised(source, source, NUMF_MULTIPLY, source->precision));
}

/* A square inspects its sole source once while retaining the ordinary named and non-finite policies. */
number_t num_float_square(const number_t *number)
{
    const numf_t *source = num_payload(number);
    uint64_t metadata = inline_metadata(source);
    if (!metadata && source->storage == NUMF_WORDS && !source->constant_id && source->count > 2)
        return publish_ordinary_float(binary_words(source, source, NUMF_MULTIPLY, source->precision));
    return square_other_storage(source, metadata);
}

/* Owning division shares its finite generation and publication policy with the other concrete columns. */
number_t num_float_divide(const number_t *left, const number_t *right)
{
    return num_float_binary(left, right, NUMF_DIVIDE);
}

/* The unit remains a borrowed word, with no expanded inline or named owner in ordinary division. */
static number_t reciprocal_ordinary(const numf_t *source, size_t precision)
{
    uint64_t word = 1;
    numf_view_t unit = {.words = &word, .count = 1, .precision = precision}, denominator;
    stored_view(source, &denominator);
    return publish_ordinary_float(numf_binary_views(&unit, &denominator, NUMF_DIVIDE, precision));
}

/* Inline expansion and named or non-finite policies retain their separate, larger scratch frame. */
static __attribute__((noinline)) number_t reciprocal_other_storage(const numf_t *original, uint64_t metadata)
{
    size_t precision = metadata ? inline_precision(metadata) : numf_is_immortal(original) ?
        num_get_default_prec_bits() : original->precision;
    if (metadata && inline_precision(metadata) == 53 && fegetround() == FE_TONEAREST) {
        double result = 1.0 / inline_double(original, metadata);
        if (isfinite(result) && fabs(result) >= DBL_MIN) return inline_native(result, 53);
    }
    inline_scratch_t storage;
    const numf_t *source = expand_inline(original, &storage);
    if (source && !source->constant_id && source->storage < NUMF_SPECIAL_INFINITY) {
        if (!source->count) return num_float_publish(numf_special(NUMF_CLASS_INFINITY, source->negative, precision));
        return reciprocal_ordinary(source, precision);
    }
    inline_scratch_t one_storage;
    numf_t *one = (numf_t *)one_storage.bytes;
    initialise_literal(one, (numf_literal_t){.magnitude = 1}, precision, NUMF_EMBEDDED);
    return num_float_publish(numf_binary(one, source, NUMF_DIVIDE, precision));
}

/* A reciprocal borrows the existing denominator and needs no separately owned real unit. */
number_t num_float_inverse(const number_t *number)
{
    const numf_t *source = num_payload(number);
    uint64_t metadata = inline_metadata(source);
    if (!metadata && source->storage == NUMF_WORDS && !source->constant_id &&
        source->lifetime != NUMF_IMMORTAL && source->count > 2)
        return reciprocal_ordinary(source, source->precision);
    return reciprocal_other_storage(source, metadata);
}

typedef struct {
    const numf_t *sources[3];
    size_t product_precision;
    size_t precision;
    bool subtract;
    number_t result;
} accumulate_request_t;

/* Short products keep their first rounding boundary in local digits, without a temporary numerical owner. */
static int accumulate_short(const accumulate_request_t *request, number_t *result)
{
    numf_view_t sources[3];
    if (request->product_precision > 1024) return 0;
    for (unsigned part = 0; part < 3; ++part) stored_view(request->sources[part], sources + part);
    const numf_view_t *left = sources + 1, *right = sources + 2;
    if (left->count > 16 || right->count > 16) return 0;
    __int128 scale = (__int128)left->scale + right->scale;
    if (scale < INT64_MIN || scale > INT64_MAX) return 0;
    uint64_t product[32], rounded[16];
    size_t count = left->count && right->count ?
        num_integer_product_span(product, left->words, left->count, right->words, right->count) : 0;
    if (count == SIZE_MAX) return -1;
    word_rounding_plan_t plan = {0};
    if (count) {
        if (!word_rounding_plan(product, count, (int64_t)scale, request->product_precision, 0, &plan)) return -1;
        if (plan.scale > INT64_MAX - (int64_t)(plan.bits - 1)) { errno = EOVERFLOW; return -1; }
        apply_word_plan(rounded, product, count, &plan);
    }
    numf_view_t view = {.words = rounded, .count = (plan.bits + 63) / 64, .scale = plan.scale,
        .precision = request->product_precision, .negative = left->negative != right->negative};
    numf_t *sum = numf_binary_views(sources, &view, request->subtract ? NUMF_SUBTRACT : NUMF_ADD, request->precision);
    *result = publish_ordinary_float(sum);
    return num_is_valid(*result) ? 1 : -1;
}

/* Product and sum remain separately rounded, while their disposable owners share one bounded frame. */
static void *accumulate_workspace(void *context)
{
    accumulate_request_t *request = context;
    numf_t *product = numf_binary(request->sources[1], request->sources[2], NUMF_MULTIPLY, request->product_precision);
    finite_workspace_t *previous = active_workspace;
    active_workspace = NULL;
    numf_t *sum = product ? numf_binary(request->sources[0], product,
        request->subtract ? NUMF_SUBTRACT : NUMF_ADD, request->precision) : NULL;
    active_workspace = previous;
    numf_free(product);
    request->result = publish_ordinary_float(sum);
    return num_is_valid(request->result) ? request : NULL;
}

/* Preserve both public rounding boundaries while avoiding intermediate collective handles and heap owners. */
int num_float_accumulate(const number_t *accumulator, const number_t *left, const number_t *right,
                           bool subtract, number_t *result)
{
    const number_t *handles[] = {accumulator, left, right};
    inline_scratch_t storage[3];
    accumulate_request_t request = {.subtract = subtract};
    for (unsigned part = 0; part < 3; ++part) {
        const numf_t *value = expand_inline(num_payload(handles[part]), storage + part);
        if (!value || value->constant_id || value->storage >= NUMF_SPECIAL_INFINITY) return 0;
        request.sources[part] = value;
    }
    const numf_t *a = request.sources[0], *b = request.sources[1], *c = request.sources[2];
    request.product_precision = b->precision > c->precision ? b->precision : c->precision;
    request.precision = a->precision > request.product_precision ? a->precision : request.product_precision;
    if (a->precision == 53 && b->precision == 53 && c->precision == 53 &&
        a->storage == NUMF_EXACT_DOUBLE && b->storage == NUMF_EXACT_DOUBLE &&
        c->storage == NUMF_EXACT_DOUBLE && fegetround() == FE_TONEAREST) {
        double x = a->negative ? -stored_native(a) : stored_native(a);
        double y = b->negative ? -stored_native(b) : stored_native(b);
        double z = c->negative ? -stored_native(c) : stored_native(c);
        volatile double product = y * z;
        double sum = subtract ? x - product : x + product;
        if (isfinite(product) && fabs(product) >= DBL_MIN && isfinite(sum) && (sum == 0 || fabs(sum) >= DBL_MIN)) {
            *result = inline_native(sum, 53);
            return 1;
        }
    }
    int status = accumulate_short(&request, result);
    if (status) return status;
    size_t capacity = request.precision <= (512u * 1024u - 4096u) * 2 ?
        4096 + (request.precision + 7) / 8 * 4 : 512u * 1024u;
    numf_workspace_run_sized(accumulate_workspace, &request, capacity);
    *result = request.result;
    return num_is_valid(*result) ? 1 : -1;
}

/* Reject ordinary inputs before entering a named root's borrowing and rounding scratch. */
static unsigned named_square_root_id(const numf_t *value, size_t precision)
{
    static const unsigned char roots[4][2] = {
        [1] = {0,                    NUMF_CONST_SQRT2 + 1},
        [3] = {NUMF_CONST_SQRT3 + 1, 0                   },
    };
    if (precision <= 64 || value->count != 1 || value->negative || precision > SIZE_MAX - 64)
        return 0;
    uint64_t word = value->digits[value->storage != NUMF_WORDS];
    unsigned parity = (uint64_t)value->scale & 1;
    return word < 4 ? roots[word][parity] : 0;
}

/* General view scratch belongs only to the wide or ambiguous-root path. */
static __attribute__((noinline)) numf_t *sqrt_words(const numf_t *value, size_t precision)
{
    numf_view_t input;
    stored_view(value, &input);
    return numf_sqrt_view(&input, precision);
}

/* A correctly rounded cached root can be rounded again unless its canonical digits land exactly
 * on a coarser midpoint. With at least two discarded bits, its odd low digit keeps that midpoint
 * at least one canonical unit away, while source rounding error is at most half a unit. */
static __attribute__((noinline)) numf_t *named_square_root(const numf_t *value, size_t precision, unsigned root)
{
    int saved_errno = errno;
    const numf_t *constant = numf_constant_borrow((numf_constant_t)(root - 1), precision);
    if (!constant && errno == EINVAL) {
        errno = saved_errno;
        return sqrt_words(value, precision);
    }
    numf_view_t view;
    if (!constant || !numf_borrow(constant, &view))
        return NULL;
    size_t bits = (view.count - 1) * 64 + 64 - (unsigned)__builtin_clzll(view.words[view.count - 1]);
    if (bits <= precision + 1)
        return sqrt_words(value, precision);
    unsigned parity = (uint64_t)value->scale & 1;
    int64_t shift = (value->scale - (int64_t)parity) / 2;
    __int128 scale = (__int128)view.scale + shift;
    return precision <= 128 && view.count <= 4 && scale >= INT64_MIN && scale <= INT64_MAX ?
        round_short_span(view.words, view.count, (int64_t)scale, false, precision, 0) :
        numf_round_scaled_words(view.words, view.count, scale, false, precision, 0);
}

/* A bounded significand goes straight to the shared root enclosure, without a general view's scratch frame. */
static __attribute__((noinline)) numf_t *sqrt_short(const numf_t *value, size_t precision)
{
#if defined(MARS_NUMF_PAIR_ROUND_NATIVE)
    return numf_sqrt_short_value(value, precision);
#else
    unsigned __int128 magnitude = stored_pair(value);
    size_t bits = value->short_bits;
    int64_t top = value->scale + (int64_t)(bits - 1);
    /* Removing the odd unit first makes division exact, including negative exponents and INT64_MIN. */
    int64_t exponent = (top - (top & 1)) / 2;
    unsigned __int128 normalised = magnitude << (128 - bits);
    uint64_t low = 0;
    if (!(top & 1)) {
        low = (uint64_t)normalised << 63;
        normalised >>= 1;
    }
    unsigned __int128 estimate = num_integer_sqrt_quad_prefix(low, (uint64_t)normalised, normalised >> 64);
    unsigned drop = (unsigned)(128 - precision);
    uint64_t tail = (uint64_t)estimate & ((UINT64_C(1) << drop) - 1);
    uint64_t half = UINT64_C(1) << (drop - 1);
    if (tail < half - 16 || tail > half + 16) {
        /* This entry's precision range proves 10<=drop<=63; neither join needs a wide-shift fallback. */
        uint64_t high = estimate >> 64;
        unsigned __int128 rounded = (unsigned __int128)(high >> drop) << 64 |
                                     (uint64_t)estimate >> drop | high << (64 - drop);
        rounded += tail > half;
        return numf_capture_rounded_pair(rounded, (__int128)exponent - (precision - 1), false, precision);
    }
    return sqrt_words(value, precision);
#endif
}

/* Canonical fractional significands are odd, so every negative scale discards a non-zero remainder.
 * Integer results retain a compact separate exponent rather than expanding large powers of two. */
static numf_t *integral_words(const numf_t *source, unsigned operation, size_t precision)
{
    size_t bits = (source->count - 1) * 64 + 64 -
        (unsigned)__builtin_clzll(source->digits[source->count - 1 + (source->storage != NUMF_WORDS)]);
    unsigned __int128 dropped = (unsigned __int128)(-(__int128)source->scale);
    bool away = operation == 0 ? source->negative : operation == 1 && !source->negative;
    if (dropped >= bits) {
        bool increment = operation == 2 ? dropped == bits : away;
        numf_t *result = allocate_owner(increment, 0, source->negative, precision);
        if (result && increment)
            cache_native_word(result, 1, 1, 1.0);
        return result;
    }
    if (source->count == 1) {
        unsigned shift = (unsigned)dropped;
        uint64_t magnitude = source->digits[source->storage != NUMF_WORDS];
        bool increment = operation == 2 ? ((magnitude >> (shift - 1)) & 1) != 0 : away;
        return numf_capture_rounded_pair((magnitude >> shift) + increment, 0, source->negative, precision);
    }
    if (source->count == 2) {
        unsigned shift = (unsigned)dropped;
        unsigned __int128 magnitude = stored_pair(source);
        bool increment = operation == 2 ? ((magnitude >> (shift - 1)) & 1) != 0 : away;
        magnitude = (magnitude >> shift) + increment;
        return numf_capture_rounded_pair(magnitude, 0, source->negative, precision);
    }
    size_t drop = (size_t)dropped;
    bool increment = operation == 2 ? (source->digits[(drop - 1) / 64] >> ((drop - 1) % 64)) & 1 : away;
    if (bits - drop <= 128) {
        size_t whole = drop / 64;
        unsigned part = drop % 64;
        unsigned __int128 magnitude = shifted_word(source->digits, source->count, whole, part) |
            (unsigned __int128)shifted_word(source->digits, source->count, whole + 1, part) << 64;
        if (increment && ++magnitude == 0)
            return numf_capture_word(1, 128, source->negative, precision);
        return numf_capture_rounded_pair(magnitude, 0, source->negative, precision);
    }
    word_rounding_plan_t plan;
    return canonical_word_plan(source->digits, source->count, source->scale, drop, increment, &plan) ?
        capture_word_plan(source->digits, source->count, &plan, source->negative, precision) : NULL;
}

/* Named capture stays outside ordinary rounding frames and clears its identity before integer decisions. */
static __attribute__((noinline, cold)) numf_t *integral_named(const numf_t *source, unsigned operation)
{
    size_t precision = numf_precision(source);
    numf_view_t view;
    numf_t *captured = numf_borrow(source, &view) ?
        numf_from_words(view.words, view.count, view.scale, view.negative, precision) : NULL;
    if (!captured)
        return NULL;
    captured->constant_id = 0;
    numf_t *result = numf_integral_value(captured, operation);
    numf_free(captured);
    return result;
}

/* Integer decisions use only canonical bits; ordinary valid operands need no generation or precision check. */
numf_t *numf_integral_value(const numf_t *source, unsigned operation)
{
    inline_scratch_t inline_source;
    source = expand_inline(source, &inline_source);
    if (source->storage >= NUMF_SPECIAL_INFINITY) {
        numf_t *result = allocate_owner(0, 0, source->negative, numf_precision(source));
        if (result) {
            result->storage = source->storage;
            result->short_bits = source->short_bits;
        }
        return result;
    }
    if (source->constant_id)
        return integral_named(source, operation);
    if (!source->count)
        return allocate_owner(0, 0, source->negative, source->precision);
    return source->scale >= 0 ? numf_clone(source) : integral_words(source, operation, source->precision);
}

/* Controlled decimal enclosures share the same canonical integer-rounding implementation. */
numf_t *numf_integral_round(const numf_t *source, unsigned operation)
{
    if (!source || operation > 2) {
        errno = EINVAL;
        return NULL;
    }
    return numf_integral_value(source, operation);
}

typedef struct {
    const numf_t *source;
    word_rounding_plan_t words;
    size_t precision;
    size_t count;
    bool unchanged;
    bool unit;
} integral_capture_plan_t;

/* No result owner or wide scratch is needed to establish the final Cartesian allocation sizes. */
static bool integral_capture_plan(const numf_t *source, unsigned operation, integral_capture_plan_t *plan)
{
    size_t precision = source->storage >= NUMF_SPECIAL_INFINITY ? numf_precision(source) : source->precision;
    *plan = (integral_capture_plan_t){.source = source, .precision = precision, .count = source->count};
    if (source->storage >= NUMF_SPECIAL_INFINITY || !source->count || source->scale >= 0) {
        plan->unchanged = true;
        return true;
    }
    const uint64_t *words = source->digits + (source->storage != NUMF_WORDS);
    size_t bits = (source->count - 1) * 64 + 64 - (unsigned)__builtin_clzll(words[source->count - 1]);
    unsigned __int128 drop = (unsigned __int128)(-(__int128)source->scale);
    bool away = operation == 0 ? source->negative : operation == 1 && !source->negative;
    if (drop >= bits) {
        plan->unit = operation == 2 ? drop == bits : away;
        plan->count = plan->unit;
        return true;
    }
    bool increment = operation == 2 ? (words[((size_t)drop - 1) / 64] >> (((size_t)drop - 1) % 64)) & 1 : away;
    if (!canonical_word_plan(words, source->count, source->scale, (size_t)drop, increment, &plan->words))
        return false;
    plan->count = (plan->words.bits + 63) / 64;
    return true;
}

static void initialise_integral_capture(numf_t *result, const integral_capture_plan_t *plan)
{
    const numf_t *source = plan->source;
    if (plan->unchanged) {
        if (source->storage >= NUMF_SPECIAL_INFINITY) {
            numf_literal_t literal = {.classification = source->storage == NUMF_SPECIAL_INFINITY ?
                NUMF_CLASS_INFINITY : NUMF_CLASS_NAN, .negative = source->negative};
            initialise_literal(result, literal, plan->precision, NUMF_EMBEDDED);
            return;
        }
        copy_embedded(source, result);
        result->precision = plan->precision;
        result->constant_id = 0;
        return;
    }
    if (!plan->words.bits) {
        numf_literal_t literal = {.classification = NUMF_CLASS_FINITE,
            .magnitude = plan->unit, .negative = source->negative};
        initialise_literal(result, literal, plan->precision, NUMF_EMBEDDED);
        return;
    }
    *result = (numf_t){.precision = plan->precision, .count = plan->count, .scale = plan->words.scale,
        .negative = source->negative, .storage = NUMF_WORDS, .lifetime = NUMF_EMBEDDED,
        .short_bits = plan->count <= 2 ? plan->words.bits : 0};
    const uint64_t *words = source->digits + (source->storage != NUMF_WORDS);
    apply_word_plan(result->digits, words, source->count, &plan->words);
    if (plan->count == 1 && plan->words.bits <= 53 && plan->words.scale <= 1023 - (int64_t)plan->words.bits) {
        uint64_t magnitude = result->digits[0];
        cache_native_word(result, magnitude, (unsigned)plan->words.bits,
                            exact_component(magnitude, plan->words.scale, (unsigned)plan->words.bits));
    } else if (plan->count == 1) {
        result->digits[1] = 0;
    }
}

/* Both rounding plans write straight into the one persistent Cartesian parent. */
void *numf_allocate_integral_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                                  unsigned operation, numf_t **real_copy, numf_t **imaginary_copy)
{
    inline_scratch_t inline_real;
    real = expand_inline(real, &inline_real);
    inline_scratch_t inline_imaginary;
    imaginary = expand_inline(imaginary, &inline_imaginary);
    integral_capture_plan_t plans[2];
    if (!integral_capture_plan(real, operation, plans) || !integral_capture_plan(imaginary, operation, plans + 1))
        return NULL;
    size_t real_bytes = embedded_word_size(plans[0].count), imaginary_bytes = embedded_word_size(plans[1].count);
    if (!real_bytes || !imaginary_bytes)
        return NULL;
    unsigned char *parent = allocate_pair_storage(&prefix, real_bytes, imaginary_bytes);
    if (!parent)
        return NULL;
    numf_t *r = (numf_t *)(parent + prefix), *i = (numf_t *)(parent + prefix + real_bytes);
    initialise_integral_capture(r, plans);
    initialise_integral_capture(i, plans + 1);
    *real_copy = r;
    *imaginary_copy = i;
    return parent;
}

/* Scope registration and workspace escape retain their complete policy outside the ordinary leaf frame. */
static __attribute__((noinline, cold)) number_t publish_integral_fallback(numf_t *value)
{
    number_t result = publish_float_fallback(value);
    if (result.storage[2])
        result.storage[2] = (uintptr_t)num_integral_backend(false);
    return result;
}

/* Both native and portable public leaves retain the same complete ownership fallback. */
number_t numf_integral_publish(numf_t *value)
{
    if (value && !value->constant_id && value->storage < NUMF_NAMED && value->precision <= 53 && value->count <= 1)
        return number_with_display(publish_ordinary_float(value), NUM_DISPLAY_EXACT);
    if (value && (value->lifetime == NUMF_PERSISTENT || value->lifetime == NUMF_POOLED_PERSISTENT) && !num_scope_current)
        return num_wrap(value, num_integral_backend(false));
    return publish_integral_fallback(value);
}

#if !defined(MARS_NUMF_INTEGRAL_NATIVE)
/* Concrete dispatch has already established the floating payload and selected floor. */
number_t num_float_floor(number_t value)
{
    return numf_integral_publish(numf_integral_value(num_payload(&value), 0));
}

/* Concrete dispatch has already established the floating payload and selected ceiling. */
number_t num_float_ceil(number_t value)
{
    return numf_integral_publish(numf_integral_value(num_payload(&value), 1));
}

/* Concrete dispatch has already established the floating payload and selected halves-away rounding. */
number_t num_float_round(number_t value)
{
    return numf_integral_publish(numf_integral_value(num_payload(&value), 2));
}
#endif

/* The public owner and internal root API share the already validated, materialised numerical policy. */
static numf_t *sqrt_materialised(const numf_t *value, size_t precision)
{
    if (value->storage >= NUMF_SPECIAL_INFINITY) {
        if (value->storage == NUMF_SPECIAL_INFINITY && value->negative) {
            errno = EDOM;
            return NULL;
        }
        return numf_with_precision(value, precision);
    }
    if (FLT_EVAL_METHOD == 0 && precision <= 53 && value->storage == NUMF_EXACT_DOUBLE && !value->negative &&
        fegetround() == FE_TONEAREST) {
        double input = stored_native(value);
        double rounded = sqrt(input);
        return capture_native(rounded, precision < 53 ? fma(-rounded, rounded, input) : 0.0, precision);
    }
    unsigned known = named_square_root_id(value, precision);
    if (known)
        return named_square_root(value, precision, known);
    if (value->count && value->count <= 2 && !value->negative && precision > 64 && precision <= 118)
        return sqrt_short(value, precision);
    return sqrt_words(value, precision);
}

/* Exact basic roots retain their native path; named root multiples borrow their growing shared digits. */
numf_t *numf_sqrt(const numf_t *value, size_t precision)
{
    inline_scratch_t inline_value;
    value = expand_inline(value, &inline_value);
    if (!value || (precision != numf_precision(value) && !num_precision_valid(precision))) {
        errno = EINVAL;
        return NULL;
    }
    value = materialised(value, precision);
    return value ? sqrt_materialised(value, precision) : NULL;
}

/* Inspect the established floating representation once, retaining complex promotion on its own path. */
#if defined(MARS_NUMF_PAIR_ROUND_NATIVE)
number_t numf_square_root_fallback(number_t value)
#else
number_t num_float_square_root(number_t value)
#endif
{
    const numf_t *payload = num_payload(&value);
    uint64_t metadata = inline_metadata(payload);
    if (FLT_EVAL_METHOD == 0 && metadata && inline_precision(metadata) == 53 &&
        (!(metadata & (UINT64_C(1) << 62)) || !inline_magnitude(payload)) && fegetround() == FE_TONEAREST)
        return inline_native(sqrt(inline_double(payload, metadata)), 53);
    /* Ordinary positive word storage already supplies the complete root policy. Wide words need
     * neither named-value generation nor another precision query. Single-word identities retain materialisation. */
    if (!metadata && payload && payload->storage == NUMF_WORDS && !payload->negative &&
        !payload->constant_id) {
        if (payload->count > 2)
            return publish_ordinary_float(sqrt_words(payload, payload->precision));
        if (payload->count == 2 && payload->precision > 64 && payload->precision <= 118)
            return publish_ordinary_float(sqrt_short(payload, payload->precision));
    }
    inline_scratch_t inline_source;
    const numf_t *source = expand_inline(payload, &inline_source);
    size_t precision = numf_precision(source);
    source = materialised(source, precision);
    if (!source)
        return (number_t){0};
    if (source->negative && (source->count || source->storage == NUMF_SPECIAL_INFINITY))
        return num_float_unary(value, NUMF_MATH_SQRT);
    if (FLT_EVAL_METHOD == 0 && precision == 53 && source->storage == NUMF_EXACT_DOUBLE &&
        !source->negative && fegetround() == FE_TONEAREST)
        return inline_native(sqrt(stored_native(source)), 53);
    return num_float_publish(sqrt_materialised(source, precision));
}

/* Ordinary positive word sources already contain the cube root's complete captured operand. */
number_t num_float_cube_root(number_t value)
{
    const numf_t *payload = num_payload(&value);
    if (!inline_metadata(payload) && payload && payload->storage == NUMF_WORDS && payload->count > 2 &&
        !payload->negative && !payload->constant_id && payload->lifetime != NUMF_IMMORTAL)
        return publish_ordinary_float(numf_cube_root_work(payload, payload->precision));
    return num_numeric_unary(value, NUMF_CUBRT);
}

/* Principal complex promotion preserves the complete magnitude before its sole root rounding. */
numf_t *numf_sqrt_absolute(const numf_t *value, size_t precision)
{
    if (!value || (precision != numf_precision(value) && !num_precision_valid(precision))) {
        errno = EINVAL;
        return NULL;
    }
    numf_view_t input;
    if (!numf_borrow_prec(value, precision, &input)) {
        numf_class_t kind = numf_classification(value);
        if (kind == NUMF_CLASS_INFINITY || kind == NUMF_CLASS_NAN) {
            errno = 0;
            return numf_special(kind, false, precision);
        }
        return NULL;
    }
    input.negative = false;
    return numf_sqrt_view(&input, precision);
}

/* A bounded double-double approximation needs only two raw endpoint plans and the accepted owner. */
int numf_round_qfloat_interval(qfloat_t input, unsigned accurate_bits, size_t precision, numf_t **result)
{
    if (!result || accurate_bits < 2 || accurate_bits > 120 || !num_precision_valid(precision)) {
        errno = EINVAL;
        return -1;
    }
    if (!isfinite(input.hi) || !isfinite(input.lo))
        return 0;
    int64_t a_scale, b_scale;
    bool a_negative, b_negative;
    uint64_t a = numf_double_parts(input.hi, &a_scale, &a_negative);
    uint64_t b = numf_double_parts(input.lo, &b_scale, &b_negative);
    if (!a && !b)
        return 0;
    int64_t scale = !a ? b_scale : !b ? a_scale : a_scale < b_scale ? a_scale : b_scale;
    unsigned a_bits = a ? 64 - (unsigned)__builtin_clzll(a) : 0;
    unsigned b_bits = b ? 64 - (unsigned)__builtin_clzll(b) : 0;
    if ((a && a_scale - scale + a_bits > 127) || (b && b_scale - scale + b_bits > 127))
        return 0;
    unsigned __int128 x = a ? (unsigned __int128)a << (unsigned)(a_scale - scale) : 0;
    unsigned __int128 y = b ? (unsigned __int128)b << (unsigned)(b_scale - scale) : 0;
    bool negative = a_negative;
    unsigned __int128 magnitude;
    if (a_negative == b_negative)
        magnitude = x + y;
    else if (x >= y)
        magnitude = x - y;
    else {
        magnitude = y - x;
        negative = b_negative;
    }
    if (!magnitude)
        return 0;
    uint64_t high = magnitude >> 64;
    unsigned bits = high ? 128 - (unsigned)__builtin_clzll(high) :
                           64 - (unsigned)__builtin_clzll((uint64_t)magnitude);
    if (bits <= accurate_bits) {
        unsigned shift = accurate_bits + 1 - bits;
        magnitude <<= shift;
        scale -= shift;
        bits += shift;
    }
    unsigned __int128 radius = (unsigned __int128)1 << (bits - 1 - accurate_bits);
    unsigned __int128 low = magnitude - radius, upper = magnitude + radius;
    uint64_t lower_words[2] = {(uint64_t)low, low >> 64};
    uint64_t upper_words[2] = {(uint64_t)upper, upper >> 64};
    finite_workspace_t *saved = active_workspace;
    active_workspace = NULL;
    int status = numf_round_interval_words(lower_words, upper_words, 2, scale, negative, precision, result);
    active_workspace = saved;
    return status;
}

/* Capture the exact sum of two finite binary64 components before applying the requested rounding. */
static numf_t *qfloat_rounded(qfloat_t input, size_t precision)
{
    if (!num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    if (!isfinite(input.hi) || !isfinite(input.lo)) {
        bool indeterminate = isnan(input.hi) || isnan(input.lo) ||
            (isinf(input.hi) && isinf(input.lo) && signbit(input.hi) != signbit(input.lo));
        return numf_special(indeterminate ? NUMF_CLASS_NAN : NUMF_CLASS_INFINITY,
                            signbit(isinf(input.hi) ? input.hi : input.lo), precision);
    }
    int64_t a_scale, b_scale;
    bool a_negative, b_negative;
    uint64_t a = numf_double_parts(input.hi, &a_scale, &a_negative);
    uint64_t b = numf_double_parts(input.lo, &b_scale, &b_negative);
    if (!a || !b) {
        uint64_t magnitude = a ? a : b;
        return numf_round_exact_pair(magnitude, a ? a_scale : b ? b_scale : 0,
                                     a ? a_negative : b ? b_negative : a_negative, precision);
    }
    int64_t scale = a_scale < b_scale ? a_scale : b_scale;
    unsigned a_bits = 64 - (unsigned)__builtin_clzll(a), b_bits = 64 - (unsigned)__builtin_clzll(b);
    if (a_scale - scale + a_bits <= 127 && b_scale - scale + b_bits <= 127) {
        unsigned __int128 x = (unsigned __int128)a << (unsigned)(a_scale - scale);
        unsigned __int128 y = (unsigned __int128)b << (unsigned)(b_scale - scale);
        bool negative = a_negative;
        unsigned __int128 sum;
        if (a_negative == b_negative)
            sum = x + y;
        else if (x >= y)
            sum = x - y;
        else {
            sum = y - x;
            negative = b_negative;
        }
        return numf_round_exact_pair(sum, scale, sum && negative, precision);
    }
    number_t x = num_integer_from_u128(a, a_negative), y = num_integer_from_u128(b, b_negative);
    number_t sx = number_shl_floor(x, (long)(a_scale - scale)), sy = number_shl_floor(y, (long)(b_scale - scale));
    number_t sum = num_is_valid(sx) && num_is_valid(sy) ? num_add(sx, sy) : (number_t){0};
    number_integer_view_t view;
    numf_t *result = num_integer_borrow(&sum, &view) ?
        numf_from_words(view.words, view.count, scale, view.negative, precision) : NULL;
    num_destroy(&x);
    num_destroy(&y);
    num_destroy(&sx);
    num_destroy(&sy);
    num_destroy(&sum);
    return result;
}

/* Native qfloat construction retains the complete supplied value and its established working precision. */
numf_t *numf_from_qfloat(qfloat_t input, size_t precision)
{
    bool native = precision == 0;
    size_t capture = native ? DBL_MAX_EXP - DBL_MIN_EXP + DBL_MANT_DIG + 1 : precision;
    numf_t *result = qfloat_rounded(input, capture);
    if (native && result) result->precision = 106;
    return result;
}

/* Clear a temporary slot before transferring its checked scale/sign change. */
numf_t *numf_take_scaled(numf_t **slot, int64_t shift, bool negate)
{
    numf_t *value = *slot;
    *slot = NULL;
    return numf_scaled_take(value, shift, negate);
}

/* A uniquely owned power-of-two scale change neither reallocates nor rounds any significand digits. */
numf_t *numf_scaled_take(numf_t *value, int64_t shift, bool negate)
{
    if (!value)
        return NULL;
    if (inline_metadata(value) || numf_is_immortal(value))
        return numf_scaled(value, shift, negate, numf_precision(value));
    if (value->constant_id && (shift || negate)) {
        numf_t *result = numf_scaled(value, shift, negate, numf_precision(value));
        numf_free(value);
        return result;
    }
    if (!shift) {
        value->negative ^= negate;
        if (negate)
            value->constant_id = 0;
        return value;
    }
    __int128 scale = value->count ? (__int128)value->scale + shift : 0;
    uint64_t word = value->count == 1 ? value->digits[value->storage != NUMF_WORDS] : 0;
    const uint64_t *words = value->digits;
    size_t bits = value->count == 1 ? 64 - (unsigned)__builtin_clzll(word) : value->count ?
        value->count * 64 - (unsigned)__builtin_clzll(words[value->count - 1]) : 0;
    if (scale < INT64_MIN || scale > INT64_MAX || (bits && scale + bits - 1 > INT64_MAX)) {
        numf_free(value);
        errno = EOVERFLOW;
        return NULL;
    }
    if (value->count == 1 && bits <= 53 && scale >= -1074 && scale + bits - 1 <= 1022) {
        __int128 top = scale + bits - 1;
        value->storage = top >= -400 && top <= 400 ? NUMF_EXACT_DOUBLE : NUMF_QFLOAT;
        store_native(value, exact_component(word, (int64_t)scale, (unsigned)bits));
        value->digits[1] = word;
        value->short_bits = (unsigned char)bits;
    } else if (value->count == 1) {
        value->storage = NUMF_WORDS;
        value->digits[0] = word;
        value->short_bits = (unsigned char)bits;
    }
    value->scale = (int64_t)scale;
    value->negative ^= negate;
    if (shift || negate)
        value->constant_id = 0;
    return value;
}
