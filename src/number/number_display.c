/**
 * @file number_display.c
 * @brief Independent value and component presentation policies without extra numerical allocations.
 *
 * Private immutable variants copy the concrete numerical dispatch rows once. A handle can therefore
 * carry an explicit presentation category without altering its 24-byte layout, its numerical payload,
 * shared constants or the canonical arithmetic rows. Real components retain policies independently.
 */
#include <pthread.h>
#include <stdatomic.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

typedef struct {
    number_backend_t backend;
    const number_backend_t *original;
    num_display_t display;
} display_backend_t;

static display_backend_t variants[2][NUMBER_KIND_COUNT + 1];
static pthread_once_t once = PTHREAD_ONCE_INIT;
static atomic_bool ready;
_Atomic(const number_backend_t *) num_integral_float_backend;

static const display_backend_t *policy(number_t value)
{
    const number_backend_t *backend = num_backend_of(&value);
    return backend && backend->clone == num_display_clone ? (const display_backend_t *)backend : NULL;
}

static number_t canonical(number_t value)
{
    const display_backend_t *entry = policy(value);
    if (entry) value.storage[2] = (uintptr_t)entry->original;
    return value;
}

/* Observe only metadata; the shared numerical owner is never materialised. */
num_display_t num_display_override(number_t value)
{
    const display_backend_t *entry = policy(value);
    return entry ? entry->display : NUM_DISPLAY_INHERIT;
}

/* Whole-value policy takes precedence; otherwise each real-only component remains independent. */
num_display_t num_display_kind(number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) return NUM_DISPLAY_INHERIT;
    num_display_t display = num_display_override(number);
    if (display) return display;
    if (backend->kind != NUMBER_COMPLEX)
        return backend->exact ? NUM_DISPLAY_EXACT : NUM_DISPLAY_FLOATING;
    return numc_display_kind((const numc_t *)number.storage[0]);
}

/* A real scalar's missing imaginary component is exact zero regardless of its own display policy. */
num_display_t num_component_display(number_t number, bool imaginary)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!backend) return NUM_DISPLAY_INHERIT;
    if (backend->kind != NUMBER_COMPLEX && imaginary) return NUM_DISPLAY_EXACT;
    num_display_t display = num_display_override(number);
    if (display) return display;
    if (backend->kind != NUMBER_COMPLEX)
        return backend->exact ? NUM_DISPLAY_EXACT : NUM_DISPLAY_FLOATING;
    return numc_component_display((const numc_t *)number.storage[0], imaginary);
}

/* Clone numerical ownership before restoring the caller's presentation category. */
number_t num_display_clone(number_t value)
{
    const display_backend_t *entry = policy(value);
    return number_with_display(entry->original->clone(canonical(value)), entry->display);
}

static number_t sign_copy(number_t value, number_sign_mode_t mode)
{
    const display_backend_t *entry = policy(value);
    return number_with_display(entry->original->with_sign(canonical(value), mode), entry->display);
}

static bool set_long(number_t *value, long input)
{
    const display_backend_t *entry = policy(*value);
    number_t alias = canonical(*value);
    if (!entry->original->set_long(&alias, input)) return false;
    *value = number_with_display(alias, entry->display);
    return true;
}

static bool copy(number_t *result, const number_t *value)
{
    const display_backend_t *entry = policy(*value);
    number_t source = canonical(*value), destination = canonical(*result);
    if (!entry->original->copy(&destination, &source)) return false;
    *result = number_with_display(destination, entry->display);
    return true;
}

/* Scalar arithmetic carries decimal presentation even when the numerical result stays exact. */
number_t num_display_binary(const number_t *left, const number_t *right, unsigned operation)
{
    const number_backend_t *left_backend = num_backend_of(left), *right_backend = num_backend_of(right);
    if ((left_backend && left_backend->kind == NUMBER_COMPLEX) ||
        (right_backend && right_backend->kind == NUMBER_COMPLEX))
        return num_numeric_binary(left, right, (numr_operation_t)operation);
    number_t a = canonical(*left), b = canonical(*right);
    number_t result = operation == 3 ? num_div(a, b) :
        num_primitive_owned(&a, &b, (number_integer_operation_t)operation);
    bool scalar = num_is_real(*left) && num_is_real(*right);
    if (scalar && (num_component_display(*left, false) == NUM_DISPLAY_FLOATING ||
                   num_component_display(*right, false) == NUM_DISPLAY_FLOATING))
        result = number_with_display(result, NUM_DISPLAY_FLOATING);
    return result;
}

static number_t add(const number_t *a, const number_t *b)
{
    return num_display_binary(a, b, 0);
}

static number_t subtract(const number_t *a, const number_t *b)
{
    return num_display_binary(a, b, 1);
}

static number_t multiply(const number_t *a, const number_t *b)
{
    return num_display_binary(a, b, 2);
}

static void initialise(void)
{
    for (unsigned display = 0; display < 2; ++display) {
        for (unsigned kind = NUMBER_INTEGER; kind <= NUMBER_KIND_COUNT; ++kind) {
            display_backend_t *entry = &variants[display][kind];
            entry->original = kind == NUMBER_KIND_COUNT ? num_float_inline_dispatch() :
                                                          num_backend_for_kind((number_kind_t)kind);
            entry->backend = *entry->original;
            entry->display = (num_display_t)(display + NUM_DISPLAY_EXACT);
            entry->backend.clone = num_display_clone;
            entry->backend.with_sign = sign_copy;
            entry->backend.set_long = set_long;
            entry->backend.copy = copy;
            entry->backend.owned_binary[NUMBER_ADD] = add;
            entry->backend.owned_binary[NUMBER_SUBTRACT] = subtract;
            entry->backend.owned_binary[NUMBER_MULTIPLY] = multiply;
        }
    }
    atomic_store_explicit(&num_integral_float_backend, &variants[0][NUMBER_FLOAT].backend, memory_order_release);
    atomic_store_explicit(&ready, true, memory_order_release);
}

/* Change the local dispatch tag alone, retaining both numerical bits and their existing lifetime. */
number_t number_with_display(number_t value, num_display_t display)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend || (display != NUM_DISPLAY_EXACT && display != NUM_DISPLAY_FLOATING)) return value;
    value = canonical(value);
    if (backend->kind != NUMBER_COMPLEX &&
        display == (backend->exact ? NUM_DISPLAY_EXACT : NUM_DISPLAY_FLOATING)) return value;
    if (backend->kind == NUMBER_COMPLEX && display == num_display_kind(value)) return value;
    pthread_once(&once, initialise);
    unsigned row = !backend->primitive && backend->inline_payload ? NUMBER_KIND_COUNT : backend->kind;
    value.storage[2] = (uintptr_t)&variants[display - NUM_DISPLAY_EXACT][row].backend;
    return value;
}

/* Concrete publishers already know both the numerical row and the required integer presentation. */
const number_backend_t *num_integral_backend(bool cartesian)
{
    if (!atomic_load_explicit(&ready, memory_order_acquire))
        pthread_once(&once, initialise);
    return &variants[0][cartesian ? NUMBER_COMPLEX : NUMBER_FLOAT].backend;
}
