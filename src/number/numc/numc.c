/**
 * @file numc.c
 * @brief Independent complex ownership, component precision and real-root promotion.
 *
 * Each complex object embeds one real numr value and one imaginary numr value. Components independently
 * retain integer, fraction or classified floating storage, without recursive complex values or a forced
 * floating pair. Construction, cloning and precision changes commit only complete independently owned
 * results. Rounded floating results embed both components in one parent allocation; their release
 * requires no separate component destruction. Mathematical real-to-complex promotion belongs above
 * the real-only finite kernels.
 */
#include <errno.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_CONSTANTS_INTERNAL_ACCESS
#include "number_constants.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_REAL_INTERNAL_ACCESS
#include "number_real.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

struct _numc_t {
    numr_t real;
    numr_t imaginary;
    unsigned char embedded; /* 0: separate owners; 1: plain embedded; 3: embedded with auxiliary generations. */
    size_t precision; /* Explicit working budget; zero derives the budget from independently typed components. */
};

/* Query the selected embedded value in place without materialising a public numerical handle. */
num_display_t numc_component_display(const numc_t *value, bool imaginary)
{
    return numr_display_kind(imaginary ? &value->imaginary : &value->real);
}

/* Component policies determine the native whole-value category, with no numerical conversion. */
num_display_t numc_display_kind(const numc_t *value)
{
    num_display_t real = numr_display_kind(&value->real), imaginary = numr_display_kind(&value->imaginary);
    return real == imaginary ? real : NUM_DISPLAY_MIXED;
}

/* A borrowed stack view lives through synchronous evaluation; only the independently captured result escapes. */
numc_t *numc_elementary_real(const numr_t *value, numf_math_t operation, size_t precision)
{
    if (numr_kind(value) == NUMR_INVALID) {
        errno = EINVAL;
        return NULL;
    }
    numr_t zero = num_real_borrow(num_new());
    const numc_t input = {.real = *value, .imaginary = zero};
    return numc_elementary(&input, operation, precision);
}

/* The imaginary unit contains two exact real-only inline components, never a floating approximation. */
static const numc_t constant_i = {
    .real = {{0, 0, (uintptr_t)&number_primitive_backends[NUMBER_U16 - NUMBER_U16]}},
    .imaginary = {{1, 0, (uintptr_t)&number_primitive_backends[NUMBER_U16 - NUMBER_U16]}}
};
static const numc_t constant_neg_i = {
    .real = {{0, 0, (uintptr_t)&number_primitive_backends[NUMBER_U16 - NUMBER_U16]}},
    .imaginary = {{UINT16_MAX, 0, (uintptr_t)&number_primitive_backends[NUMBER_I16 - NUMBER_U16]}}
};
const number_t NUM_I = {{(uintptr_t)&constant_i, NUM_CONST_I, (uintptr_t)&number_numc_backend}};
const number_t NUM_NEG_I = {{(uintptr_t)&constant_neg_i, NUM_CONST_NEG_I, (uintptr_t)&number_numc_backend}};

static numc_t *capture_parts(numr_t real, numr_t imaginary)
{
    numc_t *result = NULL;
    if (numr_kind(&real) != NUMR_INVALID && numr_kind(&imaginary) != NUMR_INVALID)
        result = numc_take(&real, &imaginary);
    numr_destroy(&real);
    numr_destroy(&imaginary);
    return result;
}

/* Clone borrowed components only after both real-only source handles have been validated. */
numc_t *numc_create(const numr_t *real, const numr_t *imaginary)
{
    if (numr_kind(real) == NUMR_INVALID || numr_kind(imaginary) == NUMR_INVALID) {
        errno = EINVAL;
        return NULL;
    }
    numc_t *result = capture_parts(numr_clone(real), numr_clone(imaginary));
    if (result && numr_ordinary_float_borrow(real) && numr_ordinary_float_borrow(imaginary))
        result->precision = numr_pair_precision(real, imaginary);
    return result;
}

/* Allocate first, then transfer two by-value real owners without another component allocation. */
numc_t *numc_take(numr_t *real, numr_t *imaginary)
{
    if (!real || !imaginary || real == imaginary ||
        numr_kind(real) == NUMR_INVALID || numr_kind(imaginary) == NUMR_INVALID) {
        errno = EINVAL;
        return NULL;
    }
    numc_t *result = num_owned_allocate(sizeof(*result));
    if (!result)
        return NULL;
    *result = (numc_t){.real = *real, .imaginary = *imaginary};
    *real = (numr_t){0};
    *imaginary = (numr_t){0};
    return result;
}

/* Arithmetic callers already rounded their components; their working budget needs no metadata scan. */
numc_t *numc_take_work(numr_t *real, numr_t *imaginary, size_t precision)
{
    numc_t *result = numc_take(real, imaginary);
    if (result && (numr_kind(&result->real) == NUMR_FLOAT || numr_kind(&result->imaginary) == NUMR_FLOAT))
        result->precision = precision;
    return result;
}

static numc_t *finish_capture(numc_t *result, numf_t *real, numf_t *imaginary)
{
    if (!result)
        return NULL;
    result->embedded = true;
    result->precision = 0;
    numr_embed_float_pair(real, imaginary, &result->real, &result->imaginary);
    return result;
}

/* Both exact coordinate sums acquire their embedded owners only after rounding has completed. */
int numc_sum_float_views(const numf_view_t *sources, bool subtract, size_t precision, numc_t **result)
{
    numf_t *real = NULL, *imaginary = NULL;
    void *parent = NULL;
    numf_literal_t zeros[2];
    int status = numf_allocate_sum_pair(sizeof(numc_t), sources, subtract, precision,
                                        &parent, &real, &imaginary, zeros);
    if (status == 2) {
        *result = numc_literal_pair(zeros, precision);
        return *result ? 1 : -1;
    }
    if (status > 0) {
        *result = finish_capture(parent, real, imaginary);
        (*result)->precision = precision;
    }
    return status;
}

/* The owning complex layer supplies component addresses without repeated indexed accessor dispatch. */
bool numc_borrow_binary_views(const numc_t *left, const numc_t *right, numf_view_t *views)
{
    return numr_borrow_binary_float_views(&left->real, &left->imaginary, &right->real, &right->imaginary, views);
}

typedef struct {
    numf_view_t parts[6];
    size_t product_precision;
    size_t precision;
    bool subtract;
    numc_t *result;
} complex_accumulate_request_t;

/* Round each product coordinate before accumulation; only the final Cartesian parent escapes the workspace. */
static void *complex_accumulate_workspace(void *context)
{
    complex_accumulate_request_t *request = context;
    const numf_view_t *v = request->parts;
    numf_t *product[2] = {
        numf_product_sum_views(v + 2, v + 4, v + 3, v + 5, true, request->product_precision), NULL
    };
    if (product[0])
        product[1] = numf_product_sum_views(v + 2, v + 5, v + 3, v + 4, false, request->product_precision);
    numf_view_t sum[4] = {v[0], v[1]};
    if (product[0] && product[1] && numf_borrow(product[0], sum + 2) && numf_borrow(product[1], sum + 3)) {
        int status = numc_sum_float_views(sum, request->subtract, request->precision, &request->result);
        if (!status) {
            numf_operation_t operation = request->subtract ? NUMF_SUBTRACT : NUMF_ADD;
            numf_t *parts[2] = {numf_binary_views(sum, sum + 2, operation, request->precision), NULL};
            if (parts[0]) parts[1] = numf_binary_views(sum + 1, sum + 3, operation, request->precision);
            if (parts[1]) request->result = numc_capture_floats(parts[0], parts[1]);
            numf_clear(parts, 2);
        }
    }
    numf_clear(product, 2);
    return request->result;
}

/* Finite floating coordinates share one temporary frame while retaining the established two rounding boundaries. */
int numc_accumulate_floats(const numc_t *accumulator, const numc_t *left, const numc_t *right,
                             bool subtract, numc_t **result)
{
    complex_accumulate_request_t request = {.subtract = subtract};
    if (!numc_borrow_binary_views(accumulator, left, request.parts) ||
        !numr_borrow_ordinary_view(&right->real, request.parts + 4) ||
        !numr_borrow_ordinary_view(&right->imaginary, request.parts + 5)) return 0;
    size_t a = numc_precision(accumulator), b = numc_precision(left), c = numc_precision(right);
    request.product_precision = b > c ? b : c;
    request.precision = a > request.product_precision ? a : request.product_precision;
    size_t capacity = request.precision <= (512u * 1024u - 4096u) / 2 ?
        4096u + (request.precision + 7) / 8 * 16 : 512u * 1024u;
    numf_workspace_run_sized(complex_accumulate_workspace, &request, capacity);
    *result = request.result;
    return request.result ? 1 : -1;
}

/* Ordinary floating components can round straight into their final parent without exported temporaries. */
int numc_integral_capture(const numc_t *value, unsigned operation, numc_t **answer)
{
    const numf_t *real = numr_ordinary_float_borrow(&value->real);
    const numf_t *imaginary = numr_ordinary_float_borrow(&value->imaginary);
    if (!real || !imaginary)
        return 0;
    numf_t *r = NULL, *i = NULL;
    numc_t *result = numf_allocate_integral_pair(sizeof(numc_t), real, imaginary, operation, &r, &i);
    *answer = finish_capture(result, r, i);
    return result ? 1 : -1;
}

static numc_t *finish_decimal_capture(numc_t *result, numf_t *real, numf_t *imaginary,
                                       num_display_t real_display, num_display_t imaginary_display)
{
    if (result) {
        result->embedded = true;
        result->precision = 0;
        numr_embed_presented_pair(real, imaginary, real_display, imaginary_display, &result->real, &result->imaginary);
    }
    return result;
}

static num_display_t decimal_presentation(const numr_t *source, bool literal, numf_class_t classification,
                                           int64_t parameter, bool significant, num_display_t inherited)
{
    if (!literal)
        return NUM_DISPLAY_FLOATING;
    if (!significant)
        return parameter && classification == NUMF_CLASS_FINITE ? NUM_DISPLAY_FLOATING : NUM_DISPLAY_EXACT;
    return inherited ? inherited : numr_display_kind(source);
}

static numf_t *decimal_coordinate(const numf_t *source, int64_t parameter, bool significant,
                                 num_display_t *display)
{
    numf_class_t classification = numf_classification(source);
    size_t precision = numf_precision(source);
    if (classification != NUMF_CLASS_FINITE || numf_is_zero(source)) {
        if (classification == NUMF_CLASS_FINITE)
            return numf_clone(source);
        return numf_special(classification, numf_signbit(source), precision);
    }
    return numf_round_decimal(source, parameter, significant, precision, display);
}

/* Decimal work borrows its two scalar inputs and exports only the final independently owned parent. */
int numc_decimal_capture(const numc_t *value, int64_t parameter, bool significant,
                         num_display_t inherited, numc_t **answer)
{
    const numf_t *real = numr_ordinary_float_borrow(&value->real);
    const numf_t *imaginary = numr_ordinary_float_borrow(&value->imaginary);
    if (!real || !imaginary)
        return 0;
    numf_class_t real_class = numf_classification(real), imaginary_class = numf_classification(imaginary);
    bool real_literal = real_class != NUMF_CLASS_FINITE || numf_is_zero(real);
    bool imaginary_literal = imaginary_class != NUMF_CLASS_FINITE || numf_is_zero(imaginary);
    num_display_t real_display = decimal_presentation(&value->real, real_literal, real_class,
                                                       parameter, significant, inherited);
    num_display_t imaginary_display = decimal_presentation(&value->imaginary, imaginary_literal, imaginary_class,
                                                            parameter, significant, inherited);
    if (real_literal && imaginary_literal) {
        numf_t *r = NULL, *i = NULL;
        numc_t *result = numf_allocate_integral_pair(sizeof(numc_t), real, imaginary, 2, &r, &i);
        *answer = finish_decimal_capture(result, r, i, real_display, imaginary_display);
        return result ? 1 : -1;
    }
    numf_t *r = decimal_coordinate(real, parameter, significant, &real_display);
    if (!r)
        return errno == ERANGE ? 0 : -1;
    numf_t *i = decimal_coordinate(imaginary, parameter, significant, &imaginary_display);
    if (!i) {
        int failure = errno;
        numf_free(r);
        errno = failure;
        return failure == ERANGE ? 0 : -1;
    }
    numf_t *captured_real = NULL, *captured_imaginary = NULL;
    bool release = false;
    numc_t *captured = numf_allocate_embedded_pair(sizeof(numc_t), r, i, &captured_real, &captured_imaginary, &release);
    *answer = finish_decimal_capture(captured, captured_real, captured_imaginary, real_display, imaginary_display);
    if (captured && release) captured->embedded = 3;
    numf_free(r); numf_free(i);
    return *answer ? 1 : -1;
}

static numc_t *capture_display_pair(const numf_t *real, const numf_t *imaginary,
                                    num_display_t real_display, num_display_t imaginary_display)
{
    numf_t *r = NULL, *i = NULL;
    bool release = false;
    numc_t *result = numf_allocate_embedded_pair(sizeof(numc_t), real, imaginary, &r, &i, &release);
    finish_decimal_capture(result, r, i, real_display, imaginary_display);
    if (result) result->precision = numf_pair_precision(real, imaginary);
    if (result && release) result->embedded = 3;
    return result;
}

/* Mathematical outputs own one compact parent allocation, with two independent real handles. */
numc_t *numc_capture_floats(const numf_t *real, const numf_t *imaginary)
{
    return capture_display_pair(real, imaginary, NUM_DISPLAY_FLOATING, NUM_DISPLAY_FLOATING);
}

typedef struct {
    const numc_t *source;
    const numf_t *part[2];
    int exponent;
    size_t precision;
} decimal_scale_request_t;

/* Temporary digits stay in the numerical workspace; only the completed parent uses persistent storage. */
static void *decimal_scale_workspace(void *context)
{
    const decimal_scale_request_t *request = context;
    numf_t *parts[2] = {0};
    num_display_t display[2] = {NUM_DISPLAY_FLOATING, NUM_DISPLAY_FLOATING};
    for (unsigned part = 0; part < 2; ++part) {
        const numf_t *source = request->part[part];
        if (numf_is_zero(source)) {
            parts[part] = numf_clone(source);
            display[part] = numr_display_kind(part ? &request->source->imaginary : &request->source->real);
        } else parts[part] = numf_classification(source) == NUMF_CLASS_FINITE ?
            numf_scaled_decimal(source, request->exponent, request->precision) :
            numf_with_precision(source, request->precision);
        if (!parts[part]) {
            numf_free(parts[0]); numf_free(parts[1]);
            return NULL;
        }
    }
    numc_t *result = capture_display_pair(parts[0], parts[1], display[0], display[1]);
    numf_free(parts[0]); numf_free(parts[1]);
    return result;
}

/* Exact and named coordinates retain their original dispatch without creating a temporary public scope. */
static numc_t *decimal_scale_general(const numc_t *value, int exponent, size_t precision)
{
    number_t parts[2] = {0};
    numc_t *result = NULL;
    for (unsigned part = 0; part < 2; ++part) {
        number_t original = numr_borrow_number(part ? &value->imaginary : &value->real);
        const number_backend_t *backend = num_backend_of(&original);
        if (num_is_zero(original)) parts[part] = num_clone(original);
        else if (backend->exact) parts[part] = num_mul_pow10(original, exponent);
        else {
            const numf_t *source = num_payload(&original);
            numf_t *scaled = numf_classification(source) == NUMF_CLASS_FINITE ?
                numf_scaled_decimal(source, exponent, precision) : numf_with_precision(source, precision);
            parts[part] = num_float_publish(scaled);
        }
        if (!num_is_valid(parts[part])) goto finish;
    }
    numr_t real = num_real_borrow(parts[0]), imaginary = num_real_borrow(parts[1]);
    result = numc_create(&real, &imaginary);
finish:
    num_destroy(parts); num_destroy(parts + 1);
    return result;
}

/* Coordinates share the final parent, with original exactness and zero budgets retained independently. */
numc_t *numc_scale_decimal(const numc_t *value, int exponent)
{
    if (!value) { errno = EINVAL; return NULL; }
    if (!exponent) return numc_clone(value);
    const numf_t *real = numr_float_borrow(&value->real);
    const numf_t *imaginary = numr_float_borrow(&value->imaginary);
    if (!real || !imaginary) {
        size_t precision = numc_precision(value);
        return decimal_scale_general(value, exponent, precision ? precision : num_get_default_prec_bits());
    }
    numf_decimal_pair_t captured;
    int status = numf_allocate_decimal_pair(sizeof(numc_t), real, imaginary, exponent, 0, &captured);
    if (status < 0) return NULL;
    if (status > 0)
        return finish_decimal_capture(captured.parent, captured.real, captured.imaginary,
            captured.real_zero ? numr_display_kind(&value->real) : NUM_DISPLAY_FLOATING,
            captured.imaginary_zero ? numr_display_kind(&value->imaginary) : NUM_DISPLAY_FLOATING);
    size_t precision = numf_pair_precision(real, imaginary);
    decimal_scale_request_t request = {value, {real, imaginary}, exponent, precision};
    size_t capacity = precision <= 8 * (512u * 1024u - 2048u) / 16 ?
        2048u + (precision + 7) / 8 * 16 : 512u * 1024u;
    return numf_workspace_run_sized(decimal_scale_workspace, &request, capacity);
}

/* Discrete limits and rounded finite coordinates share the same private parent ownership policy. */
numc_t *numc_capture_result(const numf_t *real, const numf_t *imaginary,
                            const numf_literal_t *literals, size_t precision)
{
    numf_t *r = NULL, *i = NULL;
    numc_t *result = numf_allocate_result_pair(sizeof(numc_t), real, imaginary, literals, precision, &r, &i);
    return finish_capture(result, r, i);
}

/* Discrete mathematical output bypasses repeated validation of the already accepted limit recipes. */
numc_t *numc_literal_pair(const numf_literal_t *literals, size_t precision)
{
    if (sizeof(uintptr_t) == sizeof(uint64_t) && precision <= 65536 &&
        literals[0].classification == NUMF_CLASS_FINITE && literals[1].classification == NUMF_CLASS_FINITE) {
        numc_t *result = num_owned_allocate(sizeof(*result));
        if (result) {
            result->embedded = 0;
            result->precision = precision;
            numr_embed_literal_pair(literals, literals + 1, precision, &result->real, &result->imaginary);
        }
        return result;
    }
    numf_t *r = NULL, *i = NULL;
    numc_t *result = numf_allocate_literal_pair(sizeof(numc_t), literals, precision, &r, &i);
    return finish_capture(result, r, i);
}

/* The immutable guarded catalogue generation is rounded directly into the owned Cartesian parent. */
numc_t *numc_constant_pair(numf_literal_t literal, numf_constant_t constant, unsigned constant_part,
                            bool negative, size_t precision)
{
    numf_t *r = NULL, *i = NULL;
    numc_t *result = numf_allocate_constant_pair(sizeof(numc_t), literal, constant, constant_part,
                                                 negative, precision, &r, &i);
    return finish_capture(result, r, i);
}

static __attribute__((noinline)) numc_t *clone_mixed(const numc_t *value)
{
    numc_t *result = numc_create(numc_component(value, NUMC_REAL), numc_component(value, NUMC_IMAGINARY));
    if (result) result->precision = value->precision;
    return result;
}

/* Deep cloning preserves each real component's independent kind, presentation and precision. */
numc_t *numc_clone(const numc_t *value)
{
    if (!value) { errno = EINVAL; return NULL; }
    void *parent;
    int status = numr_allocate_cloned_float_pair(sizeof(numc_t), &value->real, &value->imaginary, 0, &parent);
    if (!status) return clone_mixed(value);
    if (status < 0) return NULL;
    numc_t *result = parent;
    result->embedded = status == 2 ? 3 : 1;
    result->precision = value->precision;
    return result;
}

/* The complex object has sole ownership of its two embedded real values. */
void numc_free(numc_t *value)
{
    if (value) {
        if (value->embedded != 1) {
            numr_destroy(&value->real);
            numr_destroy(&value->imaginary);
        }
        num_owned_release(value);
    }
}

/* Component access returns immutable real-only handles, never a recursive numerical object. */
const numr_t *numc_component(const numc_t *value, numc_component_t component)
{
    if (!value || (unsigned)component >= NUMC_COMPONENT_COUNT) {
        errno = EINVAL;
        return NULL;
    }
    const numr_t *const components[NUMC_COMPONENT_COUNT] = {&value->real, &value->imaginary};
    return components[component];
}

/* Precision inspection belongs with the two private component handles, rather than repeated index queries. */
size_t numc_precision(const numc_t *value)
{
    if (!value)
        return 0;
    return value->precision ? value->precision : numr_pair_precision(&value->real, &value->imaginary);
}

/* Axis admission borrows original components once, without exporting or copying either real handle. */
const numf_t *numc_nonfinite_axis(const numc_t *value, numf_literal_t *literal, bool *imaginary_negative)
{
    return value ? numr_nonfinite_axis(&value->real, &value->imaginary, literal, imaginary_negative) : NULL;
}

/* Exactness is per component, so a fraction plus a float remains distinguishable from two exact values. */
bool numc_is_exact(const numc_t *value)
{
    return value && numr_kind(&value->real) != NUMR_FLOAT && numr_kind(&value->imaginary) != NUMR_FLOAT;
}

/* A floating signed imaginary zero still describes a real numerical value. */
bool numc_is_real(const numc_t *value)
{
    return value && numr_is_zero(&value->imaginary);
}

/* A complete replacement is returned only after both independently rounded components succeed. */
numc_t *numc_with_precision(const numc_t *value, size_t precision)
{
    if (!value || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    numc_t *result = capture_parts(numr_with_precision(&value->real, precision),
                                  numr_with_precision(&value->imaginary, precision));
    if (result) result->precision = precision;
    return result;
}

/* Explicit floating capture converts exact components without changing ordinary precision-copy semantics. */
numc_t *numc_float_copy(const numc_t *value, size_t precision)
{
    if (!value || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    numf_t *real = numr_float_copy(&value->real, precision);
    numf_t *imaginary = real ? numr_float_copy(&value->imaginary, precision) : NULL;
    numc_t *result = imaginary ? numc_capture_floats(real, imaginary) : NULL;
    numf_free(real); numf_free(imaginary);
    return result;
}

/* Ordinary embedded components change sign in their sole copied parent without separate owners. */
static numc_t *signed_copy(const numc_t *value, bool negate_real)
{
    if (!value) {
        errno = EINVAL;
        return NULL;
    }
    void *parent = NULL;
    int status = numr_allocate_cloned_float_pair(sizeof(numc_t), &value->real, &value->imaginary,
                                                  negate_real ? 3 : 2, &parent);
    if (status < 0) return NULL;
    if (status > 0) {
        numc_t *result = parent;
        result->embedded = 1;
        result->precision = value->precision;
        return result;
    }
    numc_t *result = capture_parts(negate_real ? numr_neg(&value->real) : numr_clone(&value->real),
                                   numr_neg(&value->imaginary));
    if (result) result->precision = value->precision;
    return result;
}

/* Both signs change through their owning real policies, preserving exact storage. */
numc_t *numc_neg(const numc_t *value)
{
    return signed_copy(value, true);
}

/* An owning composition can reuse its complete result rather than allocating two signed copies. */
numc_t *numc_negate_owned(numc_t *value)
{
    if (!value) {
        errno = EINVAL;
        return NULL;
    }
    if (value == &constant_i || value == &constant_neg_i)
        return numc_neg(value);
    if (!numr_negate_owned(&value->real) || !numr_negate_owned(&value->imaginary)) {
        numc_free(value);
        return NULL;
    }
    return value;
}

/* Conjugation copies the real value and negates only the imaginary owner. */
numc_t *numc_conjugate(const numc_t *value)
{
    return signed_copy(value, false);
}

/* The first principal branch promotion uses the real root kernel without manufacturing an approximate zero. */
numc_t *numc_sqrt_real(const numr_t *value, size_t precision)
{
    if (numr_kind(value) == NUMR_INVALID || !num_precision_valid(precision)) {
        errno = EINVAL;
        return NULL;
    }
    bool negative = numr_sign(value) < 0;
    numr_t root = negative ? numr_sqrt_magnitude(value, precision) : numr_sqrt(value, precision);
    if (numr_kind(&root) == NUMR_INVALID)
        return NULL;
    root = numr_with_display(root, NUM_DISPLAY_FLOATING);
    numr_t zero = numr_from_exact(num_new());
    numc_t *result = negative ? capture_parts(zero, root) : capture_parts(root, zero);
    if (result) result->precision = precision;
    return result;
}
