/**
 * @file number_circular.c
 * @brief Circular versine/coversine profiles, their halves and principal inverse family dispatch.
 *
 * Forward real profiles propagate native circular and original-source uncertainty before a single
 * final rounding. Cosine profiles use squared half-angle factors to retain tiny results. Principal
 * inverses keep exact affine endpoint distances before entering ordinary inverse-circular kernels.
 * Complex continuations retain the existing guarded-agreement policy. All work stays in native
 * real-only components and the owning complex container; no reference numerical engine is used.
 */
#include <errno.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"

typedef struct {
    number_t source;
    numr_t real;
    size_t precision;
    unsigned profile;
    bool inverse;
} circular_request_t;

static number_t circular_work(const void *context, size_t precision)
{
    const circular_request_t *request = context;
    unsigned profile = request->profile;
    bool half = profile >= 4, cosine = (profile & 2) == 0, positive = (profile & 1) != 0;
    number_t values[5] = {num_const_prec(request->source, precision)};
    number_t answer = {0};
    if (!num_is_valid(values[0]))
        goto finish;
    if (request->inverse) {
        values[1] = half ? num_ldexp(values[0], 1) : num_clone(values[0]);
        if (num_is_valid(values[1]))
            values[2] = positive ? num_sub(values[1], NUM_ONE) : num_sub(NUM_ONE, values[1]);
        if (num_is_valid(values[2]))
            answer = num_unary_math_work(values[2], cosine ? NUMF_ACOS : NUMF_ASIN, precision);
    } else if (cosine) {
        values[1] = num_ldexp(values[0], -1);
        if (num_is_valid(values[1]))
            values[2] = num_unary_math_work(values[1], positive ? NUMF_COS : NUMF_SIN, precision);
        if (num_is_valid(values[2]))
            values[3] = num_mul(values[2], values[2]);
        if (num_is_valid(values[3]))
            answer = num_ldexp(values[3], half ? 0 : 1);
    } else {
        values[1] = num_unary_math_work(values[0], NUMF_SIN, precision);
        if (num_is_valid(values[1]))
            values[2] = positive ? num_add(NUM_ONE, values[1]) : num_sub(NUM_ONE, values[1]);
        if (num_is_valid(values[2]))
            answer = num_ldexp(values[2], half ? -1 : 0);
    }
finish:
    for (unsigned i = 0; i < 5; ++i)
        num_destroy(values + i);
    return answer;
}

/* Every failed enclosure retries the original real source, preserving exact fractions and named identities. */
static void *circular_workspace(void *context)
{
    circular_request_t *request = context;
    size_t extra = request->inverse ? 40 + 64u - (unsigned)__builtin_clzll(request->precision) : 64;
    if (request->precision < 32 && extra < 32 - request->precision)
        extra = 32 - request->precision;
    for (;;) {
        if (extra > SIZE_MAX - request->precision || !num_precision_valid(request->precision + extra)) {
            errno = EOVERFLOW;
            return NULL;
        }
        size_t working = request->precision + extra;
        numf_t *owned = NULL, *answer = NULL;
        const numf_t *input = request->inverse ? numr_float_operand(&request->real, working, &owned) :
            num_math_operand(&request->real, NUMF_SIN, false, working, &owned);
        int status = !input ? -1 : request->inverse ?
            numf_inverse_circular_profile_enclosed(input, request->profile, working, request->precision, &answer) :
            numf_circular_profile_enclosed(input, request->profile, working, request->precision, &answer);
        numf_free(owned);
        if (status < 0)
            return NULL;
        if (status) {
            if (!numf_escape(&answer)) {
                numf_free(answer);
                return NULL;
            }
            return answer;
        }
        if (extra > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            return NULL;
        }
        extra *= 2;
    }
}

/* Exact rational circular identities must remain exact through affine profiles, including dyadic halfways. */
static number_t circular_identity(number_t source, unsigned profile, size_t precision, bool *handled)
{
    const number_backend_t *backend = num_backend_of(&source);
    bool cosine = (profile & 2) == 0;
    number_t factor = {0};
    *handled = false;
    if (num_is_zero(source))
        factor = cosine ? NUM_ONE : NUM_ZERO;
    else if (backend->kind == NUMBER_FLOAT && numf_is_named(num_payload(&source))) {
        bool known = false;
        factor = numf_named_circular(num_payload(&source), cosine ? NUMF_COS : NUMF_SIN, precision, &known);
        const number_backend_t *kind = num_backend_of(&factor);
        if (!known || !kind || kind->kind > NUMBER_RATIONAL) {
            bool failed = known && !kind;
            num_destroy(&factor);
            *handled = failed;
            return (number_t){0};
        }
    } else
        return (number_t){0};
    *handled = true;
    number_t exact = (profile & 1) ? num_add(NUM_ONE, factor) : num_sub(NUM_ONE, factor);
    if (num_is_valid(exact) && profile >= 4) {
        number_t half = num_ldexp(exact, -1);
        num_destroy(&exact);
        exact = half;
    }
    num_destroy(&factor);
    return number_with_display(exact, NUM_DISPLAY_FLOATING);
}

static number_t circular_family(number_t source, unsigned profile, bool inverse)
{
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    circular_request_t request = {.source = source, .precision = num_get_effective_prec_bits(source),
                                  .profile = profile, .inverse = inverse};
    if (backend->kind == NUMBER_COMPLEX) {
        numc_t *answer = NULL;
        int enclosed = numc_circular_profile_enclosed(num_payload(&source), profile + (inverse ? 8 : 0),
                                                       request.precision, &answer);
        if (enclosed)
            return num_complex_publish(answer);
    }
    bool real_inverse = inverse && backend->kind == NUMBER_FLOAT &&
        !numf_is_named(num_payload(&source)) && num_sign(source) >= 0 && numf_top(num_payload(&source)) <= 0;
    if ((inverse && !real_inverse) || backend->kind == NUMBER_COMPLEX)
        return num_refine_math(&request, request.precision, circular_work);
    if (real_inverse && request.precision <= 106) {
        numf_t *answer = NULL;
        int native = numf_inverse_circular_profile_native(num_payload(&source), profile, request.precision, &answer);
        if (native)
            return num_float_publish(answer);
    }
    if (!inverse) {
        if (backend->kind == NUMBER_FLOAT && request.precision <= 53 &&
            !numf_is_named(num_payload(&source))) {
            numf_t *answer = NULL;
            int native = numf_circular_profile_native(num_payload(&source), profile, request.precision, &answer);
            if (native)
                return num_float_publish(answer);
        }
        bool handled;
        number_t identity = circular_identity(source, profile, request.precision, &handled);
        if (handled)
            return identity;
    }
    request.real = num_real_borrow(source);
    return num_float_publish(numf_workspace_run(circular_workspace, &request));
}

/* Evaluate the versine through its shared circular family. */
number_t num_versin(const number_t number)
{
    return circular_family(number, 0, false);
}

/* Evaluate the vercosine through its shared circular family. */
number_t num_vercos(const number_t number)
{
    return circular_family(number, 1, false);
}

/* Evaluate the coversine through its shared circular family. */
number_t num_coversin(const number_t number)
{
    return circular_family(number, 2, false);
}

/* Evaluate the covercosine through its shared circular family. */
number_t num_covercos(const number_t number)
{
    return circular_family(number, 3, false);
}

/* Evaluate the haversine through its shared circular family. */
number_t num_haversin(const number_t number)
{
    return circular_family(number, 4, false);
}

/* Evaluate the havercosine through its shared circular family. */
number_t num_havercos(const number_t number)
{
    return circular_family(number, 5, false);
}

/* Evaluate the hacoversine through its shared circular family. */
number_t num_hacoversin(const number_t number)
{
    return circular_family(number, 6, false);
}

/* Evaluate the hacovercosine through its shared circular family. */
number_t num_hacovercos(const number_t number)
{
    return circular_family(number, 7, false);
}

/* Evaluate the principal inverse versine through its shared circular family. */
number_t num_arcversin(const number_t number)
{
    return circular_family(number, 0, true);
}

/* Evaluate the principal inverse vercosine through its shared circular family. */
number_t num_arcvercos(const number_t number)
{
    return circular_family(number, 1, true);
}

/* Evaluate the principal inverse coversine through its shared circular family. */
number_t num_arccoversin(const number_t number)
{
    return circular_family(number, 2, true);
}

/* Evaluate the principal inverse covercosine through its shared circular family. */
number_t num_arccovercos(const number_t number)
{
    return circular_family(number, 3, true);
}

/* Evaluate the principal inverse haversine through its shared circular family. */
number_t num_archaversin(const number_t number)
{
    return circular_family(number, 4, true);
}

/* Evaluate the principal inverse havercosine through its shared circular family. */
number_t num_archavercos(const number_t number)
{
    return circular_family(number, 5, true);
}

/* Evaluate the principal inverse hacoversine through its shared circular family. */
number_t num_archacoversin(const number_t number)
{
    return circular_family(number, 6, true);
}

/* Evaluate the principal inverse hacovercosine through its shared circular family. */
number_t num_archacovercos(const number_t number)
{
    return circular_family(number, 7, true);
}
