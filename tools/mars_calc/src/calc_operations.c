/**
 * @file calc_operations.c
 * @brief Typed execution for the calculator's complete numerical function catalogue.
 *
 * Dispatch uses a fixed array of typed call adapters rather than a growing switch or incompatible callback casts.
 * Metadata and name hashing live in generated calc_catalog.c. All mathematics delegates to libmarscalc.
 * Temporary approximate arguments adopt the selected working precision before execution; stored operands and
 * exact integers/fractions are borrowed unchanged. Oversized integer results use the slider's maximum floating
 * precision, or a higher custom precision. The controller's forward replay list reuses this dispatcher when
 * a precision change recomputes a value from its original operations. Shared inexact constant results
 * become precision-bound native snapshots while retaining their mathematical identities.
 */
#include <string.h>

#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "internal/number_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_angles_internal.h"

static number_t calc_call_0(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    (void)arguments;
    (void)count;
    return operation->call.f0();
}

static number_t calc_call_1(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    (void)count;
    return operation->call.f1(arguments[0]);
}

static number_t calc_call_2(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    (void)count;
    return operation->call.f2(arguments[0], arguments[1]);
}

static number_t calc_call_3(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    (void)count;
    return operation->call.f3(arguments[0], arguments[1], arguments[2]);
}

static number_t calc_call_4(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    (void)count;
    return operation->call.f4(arguments[0], arguments[1], arguments[2], arguments[3]);
}

static number_t calc_call_5(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    (void)count;
    return operation->call.f5(arguments[0], arguments[1], arguments[2], arguments[3], arguments[4]);
}

static number_t calc_call_6(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    (void)count;
    return operation->call.f6(arguments[0], arguments[1], arguments[2], arguments[3], arguments[4], arguments[5]);
}

static number_t calc_call_7(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    (void)count;
    return operation->call.f7(arguments[0], arguments[1], arguments[2], arguments[3], arguments[4], arguments[5], arguments[6]);
}

static number_t calc_call_8(const calc_operation_t *operation, const number_t *arguments, unsigned count)
{
    return operation->call.fv(arguments, count);
}

static number_t calc_operation_execute(const calc_operation_t *operation, const number_t *arguments, unsigned count,
                                      calc_angle_mode_t angles)
{
    static number_t (*const calls[])(const calc_operation_t *, const number_t *, unsigned) = {
        calc_call_0, calc_call_1, calc_call_2, calc_call_3, calc_call_4,
        calc_call_5, calc_call_6, calc_call_7, calc_call_8
    };
    if (!operation || (count && !arguments) || count < operation->info.minimum_arity ||
        count > operation->info.maximum_arity || operation->dispatch >= sizeof calls / sizeof *calls)
        return NUM_NAN;
    if (operation->dispatch == 2 && operation->call.f2 == num_pow) {
        number_t magnitude = num_abs(arguments[1]), limit = num_create_from_long(1000000);
        bool excessive = !num_is_finite(magnitude) || num_gt(magnitude, limit);
        num_destroy(&limit);
        num_destroy(&magnitude);
        if (excessive)
            return NUM_NAN;
    }
    number_t converted = NUM_NAN, local[CALC_STACK_LIMIT];
    if (angles == CALC_DEGREES &&
        (operation->angle == CALC_ANGLE_INPUT_0 || operation->angle == CALC_ANGLE_INPUT_1 ||
         (operation->angle >= CALC_ANGLE_SIN && operation->angle <= CALC_ANGLE_HACOVERCOS))) {
        unsigned index = operation->angle == CALC_ANGLE_INPUT_1;
        if (index >= count)
            return NUM_NAN;
        memcpy(local, arguments, count * sizeof *arguments);
        local[index] = converted = calc_radians(arguments[index]);
        arguments = local;
    }
    number_t result = calls[operation->dispatch](operation, arguments, count);
    num_destroy(&converted);
    if ((angles == CALC_DEGREES && operation->angle == CALC_ANGLE_OUTPUT) ||
        (angles == CALC_RADIANS && operation->angle == CALC_ANGLE_DMS)) {
        number_t adjusted = angles == CALC_DEGREES ? calc_degrees(result) : calc_radians(result);
        num_destroy(&result);
        result = adjusted;
    }
    return result;
}

/* Apply working precision to temporary native operands before invoking the shared typed dispatch. */
number_t calc_operation_run(const calc_operation_t *operation, const number_t *arguments, unsigned count,
                            calc_angle_mode_t angles)
{
    if (!operation || count > CALC_STACK_LIMIT || (count && !arguments))
        return NUM_NAN;
    number_t local[CALC_STACK_LIMIT], owned[CALC_STACK_LIMIT];
    size_t saved = num_get_default_prec_bits();
    unsigned bits = (unsigned)saved;
    for (unsigned i = 0; i < count; ++i)
        bits = calc_value_precision(arguments[i], bits);
    num_set_default_prec_bits(bits);
    unsigned retained = 0;
    bool ok = true;
    for (unsigned i = 0; ok && i < count; ++i) {
        local[i] = arguments[i];
        if (!num_is_exact(arguments[i]) && num_get_prec_bits(arguments[i]) != bits) {
            local[i] = owned[retained++] = num_const_prec(arguments[i], bits);
            ok = num_is_finite(local[i]);
        }
    }
    number_t result = ok ? calc_operation_execute(operation, local, count, angles) : NUM_NAN;
    if (num_is_immortal(result) && !num_is_exact(result))
        result = num_const_prec(result, bits);
    for (unsigned i = 0; i < retained; ++i)
        num_destroy(&owned[i]);
    result = calc_value_bound(result, bits);
    num_set_default_prec_bits(saved);
    return result;
}
