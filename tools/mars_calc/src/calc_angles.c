/**
 * @file calc_angles.c
 * @brief Native angle conversions, DMS input and precision-preserving sexagesimal result presentation.
 *
 * Uses number_t throughout decomposition and conversion. Formatting rounds total arcseconds before splitting
 * components, so carries never produce sixty seconds/minutes. Presentation never replaces a stored operand.
 */
#include <math.h>

#include "format-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "internal/number_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_angles_internal.h"

static bool calc_angle_negative(number_t value)
{
    return num_lt(value, NUM_ZERO) || (num_is_zero(value) && signbit(num_to_double(value)));
}

static number_t calc_angle_pi(number_t value)
{
    size_t bits = num_get_effective_prec_bits(value), current = num_get_default_prec_bits();
    return num_const_prec(NUM_PI, bits > current ? bits : current);
}

/* Divide first so exact multiples of pi avoid an unnecessary rounded product. */
number_t calc_degrees(number_t radians)
{
    NUM_SCOPE(scope);
    number_t pi = calc_angle_pi(radians);
    return number_scope_result(&scope, num_mul(num_div(radians, pi), num_create_from_long(180)));
}

/* Divide by the exact half-turn before multiplying by the native pi constant. */
number_t calc_radians(number_t degrees)
{
    NUM_SCOPE(scope);
    number_t pi = calc_angle_pi(degrees);
    return number_scope_result(&scope, num_mul(num_div(degrees, num_create_from_long(180)), pi));
}

/* Only the degree component carries a sign; minute and second components are magnitudes. */
number_t calc_from_dms(number_t degrees, number_t minutes, number_t seconds)
{
    NUM_SCOPE(scope);
    number_t sixty = num_create_from_long(60), hour = num_create_from_long(3600);
    if (!num_is_finite(degrees) || !num_is_real(degrees) || !num_is_integer(degrees) ||
        !num_is_real(minutes) || !num_is_integer(minutes) || !num_ge(minutes, NUM_ZERO) || !num_lt(minutes, sixty) ||
        !num_is_finite(seconds) || !num_is_real(seconds) || !num_ge(seconds, NUM_ZERO) || !num_lt(seconds, sixty))
        return NUM_NAN;
    number_t value = num_add(num_abs(degrees), num_add(num_div(minutes, sixty), num_div(seconds, hour)));
    return number_scope_result(&scope, calc_angle_negative(degrees) ? num_neg(value) : num_clone(value));
}

/* Interpret the stored angular unit, converting radians before formatting without changing the retained value. */
string_t *calc_result_dms_text(const calc_t *calculator, unsigned decimal_places)
{
    number_t value = calc_borrow_result(calculator);
    if (!num_is_finite(value) || !num_is_real(value) || decimal_places > 78913)
        return NULL;
    return num_to_dms(value, calc_angle_mode(calculator) == CALC_RADIANS, (int)decimal_places);
}
