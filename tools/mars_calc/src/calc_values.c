/**
 * @file calc_values.c
 * @brief Calculator cache ownership, bounded integer storage, Undo roots and atomic precision replay.
 *
 * Cached numbers and forward-list positions travel together through snapshots. Oversized exact integer
 * components become slider-maximum floating values; their original calculation remains replayable.
 * Exact fractional components are copied through the native storage codec when ordinary cloning could apply
 * a smaller rational budget.
 * Replay evaluates all live values before replacing any cache; cancellation retains the old state.
 */
#include "mars_precision.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "internal/number_internal.h"
#define MARS_SHARED_NUMBER_STORAGE_INTERNAL_ACCESS
#include "internal/number_storage_internal.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "internal/number_format_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_values_internal.h"

static bool value_oversized(number_t value, unsigned limit)
{
    return num_is_integer(value) && num_get_exponent2(value) >= (long)limit;
}

static bool value_needs_rounding(number_t value, unsigned limit, unsigned stored)
{
    return value_oversized(value, limit) && (num_is_exact(value) || num_get_prec_bits(value) > stored);
}

/* Keep a wide stored integer's mantissa through subsequent arithmetic rather than reducing it to display precision. */
unsigned calc_value_precision(number_t value, unsigned bits)
{
    number_t real, imaginary;
    if (!numi_format_borrow_parts(value, &real, &imaginary))
        return bits;
    const number_t parts[] = {real, imaginary};
    unsigned minimum = mars_precision_slider_position(CALC_MAX_WORKING_PRECISION);
    for (unsigned i = 0; i < 2; ++i) {
        size_t precision = num_get_prec_bits(parts[i]);
        if (!num_is_exact(parts[i]) && value_oversized(parts[i], CALC_EXACT_INTEGER_BITS) && precision >= minimum) {
            unsigned working = precision >= CALC_MAX_WORKING_PRECISION - CALC_GUARD_BITS ?
                               CALC_MAX_WORKING_PRECISION : (unsigned)precision + CALC_GUARD_BITS;
            if (working > bits)
                bits = working;
        }
    }
    return bits;
}

static number_t value_rounded(number_t value, unsigned bits)
{
    return number_with_display(num_as_inexact_real_prec(value, bits), NUM_DISPLAY_FLOATING);
}

/* Keep ordinary integers exact, bounding large components before they become persistent calculator caches. */
number_t calc_value_bound(number_t value, unsigned bits)
{
    if (bits < 53 || bits > CALC_MAX_WORKING_PRECISION) {
        num_destroy(&value);
        return NUM_NAN;
    }
    unsigned limit = bits > CALC_EXACT_INTEGER_BITS ? bits : CALC_EXACT_INTEGER_BITS;
    unsigned stored = mars_precision_slider_position(CALC_MAX_WORKING_PRECISION);
    if (bits > stored + CALC_GUARD_BITS)
        stored = bits - CALC_GUARD_BITS;
    number_t real, imaginary;
    if (!numi_format_borrow_parts(value, &real, &imaginary))
        return value;
    bool large_real = value_needs_rounding(real, limit, stored);
    bool large_imaginary = value_needs_rounding(imaginary, limit, stored);
    if (!large_real && !large_imaginary)
        return value;
    size_t saved = num_get_default_prec_bits();
    num_set_default_prec_bits(stored);
    number_t result;
    if (num_is_real(value)) {
        result = value_rounded(real, stored);
    } else {
        number_t a = large_real ? value_rounded(real, stored) : calc_value_clone(real);
        number_t b = large_imaginary ? value_rounded(imaginary, stored) : calc_value_clone(imaginary);
        number_t term = num_mul(b, NUM_I);
        result = num_add(a, term);
        num_destroy(&term);
        num_destroy(&b);
        num_destroy(&a);
    }
    num_destroy(&value);
    num_set_default_prec_bits(saved);
    return result;
}

/* Normalise old saved caches without replacing their replay sources or changing the stored snapshot structure. */
bool calc_values_bound(calc_values_t *values, unsigned bits)
{
    size_t *positions[CALC_VALUE_ROOTS];
    number_t *numbers[CALC_VALUE_ROOTS];
    size_t count = calc_values_positions(values, positions, numbers);
    for (size_t i = 0; i < count; ++i) {
        *numbers[i] = calc_value_bound(*numbers[i], bits);
        if (!num_is_finite(*numbers[i]))
            return false;
    }
    return true;
}

number_t calc_value_clone(number_t value)
{
    number_t real, imaginary;
    bool fraction = numi_format_borrow_parts(value, &real, &imaginary) &&
                    ((num_is_exact(real) && !num_is_integer(real)) ||
                     (num_is_exact(imaginary) && !num_is_integer(imaginary)));
    if (!fraction)
        return num_clone(value);
    string_t *text = number_storage_encode(value);
    number_t copy = text ? number_storage_decode(text) : NUM_NAN;
    string_free(text);
    return copy;
}

void calc_values_clear(calc_values_t *values)
{
    for (size_t i = 0; i < values->count; ++i)
        num_destroy(&values->stack[i]);
    if (values->has_result)
        num_destroy(&values->result);
    if (values->has_memory)
        num_destroy(&values->memory);
    if (values->has_infix)
        num_destroy(&values->infix);
    *values = (calc_values_t){0};
}

size_t calc_values_positions(calc_values_t *values, size_t **positions, number_t **numbers)
{
    size_t count = 0;
    for (size_t i = 0; i < values->count; ++i) {
        positions[count] = &values->stack_positions[i];
        if (numbers)
            numbers[count] = &values->stack[i];
        ++count;
    }
    if (values->has_result) {
        positions[count] = &values->result_position;
        if (numbers)
            numbers[count] = &values->result;
        ++count;
    }
    if (values->has_memory) {
        positions[count] = &values->memory_position;
        if (numbers)
            numbers[count] = &values->memory;
        ++count;
    }
    if (values->has_infix) {
        positions[count] = &values->infix_position;
        if (numbers)
            numbers[count] = &values->infix;
        ++count;
    }
    return count;
}

bool calc_values_copy(calc_values_t *copy, const calc_values_t *source)
{
    *copy = (calc_values_t){.count = source->count, .has_result = source->has_result,
                          .has_memory = source->has_memory, .has_infix = source->has_infix,
                          .infix_pending = source->infix_pending};
    size_t *positions[CALC_VALUE_ROOTS], *target_positions[CALC_VALUE_ROOTS];
    number_t *numbers[CALC_VALUE_ROOTS], *target_numbers[CALC_VALUE_ROOTS];
    size_t count = calc_values_positions((calc_values_t *)source, positions, numbers);
    calc_values_positions(copy, target_positions, target_numbers);
    for (size_t i = 0; i < count; ++i) {
        *target_numbers[i] = calc_value_clone(*numbers[i]);
        *target_positions[i] = *positions[i];
        if (!num_is_finite(*target_numbers[i]))
            return false;
    }
    return true;
}

bool calc_values_select(calc_values_t *values, calc_mode_t mode)
{
    if (!values || (unsigned)mode > CALC_RPN)
        return false;
    bool rpn = mode == CALC_RPN;
    bool push = rpn && values->has_result && (values->infix_pending || !values->count);
    if (push && values->count == CALC_STACK_LIMIT)
        return false;
    bool park = !rpn && !values->has_infix && values->has_result;
    number_t source = rpn && !push && values->count ? values->stack[values->count - 1] :
                      values->has_infix ? values->infix : values->result;
    size_t position = rpn && !push && values->count ? values->stack_positions[values->count - 1] :
                      values->has_infix ? values->infix_position : values->result_position;
    bool available = rpn ? push || values->count : values->has_infix || values->has_result;
    number_t result = available ? calc_value_clone(source) : NUM_NAN;
    number_t operand = push ? calc_value_clone(source) : NUM_NAN;
    number_t parked = park ? calc_value_clone(values->result) : NUM_NAN;
    if ((available && !num_is_finite(result)) || (push && !num_is_finite(operand)) ||
        (park && !num_is_finite(parked))) {
        num_destroy(&result);
        num_destroy(&operand);
        num_destroy(&parked);
        return false;
    }
    if (park) {
        values->infix = parked;
        values->infix_position = values->result_position;
        values->has_infix = true;
    }
    if (push) {
        values->stack[values->count] = operand;
        values->stack_positions[values->count++] = position;
    }
    if (values->has_result)
        num_destroy(&values->result);
    values->result = result;
    values->result_position = available ? position : 0;
    values->has_result = available;
    if (rpn)
        values->infix_pending = false;
    return true;
}

size_t calc_all_positions(const calc_t *calculator, size_t **positions)
{
    if (!calculator)
        return 0;
    size_t count = calc_values_positions((calc_values_t *)&calculator->values, positions, NULL);
    for (unsigned i = 0; i < calculator->undo_count; ++i)
        count += calc_values_positions(calculator->undo[i], positions + count, NULL);
    for (unsigned i = 0; i < calculator->redo_count; ++i)
        count += calc_values_positions(calculator->redo[i], positions + count, NULL);
    return count;
}

bool calc_values_refresh(calc_values_t *values, calc_replay_t *replay, unsigned bits)
{
    size_t *positions[CALC_VALUE_ROOTS], roots[CALC_VALUE_ROOTS];
    number_t *numbers[CALC_VALUE_ROOTS], results[CALC_VALUE_ROOTS] = {0};
    size_t count = calc_values_positions(values, positions, numbers), start = calc_replay_count(replay);
    bool ok = true;
    for (size_t i = 0; ok && i < count; ++i) {
        roots[i] = *positions[i] ? *positions[i] : calc_replay_frozen(replay, *numbers[i]);
        ok = roots[i] != 0;
    }
    if (ok && count)
        ok = calc_replay_evaluate(replay, roots, count, results, bits);
    if (!ok) {
        calc_replay_truncate(replay, start);
        return false;
    }
    for (size_t i = 0; i < count; ++i) {
        num_destroy(numbers[i]);
        *numbers[i] = results[i];
        *positions[i] = roots[i];
    }
    return true;
}
