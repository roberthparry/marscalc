/**
 * @file calc_values.c
 * @brief Lossless calculator cache ownership, bounded Undo roots and atomic precision replay.
 *
 * Cached numbers and forward-list positions travel together through snapshots. Exact fractional components
 * are copied through the native storage codec when ordinary cloning could apply a smaller rational budget.
 * Replay evaluates all live values before replacing any cache; cancellation retains the old state.
 */
#define MARS_SHARED_NUMBER_STORAGE_INTERNAL_ACCESS
#include "internal/number_storage_internal.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "internal/number_format_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_values_internal.h"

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
