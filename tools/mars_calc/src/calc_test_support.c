/**
 * @file calc_test_support.c
 * @brief Test-only implementation of opaque controller inspection and legacy/replay fixture setup.
 *
 * This calculator-owned translation unit is linked only into the headless tests. It converts private state
 * into narrow borrowed views, so test sources never include or reproduce controller and instruction layouts.
 * Assertions and reference calculations remain in their test files.
 */
#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_test_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_replay_data_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_values_internal.h"

/* Borrow only the register fields used by the headless state fixtures. */
calc_test_state_t calc_test_state(const calc_t *calculator)
{
    if (!calculator)
        return (calc_test_state_t){0};
    const calc_values_t *values = &calculator->values;
    return (calc_test_state_t){.stack = values->stack, .result = values->result, .memory = values->memory,
                              .infix = values->infix, .result_position = values->result_position,
                              .undo_count = calculator->undo_count, .redo_count = calculator->redo_count,
                              .has_result = values->has_result,
                              .has_memory = values->has_memory, .has_infix = values->has_infix,
                              .infix_pending = values->infix_pending};
}

/* Report the owning controller's bounded Undo capacity. */
unsigned calc_test_undo_limit(void)
{
    return CALC_UNDO_LIMIT;
}

/* Keep the replay cursor opaque to callers of the test interface. */
const calc_replay_t *calc_test_replay(const calc_t *calculator)
{
    return calculator ? calculator->replay : NULL;
}

/* Transfer a decoded copy only after any requested refresh has succeeded. */
bool calc_test_replace_replay(calc_t *calculator, calc_replay_t *replay, bool refresh)
{
    if (!calculator || !replay || replay == calculator->replay ||
        calc_replay_count(replay) != calc_replay_count(calculator->replay))
        return false;
    if (refresh && !calc_values_refresh(&calculator->values, replay, calc_guarded_precision(calculator->precision)))
        return false;
    calc_replay_free(calculator->replay);
    calculator->replay = replay;
    return true;
}

/* Expose source properties without publishing the private instruction structure. */
calc_test_instruction_t calc_test_result_instruction(const calc_t *calculator)
{
    const calc_replay_instruction_t *instruction = calculator ?
        calc_replay_at(calculator->replay, calculator->values.result_position) : NULL;
    if (!instruction)
        return (calc_test_instruction_t){0};
    return (calc_test_instruction_t){.text = instruction->text, .literal = instruction->kind == CALC_REPLAY_LITERAL,
                                    .frozen = instruction->kind == CALC_REPLAY_FROZEN};
}

/* Reproduce cached-only legacy data while preserving exact fractions of any supported size. */
bool calc_test_seed_legacy(calc_t *calculator, number_t value)
{
    if (!calculator || calculator->mode != CALC_RPN || calculator->values.count || calculator->values.has_result ||
        calculator->values.has_memory || calculator->values.has_infix || calculator->undo_count ||
        calc_replay_count(calculator->replay) || !num_is_finite(value))
        return false;
    number_t operand = calc_value_clone(value), answer = calc_value_clone(value);
    if (!num_is_finite(operand) || !num_is_finite(answer)) {
        num_destroy(&operand);
        num_destroy(&answer);
        return false;
    }
    calculator->values.stack[0] = operand;
    calculator->values.result = answer;
    calculator->values.count = 1;
    calculator->values.has_result = true;
    return true;
}
