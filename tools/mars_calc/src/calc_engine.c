/**
 * @file calc_engine.c
 * @brief Typed calculator values, atomic RPN operations and bounded transaction history.
 *
 * Retains at most 64 operands and sixteen snapshots, with separate owning result and memory values.
 * Parsing and arithmetic complete before state is committed. Snapshots are independent numeric clones;
 * Formatting never reconstructs operands. A paged forward instruction list retains source literals, named
 * constants and resolved operations for precision replay. Approximate work retains thirty-two guard bits;
 * random draws are frozen. AC clears all registers and discards the old list and Undo/Redo snapshots.
 */
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_values_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_history_internal.h"

static bool calc_fail(calc_t *calculator, const char *error)
{
    if (calculator)
        calculator->error = error;
    return false;
}

static bool calc_record_begin(calc_t *calculator)
{
    if (calc_replay_count(calculator->replay) < calculator->compact_after)
        return true;
    size_t *positions[CALC_ALL_ROOTS], roots[CALC_ALL_ROOTS];
    size_t count = calc_all_positions(calculator, positions);
    for (size_t i = 0; i < count; ++i)
        roots[i] = *positions[i];
    if (!calc_replay_compact(&calculator->replay, roots, count))
        return calc_fail(calculator, "Cannot compact the numeric replay list");
    for (size_t i = 0; i < count; ++i)
        *positions[i] = roots[i];
    calculator->compact_after = calc_replay_count(calculator->replay) + 2048;
    return true;
}

static bool calc_record_finish(calc_t *calculator, bool ok, size_t start)
{
    if (!ok)
        calc_replay_truncate(calculator->replay, start);
    return ok;
}

static size_t calc_operand_position(calc_t *calculator, number_t value, size_t position)
{
    return position ? position : calc_replay_frozen(calculator->replay, value);
}

static number_t calc_parse_entry(calc_t *calculator, const char *input, size_t *position)
{
    size_t saved = num_get_default_prec_bits();
    num_set_default_prec_bits(calc_guarded_precision(calculator->precision));
    const char *error = NULL;
    number_t previous = calculator->values.has_result ? calculator->values.result : NUM_NAN;
    number_t result = calc_parse_record(input, previous, &error, calculator->angles, calculator->replay,
                                        calculator->values.result_position, position);
    num_set_default_prec_bits(saved);
    calculator->error = error ? error : "";
    return result;
}

static bool calc_set_result(calc_t *calculator, number_t value, bool stack, size_t remove, size_t position)
{
    number_t result = stack ? calc_value_clone(value) : value;
    bool infix = calculator->mode == CALC_INFIX;
    number_t parked = infix ? calc_value_clone(value) : NUM_NAN;
    bool ok = num_is_finite(result) && (!infix || num_is_finite(parked)) && calc_history_save(calculator);
    if (!ok) {
        if (!num_is_finite(result))
            calc_fail(calculator, "Cannot allocate a numeric result");
        if (stack)
            num_destroy(&result);
        num_destroy(&parked);
        num_destroy(&value);
        return false;
    }
    calc_values_t *values = &calculator->values;
    if (stack) {
        while (remove--)
            num_destroy(&values->stack[--values->count]);
        values->stack_positions[values->count] = position;
        values->stack[values->count++] = value;
    }
    if (values->has_result)
        num_destroy(&values->result);
    values->result = result;
    values->result_position = position;
    values->has_result = true;
    if (infix) {
        if (values->has_infix)
            num_destroy(&values->infix);
        values->infix = parked;
        values->infix_position = position;
        values->has_infix = true;
        values->infix_pending = true;
    }
    return true;
}

/* Construct an isolated calculator without changing global precision or creating storage. */
calc_t *calc_new(void)
{
    calc_t *calculator = calloc(1, sizeof *calculator);
    if (calculator) {
        calculator->replay = calc_replay_new();
        if (!calculator->replay) {
            free(calculator);
            return NULL;
        }
        calculator->compact_after = 2048;
        calculator->precision = 256;
        calculator->error = "";
    }
    return calculator;
}

/* Copy the complete bounded state for a worker transaction or independent session. */
calc_t *calc_clone(const calc_t *calculator)
{
    if (!calculator)
        return NULL;
    calc_t *copy = calc_new();
    if (!copy)
        return NULL;
    copy->precision = calculator->precision;
    copy->mode = calculator->mode;
    copy->angles = calculator->angles;
    calc_replay_free(copy->replay);
    copy->replay = calc_replay_clone(calculator->replay);
    copy->compact_after = calculator->compact_after;
    bool ok = copy->replay && calc_values_copy(&copy->values, &calculator->values);
    ok = ok && calc_history_copy(copy, calculator);
    if (!ok) {
        calc_free(copy);
        return NULL;
    }
    return copy;
}

/* Release every owning value, including evictable undo snapshots. */
void calc_free(calc_t *calculator)
{
    if (!calculator)
        return;
    calc_values_clear(&calculator->values);
    calc_history_clear(calculator);
    calc_replay_free(calculator->replay);
    free(calculator);
}

/* Mode changes preserve both the answer and the complete RPN stack. */
bool calc_set_mode(calc_t *calculator, calc_mode_t mode)
{
    if (!calculator || (mode != CALC_INFIX && mode != CALC_RPN))
        return false;
    if (mode == calculator->mode)
        return true;
    if (mode == CALC_RPN && calculator->values.infix_pending && calculator->values.count == CALC_STACK_LIMIT)
        return calc_fail(calculator, "RPN stack is full (64 operands); cannot transfer the Infix answer");
    if (!calc_values_select(&calculator->values, mode))
        return calc_fail(calculator, "Cannot preserve values while switching entry modes");
    calculator->mode = mode;
    return true;
}

/* Read the selected convention. */
calc_mode_t calc_mode(const calc_t *calculator)
{
    return calculator ? calculator->mode : CALC_INFIX;
}

/* Angular conventions affect future function calls, without changing existing values. */
bool calc_set_angle_mode(calc_t *calculator, calc_angle_mode_t mode)
{
    if (!calculator || (unsigned)mode > CALC_DEGREES)
        return false;
    calculator->angles = mode;
    return true;
}

/* Borrow the calculator's angular convention. */
calc_angle_mode_t calc_angle_mode(const calc_t *calculator)
{
    return calculator ? calculator->angles : CALC_RADIANS;
}

/* Keep selection validation and the internal precision margin shared by parsing, operations and widgets. */
unsigned calc_guarded_precision(unsigned bits)
{
    return bits >= 53 && bits <= 262144 ? bits + CALC_GUARD_BITS : 0;
}

/* A session replay repeats earlier accepted calculations; allow their work as well as a new transaction. */
uint64_t calc_work_limit(const calc_t *calculator, bool replay)
{
    uint64_t steps = replay && calculator ? calc_replay_count(calculator->replay) : 0;
    return (steps + 1) * CALC_OPERATION_WORK_LIMIT;
}

/* Recompute every live value from its sources before atomically publishing a new precision selection. */
bool calc_set_precision(calc_t *calculator, unsigned bits)
{
    unsigned working = calc_guarded_precision(bits);
    if (!calculator || !working)
        return false;
    if (bits == calculator->precision)
        return true;
    if (!calc_record_begin(calculator))
        return false;
    calc_values_t refreshed = {0};
    size_t start = calc_replay_count(calculator->replay);
    bool ok = calc_values_copy(&refreshed, &calculator->values) &&
              calc_values_refresh(&refreshed, calculator->replay, working);
    bool populated = refreshed.count || refreshed.has_result || refreshed.has_memory || refreshed.has_infix;
    if (ok && populated)
        ok = calc_history_save(calculator);
    if (!ok) {
        calc_values_clear(&refreshed);
        calc_replay_truncate(calculator->replay, start);
        return calc_fail(calculator, "Cannot replay the calculation at this precision");
    }
    calc_values_clear(&calculator->values);
    calculator->values = refreshed;
    calculator->precision = bits;
    return true;
}

/* Read the user's precision selection, excluding the internal guard margin. */
unsigned calc_precision(const calc_t *calculator)
{
    return calculator ? calculator->precision : 0;
}

/* Evaluate and commit an answer, or push one owning RPN operand. */
bool calc_enter(calc_t *calculator, const char *input)
{
    if (!calculator || !input)
        return false;
    if (calculator->mode == CALC_RPN && !*input)
        return calc_action(calculator, "dup");
    if (calculator->mode == CALC_RPN && calculator->values.count == CALC_STACK_LIMIT)
        return calc_fail(calculator, "Stack is full (64 operands)");
    if (!calc_record_begin(calculator))
        return false;
    size_t start = calc_replay_count(calculator->replay), position = 0;
    number_t value = calc_parse_entry(calculator, input, &position);
    if (!num_is_finite(value)) {
        num_destroy(&value);
        return false;
    }
    return calc_record_finish(calculator,
        calc_set_result(calculator, value, calculator->mode == CALC_RPN, 0, position), start);
}

static bool calc_push_values(calc_t *calculator, number_t value, number_t entry, bool entered,
                              size_t position, size_t entry_position)
{
    if (!entered)
        return calc_set_result(calculator, value, true, 0, position);
    number_t result = calc_value_clone(value);
    if (!num_is_finite(result) || !calc_history_save(calculator)) {
        if (!num_is_finite(result))
            calc_fail(calculator, "Cannot allocate a numeric result");
        num_destroy(&result);
        num_destroy(&value);
        num_destroy(&entry);
        return false;
    }
    calculator->values.stack_positions[calculator->values.count] = entry_position;
    calculator->values.stack[calculator->values.count++] = entry;
    calculator->values.stack_positions[calculator->values.count] = position;
    calculator->values.stack[calculator->values.count++] = value;
    if (calculator->values.has_result)
        num_destroy(&calculator->values.result);
    calculator->values.result = result;
    calculator->values.result_position = position;
    calculator->values.has_result = true;
    return true;
}

/* Commit a constant or expression above pending input without converting either value through display text. */
bool calc_push(calc_t *calculator, const char *input, const char *pending)
{
    if (!calculator || calculator->mode != CALC_RPN || !input || !*input || !pending)
        return calc_fail(calculator, "Pushing values requires RPN mode and a non-empty input");
    bool entered = *pending != 0;
    if (calculator->values.count + entered + 1 > CALC_STACK_LIMIT)
        return calc_fail(calculator, "Stack is full (64 operands)");
    if (!calc_record_begin(calculator))
        return false;
    size_t start = calc_replay_count(calculator->replay), entry_position = 0, position = 0;
    number_t entry = entered ? calc_parse_entry(calculator, pending, &entry_position) : NUM_NAN;
    if (entered && !num_is_finite(entry)) {
        num_destroy(&entry);
        return false;
    }
    number_t value = calc_parse_entry(calculator, input, &position);
    if (!num_is_finite(value)) {
        num_destroy(&value);
        num_destroy(&entry);
        calc_replay_truncate(calculator->replay, start);
        return false;
    }
    return calc_record_finish(calculator,
        calc_push_values(calculator, value, entry, entered, position, entry_position), start);
}

/* Operate on the owning native answer directly; Infix continuation never reparses its displayed representation. */
bool calc_apply_answer(calc_t *calculator, const char *operation, unsigned argument_count)
{
    if (!calculator || calculator->mode != CALC_INFIX)
        return calc_fail(calculator, "Answer operations require Infix mode");
    const calc_operation_t *descriptor = calc_operation_find(operation);
    if (!descriptor || argument_count > 1 || argument_count < descriptor->info.minimum_arity ||
        argument_count > descriptor->info.maximum_arity)
        return calc_fail(calculator, "Unknown function or wrong answer argument count");
    if (argument_count && !calculator->values.has_result)
        return calc_fail(calculator, "There is no answer to operate on");
    if (!calc_record_begin(calculator))
        return false;
    size_t start = calc_replay_count(calculator->replay);
    size_t argument = argument_count ? calc_operand_position(calculator, calculator->values.result,
                                                             calculator->values.result_position) : 0;
    size_t saved = num_get_default_prec_bits();
    num_set_default_prec_bits(calc_guarded_precision(calculator->precision));
    number_t value = calc_operation_run(descriptor, &calculator->values.result, argument_count, calculator->angles);
    size_t position = num_is_finite(value) ? calc_replay_call(calculator->replay, descriptor, &argument,
                                                             argument_count, calculator->angles, value) : 0;
    num_set_default_prec_bits(saved);
    if (!num_is_finite(value) || !position) {
        num_destroy(&value);
        calc_replay_truncate(calculator->replay, start);
        return calc_fail(calculator, "Operation has no finite result, exceeds its work limit or was cancelled");
    }
    return calc_record_finish(calculator, calc_set_result(calculator, value, false, 0, position), start);
}

/* Apply y operation x, admitting a pending operand only when the entire operation succeeds. */
bool calc_apply(calc_t *calculator, const char *operation, const char *pending)
{
    const calc_operation_t *descriptor = calc_operation_find(operation);
    if (!descriptor)
        return calc_fail(calculator, "Unknown numeric operation");
    if (descriptor->info.minimum_arity != descriptor->info.maximum_arity)
        return calc_fail(calculator, "Select an explicit argument count for this function");
    return calc_apply_n(calculator, operation, descriptor->info.minimum_arity, pending);
}

/* Apply fixed or explicitly counted variable-argument functions without partial stack commits. */
bool calc_apply_n(calc_t *calculator, const char *operation, unsigned argument_count, const char *pending)
{
    if (!calculator || calculator->mode != CALC_RPN || !pending)
        return calc_fail(calculator, "Numeric stack operations require RPN mode");
    const calc_operation_t *descriptor = calc_operation_find(operation);
    size_t count = calculator->values.count, entered = *pending ? 1 : 0;
    if (!descriptor)
        return calc_fail(calculator, "Unknown numeric operation");
    if (argument_count < descriptor->info.minimum_arity || argument_count > descriptor->info.maximum_arity)
        return calc_fail(calculator, "Wrong function argument count");
    if (count + entered < argument_count)
        return calc_fail(calculator, "Not enough operands");
    if (count + entered - argument_count + 1 > CALC_STACK_LIMIT)
        return calc_fail(calculator, "Stack is full (64 operands)");
    if (!calc_record_begin(calculator))
        return false;
    size_t start = calc_replay_count(calculator->replay), entry_position = 0;
    number_t entry = entered ? calc_parse_entry(calculator, pending, &entry_position) : NUM_NAN;
    if (entered && !num_is_finite(entry))
        return false;
    number_t arguments[CALC_STACK_LIMIT];
    size_t positions[CALC_STACK_LIMIT];
    for (unsigned i = 0; i < argument_count; ++i) {
        size_t index = count + entered - argument_count + i;
        arguments[i] = index == count ? entry : calculator->values.stack[index];
        positions[i] = index == count ? entry_position : calc_operand_position(calculator, arguments[i],
                                                                                calculator->values.stack_positions[index]);
    }
    size_t saved = num_get_default_prec_bits();
    num_set_default_prec_bits(calc_guarded_precision(calculator->precision));
    number_t value = calc_operation_run(descriptor, arguments, argument_count, calculator->angles);
    size_t position = num_is_finite(value) ? calc_replay_call(calculator->replay, descriptor, positions,
                                                             argument_count, calculator->angles, value) : 0;
    num_set_default_prec_bits(saved);
    if (!num_is_finite(value) || !position) {
        num_destroy(&value);
        num_destroy(&entry);
        calc_replay_truncate(calculator->replay, start);
        return calc_fail(calculator, "Operation has no finite result, exceeds its work limit or was cancelled");
    }
    /* A nullary operation keeps a pending operand beneath the newly generated result. */
    if (entered && !argument_count)
        return calc_record_finish(calculator,
            calc_push_values(calculator, value, entry, true, position, entry_position), start);
    num_destroy(&entry);
    return calc_record_finish(calculator,
        calc_set_result(calculator, value, true, argument_count - entered, position), start);
}

static bool calc_swap(calc_t *calculator)
{
    if (calculator->values.count < 2)
        return calc_fail(calculator, "Swap needs two operands");
    number_t result = calc_value_clone(calculator->values.stack[calculator->values.count - 2]);
    if (!num_is_finite(result))
        return calc_fail(calculator, "Cannot allocate a numeric result");
    if (!calc_history_save(calculator)) {
        num_destroy(&result);
        return false;
    }
    size_t top = calculator->values.count - 1;
    number_t value = calculator->values.stack[top];
    calculator->values.stack[top] = calculator->values.stack[top - 1];
    calculator->values.stack[top - 1] = value;
    size_t position = calculator->values.stack_positions[top];
    calculator->values.stack_positions[top] = calculator->values.stack_positions[top - 1];
    calculator->values.stack_positions[top - 1] = position;
    if (calculator->values.has_result)
        num_destroy(&calculator->values.result);
    calculator->values.result = result;
    calculator->values.result_position = calculator->values.stack_positions[top];
    calculator->values.has_result = true;
    return true;
}

static bool calc_duplicate(calc_t *calculator)
{
    if (!calculator->values.count)
        return calc_fail(calculator, "Stack is empty");
    if (calculator->values.count == CALC_STACK_LIMIT)
        return calc_fail(calculator, "Stack is full (64 operands)");
    return calc_set_result(calculator, calc_value_clone(calculator->values.stack[calculator->values.count - 1]), true, 0,
                           calculator->values.stack_positions[calculator->values.count - 1]);
}

static bool calc_roll(calc_t *calculator, bool up)
{
    if (calculator->mode != CALC_RPN)
        return calc_fail(calculator, "Roll requires RPN mode");
    size_t count = calculator->values.count;
    if (!count)
        return calc_fail(calculator, "Stack is empty");
    if (count == 1) {
        calculator->error = "";
        return true;
    }
    number_t result = calc_value_clone(calculator->values.stack[up ? 0 : count - 2]);
    if (!num_is_finite(result))
        return calc_fail(calculator, "Cannot allocate a numeric result");
    if (!calc_history_save(calculator)) {
        num_destroy(&result);
        return false;
    }
    number_t edge = calculator->values.stack[up ? 0 : count - 1];
    size_t edge_position = calculator->values.stack_positions[up ? 0 : count - 1];
    if (up) {
        memmove(calculator->values.stack, calculator->values.stack + 1, (count - 1) * sizeof edge);
        calculator->values.stack[count - 1] = edge;
        memmove(calculator->values.stack_positions, calculator->values.stack_positions + 1,
                (count - 1) * sizeof(size_t));
        calculator->values.stack_positions[count - 1] = edge_position;
    } else {
        memmove(calculator->values.stack + 1, calculator->values.stack, (count - 1) * sizeof edge);
        calculator->values.stack[0] = edge;
        memmove(calculator->values.stack_positions + 1, calculator->values.stack_positions,
                (count - 1) * sizeof(size_t));
        calculator->values.stack_positions[0] = edge_position;
    }
    if (calculator->values.has_result)
        num_destroy(&calculator->values.result);
    calculator->values.result = result;
    calculator->values.result_position = calculator->values.stack_positions[count - 1];
    calculator->values.has_result = true;
    return true;
}

static bool calc_roll_up(calc_t *calculator)
{
    return calc_roll(calculator, true);
}

static bool calc_roll_down(calc_t *calculator)
{
    return calc_roll(calculator, false);
}

static bool calc_drop(calc_t *calculator)
{
    if (!calculator->values.count)
        return calc_fail(calculator, "Stack is empty");
    bool retained = calculator->values.count > 1;
    number_t result = retained ? calc_value_clone(calculator->values.stack[calculator->values.count - 2]) : NUM_NAN;
    if (retained && !num_is_finite(result))
        return calc_fail(calculator, "Cannot allocate a numeric result");
    if (!calc_history_save(calculator)) {
        num_destroy(&result);
        return false;
    }
    num_destroy(&calculator->values.stack[--calculator->values.count]);
    if (calculator->values.has_result)
        num_destroy(&calculator->values.result);
    calculator->values.has_result = calculator->values.count != 0;
    calculator->values.result_position = retained ? calculator->values.stack_positions[calculator->values.count - 1] : 0;
    if (calculator->values.has_result)
        calculator->values.result = result;
    return true;
}

static bool calc_clear(calc_t *calculator)
{
    calc_replay_t *fresh = calc_replay_new();
    if (!fresh)
        return calc_fail(calculator, "Cannot start a new calculation");
    calc_values_clear(&calculator->values);
    calc_history_clear(calculator);
    calc_replay_free(calculator->replay);
    calculator->replay = fresh;
    calculator->compact_after = 2048;
    calculator->error = "";
    return true;
}

static bool calc_memory_store(calc_t *calculator)
{
    if (!calculator->values.has_result)
        return calc_fail(calculator, "There is no result to store");
    number_t memory = calc_value_clone(calculator->values.result);
    if (!num_is_finite(memory) || !calc_history_save(calculator)) {
        num_destroy(&memory);
        return false;
    }
    if (calculator->values.has_memory)
        num_destroy(&calculator->values.memory);
    calculator->values.memory = memory;
    calculator->values.memory_position = calculator->values.result_position;
    calculator->values.has_memory = true;
    return true;
}

static bool calc_memory_recall(calc_t *calculator)
{
    if (!calculator->values.has_memory)
        return calc_fail(calculator, "Memory is empty");
    if (calculator->mode == CALC_RPN && calculator->values.count == CALC_STACK_LIMIT)
        return calc_fail(calculator, "Stack is full (64 operands)");
    return calc_set_result(calculator, calc_value_clone(calculator->values.memory), calculator->mode == CALC_RPN, 0,
                           calculator->values.memory_position);
}

static bool calc_undo(calc_t *calculator)
{
    return calc_history_step(calculator, false);
}

static bool calc_redo(calc_t *calculator)
{
    return calc_history_step(calculator, true);
}

/* Dispatch bounded state actions through a fully occupied perfect hash. */
bool calc_action(calc_t *calculator, const char *action)
{
    if (!calculator || !action)
        return false;
    static const struct {
        const char *name;
        bool (*run)(calc_t *);
        bool rpn;
    } actions[] = {
        [0] = {"undo",      calc_undo,          false},
        [1] = {"mr",        calc_memory_recall, false},
        [2] = {"drop",      calc_drop,          true },
        [3] = {"ms",        calc_memory_store,  false},
        [4] = {"dup",       calc_duplicate,     true },
        [5] = {"roll_down", calc_roll_down,     true },
        [6] = {"roll_up",   calc_roll_up,       true },
        [7] = {"swap",      calc_swap,          true },
        [8] = {"clear",     calc_clear,         false},
        [9] = {"redo",      calc_redo,          false}
    };
    uint32_t hash = UINT32_C(2166136261) ^ 1527;
    for (const unsigned char *p = (const unsigned char *)action; *p; ++p)
        hash = (hash ^ *p) * UINT32_C(16777619);
    hash ^= hash >> 1;
    unsigned slot = hash % (sizeof actions / sizeof *actions);
    if (strcmp(action, actions[slot].name))
        return calc_fail(calculator, "Unknown calculator action");
    if (actions[slot].rpn && calculator->mode != CALC_RPN)
        return calc_fail(calculator, "Stack operations require RPN mode");
    if (strcmp(action, "clear") && !calc_record_begin(calculator))
        return false;
    return actions[slot].run(calculator);
}

/* Inspect retained depth. */
size_t calc_depth(const calc_t *calculator)
{
    return calculator ? calculator->values.count : 0;
}

/* Return an owning stack copy without a display-string conversion. */
number_t calc_stack_value(const calc_t *calculator, size_t index)
{
    return calculator && index < calculator->values.count ? calc_value_clone(calculator->values.stack[index]) : NUM_NAN;
}

/* Return an owning copy of the last answer. */
number_t calc_result(const calc_t *calculator)
{
    return calculator && calculator->values.has_result ? calc_value_clone(calculator->values.result) : NUM_NAN;
}

/* Borrow a value only for module-owned formatting; callers must never destroy the shallow handle. */
number_t calc_borrow_result(const calc_t *calculator)
{
    return calculator && calculator->values.has_result ? calculator->values.result : NUM_NAN;
}

/* Diagnostics are static borrowed messages and require no allocation on failure. */
const char *calc_error(const calc_t *calculator)
{
    return calculator ? calculator->error : "Calculator allocation failed";
}
