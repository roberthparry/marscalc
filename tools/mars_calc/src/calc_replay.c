/**
 * @file calc_replay.c
 * @brief Paged linear numeric replay lists with direct result positions and bounded worker snapshots.
 *
 * Both entry modes retain original literals, constant identities and resolved calls. Frozen numeric leaves
 * preserve random draws and legacy sessions. Replay marks the required positions, then executes them in order
 * once; it does not recursively walk expressions or reconstruct arithmetic from displayed decimal strings.
 */
#include <stdlib.h>
#include <string.h>

#include "computation-t.h"
#define MARS_SHARED_NUMBER_STORAGE_INTERNAL_ACCESS
#include "internal/number_storage_internal.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "internal/number_format_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_constants_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_replay_data_internal.h"

static size_t instruction_bytes(const calc_replay_instruction_t *instruction)
{
    return sizeof *instruction + instruction->count * sizeof(size_t) + string_byte_length(instruction->text);
}

void calc_replay_instruction_clear(calc_replay_instruction_t *instruction)
{
    string_free(instruction->text);
    free(instruction->arguments);
    *instruction = (calc_replay_instruction_t){0};
}

static void page_release(calc_replay_page_t *page)
{
    if (!page || atomic_fetch_sub(&page->references, 1) != 1)
        return;
    for (size_t i = 0; i < page->count; ++i)
        calc_replay_instruction_clear(&page->instructions[i]);
    free(page);
}

static bool instruction_copy(calc_replay_instruction_t *copy, const calc_replay_instruction_t *source)
{
    *copy = *source;
    copy->text = string_clone(source->text);
    copy->arguments = source->count ? malloc(source->count * sizeof(size_t)) : NULL;
    if (copy->arguments)
        memcpy(copy->arguments, source->arguments, source->count * sizeof(size_t));
    if (copy->text && (!source->count || copy->arguments))
        return true;
    calc_replay_instruction_clear(copy);
    return false;
}

calc_replay_t *calc_replay_new(void)
{
    return calloc(1, sizeof(calc_replay_t));
}

calc_replay_t *calc_replay_clone(const calc_replay_t *source)
{
    if (!source)
        return NULL;
    calc_replay_t *copy = malloc(sizeof *copy);
    if (copy) {
        *copy = *source;
        for (size_t i = 0; i < (source->count + CALC_REPLAY_PAGE - 1) / CALC_REPLAY_PAGE; ++i)
            atomic_fetch_add(&copy->pages[i]->references, 1);
    }
    return copy;
}

void calc_replay_free(calc_replay_t *replay)
{
    if (!replay)
        return;
    for (size_t i = 0; i < (replay->count + CALC_REPLAY_PAGE - 1) / CALC_REPLAY_PAGE; ++i)
        page_release(replay->pages[i]);
    free(replay);
}

size_t calc_replay_count(const calc_replay_t *replay)
{
    return replay ? replay->count : 0;
}

const calc_replay_instruction_t *calc_replay_at(const calc_replay_t *replay, size_t position)
{
    if (!replay || !position || position > replay->count)
        return NULL;
    --position;
    return &replay->pages[position / CALC_REPLAY_PAGE]->instructions[position % CALC_REPLAY_PAGE];
}

void calc_replay_truncate(calc_replay_t *replay, size_t count)
{
    if (!replay || count >= replay->count)
        return;
    for (size_t i = count + 1; i <= replay->count; ++i)
        replay->bytes -= instruction_bytes(calc_replay_at(replay, i));
    size_t keep = (count + CALC_REPLAY_PAGE - 1) / CALC_REPLAY_PAGE;
    size_t pages = (replay->count + CALC_REPLAY_PAGE - 1) / CALC_REPLAY_PAGE;
    for (size_t i = keep; i < pages; ++i) {
        page_release(replay->pages[i]);
        replay->pages[i] = NULL;
    }
    if (keep) {
        calc_replay_page_t *page = replay->pages[keep - 1];
        size_t used = (count - 1) % CALC_REPLAY_PAGE + 1;
        if (atomic_load(&page->references) == 1)
            while (page->count > used)
                calc_replay_instruction_clear(&page->instructions[--page->count]);
    }
    replay->count = count;
}

size_t calc_replay_append(calc_replay_t *replay, calc_replay_instruction_t *instruction)
{
    if (!replay || !instruction || !instruction->text || instruction->count > CALC_STACK_LIMIT ||
        replay->count >= CALC_REPLAY_LIMIT || instruction_bytes(instruction) > CALC_REPLAY_BYTES - replay->bytes)
        return 0;
    size_t start = replay->count + 1;
    for (unsigned i = 0; i < instruction->count; ++i) {
        const calc_replay_instruction_t *operand = calc_replay_at(replay, instruction->arguments[i]);
        if (!operand)
            return 0;
        if (operand->start < start)
            start = operand->start;
    }
    size_t index = replay->count / CALC_REPLAY_PAGE, offset = replay->count % CALC_REPLAY_PAGE;
    calc_replay_page_t *page = replay->pages[index];
    if (!page || atomic_load(&page->references) > 1) {
        calc_replay_page_t *copy = calloc(1, sizeof *copy);
        if (!copy)
            return 0;
        atomic_init(&copy->references, 1);
        for (size_t i = 0; i < offset; ++i) {
            if (!instruction_copy(&copy->instructions[i], &page->instructions[i])) {
                page_release(copy);
                return 0;
            }
            ++copy->count;
        }
        page_release(page);
        replay->pages[index] = page = copy;
    }
    while (page->count > offset)
        calc_replay_instruction_clear(&page->instructions[--page->count]);
    instruction->start = start;
    page->instructions[page->count++] = *instruction;
    replay->bytes += instruction_bytes(instruction);
    *instruction = (calc_replay_instruction_t){0};
    return ++replay->count;
}

size_t calc_replay_source(calc_replay_t *replay, const char *text, bool constant)
{
    if (!text || !*text || strnlen(text, CALC_INPUT_LIMIT + 1) > CALC_INPUT_LIMIT)
        return 0;
    calc_replay_instruction_t instruction = {.text = string_new_with(text),
        .kind = constant ? CALC_REPLAY_CONSTANT : CALC_REPLAY_LITERAL};
    size_t result = calc_replay_append(replay, &instruction);
    calc_replay_instruction_clear(&instruction);
    return result;
}

size_t calc_replay_frozen(calc_replay_t *replay, number_t value)
{
    calc_replay_instruction_t instruction = {.text = number_storage_encode(value), .kind = CALC_REPLAY_FROZEN};
    size_t result = calc_replay_append(replay, &instruction);
    calc_replay_instruction_clear(&instruction);
    return result;
}

size_t calc_replay_call(calc_replay_t *replay, const calc_operation_t *operation, const size_t *arguments,
                        unsigned count, calc_angle_mode_t angles, number_t value)
{
    if (!operation || count < operation->info.minimum_arity || count > operation->info.maximum_arity ||
        count > CALC_STACK_LIMIT || (unsigned)angles > CALC_DEGREES || (count && !arguments))
        return 0;
    if (!count)
        return calc_replay_frozen(replay, value);
    calc_replay_instruction_t instruction = {.text = string_new_with(operation->info.name),
        .arguments = malloc(count * sizeof(size_t)), .operation = operation, .count = count,
        .angles = angles, .kind = CALC_REPLAY_CALL};
    if (instruction.arguments)
        memcpy(instruction.arguments, arguments, count * sizeof(size_t));
    size_t result = instruction.arguments ? calc_replay_append(replay, &instruction) : 0;
    calc_replay_instruction_clear(&instruction);
    return result;
}

static bool mark_required(const calc_replay_t *replay, const size_t *roots, size_t count, bool *needed, size_t *uses)
{
    for (size_t i = 0; i < count; ++i) {
        if (roots[i] > replay->count)
            return false;
        if (roots[i]) {
            needed[roots[i] - 1] = true;
            if (uses)
                ++uses[roots[i] - 1];
        }
    }
    for (size_t position = replay->count; position; --position) {
        if (!needed[position - 1])
            continue;
        const calc_replay_instruction_t *instruction = calc_replay_at(replay, position);
        for (unsigned i = 0; i < instruction->count; ++i) {
            size_t operand = instruction->arguments[i];
            if (!operand || operand >= position)
                return false;
            needed[operand - 1] = true;
            if (uses)
                ++uses[operand - 1];
        }
    }
    return true;
}

static number_t replay_instruction(const calc_replay_instruction_t *instruction,
                                   const number_t *results, unsigned bits)
{
    if (instruction->kind == CALC_REPLAY_LITERAL)
        return calc_value_bound(num_create_from_text(instruction->text), bits);
    if (instruction->kind == CALC_REPLAY_CONSTANT) {
        number_t value = NUM_NAN;
        calc_constant_value(string_c_str(instruction->text), bits, &value);
        return value;
    }
    if (instruction->kind == CALC_REPLAY_FROZEN) {
        number_t value = calc_value_bound(number_storage_decode(instruction->text), bits), real, imaginary;
        bool exact = numi_format_borrow_parts(value, &real, &imaginary) && num_is_exact(real) && num_is_exact(imaginary);
        unsigned retained = calc_value_precision(value, bits);
        if (!exact && num_get_prec_bits(value) > retained && num_set_prec_bits(&value, retained) != 0)
            num_destroy(&value);
        return value;
    }
    number_t arguments[CALC_STACK_LIMIT];
    for (unsigned i = 0; i < instruction->count; ++i)
        arguments[i] = results[instruction->arguments[i] - 1];
    return calc_operation_run(instruction->operation, arguments, instruction->count, instruction->angles);
}

bool calc_replay_evaluate(const calc_replay_t *replay, const size_t *roots, size_t count, number_t *values, unsigned bits)
{
    if (!replay || !roots || !values || bits < 53 || bits > CALC_MAX_WORKING_PRECISION)
        return false;
    size_t capacity = replay->count ? replay->count : 1;
    bool *needed = calloc(capacity, sizeof *needed);
    size_t *uses = calloc(capacity, sizeof *uses);
    number_t *results = calloc(capacity, sizeof *results);
    bool ok = needed && uses && results && mark_required(replay, roots, count, needed, uses);
    for (size_t i = 0; ok && i < count; ++i)
        ok = roots[i] != 0;
    size_t saved = num_get_default_prec_bits();
    num_set_default_prec_bits(bits);
    computation_t *control = computation_current();
    for (size_t i = 0; ok && i < replay->count; ++i) {
        if (!needed[i])
            continue;
        ok = !control || computation_checkpoint(control, 1);
        const calc_replay_instruction_t *instruction = calc_replay_at(replay, i + 1);
        results[i] = ok ? replay_instruction(instruction, results, bits) : NUM_NAN;
        /* Limit parameters may be infinite even when the completed calculation has a finite answer. */
        for (unsigned j = 0; j < instruction->count; ++j)
            if (!--uses[instruction->arguments[j] - 1])
                num_destroy(&results[instruction->arguments[j] - 1]);
    }
    for (size_t i = 0; ok && i < count; ++i) {
        values[i] = calc_value_clone(results[roots[i] - 1]);
        ok = num_is_finite(values[i]);
    }
    for (size_t i = 0; results && i < capacity; ++i)
        num_destroy(&results[i]);
    if (!ok)
        for (size_t i = 0; i < count; ++i)
            num_destroy(&values[i]);
    num_set_default_prec_bits(saved);
    free(results);
    free(uses);
    free(needed);
    return ok;
}

bool calc_replay_compact(calc_replay_t **replay, size_t *roots, size_t count)
{
    if (!replay || !*replay || (count && !roots))
        return false;
    size_t capacity = (*replay)->count ? (*replay)->count : 1;
    bool *needed = calloc(capacity, sizeof *needed);
    size_t *mapping = calloc(capacity, sizeof *mapping);
    calc_replay_t *copy = calc_replay_new();
    bool ok = needed && mapping && copy && mark_required(*replay, roots, count, needed, NULL);
    for (size_t i = 0; ok && i < (*replay)->count; ++i) {
        if (!needed[i])
            continue;
        calc_replay_instruction_t instruction = {0};
        ok = instruction_copy(&instruction, calc_replay_at(*replay, i + 1));
        for (unsigned j = 0; ok && j < instruction.count; ++j)
            instruction.arguments[j] = mapping[instruction.arguments[j] - 1];
        mapping[i] = ok ? calc_replay_append(copy, &instruction) : 0;
        ok = ok && mapping[i];
        calc_replay_instruction_clear(&instruction);
    }
    if (ok) {
        for (size_t i = 0; i < count; ++i)
            if (roots[i])
                roots[i] = mapping[roots[i] - 1];
        calc_replay_free(*replay);
        *replay = copy;
    } else
        calc_replay_free(copy);
    free(mapping);
    free(needed);
    return ok;
}
