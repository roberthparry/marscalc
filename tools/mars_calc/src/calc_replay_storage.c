/**
 * @file calc_replay_storage.c
 * @brief One bounded RPN session language for calculations entered through either calculator mode.
 *
 * Operand pushes precede operations. Recall instructions push previously stored results; store instructions
 * consume each completed result into a sequential register. Decoding validates stack depth, strictly earlier
 * recalls, operation arities and record bounds without executing mathematics. Numeric source fields retain
 * original digits and constant identities; frozen values use the exact hexadecimal number codec.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define MARS_SHARED_NUMBER_STORAGE_INTERNAL_ACCESS
#include "internal/number_storage_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_replay_data_internal.h"

string_t *calc_replay_encode(const calc_replay_t *replay)
{
    if (!replay)
        return NULL;
    string_t *out = string_sprintf("RPN 1 %zu\n", replay->count);
    bool ok = out != NULL;
    for (size_t i = 1; ok && i <= replay->count; ++i) {
        const calc_replay_instruction_t *instruction = calc_replay_at(replay, i);
        for (unsigned j = 0; ok && j < instruction->count; ++j)
            ok = string_append_format(out, "r %zu\n", instruction->arguments[j]) >= 0;
        if (instruction->kind == CALC_REPLAY_CALL)
            ok = ok && string_append_format(out, "op %u %u %zu\n", instruction->count, instruction->angles,
                                            string_byte_length(instruction->text)) >= 0;
        else {
            static const char push[] = {'n', 'k', 'f'};
            ok = ok && (unsigned)instruction->kind <= CALC_REPLAY_FROZEN &&
                 string_append_format(out, "%c %zu\n", push[instruction->kind],
                                       string_byte_length(instruction->text)) >= 0;
        }
        ok = ok && string_append_string(out, instruction->text) >= 0 &&
             string_append_format(out, "\ns %zu\n", i) >= 0 && string_byte_length(out) <= CALC_REPLAY_BYTES;
    }
    if (!ok) {
        string_free(out);
        out = NULL;
    }
    return out;
}

typedef struct {
    const char *at, *end;
} replay_reader_t;

static bool replay_unsigned(replay_reader_t *reader, size_t maximum, size_t *value, char delimiter)
{
    if (reader->at == reader->end || *reader->at < '0' || *reader->at > '9')
        return false;
    size_t result = 0;
    while (reader->at < reader->end && *reader->at >= '0' && *reader->at <= '9') {
        unsigned digit = (unsigned)(*reader->at++ - '0');
        if (result > maximum / 10 || (result == maximum / 10 && digit > maximum % 10))
            return false;
        result = result * 10 + digit;
    }
    if (reader->at == reader->end || *reader->at++ != delimiter)
        return false;
    *value = result;
    return true;
}

static bool replay_word(replay_reader_t *reader, const char *word)
{
    size_t length = strlen(word);
    if ((size_t)(reader->end - reader->at) < length || memcmp(reader->at, word, length))
        return false;
    reader->at += length;
    return true;
}

static bool replay_source_valid(calc_replay_instruction_t *instruction)
{
    const char *text = string_c_str(instruction->text);
    if (instruction->kind == CALC_REPLAY_CALL) {
        instruction->operation = calc_operation_find(text);
        return instruction->operation && instruction->count &&
               instruction->count >= instruction->operation->info.minimum_arity &&
               instruction->count <= instruction->operation->info.maximum_arity;
    }
    if (instruction->count || !*text)
        return false;
    number_t value = NUM_NAN;
    if (instruction->kind == CALC_REPLAY_CONSTANT) {
        if (!strcmp(text, "catalan") || !strcmp(text, "apery"))
            return true;
        bool known = num_constant_value(text, &value);
        num_destroy(&value);
        return known;
    }
    value = instruction->kind == CALC_REPLAY_FROZEN ? number_storage_decode(instruction->text) :
                                                    num_create_from_text(instruction->text);
    bool ok = num_is_finite(value) || (instruction->kind == CALC_REPLAY_LITERAL && num_is_inf(value));
    num_destroy(&value);
    return ok;
}

calc_replay_t *calc_replay_decode(const string_t *text)
{
    if (!text || string_byte_length(text) > CALC_REPLAY_BYTES)
        return NULL;
    replay_reader_t reader = {string_c_str(text), string_c_str(text) + string_byte_length(text)};
    size_t version, count;
    if (!replay_word(&reader, "RPN ") || !replay_unsigned(&reader, 1, &version, ' ') || version != 1 ||
        !replay_unsigned(&reader, CALC_REPLAY_LIMIT, &count, '\n'))
        return NULL;
    calc_replay_t *replay = calc_replay_new();
    bool ok = replay != NULL;
    for (size_t i = 0; ok && i < count; ++i) {
        calc_replay_instruction_t instruction = {0};
        size_t stack[CALC_STACK_LIMIT], depth = 0, length = 0, stored = 0;
        while (ok && (size_t)(reader.end - reader.at) >= 2 && !memcmp(reader.at, "r ", 2)) {
            reader.at += 2;
            ok = depth < CALC_STACK_LIMIT && replay_unsigned(&reader, i, &stack[depth], '\n') && stack[depth] != 0;
            if (ok)
                ++depth;
        }
        if (ok && (size_t)(reader.end - reader.at) >= 3 && !memcmp(reader.at, "op ", 3)) {
            size_t arity = 0, angles = 0;
            reader.at += 3;
            instruction.kind = CALC_REPLAY_CALL;
            ok = replay_unsigned(&reader, CALC_STACK_LIMIT, &arity, ' ') && arity == depth && arity &&
                 replay_unsigned(&reader, CALC_DEGREES, &angles, ' ');
            instruction.count = (unsigned)depth;
            instruction.angles = (calc_angle_mode_t)angles;
            instruction.arguments = ok ? malloc(depth * sizeof(size_t)) : NULL;
            ok = ok && instruction.arguments;
            if (ok)
                memcpy(instruction.arguments, stack, depth * sizeof(size_t));
        } else if (ok) {
            char push = reader.at < reader.end ? *reader.at : 0;
            instruction.kind = push == 'n' ? CALC_REPLAY_LITERAL : push == 'k' ? CALC_REPLAY_CONSTANT :
                               push == 'f' ? CALC_REPLAY_FROZEN : CALC_REPLAY_CALL;
            ok = !depth && instruction.kind != CALC_REPLAY_CALL &&
                 (size_t)(reader.end - reader.at) >= 2 && reader.at[1] == ' ';
            if (ok)
                reader.at += 2;
        }
        ok = ok && replay_unsigned(&reader, 1048576, &length, '\n') && length <= (size_t)(reader.end - reader.at);
        if (ok && instruction.kind != CALC_REPLAY_FROZEN)
            ok = length <= CALC_INPUT_LIMIT;
        if (ok) {
            instruction.text = string_new();
            ok = instruction.text && string_append_bytes(instruction.text, reader.at, length) == 0 &&
                 !memchr(reader.at, 0, length);
            reader.at += length;
        }
        ok = ok && replay_word(&reader, "\ns ") && replay_unsigned(&reader, i + 1, &stored, '\n') && stored == i + 1;
        ok = ok && replay_source_valid(&instruction) && calc_replay_append(replay, &instruction) != 0;
        calc_replay_instruction_clear(&instruction);
    }
    if (!ok || reader.at != reader.end) {
        calc_replay_free(replay);
        replay = NULL;
    }
    return replay;
}
