/**
 * @file generate_calc_functions.c
 * @brief Regenerate the calculator's typed numerical catalogue and fully occupied perfect-hash index.
 *
 * Reads tools/mars_calc/data/functions.txt and keypad.txt through the native file API. The catalogue keeps
 * alphabetical discovery order separately from hash placement. Keypad descriptors and alias membership bits
 * share this hash index, avoiding runtime sets, duplicate hashing and separately maintained exclusion lists.
 * Run make -j1 regenerate-calculator-functions after editing the catalogue; builds use the maintained output.
 */
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "file-t.h"
#include "string-t.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_keypad_internal.h"

enum { function_limit = 512, bucket_count = 32, displacement_limit = 32767 };

typedef struct {
    char name[48], family[64], callback[64], signature[160], description[384];
    unsigned minimum, maximum, dispatch, angle;
} function_t;

typedef struct {
    unsigned index, count, keys[function_limit];
} bucket_t;

static uint32_t function_hash(const char *name, uint32_t seed)
{
    uint32_t hash = UINT32_C(2166136261) ^ seed;
    for (const unsigned char *p = (const unsigned char *)name; *p; ++p)
        hash = (hash ^ *p) * UINT32_C(16777619);
    return hash ^ (hash >> 16u);
}

static int bucket_order(const void *a, const void *b)
{
    const bucket_t *first = a, *second = b;
    if (first->count != second->count)
        return first->count > second->count ? -1 : 1;
    return first->index < second->index ? -1 : first->index != second->index;
}


static int function_order(const void *a, const void *b)
{
    return strcmp(((const function_t *)a)->name, ((const function_t *)b)->name);
}

static size_t canonical_index(const function_t *functions, size_t index)
{
    size_t canonical = 0;
    while (canonical < index && (functions[canonical].dispatch != functions[index].dispatch ||
           functions[canonical].minimum != functions[index].minimum ||
           functions[canonical].maximum != functions[index].maximum || functions[canonical].angle != functions[index].angle ||
           strcmp(functions[canonical].callback, functions[index].callback)))
        ++canonical;
    return canonical;
}

static size_t read_functions(const char *path, function_t *functions)
{
    file_t *file = file_new_cstr(path);
    string_t *source = file ? file_read_all_text(file) : NULL;
    file_free(file);
    if (!source)
        return 0;
    const char *cursor = string_c_str(source);
    size_t count = 0;
    bool ok = true;
    while (ok && *cursor) {
        const char *end = strchr(cursor, '\n');
        size_t length = end ? (size_t)(end - cursor) : strlen(cursor);
        if (length && *cursor != '#') {
            string_t *line = string_new();
            ok = line && string_append_bytes(line, cursor, length) >= 0 && count < function_limit;
            int used = 0;
            function_t entry = {0};
            if (ok)
                ok = sscanf(string_c_str(line), "%47[^|]|%63[^|]|%u|%u|%u|%63[^|]|%159[^|]|%u|%383[^\n]%n",
                            entry.name, entry.family, &entry.minimum, &entry.maximum, &entry.dispatch,
                            entry.callback, entry.signature, &entry.angle, entry.description, &used) == 9 &&
                     used == (int)length && !strpbrk(entry.description, "\"\\|") &&
                     entry.minimum <= entry.maximum && entry.maximum <= 64 && entry.dispatch <= 8 && entry.angle <= 18 &&
                     (entry.dispatch == 8 || (entry.minimum == entry.dispatch && entry.maximum == entry.dispatch));
            if (ok)
                functions[count++] = entry;
            string_free(line);
        }
        cursor += length + (end != NULL);
    }
    string_free(source);
    if (!ok || count < bucket_count)
        return 0;
    qsort(functions, count, sizeof *functions, function_order);
    for (size_t i = 1; i < count; ++i)
        if (!strcmp(functions[i - 1].name, functions[i].name))
            return 0;
    return count;
}

static bool place_functions(const function_t *functions, size_t count, uint32_t seed, int16_t *displacements,
                          unsigned *slots)
{
    bucket_t buckets[bucket_count] = {0};
    for (unsigned i = 0; i < bucket_count; ++i)
        buckets[i].index = i;
    for (unsigned i = 0; i < count; ++i) {
        bucket_t *bucket = &buckets[function_hash(functions[i].name, seed) % bucket_count];
        bucket->keys[bucket->count++] = i;
        slots[i] = function_limit;
    }
    for (unsigned i = 0; i < bucket_count; ++i)
        if (!buckets[i].count)
            return false;
    qsort(buckets, bucket_count, sizeof *buckets, bucket_order);
    for (unsigned i = 0; i < bucket_count; ++i) {
        const bucket_t *bucket = &buckets[i];
        if (bucket->count == 1u) {
            size_t slot = 0;
            while (slot < count && slots[slot] != function_limit)
                ++slot;
            if (slot == count)
                return false;
            slots[slot] = bucket->keys[0];
            displacements[bucket->index] = -(int16_t)(slot + 1u);
            continue;
        }
        bool found = false;
        for (unsigned displacement = 1u; !found && displacement <= displacement_limit; ++displacement) {
            bool used[function_limit] = {false};
            unsigned positions[function_limit];
            bool available = true;
            for (unsigned j = 0; available && j < bucket->count; ++j) {
                unsigned slot = function_hash(functions[bucket->keys[j]].name, displacement) % count;
                available = slots[slot] == function_limit && !used[slot];
                used[slot] = true;
                positions[j] = slot;
            }
            if (available) {
                for (unsigned j = 0; j < bucket->count; ++j)
                    slots[positions[j]] = bucket->keys[j];
                displacements[bucket->index] = (int16_t)displacement;
                found = true;
            }
        }
        if (!found)
            return false;
    }
    for (unsigned i = 0; i < count; ++i) {
        int displacement = displacements[function_hash(functions[i].name, seed) % bucket_count];
        unsigned slot = displacement < 0 ? (unsigned)(-displacement - 1) :
                        function_hash(functions[i].name, (uint32_t)displacement) % count;
        if (slots[slot] != i)
            return false;
    }
    return true;
}


static string_t *function_source(const function_t *functions, size_t count, uint32_t seed,
                                  const int16_t *displacements, const unsigned *slots)
{
    string_t *out = string_new_with(
        "/**\n * @file calc_catalog.c\n"
        " * @brief Generated numerical operation metadata and minimal perfect-hash dispatch.\n *\n"
        " * Generated by tools/mars_calc/tools/generate_calc_functions.c from tools/mars_calc/data/functions.txt.\n"
        " * Regenerate with make -j1 regenerate-calculator-functions; do not edit this output.\n"
        " * All name slots and displacement buckets are occupied. Alphabetical metadata powers discovery,\n"
        " * and exact name checks reject non-members. Tables live only in this C translation unit.\n"
        " */\n#include <stdint.h>\n#include <string.h>\n\n"
        "#define MARS_CALC_INTERNAL_ACCESS\n#include \"calc_internal.h\"\n"
        "#define MARS_CALC_INTERNAL_ACCESS\n#include \"calc_math_internal.h\"\n\n");
    string_append_cstr(out, "#define MARS_CALC_INTERNAL_ACCESS\n#include \"calc_angles_internal.h\"\n\n");
    string_append_format(out, "enum { CALC_CATALOG_COUNT = %zu };\n\n", count);
    for (size_t i = 0; i < count; ++i) {
        string_append_format(out, "static const char family_%zu[] = \"%s\";\n", i, functions[i].family);
        string_append_format(out, "static const char signature_%zu[] = \"%s\";\n", i, functions[i].signature);
        string_append_format(out, "static const char description_%zu[] =\n", i);
        const char *cursor = functions[i].description;
        while (*cursor) {
            size_t length = strlen(cursor);
            if (length > 108) {
                length = 108;
                while (length && cursor[length - 1] != ' ') --length;
                if (!length) {
                    string_free(out);
                    return NULL;
                }
            }
            string_append_format(out, "    \"%.*s\"%s\n", (int)length, cursor, cursor[length] ? "" : ";");
            cursor += length;
        }
    }
    string_append_format(out, "\nstatic const calc_operation_t calc_catalog[%zu] = {\n", count);
    for (size_t i = 0; i < count; ++i) {
        const function_t *f = &functions[i];
        char field[8];
        snprintf(field, sizeof field, f->dispatch == 8 ? "fv" : "f%u", f->dispatch);
        string_append_format(out, "    [%3zu] = {{\"%s\", family_%zu, signature_%zu, description_%zu, %u, %u}, "
                                  "%u, %u, {.%s = %s}},\n",
                             i, f->name, i, i, i, f->minimum, f->maximum, f->dispatch, f->angle, field, f->callback);
    }
    string_append_cstr(out, "};\n\nstatic const int16_t calc_displacements[32] = {\n");
    for (unsigned i = 0; i < bucket_count; ++i)
        string_append_format(out, "    [%2u] = %6d,\n", i, (int)displacements[i]);
    string_append_format(out, "};\n\nstatic const uint16_t calc_slots[%zu] = {\n", count);
    for (size_t i = 0; i < count; ++i)
        string_append_format(out, "    [%3zu] = %3u,\n", i, slots[i]);
    string_append_cstr(out, "};\n\n");
    string_append_format(out, "static const uint16_t calc_canonical[%zu] = {\n", count);
    /* Group this bounded, maintained catalogue once during generation; runtime alias comparisons use direct indices. */
    for (size_t i = 0; i < count; ++i) {
        size_t canonical = canonical_index(functions, i);
        string_append_format(out, "    [%3zu] = %3zu,\n", i, canonical);
    }
    string_append_cstr(out, "};\n\n");
    string_append_cstr(out,
        "static uint32_t calc_catalog_hash(const char *name, uint32_t seed)\n{\n"
        "    uint32_t hash = UINT32_C(2166136261) ^ seed;\n"
        "    for (const unsigned char *p = (const unsigned char *)name; *p; ++p)\n"
        "        hash = (hash ^ *p) * UINT32_C(16777619);\n"
        "    return hash ^ (hash >> 16u);\n}\n\n"
        "/* Return an immutable operation in alphabetical discovery order. */\n"
        "const calc_operation_t *calc_operation_at(size_t index)\n{\n"
        "    return index < CALC_CATALOG_COUNT ? &calc_catalog[index] : NULL;\n}\n\n"
        "/* Count metadata independently of hash placement. */\n"
        "size_t calc_function_count(void)\n{\n"
        "    return CALC_CATALOG_COUNT;\n}\n\n"
        "/* Borrow numerical function metadata without exposing callbacks. */\n"
        "const calc_function_t *calc_function_at(size_t index)\n{\n"
        "    const calc_operation_t *operation = calc_operation_at(index);\n"
        "    return operation ? &operation->info : NULL;\n}\n\n"
        "/* Two hashes and a final exact check select a typed operation. */\n"
        "const calc_operation_t *calc_operation_find(const char *name)\n{\n"
        "    if (!name)\n        return NULL;\n");
    string_append_format(out, "    unsigned bucket = calc_catalog_hash(name, UINT32_C(%u)) %% 32;\n", seed);
    string_append_cstr(out,
        "    int displacement = calc_displacements[bucket];\n"
        "    unsigned slot = displacement < 0 ? (unsigned)(-displacement - 1) :\n"
        "                    calc_catalog_hash(name, (uint32_t)displacement) % CALC_CATALOG_COUNT;\n"
        "    const calc_operation_t *operation = &calc_catalog[calc_slots[slot]];\n"
        "    return !strcmp(operation->info.name, name) ? operation : NULL;\n}\n\n"
        "/* Share exact catalogue lookup with application discovery. */\n"
        "const calc_function_t *calc_function_find(const char *name)\n{\n"
        "    const calc_operation_t *operation = calc_operation_find(name);\n"
        "    return operation ? &operation->info : NULL;\n}\n\n"
        "/* Share the perfect-hash index with per-function application storage. */\n"
        "size_t calc_function_index(const char *name)\n{\n"
        "    const calc_operation_t *operation = calc_operation_find(name);\n"
        "    return operation ? (size_t)(operation - calc_catalog) : SIZE_MAX;\n}\n\n"
        "/* Aliases resolve to one immutable representative through a direct table index. */\n"
        "const calc_function_t *calc_function_canonical(const char *name)\n{\n"
        "    const calc_operation_t *operation = calc_operation_find(name);\n"
        "    return operation ? &calc_catalog[calc_canonical[operation - calc_catalog]].info : NULL;\n}\n");
    return out;
}

static size_t keypad_function_index(const function_t *functions, size_t count, const char *name)
{
    size_t low = 0, high = count;
    while (low < high) {
        size_t middle = low + (high - low) / 2;
        int order = strcmp(functions[middle].name, name);
        if (!order)
            return middle;
        if (order < 0)
            low = middle + 1;
        else
            high = middle;
    }
    return SIZE_MAX;
}

static bool mark_keypad_function(const function_t *functions, size_t count, const char *name, bool *reachable)
{
    size_t index = keypad_function_index(functions, count, name);
    if (index == SIZE_MAX)
        return false;
    reachable[canonical_index(functions, index)] = true;
    return true;
}

static string_t *keypad_source(const char *path, const function_t *functions, size_t count)
{
    file_t *file = file_new_cstr(path);
    string_t *input = file ? file_read_all_text(file) : NULL;
    file_free(file);
    if (!input)
        return NULL;
    string_t *out = string_new_with(
        "/**\n * @file calc_keypad.c\n"
        " * @brief Generated keypad descriptors and static perfect-hash membership for chooser exclusions.\n *\n"
        " * Generated by tools/mars_calc/tools/generate_calc_functions.c from data/functions.txt and data/keypad.txt.\n"
        " * Regenerate with make -j1 regenerate-calculator-functions; do not edit this output.\n"
        " * All Inv/Hyp combinations and aliases share the catalogue's fully occupied perfect hash.\n"
        " * A compact membership bitmap avoids a second hash table, runtime construction and allocation.\n"
        " * Tables live only in this C translation unit.\n */\n"
        "#include <stdint.h>\n\n#include \"calc_functions.h\"\n"
        "#define MARS_SHARED_CALC_INTERNAL_ACCESS\n#include \"calc_keypad_internal.h\"\n\n"
        "static const calc_key_t calc_keys[] = {\n");
    string_t *trig = string_new_with("static const calc_trig_key_t calc_trig_modes[4][CALC_TRIG_KEYS] = {\n");
    string_t *rpn = string_new_with("static const calc_key_t calc_rpn_keys[3] = {\n");
    string_t *answers = string_new_with("static const calc_key_t calc_answer_keys[2] = {\n");
    string_t *shortcuts = string_new_with("static const calc_key_t calc_shortcut_keys[CALC_SHORTCUT_KEYS] = {\n");
    bool reachable[function_limit] = {false}, seen[4][3] = {{false}};
    bool seen_rpn[3] = {false}, seen_answer[2] = {false}, key_operations[64] = {false};
    bool seen_shortcut[CALC_SHORTCUT_KEYS] = {false};
    unsigned shortcut_levels[function_limit] = {0};
    bool ok = out && trig && rpn && answers && shortcuts;
    size_t keys = 0;
    const char *cursor = string_c_str(input);
    const char *const kinds[] = {"input", "operation", "control", "enter", "constant", "fraction", "percent", "exponent"};
    const char *const symbols[] = {"INPUT", "OPERATION", "CONTROL", "ENTER", "CONSTANT", "FRACTION", "PERCENT", "EXPONENT"};
    while (ok && *cursor) {
        const char *end = strchr(cursor, '\n');
        size_t length = end ? (size_t)(end - cursor) : strlen(cursor);
        if (length && *cursor != '#') {
            char label[32], operation[48], kind[16];
            unsigned mode = 0, position = 0;
            int used = 0;
            string_t *line = string_new();
            ok = line && string_append_bytes(line, cursor, length) >= 0;
            int fields = ok ? sscanf(string_c_str(line), "%31[^|]|%47[^|]|%15[^|]|%u|%u%n",
                                     label, operation, kind, &mode, &position, &used) : 0;
            if (fields == 5 && !strcmp(kind, "trig")) {
                ok = used == (int)length && mode < 4 && position < 3 && !seen[mode][position];
                if (ok) {
                    seen[mode][position] = true;
                    string_append_format(trig, "    [%u][%u] = {\"%s\", \"%s\"},\n", mode, position, label, operation);
                    ok = mark_keypad_function(functions, count, operation, reachable);
                }
            } else if (fields == 4 && !strcmp(kind, "shortcut")) {
                used = 0;
                ok = sscanf(string_c_str(line), "%31[^|]|%47[^|]|%15[^|]|%u%n", label, operation, kind, &mode,
                            &used) == 4 && used == (int)length && mode < CALC_SHORTCUT_KEYS && !seen_shortcut[mode];
                size_t index = ok ? keypad_function_index(functions, count, operation) : SIZE_MAX;
                ok = ok && index != SIZE_MAX;
                if (ok) {
                    size_t canonical = canonical_index(functions, index);
                    ok = !reachable[canonical] && !shortcut_levels[canonical];
                    seen_shortcut[mode] = true;
                    shortcut_levels[canonical] = mode < 12 ? mode + 1 : mode + 5;
                    string_append_format(shortcuts, "    [%2u] = {\"%s\", \"%s\", CALC_KEY_OPERATION},\n",
                                         mode, label, operation);
                }
            } else if (fields == 4 && (!strcmp(kind, "rpn") || !strcmp(kind, "answer"))) {
                bool variant = !strcmp(kind, "rpn");
                used = 0;
                ok = sscanf(string_c_str(line), "%31[^|]|%47[^|]|%15[^|]|%u%n", label, operation, kind, &mode,
                            &used) == 4 && used == (int)length &&
                     (variant ? mode >= 3 && mode < 6 && mode < keys : mode < 2);
                if (ok) {
                    unsigned index = variant ? mode - 3 : mode;
                    bool *visited = variant ? seen_rpn : seen_answer;
                    ok = !visited[index];
                    visited[index] = true;
                    const char *symbol = variant && key_operations[mode] ? "OPERATION" :
                                         variant || mode ? "CONTROL" : "CONSTANT";
                    string_append_format(variant ? rpn : answers, "    [%u] = {\"%s\", \"%s\", CALC_KEY_%s},\n",
                                         index, label, operation, symbol);
                }
            } else {
                used = 0;
                ok = ok && sscanf(string_c_str(line), "%31[^|]|%47[^|]|%15[^|]%n", label, operation, kind, &used) == 3 &&
                     used == (int)length && keys < 64;
                size_t index = 0;
                while (ok && index < sizeof kinds / sizeof *kinds && strcmp(kinds[index], kind))
                    ++index;
                ok = ok && index < sizeof kinds / sizeof *kinds;
                if (ok) {
                    key_operations[keys] = !strcmp(kind, "operation");
                    string_append_format(out, "    [%2zu] = {\"%s\", \"%s\", CALC_KEY_%s},\n", keys++, label,
                                         !strcmp(kind, "enter") ? "" : operation, symbols[index]);
                    if (!strcmp(kind, "operation") || !strcmp(kind, "percent"))
                        ok = mark_keypad_function(functions, count, operation, reachable);
                }
            }
            string_free(line);
        }
        cursor += length + (end != NULL);
    }
    for (unsigned mode = 0; mode < 4; ++mode)
        for (unsigned position = 0; position < 3; ++position)
            ok = seen[mode][position] && ok;
    for (unsigned i = 0; i < 3; ++i)
        ok = seen_rpn[i] && ok;
    for (unsigned i = 0; i < 2; ++i)
        ok = seen_answer[i] && ok;
    for (unsigned i = 0; i < CALC_SHORTCUT_KEYS; ++i)
        ok = seen_shortcut[i] && ok;
    ok = keys && keys % 6 == 0 && ok;
    string_append_cstr(out, "};\n\n");
    string_append_cstr(trig, "};\n\n");
    string_append_cstr(out, string_c_str(trig));
    string_append_cstr(rpn, "};\n\n");
    string_append_cstr(answers, "};\n\n");
    string_append_cstr(out, string_c_str(rpn));
    string_append_cstr(out, string_c_str(answers));
    string_append_cstr(shortcuts, "};\n\n");
    string_append_cstr(out, string_c_str(shortcuts));
    string_append_format(out, "static const uint8_t calc_shortcut_levels[%zu] = {\n", count);
    for (size_t i = 0; i < count; ++i) {
        unsigned level = shortcut_levels[canonical_index(functions, i)];
        if (level)
            string_append_format(out, "    [%3zu] = %u, /* %s */\n", i, level, functions[i].name);
    }
    string_append_cstr(out, "};\n\n");
    string_append_cstr(out, "static const uint64_t calc_keypad_membership[] = {\n");
    for (size_t word = 0; word < (count + 63) / 64; ++word) {
        uint64_t bits = 0;
        for (size_t bit = 0; bit < 64 && word * 64 + bit < count; ++bit)
            if (reachable[canonical_index(functions, word * 64 + bit)])
                bits |= UINT64_C(1) << bit;
        string_append_format(out, "    [%zu] = UINT64_C(0x%016llx),\n", word, (unsigned long long)bits);
    }
    string_append_cstr(out,
        "};\n\n/* Borrow the ordered process-lifetime descriptors. */\n"
        "const calc_key_t *calc_keypad_keys(size_t *count)\n{\n"
        "    if (count)\n        *count = sizeof calc_keys / sizeof *calc_keys;\n"
        "    return calc_keys;\n}\n\n/* Select stack controls and the Y-to-X power label in RPN. */\n"
        "const calc_key_t *calc_keypad_key(size_t index, bool rpn)\n{\n"
        "    if (rpn && index >= 3 && index < 6)\n        return &calc_rpn_keys[index - 3];\n"
        "    return index < sizeof calc_keys / sizeof *calc_keys ? &calc_keys[index] : NULL;\n}\n\n"
        "/* Select ans in Infix and an actual stack control in RPN. */\n"
        "const calc_key_t *calc_keypad_answer(bool rpn)\n{\n"
        "    return &calc_answer_keys[rpn];\n}\n\n"
        "/* Modifier bits select one complete trig state. */\n"
        "const calc_trig_key_t *calc_keypad_trig(unsigned mode, unsigned index)\n{\n"
        "    return mode < 4 && index < CALC_TRIG_KEYS ? &calc_trig_modes[mode][index] : NULL;\n}\n\n"
        "/* Reuse the catalogue's static perfect hash and test one generated alias membership bit. */\n"
        "bool calc_keypad_has_function(const char *name)\n{\n"
        "    size_t index = calc_function_index(name);\n"
        "    return index != SIZE_MAX && ((calc_keypad_membership[index / 64] >> (index % 64)) & UINT64_C(1));\n}\n\n"
        "/* Borrow optional functions in fixed visibility priority order. */\n"
        "const calc_key_t *calc_keypad_shortcut(size_t index)\n{\n"
        "    return index < CALC_SHORTCUT_KEYS ? &calc_shortcut_keys[index] : NULL;\n}\n\n"
        "/* Aliases share the catalogue index and button visibility priority. */\n"
        "unsigned calc_keypad_shortcut_rank(const char *name)\n{\n"
        "    size_t index = calc_function_index(name);\n"
        "    return index != SIZE_MAX ? calc_shortcut_levels[index] : 0;\n}\n");
    string_free(trig);
    string_free(rpn);
    string_free(answers);
    string_free(shortcuts);
    string_free(input);
    if (!ok) {
        string_free(out);
        return NULL;
    }
    return out;
}

static bool write_source(const char *path, const string_t *source)
{
    file_t *file = file_new_cstr(path);
    string_t *previous = file ? file_read_all_text(file) : NULL;
    bool unchanged = previous && source && !string_compare(previous, source);
    bool ok = source && file && (unchanged || file_write_all_text(file, source));
    string_free(previous);
    file_free(file);
    return ok;
}

/* Regenerate maintained C output only when its contents differ. */
int main(int argc, char **argv)
{
    if (argc != 5)
        return 2;
    function_t functions[function_limit];
    int16_t displacements[bucket_count];
    unsigned slots[function_limit];
    size_t count = read_functions(argv[1], functions);
    if (!count)
        return 1;
    uint32_t seed = 1;
    while (seed < UINT16_MAX && !place_functions(functions, count, seed, displacements, slots))
        ++seed;
    if (seed == UINT16_MAX)
        return 1;
    string_t *source = function_source(functions, count, seed, displacements, slots);
    string_t *keypad = keypad_source(argv[3], functions, count);
    bool ok = source && keypad && write_source(argv[2], source) && write_source(argv[4], keypad);
    string_free(keypad);
    string_free(source);
    printf("%zu operation names, %u occupied buckets, zero empty hash slots; seed %u; keypad reuses this index\n",
           count, bucket_count, seed);
    return !ok;
}
