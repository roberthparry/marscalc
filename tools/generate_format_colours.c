/**
 * @file generate_format_colours.c
 * @brief Regenerate the formatting module's compact named-colour perfect-hash dictionary.
 *
 * Reads the maintained factual CSV catalogue with native MARS string and file APIs, validates every record,
 * and deterministically places all names in exactly one occupied slot each. Bucket displacements provide
 * constant-time lookup without a sparse entry table or runtime probing. Existing eight-colour terminal SGR
 * selections are retained alongside fixed CSS RGB values. No network access or interpreter is required.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "file-t.h"
#include "string-t.h"

enum { colour_limit = 256, bucket_count = 32, displacement_limit = 32767 };

typedef struct {
    char name[32];
    unsigned rgb;
    unsigned ansi;
} colour_t;

typedef struct {
    unsigned index;
    unsigned count;
    unsigned keys[colour_limit];
} bucket_t;

static uint32_t colour_hash(const char *name, uint32_t seed)
{
    uint32_t hash = UINT32_C(2166136261) ^ seed;
    for (const unsigned char *p = (const unsigned char *)name; *p; ++p)
        hash = (hash ^ *p) * UINT32_C(16777619);
    return hash ^ (hash >> 16u);
}

static int colour_order(const void *a, const void *b)
{
    return strcmp(((const colour_t *)a)->name, ((const colour_t *)b)->name);
}

static int bucket_order(const void *a, const void *b)
{
    const bucket_t *first = a, *second = b;
    if (first->count != second->count)
        return first->count > second->count ? -1 : 1;
    return first->index < second->index ? -1 : first->index != second->index;
}

static size_t read_colours(const char *path, colour_t *colours)
{
    file_t *file = file_new_cstr(path);
    string_t *source = file ? file_read_all_text(file) : NULL;
    file_free(file);
    if (!source)
        return 0;
    size_t count = 0;
    const char *line = string_c_str(source);
    bool ok = true;
    while (ok && *line) {
        const char *end = strchr(line, '\n');
        if (!end)
            end = line + strlen(line);
        if (*line != '#' && end != line) {
            const char *comma = memchr(line, ',', (size_t)(end - line));
            size_t length = comma ? (size_t)(comma - line) : 0;
            unsigned rgb, ansi;
            int used = 0;
            ok = count < colour_limit && length > 0 && length < sizeof colours[0].name &&
                 end - comma >= 9 && end - comma <= 10 && comma[7] == ',' &&
                 sscanf(comma ? comma + 1 : "", "%6x,%u%n", &rgb, &ansi, &used) == 2 &&
                 comma + 1 + used == end && used >= 8 && rgb <= 0xffffffu &&
                 (!ansi || (ansi >= 30u && ansi <= 37u));
            for (size_t i = 0; ok && i < length; ++i)
                ok = line[i] >= 'a' && line[i] <= 'z';
            for (size_t i = 1; ok && i <= 6; ++i)
                ok = (comma[i] >= '0' && comma[i] <= '9') || (comma[i] >= 'a' && comma[i] <= 'f');
            for (const char *p = ok ? comma + 8 : end; ok && p < end; ++p)
                ok = *p >= '0' && *p <= '9';
            if (ok) {
                memcpy(colours[count].name, line, length);
                colours[count].name[length] = '\0';
                colours[count].rgb = rgb;
                colours[count].ansi = ansi;
                ++count;
            }
        }
        line = *end ? end + 1 : end;
    }
    string_free(source);
    if (!ok || count < bucket_count)
        return 0;
    qsort(colours, count, sizeof *colours, colour_order);
    for (size_t i = 0; i < count; ++i) {
        if (i && !strcmp(colours[i - 1].name, colours[i].name))
            return 0;
    }
    return count;
}

static bool place_colours(const colour_t *colours, size_t count, uint32_t seed, int16_t *displacements,
                          unsigned *slots)
{
    bucket_t buckets[bucket_count] = {0};
    for (unsigned i = 0; i < bucket_count; ++i)
        buckets[i].index = i;
    for (unsigned i = 0; i < count; ++i) {
        bucket_t *bucket = &buckets[colour_hash(colours[i].name, seed) % bucket_count];
        bucket->keys[bucket->count++] = i;
        slots[i] = colour_limit;
    }
    for (unsigned i = 0; i < bucket_count; ++i)
        if (!buckets[i].count)
            return false;
    qsort(buckets, bucket_count, sizeof *buckets, bucket_order);
    for (unsigned i = 0; i < bucket_count; ++i) {
        const bucket_t *bucket = &buckets[i];
        if (bucket->count == 1u) {
            size_t slot = 0;
            while (slot < count && slots[slot] != colour_limit)
                ++slot;
            if (slot == count)
                return false;
            slots[slot] = bucket->keys[0];
            displacements[bucket->index] = -(int16_t)(slot + 1u);
            continue;
        }
        bool found = false;
        for (unsigned displacement = 1u; !found && displacement <= displacement_limit; ++displacement) {
            bool used[colour_limit] = {false};
            unsigned positions[colour_limit];
            bool available = true;
            for (unsigned j = 0; available && j < bucket->count; ++j) {
                unsigned slot = colour_hash(colours[bucket->keys[j]].name, displacement) % count;
                available = slots[slot] == colour_limit && !used[slot];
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
        int displacement = displacements[colour_hash(colours[i].name, seed) % bucket_count];
        unsigned slot = displacement < 0 ? (unsigned)(-displacement - 1) :
                        colour_hash(colours[i].name, (uint32_t)displacement) % count;
        if (slots[slot] != i)
            return false;
    }
    return true;
}

static void colour_identifier(const colour_t *colour, char *identifier)
{
    size_t length = strlen(colour->name);
    for (size_t i = 0; i < length; ++i)
        identifier[i] = (char)(colour->name[i] - 'a' + 'A');
    identifier[length] = '\0';
}

static string_t *colour_source(const colour_t *colours, size_t count, uint32_t seed,
                               const int16_t *displacements, const unsigned *slots)
{
    string_t *output = string_new_with(
        "/**\n * @file format_colour_table.c\n"
        " * @brief Generated minimal perfect-hash data for opaque formatting colour names.\n *\n"
        " * Generated by tools/generate_format_colours.c from src/format/format_colour_names.csv.\n"
        " * Regenerate with make -j1 regenerate-format-colours; do not edit this generated file.\n"
        " * A name-to-enum perfect hash selects a separate enum-indexed RGB/ANSI table. Every hash slot\n"
        " * and bucket is occupied. Exposes only a private lookup function to format_colour.c;\n"
        " * lookup still verifies the candidate name to reject non-members. RGB facts follow W3C CSS Color 4,\n"
        " * with MARS signal-amber and Peach additions; the original eight names retain terminal SGR selection.\n"
        " */\n#include <stdint.h>\n\n#include \"format-t.h\"\n"
        "#define MARS_FORMAT_INTERNAL_ACCESS\n#include \"format_mask_internal.h\"\n\n");
    size_t name_width = 0;
    for (size_t i = 0; i < count; ++i) {
        size_t length = strlen(colours[i].name);
        if (length > name_width)
            name_width = length;
    }
    string_append_cstr(output,
        "/** @brief Private alphabetical colour identifiers, independent of name-hash placement. */\n"
        "typedef enum {\n    FMT_CLR_INVALID = -1,\n");
    for (size_t i = 0; i < count; ++i) {
        char identifier[sizeof colours[0].name];
        colour_identifier(&colours[i], identifier);
        string_append_format(output, "    FMT_CLR_%-*s = %3zu,\n", (int)name_width, identifier, i);
    }
    string_append_cstr(output,
        "} fmt_colour_id_t;\n\n"
        "/** @brief Opaque RGB value and optional legacy terminal selection for one colour identifier. */\n"
        "typedef struct {\n"
        "    uint32_t rgb; /**< Opaque 24-bit CSS RGB value or MARS alias value. */\n"
        "    uint8_t ansi; /**< Original terminal SGR code, or zero for fixed RGB. */\n"
        "} fmt_colour_value_t;\n\n"
        "/** @brief One name-to-identifier entry in the minimal perfect-hash dictionary. */\n"
        "typedef struct {\n"
        "    const char *name; /**< Immutable lower-case ASCII lookup key. */\n"
        "    uint8_t length; /**< Exact name length, excluding its NUL terminator. */\n"
        "    fmt_colour_id_t id; /**< Index into the separate RGB/ANSI value table. */\n"
        "} fmt_colour_name_t;\n\n");
    string_append_format(output,
        "/** @brief Number of occupied name slots; no empty dictionary entries are stored. */\n"
        "enum { FMT_COLOUR_COUNT = %zu };\n\n"
        "/** @brief Number of occupied buckets in the displacement table. */\n"
        "enum { FMT_COLOUR_BUCKET_COUNT = %u };\n\n"
        "/** @brief Deterministic primary hash seed chosen by the native generator. */\n"
        "static const uint32_t fmt_colour_hash_seed = UINT32_C(%u);\n", count, bucket_count, seed);
    string_append_cstr(output,
        "\n/** @brief Positive secondary hash seeds, or negative directly assigned singleton slots. */\n"
        "static const int16_t fmt_colour_displacements[FMT_COLOUR_BUCKET_COUNT] = {\n");
    for (unsigned i = 0; i < bucket_count; ++i)
        string_append_format(output, "    [%2u] = %6d,\n", i, (int)displacements[i]);
    string_append_cstr(output,
        "};\n\n/** @brief Colour values indexed directly by their named enum identifiers. */\n"
        "static const fmt_colour_value_t fmt_colour_values[FMT_COLOUR_COUNT] = {\n");
    for (size_t i = 0; i < count; ++i) {
        const colour_t *colour = &colours[i];
        char identifier[sizeof colour->name];
        colour_identifier(colour, identifier);
        string_append_format(output, "    [FMT_CLR_%s]%*s = {UINT32_C(0x%06x), %2u},\n", identifier,
                             (int)(name_width - strlen(identifier)), "", colour->rgb, colour->ansi);
    }
    string_append_cstr(output,
        "};\n\n/** @brief Fully occupied name-to-enum dictionary, ordered by the two-level perfect hash. */\n"
        "static const fmt_colour_name_t fmt_colour_name_hash[FMT_COLOUR_COUNT] = {\n");
    for (size_t i = 0; i < count; ++i) {
        const colour_t *colour = &colours[slots[i]];
        char identifier[sizeof colour->name];
        colour_identifier(colour, identifier);
        string_append_format(output, "    {\"%s\",%*s %2zu, FMT_CLR_%s},\n", colour->name,
                             (int)(name_width - strlen(colour->name)), "", strlen(colour->name), identifier);
    }
    string_append_cstr(output,
        "};\n\nstatic uint32_t fmt_colour_hash(const char *text, size_t length, uint32_t seed)\n{\n"
        "    uint32_t hash = UINT32_C(2166136261) ^ seed;\n"
        "    for (size_t i = 0; i < length; ++i)\n"
        "        hash = (hash ^ fmt_mask_lower((unsigned char)text[i])) * UINT32_C(16777619);\n"
        "    return hash ^ (hash >> 16u);\n}\n\n"
        "static fmt_colour_id_t fmt_colour_id_lookup(const char *text, size_t length)\n{\n"
        "    unsigned bucket = fmt_colour_hash(text, length, fmt_colour_hash_seed) % FMT_COLOUR_BUCKET_COUNT;\n"
        "    int displacement = fmt_colour_displacements[bucket];\n"
        "    unsigned slot = displacement < 0 ? (unsigned)(-displacement - 1) :\n"
        "                    fmt_colour_hash(text, length, (uint32_t)displacement) % FMT_COLOUR_COUNT;\n"
        "    const fmt_colour_name_t *entry = &fmt_colour_name_hash[slot];\n"
        "    return entry->length == length && !fmt_mask_ascii_compare(text, entry->name, length) ?\n"
        "           entry->id : FMT_CLR_INVALID;\n}\n\n"
        "/* Resolve a checked name to its enum identifier, then read the separate colour-value table. */\n"
        "bool fmt_mask_colour_named(const char *text, size_t length, unsigned *rgb, unsigned *ansi)\n{\n"
        "    fmt_colour_id_t id = fmt_colour_id_lookup(text, length);\n"
        "    if (id == FMT_CLR_INVALID)\n        return false;\n"
        "    const fmt_colour_value_t *value = &fmt_colour_values[id];\n"
        "    *rgb = value->rgb;\n    *ansi = value->ansi;\n    return true;\n}\n");
    return output;
}

/* Regenerate one maintained C source without touching an identical existing file. */
int main(int argc, char **argv)
{
    if (argc != 3) {
        fputs("Usage: generate_format_colours INPUT.csv OUTPUT.c\n", stderr);
        return 2;
    }
    colour_t colours[colour_limit] = {0};
    size_t count = read_colours(argv[1], colours);
    int16_t displacements[bucket_count];
    unsigned slots[colour_limit];
    uint32_t seed = 0;
    if (!count) {
        fputs("Invalid colour catalogue\n", stderr);
        return 1;
    }
    while (seed < UINT16_MAX && !place_colours(colours, count, seed, displacements, slots))
        ++seed;
    if (seed == UINT16_MAX) {
        fputs("Cannot place the colour catalogue in a minimal perfect hash\n", stderr);
        return 1;
    }
    string_t *output = colour_source(colours, count, seed, displacements, slots);
    file_t *file = file_new_cstr(argv[2]);
    string_t *previous = file && file_exists(file) ? file_read_all_text(file) : NULL;
    bool unchanged = previous && output && string_compare(previous, output) == 0;
    bool ok = output && file && (unchanged || file_write_all_text(file, output));
    printf("%zu names, %u occupied buckets, zero empty name slots; seed %u%s\n",
           count, bucket_count, seed, unchanged ? " (unchanged)" : "");
    string_free(previous);
    string_free(output);
    file_free(file);
    return ok ? 0 : 1;
}
