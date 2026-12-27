/**
 * @file calc_constants.c
 * @brief Native materialisation and discovery metadata for symbolic calculator constants.
 *
 * All mathematical constants reuse the numerical library's named identities and native precision-aware evaluation.
 * Static descriptions and a fully occupied seven-name symbol hash avoid decimal parsing, runtime registration
 * and cached history.
 */
#include <string.h>
#include <stdint.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_constants_internal.h"

static const calc_named_constant_t constants[] = {
    [0] = {"π",    "pi",      "Circle constant π"},
    [1] = {"e",    "e",       "Euler's number e"},
    [2] = {"i",    "i",       "Imaginary unit √(−1)"},
    [3] = {"φ",    "phi",     "Golden ratio φ"},
    [4] = {"γ",    "@gamma",  "Euler-Mascheroni constant γ"},
    [5] = {"G",    "catalan", "Catalan constant G"},
    [6] = {"ζ(3)", "apery",   "Apery constant ζ(3)"},
};

/* Keep labels and meanings shared across parser-independent native widgets. */
const calc_named_constant_t *calc_constant_at(unsigned index)
{
    return index < CALC_NAMED_CONSTANTS ? &constants[3 + index] : NULL;
}

/* Seven constant names occupy seven slots; the identity comparison rejects unknown names such as ans. */
const char *calc_constant_symbol(const char *name)
{
    static const unsigned char slots[] = {4, 2, 1, 6, 5, 0, 3};
    if (!name) return NULL;
    uint32_t hash = UINT32_C(2166136261) ^ UINT32_C(489);
    for (const unsigned char *p = (const unsigned char *)name; *p; ++p)
        hash = (hash ^ *p) * UINT32_C(16777619);
    unsigned slot = (hash ^ (hash >> 16)) % (sizeof slots / sizeof *slots);
    const calc_named_constant_t *constant = &constants[slots[slot]];
    return !strcmp(name, constant->name) ? constant->symbol : NULL;
}

/* Materialise all mathematical constants through their retained native identities. */
bool calc_constant_value(const char *name, unsigned bits, number_t *value)
{
    if (value)
        *value = NUM_NAN;
    if (!name || !value || bits < 53 || bits > CALC_MAX_WORKING_PRECISION)
        return false;
    number_t constant = NUM_NAN;
    if (num_constant_value(name, &constant)) {
        bool materialise = num_is_finite(constant) && !num_is_exact(constant);
        *value = materialise ? num_const_prec(constant, bits) : num_clone(constant);
        num_destroy(&constant);
        return true;
    }
    return false;
}
