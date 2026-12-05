/**
 * @file calc_functions.h
 * @brief Discoverable numerical function catalogue shared by the calculator parser and desktop chooser.
 *
 * Metadata describes argument order, accepted counts, mathematical families and usage without exposing callbacks.
 * Descriptors and their strings are immutable process-lifetime objects. Enumeration is alphabetical;
 * name lookup uses a minimal perfect hash in a C source file. All evaluation delegates to native MARS.
 */
#ifndef MARS_CALC_FUNCTIONS_H
#define MARS_CALC_FUNCTIONS_H

#include <stddef.h>
#include <stdint.h>

/** @brief Immutable function description; borrowed strings and records must never be freed or modified. */
typedef struct {
    const char *name; /**< Exact typeable operation name, preserving deliberate mixed-case spellings. */
    const char *category; /**< Mathematical family used for discovery. */
    const char *signature; /**< Function call showing arguments in their required order. */
    const char *description; /**< Plain-language purpose and relevant domain or angle conventions. */
    unsigned minimum_arity; /**< Smallest accepted argument count. */
    unsigned maximum_arity; /**< Largest accepted argument count, never above 64. */
} calc_function_t;

/** @brief Count operation names, including aliases. @return Immutable catalogue size. */
size_t calc_function_count(void);

/**
 * @brief Borrow an alphabetically ordered function description.
 * @param index Zero-based catalogue position.
 * @return Process-lifetime description, or NULL for an invalid index; no allocation occurs.
 */
const calc_function_t *calc_function_at(size_t index);

/**
 * @brief Find an exact operation name without scanning the catalogue.
 * @param name Borrowed NUL-terminated name; NULL is accepted.
 * @return Process-lifetime description, or NULL for an unknown name; no allocation occurs.
 */
const calc_function_t *calc_function_find(const char *name);

/**
 * @brief Find an operation's alphabetical index using the immutable perfect hash.
 * @param name Borrowed exact name; NULL is accepted.
 * @return Catalogue index, or SIZE_MAX for NULL or an unknown name. No allocation occurs; the index remains
 * valid throughout the process and may index caller-owned per-function arrays.
 */
size_t calc_function_index(const char *name);

/**
 * @brief Resolve an operation name to the shared description representing its implementation and arity.
 * @param name Borrowed exact name; NULL is accepted.
 * @return Immutable process-lifetime description, or NULL for an unknown name. Aliases share the returned pointer.
 * @note Uses the same perfect hash and a direct index; no allocation or catalogue scan occurs. The representative
 * spelling is for identity comparisons and may differ from the requested spelling.
 */
const calc_function_t *calc_function_canonical(const char *name);

#endif
