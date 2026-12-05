/**
 * @file calc_key_families_internal.h
 * @brief Controlled internal geometry-only placement of related calculator shortcuts.
 *
 * The native keypad supplies its available scientific cells after reserving constants, roots and exponentials.
 * This planner packs ordered mathematical families without GTK objects, name searches or numerical evaluation.
 * Results are cached by supported geometry and cell mask for reuse during resizing. Use on the GTK main thread.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_key_families_internal.h"
#endif
#ifndef MARS_CALC_KEY_FAMILIES_INTERNAL_H
#define MARS_CALC_KEY_FAMILIES_INTERNAL_H

#include <stdbool.h>
#include <stdint.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_layout_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_keypad_internal.h"

/** @brief One single-cell shortcut position, with UINT8_MAX marking an absent key. */
typedef struct {
    uint8_t column; /**< Zero-based grid column, or UINT8_MAX when no placement is supplied. */
    uint8_t row; /**< Zero-based grid row, or UINT8_MAX when no placement is supplied. */
} calc_key_cell_t;

/**
 * @brief Pack visible scientific shortcuts into ordered, compact mathematical families.
 * @param plan Supported additions to the permanent keypad; determines shortcut visibility.
 * @param movable Input mask containing exactly the visible scientific cells after roots and exponentials are reserved.
 * @param result Required output indexed by calc_keypad_shortcut(); absent keys and the first three reserved
 * shortcuts receive UINT8_MAX coordinates. Existing output contents are replaced.
 * @return True when all cells have been assigned; false for unsupported geometry, inconsistent cells or exhausted
 * bounded search, with no partial result. No widgets, values, ownership or input masks are changed.
 * @note Uses fixed-capacity stack storage and a small process-local cache, with no heap allocation. Family order
 * is deterministic. Call on the GTK main thread; the cache is not synchronised for concurrent callers.
 */
bool calc_key_families_plan(calc_keypad_plan_t plan,
                             const bool movable[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS],
                             calc_key_cell_t result[CALC_SHORTCUT_KEYS]);

#endif
