/**
 * @file calc_layout_internal.h
 * @brief Controlled internal geometry planner for optional calculator shortcut groups.
 *
 * Chooses additions left of or above the permanent six-column, eight-row keypad using its actual available
 * area. Planning is independent of GTK and numerical state. Callers use the same spacing constants in native
 * widgets, and may retain the preceding plan to avoid oscillation during small resize movements.
 * The phone arrangement reflows the same permanent cells into twelve columns without changing their operations.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_layout_internal.h"
#endif
#ifndef MARS_CALC_LAYOUT_INTERNAL_H
#define MARS_CALC_LAYOUT_INTERNAL_H

#include <stdbool.h>

/** @brief Permanent geometry and comfortable optional-key dimensions, in logical pixels. */
enum {
    CALC_KEYPAD_COLUMNS = 6, /**< Permanent mathematical columns and keys in each shortcut group. */
    CALC_KEYPAD_ROWS = 8, /**< Permanent utility and mathematical rows. */
    CALC_KEYPAD_COLUMN_GAP = 8, /**< Horizontal separation shared by keypad grids. */
    CALC_KEYPAD_ROW_GAP = 6, /**< Vertical separation shared by keypad grids. */
    CALC_KEYPAD_COMFORT_WIDTH = 92, /**< Minimum column width before revealing additional keys. */
    CALC_KEYPAD_COMFORT_HEIGHT = 54, /**< Minimum row height before revealing additional keys. */
    CALC_KEYPAD_EXTRA_KEYS = 32, /**< Maximum number of additional single-cell buttons. */
    CALC_KEYPAD_LEFT_LIMIT = 4, /**< Maximum number of optional columns on the left. */
    CALC_KEYPAD_TOP_LIMIT = 5, /**< Maximum number of optional rows above the mathematical keys. */
    CALC_KEYPAD_MAX_COLUMNS = CALC_KEYPAD_COLUMNS + CALC_KEYPAD_LEFT_LIMIT, /**< Cell-map column capacity. */
    CALC_KEYPAD_MAX_ROWS = CALC_KEYPAD_ROWS + CALC_KEYPAD_TOP_LIMIT /**< Cell-map row capacity. */
};

/** @brief Additional uniform columns on the left and rows above the mathematical keys. */
typedef struct {
    unsigned left_columns; /**< Zero to four columns on the left. */
    unsigned top_rows; /**< Zero to five extra rows above the mathematical keys. */
} calc_keypad_plan_t;

/**
 * @brief Choose a fitting shortcut layout, prioritising more functions and then balanced button dimensions.
 * @param width Available keypad width in logical pixels. @param height Available keypad height in logical pixels.
 * @param previous Preceding plan, or zero initialisation. Invalid plans are ignored.
 * @return A plan containing zero to 32 extra keys. Small/zero areas retain the permanent keypad only.
 * @note A fitting previous arrangement is retained unless another arrangement exposes more functions or improves
 * its minimum normalised button dimension by at least eight percent. No allocation, state mutation or failure occurs.
 */
calc_keypad_plan_t calc_keypad_plan(unsigned width, unsigned height, calc_keypad_plan_t previous);

/**
 * @brief Count single-cell shortcut positions in a proposed rectangular layout.
 * @param plan Columns added on the left and rows above the mathematical keys.
 * @return Number of extra cells, or zero for out-of-range dimensions. No allocation or mutation occurs.
 */
unsigned calc_keypad_extra_keys(calc_keypad_plan_t plan);

/** @brief Phone keypad spacing and its wide four-row arrangement, in logical pixels and cells. */
enum {
    CALC_PHONE_KEYPAD_GAP = 4, /**< Space between neighbouring phone keys. */
    CALC_PHONE_KEYPAD_COLUMNS = 12, /**< Columns in the wide phone arrangement. */
    CALC_PHONE_KEYPAD_ROWS = 4 /**< Rows in the wide phone arrangement. */
};

/** @brief A single value-only keypad position; no widget ownership is represented. */
typedef struct {
    unsigned column; /**< Zero-based column. */
    unsigned row; /**< Zero-based row. */
} calc_keypad_cell_t;

/**
 * @brief Choose six or twelve phone columns without making a key narrower than its measured minimum.
 * @param width Available keypad width in logical pixels.
 * @param minimum_key_width Largest measured minimum width of a permanent key; zero selects six columns.
 * @return Twelve when the wide arrangement fits, otherwise six. No allocation occurs; calls are reentrant.
 */
unsigned calc_keypad_phone_columns(unsigned width, unsigned minimum_key_width);

/**
 * @brief Locate a permanent six-column keypad cell in the twelve-column landscape arrangement.
 * @param column Original column, from zero to five.
 * @param row Original row, from zero to seven.
 * @param cell Required output receiving the new position; unchanged on failure.
 * @return True for a valid cell and output, otherwise false. The mapping preserves every cell exactly once,
 * keeps the numeric block together and places Enter at the bottom right. No ownership transfers or allocation occur.
 */
bool calc_keypad_phone_landscape_cell(unsigned column, unsigned row, calc_keypad_cell_t *cell);

#endif
