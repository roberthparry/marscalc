/**
 * @file calc_layout.c
 * @brief Bounded geometry selection for scientific keypad extensions in both directions.
 *
 * Examines fifteen possible placements of prioritised scientific functions and symbolic constants.
 * Candidates must preserve comfortable button dimensions; the selection then favours the largest
 * minimum width/height ratio. Additions go left and above, keeping Enter at the bottom right. A small
 * hysteresis prevents repeated orientation changes near a resize boundary.
 * This native planner has no GTK, persistence or mathematical dependencies.
 * Phone geometry also preserves the permanent keypad while moving its numeric block beside the scientific controls.
 */
#include <stdint.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_layout_internal.h"

static uint64_t calc_layout_score(unsigned width, unsigned height, calc_keypad_plan_t plan)
{
    unsigned columns = CALC_KEYPAD_COLUMNS + plan.left_columns, rows = CALC_KEYPAD_ROWS + plan.top_rows;
    unsigned gaps_x = (columns - 1) * CALC_KEYPAD_COLUMN_GAP, gaps_y = (rows - 1) * CALC_KEYPAD_ROW_GAP;
    if (width < columns * CALC_KEYPAD_COMFORT_WIDTH + gaps_x ||
        height < rows * CALC_KEYPAD_COMFORT_HEIGHT + gaps_y)
        return 0;
    uint64_t horizontal = (uint64_t)((width - gaps_x) / columns) * CALC_KEYPAD_COMFORT_HEIGHT;
    uint64_t vertical = (uint64_t)((height - gaps_y) / rows) * CALC_KEYPAD_COMFORT_WIDTH;
    return horizontal < vertical ? horizontal : vertical;
}

/* Count the additional single-cell buttons in a uniform rectangular keypad. */
unsigned calc_keypad_extra_keys(calc_keypad_plan_t plan)
{
    if (plan.left_columns > CALC_KEYPAD_LEFT_LIMIT || plan.top_rows > CALC_KEYPAD_TOP_LIMIT)
        return 0;
    return plan.left_columns * (CALC_KEYPAD_ROWS + plan.top_rows) + CALC_KEYPAD_COLUMNS * plan.top_rows;
}

/* A fixed fifteen-candidate comparison selects geometry without allocating or touching calculator values. */
calc_keypad_plan_t calc_keypad_plan(unsigned width, unsigned height, calc_keypad_plan_t previous)
{
    static const calc_keypad_plan_t candidates[] = {
        [ 0] = {0, 0},
        [ 1] = {1, 0},
        [ 2] = {0, 1},
        [ 3] = {2, 0},
        [ 4] = {1, 1},
        [ 5] = {0, 2},
        [ 6] = {3, 0},
        [ 7] = {2, 1},
        [ 8] = {1, 2},
        [ 9] = {0, 3},
        [10] = {0, 4},
        [11] = {1, 3},
        [12] = {0, 5},
        [13] = {2, 2},
        [14] = {4, 0},
    };
    calc_keypad_plan_t best = {0};
    uint64_t best_score = 0;
    unsigned groups = 0;
    for (unsigned i = 1; i < sizeof candidates / sizeof *candidates; ++i) {
        unsigned count = calc_keypad_extra_keys(candidates[i]);
        if (count > CALC_KEYPAD_EXTRA_KEYS)
            continue;
        uint64_t score = calc_layout_score(width, height, candidates[i]);
        if (score && (count > groups || (count == groups && score > best_score))) {
            best = candidates[i];
            groups = count;
            best_score = score;
        }
    }
    if (previous.left_columns <= CALC_KEYPAD_LEFT_LIMIT && previous.top_rows <= CALC_KEYPAD_TOP_LIMIT &&
        calc_keypad_extra_keys(previous) == groups) {
        uint64_t score = calc_layout_score(width, height, previous);
        if (score && best_score * 100 < score * 108)
            return previous;
    }
    return best;
}

/* The measured key minimum determines whether all twelve phone columns fit. */
unsigned calc_keypad_phone_columns(unsigned width, unsigned minimum_key_width)
{
    uint64_t required = (uint64_t)minimum_key_width * CALC_PHONE_KEYPAD_COLUMNS +
                        (CALC_PHONE_KEYPAD_COLUMNS - 1) * CALC_PHONE_KEYPAD_GAP;
    return minimum_key_width && width >= required ? CALC_PHONE_KEYPAD_COLUMNS : CALC_KEYPAD_COLUMNS;
}

/* Reflow the permanent cells, keeping digits and their neighbouring arithmetic keys in four-row blocks. */
bool calc_keypad_phone_landscape_cell(unsigned column, unsigned row, calc_keypad_cell_t *cell)
{
    static const calc_keypad_cell_t cells[] = {
        [ 0] = { 0, 0},
        [ 1] = { 1, 0},
        [ 2] = { 2, 0},
        [ 3] = { 3, 0},
        [ 4] = { 4, 0},
        [ 5] = { 5, 0},
        [ 6] = { 0, 1},
        [ 7] = { 1, 1},
        [ 8] = { 2, 1},
        [ 9] = { 3, 1},
        [10] = { 4, 1},
        [11] = { 5, 1},
        [12] = { 0, 2},
        [13] = { 1, 2},
        [14] = { 2, 2},
        [15] = { 3, 3},
        [16] = { 4, 3},
        [17] = { 5, 3},
        [18] = { 3, 2},
        [19] = { 6, 0},
        [20] = { 7, 0},
        [21] = { 8, 0},
        [22] = { 9, 0},
        [23] = {10, 0},
        [24] = { 4, 2},
        [25] = { 6, 1},
        [26] = { 7, 1},
        [27] = { 8, 1},
        [28] = { 9, 1},
        [29] = {10, 1},
        [30] = { 5, 2},
        [31] = { 6, 2},
        [32] = { 7, 2},
        [33] = { 8, 2},
        [34] = { 9, 2},
        [35] = {10, 2},
        [36] = { 0, 3},
        [37] = { 6, 3},
        [38] = { 7, 3},
        [39] = { 8, 3},
        [40] = { 9, 3},
        [41] = {11, 0},
        [42] = { 1, 3},
        [43] = { 2, 3},
        [44] = {11, 2},
        [45] = {10, 3},
        [46] = {11, 1},
        [47] = {11, 3},
    };
    if (!cell || column >= CALC_KEYPAD_COLUMNS || row >= CALC_KEYPAD_ROWS) return false;
    *cell = cells[row * CALC_KEYPAD_COLUMNS + column];
    return true;
}
