/**
 * @file calc_layout.c
 * @brief Bounded geometry selection for scientific keypad extensions in both directions.
 *
 * Examines fifteen possible placements of prioritised scientific functions and symbolic constants.
 * Candidates must preserve comfortable button dimensions; the selection then favours the largest
 * minimum width/height ratio. Additions go left and above, keeping Enter at the bottom right. A small
 * hysteresis prevents repeated orientation changes near a resize boundary.
 * This native planner has no GTK, persistence or mathematical dependencies.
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
