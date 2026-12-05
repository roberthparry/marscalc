/**
 * @file calc_key_families.c
 * @brief Pack ordered calculator function families into the responsive scientific-key area.
 *
 * Error functions and normal probability share one block, with forward functions above their inverses where
 * space permits. Lambert, gamma, complex, magnitude, integer and angular families retain their own order.
 * A bounded exact-cover search checks compact shapes against two-word cell masks, resolving the most constrained
 * family or cell first. Geometry plans are cached; subsequent resizing uses direct coordinate copies. This native
 * planner owns no GTK objects, allocates no heap storage, and never evaluates or parses calculator mathematics.
 */
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_key_families_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_constants_internal.h"

enum { CALC_FAMILIES = 9, CALC_FAMILY_KEYS = 6, CALC_FAMILY_CANDIDATES = 336, CALC_FAMILY_WORK = 500000 };

typedef struct {
    uint64_t low, high;
} calc_family_mask_t;

typedef struct {
    unsigned count;
    const unsigned *keys;
} calc_family_definition_t;

static const unsigned calc_probability_keys[] = {
    CALC_SHORTCUT_ERF, CALC_SHORTCUT_ERFC, CALC_SHORTCUT_ERFINV, CALC_SHORTCUT_ERFCINV,
    CALC_SHORTCUT_NORMAL_CDF, CALC_SHORTCUT_NORMAL_INV
};
static const unsigned calc_gamma_keys[] = {CALC_SHORTCUT_GAMMA, CALC_SHORTCUT_GAMMAINV, CALC_SHORTCUT_BETA};
static const unsigned calc_integer_keys[] = {CALC_SHORTCUT_MOD, CALC_SHORTCUT_GCD, CALC_SHORTCUT_LCM};
static const unsigned calc_lambert_keys[] = {CALC_SHORTCUT_XEXP, CALC_SHORTCUT_W0, CALC_SHORTCUT_WM1};
static const unsigned calc_complex_keys[] = {CALC_SHORTCUT_REAL, CALC_SHORTCUT_IMAG, CALC_SHORTCUT_CONJ};
static const unsigned calc_magnitude_keys[] = {CALC_SHORTCUT_ABS, CALC_SHORTCUT_ARG, CALC_SHORTCUT_HYPOT};
static const unsigned calc_angular_keys[] = {CALC_SHORTCUT_ATAN2, CALC_SHORTCUT_SINC};
static const unsigned calc_combinations_keys[] = {CALC_SHORTCUT_BINOMIAL};
static const unsigned calc_sign_keys[] = {CALC_SHORTCUT_SGN};

static const calc_family_definition_t calc_families[CALC_FAMILIES] = {
    [0] = {6, calc_probability_keys},
    [1] = {3, calc_gamma_keys},
    [2] = {3, calc_integer_keys},
    [3] = {3, calc_lambert_keys},
    [4] = {3, calc_complex_keys},
    [5] = {3, calc_magnitude_keys},
    [6] = {2, calc_angular_keys},
    [7] = {1, calc_combinations_keys},
    [8] = {1, calc_sign_keys},
};

typedef struct {
    unsigned count, penalty;
    uint8_t cells[CALC_FAMILY_KEYS];
} calc_family_shape_t;

/* Relative cells use a six-column stride; indices retain each family's mathematical order. */
static const calc_family_shape_t calc_shapes[] = {
    [ 0] = {1,  0, {0}},
    [ 1] = {2,  0, {0, 1}},
    [ 2] = {2,  1, {0, 6}},
    [ 3] = {3,  0, {0, 1, 2}},
    [ 4] = {3,  1, {0, 6, 12}},
    [ 5] = {3,  2, {0, 6, 7}},
    [ 6] = {3,  3, {0, 1, 7}},
    [ 7] = {3,  4, {1, 6, 7}},
    [ 8] = {4,  0, {0, 1, 6, 7}},
    [ 9] = {4, 12, {0, 1, 2, 3}},
    [10] = {4, 13, {0, 6, 12, 18}},
    [11] = {4, 16, {2, 6, 7, 8}},
    [12] = {4, 16, {0, 1, 2, 8}},
    [13] = {4, 16, {0, 6, 12, 13}},
    [14] = {4, 16, {1, 7, 12, 13}},
    [15] = {4, 18, {0, 1, 7, 8}},
    [16] = {4, 18, {1, 2, 6, 7}},
    [17] = {5,  0, {0, 1, 6, 12, 13}},
    [18] = {5,  1, {0, 1, 6, 2, 8}},
    [19] = {5, 20, {0, 1, 2, 3, 4}},
    [20] = {5, 21, {0, 6, 12, 18, 24}},
    [21] = {6,  0, {0, 1, 6, 7, 12, 13}},
    [22] = {6,  1, {0, 1, 6, 7, 2, 8}},
    [23] = {6, 24, {0, 1, 2, 3, 4, 5}},
    [24] = {6, 25, {0, 6, 12, 18, 24, 30}},
    [25] = {4, 16, {6, 7, 8, 2}},
};

typedef struct {
    calc_family_mask_t mask;
    unsigned score;
    uint8_t cells[CALC_FAMILY_KEYS];
} calc_family_candidate_t;

typedef struct {
    unsigned definition, count, keys[CALC_FAMILY_KEYS], candidates;
    calc_family_candidate_t choices[CALC_FAMILY_CANDIDATES];
} calc_family_t;

typedef struct {
    calc_family_t families[CALC_FAMILIES];
    unsigned count, work, selected[CALC_FAMILIES];
    calc_family_mask_t required;
} calc_family_search_t;

typedef struct {
    bool valid;
    calc_family_mask_t mask;
    calc_key_cell_t cells[CALC_SHORTCUT_KEYS];
} calc_family_cache_t;

static calc_family_cache_t calc_family_cache[CALC_KEYPAD_LEFT_LIMIT + 1][CALC_KEYPAD_TOP_LIMIT + 1];

static void calc_family_mark(calc_family_mask_t *mask, unsigned cell)
{
    if (cell < 64)
        mask->low |= UINT64_C(1) << cell;
    else
        mask->high |= UINT64_C(1) << (cell - 64);
}

static bool calc_family_overlaps(calc_family_mask_t first, calc_family_mask_t second)
{
    return (first.low & second.low) || (first.high & second.high);
}

static unsigned calc_family_distance(unsigned first, unsigned second, unsigned columns)
{
    return (unsigned)abs((int)(first % columns) - (int)(second % columns)) +
           (unsigned)abs((int)(first / columns) - (int)(second / columns));
}

static bool calc_family_candidate_before(const calc_family_candidate_t *a, const calc_family_candidate_t *b)
{
    if (a->score != b->score)
        return a->score < b->score;
    return memcmp(a->cells, b->cells, sizeof a->cells) < 0;
}

static void calc_family_sift(calc_family_candidate_t *choices, unsigned count, unsigned parent)
{
    for (unsigned child = parent * 2 + 1; child < count; child = parent * 2 + 1) {
        if (child + 1 < count && calc_family_candidate_before(&choices[child], &choices[child + 1]))
            ++child;
        if (!calc_family_candidate_before(&choices[parent], &choices[child]))
            return;
        calc_family_candidate_t swapped = choices[parent];
        choices[parent] = choices[child];
        choices[child] = swapped;
        parent = child;
    }
}

static void calc_family_sort(calc_family_t *family)
{
    for (unsigned start = family->candidates / 2; start; --start)
        calc_family_sift(family->choices, family->candidates, start - 1);
    for (unsigned end = family->candidates; end > 1; --end) {
        calc_family_candidate_t swapped = family->choices[0];
        family->choices[0] = family->choices[end - 1];
        family->choices[end - 1] = swapped;
        calc_family_sift(family->choices, end - 1, 0);
    }
}

static unsigned calc_family_score(unsigned family, unsigned column, unsigned row, calc_keypad_plan_t plan)
{
    unsigned top = plan.top_rows ? 1 : 0, side = plan.left_columns;
    static const unsigned preferred_row[CALC_FAMILIES] = {0, 0, 3, 7, 3, 4, 2, 2, 4};
    unsigned x = 0, y = top + preferred_row[family];
    if (family == 7)
        return (unsigned)abs((int)column - (int)(side + 4)) * 4 +
               (unsigned)abs((int)row - (int)(plan.top_rows + 2)) * 3;
    if (family == 1 || family == 5)
        x = side > 1 ? side - 2 : 0;
    else if (family == 3 || family == 6)
        x = side ? side - 1 : CALC_KEYPAD_COLUMNS - 2;
    if (!side)
        y = top + (plan.top_rows ? preferred_row[family] % plan.top_rows : 0);
    else if (family == 3)
        y = CALC_KEYPAD_ROWS + plan.top_rows - 1;
    return (unsigned)abs((int)column - (int)x) * 4 + (unsigned)abs((int)row - (int)y) * 3;
}

static bool calc_family_shape_order(const calc_family_t *family, const calc_family_candidate_t *candidate,
                                    unsigned columns)
{
    if (family->definition == 0 && family->count >= 3 &&
        calc_family_distance(candidate->cells[family->count - 2], candidate->cells[family->count - 1], columns) != 1)
        return false;
    if (family->definition == 0 && family->count >= 3 &&
        candidate->cells[family->count - 2] >= candidate->cells[family->count - 1])
        return false;
    if (family->definition == 0 && family->count >= 4 &&
        calc_family_distance(candidate->cells[0], candidate->cells[1], columns) != 1)
        return false;
    if ((family->definition == 1 || family->definition == 4 || family->definition == 5) && family->count >= 2 &&
        calc_family_distance(candidate->cells[0], candidate->cells[1], columns) != 1)
        return false;
    return true;
}

static bool calc_family_candidates(calc_family_t *family, calc_keypad_plan_t plan,
                                    const bool movable[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS])
{
    unsigned columns = CALC_KEYPAD_COLUMNS + plan.left_columns, rows = CALC_KEYPAD_ROWS + plan.top_rows;
    for (unsigned shape = 0; shape < sizeof calc_shapes / sizeof *calc_shapes; ++shape) {
        const calc_family_shape_t *pattern = &calc_shapes[shape];
        if (pattern->count != family->count)
            continue;
        for (unsigned row = 0; row < rows; ++row) {
            for (unsigned column = 0; column < columns; ++column) {
                calc_family_candidate_t candidate = {0};
                bool fits = true;
                for (unsigned i = 0; i < family->count; ++i) {
                    unsigned x = column + pattern->cells[i] % 6, y = row + pattern->cells[i] / 6;
                    if (x >= columns || y >= rows || !movable[y][x]) {
                        fits = false;
                        break;
                    }
                    candidate.cells[i] = (uint8_t)(y * columns + x);
                    calc_family_mark(&candidate.mask, candidate.cells[i]);
                }
                if (!fits || !calc_family_shape_order(family, &candidate, columns))
                    continue;
                if (family->candidates == CALC_FAMILY_CANDIDATES)
                    return false;
                candidate.score = pattern->penalty + calc_family_score(family->definition, column, row, plan);
                family->choices[family->candidates++] = candidate;
            }
        }
    }
    calc_family_sort(family);
    return family->candidates != 0;
}

static bool calc_family_has_cell(calc_family_mask_t mask, unsigned cell)
{
    return cell < 64 ? (mask.low >> cell) & 1 : (mask.high >> (cell - 64)) & 1;
}

static bool calc_family_search(calc_family_search_t *search, unsigned remaining, calc_family_mask_t used)
{
    if (!remaining)
        return true;
    unsigned covers[CALC_KEYPAD_COLUMNS * CALC_KEYPAD_ROWS + CALC_KEYPAD_EXTRA_KEYS] = {0};
    unsigned best = UINT_MAX, selected_family = UINT_MAX, selected_cell = UINT_MAX;
    for (unsigned f = 0; f < search->count; ++f) {
        if (!(remaining & (1u << f)))
            continue;
        const calc_family_t *family = &search->families[f];
        unsigned viable = 0;
        for (unsigned i = 0; i < family->candidates; ++i) {
            if (++search->work > CALC_FAMILY_WORK)
                return false;
            const calc_family_candidate_t *candidate = &family->choices[i];
            if (calc_family_overlaps(used, candidate->mask))
                continue;
            ++viable;
            for (unsigned key = 0; key < family->count; ++key)
                ++covers[candidate->cells[key]];
        }
        if (!viable)
            return false;
        if (viable < best) {
            best = viable;
            selected_family = f;
        }
    }
    /* Cell constraints expose isolated utility cells and narrow gaps before an incompatible group can fill them. */
    for (unsigned cell = 0; cell < sizeof covers / sizeof *covers; ++cell) {
        if (!calc_family_has_cell(search->required, cell) || calc_family_has_cell(used, cell))
            continue;
        if (!covers[cell])
            return false;
        if (covers[cell] < best) {
            best = covers[cell];
            selected_cell = cell;
        }
    }
    for (unsigned f = 0; f < search->count; ++f) {
        if (!(remaining & (1u << f)) || (selected_cell == UINT_MAX && f != selected_family))
            continue;
        const calc_family_t *family = &search->families[f];
        for (unsigned i = 0; i < family->candidates; ++i) {
            const calc_family_candidate_t *candidate = &family->choices[i];
            if (calc_family_overlaps(used, candidate->mask) ||
                (selected_cell != UINT_MAX && !calc_family_has_cell(candidate->mask, selected_cell)))
                continue;
            search->selected[f] = i;
            calc_family_mask_t next = {used.low | candidate->mask.low, used.high | candidate->mask.high};
            if (calc_family_search(search, remaining & ~(1u << f), next))
                return true;
            if (search->work > CALC_FAMILY_WORK)
                return false;
        }
    }
    return false;
}

/* Solve each cell mask once; all later transitions copy the cached coordinate plan. */
bool calc_key_families_plan(calc_keypad_plan_t plan,
                             const bool movable[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS],
                             calc_key_cell_t result[CALC_SHORTCUT_KEYS])
{
    unsigned extra = calc_keypad_extra_keys(plan);
    if (!extra || extra > CALC_KEYPAD_EXTRA_KEYS || !movable || !result)
        return false;
    unsigned columns = CALC_KEYPAD_COLUMNS + plan.left_columns, rows = CALC_KEYPAD_ROWS + plan.top_rows;
    calc_family_mask_t mask = {0};
    unsigned cells = 0;
    for (unsigned row = 0; row < rows; ++row)
        for (unsigned column = 0; column < columns; ++column)
            if (movable[row][column]) {
                calc_family_mark(&mask, row * columns + column);
                ++cells;
            }
    calc_family_cache_t *cache = &calc_family_cache[plan.left_columns][plan.top_rows];
    if (cache->valid && cache->mask.low == mask.low && cache->mask.high == mask.high) {
        memcpy(result, cache->cells, sizeof cache->cells);
        return true;
    }
    calc_family_search_t search = {.required = mask};
    unsigned required = 0;
    for (unsigned f = 0; f < CALC_FAMILIES; ++f) {
        calc_family_t *family = &search.families[search.count];
        family->definition = f;
        for (unsigned i = 0; i < calc_families[f].count; ++i) {
            unsigned key = calc_families[f].keys[i];
            unsigned position = key < 12 ? key : key + CALC_NAMED_CONSTANTS;
            if (position < extra)
                family->keys[family->count++] = key;
        }
        if (!family->count)
            continue;
        required += family->count;
        if (!calc_family_candidates(family, plan, movable))
            return false;
        ++search.count;
    }
    if (required != cells || !calc_family_search(&search, (1u << search.count) - 1, (calc_family_mask_t){0}))
        return false;
    calc_key_cell_t positions[CALC_SHORTCUT_KEYS];
    memset(positions, UINT8_MAX, sizeof positions);
    for (unsigned f = 0; f < search.count; ++f) {
        const calc_family_t *family = &search.families[f];
        const calc_family_candidate_t *candidate = &family->choices[search.selected[f]];
        for (unsigned i = 0; i < family->count; ++i)
            positions[family->keys[i]] = (calc_key_cell_t){candidate->cells[i] % columns, candidate->cells[i] / columns};
    }
    cache->valid = true;
    cache->mask = mask;
    memcpy(cache->cells, positions, sizeof positions);
    memcpy(result, positions, sizeof positions);
    return true;
}
