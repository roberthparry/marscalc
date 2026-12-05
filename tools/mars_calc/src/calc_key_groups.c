/**
 * @file calc_key_groups.c
 * @brief Connected calculator key families within the native responsive grid.
 *
 * RPN stack controls use one fixed six-key row. Exponential and root families use a bounded set of connected
 * two/three-cell patterns, selecting the nearest placement to the permanent function. Final ordering fixes
 * nth root below the power key. The geometry-only family planner then packs the remaining scientific keys
 * into ordered blocks, preserving roots, exponentials, constants and all fixed controls. Repositioning uses
 * a direct cell map, without reparenting widgets, parsing function names or changing numerical state.
 */
#include <limits.h>
#include <stdint.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_key_groups_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_key_families_internal.h"

typedef struct {
    unsigned column, row;
} calc_group_cell_t;

typedef struct {
    GtkWidget *cells[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS];
    unsigned columns, rows;
} calc_group_grid_t;

static void calc_group_position(GtkGrid *grid, GtkWidget *button, unsigned column, unsigned row)
{
    GtkLayoutManager *layout = gtk_widget_get_layout_manager(GTK_WIDGET(grid));
    GtkGridLayoutChild *cell = GTK_GRID_LAYOUT_CHILD(gtk_layout_manager_get_layout_child(layout, button));
    gtk_grid_layout_child_set_column(cell, (int)column);
    gtk_grid_layout_child_set_row(cell, (int)row);
}

/* Capture each role directly from the original grid, independently of mode-specific labels. */
void calc_key_groups_init(GtkGrid *grid, GtkWidget *stack_inspect, calc_key_groups_t *groups)
{
    static const struct { int column, row; } stack_cells[] = {
        [0] = {0, 0},
        [1] = {1, 0},
        [2] = {3, 2},
        [3] = {4, 2},
        [4] = {4, 1},
        [5] = {5, 1},
    };
    for (unsigned i = 0; i < G_N_ELEMENTS(stack_cells); ++i)
        groups->stack[i] = gtk_grid_get_child_at(grid, stack_cells[i].column, stack_cells[i].row);
    groups->stack[4] = stack_inspect;
    groups->memory[0] = gtk_grid_get_child_at(grid, 2, 0);
    groups->memory[1] = gtk_grid_get_child_at(grid, 3, 0);
    groups->clear = gtk_grid_get_child_at(grid, 4, 0);
    groups->copy = gtk_grid_get_child_at(grid, 5, 0);
    groups->square_root = gtk_grid_get_child_at(grid, 5, 3);
    groups->exponential = gtk_grid_get_child_at(grid, 0, 5);
}

/* Keep RPN's stack operations contiguous without changing their callbacks or the numeric keypad. */
void calc_key_groups_stack(GtkGrid *grid, const calc_key_groups_t *groups, calc_keypad_plan_t plan, bool rpn)
{
    if (!rpn)
        return;
    for (unsigned i = 0; i < G_N_ELEMENTS(groups->stack); ++i)
        calc_group_position(grid, groups->stack[i], plan.left_columns + i, 0);
    for (unsigned i = 0; i < G_N_ELEMENTS(groups->memory); ++i)
        calc_group_position(grid, groups->memory[i], plan.left_columns + 4 + i, plan.top_rows + 1);
    calc_group_position(grid, groups->clear, plan.left_columns + 3, plan.top_rows + 2);
    calc_group_position(grid, groups->copy, plan.left_columns + 4, plan.top_rows + 2);
}

static unsigned calc_group_distance(unsigned column, unsigned row, int anchor_column, int anchor_row)
{
    return (unsigned)ABS((int)column - anchor_column) * CALC_KEYPAD_COMFORT_WIDTH +
           (unsigned)ABS((int)row - anchor_row) * CALC_KEYPAD_COMFORT_HEIGHT;
}

static bool calc_group_find(const bool available[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS],
                            const bool occupied[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS],
                            unsigned columns, unsigned rows, unsigned count, int anchor_column, int anchor_row,
                            calc_group_cell_t result[3])
{
    static const struct { unsigned count; uint8_t column[3], row[3]; } patterns[] = {
        [0] = {2, {0, 1, 0}, {0, 0, 0}},
        [1] = {2, {0, 0, 0}, {0, 1, 0}},
        [2] = {3, {0, 1, 2}, {0, 0, 0}},
        [3] = {3, {0, 0, 0}, {0, 1, 2}},
        [4] = {3, {0, 1, 0}, {0, 0, 1}},
        [5] = {3, {0, 1, 1}, {0, 0, 1}},
        [6] = {3, {0, 0, 1}, {0, 1, 1}},
        [7] = {3, {1, 0, 1}, {0, 1, 1}},
    };
    unsigned best = UINT_MAX;
    for (unsigned row = 0; row < rows; ++row) {
        for (unsigned column = 0; column < columns; ++column) {
            for (unsigned p = 0; p < G_N_ELEMENTS(patterns); ++p) {
                if (patterns[p].count != count)
                    continue;
                calc_group_cell_t cells[3];
                unsigned total = 0;
                bool fits = true;
                for (unsigned i = 0; i < count; ++i) {
                    unsigned x = column + patterns[p].column[i], y = row + patterns[p].row[i];
                    if (x >= columns || y >= rows || !available[y][x] || occupied[y][x]) {
                        fits = false;
                        break;
                    }
                    cells[i] = (calc_group_cell_t){x, y};
                    total += calc_group_distance(x, y, anchor_column, anchor_row);
                }
                if (!fits)
                    continue;
                for (unsigned anchor = 0; anchor < count; ++anchor) {
                    bool adjacent = true;
                    for (unsigned i = 0; i < count; ++i)
                        if (i != anchor)
                            adjacent = adjacent && ABS((int)cells[i].column - (int)cells[anchor].column) +
                                                   ABS((int)cells[i].row - (int)cells[anchor].row) == 1;
                    unsigned score = calc_group_distance(cells[anchor].column, cells[anchor].row,
                                                         anchor_column, anchor_row) * 100 + total;
                    if (!adjacent || score >= best)
                        continue;
                    best = score;
                    result[0] = cells[anchor];
                    unsigned at = 1;
                    for (unsigned i = 0; i < count; ++i)
                        if (i != anchor)
                            result[at++] = cells[i];
                }
            }
        }
    }
    return best != UINT_MAX;
}

static void calc_group_apply(GtkGrid *grid, GtkWidget *const buttons[], unsigned count,
                             const calc_group_cell_t cells[3],
                             bool occupied[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS])
{
    for (unsigned i = 0; i < count; ++i) {
        calc_group_position(grid, buttons[i], cells[i].column, cells[i].row);
        occupied[cells[i].row][cells[i].column] = true;
    }
}

/* Preserve the original anchors where adjacency permits, otherwise move the family together. */
void calc_key_groups_functions(GtkGrid *grid, const calc_key_groups_t *groups, GtkWidget *const shortcuts[],
                               const bool available[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS],
                               bool occupied[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS],
                               unsigned columns, unsigned rows)
{
    calc_group_cell_t cells[3];
    int column, row;
    gtk_grid_query_child(grid, groups->exponential, &column, &row, NULL, NULL);
    bool found = calc_group_find(available, occupied, columns, rows, 2, column, row, cells);
    g_assert(found);
    GtkWidget *exponentials[] = {groups->exponential, shortcuts[0]};
    calc_group_apply(grid, exponentials, G_N_ELEMENTS(exponentials), cells, occupied);
    gtk_grid_query_child(grid, groups->square_root, &column, &row, NULL, NULL);
    found = calc_group_find(available, occupied, columns, rows, 3, column, row, cells);
    g_assert(found);
    GtkWidget *roots[] = {groups->square_root, shortcuts[1], shortcuts[2]};
    calc_group_apply(grid, roots, G_N_ELEMENTS(roots), cells, occupied);
}

static void calc_group_swap(GtkGrid *grid, calc_group_grid_t *cells, GtkWidget *button, unsigned column, unsigned row)
{
    GtkWidget *other = cells->cells[row][column];
    g_assert(other);
    if (other == button)
        return;
    int old_column, old_row;
    gtk_grid_query_child(grid, button, &old_column, &old_row, NULL, NULL);
    calc_group_position(grid, button, column, row);
    calc_group_position(grid, other, (unsigned)old_column, (unsigned)old_row);
    cells->cells[row][column] = button;
    cells->cells[old_row][old_column] = other;
}

static void calc_group_root_components(GtkGrid *grid, calc_group_grid_t *cells, const calc_key_groups_t *groups,
                                       GtkWidget *const shortcuts[])
{
    GtkWidget *real = shortcuts[CALC_SHORTCUT_REAL], *imaginary = shortcuts[CALC_SHORTCUT_IMAG];
    GtkWidget *cube_root = shortcuts[CALC_SHORTCUT_CBRT];
    int real_column, real_row, imaginary_column, imaginary_row, root_column, root_row, cube_column, cube_row;

    if (!gtk_widget_get_visible(real) || !gtk_widget_get_visible(imaginary))
        return;
    gtk_grid_query_child(grid, real, &real_column, &real_row, NULL, NULL);
    gtk_grid_query_child(grid, imaginary, &imaginary_column, &imaginary_row, NULL, NULL);
    gtk_grid_query_child(grid, groups->square_root, &root_column, &root_row, NULL, NULL);
    gtk_grid_query_child(grid, cube_root, &cube_column, &cube_row, NULL, NULL);
    if (real_column + 1 != cube_column || real_row != cube_row || imaginary_column != real_column ||
        imaginary_row != real_row + 1 || root_column != cube_column || root_row != imaginary_row)
        return;

    /* Turn neighbouring vertical families into sqrt/cbrt above Re/Im, retaining every other cell. */
    calc_group_swap(grid, cells, groups->square_root, (unsigned)real_column, (unsigned)real_row);
    calc_group_swap(grid, cells, imaginary, (unsigned)root_column, (unsigned)root_row);
}

/* Apply explicit key positions after grouping, without disturbing fixed controls or arithmetic. */
void calc_key_groups_order(GtkGrid *grid, const calc_key_groups_t *groups, GtkWidget *const shortcuts[],
                           calc_keypad_plan_t plan)
{
    calc_group_grid_t cells = {.columns = CALC_KEYPAD_COLUMNS + plan.left_columns,
                              .rows = CALC_KEYPAD_ROWS + plan.top_rows};
    /* Snapshot visible positions once: hidden widgets may share cells. */
    for (GtkWidget *child = gtk_widget_get_first_child(GTK_WIDGET(grid)); child;
         child = gtk_widget_get_next_sibling(child)) {
        if (!gtk_widget_get_visible(child))
            continue;
        int column, row;
        gtk_grid_query_child(grid, child, &column, &row, NULL, NULL);
        g_assert(column >= 0 && (unsigned)column < cells.columns && row >= 0 && (unsigned)row < cells.rows);
        cells.cells[row][column] = child;
    }
    if (gtk_widget_get_visible(shortcuts[CALC_SHORTCUT_GAMMA])) {
        unsigned column = plan.left_columns ? plan.left_columns - 1 : 0;
        unsigned row = plan.left_columns ? 0 : 1;
        GtkWidget *target = cells.cells[row][column];
        if (target == groups->square_root || target == groups->exponential ||
            target == shortcuts[0] || target == shortcuts[1] || target == shortcuts[2]) {
            int gamma_column, gamma_row;
            gtk_grid_query_child(grid, shortcuts[CALC_SHORTCUT_GAMMA], &gamma_column, &gamma_row, NULL, NULL);
            column = (unsigned)gamma_column;
            row = (unsigned)gamma_row;
        }
        calc_group_swap(grid, &cells, groups->copy, column, row);
    }
    calc_group_swap(grid, &cells, shortcuts[2], plan.left_columns + 5, plan.top_rows + 3);
    bool movable[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS] = {{false}};
    for (unsigned row = 0; row < cells.rows; ++row)
        for (unsigned column = 0; column < cells.columns; ++column) {
            GtkWidget *button = cells.cells[row][column];
            movable[row][column] = button && button != groups->square_root && button != groups->exponential &&
                                   button != shortcuts[0] && button != shortcuts[1] && button != shortcuts[2] &&
                                   g_object_get_data(G_OBJECT(button), "calc-function");
        }
    calc_key_cell_t placement[CALC_SHORTCUT_KEYS];
    if (!calc_key_families_plan(plan, movable, placement)) {
        g_printerr("Calculator family layout could not fit %u left, %u above\n", plan.left_columns, plan.top_rows);
        return;
    }
    for (unsigned i = 3; i < CALC_SHORTCUT_KEYS; ++i)
        if (placement[i].column != UINT8_MAX)
            calc_group_swap(grid, &cells, shortcuts[i], placement[i].column, placement[i].row);
    calc_group_root_components(grid, &cells, groups, shortcuts);
}
