/**
 * @file calc_shortcuts.c
 * @brief Uniform native keypad expansion to the left and above the permanent calculator keys.
 *
 * The geometry planner fits prioritised functions and constants into additional single-cell positions.
 * Every control shares one homogeneous grid. Inv and Hyp stay directly above sine and cosine, and Enter
 * remains at the bottom right. Extra rows precede the modifier row so its controls stay with the mathematical keys.
 * Allocation observes space left by the display without polling. Widgets are never reparented during
 * resizing; callbacks reuse existing numerical routes and chooser exclusions use static hashes.
 * Phone windows reflow the permanent grid into six or twelve columns before measuring their new viewport.
 */
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_shortcuts_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_keypad_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_layout_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_constants_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_help_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_key_groups_internal.h"

enum { CALC_PERMANENT_WIDGETS = 49 };

typedef struct _calc_shortcuts_t {
    GtkWidget parent;
    GtkGrid *keypad;
    GtkWidget *chooser, *buttons[CALC_KEYPAD_EXTRA_KEYS], *main_constants[3];
    struct { GtkWidget *widget; int column, row; } permanent[CALC_PERMANENT_WIDGETS];
    unsigned permanent_count;
    unsigned phone_columns;
    calc_function_selected_fn selected;
    calc_constant_selected_fn constant_selected;
    void *context;
    calc_keypad_plan_t plan;
    calc_key_groups_t groups;
    bool rpn, layout_dirty, phone;
} calc_shortcuts_t;

static gpointer calc_shortcuts_parent_class;

static int calc_shortcuts_key_minimum(calc_shortcuts_t *shortcuts, GtkOrientation orientation)
{
    int minimum = 0;
    for (unsigned i = 0; i < shortcuts->permanent_count; ++i) {
        int value;
        gtk_widget_measure(shortcuts->permanent[i].widget, orientation, -1, &value, NULL, NULL, NULL);
        minimum = MAX(minimum, value);
    }
    return minimum;
}

static void calc_shortcut_clicked(GtkButton *button, gpointer data)
{
    calc_shortcuts_t *shortcuts = data;
    const calc_function_t *function = g_object_get_data(G_OBJECT(button), "calc-function");
    if (function)
        shortcuts->selected(shortcuts->context, function, function->minimum_arity);
    else {
        const calc_named_constant_t *constant = g_object_get_data(G_OBJECT(button), "calc-constant");
        shortcuts->constant_selected(shortcuts->context, constant->name);
    }
}

static void calc_shortcuts_position(calc_shortcuts_t *shortcuts, GtkWidget *button, unsigned column, unsigned row)
{
    GtkLayoutManager *layout = gtk_widget_get_layout_manager(GTK_WIDGET(shortcuts->keypad));
    GtkGridLayoutChild *cell = GTK_GRID_LAYOUT_CHILD(gtk_layout_manager_get_layout_child(layout, button));
    gtk_grid_layout_child_set_column(cell, (int)column);
    gtk_grid_layout_child_set_row(cell, (int)row);
}

static void calc_shortcuts_constants(calc_shortcuts_t *shortcuts, calc_keypad_plan_t plan, unsigned count,
                                     bool occupied[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS])
{
    unsigned total = 3 + MIN(CALC_NAMED_CONSTANTS, count - 12);
    unsigned columns = plan.left_columns ? MIN(2, plan.left_columns) : 4;
    unsigned rows = (total + columns - 1) / columns;
    unsigned start = plan.left_columns ? CALC_KEYPAD_ROWS + plan.top_rows - rows : 1 + plan.top_rows - rows;
    for (unsigned i = 0; i < total; ++i) {
        unsigned column = i % columns, row = start + i / columns;
        GtkWidget *button = i < 3 ? shortcuts->main_constants[i] : shortcuts->buttons[12 + i - 3];
        calc_shortcuts_position(shortcuts, button, column, row);
        occupied[row][column] = true;
    }
}

static void calc_shortcuts_place(calc_shortcuts_t *shortcuts, unsigned width, unsigned height)
{
    if (shortcuts->phone) {
        unsigned columns = shortcuts->phone_columns;
        if (!shortcuts->layout_dirty) return;
        for (unsigned i = 0; i < shortcuts->permanent_count; ++i)
            calc_shortcuts_position(shortcuts, shortcuts->permanent[i].widget,
                (unsigned)shortcuts->permanent[i].column, (unsigned)shortcuts->permanent[i].row);
        calc_key_groups_stack(shortcuts->keypad, &shortcuts->groups, (calc_keypad_plan_t){0}, shortcuts->rpn);
        if (columns == CALC_PHONE_KEYPAD_COLUMNS) {
            for (unsigned i = 0; i < shortcuts->permanent_count; ++i) {
                int column, row;
                calc_keypad_cell_t cell;
                gtk_grid_query_child(shortcuts->keypad, shortcuts->permanent[i].widget, &column, &row, NULL, NULL);
                if (column >= 0 && row >= 0 &&
                    calc_keypad_phone_landscape_cell((unsigned)column, (unsigned)row, &cell))
                    calc_shortcuts_position(shortcuts, shortcuts->permanent[i].widget, cell.column, cell.row);
            }
        }
        for (unsigned i = 0; i < CALC_KEYPAD_EXTRA_KEYS; ++i)
            gtk_widget_set_visible(shortcuts->buttons[i], false);
        calc_chooser_set_shortcuts(shortcuts->chooser, 0);
        calc_help_set_extra_keys(g_object_get_data(G_OBJECT(shortcuts->keypad), "calc-help"), 0);
        shortcuts->phone_columns = columns;
        shortcuts->layout_dirty = false;
        return;
    }
    calc_keypad_plan_t next = calc_keypad_plan(width, height, shortcuts->plan);
    if (next.left_columns == shortcuts->plan.left_columns && next.top_rows == shortcuts->plan.top_rows &&
        !shortcuts->layout_dirty)
        return;
    GtkLayoutManager *layout = gtk_widget_get_layout_manager(GTK_WIDGET(shortcuts->keypad));
    for (unsigned i = 0; i < shortcuts->permanent_count; ++i) {
        GtkGridLayoutChild *cell = GTK_GRID_LAYOUT_CHILD(gtk_layout_manager_get_layout_child(layout,
                                                                                          shortcuts->permanent[i].widget));
        int row = shortcuts->permanent[i].row;
        gtk_grid_layout_child_set_column(cell, shortcuts->permanent[i].column + (int)next.left_columns);
        gtk_grid_layout_child_set_row(cell, row + (row >= 1 ? (int)next.top_rows : 0));
    }
    calc_key_groups_stack(shortcuts->keypad, &shortcuts->groups, next, shortcuts->rpn);
    unsigned used = 3, columns = CALC_KEYPAD_COLUMNS + next.left_columns, rows = CALC_KEYPAD_ROWS + next.top_rows;
    unsigned count = calc_keypad_extra_keys(next);
    bool grouped = count > 12;
    bool occupied[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS] = {{false}};
    bool available[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS] = {{false}};
    if (grouped)
        calc_shortcuts_constants(shortcuts, next, count, occupied);
    for (unsigned i = 0; i < CALC_KEYPAD_EXTRA_KEYS; ++i)
        gtk_widget_set_visible(shortcuts->buttons[i], i < count);
    for (unsigned row = 0; row < rows; ++row) {
        for (unsigned column = 0; column < columns; ++column) {
            bool extra = column < next.left_columns || (row >= 1 && row < 1 + next.top_rows);
            bool freed = grouped && ((row == 6 + next.top_rows && column == next.left_columns) ||
                         (row == 7 + next.top_rows && (column == next.left_columns || column == 1 + next.left_columns)));
            bool function = count && ((row == 3 + next.top_rows && column == 5 + next.left_columns) ||
                                     (row == 5 + next.top_rows && column == next.left_columns));
            available[row][column] = extra || freed || function;
        }
    }
    if (count)
        calc_key_groups_functions(shortcuts->keypad, &shortcuts->groups, shortcuts->buttons,
                                   available, occupied, columns, rows);
    /* Fill remaining single cells after reserving mathematical families. */
    for (unsigned row = 0; row < rows; ++row) {
        for (unsigned column = 0; column < columns; ++column) {
            if (!available[row][column] || occupied[row][column])
                continue;
            if (used == 12)
                used += CALC_NAMED_CONSTANTS;
            GtkWidget *button = shortcuts->buttons[used++];
            calc_shortcuts_position(shortcuts, button, column, row);
        }
    }
    if (count) {
        GtkWidget *functions[CALC_SHORTCUT_KEYS];
        for (unsigned i = 0; i < CALC_SHORTCUT_KEYS; ++i)
            functions[i] = calc_shortcuts_button(shortcuts->keypad, i);
        calc_key_groups_order(shortcuts->keypad, &shortcuts->groups, functions, next);
    }
    shortcuts->plan = next;
    shortcuts->layout_dirty = false;
    calc_help_set_extra_keys(g_object_get_data(G_OBJECT(shortcuts->keypad), "calc-help"), count);
    calc_chooser_set_shortcuts(shortcuts->chooser, count);
}

static void calc_shortcuts_measure(GtkWidget *widget, GtkOrientation orientation, int for_size, int *minimum,
                                  int *natural, int *minimum_baseline, int *natural_baseline)
{
    calc_shortcuts_t *shortcuts = (calc_shortcuts_t *)widget;
    int minimum_cell = 0, natural_cell = 0;
    /* The permanent minimum depends on each key, independently of its current row or column. */
    for (unsigned i = 0; i < shortcuts->permanent_count; ++i) {
        int child_minimum, child_natural;
        gtk_widget_measure(shortcuts->permanent[i].widget, orientation, -1,
                            &child_minimum, &child_natural, NULL, NULL);
        minimum_cell = MAX(minimum_cell, child_minimum);
        natural_cell = MAX(natural_cell, child_natural);
    }
    (void)for_size;
    int base = orientation == GTK_ORIENTATION_HORIZONTAL ? CALC_KEYPAD_COLUMNS : CALC_KEYPAD_ROWS;
    if (shortcuts->phone)
        base = orientation == GTK_ORIENTATION_HORIZONTAL ? (int)shortcuts->phone_columns :
               shortcuts->phone_columns == CALC_PHONE_KEYPAD_COLUMNS ? CALC_PHONE_KEYPAD_ROWS : CALC_KEYPAD_ROWS;
    int gap = shortcuts->phone ? CALC_PHONE_KEYPAD_GAP :
              orientation == GTK_ORIENTATION_HORIZONTAL ? CALC_KEYPAD_COLUMN_GAP : CALC_KEYPAD_ROW_GAP;
    int required = minimum_cell * base + (base - 1) * gap;
    if (minimum)
        *minimum = required;
    if (natural)
        *natural = MAX(required, natural_cell * base + (base - 1) * gap);
    if (minimum_baseline)
        *minimum_baseline = -1;
    if (natural_baseline)
        *natural_baseline = -1;
}

static void calc_shortcuts_allocate(GtkWidget *widget, int width, int height, int baseline)
{
    calc_shortcuts_t *shortcuts = (calc_shortcuts_t *)widget;
    calc_shortcuts_place(shortcuts, (unsigned)MAX(0, width), (unsigned)MAX(0, height));
    gtk_widget_allocate(GTK_WIDGET(shortcuts->keypad), width, height, baseline, NULL);
}

static void calc_shortcuts_snapshot(GtkWidget *widget, GtkSnapshot *snapshot)
{
    calc_shortcuts_t *shortcuts = (calc_shortcuts_t *)widget;
    gtk_widget_snapshot_child(widget, GTK_WIDGET(shortcuts->keypad), snapshot);
}

static void calc_shortcuts_dispose(GObject *object)
{
    calc_shortcuts_t *shortcuts = (calc_shortcuts_t *)object;
    if (shortcuts->keypad) {
        g_object_set_data(G_OBJECT(shortcuts->keypad), "calc-shortcuts", NULL);
        gtk_widget_unparent(GTK_WIDGET(shortcuts->keypad));
        shortcuts->keypad = NULL;
    }
    G_OBJECT_CLASS(calc_shortcuts_parent_class)->dispose(object);
}

static void calc_shortcuts_class_init(gpointer klass, gpointer data)
{
    (void)data;
    calc_shortcuts_parent_class = g_type_class_peek_parent(klass);
    G_OBJECT_CLASS(klass)->dispose = calc_shortcuts_dispose;
    GtkWidgetClass *widget = GTK_WIDGET_CLASS(klass);
    widget->measure = calc_shortcuts_measure;
    widget->size_allocate = calc_shortcuts_allocate;
    widget->snapshot = calc_shortcuts_snapshot;
    gtk_widget_class_set_css_name(widget, "calc-keypad");
}

static GType calc_shortcuts_type(void)
{
    static gsize type;
    if (g_once_init_enter(&type)) {
        const GTypeInfo info = {.class_size = sizeof(GtkWidgetClass), .class_init = calc_shortcuts_class_init,
                                .instance_size = sizeof(calc_shortcuts_t)};
        GType registered = g_type_register_static(GTK_TYPE_WIDGET, "MarsCalcKeypad", &info, 0);
        g_once_init_leave(&type, registered);
    }
    return (GType)type;
}

/* Parent one uniform grid and add optional widgets without separate row or utility grids. */
GtkWidget *calc_shortcuts_wrap(GtkGrid *keypad, GtkWidget *stack_inspect, GtkWidget *chooser, calc_function_selected_fn selected,
                               calc_constant_selected_fn constant_selected, void *context)
{
    calc_shortcuts_t *shortcuts = g_object_new(calc_shortcuts_type(), NULL);
    shortcuts->keypad = keypad;
    shortcuts->chooser = chooser;
    shortcuts->selected = selected;
    shortcuts->constant_selected = constant_selected;
    shortcuts->context = context;
    shortcuts->layout_dirty = true;
    calc_key_groups_init(keypad, stack_inspect, &shortcuts->groups);
    gtk_widget_set_vexpand(GTK_WIDGET(shortcuts), true);
    gtk_widget_set_hexpand(GTK_WIDGET(shortcuts), true);
    gtk_widget_set_parent(GTK_WIDGET(keypad), GTK_WIDGET(shortcuts));
    shortcuts->main_constants[0] = gtk_grid_get_child_at(keypad, 0, 6);
    shortcuts->main_constants[1] = gtk_grid_get_child_at(keypad, 1, 7);
    shortcuts->main_constants[2] = gtk_grid_get_child_at(keypad, 0, 7);
    for (GtkWidget *child = gtk_widget_get_first_child(GTK_WIDGET(keypad)); child;
         child = gtk_widget_get_next_sibling(child)) {
        unsigned i = shortcuts->permanent_count++;
        g_assert(i < CALC_PERMANENT_WIDGETS);
        shortcuts->permanent[i].widget = child;
        gtk_grid_query_child(keypad, child, &shortcuts->permanent[i].column, &shortcuts->permanent[i].row, NULL, NULL);
    }
    for (unsigned i = 0; i < CALC_KEYPAD_EXTRA_KEYS; ++i) {
        bool constant = i >= 12 && i < 12 + CALC_NAMED_CONSTANTS;
        const calc_named_constant_t *description = constant ? calc_constant_at(i - 12) : NULL;
        const calc_key_t *key = constant ? NULL : calc_keypad_shortcut(i < 12 ? i : i - CALC_NAMED_CONSTANTS);
        GtkWidget *button = shortcuts->buttons[i] = gtk_button_new_with_label(constant ? description->symbol : key->label);
        gtk_widget_add_css_class(button, "key");
        gtk_widget_add_css_class(button, constant ? "digit" : "function");
        gtk_widget_set_hexpand(button, true);
        gtk_widget_set_vexpand(button, true);
        if (constant) {
            calc_header_tooltip(button, description->description);
            g_object_set_data(G_OBJECT(button), "calc-constant", (gpointer)description);
        } else {
            const calc_function_t *function = calc_function_find(key->operation);
            calc_header_tooltip(button, function->signature);
            g_object_set_data(G_OBJECT(button), "calc-function", (gpointer)function);
        }
        g_signal_connect(button, "clicked", G_CALLBACK(calc_shortcut_clicked), shortcuts);
        gtk_grid_attach(keypad, button, 0, 0, 1, 1);
        gtk_widget_set_visible(button, false);
    }
    g_object_set_data(G_OBJECT(keypad), "calc-shortcuts", shortcuts);
    return GTK_WIDGET(shortcuts);
}

/* Match operand captions and stack-control visibility to the active entry convention. */
void calc_shortcuts_set_mode(GtkGrid *keypad, bool rpn)
{
    GtkWidget *button = calc_shortcuts_button(keypad, CALC_SHORTCUT_ROOT);
    if (button)
        gtk_button_set_label(GTK_BUTTON(button), rpn ? "ˣ√y" : "ⁿ√x");
    calc_shortcuts_t *shortcuts = keypad ? g_object_get_data(G_OBJECT(keypad), "calc-shortcuts") : NULL;
    if (shortcuts && shortcuts->rpn != rpn) {
        shortcuts->rpn = rpn;
        shortcuts->layout_dirty = true;
        gtk_widget_queue_allocate(GTK_WIDGET(shortcuts));
    }
    if (shortcuts) {
        gtk_widget_set_visible(shortcuts->groups.stack[0], rpn);
        gtk_widget_set_visible(shortcuts->groups.stack[1], rpn);
    }
}

/* Reuse every existing control while changing only its responsive geometry policy. */
void calc_shortcuts_set_phone(GtkGrid *keypad, bool phone)
{
    calc_shortcuts_t *shortcuts = keypad ? g_object_get_data(G_OBJECT(keypad), "calc-shortcuts") : NULL;
    if (!shortcuts || shortcuts->phone == phone) return;
    shortcuts->phone = phone;
    shortcuts->phone_columns = CALC_KEYPAD_COLUMNS;
    shortcuts->layout_dirty = true;
    gtk_grid_set_column_spacing(keypad, phone ? CALC_PHONE_KEYPAD_GAP : CALC_KEYPAD_COLUMN_GAP);
    gtk_grid_set_row_spacing(keypad, phone ? CALC_PHONE_KEYPAD_GAP : CALC_KEYPAD_ROW_GAP);
    gtk_widget_queue_resize(GTK_WIDGET(shortcuts));
}

/* Update both dimensions together so GTK measures the new arrangement without retaining the old row minimum. */
void calc_shortcuts_set_phone_size(GtkGrid *keypad, unsigned width, unsigned height)
{
    calc_shortcuts_t *shortcuts = keypad ? g_object_get_data(G_OBJECT(keypad), "calc-shortcuts") : NULL;
    if (!shortcuts || !shortcuts->phone) return;
    unsigned columns = width > height ? calc_keypad_phone_columns(width,
        (unsigned)calc_shortcuts_key_minimum(shortcuts, GTK_ORIENTATION_HORIZONTAL)) : CALC_KEYPAD_COLUMNS;
    if (columns == shortcuts->phone_columns) return;
    shortcuts->phone_columns = columns;
    shortcuts->layout_dirty = true;
    calc_shortcuts_place(shortcuts, width, height);
    gtk_widget_queue_resize(GTK_WIDGET(shortcuts));
}

/* Report accepted geometry without exposing the keypad's private storage. */
unsigned calc_shortcuts_phone_columns(GtkGrid *keypad)
{
    calc_shortcuts_t *shortcuts = keypad ? g_object_get_data(G_OBJECT(keypad), "calc-shortcuts") : NULL;
    return shortcuts && shortcuts->phone ? shortcuts->phone_columns : 0;
}

/* Function descriptors and widgets share direct priority positions. */
GtkWidget *calc_shortcuts_button(GtkGrid *keypad, unsigned index)
{
    calc_shortcuts_t *shortcuts = keypad ? g_object_get_data(G_OBJECT(keypad), "calc-shortcuts") : NULL;
    unsigned position = index < 12 ? index : index + CALC_NAMED_CONSTANTS;
    return shortcuts && index < CALC_SHORTCUT_KEYS ? shortcuts->buttons[position] : NULL;
}

/* Constant buttons occupy the four positions after the first twelve functions. */
GtkWidget *calc_shortcuts_constant_button(GtkGrid *keypad, unsigned index)
{
    calc_shortcuts_t *shortcuts = keypad ? g_object_get_data(G_OBJECT(keypad), "calc-shortcuts") : NULL;
    return shortcuts && index < CALC_NAMED_CONSTANTS ? shortcuts->buttons[12 + index] : NULL;
}
