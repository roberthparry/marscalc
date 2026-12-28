/**
 * @file calc_stack_grid.c
 * @brief Native register grids with aligned headers, component lines and one shared horizontal adjustment.
 *
 * Builds a bounded snapshot of the committed RPN stack. X is the bottom register, followed upwards by
 * Y, Z, T and numbered deeper registers. The four principal registers remain visible when unused. Native
 * formatting supplies complex components without text parsing. Short values share one measured line; longer
 * complex values retain separate component lines. Imaginary units follow their component inline;
 * a fixed right marker is visible only when the inline unit is beyond the viewport. The display owns the single
 * bottom scrollbar, shared with the answer row. Fraction, percentage and DMS presentations belong exclusively to Ans;
 * register components retain their numeric display throughout those presentation changes.
 */
#include <string.h>
#include <gtk/gtk.h>

#include "format-t.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_core_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_stack_grid_internal.h"

static GtkWidget *calc_stack_cell(const char *text, const char *style)
{
    GtkWidget *label = gtk_label_new(text);
    gtk_label_set_xalign(GTK_LABEL(label), 0);
    gtk_label_set_yalign(GTK_LABEL(label), 0.5);
    gtk_label_set_selectable(GTK_LABEL(label), true);
    gtk_widget_add_css_class(label, style);
    gtk_widget_set_hexpand(label, true);
    gtk_widget_set_vexpand(label, false);
    return label;
}

/* Compact only the native component separator, using the same font as the visible value. */
char *calc_stack_value_text(PangoLayout *layout, const char *components, int width)
{
    if (!layout || !components) return NULL;
    char *text = g_strdup(components), *separator = strchr(text, '\n');
    if (!separator || width <= 20) return text;
    *separator = ' ';
    PangoLayout *candidate = pango_layout_copy(layout);
    pango_layout_set_text(candidate, text, -1);
    int measured;
    pango_layout_get_pixel_size(candidate, &measured, NULL);
    if (measured + 20 > width) *separator = '\n';
    g_object_unref(candidate);
    return text;
}

/* Prepare replacement rows before their first allocation, using the existing viewport's width. */
void calc_stack_grid_reflow(GtkWidget *grid, int width)
{
    if (width <= 20) return;
    GtkGrid *values = calc_stack_grid_column(grid, CALC_STACK_VALUES);
    GtkGrid *units = calc_stack_grid_column(grid, CALC_STACK_UNITS);
    unsigned rows = GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(grid), "calc-stack-rows"));
    for (unsigned i = 0; i < rows; ++i) {
        GtkWidget *value = gtk_grid_get_child_at(values, 0, (int)i);
        GtkWidget *unit = gtk_grid_get_child_at(units, 0, (int)i);
        const char *components = g_object_get_data(G_OBJECT(value), "calc-stack-components");
        char *text = calc_stack_value_text(gtk_label_get_layout(GTK_LABEL(value)), components, width);
        if (text && strcmp(text, gtk_label_get_text(GTK_LABEL(value))))
            gtk_label_set_text(GTK_LABEL(value), text);
        if (*gtk_label_get_text(GTK_LABEL(unit)))
            gtk_label_set_text(GTK_LABEL(unit), text && strchr(text, '\n') ? "\ni" : "i");
        g_free(text);
    }
}

static gboolean calc_stack_markers(GtkWidget *grid, GdkFrameClock *clock, gpointer data)
{
    (void)clock;
    (void)data;
    g_object_set_data(G_OBJECT(grid), "calc-stack-marker-tick", NULL);
    GtkAdjustment *adjustment = calc_stack_grid_horizontal(grid);
    double edge = gtk_adjustment_get_value(adjustment) + gtk_adjustment_get_page_size(adjustment);
    GtkGrid *values = calc_stack_grid_column(grid, CALC_STACK_VALUES);
    GtkGrid *units = calc_stack_grid_column(grid, CALC_STACK_UNITS);
    bool reflow = g_object_get_data(G_OBJECT(grid), "calc-stack-reflow") != NULL;
    g_object_set_data(G_OBJECT(grid), "calc-stack-reflow", NULL);
    if (reflow)
        calc_stack_grid_reflow(grid, (int)gtk_adjustment_get_page_size(adjustment));
    unsigned rows = GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(grid), "calc-stack-rows"));
    for (unsigned i = 0; i < rows; ++i) {
        GtkWidget *value = gtk_grid_get_child_at(values, 0, (int)i);
        GtkWidget *unit = gtk_grid_get_child_at(units, 0, (int)i);
        PangoLayout *layout = gtk_label_get_layout(GTK_LABEL(value));
        PangoLayoutLine *line = pango_layout_get_line_readonly(layout, pango_layout_get_line_count(layout) - 1);
        PangoRectangle logical = {0};
        int x, y;
        gtk_label_get_layout_offsets(GTK_LABEL(value), &x, &y);
        if (line)
            pango_layout_line_get_pixel_extents(line, NULL, &logical);
        bool clipped = line && *gtk_label_get_text(GTK_LABEL(unit)) &&
                       gtk_adjustment_get_page_size(adjustment) > 0 && x + logical.x + logical.width > edge + 0.5;
        gtk_widget_set_opacity(unit, clipped ? 1 : 0);
    }
    return G_SOURCE_REMOVE;
}

static void calc_stack_markers_changed(GtkAdjustment *adjustment, gpointer data)
{
    (void)adjustment;
    GtkWidget *grid = data;
    if (!g_object_get_data(G_OBJECT(grid), "calc-stack-marker-tick")) {
        guint tick = gtk_widget_add_tick_callback(grid, calc_stack_markers, NULL, NULL);
        g_object_set_data(G_OBJECT(grid), "calc-stack-marker-tick", GUINT_TO_POINTER(tick));
    }
}

static void calc_stack_layout_changed(GtkAdjustment *adjustment, gpointer data)
{
    g_object_set_data(G_OBJECT(data), "calc-stack-reflow", GINT_TO_POINTER(1));
    calc_stack_markers_changed(adjustment, data);
}

/* Column indices share the immutable positions used during construction. */
GtkGrid *calc_stack_grid_column(GtkWidget *grid, calc_stack_column_t column)
{
    static const char *const keys[] = {"calc-stack-headers", "calc-stack-values", "calc-stack-units"};
    return grid && (unsigned)column < sizeof keys / sizeof *keys ? g_object_get_data(G_OBJECT(grid), keys[column]) : NULL;
}

/* The adjustment belongs to the snapshot's sole value-column scroller. */
GtkAdjustment *calc_stack_grid_horizontal(GtkWidget *grid)
{
    return grid ? g_object_get_data(G_OBJECT(grid), "calc-stack-horizontal") : NULL;
}

/* Build all columns before the display replaces its previous register snapshot. */
GtkWidget *calc_stack_grid_new(const calc_t *calculator)
{
    if (!calculator)
        return NULL;
    GtkWidget *grid = gtk_grid_new();
    gtk_widget_set_valign(grid, GTK_ALIGN_START);
    gtk_widget_set_name(grid, "marscalc-stack");
    gtk_widget_add_css_class(grid, "stack-grid");
    GtkWidget *headers = gtk_grid_new(), *values = gtk_grid_new(), *units = gtk_grid_new();
    gtk_widget_set_vexpand(headers, false);
    gtk_widget_set_vexpand(values, false);
    gtk_widget_set_vexpand(units, false);
    GtkWidget *scroll = gtk_scrolled_window_new();
    calc_header_tooltip(scroll,
        "Long components continue off-screen; use the shared horizontal scrollbar for their remaining digits.");
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(scroll), GTK_POLICY_EXTERNAL, GTK_POLICY_NEVER);
    gtk_scrolled_window_set_propagate_natural_height(GTK_SCROLLED_WINDOW(scroll), true);
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(scroll), values);
    gtk_widget_set_hexpand(scroll, true);
    gtk_widget_set_vexpand(scroll, false);
    gtk_grid_attach(GTK_GRID(grid), headers, 0, 0, 1, 1);
    gtk_grid_attach(GTK_GRID(grid), scroll, 1, 0, 1, 1);
    gtk_grid_attach(GTK_GRID(grid), units, 2, 0, 1, 1);
    g_object_set_data(G_OBJECT(grid), "calc-stack-headers", headers);
    g_object_set_data(G_OBJECT(grid), "calc-stack-values", values);
    g_object_set_data(G_OBJECT(grid), "calc-stack-units", units);
    g_object_set_data(G_OBJECT(grid), "calc-stack-horizontal", gtk_scrolled_window_get_hadjustment(GTK_SCROLLED_WINDOW(scroll)));
    static const char *const registers[] = {"X", "Y", "Z", "T"};
    size_t depth = calc_depth(calculator), rows = MAX(depth, 4);
    g_object_set_data(G_OBJECT(grid), "calc-stack-rows", GUINT_TO_POINTER((unsigned)rows));
    for (size_t i = 0; i < rows; ++i) {
        size_t level = rows - i;
        bool occupied = level <= depth;
        number_t value = occupied ? calc_stack_value(calculator, depth - level) : NUM_NAN;
        unsigned imaginary_line = 0;
        string_t *text = !occupied ? string_new() :
            calc_value_grid_text(value, calc_precision(calculator), false, &imaginary_line);
        bool complex = imaginary_line != 0;
        string_t *name = level <= sizeof registers / sizeof *registers ?
            string_new_with(registers[level - 1]) : fmt_string("R{level}", FMT(level));
        num_destroy(&value);
        if (!text || !name) {
            string_free(text);
            string_free(name);
            g_object_ref_sink(grid);
            g_object_unref(grid);
            return NULL;
        }
        size_t unit_offset = string_byte_length(text);
        if (complex && string_append_cstr(text, "i") < 0) {
            string_free(text);
            string_free(name);
            g_object_ref_sink(grid);
            g_object_unref(grid);
            return NULL;
        }
        GtkWidget *header = calc_stack_cell(string_c_str(name), "stack-register");
        gtk_label_set_width_chars(GTK_LABEL(header), 3);
        gtk_label_set_selectable(GTK_LABEL(header), false);
        gtk_widget_set_hexpand(header, false);
        GtkWidget *cell = calc_stack_cell(string_c_str(text), "stack-value");
        g_object_set_data_full(G_OBJECT(cell), "calc-stack-components", g_strdup(string_c_str(text)), g_free);
        if (complex) {
            PangoAttrList *attributes = pango_attr_list_new();
            PangoAttribute *italic = pango_attr_style_new(PANGO_STYLE_ITALIC);
            italic->start_index = (guint)unit_offset;
            italic->end_index = G_MAXUINT;
            pango_attr_list_insert(attributes, italic);
            gtk_label_set_attributes(GTK_LABEL(cell), attributes);
            pango_attr_list_unref(attributes);
        }
        GtkWidget *unit = calc_stack_cell(imaginary_line == 2 ? "\ni" : complex ? "i" : "", "stack-unit");
        gtk_label_set_width_chars(GTK_LABEL(unit), 1);
        gtk_widget_set_opacity(unit, 0);
        gtk_label_set_selectable(GTK_LABEL(unit), false);
        gtk_widget_set_hexpand(unit, false);
        GtkSizeGroup *height = gtk_size_group_new(GTK_SIZE_GROUP_VERTICAL);
        gtk_size_group_add_widget(height, header);
        gtk_size_group_add_widget(height, cell);
        gtk_size_group_add_widget(height, unit);
        g_object_unref(height);
        gtk_grid_attach(GTK_GRID(headers), header, 0, (int)i, 1, 1);
        gtk_grid_attach(GTK_GRID(values), cell, 0, (int)i, 1, 1);
        gtk_grid_attach(GTK_GRID(units), unit, 0, (int)i, 1, 1);
        string_free(name);
        string_free(text);
    }
    GtkAdjustment *adjustment = calc_stack_grid_horizontal(grid);
    g_signal_connect_object(adjustment, "changed", G_CALLBACK(calc_stack_layout_changed), grid, 0);
    g_signal_connect_object(adjustment, "value-changed", G_CALLBACK(calc_stack_markers_changed), grid, 0);
    calc_stack_layout_changed(adjustment, grid);
    return grid;
}
