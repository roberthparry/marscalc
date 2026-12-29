/**
 * @file calc_chooser.c
 * @brief Native searchable function menu with argument-order guidance for both calculator modes.
 *
 * Rows come from the same catalogue as parser and RPN dispatch. Filtering visits the bounded visible
 * catalogue only when the user changes search text; numerical execution never scans these widgets.
 */
#include <string.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_chooser_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_keypad_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_constants_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_layout_internal.h"

typedef struct {
    GtkWidget *button, *popover, *box, *toolbar, *actions, *search, *list, *scroll;
    GtkWidget *argument_row, *arguments, *fixed_arguments, *apply, *signature;
    calc_function_selected_fn selected;
    calc_constant_selected_fn constant_selected;
    void *context;
    const calc_function_t *function;
    const calc_named_constant_t *constant;
    char *query;
    GtkListBoxRow **rows;
    GtkListBoxRow *constants[CALC_NAMED_CONSTANTS];
    unsigned shortcut_count;
    bool rpn, compact;
} calc_chooser_t;

static void calc_chooser_free(gpointer data)
{
    calc_chooser_t *chooser = data;
    g_free(chooser->query);
    g_free(chooser->rows);
    g_free(chooser);
}

static gboolean calc_chooser_filter(GtkListBoxRow *row, gpointer data)
{
    calc_chooser_t *chooser = data;
    const calc_function_t *function = g_object_get_data(G_OBJECT(row), "calc-function");
    unsigned index = GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(row), "calc-constant-index"));
    const calc_named_constant_t *constant = index ? calc_constant_at(index - 1) : NULL;
    unsigned level = function ? calc_keypad_shortcut_rank(function->name) : 12 + index;
    if (level && level <= chooser->shortcut_count)
        return false;
    if (!chooser->query || !*chooser->query)
        return true;
    char *family = g_utf8_casefold(function ? function->category : constant->description, -1);
    bool match = strstr(function ? function->name : constant->name, chooser->query) || strstr(family, chooser->query) ||
                 (!function && strstr("mathematical constants", chooser->query));
    g_free(family);
    return match;
}

static void calc_chooser_search(GtkSearchEntry *entry, gpointer data)
{
    calc_chooser_t *chooser = data;
    g_free(chooser->query);
    chooser->query = g_utf8_casefold(gtk_editable_get_text(GTK_EDITABLE(entry)), -1);
    gtk_list_box_invalidate_filter(GTK_LIST_BOX(chooser->list));
}

static void calc_chooser_stop_search(GtkSearchEntry *entry, gpointer data)
{
    (void)entry;
    calc_chooser_t *chooser = data;
    gtk_menu_button_popdown(GTK_MENU_BUTTON(chooser->button));
}

static void calc_chooser_arguments(calc_chooser_t *chooser)
{
    const calc_function_t *function = chooser->function;
    bool variable = function && function->minimum_arity != function->maximum_arity;
    bool adjustable = variable && chooser->rpn;
    gtk_widget_set_visible(chooser->argument_row, function && function->maximum_arity > 0 &&
                                                (!chooser->compact || adjustable));
    gtk_widget_set_visible(chooser->arguments, adjustable);
    gtk_widget_set_visible(chooser->fixed_arguments, !adjustable);
    if (function) {
        char *count = variable ? g_strdup_printf("%u–%u", function->minimum_arity, function->maximum_arity) :
                                 g_strdup_printf("%u", function->minimum_arity);
        gtk_label_set_text(GTK_LABEL(chooser->fixed_arguments), count);
        g_free(count);
    } else if (!chooser->constant) {
        gtk_label_set_text(GTK_LABEL(chooser->signature), chooser->rpn ?
                           "Choose a function; RPN consumes arguments in the shown order." :
                           "Choose a function to insert its call.");
    }
}

static void calc_chooser_stage(calc_chooser_t *chooser, const calc_function_t *function, unsigned count)
{
    chooser->function = function;
    chooser->constant = NULL;
    gtk_label_set_text(GTK_LABEL(chooser->signature), function->signature);
    gtk_spin_button_set_range(GTK_SPIN_BUTTON(chooser->arguments), function->minimum_arity, function->maximum_arity);
    gtk_spin_button_set_value(GTK_SPIN_BUTTON(chooser->arguments), count);
    calc_chooser_arguments(chooser);
    gtk_widget_set_sensitive(chooser->apply, true);
}

static void calc_chooser_row(GtkListBox *list, GtkListBoxRow *row, gpointer data)
{
    (void)list;
    calc_chooser_t *chooser = data;
    if (!row) {
        chooser->function = NULL;
        chooser->constant = NULL;
        calc_chooser_arguments(chooser);
        gtk_widget_set_sensitive(chooser->apply, false);
        return;
    }
    const calc_function_t *function = g_object_get_data(G_OBJECT(row), "calc-function");
    if (function) {
        calc_chooser_stage(chooser, function, function->minimum_arity);
        return;
    }
    unsigned index = GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(row), "calc-constant-index"));
    chooser->constant = calc_constant_at(index - 1);
    chooser->function = NULL;
    gtk_label_set_text(GTK_LABEL(chooser->signature), chooser->constant->description);
    calc_chooser_arguments(chooser);
    gtk_widget_set_sensitive(chooser->apply, true);
}

static void calc_chooser_apply(GtkButton *button, gpointer data)
{
    (void)button;
    calc_chooser_t *chooser = data;
    if (chooser->constant) {
        unsigned index = (unsigned)(chooser->constant - calc_constant_at(0));
        if (calc_chooser_contains_constant(chooser->button, index)) {
            gtk_popover_popdown(GTK_POPOVER(chooser->popover));
            chooser->constant_selected(chooser->context, chooser->constant->name);
        }
        return;
    }
    if (!chooser->function || !calc_chooser_contains(chooser->button, chooser->function->name))
        return;
    unsigned count = (unsigned)gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(chooser->arguments));
    gtk_popover_popdown(GTK_POPOVER(chooser->popover));
    chooser->selected(chooser->context, chooser->function, count);
}

/* Parent one bounded menu and attach its state to the owning button. */
GtkWidget *calc_chooser_new(calc_function_selected_fn selected, calc_constant_selected_fn constant_selected, void *context)
{
    g_return_val_if_fail(selected && constant_selected, NULL);
    calc_chooser_t *chooser = g_new0(calc_chooser_t, 1);
    chooser->selected = selected;
    chooser->constant_selected = constant_selected;
    chooser->context = context;
    chooser->rows = g_new0(GtkListBoxRow *, calc_function_count());
    chooser->button = gtk_menu_button_new();
    gtk_menu_button_set_label(GTK_MENU_BUTTON(chooser->button), "ƒ(x)");
    calc_header_tooltip(chooser->button, "More functions");
    chooser->popover = gtk_popover_new();
    GtkWidget *box = chooser->box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
    gtk_widget_set_margin_start(box, 12);
    gtk_widget_set_margin_end(box, 12);
    gtk_widget_set_margin_top(box, 12);
    gtk_widget_set_margin_bottom(box, 12);
    chooser->search = gtk_search_entry_new();
    g_object_set(chooser->search, "placeholder-text", "Search functions or mathematical families", NULL);
    chooser->toolbar = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 4);
    gtk_widget_set_hexpand(chooser->search, true);
    gtk_box_append(GTK_BOX(chooser->toolbar), chooser->search);
    gtk_box_append(GTK_BOX(box), chooser->toolbar);
    GtkWidget *scroll = chooser->scroll = gtk_scrolled_window_new();
    gtk_widget_set_size_request(scroll, 430, 280);
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(scroll), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
    chooser->list = gtk_list_box_new();
    gtk_list_box_set_selection_mode(GTK_LIST_BOX(chooser->list), GTK_SELECTION_SINGLE);
    for (size_t i = 0; i < calc_function_count(); ++i) {
        const calc_function_t *function = calc_function_at(i);
        if (calc_keypad_has_function(function->name))
            continue;
        GtkWidget *row = gtk_list_box_row_new(), *labels = gtk_box_new(GTK_ORIENTATION_VERTICAL, 2);
        GtkWidget *name = gtk_label_new(function->signature), *family = gtk_label_new(function->category);
        gtk_label_set_xalign(GTK_LABEL(name), 0);
        gtk_label_set_xalign(GTK_LABEL(family), 0);
        gtk_label_set_wrap(GTK_LABEL(name), true);
        gtk_widget_add_css_class(family, "caption");
        gtk_box_append(GTK_BOX(labels), name);
        gtk_box_append(GTK_BOX(labels), family);
        gtk_list_box_row_set_child(GTK_LIST_BOX_ROW(row), labels);
        g_object_set_data(G_OBJECT(row), "calc-function", (gpointer)function);
        chooser->rows[i] = GTK_LIST_BOX_ROW(row);
        gtk_list_box_append(GTK_LIST_BOX(chooser->list), row);
    }
    gtk_list_box_set_filter_func(GTK_LIST_BOX(chooser->list), calc_chooser_filter, chooser, NULL);
    for (unsigned i = 0; i < CALC_NAMED_CONSTANTS; ++i) {
        const calc_named_constant_t *constant = calc_constant_at(i);
        GtkWidget *row = gtk_list_box_row_new(), *labels = gtk_box_new(GTK_ORIENTATION_VERTICAL, 2);
        GtkWidget *name = gtk_label_new(constant->description), *family = gtk_label_new("Mathematical constants");
        gtk_label_set_xalign(GTK_LABEL(name), 0);
        gtk_label_set_xalign(GTK_LABEL(family), 0);
        gtk_widget_add_css_class(family, "caption");
        gtk_box_append(GTK_BOX(labels), name);
        gtk_box_append(GTK_BOX(labels), family);
        gtk_list_box_row_set_child(GTK_LIST_BOX_ROW(row), labels);
        g_object_set_data(G_OBJECT(row), "calc-constant-index", GUINT_TO_POINTER(i + 1));
        chooser->constants[i] = GTK_LIST_BOX_ROW(row);
        gtk_list_box_append(GTK_LIST_BOX(chooser->list), row);
    }
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(scroll), chooser->list);
    gtk_box_append(GTK_BOX(box), scroll);
    chooser->signature = gtk_label_new("Choose a function to insert its call.");
    gtk_label_set_wrap(GTK_LABEL(chooser->signature), true);
    gtk_label_set_max_width_chars(GTK_LABEL(chooser->signature), 48);
    gtk_box_append(GTK_BOX(box), chooser->signature);
    GtkWidget *actions = chooser->actions = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    chooser->argument_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    gtk_box_append(GTK_BOX(chooser->argument_row), gtk_label_new("Arguments"));
    chooser->arguments = gtk_spin_button_new_with_range(0, 64, 1);
    calc_header_tooltip(chooser->arguments, "Number of arguments to consume from the RPN stack");
    gtk_box_append(GTK_BOX(chooser->argument_row), chooser->arguments);
    chooser->fixed_arguments = gtk_label_new("");
    gtk_box_append(GTK_BOX(chooser->argument_row), chooser->fixed_arguments);
    gtk_box_append(GTK_BOX(actions), chooser->argument_row);
    calc_chooser_arguments(chooser);
    chooser->apply = gtk_button_new_with_label("Use function");
    gtk_widget_set_sensitive(chooser->apply, false);
    gtk_box_append(GTK_BOX(actions), chooser->apply);
    gtk_box_append(GTK_BOX(box), actions);
    gtk_popover_set_child(GTK_POPOVER(chooser->popover), box);
    gtk_menu_button_set_popover(GTK_MENU_BUTTON(chooser->button), chooser->popover);
    g_signal_connect(chooser->search, "search-changed", G_CALLBACK(calc_chooser_search), chooser);
    g_signal_connect(chooser->search, "stop-search", G_CALLBACK(calc_chooser_stop_search), chooser);
    g_signal_connect(chooser->list, "row-selected", G_CALLBACK(calc_chooser_row), chooser);
    g_signal_connect(chooser->apply, "clicked", G_CALLBACK(calc_chooser_apply), chooser);
    g_object_set_data_full(G_OBJECT(chooser->button), "calc-chooser", chooser, calc_chooser_free);
    return chooser->button;
}

/* Keep discovery rows readable inside a phone viewport, with native scrolling for the remaining functions. */
void calc_chooser_set_phone_size(GtkWidget *widget, unsigned width, unsigned height)
{
    calc_chooser_t *chooser = widget ? g_object_get_data(G_OBJECT(widget), "calc-chooser") : NULL;
    if (!chooser || width < 64) return;
    chooser->compact = height < 240;
    gtk_widget_set_size_request(chooser->scroll, (int)MIN(chooser->compact ? 600u : 430u, width - 64),
                                chooser->compact ? 32 : width < height ? 240 : 80);
    GtkWidget *parent = gtk_widget_get_parent(chooser->actions);
    GtkWidget *destination = chooser->compact ? chooser->toolbar : chooser->box;
    if (parent != destination) {
        g_object_ref(chooser->actions);
        gtk_box_remove(GTK_BOX(parent), chooser->actions);
        gtk_box_append(GTK_BOX(destination), chooser->actions);
        g_object_unref(chooser->actions);
    }
    gtk_widget_set_visible(chooser->signature, !chooser->compact);
    gtk_box_set_spacing(GTK_BOX(chooser->box), chooser->compact ? 2 : 8);
    gtk_widget_set_margin_top(chooser->box, chooser->compact ? 2 : 12);
    gtk_widget_set_margin_bottom(chooser->box, chooser->compact ? 2 : 12);
    if (chooser->compact) gtk_widget_add_css_class(chooser->popover, "phone-keyboard");
    else gtk_widget_remove_css_class(chooser->popover, "phone-keyboard");
    calc_chooser_arguments(chooser);
    gtk_label_set_max_width_chars(GTK_LABEL(chooser->signature), (int)MIN(48u, (width - 64) / 9));
    gtk_popover_set_has_arrow(GTK_POPOVER(chooser->popover), false);
}

/* Only RPN needs an explicit operand count for a variable-argument function. */
void calc_chooser_set_rpn(GtkWidget *widget, bool rpn)
{
    calc_chooser_t *chooser = widget ? g_object_get_data(G_OBJECT(widget), "calc-chooser") : NULL;
    if (!chooser || chooser->rpn == rpn)
        return;
    chooser->rpn = rpn;
    calc_chooser_arguments(chooser);
}

/* Query available rows by exact catalogue identity without scanning or changing the selection. */
bool calc_chooser_contains(GtkWidget *widget, const char *name)
{
    calc_chooser_t *chooser = widget ? g_object_get_data(G_OBJECT(widget), "calc-chooser") : NULL;
    size_t index = calc_function_index(name);
    unsigned level = calc_keypad_shortcut_rank(name);
    return chooser && index != SIZE_MAX && chooser->rows[index] && (!level || level > chooser->shortcut_count);
}

/* Refilter only when group visibility changes; the generated hash covers aliases without runtime sets. */
void calc_chooser_set_shortcuts(GtkWidget *widget, unsigned groups)
{
    calc_chooser_t *chooser = widget ? g_object_get_data(G_OBJECT(widget), "calc-chooser") : NULL;
    if (!chooser || groups > CALC_KEYPAD_EXTRA_KEYS || groups == chooser->shortcut_count)
        return;
    chooser->shortcut_count = groups;
    gtk_list_box_invalidate_filter(GTK_LIST_BOX(chooser->list));
    if ((chooser->function && !calc_chooser_contains(widget, chooser->function->name)) ||
        (chooser->constant && !calc_chooser_contains_constant(widget,
                                 (unsigned)(chooser->constant - calc_constant_at(0))))) {
        chooser->function = NULL;
        chooser->constant = NULL;
        gtk_list_box_unselect_all(GTK_LIST_BOX(chooser->list));
        calc_chooser_arguments(chooser);
        gtk_widget_set_sensitive(chooser->apply, false);
    }
}

/* Stage and activate through the same callback as a user-selected catalogue row. */
bool calc_chooser_select(GtkWidget *widget, const char *name, unsigned argument_count)
{
    calc_chooser_t *chooser = widget ? g_object_get_data(G_OBJECT(widget), "calc-chooser") : NULL;
    size_t index = calc_function_index(name);
    const calc_function_t *function = calc_function_at(index);
    if (!chooser || !function || argument_count < function->minimum_arity || argument_count > function->maximum_arity)
        return false;
    GtkListBoxRow *row = chooser->rows[index];
    if (!row || !calc_chooser_contains(widget, name))
        return false;
    gtk_editable_set_text(GTK_EDITABLE(chooser->search), function->name);
    calc_chooser_search(GTK_SEARCH_ENTRY(chooser->search), chooser);
    gtk_list_box_select_row(GTK_LIST_BOX(chooser->list), row);
    calc_chooser_stage(chooser, function, argument_count);
    g_signal_emit_by_name(chooser->apply, "clicked");
    return true;
}

/* Constant positions are direct catalogue indices, independent of function-name aliases. */
bool calc_chooser_contains_constant(GtkWidget *widget, unsigned index)
{
    calc_chooser_t *chooser = widget ? g_object_get_data(G_OBJECT(widget), "calc-chooser") : NULL;
    return chooser && index < CALC_NAMED_CONSTANTS && chooser->shortcut_count < 13 + index;
}

/* Exercise the same row-selection and activation callbacks as the native menu. */
bool calc_chooser_select_constant(GtkWidget *widget, unsigned index)
{
    if (!calc_chooser_contains_constant(widget, index))
        return false;
    calc_chooser_t *chooser = g_object_get_data(G_OBJECT(widget), "calc-chooser");
    gtk_editable_set_text(GTK_EDITABLE(chooser->search), "");
    calc_chooser_search(GTK_SEARCH_ENTRY(chooser->search), chooser);
    gtk_list_box_select_row(GTK_LIST_BOX(chooser->list), chooser->constants[index]);
    calc_chooser_row(GTK_LIST_BOX(chooser->list), chooser->constants[index], chooser);
    g_signal_emit_by_name(chooser->apply, "clicked");
    return true;
}
