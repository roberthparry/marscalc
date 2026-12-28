/**
 * @file calc_help_reference.c
 * @brief Offline mathematical function descriptions, keypad aliases and live availability indicators.
 *
 * Rows share the numerical catalogue's descriptions and the keypad's actual captions. A construction-time
 * index resolves aliases through the existing perfect hash; status refreshes use those direct indices.
 * Ticks include every Inv/Hyp combination; optional functions depend on the current keypad's available space.
 * The GTK list owns its state, so deferred widget destruction cannot retain a Help-controller pointer.
 */
#include <string.h>

#include "calc_functions.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_keypad_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_reference_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_topics_internal.h"

typedef struct {
    const char *label, *style;
    unsigned rank, modifiers;
    bool trig;
} calc_reference_key_t;

typedef struct {
    GtkWidget *key, *tick, *usage;
    size_t canonical;
    char *operands;
} calc_reference_row_t;

typedef struct {
    calc_reference_key_t *keys;
    calc_reference_row_t *rows;
    bool initialised, rpn;
    unsigned extra;
} calc_reference_t;

static GtkWidget *calc_reference_label(const char *text, const char *style)
{
    GtkWidget *label = gtk_label_new(text);
    gtk_label_set_xalign(GTK_LABEL(label), 0);
    gtk_label_set_wrap(GTK_LABEL(label), true);
    gtk_label_set_selectable(GTK_LABEL(label), true);
    gtk_widget_set_halign(label, GTK_ALIGN_START);
    if (style) gtk_widget_add_css_class(label, style);
    return label;
}

static size_t calc_reference_canonical(const char *name)
{
    const calc_function_t *function = calc_function_canonical(name);
    return function ? calc_function_index(function->name) : SIZE_MAX;
}

static void calc_reference_keys(calc_reference_t *reference)
{
    size_t count = 0;
    const calc_key_t *keys = calc_keypad_keys(&count);
    /* Index the small, immutable keypad once; aliases subsequently use their canonical direct index. */
    for (size_t i = 0; i < count; ++i) {
        if (keys[i].kind != CALC_KEY_OPERATION && keys[i].kind != CALC_KEY_PERCENT) continue;
        size_t index = calc_reference_canonical(keys[i].operation);
        if (index != SIZE_MAX) {
            reference->keys[index].label = keys[i].label;
            bool operator = keys[i].kind == CALC_KEY_OPERATION && strlen(keys[i].operation) == 1 &&
                            strchr("+-*/^", *keys[i].operation);
            reference->keys[index].style = keys[i].kind == CALC_KEY_PERCENT ? "representation-control" :
                                            !strcmp(keys[i].operation, "neg") ? "numeric" :
                                            operator ? "operator" : "function";
        }
    }
    for (unsigned i = 0; i < CALC_SHORTCUT_KEYS; ++i) {
        const calc_key_t *key = calc_keypad_shortcut(i);
        size_t index = calc_reference_canonical(key->operation);
        if (index != SIZE_MAX)
            reference->keys[index] = (calc_reference_key_t){key->label, "function",
                                                           calc_keypad_shortcut_rank(key->operation), 0, false};
    }
    for (unsigned mode = 0; mode < 4; ++mode)
        for (unsigned i = 0; i < CALC_TRIG_KEYS; ++i) {
            const calc_trig_key_t *key = calc_keypad_trig(mode, i);
            size_t index = calc_reference_canonical(key->operation);
            if (index != SIZE_MAX) reference->keys[index] = (calc_reference_key_t){key->label, "function", 0, mode, true};
        }
}

static void calc_reference_free(gpointer data)
{
    calc_reference_t *reference = data;
    for (size_t i = 0; i < calc_function_count(); ++i) g_free(reference->rows[i].operands);
    g_free(reference->rows);
    g_free(reference->keys);
    g_free(reference);
}

static char *calc_reference_operands(const calc_function_t *function)
{
    const char *start = strchr(function->signature, '('), *end = strrchr(function->signature, ')');
    char *arguments = start && end && end > start ? g_strndup(start + 1, end - start - 1) :
                      g_strdup(function->minimum_arity == 2 ? "x, y" : function->minimum_arity == 1 ? "x" : "");
    char **parts = g_strsplit(arguments, ", ", -1);
    char *sequence = g_strjoinv(" → Enter → ", parts);
    g_strfreev(parts);
    g_free(arguments);
    return sequence;
}

/* Build the reference entirely from the maintained mathematical and keypad catalogues. */
GtkWidget *calc_help_reference_new(void)
{
    GtkWidget *list = gtk_list_box_new();
    gtk_widget_set_name(list, "marscalc-help-reference");
    gtk_list_box_set_selection_mode(GTK_LIST_BOX(list), GTK_SELECTION_NONE);
    calc_reference_t *reference = g_new0(calc_reference_t, 1);
    reference->keys = g_new0(calc_reference_key_t, calc_function_count());
    reference->rows = g_new0(calc_reference_row_t, calc_function_count());
    calc_reference_keys(reference);
    g_object_set_data_full(G_OBJECT(list), "calc-reference", reference, calc_reference_free);
    for (size_t i = 0; i < calc_function_count(); ++i) {
        const calc_function_t *function = calc_function_at(i);
        calc_reference_row_t *item = &reference->rows[i];
        item->canonical = calc_reference_canonical(function->name);
        const calc_reference_key_t *key = &reference->keys[item->canonical];
        GtkWidget *row = gtk_list_box_row_new(), *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 5);
        GtkWidget *heading = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 10);
        gtk_widget_add_css_class(row, "help-function");
        item->key = calc_help_key_new(key->label, key->style);
        gtk_widget_add_css_class(item->key, "help-function-key");
        gtk_widget_set_visible(item->key, key->label != NULL);
        gtk_box_append(GTK_BOX(heading), item->key);
        GtkWidget *signature = calc_reference_label(function->signature, "help-signature");
        gtk_widget_set_hexpand(signature, true);
        gtk_box_append(GTK_BOX(heading), signature);
        item->tick = calc_reference_label("✓", "help-keypad-tick");
        calc_header_tooltip(item->tick, "Available from the keypad, including Inv/Hyp");
        gtk_accessible_update_property(GTK_ACCESSIBLE(item->tick), GTK_ACCESSIBLE_PROPERTY_LABEL,
                                       "Available from the keypad, including Inv/Hyp", -1);
        gtk_box_append(GTK_BOX(heading), item->tick);
        gtk_box_append(GTK_BOX(box), heading);
        gtk_box_append(GTK_BOX(box), calc_reference_label(function->description, NULL));
        if (key->trig) {
            char *modifiers = g_strdup_printf("Inv %s · Hyp %s", key->modifiers & CALC_TRIG_INVERSE ? "on" : "off",
                                              key->modifiers & CALC_TRIG_HYPERBOLIC ? "on" : "off");
            gtk_box_append(GTK_BOX(box), calc_reference_label(modifiers, "caption"));
            g_free(modifiers);
        }
        item->operands = calc_reference_operands(function);
        item->usage = calc_reference_label(NULL, "caption");
        gtk_box_append(GTK_BOX(box), item->usage);
        gtk_box_append(GTK_BOX(box), calc_reference_label(function->category, "caption"));
        gtk_list_box_row_set_child(GTK_LIST_BOX_ROW(row), box);
        g_object_set_data(G_OBJECT(row), "calc-function", (gpointer)function);
        const char *variants = item->canonical == calc_reference_canonical("^") ? "xʸ yˣ" :
                               item->canonical == calc_reference_canonical("root") ? "ⁿ√x ˣ√y" : "";
        char *search = g_strjoin("\n", function->signature, function->description, function->category,
                                 key->label ? key->label : "", variants, NULL);
        g_object_set_data_full(G_OBJECT(row), "help-search-text", g_utf8_casefold(search, -1), g_free);
        g_free(search);
        gtk_list_box_append(GTK_LIST_BOX(list), row);
    }
    return list;
}

/* Refresh the cached widget rows only after an actual keypad-state transition. */
void calc_help_reference_update(GtkWidget *list, bool rpn, unsigned extra)
{
    calc_reference_t *reference = list ? g_object_get_data(G_OBJECT(list), "calc-reference") : NULL;
    if (!reference || (reference->initialised && reference->rpn == rpn && reference->extra == extra)) return;
    reference->initialised = true;
    reference->rpn = rpn;
    reference->extra = extra;
    size_t power = calc_reference_canonical("^"), root = calc_reference_canonical("root");
    for (size_t i = 0; i < calc_function_count(); ++i) {
        const calc_function_t *function = calc_function_at(i);
        calc_reference_row_t *item = &reference->rows[i];
        const calc_reference_key_t *key = &reference->keys[item->canonical];
        const char *caption = key->label;
        if (item->canonical == power) caption = rpn ? "yˣ" : "xʸ";
        if (item->canonical == root) caption = rpn ? "ˣ√y" : "ⁿ√x";
        bool present = caption && (!key->rank || key->rank <= extra);
        gtk_label_set_text(GTK_LABEL(item->key), caption);
        gtk_widget_set_visible(item->tick, present);
        char *usage;
        if (!strcmp(function->name, "%"))
            usage = g_strdup("Press % to toggle percentage presentation; press Dec to restore decimal.");
        else if (!rpn)
            usage = g_strdup_printf("Infix: type %s, then press =.", function->signature);
        else if (function->minimum_arity != function->maximum_arity)
            usage = g_strdup("RPN: enter arguments in the shown order; choose the function and argument count in ƒ(x).");
        else
            usage = g_strdup_printf("RPN: %s%s%s", *item->operands ? item->operands : "", *item->operands ? " → " : "",
                                     caption ? caption : function->name);
        gtk_label_set_text(GTK_LABEL(item->usage), usage);
        g_free(usage);
    }
}
