/**
 * @file calc_help.c
 * @brief Separate native Help menu, searchable offline guide and build-aware About window.
 *
 * Topic pages explain ordinary calculator use. The function reference enumerates the same immutable catalogue
 * as entry parsing and RPN application, including functions currently available on the keypad. Search text is
 * folded once when pages are created; the bounded widget filter performs no numerical work or network access.
 * The parent calculator owns this controller and its auxiliary windows. Every operation uses the GTK main thread.
 */
#include <stdlib.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#include "calc_functions.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_help_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_gui_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_build.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_credits_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_reference_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_topics_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_sequence_internal.h"

static const char shortcuts_intro[] =
    "Use your physical keyboard. The action names the symbol to type; the keycaps give UK keyboard examples. "
    "On another layout, use the keys and modifiers that produce that symbol.\n\n"
    "On each two-character keycap, the shifted character is above the unshifted character. The brighter legend "
    "is the one used. Hold the separate Ctrl or Shift key when shown; the + between keycaps means press them together.";

static const char shortcut_keyboard_note[] =
    "Enter means the main Enter key; a separate numeric keypad is not required. Some keyboards share F1 with "
    "a device or media control and require Fn to send F1.";

static const char shortcut_editing_note[] =
    "Text editing supports the usual selection, copying, pasting and cursor movement.\n\n"
    "Editors inside menus retain their own keyboard controls. Escape also closes Help and About windows.";

static const char shortcut_enter[] =
    "Evaluate the expression. Numeric-keypad Enter also works if your keyboard has one.";

static const char shortcut_enter_rpn[] =
    "Push the pending operand, or duplicate X when no entry is pending. Numeric-keypad Enter also works "
    "if your keyboard has one.";

static char *calc_help_shortcuts_note(bool rpn)
{
    const char *mode = rpn ?
        "RPN mode: arithmetic keys apply operations immediately to the pending operand and stored values. "
        "Enter commits a pending operand; with no pending entry it duplicates X." :
        "Infix mode: type a complete expression, then press Enter to evaluate it. Arithmetic characters, "
        "parentheses and ! are entered as text; they do not apply a function immediately. For example, "
        "type 2+3*4 and press Enter to get 14, or type 5! and press Enter to get 120.\n\n"
        "Type function calls such as sin(pi/2), including their parentheses; named constants such as pi, e "
        "and phi are accepted. Scientific notation uses e for a power of ten, as in 1e-122; a standalone e "
        "is Euler's constant. The calculator's on-screen = button also evaluates; typing = on the physical "
        "keyboard does not.\n\n"
        "After a result, typing a number starts a new expression; an arithmetic operator continues from "
        "the stored answer. Function buttons always insert a call for input that follows them, even after =. "
        "For example, click √x, type .5), then press = to obtain approximately 0.707106781187. To use a previous "
        "answer, click √x, ans, ), then =. The x² key inserts ^2 and xʸ inserts ^; ! is postfix. "
        "These operators follow ordinary precedence and do not add parentheses for you. "
        "% is an immediate percentage-display command, rather than an operator inserted "
        "into the expression.";
    return g_strjoin("\n\n", shortcut_keyboard_note, mode, shortcut_editing_note, NULL);
}

static char *calc_help_reference_intro(bool rpn)
{
    return g_strconcat(
        "The button illustrations show the calculator's labels. A green ✓ means the function is available "
        "from the current keypad, including through Inv, Hyp or both. The required modifier settings are "
        "shown below the function. Enlarging the window reveals more functions.\n\n",
        rpn ? "Follow the operand sequence, then use the key or choose the function in ƒ(x). The last operand "
              "entered is X; the preceding one is Y." :
              "Type the shown function call with your values in the stated argument order, close its parentheses "
              "and press = or keyboard Enter. You can also choose functions in ƒ(x).", NULL);
}

typedef struct {
    const char *keys, *upper, *lower, *description;
    const char *infix_description;
    bool infix_only;
} calc_help_shortcut_t;

static const calc_help_shortcut_t shortcuts[] = {
    [ 0] = {"F1",      NULL, NULL, "Open Help.",                                          NULL, false},
    [ 1] = {"Enter",   NULL, NULL, shortcut_enter_rpn,                                     shortcut_enter, false},
    [ 2] = {"Ctrl|Z",  NULL, NULL, "Undo the preceding transaction.",                      NULL, false},
    [ 3] = {"Ctrl|Shift|Z", NULL, NULL, "Redo the last undone transaction; Ctrl+Y also works.", NULL, false},
    [ 4] = {"Ctrl|C",  NULL, NULL, "Copy selected text, or the whole entry or exact value.", NULL, false},
    [ 5] = {"Ctrl|/",  "?",  "/",  "Insert a fraction separator into the pending entry.",   NULL, false},
    [ 6] = {"Esc",     NULL, NULL, "Close a menu, restore the prior display or cancel work.", NULL, false},
    [ 7] = {"Shift|=", "+",  "=",  "Add Y and X.",                         "Insert + into the expression.", false},
    [ 8] = {"-",       "_",  "-",  "Subtract X from Y.",                    "Insert - for subtraction or a sign.", false},
    [ 9] = {"Shift|8", "*",  "8",  "Multiply Y by X.",                      "Insert * into the expression.", false},
    [10] = {"/",       "?",  "/",  "Divide Y by X.",                        "Insert / into the expression.", false},
    [11] = {"Shift|6", "^",  "6",  "Raise Y to the power X.",                "Insert ^ for a power; 2^3 gives 8 on Enter.", false},
    [12] = {"Shift|1", "!",  "1",  "Apply factorial to the pending operand or X.", "Append !; 5! is evaluated on Enter.", false},
    [13] = {"Shift|5", "%",  "5",  "Toggle percentage presentation immediately.",          NULL, false},
    [14] = {"Ctrl|A",  NULL, NULL, "Select all text in the editable entry.",                NULL, false},
    [15] = {"Ctrl|V",  NULL, NULL, "Paste into the entry, replacing any selected text.",     NULL, false},
    [16] = {"Backspace", NULL, NULL, "Delete the previous character or selected text.",     NULL, false},
    [17] = {"Delete",  NULL, NULL, "Delete the next character or selected text.",            NULL, false},
    [18] = {"Shift|9", "(",  "9",  "Insert ( to open a group or function argument.",        NULL, true},
    [19] = {"Shift|0", ")",  "0",  "Insert ) to close a group or function argument.",       NULL, true},
};

static const char *calc_help_shortcut_description(unsigned index, bool rpn)
{
    return !rpn && shortcuts[index].infix_description ? shortcuts[index].infix_description :
                                                       shortcuts[index].description;
}

typedef struct {
    const char *id, *title;
    bool shortcuts, reference;
} calc_help_topic_t;

static const calc_help_topic_t topics[CALC_HELP_TOPIC_COUNT] = {
    [CALC_HELP_USAGE          ] = {"usage",           "How to use this Help",            false, false},
    [CALC_HELP_START          ] = {"start",           "Getting started",                false, false},
    [CALC_HELP_SEQUENCE            ] = {"entry",             "RPN and the stack",               false, false},
    [CALC_HELP_FUNCTIONS      ] = {"functions",       "Functions and constants",         false, false},
    [CALC_HELP_REPRESENTATIONS] = {"representations", "Fractions, percentages and DMS",   false, false},
    [CALC_HELP_PRECISION      ] = {"precision",       "Precision and replay",            false, false},
    [CALC_HELP_MEMORY         ] = {"memory",          "Memory and editing",              false, false},
    [CALC_HELP_SHORTCUTS      ] = {"shortcuts",       "Keyboard shortcuts",              true,  false},
    [CALC_HELP_SESSIONS       ] = {"sessions",        "Saved sessions",                  false, false},
    [CALC_HELP_REFERENCE      ] = {"reference",       "Function reference",              false, true },
};

struct _calc_help_t {
    GtkApplicationWindow *parent;
    GtkWidget *button, *guide, *about, *stack, *search, *empty, *reference, *reference_intro, *image;
    GtkWidget *navigation_body, *navigation, *toolbar, *topic_button, *topic_caption, *phone_navigation;
    GtkWidget *phone_topics[G_N_ELEMENTS(topics)];
    GtkWidget *pages[G_N_ELEMENTS(topics)];
    GtkWidget *page_scrolls[G_N_ELEMENTS(topics)];
    GtkWidget *topic_bodies[G_N_ELEMENTS(topics)];
    GSimpleAction *actions[3];
    GdkTexture *logo;
    GWeakRef search_ref, reference_ref, keypad_ref;
    bool rpn, degrees, closing, choosing_topic;
    unsigned extra;
    unsigned phone_width, phone_height;
    char *query;
    string_t *details;
};

static void calc_help_phone_contents(GtkWidget *widget, calc_help_t *help);

static unsigned phone_help_users;
static gulong phone_help_map_hook;

static void calc_help_phone_editable_selection(GObject *object, GParamSpec *property, gpointer data)
{
    (void)property; (void)data;
    GtkRoot *root = gtk_widget_get_root(GTK_WIDGET(object));
    int start, end;
    if (root && gtk_widget_has_css_class(GTK_WIDGET(root), "phone") &&
        gtk_editable_get_selection_bounds(GTK_EDITABLE(object), &start, &end)) {
        int cursor = gtk_editable_get_position(GTK_EDITABLE(object));
        gtk_editable_select_region(GTK_EDITABLE(object), cursor, cursor);
    }
}

static void calc_help_phone_reading_widget(GtkWidget *widget)
{
    if (GTK_IS_LABEL(widget)) gtk_label_set_selectable(GTK_LABEL(widget), false);
    if (GTK_IS_EDITABLE(widget)) {
        if (!g_object_get_data(G_OBJECT(widget), "calc-phone-entry-selection")) {
            g_signal_connect(widget, "notify::selection-bound", G_CALLBACK(calc_help_phone_editable_selection), NULL);
            g_signal_connect(widget, "notify::cursor-position", G_CALLBACK(calc_help_phone_editable_selection), NULL);
            g_object_set_data(G_OBJECT(widget), "calc-phone-entry-selection", GINT_TO_POINTER(1));
        }
        calc_help_phone_editable_selection(G_OBJECT(widget), NULL, NULL);
    }
    if (GTK_IS_TEXT_VIEW(widget) && !gtk_text_view_get_editable(GTK_TEXT_VIEW(widget))) {
        GtkRoot *root = gtk_widget_get_root(widget);
        if (root && gtk_widget_has_css_class(GTK_WIDGET(root), "help-window")) gtk_widget_set_can_target(widget, false);
    }
}

static gboolean calc_help_phone_reading_map(GSignalInvocationHint *hint, guint count,
                                            const GValue *values, gpointer data)
{
    (void)hint; (void)data;
    if (count) {
        GtkWidget *widget = g_value_get_object(values);
        GtkRoot *root = gtk_widget_get_root(widget);
        if (root && gtk_widget_has_css_class(GTK_WIDGET(root), "phone")) calc_help_phone_reading_widget(widget);
    }
    return true;
}

static void calc_help_phone_reading_tree(GtkWidget *widget)
{
    /* Adapt existing widgets once on a viewport change; the map hook also covers subsequently rebuilt examples. */
    calc_help_phone_reading_widget(widget);
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        calc_help_phone_reading_tree(child);
}

static void calc_help_guide_visibility(GObject *object, GParamSpec *property, gpointer data)
{
    (void)object; (void)property;
    calc_help_t *help = data;
    if (!help->phone_width || help->closing) return;
    if (gtk_widget_get_visible(help->guide)) gtk_widget_set_visible(GTK_WIDGET(help->parent), false);
    else gtk_window_present(GTK_WINDOW(help->parent));
}

static void calc_help_topic_changed(GObject *object, GParamSpec *property, gpointer data)
{
    (void)object; (void)property;
    calc_help_t *help = data;
    if (help->closing) return;
    if (help->choosing_topic) {
        gtk_label_set_text(GTK_LABEL(help->topic_caption), "Back to article");
        return;
    }
    GtkWidget *child = gtk_stack_get_visible_child(GTK_STACK(help->stack));
    GtkStackPage *page = child ? gtk_stack_get_page(GTK_STACK(help->stack), child) : NULL;
    if (page) {
        char *caption = g_strdup_printf("Topics: %s", gtk_stack_page_get_title(page));
        gtk_label_set_text(GTK_LABEL(help->topic_caption), caption);
        g_free(caption);
    }
}

static void calc_help_phone_topic_view(calc_help_t *help, bool choosing)
{
    help->choosing_topic = choosing;
    GtkWidget *child = gtk_stack_get_visible_child(GTK_STACK(help->stack));
    bool any = child && gtk_stack_page_get_visible(gtk_stack_get_page(GTK_STACK(help->stack), child));
    gtk_widget_set_visible(help->phone_navigation, choosing && any);
    gtk_widget_set_visible(help->stack, !choosing && any);
    gtk_widget_set_visible(help->empty, !any);
    calc_help_topic_changed(NULL, NULL, help);
}

static void calc_help_phone_topics_clicked(GtkButton *button, gpointer data)
{
    (void)button;
    calc_help_t *help = data;
    calc_help_phone_topic_view(help, !help->choosing_topic);
}

static void calc_help_phone_topic_clicked(GtkButton *button, gpointer data)
{
    calc_help_t *help = data;
    unsigned index = GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(button), "calc-help-topic"));
    if (index >= G_N_ELEMENTS(topics)) return;
    gtk_stack_set_visible_child(GTK_STACK(help->stack), help->pages[index]);
    calc_help_phone_topic_view(help, false);
}

static void calc_help_phone_tab_changed(GObject *object, GParamSpec *property, gpointer data)
{
    (void)object; (void)property;
    calc_help_t *help = data;
    calc_help_phone_contents(gtk_window_get_child(GTK_WINDOW(help->about)), help);
}

static void calc_help_phone_contents(GtkWidget *widget, calc_help_t *help)
{
    /* The small About tree is adapted at construction and tab changes, never during painting or calculations. */
    if (GTK_IS_LABEL(widget)) {
        gtk_label_set_wrap(GTK_LABEL(widget), true);
        gtk_label_set_wrap_mode(GTK_LABEL(widget), PANGO_WRAP_WORD_CHAR);
        unsigned available = MIN(480u, help->phone_width - 16);
        gtk_label_set_max_width_chars(GTK_LABEL(widget), (int)MAX(12u, (available - 48) / 18));
    }
    if (GTK_IS_IMAGE(widget)) gtk_image_set_pixel_size(GTK_IMAGE(widget), 64);
    if (GTK_IS_STACK(widget)) {
        gtk_widget_set_size_request(widget, -1, 100);
        gtk_stack_set_hhomogeneous(GTK_STACK(widget), false);
        gtk_stack_set_vhomogeneous(GTK_STACK(widget), false);
        if (!g_object_get_data(G_OBJECT(widget), "calc-phone-tabs")) {
            g_signal_connect(widget, "notify::visible-child", G_CALLBACK(calc_help_phone_tab_changed), help);
            g_object_set_data(G_OBJECT(widget), "calc-phone-tabs", GINT_TO_POINTER(1));
        }
    }
    if (GTK_IS_BOX(widget)) gtk_box_set_spacing(GTK_BOX(widget), MIN(6, gtk_box_get_spacing(GTK_BOX(widget))));
    if (GTK_IS_TEXT_VIEW(widget)) gtk_text_view_set_wrap_mode(GTK_TEXT_VIEW(widget), GTK_WRAP_WORD_CHAR);
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        calc_help_phone_contents(child, help);
}

static void calc_help_phone_window(calc_help_t *help, GtkWidget *window)
{
    if (!window || !help->phone_width) return;
    gtk_widget_add_css_class(window, "phone");
    calc_help_phone_reading_tree(window);
    if (window == help->guide) {
        /* Present one mobile view, rather than a transient surface that the browser fits over the keypad. */
        gtk_window_set_transient_for(GTK_WINDOW(window), NULL);
        gtk_header_bar_set_decoration_layout(GTK_HEADER_BAR(gtk_window_get_titlebar(GTK_WINDOW(window))), ":close");
        gtk_window_set_default_size(GTK_WINDOW(window), (int)help->phone_width, (int)help->phone_height);
        calc_help_guide_visibility(NULL, NULL, help);
        return;
    }
    if (window == help->about) calc_help_phone_contents(gtk_window_get_child(GTK_WINDOW(window)), help);
    if (!g_object_get_data(G_OBJECT(window), "calc-phone-scroll")) {
        GtkWidget *child = gtk_window_get_child(GTK_WINDOW(window));
        if (child) {
            g_object_ref(child);
            gtk_window_set_child(GTK_WINDOW(window), NULL);
            GtkWidget *scroll = gtk_scrolled_window_new();
            gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(scroll), GTK_POLICY_AUTOMATIC, GTK_POLICY_AUTOMATIC);
            gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(scroll), child);
            gtk_window_set_child(GTK_WINDOW(window), scroll);
            g_object_unref(child);
            g_object_set_data(G_OBJECT(window), "calc-phone-scroll", scroll);
        }
    }
    unsigned width = help->phone_width - 16, height = help->phone_height - 16;
    if (window == help->about) { width = MIN(480u, width); height = MIN(480u, height); }
    gtk_window_set_default_size(GTK_WINDOW(window), (int)width, (int)height);
}

/* Keep all auxiliary windows inside the phone without changing the calculator or the selected help page. */
void calc_help_set_phone_size(calc_help_t *help, unsigned width, unsigned height)
{
    if (!help || width < 320 || height < 240) return;
    if (!help->phone_width && !phone_help_users++)
        phone_help_map_hook = g_signal_add_emission_hook(g_signal_lookup("map", GTK_TYPE_WIDGET), 0,
                                                       calc_help_phone_reading_map, NULL, NULL);
    help->phone_width = width;
    help->phone_height = height;
    calc_help_phone_reading_tree(GTK_WIDGET(help->parent));
    if (help->navigation) {
        bool landscape = width > height;
        gtk_orientable_set_orientation(GTK_ORIENTABLE(help->toolbar),
                                       landscape ? GTK_ORIENTATION_HORIZONTAL : GTK_ORIENTATION_VERTICAL);
        gtk_box_set_homogeneous(GTK_BOX(help->toolbar), landscape);
        gtk_widget_set_visible(help->navigation, false);
        gtk_widget_set_visible(help->topic_button, true);
        for (unsigned i = 0; i < G_N_ELEMENTS(topics); ++i)
            gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(help->page_scrolls[i]),
                                           GTK_POLICY_AUTOMATIC, GTK_POLICY_AUTOMATIC);
    }
    calc_help_phone_window(help, help->guide);
    calc_help_phone_window(help, help->about);
}

static const char *calc_help_topic_title(unsigned index, bool rpn)
{
    return index == CALC_HELP_SEQUENCE && !rpn ? "Key sequence entry" : topics[index].title;
}

static char *calc_help_topic_fold(unsigned index, bool rpn, bool degrees)
{
    const calc_help_topic_t *topic = &topics[index];
    GString *text = g_string_new(calc_help_topic_title(index, rpn));
    char *prose = topic->shortcuts ? calc_help_shortcuts_note(rpn) :
                  topic->reference ? calc_help_reference_intro(rpn) : calc_help_topic_search(index, rpn, degrees);
    g_string_append_printf(text, "\n%s", prose);
    g_free(prose);
    if (topic->shortcuts) {
        g_string_append_printf(text, "\n%s", shortcuts_intro);
        for (unsigned i = 0; i < G_N_ELEMENTS(shortcuts); ++i) {
            if (rpn && shortcuts[i].infix_only) continue;
            char *keys = g_strdup(shortcuts[i].keys);
            g_strdelimit(keys, "|", '+');
            g_string_append_printf(text, "\n%s\n%s", keys, calc_help_shortcut_description(i, rpn));
            if (shortcuts[i].upper)
                g_string_append_printf(text, "\n%s\n%s", shortcuts[i].upper, shortcuts[i].lower);
            g_free(keys);
        }
    }
    char *folded = g_utf8_casefold(text->str, -1);
    g_string_free(text, true);
    return folded;
}

static gboolean calc_help_filter(GtkListBoxRow *row, gpointer data)
{
    calc_help_t *help = data;
    const char *text = g_object_get_data(G_OBJECT(row), "help-search-text");
    return !help->query || !*help->query || strstr("function reference", help->query) ||
           (text && strstr(text, help->query));
}

static void calc_help_search(GtkSearchEntry *entry, gpointer data)
{
    calc_help_t *help = data;
    g_free(help->query);
    help->query = g_utf8_casefold(gtk_editable_get_text(GTK_EDITABLE(entry)), -1);
    bool reference = false, any = false;
    GtkWidget *current = gtk_stack_get_visible_child(GTK_STACK(help->stack)), *first = NULL;
    bool current_matches = false;
    /* Search visits the bounded catalogue only after a query changes; mathematical dispatch remains indexed. */
    for (GtkWidget *row = gtk_widget_get_first_child(help->reference); row; row = gtk_widget_get_next_sibling(row))
        reference = calc_help_filter(GTK_LIST_BOX_ROW(row), help) || reference;
    gtk_list_box_invalidate_filter(GTK_LIST_BOX(help->reference));
    for (unsigned i = 0; i < G_N_ELEMENTS(topics); ++i) {
        const char *text = g_object_get_data(G_OBJECT(help->pages[i]), "help-search-text");
        bool visible = !*help->query || (topics[i].reference ? reference : strstr(text, help->query) != NULL);
        gtk_stack_page_set_visible(gtk_stack_get_page(GTK_STACK(help->stack), help->pages[i]), visible);
        gtk_widget_set_visible(help->phone_topics[i], visible);
        if (visible && !first) first = help->pages[i];
        if (help->pages[i] == current) current_matches = visible;
        any = visible || any;
    }
    if (any) gtk_stack_set_visible_child(GTK_STACK(help->stack), current_matches ? current : first);
    gtk_widget_set_visible(help->stack, any && !help->choosing_topic);
    gtk_widget_set_visible(help->phone_navigation, any && help->choosing_topic);
    gtk_widget_set_visible(help->empty, !any);
}

static GtkWidget *calc_help_label(const char *text, const char *style)
{
    GtkWidget *label = gtk_label_new(text);
    gtk_label_set_xalign(GTK_LABEL(label), 0);
    gtk_label_set_wrap(GTK_LABEL(label), true);
    gtk_label_set_selectable(GTK_LABEL(label), true);
    if (style) gtk_widget_add_css_class(label, style);
    return label;
}

static GtkWidget *calc_help_shortcut_key(const calc_help_shortcut_t *shortcut, const char *name, bool last)
{
    if (!last || !shortcut->upper) {
        GtkWidget *label = gtk_label_new(name);
        gtk_label_set_xalign(GTK_LABEL(label), 0.5);
        gtk_label_set_yalign(GTK_LABEL(label), 0.5);
        gtk_widget_add_css_class(label, "keyboard-key");
        return label;
    }
    GtkWidget *key = gtk_box_new(GTK_ORIENTATION_VERTICAL, 1);
    gtk_widget_set_hexpand(key, false);
    gtk_widget_set_vexpand(key, false);
    gtk_widget_add_css_class(key, "keyboard-key");
    gtk_widget_add_css_class(key, "keyboard-dual-key");
    GtkWidget *legend_box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 1);
    gtk_widget_add_css_class(legend_box, "keyboard-legends");
    gtk_widget_set_halign(legend_box, GTK_ALIGN_CENTER);
    gtk_widget_set_valign(legend_box, GTK_ALIGN_CENTER);
    gtk_widget_set_hexpand(legend_box, true);
    gtk_widget_set_vexpand(legend_box, true);
    gtk_box_append(GTK_BOX(key), legend_box);
    bool shifted = g_str_has_prefix(shortcut->keys, "Shift|");
    const char *const legends[] = {shortcut->upper, shortcut->lower};
    for (unsigned i = 0; i < G_N_ELEMENTS(legends); ++i) {
        GtkWidget *label = gtk_label_new(legends[i]);
        gtk_label_set_xalign(GTK_LABEL(label), 0.5);
        gtk_label_set_yalign(GTK_LABEL(label), 0.5);
        gtk_widget_add_css_class(label, i ? "keyboard-lower-legend" : "keyboard-upper-legend");
        gtk_widget_add_css_class(label, (i == 0) == shifted ? "keyboard-used-legend" : "keyboard-other-legend");
        gtk_box_append(GTK_BOX(legend_box), label);
    }
    char *description = g_strdup_printf("UK key: %s above %s; use %s", shortcut->upper, shortcut->lower,
                                        shifted ? shortcut->upper : shortcut->lower);
    gtk_accessible_update_property(GTK_ACCESSIBLE(key), GTK_ACCESSIBLE_PROPERTY_LABEL, description, -1);
    calc_header_tooltip(key, description);
    g_free(description);
    return key;
}

static GtkWidget *calc_help_shortcut_grid(bool rpn)
{
    GtkWidget *grid = gtk_grid_new();
    gtk_widget_set_name(grid, "marscalc-help-shortcuts");
    gtk_grid_set_column_spacing(GTK_GRID(grid), 20);
    gtk_grid_set_row_spacing(GTK_GRID(grid), 12);
    gtk_grid_attach(GTK_GRID(grid), calc_help_label("UK keyboard example", "settings-heading"), 0, 0, 1, 1);
    gtk_grid_attach(GTK_GRID(grid), calc_help_label(rpn ? "Action in RPN mode" : "Action in Infix mode",
                                                   "settings-heading"), 1, 0, 1, 1);
    GtkSizeGroup *key_heights = gtk_size_group_new(GTK_SIZE_GROUP_VERTICAL);
    int row = 1;
    for (unsigned i = 0; i < G_N_ELEMENTS(shortcuts); ++i) {
        if (rpn && shortcuts[i].infix_only) continue;
        GtkWidget *keys = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 4);
        gtk_widget_set_halign(keys, GTK_ALIGN_START);
        gtk_widget_set_valign(keys, GTK_ALIGN_CENTER);
        gtk_widget_set_size_request(keys, 144, -1);
        char **names = g_strsplit(shortcuts[i].keys, "|", -1);
        for (unsigned j = 0; names[j]; ++j) {
            if (j) {
                GtkWidget *joiner = calc_help_label("+", "keyboard-joiner");
                gtk_widget_set_valign(joiner, GTK_ALIGN_CENTER);
                gtk_box_append(GTK_BOX(keys), joiner);
            }
            GtkWidget *key = calc_help_shortcut_key(&shortcuts[i], names[j], names[j + 1] == NULL);
            gtk_size_group_add_widget(key_heights, key);
            gtk_widget_set_valign(key, GTK_ALIGN_CENTER);
            gtk_box_append(GTK_BOX(keys), key);
        }
        g_strfreev(names);
        GtkWidget *description = calc_help_label(calc_help_shortcut_description(i, rpn), NULL);
        gtk_widget_set_hexpand(description, true);
        gtk_widget_set_valign(description, GTK_ALIGN_CENTER);
        gtk_grid_attach(GTK_GRID(grid), keys, 0, row, 1, 1);
        gtk_grid_attach(GTK_GRID(grid), description, 1, row++, 1, 1);
    }
    g_object_unref(key_heights);
    return grid;
}

static gboolean calc_help_escape(GtkEventControllerKey *controller, guint key, guint code,
                                  GdkModifierType modifiers, gpointer data)
{
    (void)controller; (void)code; (void)modifiers;
    if (key != GDK_KEY_Escape) return false;
    gtk_window_close(GTK_WINDOW(data));
    return true;
}

static GtkWidget *calc_help_window(calc_help_t *help, const char *title, int width, int height)
{
    GtkWidget *window = g_object_ref_sink(gtk_window_new());
    gtk_window_set_application(GTK_WINDOW(window), gtk_window_get_application(GTK_WINDOW(help->parent)));
    gtk_window_set_transient_for(GTK_WINDOW(window), GTK_WINDOW(help->parent));
    gtk_window_set_modal(GTK_WINDOW(window), false);
    gtk_window_set_destroy_with_parent(GTK_WINDOW(window), true);
    gtk_window_set_hide_on_close(GTK_WINDOW(window), true);
    gtk_window_set_title(GTK_WINDOW(window), title);
    gtk_window_set_default_size(GTK_WINDOW(window), width, height);
    gtk_widget_add_css_class(window, "calculator");
    gtk_widget_add_css_class(window, "help-window");
    GtkEventController *keys = gtk_event_controller_key_new();
    gtk_event_controller_set_propagation_phase(keys, GTK_PHASE_CAPTURE);
    g_signal_connect(keys, "key-pressed", G_CALLBACK(calc_help_escape), window);
    gtk_widget_add_controller(window, keys);
    return window;
}

static GtkWidget *calc_help_topic_body_new(calc_help_t *help, unsigned index)
{
    if (!topics[index].shortcuts) return calc_help_topic_new(index, help->rpn, help->degrees);
    GtkWidget *body = gtk_box_new(GTK_ORIENTATION_VERTICAL, 12);
    gtk_box_append(GTK_BOX(body), calc_help_label(help->rpn ? "RPN: operators apply immediately" :
                                                          "Infix: type an expression, then press Enter",
                                                 "settings-heading"));
    gtk_box_append(GTK_BOX(body), calc_help_label(shortcuts_intro, NULL));
    gtk_box_append(GTK_BOX(body), calc_help_shortcut_grid(help->rpn));
    gtk_box_append(GTK_BOX(body), gtk_separator_new(GTK_ORIENTATION_HORIZONTAL));
    char *note = calc_help_shortcuts_note(help->rpn);
    gtk_box_append(GTK_BOX(body), calc_help_label(note, NULL));
    g_free(note);
    return body;
}

static void calc_help_guide(calc_help_t *help)
{
    if (help->guide) return;
    help->guide = calc_help_window(help, "Marscalc Help", 900, 600);
    g_signal_connect(help->guide, "notify::visible", G_CALLBACK(calc_help_guide_visibility), help);
    GtkWidget *header = gtk_header_bar_new();
    help->image = gtk_image_new_from_icon_name("org.mars.marscalc");
    if (help->logo) gtk_image_set_from_paintable(GTK_IMAGE(help->image), GDK_PAINTABLE(help->logo));
    gtk_image_set_pixel_size(GTK_IMAGE(help->image), 24);
    gtk_header_bar_pack_start(GTK_HEADER_BAR(header), help->image);
    gtk_window_set_titlebar(GTK_WINDOW(help->guide), header);
    GtkWidget *outer = gtk_box_new(GTK_ORIENTATION_VERTICAL, 12);
    gtk_widget_add_css_class(outer, "help-body");
    gtk_window_set_child(GTK_WINDOW(help->guide), outer);
    help->toolbar = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
    gtk_box_append(GTK_BOX(outer), help->toolbar);
    help->search = gtk_search_entry_new();
    gtk_widget_set_hexpand(help->search, true);
    g_weak_ref_set(&help->search_ref, help->search);
    gtk_widget_set_name(help->search, "marscalc-help-search");
    g_object_set(help->search, "placeholder-text", "Search help and function names", NULL);
    gtk_box_append(GTK_BOX(help->toolbar), help->search);
    help->topic_button = gtk_button_new();
    gtk_widget_set_name(help->topic_button, "marscalc-help-topics");
    gtk_widget_set_hexpand(help->topic_button, true);
    gtk_widget_add_css_class(help->topic_button, "help-topics");
    GtkWidget *topic_caption = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    help->topic_caption = gtk_label_new("Topics");
    gtk_label_set_xalign(GTK_LABEL(help->topic_caption), 0);
    gtk_label_set_ellipsize(GTK_LABEL(help->topic_caption), PANGO_ELLIPSIZE_END);
    gtk_widget_set_hexpand(help->topic_caption, true);
    gtk_box_append(GTK_BOX(topic_caption), help->topic_caption);
    gtk_box_append(GTK_BOX(topic_caption), gtk_image_new_from_icon_name("pan-down-symbolic"));
    gtk_button_set_child(GTK_BUTTON(help->topic_button), topic_caption);
    g_signal_connect(help->topic_button, "clicked", G_CALLBACK(calc_help_phone_topics_clicked), help);
    gtk_widget_set_visible(help->topic_button, false);
    gtk_box_append(GTK_BOX(help->toolbar), help->topic_button);
    GtkWidget *body = help->navigation_body = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 16);
    gtk_widget_set_vexpand(body, true);
    gtk_box_append(GTK_BOX(outer), body);
    help->stack = gtk_stack_new();
    gtk_widget_set_name(help->stack, "marscalc-help-pages");
    gtk_stack_set_hhomogeneous(GTK_STACK(help->stack), false);
    gtk_stack_set_vhomogeneous(GTK_STACK(help->stack), false);
    gtk_widget_set_hexpand(help->stack, true);
    gtk_widget_set_vexpand(help->stack, true);
    GtkWidget *sidebar = gtk_stack_sidebar_new();
    gtk_stack_sidebar_set_stack(GTK_STACK_SIDEBAR(sidebar), GTK_STACK(help->stack));
    GtkWidget *navigation = help->navigation = gtk_scrolled_window_new();
    gtk_widget_set_name(navigation, "marscalc-help-navigation");
    gtk_widget_set_vexpand(navigation, false);
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(navigation), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
    gtk_scrolled_window_set_overlay_scrolling(GTK_SCROLLED_WINDOW(navigation), false);
    gtk_widget_set_size_request(navigation, 250, -1);
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(navigation), sidebar);
    gtk_box_append(GTK_BOX(body), navigation);
    help->phone_navigation = gtk_scrolled_window_new();
    gtk_widget_set_name(help->phone_navigation, "marscalc-help-topic-picker");
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(help->phone_navigation), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
    gtk_widget_set_hexpand(help->phone_navigation, true);
    gtk_widget_set_vexpand(help->phone_navigation, true);
    gtk_widget_set_visible(help->phone_navigation, false);
    GtkWidget *phone_topics = gtk_box_new(GTK_ORIENTATION_VERTICAL, 4);
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(help->phone_navigation), phone_topics);
    gtk_box_append(GTK_BOX(body), help->phone_navigation);
    gtk_box_append(GTK_BOX(body), help->stack);
    help->empty = calc_help_label("No matching help. Try a function name or a shorter phrase.", NULL);
    gtk_widget_set_name(help->empty, "marscalc-help-empty");
    gtk_widget_set_visible(help->empty, false);
    gtk_box_append(GTK_BOX(body), help->empty);
    for (unsigned i = 0; i < G_N_ELEMENTS(topics); ++i) {
        GtkWidget *scroll = help->page_scrolls[i] = gtk_scrolled_window_new();
        GtkWidget *container = help->pages[i] = i == CALC_HELP_SEQUENCE ?
                                                calc_help_sequence_pin_wrap(GTK_SCROLLED_WINDOW(scroll)) : scroll;
        gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(scroll), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
        GtkWidget *page = gtk_box_new(GTK_ORIENTATION_VERTICAL, 12);
        gtk_widget_set_margin_end(page, 12);
        gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(scroll), page);
        gtk_box_append(GTK_BOX(page), calc_help_label(calc_help_topic_title(i, help->rpn), "help-title"));
        g_object_set_data_full(G_OBJECT(container), "help-search-text",
                               calc_help_topic_fold(i, help->rpn, help->degrees), g_free);
        if (!topics[i].reference) {
            GtkWidget *body = calc_help_topic_body_new(help, i);
            help->topic_bodies[i] = body;
            gtk_box_append(GTK_BOX(page), body);
            if (i == CALC_HELP_SEQUENCE)
                calc_help_sequence_pin_bind(container, g_object_get_data(G_OBJECT(body), "calc-sequence-lessons"));
        } else {
            char *intro = calc_help_reference_intro(help->rpn);
            help->reference_intro = calc_help_label(intro, NULL);
            gtk_box_append(GTK_BOX(page), help->reference_intro);
            g_free(intro);
            help->reference = calc_help_reference_new();
            g_weak_ref_set(&help->reference_ref, help->reference);
            calc_help_reference_update(help->reference, help->rpn, help->extra);
            gtk_list_box_set_filter_func(GTK_LIST_BOX(help->reference), calc_help_filter, help, NULL);
            gtk_box_append(GTK_BOX(page), help->reference);
        }
        GtkStackPage *stack_page = gtk_stack_add_titled(GTK_STACK(help->stack), container, topics[i].id,
                                                       calc_help_topic_title(i, help->rpn));
        GtkWidget *choice = help->phone_topics[i] = gtk_button_new();
        GtkWidget *caption = gtk_label_new(calc_help_topic_title(i, help->rpn));
        gtk_label_set_xalign(GTK_LABEL(caption), 0);
        gtk_label_set_wrap(GTK_LABEL(caption), true);
        gtk_button_set_child(GTK_BUTTON(choice), caption);
        gtk_widget_add_css_class(choice, "help-topic-choice");
        char *name = g_strdup_printf("marscalc-help-topic-%s", topics[i].id);
        gtk_widget_set_name(choice, name);
        g_free(name);
        g_object_set_data(G_OBJECT(choice), "calc-help-topic", GUINT_TO_POINTER(i));
        g_signal_connect(choice, "clicked", G_CALLBACK(calc_help_phone_topic_clicked), help);
        gtk_box_append(GTK_BOX(phone_topics), choice);
        g_signal_connect(stack_page, "notify::title", G_CALLBACK(calc_help_topic_changed), help);
    }
    g_signal_connect(help->stack, "notify::visible-child", G_CALLBACK(calc_help_topic_changed), help);
    calc_help_topic_changed(NULL, NULL, help);
    g_signal_connect(help->search, "search-changed", G_CALLBACK(calc_help_search), help);
    if (help->phone_width) calc_help_set_phone_size(help, help->phone_width, help->phone_height);
}

static void calc_help_open(GSimpleAction *action, GVariant *parameter, gpointer data)
{
    (void)action; (void)parameter;
    calc_help_t *help = data;
    gtk_menu_button_popdown(GTK_MENU_BUTTON(help->button));
    calc_help_guide(help);
    gtk_window_present(GTK_WINDOW(help->guide));
}

static void calc_help_shortcuts(GSimpleAction *action, GVariant *parameter, gpointer data)
{
    calc_help_open(action, parameter, data);
    calc_help_t *help = data;
    gtk_editable_set_text(GTK_EDITABLE(help->search), "");
    calc_help_search(GTK_SEARCH_ENTRY(help->search), help);
    gtk_stack_set_visible_child_name(GTK_STACK(help->stack), "shortcuts");
}

static GtkWidget *calc_help_about_active_tab(GtkWidget *widget)
{
    if (GTK_IS_TOGGLE_BUTTON(widget) && gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(widget))) return widget;
    /* The native About header contains only a handful of tabs; inspect it when opening, never per frame. */
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *active = calc_help_about_active_tab(child);
        if (active) return active;
    }
    return NULL;
}

static void calc_help_about_clear_selection(GtkWidget *widget)
{
    /* Clear the small native dialog once on opening, preserving normal manual selection afterwards. */
    if (GTK_IS_LABEL(widget) && gtk_label_get_selectable(GTK_LABEL(widget)))
        gtk_label_select_region(GTK_LABEL(widget), 0, 0);
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        calc_help_about_clear_selection(child);
}

static GtkWidget *calc_help_about_tabs(GtkWindow *window)
{
    GtkWidget *header = gtk_window_get_titlebar(window);
    return GTK_IS_HEADER_BAR(header) ? gtk_header_bar_get_title_widget(GTK_HEADER_BAR(header)) : NULL;
}

static void calc_help_about(GSimpleAction *action, GVariant *parameter, gpointer data)
{
    (void)action; (void)parameter;
    calc_help_t *help = data;
    gtk_menu_button_popdown(GTK_MENU_BUTTON(help->button));
    if (!help->about) {
        help->about = g_object_ref_sink(gtk_about_dialog_new());
        gtk_window_set_application(GTK_WINDOW(help->about), gtk_window_get_application(GTK_WINDOW(help->parent)));
        gtk_window_set_transient_for(GTK_WINDOW(help->about), GTK_WINDOW(help->parent));
        gtk_window_set_destroy_with_parent(GTK_WINDOW(help->about), true);
        gtk_window_set_hide_on_close(GTK_WINDOW(help->about), true);
        gtk_window_set_title(GTK_WINDOW(help->about), "About Marscalc");
        gtk_widget_add_css_class(help->about, "calculator");
        gtk_widget_add_css_class(help->about, "about-window");
        gtk_about_dialog_set_program_name(GTK_ABOUT_DIALOG(help->about), "Mars Desktop Calculator");
        gtk_about_dialog_set_version(GTK_ABOUT_DIALOG(help->about), CALC_BUILD_ID);
        gtk_about_dialog_set_comments(GTK_ABOUT_DIALOG(help->about),
                                      "Native desktop scientific calculator powered by libmarsnum.\nRPN and Infix entry.");
        gtk_about_dialog_set_copyright(GTK_ABOUT_DIALOG(help->about),
                                       "Copyright © 2026 Rob Parry");
        const char *authors[] = {"Rob Parry", NULL};
        gtk_about_dialog_set_authors(GTK_ABOUT_DIALOG(help->about), authors);
        calc_help_about_add_credits(GTK_ABOUT_DIALOG(help->about));
        gtk_about_dialog_set_license_type(GTK_ABOUT_DIALOG(help->about), GTK_LICENSE_MIT_X11);
        gtk_about_dialog_set_website(GTK_ABOUT_DIALOG(help->about), "https://github.com/roberthparry/MARS");
        gtk_about_dialog_set_website_label(GTK_ABOUT_DIALOG(help->about), "MARS project");
        gtk_about_dialog_set_system_information(GTK_ABOUT_DIALOG(help->about), string_c_str(help->details));
        if (help->logo) gtk_about_dialog_set_logo(GTK_ABOUT_DIALOG(help->about), GDK_PAINTABLE(help->logo));
        gtk_window_set_title(GTK_WINDOW(help->about), "About Marscalc");
        GtkWidget *tabs = calc_help_about_tabs(GTK_WINDOW(help->about));
        if (tabs) {
            gtk_widget_set_name(tabs, "marscalc-about-tabs");
            gtk_widget_add_css_class(tabs, "about-tabs");
            gtk_widget_remove_css_class(tabs, "linked");
        }
    }
    calc_help_phone_window(help, help->about);
    GtkWidget *tabs = calc_help_about_tabs(GTK_WINDOW(help->about));
    GtkWidget *active = tabs ? calc_help_about_active_tab(tabs) : NULL;
    if (active) gtk_window_set_focus(GTK_WINDOW(help->about), active);
    calc_help_about_clear_selection(help->about);
    gtk_window_present(GTK_WINDOW(help->about));
}

/* Own offline help independently of calculator values, entry mode and persisted preferences. */
calc_help_t *calc_help_new(GtkApplicationWindow *parent)
{
    if (!GTK_IS_APPLICATION_WINDOW(parent)) return NULL;
    /* Keep keyboard-focusable, copyable prose without GTK selecting an entire heading on topic changes.
     * GtkSettings is local to this application's display connection; this does not change desktop preferences. */
    g_object_set(gtk_widget_get_settings(GTK_WIDGET(parent)), "gtk-label-select-on-focus", false, NULL);
    calc_help_t *help = g_new0(calc_help_t, 1);
    g_weak_ref_init(&help->search_ref, NULL);
    g_weak_ref_init(&help->reference_ref, NULL);
    g_weak_ref_init(&help->keypad_ref, NULL);
    help->parent = parent;
    help->button = g_object_ref_sink(calc_header_help_new());
    gtk_accessible_update_property(GTK_ACCESSIBLE(help->button), GTK_ACCESSIBLE_PROPERTY_LABEL, "Help and About", -1);
    static const char *const names[] = {"help", "shortcuts", "about"};
    static const char *const labels[] = {"Help…", "Keyboard shortcuts…", "About Marscalc…"};
    static const GCallback callbacks[] = {G_CALLBACK(calc_help_open), G_CALLBACK(calc_help_shortcuts),
                                         G_CALLBACK(calc_help_about)};
    GMenu *menu = g_menu_new();
    for (unsigned i = 0; i < G_N_ELEMENTS(names); ++i) {
        help->actions[i] = g_simple_action_new(names[i], NULL);
        g_signal_connect(help->actions[i], "activate", callbacks[i], help);
        g_action_map_add_action(G_ACTION_MAP(parent), G_ACTION(help->actions[i]));
        char *name = g_strconcat("win.", names[i], NULL);
        g_menu_append(menu, labels[i], name);
        g_free(name);
    }
    gtk_menu_button_set_menu_model(GTK_MENU_BUTTON(help->button), G_MENU_MODEL(menu));
    g_object_unref(menu);
    const char *accelerators[] = {"F1", NULL};
    gtk_application_set_accels_for_action(gtk_window_get_application(GTK_WINDOW(parent)), "win.help", accelerators);
    file_t *link = file_new_cstr("/proc/self/exe");
    char *executable = NULL;
    if (link) file_read_link(link, &executable);
    help->details = fmt_string("Mars Desktop Calculator\nBuild: {build}\nExecutable: {executable}\n"
                                "GTK: {major}.{minor}.{micro}\nNumerical engine: MARS (libmarsnum)\n"
                                "Arithmetic: exact integers and fractions; multiprecision real and complex values\n"
                                "Help and calculations work offline.", FMT(build, CALC_BUILD_ID),
                                FMT(executable, executable ? executable : "unavailable"),
                                FMT(major, gtk_get_major_version()), FMT(minor, gtk_get_minor_version()),
                                FMT(micro, gtk_get_micro_version()));
    free(executable);
    file_free(link);
    return help;
}

static void calc_help_unsubscribe(GWeakRef *reference, calc_help_t *help)
{
    GObject *object = g_weak_ref_get(reference);
    if (object) {
        g_signal_handlers_disconnect_by_data(object, help);
        if (GTK_IS_LIST_BOX(object)) gtk_list_box_set_filter_func(GTK_LIST_BOX(object), NULL, NULL, NULL);
        g_object_unref(object);
    }
    g_weak_ref_clear(reference);
}

/* Release owned GTK references even when the parent has already destroyed its transient children. */
void calc_help_free(calc_help_t *help)
{
    if (!help) return;
    help->closing = true;
    if (help->phone_width && !--phone_help_users) {
        g_signal_remove_emission_hook(g_signal_lookup("map", GTK_TYPE_WIDGET), phone_help_map_hook);
        phone_help_map_hook = 0;
    }
    calc_help_bind_keypad(help, NULL);
    g_weak_ref_clear(&help->keypad_ref);
    /* Disarm a deferred search even when its widget outlives the closed guide for one GTK frame. */
    calc_help_unsubscribe(&help->search_ref, help);
    calc_help_unsubscribe(&help->reference_ref, help);
    for (unsigned i = 0; i < G_N_ELEMENTS(help->actions); ++i) {
        g_simple_action_set_enabled(help->actions[i], false);
        g_signal_handlers_disconnect_by_data(help->actions[i], help);
        g_object_unref(help->actions[i]);
    }
    if (help->guide) { gtk_window_destroy(GTK_WINDOW(help->guide)); g_object_unref(help->guide); }
    if (help->about) { gtk_window_destroy(GTK_WINDOW(help->about)); g_object_unref(help->about); }
    g_object_unref(help->button);
    g_clear_object(&help->logo);
    string_free(help->details);
    g_free(help->query);
    g_free(help);
}

/* Borrow the separately parented header button. */
GtkWidget *calc_help_button(calc_help_t *help)
{
    return help ? help->button : NULL;
}

/* Observe layout changes without extending the keypad's lifetime. */
void calc_help_bind_keypad(calc_help_t *help, GtkWidget *keypad)
{
    if (!help) return;
    GObject *old = g_weak_ref_get(&help->keypad_ref);
    if (old) {
        g_object_set_data(old, "calc-help", NULL);
        g_object_unref(old);
    }
    g_weak_ref_set(&help->keypad_ref, keypad);
    if (keypad) g_object_set_data(G_OBJECT(keypad), "calc-help", help);
}

static void calc_help_refresh_topic(calc_help_t *help, unsigned index)
{
    if (!help->topic_bodies[index]) return;
    GtkWidget *page = gtk_widget_get_parent(help->topic_bodies[index]);
    const char *title = calc_help_topic_title(index, help->rpn);
    gtk_label_set_text(GTK_LABEL(gtk_widget_get_first_child(page)), title);
    gtk_stack_page_set_title(gtk_stack_get_page(GTK_STACK(help->stack), help->pages[index]), title);
    gtk_label_set_text(GTK_LABEL(gtk_button_get_child(GTK_BUTTON(help->phone_topics[index]))), title);
    gtk_box_remove(GTK_BOX(page), help->topic_bodies[index]);
    help->topic_bodies[index] = calc_help_topic_body_new(help, index);
    gtk_box_append(GTK_BOX(page), help->topic_bodies[index]);
    if (index == CALC_HELP_SEQUENCE)
        calc_help_sequence_pin_bind(help->pages[index],
                               g_object_get_data(G_OBJECT(help->topic_bodies[index]), "calc-sequence-lessons"));
    g_object_set_data_full(G_OBJECT(help->pages[index]), "help-search-text",
                           calc_help_topic_fold(index, help->rpn, help->degrees), g_free);
}

/* Keep the reference's operand captions and instructions in step with the entry convention. */
void calc_help_set_key_mode(calc_help_t *help, bool rpn)
{
    if (!help) return;
    bool changed = help->rpn != rpn;
    help->rpn = rpn;
    calc_help_reference_update(help->reference, rpn, help->extra);
    if (changed && help->guide) {
        for (unsigned i = 0; i < G_N_ELEMENTS(topics); ++i)
            if (!topics[i].reference) calc_help_refresh_topic(help, i);
        char *intro = calc_help_reference_intro(rpn);
        gtk_label_set_text(GTK_LABEL(help->reference_intro), intro);
        g_free(intro);
        g_object_set_data_full(G_OBJECT(help->pages[CALC_HELP_REFERENCE]), "help-search-text",
                               calc_help_topic_fold(CALC_HELP_REFERENCE, rpn, help->degrees), g_free);
        calc_help_search(GTK_SEARCH_ENTRY(help->search), help);
    }
}

/* Match tutorial algebra, operands and stack snapshots to the live angle convention without changing it. */
void calc_help_set_angle_mode(calc_help_t *help, bool degrees)
{
    if (!help || help->degrees == degrees) return;
    help->degrees = degrees;
    calc_help_refresh_topic(help, CALC_HELP_SEQUENCE);
    if (help->guide) calc_help_search(GTK_SEARCH_ENTRY(help->search), help);
}

/* Responsive layout reports an exact optional-key count, including its constant positions. */
void calc_help_set_extra_keys(calc_help_t *help, unsigned count)
{
    if (!help || count > 32) return;
    help->extra = count;
    calc_help_reference_update(help->reference, help->rpn, count);
}

/* Preserve the current logo if decoding a replacement fails. */
bool calc_help_set_icon(calc_help_t *help, const string_t *svg)
{
    if (!help || !svg) return false;
    GdkTexture *texture = calc_icon_texture(svg, 128);
    if (!texture) return false;
    g_set_object(&help->logo, texture);
    g_object_unref(texture);
    if (help->about) gtk_about_dialog_set_logo(GTK_ABOUT_DIALOG(help->about), GDK_PAINTABLE(help->logo));
    if (help->image) gtk_image_set_from_paintable(GTK_IMAGE(help->image), GDK_PAINTABLE(help->logo));
    return true;
}
