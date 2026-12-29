/**
 * @file test_calc_help.c
 * @brief Native widget checks for offline Help, shortcuts, catalogue search and About ownership.
 *
 * Uses an independent application on the Make target's virtual display. Ordinary window actions and GTK
 * inspection verify the same help controller as the desktop. No preferences, session or test database is touched.
 * Auxiliary windows must be reusable and release their owned widgets after their parent is destroyed.
 * Mobile navigation uses real pointer events through the optional XTEST runtime on Xvfb; every topic must
 * remain reachable inside the same native window, without a separately fitted popup surface.
 */
#include <gtk/gtk.h>
#include <gdk/x11/gdkx.h>
#include <dlfcn.h>
#include <math.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#include "calc_functions.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_help_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_keypad_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_tutorial_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_skin_internal.h"

static void settle(void)
{
    gint64 deadline = g_get_monotonic_time() + 250000;
    do {
        while (g_main_context_iteration(NULL, false)) {}
        g_usleep(1000);
    } while (g_get_monotonic_time() < deadline);
}

static GtkWidget *find_name(GtkWidget *widget, const char *name)
{
    if (!strcmp(gtk_widget_get_name(widget), name)) return widget;
    /* Only the bounded test window hierarchy is inspected; no production lookup uses this traversal. */
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = find_name(child, name);
        if (found) return found;
    }
    return NULL;
}

static GtkWindow *find_window(GtkApplication *application, const char *title)
{
    for (GList *item = gtk_application_get_windows(application); item; item = item->next) {
        GtkWindow *window = item->data;
        if (!g_strcmp0(gtk_window_get_title(window), title)) return window;
    }
    return NULL;
}

static GtkWidget *find_list(GtkWidget *widget)
{
    if (GTK_IS_LIST_BOX(widget)) return widget;
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = find_list(child);
        if (found) return found;
    }
    return NULL;
}

static bool check(bool condition, const char *description)
{
    fmt_print("{result}: {description}\n", FMT(result, condition ? "PASS" : "FAIL"), FMT(description));
    return condition;
}

static GtkWidget *find_class(GtkWidget *widget, const char *name)
{
    if (!widget) return NULL;
    if (gtk_widget_has_css_class(widget, name)) return widget;
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = find_class(child, name);
        if (found) return found;
    }
    return NULL;
}

static GtkWidget *function_row(GtkWidget *list, const char *name)
{
    size_t index = calc_function_index(name);
    return list && index != SIZE_MAX ? GTK_WIDGET(gtk_list_box_get_row_at_index(GTK_LIST_BOX(list), (int)index)) : NULL;
}

static bool function_key(GtkWidget *list, const char *name, const char *caption, bool present)
{
    GtkWidget *row = function_row(list, name);
    GtkWidget *key = find_class(row, "help-function-key"), *tick = find_class(row, "help-keypad-tick");
    return key && tick && !g_strcmp0(gtk_label_get_text(GTK_LABEL(key)), caption) &&
           gtk_widget_get_visible(tick) == present && (caption && *caption ? gtk_widget_get_visible(key) :
                                                                                           !gtk_widget_get_visible(key));
}

static bool has_text(GtkWidget *widget, const char *text)
{
    if (!widget) return false;
    if (GTK_IS_LABEL(widget) && strstr(gtk_label_get_text(GTK_LABEL(widget)), text)) return true;
    if (GTK_IS_TEXT_VIEW(widget)) {
        GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(widget));
        GtkTextIter start, end;
        gtk_text_buffer_get_bounds(buffer, &start, &end);
        char *content = gtk_text_buffer_get_text(buffer, &start, &end, false);
        bool found = content && strstr(content, text);
        g_free(content);
        if (found) return true;
    }
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        if (has_text(child, text)) return true;
    return false;
}

/* The native About switcher has only its three page buttons; select them as a user would. */
static bool about_tab(GtkWindow *about, const char *caption)
{
    GtkWidget *tabs = find_name(GTK_WIDGET(about), "marscalc-about-tabs");
    for (GtkWidget *button = tabs ? gtk_widget_get_first_child(tabs) : NULL; button;
         button = gtk_widget_get_next_sibling(button)) {
        if (!GTK_IS_TOGGLE_BUTTON(button) || !has_text(button, caption)) continue;
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(button), true);
        settle();
        return gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(button));
    }
    return false;
}

static bool mentions_stack(GtkWidget *widget)
{
    if (GTK_IS_LABEL(widget)) {
        char *text = g_utf8_casefold(gtk_label_get_text(GTK_LABEL(widget)), -1);
        bool found = strstr(text, "stack") != NULL;
        g_free(text);
        if (found) return true;
    }
    const char *search = g_object_get_data(G_OBJECT(widget), "help-search-text");
    if (search && strstr(search, "stack")) return true;
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        if (mentions_stack(child)) return true;
    return false;
}

static GtkWidget *selectable_label(GtkWidget *widget)
{
    if (GTK_IS_LABEL(widget) && gtk_label_get_selectable(GTK_LABEL(widget)) &&
        *gtk_label_get_text(GTK_LABEL(widget))) return widget;
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *label = selectable_label(child);
        if (label) return label;
    }
    return NULL;
}

static bool labels_unselected(GtkWidget *widget)
{
    int start, end;
    if (GTK_IS_LABEL(widget) && gtk_label_get_selection_bounds(GTK_LABEL(widget), &start, &end)) return false;
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        if (!labels_unselected(child)) return false;
    return true;
}

static bool topic_sequence(GtkWidget *body, unsigned section, const char *const *keys, unsigned count)
{
    GtkWidget *block = body ? gtk_widget_get_first_child(body) : NULL;
    for (unsigned i = 0; block && i < section; ++i) block = gtk_widget_get_next_sibling(block);
    GtkWidget *flow = block ? gtk_widget_get_first_child(block) : NULL;
    if (!GTK_IS_FLOW_BOX(flow)) return false;
    for (unsigned i = 0; i < count; ++i) {
        GtkFlowBoxChild *child = gtk_flow_box_get_child_at_index(GTK_FLOW_BOX(flow), (int)i);
        GtkWidget *label = child ? gtk_flow_box_child_get_child(child) : NULL;
        if (!GTK_IS_LABEL(label) || g_strcmp0(gtk_label_get_text(GTK_LABEL(label)), keys[i])) return false;
    }
    return gtk_flow_box_get_child_at_index(GTK_FLOW_BOX(flow), (int)count) == NULL;
}

static bool start_sequence(GtkWidget *start, unsigned section, const char *const *keys, unsigned count)
{
    return topic_sequence(find_name(start, "marscalc-help-start"), section, keys, count);
}

static bool control_rows_fit(GtkWidget *widget, unsigned *rows)
{
    bool ok = true;
    if (!gtk_widget_get_mapped(widget)) return true;
    if (GTK_IS_FLOW_BOX(widget)) {
        ++*rows;
        graphene_rect_t first = GRAPHENE_RECT_INIT(0, 0, 0, 0);
        int natural_width = 0;
        unsigned count = 0;
        for (GtkWidget *child = gtk_widget_get_first_child(widget); child;
             child = gtk_widget_get_next_sibling(child)) {
            int natural;
            gtk_widget_measure(child, GTK_ORIENTATION_HORIZONTAL, -1, NULL, &natural, NULL, NULL);
            natural_width += natural;
            ++count;
        }
        natural_width += (int)(count ? count - 1 : 0) * gtk_flow_box_get_column_spacing(GTK_FLOW_BOX(widget));
        bool single_row = natural_width <= gtk_widget_get_width(gtk_widget_get_parent(widget));
        for (GtkWidget *child = gtk_widget_get_first_child(widget); child;
             child = gtk_widget_get_next_sibling(child)) {
            graphene_rect_t bounds = GRAPHENE_RECT_INIT(0, 0, 0, 0);
            bool measured = gtk_widget_compute_bounds(child, widget, &bounds);
            if (child == gtk_widget_get_first_child(widget)) first = bounds;
            ok = measured && bounds.origin.x >= -1 && bounds.origin.y >= -1 &&
                 bounds.origin.x + bounds.size.width <= gtk_widget_get_width(widget) + 1 &&
                 bounds.origin.y + bounds.size.height <= gtk_widget_get_height(widget) + 1 &&
                 (!single_row || fabs(bounds.origin.y - first.origin.y) < 1) && ok;
        }
        GtkWidget *next = gtk_widget_get_next_sibling(widget);
        graphene_rect_t flow_bounds, next_bounds;
        if (next && gtk_widget_compute_bounds(widget, gtk_widget_get_parent(widget), &flow_bounds) &&
            gtk_widget_compute_bounds(next, gtk_widget_get_parent(widget), &next_bounds))
            ok = flow_bounds.origin.y + flow_bounds.size.height <= next_bounds.origin.y + 1 && ok;
        if (!ok) g_printerr("Control row exceeds its allocation: GTK %u.%u.%u, width %d, height %d\n",
                           gtk_get_major_version(), gtk_get_minor_version(), gtk_get_micro_version(),
                           gtk_widget_get_width(widget), gtk_widget_get_height(widget));
    }
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        ok = control_rows_fit(child, rows) && ok;
    return ok;
}

static bool topic_control_layout(calc_help_t *help, GtkWindow *guide, GtkWidget *pages)
{
    bool ok = true;
    unsigned rows = 0;
    static const char *const topics[] = {"start", "entry", "functions", "representations", "precision", "memory"};
    static const int widths[] = {900, 640};
    for (unsigned mode = 0; mode < 2; ++mode) {
        calc_help_set_key_mode(help, mode != 0);
        for (unsigned width = 0; width < G_N_ELEMENTS(widths); ++width) {
            gtk_window_set_default_size(guide, widths[width], 600);
            for (unsigned topic = 0; topic < G_N_ELEMENTS(topics); ++topic) {
                gtk_stack_set_visible_child_name(GTK_STACK(pages), topics[topic]);
                settle();
                ok = control_rows_fit(gtk_stack_get_visible_child(GTK_STACK(pages)), &rows) && ok;
            }
        }
    }
    calc_help_set_key_mode(help, false);
    gtk_window_set_default_size(guide, 900, 600);
    return ok && rows > 40;
}

static bool walkthrough_state(GtkWidget *view, const calc_tutorial_t *lesson, size_t index)
{
    const calc_tutorial_step_t *step = calc_tutorial_step_at(lesson, index);
    GtkWidget *states = find_name(view, "marscalc-sequence-states");
    GtkWidget *current = states ? gtk_stack_get_visible_child(GTK_STACK(states)) : NULL;
    if (!current) return false;
    GtkWidget *key = find_name(current, "marscalc-rpn-key"), *entry = find_name(current, "marscalc-rpn-entry");
    GtkWidget *stack = find_name(current, "marscalc-rpn-stack");
    GtkWidget *previous = find_name(view, "marscalc-sequence-previous"), *next = find_name(view, "marscalc-sequence-next");
    if (!step || !key || !entry || !stack || !previous || !next) return false;
    GString *values = g_string_new(step->depth ? "" : "Stack is empty");
    static const char *const registers[] = {"X", "Y", "Z", "T"};
    for (unsigned i = 0; i < step->depth; ++i)
        g_string_append_printf(values, "%s%s: %s", i ? "\n" : "", registers[step->depth - i - 1], step->values[i]);
    char *pending = g_strdup_printf("Pending entry: %s", *step->entry ? step->entry : "none");
    bool ok = !g_strcmp0(gtk_label_get_text(GTK_LABEL(key)), step->key) &&
              !g_strcmp0(gtk_label_get_text(GTK_LABEL(entry)), pending) &&
              !g_strcmp0(gtk_label_get_text(GTK_LABEL(stack)), values->str) && has_text(current, step->note) &&
              gtk_widget_get_sensitive(previous) == (index > 0) &&
              gtk_widget_get_sensitive(next) == (index + 1 < lesson->count);
    g_free(pending);
    g_string_free(values, true);
    return ok;
}

static bool walkthroughs(GtkWidget *page, bool degrees)
{
    GtkWidget *root = find_name(page, "marscalc-help-sequences");
    unsigned lessons = 0;
    bool ok = root != NULL;
    for (GtkWidget *part = root ? gtk_widget_get_first_child(root) : NULL; part;
         part = gtk_widget_get_next_sibling(part)) {
        const calc_tutorial_t *lesson = g_object_get_data(G_OBJECT(part), "calc-rpn-tutorial");
        if (!lesson) continue;
        GtkWidget *view = find_class(part, "help-sequence-view");
        if (!view) return false;
        ok = lesson == calc_tutorial_at(lessons++, degrees) && ok;
        GtkWidget *next = find_name(view, "marscalc-sequence-next"), *previous = find_name(view, "marscalc-sequence-previous");
        if (!next || !previous) return false;
        for (size_t i = 0; i < lesson->count; ++i) {
            ok = walkthrough_state(view, lesson, i) && ok;
            if (i + 1 < lesson->count) g_signal_emit_by_name(next, "clicked");
        }
        for (size_t i = lesson->count - 1; i; --i) {
            g_signal_emit_by_name(previous, "clicked");
            ok = walkthrough_state(view, lesson, i - 1) && ok;
        }
    }
    return ok && lessons == calc_tutorial_count();
}

static bool precision_practice(GtkWidget *pages)
{
    GtkWidget *page = gtk_stack_get_child_by_name(GTK_STACK(pages), "precision");
    GtkWidget *scale = page ? find_name(page, "marscalc-help-precision-slider") : NULL;
    GtkWidget *readout = page ? find_name(page, "marscalc-help-precision-readout") : NULL;
    if (!GTK_IS_SCALE(scale) || !GTK_IS_LABEL(readout)) return false;
    GtkRange *range = GTK_RANGE(scale);
    GtkAdjustment *axis = gtk_range_get_adjustment(range);
    bool ok = gtk_widget_is_sensitive(scale) && gtk_widget_get_can_target(scale) &&
              gtk_adjustment_get_lower(axis) == 53 && gtk_adjustment_get_upper(axis) == 6656 &&
              gtk_range_get_value(range) == 1024 && has_text(readout, "Practice only: 309 digits / 1024 bits");
    gtk_range_set_value(range, 2048);
    ok = has_text(readout, "2048 bits") && ok;
    gboolean handled = false;
    g_signal_emit_by_name(range, "change-value", GTK_SCROLL_STEP_FORWARD, 2049.0, &handled);
    ok = handled && gtk_range_get_value(range) == 2112 && has_text(readout, "2112 bits") && ok;
    gtk_range_set_value(range, 6656);
    ok = has_text(readout, "6656 bits") && ok;
    gtk_range_set_value(range, 1024);
    return ok;
}

static bool labels_inside(GtkWidget *widget, GtkWidget *panel)
{
    if (GTK_IS_LABEL(widget)) {
        graphene_rect_t bounds = {0};
        if (!gtk_widget_compute_bounds(widget, panel, &bounds) || bounds.origin.y < -1 ||
            bounds.origin.y + bounds.size.height > gtk_widget_get_height(panel) + 1) return false;
    }
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        if (!labels_inside(child, panel)) return false;
    return true;
}

static bool infix_walkthroughs(GtkWidget *page, bool degrees)
{
    GtkWidget *root = find_name(page, "marscalc-help-sequences");
    if (!root || find_name(page, "marscalc-rpn-stack") || find_name(page, "marscalc-rpn-entry")) return false;
    size_t count = 0;
    bool ok = true;
    for (GtkWidget *part = gtk_widget_get_first_child(root); part; part = gtk_widget_get_next_sibling(part)) {
        const calc_tutorial_t *lesson = g_object_get_data(G_OBJECT(part), "calc-infix-tutorial");
        if (!lesson) continue;
        GtkWidget *view = find_class(part, "help-sequence-view");
        calc_infix_trace_t *trace = view ? g_object_get_data(G_OBJECT(view), "calc-infix-trace") : NULL;
        GtkWidget *states = view ? find_name(view, "marscalc-sequence-states") : NULL;
        GtkWidget *next = view ? find_name(view, "marscalc-sequence-next") : NULL;
        GtkWidget *previous = view ? find_name(view, "marscalc-sequence-previous") : NULL;
        GtkWidget *source = view ? find_name(view, "marscalc-sequence-input-source") : NULL;
        if (!trace || !GTK_IS_STACK(states) || !next || !previous || !GTK_IS_SWITCH(source)) return false;
        ok = lesson == calc_tutorial_at(count++, degrees) && ok;
        ok = gtk_switch_get_active(GTK_SWITCH(source)) && ok;
        for (unsigned choice = 0; choice < 2; ++choice) {
            bool keypad = choice == 0;
            gtk_switch_set_active(GTK_SWITCH(source), keypad);
            trace = g_object_get_data(G_OBJECT(view), "calc-infix-trace");
            size_t length = calc_infix_trace_count(trace);
            for (size_t i = 0; i < length; ++i) {
                const calc_infix_step_t *step = calc_infix_trace_step(trace, i);
                GtkWidget *pane = gtk_stack_get_visible_child(GTK_STACK(states));
                GtkWidget *display = find_name(pane, "marscalc-infix-display");
                GtkWidget *key = find_name(pane, "marscalc-infix-key");
                ok = GTK_IS_LABEL(display) && GTK_IS_LABEL(key) &&
                     !g_strcmp0(gtk_label_get_text(GTK_LABEL(display)), step->display) &&
                     !g_strcmp0(gtk_label_get_text(GTK_LABEL(key)), step->key) &&
                     gtk_widget_has_css_class(key, keypad ? "key" : "keyboard-key") &&
                     gtk_widget_get_sensitive(previous) == (i > 0) &&
                     gtk_widget_get_sensitive(next) == (i + 1 < length) && ok;
                if (i + 1 < length) g_signal_emit_by_name(next, "clicked");
            }
            for (size_t i = length - 1; i; --i) {
                g_signal_emit_by_name(previous, "clicked");
                GtkWidget *pane = gtk_stack_get_visible_child(GTK_STACK(states));
                ok = has_text(pane, calc_infix_trace_step(trace, i - 1)->display) && ok;
            }
        }
    }
    return ok && count == calc_tutorial_count();
}

static bool formula_structure(GtkWidget *widget, unsigned *fractions, unsigned *superscripts)
{
    bool ok = true;
    if (GTK_IS_LABEL(widget)) {
        const char *text = gtk_label_get_text(GTK_LABEL(widget));
        ok = !gtk_label_get_wrap(GTK_LABEL(widget)) && !strchr(text, '^') && !strstr(text, "÷");
        *superscripts += gtk_label_get_use_markup(GTK_LABEL(widget)) &&
                         strstr(gtk_label_get_label(GTK_LABEL(widget)), "<sup>") != NULL;
    }
    if (gtk_widget_has_css_class(widget, "help-math-fraction")) {
        ++*fractions;
        GtkWidget *numerator = gtk_widget_get_first_child(widget);
        GtkWidget *bar = numerator ? gtk_widget_get_next_sibling(numerator) : NULL;
        GtkWidget *denominator = bar ? gtk_widget_get_next_sibling(bar) : NULL;
        ok = GTK_IS_BOX(widget) && gtk_orientable_get_orientation(GTK_ORIENTABLE(widget)) == GTK_ORIENTATION_VERTICAL &&
             numerator && GTK_IS_SEPARATOR(bar) && denominator && !gtk_widget_get_next_sibling(denominator) && ok;
    }
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        ok = formula_structure(child, fractions, superscripts) && ok;
    return ok;
}

static bool practice_formula(GtkWidget *question, size_t index, bool degrees)
{
    const calc_practice_t *practice = calc_practice_at(index, degrees);
    GtkWidget *formula = find_name(question, "marscalc-practice-formula");
    if (index < 7) return formula && has_text(formula, practice->algebra);
    static const struct { const char *top, *bottom; unsigned fractions; } expected[] = {
        {"1 + 2i", "1 − 2i", 1},
        {"√(9² + 40²) + ln(e³) + 3 + 2i", "√(5² + 12²) − log₁₀(100)", 1},
        {"(2 + 3i)³ + (1 − 2i)²", "(2 − i)(1 + i)", 1},
        {"(2 + 3i)³ + √(5² + 12²)", "(1 − i)(2 + i)", 1},
        {"(2 + 3i)³ + (1 − 2i)²", "+ log₁₀(1000)", 3},
    };
    unsigned fractions = 0, superscripts = 0;
    bool ok = formula && gtk_widget_has_css_class(formula, "help-algebra") &&
              formula_structure(formula, &fractions, &superscripts) &&
              fractions == expected[index - 7].fractions && superscripts == (index == 11) &&
              has_text(formula, expected[index - 7].top) && has_text(formula, expected[index - 7].bottom);
    if (index >= 10)
        ok = has_text(formula, degrees ? "sin(30°)" : "sin(π/6)") &&
             !has_text(formula, degrees ? "sin(π/6)" : "sin(30°)") && ok;
    if (index == 11)
        ok = has_text(formula, "ln(e√(9² + 40²))") && has_text(formula, "(2 − i)(1 + i)") && ok;
    return ok;
}

static bool practice_key_groups(GtkWidget *keys, size_t index, bool rpn, bool degrees)
{
    if (!GTK_IS_BOX(keys)) return false;
    const calc_practice_t *practice = calc_practice_at(index, degrees);
    size_t expected_groups = calc_practice_group_count(index, rpn), groups = 0, visited = 0;
    for (GtkWidget *stage = gtk_widget_get_first_child(keys); stage; stage = gtk_widget_get_next_sibling(stage)) {
        if (g_strcmp0(gtk_widget_get_name(stage), "marscalc-practice-key-group")) continue;
        calc_practice_group_t group;
        if (!calc_practice_group_at(index, rpn, degrees, groups, &group) || group.first != visited || !group.count)
            return false;
        if (group.title && !has_text(stage, group.title)) return false;
        GtkWidget *flow = gtk_widget_get_last_child(stage);
        if (!GTK_IS_FLOW_BOX(flow)) return false;
        for (size_t i = 0; i < group.count; ++i) {
            const calc_practice_key_t *key = rpn ? calc_practice_key_at(practice, visited) :
                                                 calc_practice_infix_key_at(index, degrees, visited);
            GtkFlowBoxChild *child = gtk_flow_box_get_child_at_index(GTK_FLOW_BOX(flow), (int)i);
            GtkWidget *label = child ? gtk_flow_box_child_get_child(child) : NULL;
            if (!key || !GTK_IS_LABEL(label) || g_strcmp0(gtk_label_get_text(GTK_LABEL(label)), key->caption) ||
                !gtk_widget_has_css_class(label, key->style)) return false;
            ++visited;
        }
        if (gtk_flow_box_get_child_at_index(GTK_FLOW_BOX(flow), (int)group.count)) return false;
        ++groups;
    }
    size_t presses = rpn ? practice->count : calc_practice_infix_key_count(index, degrees);
    return groups == expected_groups && visited == presses && presses > 2;
}

static bool practice_answers(GtkWidget *page, bool rpn, bool degrees)
{
    GtkWidget *root = find_name(page, "marscalc-sequence-practice");
    if (!root) return false;
    size_t count = 0;
    bool ok = true;
    for (GtkWidget *question = gtk_widget_get_first_child(root); question;
         question = gtk_widget_get_next_sibling(question)) {
        const calc_practice_t *practice = g_object_get_data(G_OBJECT(question), "calc-sequence-practice");
        if (!practice) continue;
        GtkWidget *button = find_name(question, "marscalc-rpn-show-answer");
        GtkWidget *reveal = find_name(question, "marscalc-rpn-answer");
        if (!GTK_IS_TOGGLE_BUTTON(button) || !GTK_IS_REVEALER(reveal)) return false;
        ok = practice == calc_practice_at(count, degrees) && practice_formula(question, count, degrees) &&
             !gtk_revealer_get_reveal_child(GTK_REVEALER(reveal)) && ok;
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(button), true);
        ok = gtk_revealer_get_reveal_child(GTK_REVEALER(reveal)) && has_text(reveal, practice->answer) &&
             has_text(reveal, rpn ? practice->working : practice->infix_working) && has_text(reveal, practice->infix) &&
             !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "Hide answer") && ok;
        GtkWidget *keys = find_name(reveal, "marscalc-practice-keypad");
        ok = practice_key_groups(keys, count, rpn, degrees) && !has_text(reveal, "Type the expression below") && ok;
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(button), false);
        ok = !gtk_revealer_get_reveal_child(GTK_REVEALER(reveal)) &&
             !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "Show answer") && ok;
        ++count;
    }
    return ok && count == calc_practice_count();
}

static bool pinned_formulas(GtkWidget *page, GtkWidget *pages)
{
    if (!GTK_IS_OVERLAY(page)) return false;
    GtkWidget *previous_page = gtk_stack_get_visible_child(GTK_STACK(pages));
    gtk_stack_set_visible_child(GTK_STACK(pages), page);
    settle();
    GtkWidget *scroll = gtk_overlay_get_child(GTK_OVERLAY(page));
    GtkWidget *pinned = find_name(page, "marscalc-entry-pinned-formula");
    GtkWidget *root = find_name(page, "marscalc-help-sequences");
    if (!GTK_IS_SCROLLED_WINDOW(scroll) || !pinned || !root) return false;
    GtkWidget *viewport = gtk_scrolled_window_get_child(GTK_SCROLLED_WINDOW(scroll));
    GtkWidget *content = GTK_IS_VIEWPORT(viewport) ? gtk_viewport_get_child(GTK_VIEWPORT(viewport)) : viewport;
    GtkAdjustment *position = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(scroll));
    gtk_adjustment_set_value(position, 0);
    settle();
    double height = gtk_adjustment_get_upper(position);
    bool ok = !gtk_widget_get_visible(pinned) && !gtk_overlay_get_measure_overlay(GTK_OVERLAY(page), pinned);
    unsigned count = 0;
    for (GtkWidget *part = gtk_widget_get_first_child(root); part; part = gtk_widget_get_next_sibling(part)) {
        const calc_tutorial_t *lesson = g_object_get_data(G_OBJECT(part), "calc-rpn-tutorial");
        if (!lesson) continue;
        GtkWidget *formula = find_class(part, "help-algebra");
        graphene_rect_t original = {0}, first = {0}, second = {0};
        if (!formula || !gtk_widget_compute_bounds(formula, content, &original)) return false;
        double top = original.origin.y + original.size.height + 12;
        gtk_adjustment_set_value(position, top);
        settle();
        ok = gtk_widget_get_visible(pinned) &&
             has_text(pinned, lesson->numerator ? lesson->numerator : lesson->algebra) &&
             labels_inside(pinned, pinned) &&
             gtk_widget_compute_bounds(pinned, page, &first) && fabsf(first.origin.y) < 1 &&
             fabs(gtk_adjustment_get_upper(position) - height) < 1 &&
             fabs(gtk_adjustment_get_value(position) - top) < 1 && ok;
        gtk_adjustment_set_value(position, top + 24);
        settle();
        ok = gtk_widget_get_visible(pinned) && gtk_widget_compute_bounds(pinned, page, &second) &&
             fabsf(first.origin.y - second.origin.y) < 1 && ok;
        GtkWidget *view = find_class(part, "help-sequence-view");
        GtkWidget *next = view ? find_name(view, "marscalc-sequence-next") : NULL;
        if (next) g_signal_emit_by_name(next, "clicked");
        settle();
        ok = next && gtk_widget_get_visible(pinned) &&
             has_text(pinned, lesson->numerator ? lesson->numerator : lesson->algebra) &&
             fabs(gtk_adjustment_get_value(position) - top - 24) < 1 && ok;
        ++count;
    }
    GtkWidget *practice = find_name(page, "marscalc-sequence-practice");
    graphene_rect_t practice_bounds = {0};
    if (!practice || !gtk_widget_compute_bounds(practice, content, &practice_bounds)) return false;
    gtk_adjustment_set_value(position, practice_bounds.origin.y);
    settle();
    ok = !gtk_widget_get_visible(pinned) && ok;
    gtk_adjustment_set_value(position, 0);
    settle();
    ok = !gtk_widget_get_visible(pinned) && count == calc_tutorial_count() && ok;
    gtk_stack_set_visible_child(GTK_STACK(pages), previous_page);
    settle();
    return ok;
}

static void formula_labels(GtkWidget *widget, GString *text)
{
    if (GTK_IS_LABEL(widget)) {
        g_string_append(text, gtk_label_get_text(GTK_LABEL(widget)));
        g_string_append_c(text, '\n');
    }
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        formula_labels(child, text);
}

static bool pinned_practice_formulas(GtkWidget *page, GtkWidget *pages, bool leave_pinned)
{
    GtkWidget *previous_page = gtk_stack_get_visible_child(GTK_STACK(pages));
    gtk_stack_set_visible_child(GTK_STACK(pages), page);
    settle();
    GtkWidget *scroll = gtk_overlay_get_child(GTK_OVERLAY(page));
    GtkWidget *viewport = gtk_scrolled_window_get_child(GTK_SCROLLED_WINDOW(scroll));
    GtkWidget *content = GTK_IS_VIEWPORT(viewport) ? gtk_viewport_get_child(GTK_VIEWPORT(viewport)) : viewport;
    GtkWidget *practice = find_name(page, "marscalc-sequence-practice");
    GtkWidget *pinned = find_name(page, "marscalc-entry-pinned-formula");
    if (!practice || !pinned) return false;
    GtkAdjustment *position = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(scroll));
    unsigned count = 0;
    bool ok = true;
    for (GtkWidget *question = gtk_widget_get_first_child(practice); question;
         question = gtk_widget_get_next_sibling(question)) {
        if (!g_object_get_data(G_OBJECT(question), "calc-sequence-practice")) continue;
        GtkWidget *formula = find_name(question, "marscalc-practice-formula");
        if (!formula || !gtk_widget_has_css_class(formula, "help-algebra")) continue;
        GtkWidget *answer = find_name(question, "marscalc-rpn-show-answer");
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(answer), true);
        settle();
        GtkWidget *keys = find_name(question, "marscalc-practice-keypad");
        graphene_rect_t original = {0}, key_bounds = {0}, first = {0}, second = {0};
        if (!keys || !gtk_widget_compute_bounds(formula, content, &original) ||
            !gtk_widget_compute_bounds(keys, content, &key_bounds)) return false;
        double top = key_bounds.origin.y, height = gtk_adjustment_get_upper(position);
        gtk_adjustment_set_value(position, top);
        settle();
        GString *expected = g_string_new(NULL), *actual = g_string_new(NULL);
        formula_labels(formula, expected);
        formula_labels(pinned, actual);
        ok = gtk_widget_get_visible(pinned) && g_string_equal(expected, actual) && labels_inside(pinned, pinned) &&
             gtk_widget_compute_bounds(pinned, page, &first) && fabsf(first.origin.y) < 1 &&
             fabs(gtk_adjustment_get_upper(position) - height) < 1 &&
             fabs(gtk_adjustment_get_value(position) - top) < 1 && ok;
        g_string_free(expected, true);
        g_string_free(actual, true);
        gtk_adjustment_set_value(position, top + 24);
        settle();
        ok = gtk_widget_get_visible(pinned) && labels_inside(pinned, pinned) &&
             gtk_widget_compute_bounds(pinned, page, &second) && fabsf(first.origin.y - second.origin.y) < 1 &&
             fabs(gtk_adjustment_get_value(position) - top - 24) < 1 && ok;
        ++count;
        if (leave_pinned && !gtk_widget_get_next_sibling(question))
            return ok && count == 5;
        gtk_adjustment_set_value(position, original.origin.y);
        settle();
        ok = !gtk_widget_get_visible(pinned) && ok;
        GtkWidget *next = gtk_widget_get_next_sibling(question);
        graphene_rect_t next_bounds;
        if (next && gtk_widget_compute_bounds(next, content, &next_bounds)) {
            gtk_adjustment_set_value(position, next_bounds.origin.y);
            settle();
            ok = !gtk_widget_get_visible(pinned) && ok;
        }
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(answer), false);
    }
    gtk_adjustment_set_value(position, 0);
    settle();
    ok = !gtk_widget_get_visible(pinned) && count == 5 && ok;
    gtk_stack_set_visible_child(GTK_STACK(pages), previous_page);
    settle();
    return ok;
}

static bool shortcut_mode_text(GtkWidget *page, bool rpn)
{
    GtkWidget *grid = page ? find_name(page, "marscalc-help-shortcuts") : NULL;
    if (!GTK_IS_GRID(grid)) return false;
    GtkWidget *heading = gtk_grid_get_child_at(GTK_GRID(grid), 1, 0);
    GtkWidget *enter = gtk_grid_get_child_at(GTK_GRID(grid), 1, 2);
    GtkWidget *plus = gtk_grid_get_child_at(GTK_GRID(grid), 1, 8);
    GtkWidget *factorial = gtk_grid_get_child_at(GTK_GRID(grid), 1, 13);
    bool common = has_text(grid, "Select all text") && has_text(grid, "Paste into the entry") &&
                  has_text(grid, "Delete the previous character") && has_text(grid, "Delete the next character");
    if (rpn)
        return common && has_text(heading, "Action in RPN mode") && has_text(enter, "duplicate X") &&
               has_text(plus, "Add Y and X") && has_text(factorial, "Apply factorial") &&
               !has_text(grid, "Insert (") && !has_text(grid, "Insert )") && !has_text(grid, "evaluated on Enter");
    return common && has_text(heading, "Action in Infix mode") && has_text(enter, "Evaluate the expression") &&
           has_text(plus, "Insert +") && has_text(factorial, "5! is evaluated on Enter") &&
           has_text(grid, "Insert (") && has_text(grid, "Insert )") &&
           has_text(page, "typing = on the physical keyboard does not") &&
           has_text(page, "0.707106781187") && has_text(page, "always insert a call") &&
           has_text(page, "ans, ), then =") && !has_text(page, "no second = is needed") &&
           !has_text(grid, "duplicate X");
}

static bool shortcut_columns(GtkWidget *grid)
{
    if (!GTK_IS_GRID(grid)) return false;
    float column = -1, previous_bottom = -1;
    unsigned rows = 0;
    bool aligned = true;
    for (int i = 0; ; ++i) {
        GtkWidget *keys = gtk_grid_get_child_at(GTK_GRID(grid), 0, i);
        GtkWidget *description = gtk_grid_get_child_at(GTK_GRID(grid), 1, i);
        if (!keys || !description) break;
        graphene_rect_t key_bounds, description_bounds;
        bool measured = gtk_widget_compute_bounds(keys, grid, &key_bounds) &&
                        gtk_widget_compute_bounds(description, grid, &description_bounds);
        if (!measured) return false;
        if (!rows) column = description_bounds.origin.x;
        aligned = aligned && fabsf(description_bounds.origin.x - column) < 1 &&
                  description_bounds.origin.x >= key_bounds.origin.x + key_bounds.size.width + 12 &&
                  fabsf(description_bounds.origin.y + description_bounds.size.height / 2 -
                        key_bounds.origin.y - key_bounds.size.height / 2) < 1 &&
                  key_bounds.origin.y >= previous_bottom;
        previous_bottom = fmaxf(key_bounds.origin.y + key_bounds.size.height,
                                description_bounds.origin.y + description_bounds.size.height);
        ++rows;
    }
    return aligned && rows >= 9;
}

static bool image(GtkWidget *widget, const char *directory, const char *name)
{
    GdkPaintable *paintable = gtk_widget_paintable_new(widget);
    GtkSnapshot *snapshot = gtk_snapshot_new();
    gdk_paintable_snapshot(paintable, snapshot, gtk_widget_get_width(widget), gtk_widget_get_height(widget));
    GskRenderNode *node = gtk_snapshot_free_to_node(snapshot);
    GskRenderer *renderer = gtk_native_get_renderer(gtk_widget_get_native(widget));
    GdkTexture *texture = node && renderer ? gsk_renderer_render_texture(renderer, node, NULL) : NULL;
    GBytes *png = texture ? gdk_texture_save_to_png_bytes(texture) : NULL;
    string_t *path = fmt_string("{directory}/{name}.png", FMT(directory), FMT(name));
    file_t *file = path ? file_new(path) : NULL;
    gsize size = 0;
    const void *bytes = png ? g_bytes_get_data(png, &size) : NULL;
    bool saved = bytes && file && file_write_all_bytes(file, bytes, size);
    file_free(file); string_free(path);
    g_clear_pointer(&png, g_bytes_unref);
    g_clear_object(&texture);
    if (node) gsk_render_node_unref(node);
    g_object_unref(paintable);
    return saved;
}

static bool tooltip_policy(void)
{
    GtkWidget *window = g_object_ref_sink(gtk_window_new());
    GtkWidget *button = gtk_button_new_with_label("Tooltip policy");
    calc_header_set_tooltips_enabled(false);
    calc_header_tooltip(button, "Description remains available");
    bool ok = check(!gtk_widget_get_has_tooltip(button) &&
                    !g_strcmp0(gtk_widget_get_tooltip_text(button), "Description remains available"),
                    "Served controls retain descriptions without displaying tooltips");
    gtk_widget_set_tooltip_text(button, "GTK-created tooltip");
    gtk_window_set_child(GTK_WINDOW(window), button);
    gtk_window_present(GTK_WINDOW(window));
    settle();
    ok = check(!gtk_widget_get_has_tooltip(button), "Mapping suppresses GTK-created tooltips in served windows") && ok;
    calc_header_tooltip(button, "Updated description");
    ok = check(!gtk_widget_get_has_tooltip(button), "Updating a served control does not re-enable its tooltip") && ok;
    calc_header_set_tooltips_enabled(true);
    calc_header_tooltip(button, "Desktop tooltip");
    ok = check(gtk_widget_get_has_tooltip(button), "Ordinary desktop tooltip behaviour remains available") && ok;
    gtk_window_destroy(GTK_WINDOW(window));
    g_object_unref(window);
    return ok;
}

static bool pointer_button(GtkWindow *window, GtkWidget *widget, unsigned int number)
{
    GdkSurface *surface = gtk_native_get_surface(GTK_NATIVE(window));
    if (!surface || !widget || !GDK_IS_X11_DISPLAY(gdk_surface_get_display(surface)) ||
        !gtk_widget_get_mapped(widget)) return false;
    void *x11 = dlopen("libX11.so.6", RTLD_NOW | RTLD_LOCAL);
    void *xtest = dlopen("libXtst.so.6", RTLD_NOW | RTLD_LOCAL);
    Window (*root)(Display *) = x11 ? dlsym(x11, "XDefaultRootWindow") : NULL;
    Bool (*translate)(Display *, Window, Window, int, int, int *, int *, Window *) =
        x11 ? dlsym(x11, "XTranslateCoordinates") : NULL;
    int (*flush)(Display *) = x11 ? dlsym(x11, "XFlush") : NULL;
    Bool (*motion)(Display *, int, int, int, unsigned long) = xtest ? dlsym(xtest, "XTestFakeMotionEvent") : NULL;
    Bool (*button)(Display *, unsigned int, Bool, unsigned long) = xtest ? dlsym(xtest, "XTestFakeButtonEvent") : NULL;
    /* This optional real-input fixture deliberately targets Xvfb, including newer GTK's deprecated X11 backend. */
    G_GNUC_BEGIN_IGNORE_DEPRECATIONS
    Display *display = gdk_x11_display_get_xdisplay(gdk_surface_get_display(surface));
    Window xid = gdk_x11_surface_get_xid(surface);
    G_GNUC_END_IGNORE_DEPRECATIONS
    graphene_rect_t bounds;
    int x, y;
    Window child;
    bool ok = root && translate && flush && motion && button &&
        gtk_widget_compute_bounds(widget, GTK_WIDGET(window), &bounds) &&
        bounds.origin.x >= 0 && bounds.origin.y >= 0 &&
        bounds.origin.x + bounds.size.width <= gtk_widget_get_width(GTK_WIDGET(window)) &&
        bounds.origin.y + bounds.size.height <= gtk_widget_get_height(GTK_WIDGET(window)) &&
        translate(display, xid, root(display),
            (int)(bounds.origin.x + bounds.size.width / 2), (int)(bounds.origin.y + bounds.size.height / 2), &x, &y, &child);
    if (ok) {
        Bool moved = motion(display, 0, x, y, 0);
        Bool pressed = button(display, number, true, 0);
        Bool released = button(display, number, false, 0);
        flush(display);
        settle();
        ok = moved && pressed && released;
    }
    if (xtest) dlclose(xtest);
    if (x11) dlclose(x11);
    return ok;
}

static bool click_widget(GtkWindow *window, GtkWidget *widget)
{
    return pointer_button(window, widget, 1);
}

static bool click_topic(GtkWindow *window, GtkWidget *picker, GtkWidget *choice)
{
    /* The ten-topic list can exceed a compact viewport; scroll with real wheel input before clicking. */
    for (unsigned attempt = 0; choice && attempt < 16; ++attempt) {
        graphene_rect_t item, viewport;
        if (!gtk_widget_compute_bounds(choice, GTK_WIDGET(window), &item) ||
            !gtk_widget_compute_bounds(picker, GTK_WIDGET(window), &viewport)) return false;
        if (item.origin.y >= viewport.origin.y &&
            item.origin.y + item.size.height <= viewport.origin.y + viewport.size.height)
            return click_widget(window, choice);
        if (!pointer_button(window, picker, item.origin.y < viewport.origin.y ? 4 : 5)) return false;
    }
    return false;
}

static bool phone_guide(GtkWindow *guide, unsigned width, unsigned height)
{
    int requested_width, requested_height;
    gtk_window_get_default_size(guide, &requested_width, &requested_height);
    GtkWidget *pages = find_name(GTK_WIDGET(guide), "marscalc-help-pages");
    GtkWidget *navigation = find_name(GTK_WIDGET(guide), "marscalc-help-navigation");
    GtkWidget *topics = find_name(GTK_WIDGET(guide), "marscalc-help-topics");
    GtkWidget *page = pages ? gtk_stack_get_visible_child(GTK_STACK(pages)) : NULL;
    return requested_width == (int)width && requested_height == (int)height &&
           gtk_widget_get_width(GTK_WIDGET(guide)) <= (int)width &&
           gtk_widget_get_height(GTK_WIDGET(guide)) <= (int)height &&
           GTK_IS_BOX(gtk_window_get_child(guide)) && page && navigation && topics &&
           !gtk_window_get_transient_for(guide) && gtk_widget_get_mapped(topics) &&
           gtk_widget_get_height(topics) >= 40 && !gtk_widget_get_mapped(navigation) &&
           gtk_widget_get_height(page) >= (int)height / 2 &&
           gtk_widget_get_width(page) >= (int)width - 40;
}

static bool phone_reading_text(GtkWidget *widget)
{
    if (GTK_IS_LABEL(widget) && gtk_widget_get_mapped(widget) && gtk_label_get_selectable(GTK_LABEL(widget))) return false;
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        if (!phone_reading_text(child)) return false;
    return true;
}

static bool phone_windows(calc_help_t *help, GtkWindow *guide, GtkWindow *about, const char *capture)
{
    if (!guide || !about) return check(false, "Phone Help and About fixtures exist");
    calc_help_set_phone_size(help, 369, 722);
    GtkWidget *pages = find_name(GTK_WIDGET(guide), "marscalc-help-pages");
    gtk_stack_set_visible_child_name(GTK_STACK(pages), "usage");
    gtk_window_present(guide);
    settle();
    bool ok = check(phone_guide(guide, 369, 722),
                    "Phone Help replaces the calculator with full-width content and a large Topics control");
    GtkWindow *parent = NULL;
    for (GList *item = gtk_application_get_windows(gtk_window_get_application(guide)); item; item = item->next)
        if (!g_strcmp0(gtk_window_get_title(item->data), "Help verification parent")) parent = item->data;
    ok = check(parent && !gtk_widget_get_visible(GTK_WIDGET(parent)),
               "Mobile Help hides the calculator and is presented as the primary browser surface") && ok;
    if (capture) ok = check(image(GTK_WIDGET(guide), capture, "phone-help-portrait"), "Capture portrait Help") && ok;
    GtkWidget *topics = find_name(GTK_WIDGET(guide), "marscalc-help-topics");
    GtkWidget *picker = find_name(GTK_WIDGET(guide), "marscalc-help-topic-picker");
    GtkWidget *start = find_name(GTK_WIDGET(guide), "marscalc-help-topic-start");
    ok = check(click_widget(guide, topics) && gtk_widget_get_mapped(picker) && !gtk_widget_get_mapped(pages) &&
                gtk_widget_get_height(picker) >= 722 / 2 && gtk_widget_get_height(start) >= 44 &&
                gtk_widget_get_native(picker) == GTK_NATIVE(guide),
                "Pointer click opens a full-height topic picker inside the same mobile surface") && ok;
    if (capture) ok = check(image(GTK_WIDGET(guide), capture, "phone-help-topics"), "Capture full-screen topic picker") && ok;
    ok = click_widget(guide, start) && ok;
    ok = check(!g_strcmp0(gtk_stack_get_visible_child_name(GTK_STACK(pages)), "start") &&
                !gtk_widget_get_visible(picker) && gtk_widget_get_mapped(pages),
                "Pointer selection returns from the topic picker to the chosen article") && ok;
    const char *const choices[] = {"usage", "start", "entry", "functions", "representations", "precision", "memory",
                                   "shortcuts", "sessions", "reference", "start"};
    bool navigated = true;
    for (unsigned i = 0; navigated && i < G_N_ELEMENTS(choices); ++i) {
        char *name = g_strdup_printf("marscalc-help-topic-%s", choices[i]);
        GtkWidget *choice = find_name(GTK_WIDGET(guide), name);
        g_free(name);
        navigated = click_widget(guide, topics) && click_topic(guide, picker, choice) &&
                    !g_strcmp0(gtk_stack_get_visible_child_name(GTK_STACK(pages)), choices[i]) &&
                    !gtk_widget_get_mapped(picker) && phone_guide(guide, 369, 722) && phone_reading_text(GTK_WIDGET(guide));
        if (!navigated) fprintf(stderr, "Could not navigate to mobile topic %s; selected %s\n", choices[i],
                               gtk_stack_get_visible_child_name(GTK_STACK(pages)));
    }
    ok = check(navigated, "Every mobile topic fits the viewport and leaves reading text unselectable for scrolling") && ok;
    GtkEditable *search = GTK_EDITABLE(find_name(GTK_WIDGET(guide), "marscalc-help-search"));
    gtk_editable_set_text(search, "precision");
    gtk_editable_select_region(search, 0, -1);
    int selection_start, selection_end;
    ok = check(!gtk_editable_get_selection_bounds(search, &selection_start, &selection_end) &&
                !strcmp(gtk_editable_get_text(search), "precision"),
                "Mobile search accepts text without highlighting a selected range") && ok;
    gtk_editable_set_text(search, "");
    settle();
    gtk_stack_set_visible_child_name(GTK_STACK(pages), "start");
    ok = check(click_widget(guide, topics) && click_widget(guide, topics) &&
                gtk_widget_get_mapped(pages) && !gtk_widget_get_mapped(picker),
                "Back to article returns without changing the selected topic") && ok;
    gtk_window_present(about);
    settle();
    ok = check(gtk_widget_has_css_class(GTK_WIDGET(guide), "phone") &&
                    gtk_widget_has_css_class(GTK_WIDGET(about), "phone") &&
                    gtk_widget_get_width(GTK_WIDGET(about)) <= 369 &&
                    gtk_widget_get_height(GTK_WIDGET(about)) <= 722 &&
                    GTK_IS_SCROLLED_WINDOW(gtk_window_get_child(about)),
                    "Phone About fits portrait with independently scrollable content") && ok;
    GtkWidget *tabs = find_name(GTK_WIDGET(about), "marscalc-about-tabs");
    bool captions = tabs != NULL;
    for (GtkWidget *button = tabs ? gtk_widget_get_first_child(tabs) : NULL; button;
         button = gtk_widget_get_next_sibling(button)) {
        GtkWidget *label = GTK_IS_BUTTON(button) ? gtk_button_get_child(GTK_BUTTON(button)) : NULL;
        if (GTK_IS_LABEL(label)) captions = !gtk_label_get_wrap(GTK_LABEL(label)) && captions;
    }
    ok = check(captions, "Phone About keeps its tab captions on one line") && ok;
    ok = check(about_tab(about, "Credits") && has_text(GTK_WIDGET(about), "Numerical engine"),
                "Phone Credits retain their acknowledgements and working tabs") && ok;
    calc_help_set_phone_size(help, 712, 348);
    settle();
    ok = check(gtk_widget_get_width(GTK_WIDGET(about)) <= 712 &&
                gtk_widget_get_height(GTK_WIDGET(about)) <= 348,
                "Rotating while About has focus fits the landscape viewport") && ok;
    calc_help_set_phone_size(help, 0, 0);
    int width, height;
    gtk_window_get_default_size(about, &width, &height);
    ok = check(width == 480 && height == 332, "Invalid phone sizes preserve the last valid compact viewport") && ok;
    gtk_window_close(about);
    gtk_window_present(guide);
    settle();
    ok = check(phone_guide(guide, 712, 348), "Phone Help fills landscape with independently scrolling topic content") && ok;
    if (capture) ok = check(image(GTK_WIDGET(guide), capture, "phone-help-landscape"), "Capture landscape Help") && ok;
    gtk_window_close(guide);
    ok = check(parent && gtk_widget_get_visible(GTK_WIDGET(parent)),
                "Closing mobile Help restores the calculator view") && ok;
    calc_help_set_phone_size(help, 369, 722);
    gtk_window_present(guide);
    settle();
    ok = check(phone_guide(guide, 369, 722) &&
                !g_strcmp0(gtk_stack_get_visible_child_name(GTK_STACK(pages)), "start"),
                "Reopening portrait Help preserves the selected topic and full-screen layout") && ok;
    return ok;
}

int main(int argc, char **argv)
{
    if (argc != 2 && argc != 3 && argc != 4) return 2;
    if (argc == 4 && strcmp(argv[2], "--phone")) return 2;
    gtk_init();
    GtkApplication *application = gtk_application_new("org.mars.help-verification", G_APPLICATION_NON_UNIQUE);
    GError *error = NULL;
    if (!g_application_register(G_APPLICATION(application), NULL, &error)) {
        g_printerr("Help verification could not register: %s\n", error ? error->message : "unknown error");
        g_clear_error(&error);
        g_object_unref(application);
        return 1;
    }
    GtkWidget *parent = g_object_ref_sink(gtk_application_window_new(application));
    gtk_widget_add_css_class(parent, "calculator");
    gtk_window_set_title(GTK_WINDOW(parent), "Help verification parent");
    calc_help_t *help = calc_help_new(GTK_APPLICATION_WINDOW(parent));
    GtkWidget *body = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0), *keypad = gtk_grid_new();
    gtk_box_append(GTK_BOX(body), calc_help_button(help));
    gtk_box_append(GTK_BOX(body), keypad);
    gtk_window_set_child(GTK_WINDOW(parent), body);
    calc_help_bind_keypad(help, keypad);
    gtk_window_present(GTK_WINDOW(parent));
    char **accelerators = gtk_application_get_accels_for_action(application, "win.help");
    GMenuModel *menu = gtk_menu_button_get_menu_model(GTK_MENU_BUTTON(calc_help_button(help)));
    bool ok = check(accelerators && accelerators[0] && !strcmp(accelerators[0], "F1") &&
                    g_menu_model_get_n_items(menu) == 3, "Separate Help menu and F1 binding");
    g_strfreev(accelerators);
    g_action_group_activate_action(G_ACTION_GROUP(parent), "help", NULL);
    settle();
    GtkWindow *guide = find_window(application, "Marscalc Help");
    GtkWidget *search = guide ? find_name(GTK_WIDGET(guide), "marscalc-help-search") : NULL;
    GtkWidget *pages = guide ? find_name(GTK_WIDGET(guide), "marscalc-help-pages") : NULL;
    GtkWidget *empty = guide ? find_name(GTK_WIDGET(guide), "marscalc-help-empty") : NULL;
    bool created = guide && search && pages && empty && gtk_window_get_transient_for(guide) == GTK_WINDOW(parent);
    ok = check(created && !gtk_window_get_modal(guide) && gtk_widget_is_sensitive(parent),
               "Offline guide is non-modal and leaves its calculator window usable") && ok;
    if (created) {
        ok = check(!mentions_stack(GTK_WIDGET(guide)),
                   "Every Infix topic, shortcut, reference introduction and search index omits stack references") && ok;
        ok = check(shortcut_mode_text(gtk_stack_get_child_by_name(GTK_STACK(pages), "shortcuts"), false),
                   "Infix shortcuts distinguish expression entry, factorial, parentheses, editing and evaluation") && ok;
        ok = check(precision_practice(pages),
                   "Help offers a usable practice slider with live readout and the same precision steps as Settings") && ok;
        GtkWidget *usage = gtk_stack_get_child_by_name(GTK_STACK(pages), "usage");
        GtkWidget *orientation = usage ? find_name(usage, "marscalc-help-usage") : NULL;
        GtkWidget *preview = usage ? find_name(usage, "marscalc-help-recursive-screenshot") : NULL;
        GFile *image_file = GTK_IS_PICTURE(preview) ? gtk_picture_get_file(GTK_PICTURE(preview)) : NULL;
        const char *filename = image_file ? g_file_peek_path(image_file) : NULL;
        ok = check(usage && orientation && GTK_IS_PICTURE(preview) &&
                   !g_strcmp0(gtk_stack_get_visible_child_name(GTK_STACK(pages)), "usage") &&
                   GDK_IS_TEXTURE(gtk_picture_get_paintable(GTK_PICTURE(preview))) &&
                   filename && g_str_has_suffix(filename, "help-usage.png") &&
                   has_text(usage, "What the green ticks mean") && has_text(usage, "Previous key") &&
                   find_class(usage, "help-keypad-tick"),
                   "Help opens with orientation, one packaged nested screenshot, practice guidance and the tick legend") && ok;
        GdkPaintable *still = preview ? gtk_picture_get_paintable(GTK_PICTURE(preview)) : NULL;
        ok = check(still && gtk_widget_get_width(preview) >= gtk_widget_get_width(orientation) - 1 &&
                   fabs(gtk_widget_get_height(preview) - gtk_widget_get_width(preview) /
                        gdk_paintable_get_intrinsic_aspect_ratio(still)) < 2,
                   "The still screenshot fills the topic width and reserves its proportional height") && ok;
        settle();
        ok = check(still && gtk_picture_get_paintable(GTK_PICTURE(preview)) == still,
                   "The packaged Help screenshot remains the same image without runtime captures") && ok;
        GtkWidget *functions = gtk_stack_get_child_by_name(GTK_STACK(pages), "functions");
        GtkWidget *heading = find_class(functions, "help-title");
        gtk_stack_set_visible_child(GTK_STACK(pages), functions);
        if (heading) gtk_widget_grab_focus(heading);
        settle();
        ok = check(heading && gtk_window_get_focus(guide) == heading && labels_unselected(heading),
                   "Focusing a topic heading preserves its theme colour without automatic text selection") && ok;
        int selection_start = 0, selection_end = 0;
        if (heading) gtk_label_select_region(GTK_LABEL(heading), 0, 1);
        ok = check(heading && gtk_label_get_selection_bounds(GTK_LABEL(heading), &selection_start, &selection_end) &&
                   selection_end > selection_start,
                   "Help text remains manually selectable for copying") && ok;
        if (heading) gtk_label_select_region(GTK_LABEL(heading), 0, 0);
        gtk_stack_set_visible_child(GTK_STACK(pages), usage);
        gtk_widget_grab_focus(search);
        GtkWidget *start = gtk_stack_get_child_by_name(GTK_STACK(pages), "start");
        GtkWidget *cog = find_name(start, "marscalc-help-cog");
        GtkWidget *indicator = find_class(start, "setting-indicator");
        GtkWidget *numeric = find_class(start, "numeric"), *exponent = find_class(start, "exponent-control");
        ok = check(cog && GTK_IS_MENU_BUTTON(cog) &&
                   !g_strcmp0(gtk_menu_button_get_icon_name(GTK_MENU_BUTTON(cog)), "emblem-system-symbolic") &&
                   gtk_widget_has_css_class(cog, "titlebar-menu") && !gtk_widget_get_can_target(cog) &&
                   indicator && GTK_IS_BUTTON(indicator) && gtk_widget_has_css_class(indicator, "titlebar-control") &&
                   !gtk_widget_has_css_class(indicator, "key") && numeric && exponent &&
                   gtk_widget_has_css_class(numeric, "key") && gtk_widget_has_css_class(exponent, "key") &&
                   !GTK_IS_BUTTON(numeric),
                   "Help reuses native title-bar indicators, icon menus and keypad styles without calculator actions") && ok;
        static const char *const infix_sequence[] = {"2", "+", "3", "×", "4", "="};
        ok = check(start_sequence(start, 1, infix_sequence, G_N_ELEMENTS(infix_sequence)) &&
                   has_text(start, "Expression: 2 + (3 × 4) = 14.") &&
                   has_text(start, "Expression: 2 + (3 × i) = 2 + 3i.") &&
                   has_text(start, "In Infix") && !has_text(start, "Enter↑"),
                   "Infix Getting started shows expression order and its equals key") && ok;
        GtkWidget *rpn_page = gtk_stack_get_child_by_name(GTK_STACK(pages), "entry");
        GtkWidget *representations = gtk_stack_get_child_by_name(GTK_STACK(pages), "representations");
        static const char *const fraction_infix_keys[] = {
            "AC", "1", "a/b", "2", "+", "1", "a/b", "3", "=", "Frac", "×", "6", "="
        };
        static const char *const mixed_infix_keys[] = {"AC", "1", "a/b", "2", "a b/c", "3", "=", "Frac"};
        static const char *const mixed_infix_calculation[] = {
            "AC", "1", "a/b", "2", "a b/c", "3", "+", "2", "a/b", "1", "a b/c", "3", "="
        };
        ok = check(has_text(representations, "Entering a fraction") &&
                   has_text(representations, "Infix fraction calculation: 1/2 + 1/3 = 5/6") &&
                   has_text(representations, "Mixed numbers in Infix: one and two thirds") &&
                   has_text(representations, "1⅔") && !has_text(representations, "RPN fraction calculation") &&
                   topic_sequence(find_name(representations, "marscalc-help-representations"), 1,
                                  fraction_infix_keys, G_N_ELEMENTS(fraction_infix_keys)) &&
                   topic_sequence(find_name(representations, "marscalc-help-representations"), 2,
                                  mixed_infix_keys, G_N_ELEMENTS(mixed_infix_keys)) &&
                   has_text(representations, "Calculate with mixed fractions: 1⅔ + 2⅓ = 4") &&
                   topic_sequence(find_name(representations, "marscalc-help-representations"), 3,
                                  mixed_infix_calculation, G_N_ELEMENTS(mixed_infix_calculation)),
                   "Infix Help illustrates fraction entry, exact arithmetic, continuation and mixed numbers") && ok;
        ok = check(has_text(representations, "Infix example — select DEG first.") &&
                   has_text(representations, "36.45345524° = 36°27′12.438864″") &&
                   has_text(representations, "0°40′00″") && has_text(representations, "38°11′49.870831″") &&
                   !has_text(representations, "RPN example — select RAD first."),
                   "Infix DMS help shows a decimal-degree keypad example with its six-place seconds") && ok;
        ok = check(has_text(rpn_page, "A function always takes input that follows it") &&
                   has_text(rpn_page, "click ans and )") && has_text(rpn_page, "operator shortcut for ^2"),
                   "Infix Help consistently explains prefix calls, explicit ans and literal operator shortcuts") && ok;
        ok = check(!g_strcmp0(gtk_stack_page_get_title(gtk_stack_get_page(GTK_STACK(pages), rpn_page)),
                             "Key sequence entry") && infix_walkthroughs(rpn_page, false) &&
                   practice_answers(rpn_page, false, false) && pinned_practice_formulas(rpn_page, pages, false),
                   "Infix RAD uses its own topic title, single-display key traces and the same practice questions") && ok;
        calc_help_set_angle_mode(help, true);
        ok = check(infix_walkthroughs(rpn_page, true) && practice_answers(rpn_page, false, true) &&
                   pinned_practice_formulas(rpn_page, pages, false),
                   "Infix DEG refreshes single-display typing and mathematical practice working") && ok;
        calc_help_set_angle_mode(help, false);
        calc_help_set_key_mode(help, true);
        ok = check(mentions_stack(GTK_WIDGET(guide)), "RPN retains its stack-specific help and search text") && ok;
        ok = check(has_text(representations, "RPN example — select RAD first.") &&
                   has_text(representations, "π/6 radians = 30°00′00″") &&
                   has_text(representations, "0°40′00″") && has_text(representations, "38°11′49.870831″") &&
                   !has_text(representations, "Infix example — select DEG first."),
                   "RPN DMS help shows native π divided by six and explains restoring decimal radians") && ok;
        static const char *const fraction_rpn_keys[] = {
            "AC", "1", "a/b", "2", "Enter↑", "1", "a/b", "3", "+", "Frac", "6", "×"
        };
        static const char *const mixed_rpn_keys[] = {"AC", "1", "a/b", "2", "a b/c", "3", "Enter↑", "Frac"};
        static const char *const mixed_rpn_calculation[] = {
            "AC", "1", "a/b", "2", "a b/c", "3", "Enter↑", "2", "a/b", "1", "a b/c", "3", "+"
        };
        ok = check(has_text(representations, "RPN fraction calculation: 1/2 + 1/3 = 5/6") &&
                   has_text(representations, "Mixed numbers in RPN: one and two thirds") &&
                   !has_text(representations, "Infix fraction calculation") &&
                   topic_sequence(find_name(representations, "marscalc-help-representations"), 1,
                                  fraction_rpn_keys, G_N_ELEMENTS(fraction_rpn_keys)) &&
                   topic_sequence(find_name(representations, "marscalc-help-representations"), 2,
                                  mixed_rpn_keys, G_N_ELEMENTS(mixed_rpn_keys)) &&
                   has_text(representations, "Calculate with mixed fractions: 1⅔ + 2⅓ = 4") &&
                   topic_sequence(find_name(representations, "marscalc-help-representations"), 3,
                                  mixed_rpn_calculation, G_N_ELEMENTS(mixed_rpn_calculation)),
                   "RPN Help illustrates two fractional operands, Enter, addition and subsequent multiplication") && ok;
        ok = check(shortcut_mode_text(gtk_stack_get_child_by_name(GTK_STACK(pages), "shortcuts"), true),
                   "Switching to RPN replaces insertion shortcuts with immediate operations and operand entry") && ok;
        ok = check(!g_strcmp0(gtk_stack_page_get_title(gtk_stack_get_page(GTK_STACK(pages), rpn_page)),
                             "RPN and the stack"), "Changing mode restores the RPN topic title") && ok;
        ok = check(practice_answers(rpn_page, true, false),
                   "RAD exercises reveal and hide their own answer, working and suggested calculator keys") && ok;
        ok = check(walkthroughs(rpn_page, false) && has_text(rpn_page, "sin(π/6)") &&
                   !has_text(rpn_page, "sin(30°)"),
                   "RAD walkthrough algebra, each forward/backward key and stack state match the current angle mode") && ok;
        ok = check(pinned_formulas(rpn_page, pages),
                   "The full formula fits its pinned panel while scrolling and advancing without shifting content") && ok;
        ok = check(pinned_practice_formulas(rpn_page, pages, true),
                   "Practice fractions stay fixed above grouped keys, release between questions and never shift content") && ok;
        GtkWidget *old_lessons = find_name(rpn_page, "marscalc-help-sequences");
        GtkWidget *old_pin = find_name(rpn_page, "marscalc-entry-pinned-formula");
        GWeakRef lesson_lifetime, formula_lifetime;
        g_weak_ref_init(&lesson_lifetime, G_OBJECT(old_lessons));
        g_weak_ref_init(&formula_lifetime, G_OBJECT(gtk_widget_get_first_child(old_pin)));
        calc_help_set_angle_mode(help, true);
        settle();
        GObject *retained_lessons = g_weak_ref_get(&lesson_lifetime);
        GObject *retained_formula = g_weak_ref_get(&formula_lifetime);
        ok = check(!retained_formula, "Changing angle mode releases the preceding pinned practice formula") && ok;
        g_clear_object(&retained_formula);
        g_weak_ref_clear(&formula_lifetime);
        ok = check(!retained_lessons && walkthroughs(rpn_page, true) && has_text(rpn_page, "sin(30°)") &&
                   !has_text(rpn_page, "sin(π/6)"),
                   "Changing to DEG replaces and releases the RAD walkthrough and updates every snapshot") && ok;
        ok = check(practice_answers(rpn_page, true, true) && pinned_practice_formulas(rpn_page, pages, false),
                   "DEG exercises refresh their angles and independently revealable answers") && ok;
        g_clear_object(&retained_lessons);
        g_weak_ref_clear(&lesson_lifetime);
        calc_help_set_angle_mode(help, false);
        GtkWidget *reference = gtk_stack_get_child_by_name(GTK_STACK(pages), "reference");
        GtkWidget *list = reference ? find_list(reference) : NULL;
        unsigned rows = 0;
        for (GtkWidget *row = list ? gtk_widget_get_first_child(list) : NULL; row; row = gtk_widget_get_next_sibling(row))
            ++rows;
        ok = check(rows == calc_function_count(), "Function reference includes every catalogue name and alias") && ok;
        bool descriptions = true;
        for (size_t i = 0; i < calc_function_count(); ++i) {
            const calc_function_t *function = calc_function_at(i);
            descriptions = function->description && *function->description &&
                           has_text(function_row(list, function->name), function->description) && descriptions;
        }
        ok = check(descriptions, "Every reference function has its maintained mathematical description") && ok;
        ok = check(function_key(list, "sqrt", "√x", true) && function_key(list, "factorial", "!", true) &&
                   function_key(list, "gamma", "Γ", false) && function_key(list, "floor", "", false),
                   "Reference shows actual key captions and leaves absent-key ticks hidden") && ok;
        bool modes = true;
        for (unsigned mode = 0; mode < 4; ++mode)
            for (unsigned i = 0; i < CALC_TRIG_KEYS; ++i) {
                const calc_trig_key_t *key = calc_keypad_trig(mode, i);
                modes = function_key(list, key->operation, key->label, true) && modes;
            }
        ok = check(modes, "All ordinary, inverse, hyperbolic and inverse hyperbolic trig keys receive ticks") && ok;
        calc_help_set_key_mode(help, true);
        static const char *const rpn_sequence[] = {"2", "Enter↑", "3", "Enter↑", "4", "×", "+"};
        static const char *const complex_sequence[] = {"2", "Enter↑", "3", "Enter↑", "i", "×", "+"};
        ok = check(start_sequence(start, 1, rpn_sequence, G_N_ELEMENTS(rpn_sequence)) &&
                   start_sequence(start, 2, complex_sequence, G_N_ELEMENTS(complex_sequence)) &&
                   has_text(start, "Expression: 2 + (3 × 4) = 14.") &&
                   has_text(start, "Expression: 2 + (3 × i) = 2 + 3i.") &&
                   has_text(start, "In RPN") && has_text(start, "push their numerical values onto the stack") &&
                   !has_text(start, "In Infix"),
                   "RPN Getting started shows stack sequences and immediate constant pushes") && ok;
        ok = check(function_key(list, "arcsin", "sin⁻¹", true) && function_key(list, "arccos", "cos⁻¹", true) &&
                   function_key(list, "^", "yˣ", true) &&
                   function_key(list, "root", "ˣ√y", false) &&
                   has_text(function_row(list, "atan2"), "RPN: y → Enter → x → atan2"),
                   "Aliases share key availability and RPN guidance preserves operand order") && ok;
        for (unsigned count = 0; count <= 32; ++count) {
            calc_help_set_extra_keys(help, count);
            bool availability = true;
            for (unsigned i = 0; i < CALC_SHORTCUT_KEYS; ++i) {
                const calc_key_t *key = calc_keypad_shortcut(i);
                unsigned rank = calc_keypad_shortcut_rank(key->operation);
                availability = function_key(list, key->operation, i == CALC_SHORTCUT_ROOT ? "ˣ√y" : key->label,
                                            rank <= count) && availability;
            }
            if (!availability) g_printerr("Optional-key reference mismatch at count=%u\n", count);
            descriptions = availability && descriptions;
        }
        ok = check(descriptions && function_key(list, "normal_quantile", "Φ⁻¹(p)", true) &&
                   function_key(list, "cubrt", "∛x", true) && function_key(list, "floor", "", false),
                   "All optional-key counts and their aliases update live without marking menu-only functions") && ok;
        gtk_editable_set_text(GTK_EDITABLE(search), "Φ⁻¹(p)");
        settle();
        ok = check(gtk_widget_get_child_visible(function_row(list, "normal_inv")) &&
                   gtk_widget_get_child_visible(function_row(list, "normal_quantile")) &&
                   !gtk_widget_get_child_visible(function_row(list, "sqrt")),
                   "Function search finds the labels printed on keypad buttons") && ok;
        gtk_editable_set_text(GTK_EDITABLE(search), "quadrant-aware");
        settle();
        ok = check(gtk_widget_get_child_visible(function_row(list, "atan2")) &&
                   !gtk_widget_get_child_visible(function_row(list, "sqrt")),
                   "Function search includes plain-language mathematical guidance") && ok;
        calc_help_set_key_mode(help, false);
        ok = check(!mentions_stack(GTK_WIDGET(guide)),
                   "Switching back to Infix removes stack wording from all topics and their search indices") && ok;
        ok = check(infix_walkthroughs(rpn_page, false) && practice_answers(rpn_page, false, false) &&
                   !g_strcmp0(gtk_stack_page_get_title(gtk_stack_get_page(GTK_STACK(pages), rpn_page)),
                              "Key sequence entry"),
                   "Returning to Infix rebuilds the entry topic and removes RPN stack snapshots and instructions") && ok;
        calc_help_set_extra_keys(help, 0);
        ok = check(start_sequence(start, 1, infix_sequence, G_N_ELEMENTS(infix_sequence)) &&
                   has_text(start, "In Infix") && !has_text(start, "Enter↑"),
                   "An open Getting started page follows changes back to Infix") && ok;
        ok = check(function_key(list, "^", "xʸ", true) && function_key(list, "root", "ⁿ√x", false) &&
                   has_text(function_row(list, "root"), "Infix: type root("),
                   "Switching to Infix restores its captions and typed-call instructions") && ok;
        calc_help_set_key_mode(help, true);
        gtk_editable_set_text(GTK_EDITABLE(search), "pending operand");
        settle();
        ok = check(gtk_stack_page_get_visible(gtk_stack_get_page(GTK_STACK(pages), start)),
                   "Getting started search indexes the displayed RPN instructions") && ok;
        calc_help_set_key_mode(help, false);
        ok = check(!g_strcmp0(gtk_editable_get_text(GTK_EDITABLE(search)), "pending operand") &&
                   !gtk_stack_page_get_visible(gtk_stack_get_page(GTK_STACK(pages), start)),
                   "Changing mode refreshes the topic search index while retaining the search query") && ok;
        gtk_editable_set_text(GTK_EDITABLE(search), "EE");
        settle();
        ok = check(gtk_stack_page_get_visible(gtk_stack_get_page(GTK_STACK(pages), start)),
                   "Help search includes captions shown by its native control illustrations") && ok;
        gtk_editable_set_text(GTK_EDITABLE(search), "mixed fractions");
        settle();
        ok = check(!g_strcmp0(gtk_stack_get_visible_child_name(GTK_STACK(pages)), "representations") &&
                   gtk_stack_page_get_visible(gtk_stack_get_page(GTK_STACK(pages), representations)) &&
                   has_text(representations, "Mixed fractions combine a whole number and a proper fraction") &&
                   has_text(representations, "Calculate with mixed fractions: 1⅔ + 2⅓ = 4"),
                   "Searching mixed fractions finds offline entry and calculation instructions") && ok;
        gtk_editable_set_text(GTK_EDITABLE(search), "INVEI");
        settle();
        rows = 0;
        for (GtkWidget *row = list ? gtk_widget_get_first_child(list) : NULL; row; row = gtk_widget_get_next_sibling(row))
            if (gtk_widget_get_child_visible(row)) ++rows;
        if (rows != 1 || g_strcmp0(gtk_stack_get_visible_child_name(GTK_STACK(pages)), "reference"))
            g_printerr("Inverse search: page=%s; rows=%u; query=%s\n",
                        gtk_stack_get_visible_child_name(GTK_STACK(pages)), rows,
                        gtk_editable_get_text(GTK_EDITABLE(search)));
        ok = check(!g_strcmp0(gtk_stack_get_visible_child_name(GTK_STACK(pages)), "reference") && rows == 1,
                   "Case-insensitive search finds mixed-case inverse names") && ok;
        gtk_editable_set_text(GTK_EDITABLE(search), "__no_such_help_topic__");
        settle();
        ok = check(gtk_widget_get_visible(empty) && !gtk_widget_get_visible(pages), "No-match search is explicit") && ok;
        g_action_group_activate_action(G_ACTION_GROUP(parent), "shortcuts", NULL);
        settle();
        ok = check(!g_strcmp0(gtk_stack_get_visible_child_name(GTK_STACK(pages)), "shortcuts") &&
                   !*gtk_editable_get_text(GTK_EDITABLE(search)) && gtk_widget_get_visible(pages),
                   "Keyboard shortcuts clears an old query and selects its page") && ok;
        ok = check(shortcut_mode_text(gtk_stack_get_child_by_name(GTK_STACK(pages), "shortcuts"), false),
                   "Returning to Infix restores its own shortcut rows and descriptions") && ok;
        GtkWidget *grid = find_name(GTK_WIDGET(guide), "marscalc-help-shortcuts");
        bool keyboard_styles = GTK_IS_GRID(grid);
        int key_height = -1;
        for (int row = 1; keyboard_styles && row <= 20; ++row) {
            GtkWidget *keys = gtk_grid_get_child_at(GTK_GRID(grid), 0, row);
            keyboard_styles = keys != NULL;
            unsigned key_count = 0;
            for (GtkWidget *key = keys ? gtk_widget_get_first_child(keys) : NULL; key;
                 key = gtk_widget_get_next_sibling(key)) {
                if (gtk_widget_has_css_class(key, "keyboard-joiner")) continue;
                keyboard_styles = gtk_widget_has_css_class(key, "keyboard-key") &&
                                  !gtk_widget_has_css_class(key, "key") && keyboard_styles;
                if (key_height < 0) key_height = gtk_widget_get_height(key);
                keyboard_styles = key_height > 0 && gtk_widget_get_height(key) == key_height && keyboard_styles;
                ++key_count;
            }
            keyboard_styles = key_count > 0 && keyboard_styles;
        }
        GtkWidget *multiply = grid ? gtk_grid_get_child_at(GTK_GRID(grid), 0, 10) : NULL;
        GtkWidget *percent = grid ? gtk_grid_get_child_at(GTK_GRID(grid), 0, 14) : NULL;
        GtkWidget *undo = grid ? gtk_grid_get_child_at(GTK_GRID(grid), 0, 3) : NULL;
        ok = check(keyboard_styles && multiply && percent && undo && has_text(multiply, "Shift") &&
                   has_text(multiply, "8") && has_text(multiply, "*") &&
                   has_text(percent, "Shift") && has_text(percent, "5") && has_text(percent, "%") &&
                   has_text(undo, "Ctrl") && has_text(undo, "Z") && !has_text(undo, "Ctrl+Z"),
                   "UK keyboard examples show both symbol legends and equally tall keycaps, including modifiers") && ok;
        GtkWidget *multiply_key = multiply ? find_class(multiply, "keyboard-dual-key") : NULL;
        GtkWidget *upper = find_class(multiply_key, "keyboard-upper-legend");
        GtkWidget *lower = find_class(multiply_key, "keyboard-lower-legend");
        GtkWidget *legends = find_class(multiply_key, "keyboard-legends");
        ok = check(upper && lower && legends && has_text(upper, "*") && has_text(lower, "8") &&
                   gtk_widget_get_halign(legends) == GTK_ALIGN_CENTER &&
                   gtk_widget_get_valign(legends) == GTK_ALIGN_CENTER &&
                   gtk_widget_has_css_class(upper, "keyboard-used-legend") &&
                   gtk_widget_has_css_class(lower, "keyboard-other-legend") &&
                   has_text(grid, "UK keyboard example") && has_text(GTK_WIDGET(guide), "On another layout"),
                   "Centred key legends show shifted above unshifted characters and distinguish other layouts") && ok;
        ok = check(!has_text(grid, "Keypad Enter") && has_text(GTK_WIDGET(guide), "numeric keypad is not required"),
                   "The keyboard guide uses the main Enter key and explains compact keyboards") && ok;
        ok = check(has_text(grid, "Redo the last undone transaction; Ctrl+Y also works."),
                   "Both entry modes document Ctrl+Shift+Z and Ctrl+Y for transaction Redo") && ok;
        GtkWidget *description = grid ? gtk_grid_get_child_at(GTK_GRID(grid), 1, 5) : NULL;
        int wide_height = description ? gtk_widget_get_height(description) : 0;
        ok = check(shortcut_columns(grid), "Shortcut keycaps and descriptions occupy aligned columns") && ok;
        gtk_window_set_default_size(guide, 640, 600);
        settle();
        ok = check(shortcut_columns(grid) && description && gtk_widget_get_height(description) > wide_height,
                   "Narrow Help wraps descriptions within their column without overlapping keys") && ok;
        gtk_editable_set_text(GTK_EDITABLE(search), "Ctrl+Z");
        settle();
        GtkWidget *shortcut_page = gtk_stack_get_child_by_name(GTK_STACK(pages), "shortcuts");
        ok = check(gtk_stack_page_get_visible(gtk_stack_get_page(GTK_STACK(pages), shortcut_page)),
                   "Help search includes the structured shortcut rows") && ok;
        g_action_group_activate_action(G_ACTION_GROUP(parent), "shortcuts", NULL);
        gtk_window_set_default_size(guide, 900, 600);
        settle();
        gtk_window_close(guide);
        settle();
        g_action_group_activate_action(G_ACTION_GROUP(parent), "help", NULL);
        settle();
        ok = check(guide == find_window(application, "Marscalc Help") && gtk_widget_get_visible(GTK_WIDGET(guide)),
                   "Closing and reopening Help reuses its window") && ok;
    }
    g_action_group_activate_action(G_ACTION_GROUP(parent), "about", NULL);
    settle();
    GtkWindow *about = find_window(application, "About Marscalc");
    bool about_ok = GTK_IS_ABOUT_DIALOG(about);
    if (about_ok) {
        const char *details = gtk_about_dialog_get_system_information(GTK_ABOUT_DIALOG(about));
        const char *const *authors = gtk_about_dialog_get_authors(GTK_ABOUT_DIALOG(about));
        about_ok = gtk_about_dialog_get_license_type(GTK_ABOUT_DIALOG(about)) == GTK_LICENSE_MIT_X11 &&
                   authors && !g_strcmp0(authors[0], "Rob Parry") && !authors[1] &&
                   !g_strcmp0(gtk_about_dialog_get_copyright(GTK_ABOUT_DIALOG(about)), "Copyright © 2026 Rob Parry") &&
                   !g_strcmp0(gtk_about_dialog_get_program_name(GTK_ABOUT_DIALOG(about)), "Mars Desktop Calculator") &&
                   gtk_about_dialog_get_version(GTK_ABOUT_DIALOG(about))[0] && details &&
                   strstr(details, "Executable:") && strstr(details, "MARS (libmarsnum)") &&
                   strstr(details, "Arithmetic: exact integers and fractions; multiprecision real and complex values") &&
                   !strstr(details, "GNU GMP") && !strstr(details, "GNU MPFR") && !strstr(details, "GNU MPC");
    }
    ok = check(about_ok, "About identifies the build, executable, native numerical engine and licence") && ok;
    if (about_ok) {
        ok = check(about_tab(about, "Credits") && has_text(GTK_WIDGET(about), "Numerical engine") &&
                   has_text(GTK_WIDGET(about), "MARS — native exact and multiprecision arithmetic") &&
                   has_text(GTK_WIDGET(about), "GTK 4") && has_text(GTK_WIDGET(about), "GNU libunistring") &&
                   !has_text(GTK_WIDGET(about), "GNU GMP") && !has_text(GTK_WIDGET(about), "GNU MPFR") &&
                   !has_text(GTK_WIDGET(about), "GNU MPC"),
                   "Credits identify the native engine and current libraries without development-only references") && ok;
        ok = check(about_tab(about, "System") && has_text(GTK_WIDGET(about), "MARS (libmarsnum)") &&
                   has_text(GTK_WIDGET(about), "Arithmetic: exact integers and fractions") && about_tab(about, "About"),
                   "System names native arithmetic and the About tabs remain navigable") && ok;
        GtkWidget *tabs = find_name(GTK_WIDGET(about), "marscalc-about-tabs");
        GtkWidget *focus = gtk_window_get_focus(about);
        ok = check(tabs && focus && gtk_widget_is_ancestor(focus, tabs) && labels_unselected(GTK_WIDGET(about)),
                   "About opens with tab focus and no preselected text") && ok;
        GtkWidget *label = selectable_label(GTK_WIDGET(about));
        int start, end;
        if (label) gtk_label_select_region(GTK_LABEL(label), 0, 1);
        ok = check(label && gtk_label_get_selection_bounds(GTK_LABEL(label), &start, &end) && end > start,
                   "About text remains manually selectable for copying") && ok;
        gtk_window_close(about);
        settle();
        g_action_group_activate_action(G_ACTION_GROUP(parent), "about", NULL);
        settle();
        focus = gtk_window_get_focus(about);
        ok = check(tabs && focus && gtk_widget_is_ancestor(focus, tabs) && labels_unselected(GTK_WIDGET(about)),
                   "Reopening About clears old selection and restores neutral tab focus") && ok;
    }
    string_t *svg = string_new_with("<svg xmlns='http://www.w3.org/2000/svg' width='32' height='32'>"
                                     "<rect width='32' height='32' fill='#d1a14e'/></svg>");
    ok = check(calc_help_set_icon(help, svg) && about_ok &&
               gtk_about_dialog_get_logo(GTK_ABOUT_DIALOG(about)), "Open About accepts the current skin's logo") && ok;
    string_free(svg);
    calc_skins_t *skins = calc_skins_new(argv[1]);
    string_t *css_path = fmt_string("{assets}/calculator.css", FMT(assets, argv[1]));
    file_t *css_file = css_path ? file_new(css_path) : NULL;
    string_t *css = css_file ? file_read_all_text(css_file) : NULL;
    GtkCssProvider *style = gtk_css_provider_new(), *palette = gtk_css_provider_new();
    GdkDisplay *display = gtk_widget_get_display(parent);
    gtk_style_context_add_provider_for_display(display, GTK_STYLE_PROVIDER(style), GTK_STYLE_PROVIDER_PRIORITY_APPLICATION);
    gtk_style_context_add_provider_for_display(display, GTK_STYLE_PROVIDER(palette),
                                               GTK_STYLE_PROVIDER_PRIORITY_APPLICATION + 1);
    if (css) gtk_css_provider_load_from_string(style, string_c_str(css));
    GtkWidget *picture = g_object_ref_sink(gtk_picture_new());
    bool themed = skins && css && created && about_ok;
    for (unsigned i = 0; themed && i < calc_skins_count(skins); ++i) {
        string_t *logo = calc_skin_icon_svg(skins, i);
        themed = logo && calc_skin_apply(skins, i, palette, GTK_PICTURE(picture)) && calc_help_set_icon(help, logo);
        string_free(logo);
        settle();
        GdkRGBA expected, guide_colour, about_colour;
        gtk_widget_get_color(parent, &expected);
        gtk_widget_get_color(GTK_WIDGET(guide), &guide_colour);
        gtk_widget_get_color(GTK_WIDGET(about), &about_colour);
        themed = themed && gdk_rgba_equal(&expected, &guide_colour) && gdk_rgba_equal(&expected, &about_colour);
        GtkWidget *list = find_name(GTK_WIDGET(guide), "marscalc-help-reference");
        GtkWidget *tick = find_class(function_row(list, "sqrt"), "help-keypad-tick");
        GdkRGBA tick_colour;
        gtk_widget_get_color(tick, &tick_colour);
        themed = themed && tick_colour.green > 0.7 && tick_colour.red < 0.4 && tick_colour.blue < 0.5 &&
                 pango_font_description_get_weight(pango_context_get_font_description(gtk_widget_get_pango_context(tick)))
                     >= PANGO_WEIGHT_BOLD;
    }
    ok = check(themed, "Open Help and About follow every shared skin") && ok;
    if (themed)
        ok = check(topic_control_layout(help, guide, pages),
                   "Infix and RPN control rows fit wide and narrow topics without overlapping their prose") && ok;
    if (themed)
        ok = check(pinned_practice_formulas(gtk_stack_get_child_by_name(GTK_STACK(pages), "entry"), pages, false),
                   "The themed practice pin contains complete nested fractions while scrolling grouped keys") && ok;
    if (argc == 3 && themed) {
        calc_skin_apply(skins, 0, palette, GTK_PICTURE(picture));
        string_t *logo = calc_skin_icon_svg(skins, 0);
        calc_help_set_icon(help, logo);
        string_free(logo);
        gtk_stack_set_visible_child_name(GTK_STACK(pages), "usage");
        settle();
        ok = check(image(GTK_WIDGET(guide), argv[2], "help") && image(GTK_WIDGET(about), argv[2], "about"),
                   "Guide screenshots use the actual native Help and About windows") && ok;
        ok = check(about_tab(about, "Credits") && image(GTK_WIDGET(about), argv[2], "about-credits") &&
                   about_tab(about, "System") && image(GTK_WIDGET(about), argv[2], "about-system") &&
                   about_tab(about, "About"), "About screenshots show the current numerical credits and system details") && ok;
        g_action_group_activate_action(G_ACTION_GROUP(parent), "shortcuts", NULL);
        settle();
        ok = check(image(GTK_WIDGET(guide), argv[2], "shortcuts"), "Keyboard shortcuts screenshot uses the native grid") && ok;
        calc_help_set_key_mode(help, true);
        calc_help_set_extra_keys(help, 32);
        gtk_editable_set_text(GTK_EDITABLE(search), "normal_cdf");
        gtk_stack_set_visible_child_name(GTK_STACK(pages), "reference");
        settle();
        ok = check(image(GTK_WIDGET(guide), argv[2], "functions"), "Reference screenshot shows caption, guidance and tick") && ok;
        gtk_editable_set_text(GTK_EDITABLE(search), "");
        calc_help_set_angle_mode(help, false);
        gtk_stack_set_visible_child_name(GTK_STACK(pages), "entry");
        settle();
        GtkWidget *entry = gtk_stack_get_visible_child(GTK_STACK(pages));
        GtkWidget *practice = find_name(entry, "marscalc-sequence-practice");
        GtkWidget *scroll = gtk_overlay_get_child(GTK_OVERLAY(entry));
        GtkWidget *viewport = gtk_scrolled_window_get_child(GTK_SCROLLED_WINDOW(scroll));
        GtkWidget *content = GTK_IS_VIEWPORT(viewport) ? gtk_viewport_get_child(GTK_VIEWPORT(viewport)) : viewport;
        unsigned exercise = 0;
        for (GtkWidget *question = gtk_widget_get_first_child(practice); question;
             question = gtk_widget_get_next_sibling(question)) {
            if (!g_object_get_data(G_OBJECT(question), "calc-sequence-practice")) continue;
            if (++exercise < 8) continue;
            char *name = g_strdup_printf("practice-%u", exercise);
            graphene_rect_t bounds;
            bool measured = gtk_widget_compute_bounds(question, content, &bounds);
            if (measured)
                gtk_adjustment_set_value(gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(scroll)), bounds.origin.y);
            settle();
            ok = check(measured && image(GTK_WIDGET(guide), argv[2], name),
                       "Practice formula screenshot uses the native fraction layout") && ok;
            g_free(name);
            if (exercise == 12) {
                gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(find_name(question, "marscalc-rpn-show-answer")), true);
                gtk_window_set_default_size(guide, 1000, 1250);
                settle();
                GtkWidget *keys = find_name(question, "marscalc-practice-keypad");
                measured = gtk_widget_compute_bounds(keys, content, &bounds);
                if (measured)
                    gtk_adjustment_set_value(gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(scroll)),
                                             bounds.origin.y);
                settle();
                ok = check(measured && image(GTK_WIDGET(guide), argv[2], "practice-groups"),
                           "Long practice sequences show their numbered mathematical stages") && ok;
            }
        }
    }
    ok = tooltip_policy() && ok;
    ok = phone_windows(help, guide, about, argc == 4 ? argv[3] : NULL) && ok;
    g_object_unref(picture);
    calc_skins_free(skins);
    string_free(css); file_free(css_file); string_free(css_path);
    GWeakRef guide_lifetime, about_lifetime;
    g_weak_ref_init(&guide_lifetime, guide ? G_OBJECT(guide) : NULL);
    g_weak_ref_init(&about_lifetime, about ? G_OBJECT(about) : NULL);
    if (search) gtk_editable_set_text(GTK_EDITABLE(search), "shutdown with a deferred search");
    g_object_ref(keypad);
    gtk_window_destroy(GTK_WINDOW(parent));
    calc_help_free(help);
    ok = check(!g_object_get_data(G_OBJECT(keypad), "calc-help"),
               "Help shutdown detaches its borrowed layout pointer from a surviving keypad") && ok;
    g_object_unref(keypad);
    g_object_unref(parent);
    settle();
    GObject *retained_guide = g_weak_ref_get(&guide_lifetime), *retained_about = g_weak_ref_get(&about_lifetime);
    ok = check(!retained_guide && !retained_about && !gtk_application_get_windows(application),
               "Parent shutdown releases Help and About, including a deferred search") && ok;
    g_clear_object(&retained_guide); g_clear_object(&retained_about);
    g_weak_ref_clear(&guide_lifetime); g_weak_ref_clear(&about_lifetime);
    gtk_style_context_remove_provider_for_display(display, GTK_STYLE_PROVIDER(style));
    gtk_style_context_remove_provider_for_display(display, GTK_STYLE_PROVIDER(palette));
    g_object_unref(style); g_object_unref(palette);
    g_object_unref(application);
    return !ok;
}
