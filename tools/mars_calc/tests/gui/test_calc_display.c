/**
 * @file test_calc_display.c
 * @brief Native stack-display geometry and shared-scroll regression checks.
 *
 * Uses a disposable GTK window and controller, without reading or saving a user session. Exercises real,
 * complex, pending and diagnostic views at fixed compact height, inline and overflow imaginary units,
 * a single bottom scrollbar moving the answer and stack together, answer-only percentage/DMS views,
 * compact standalone/Infix output, real pointer-wheel routing over stack columns and display-wide Shift-wheel handling.
 * The phone-only fixture checks complete complex register rows, useful digit capacity and retained entry/state
 * across orientation changes. MARS_CALCULATOR_DISPLAY_IMAGES optionally captures its native display views.
 * Run sequentially in the GUI suite.
 */
#include <X11/Xlib.h>
#include <dlfcn.h>
#include <gdk/x11/gdkx.h>
#include <math.h>
#include <string.h>
#include <gtk/gtk.h>

#include "file-t.h"
#include "format-t.h"
#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_fraction_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_skin_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_display_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_stack_grid_internal.h"

static GdkModifierType wheel_modifiers;

/* Give the production scroll callback deterministic modifiers without constructing private GDK events. */
GdkModifierType __wrap_gtk_event_controller_get_current_event_state(GtkEventController *controller)
{
    (void)controller;
    return wheel_modifiers;
}

static void settle(void)
{
    gint64 deadline = g_get_monotonic_time() + 250000;
    do {
        while (g_main_context_iteration(NULL, false)) {}
        g_usleep(1000);
    } while (g_get_monotonic_time() < deadline);
}

static bool check(bool ok, const char *description)
{
    g_print("%s: %s\n", ok ? "PASS" : "FAIL", description);
    return ok;
}

static GtkWidget *find_name(GtkWidget *widget, const char *name)
{
    if (!strcmp(gtk_widget_get_name(widget), name)) return widget;
    /* Traversal is confined to this bounded test window, never production dispatch. */
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = find_name(child, name);
        if (found) return found;
    }
    return NULL;
}

static bool show_value(calc_display_t *display, calc_t *calculator, const char *input)
{
    if (!calc_action(calculator, "clear") || !calc_enter(calculator, input)) return false;
    string_t *text = calc_result_present(calculator, CALC_DECIMAL);
    bool ok = text && calc_display_show_value(display, calculator, string_c_str(text), CALC_DECIMAL) &&
              calc_display_show_stack(display, calculator);
    string_free(text);
    settle();
    return ok;
}

static char *buffer_text(GtkWidget *editor)
{
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor));
    GtkTextIter start, end;
    gtk_text_buffer_get_bounds(buffer, &start, &end);
    return gtk_text_buffer_get_text(buffer, &start, &end, false);
}

static bool fraction_entry_keys(calc_display_t *display, const char *keys, bool keyboard)
{
    GtkWidget *editor = calc_display_editor(display);
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor));
    bool ok = true;
    for (const char *at = keys; *at; ++at) {
        if (*at == '~') g_signal_emit_by_name(editor, "backspace");
        else {
            char digit[2] = {*at, 0};
            const char *text = *at == '|' ? "⁄" : digit;
            if (keyboard) gtk_text_buffer_insert_at_cursor(buffer, text, -1);
            else ok = calc_display_insert(display, text) && ok;
        }
    }
    return ok;
}

static bool fraction_entry_cases(calc_display_t *display, calc_t *calculator)
{
    /* Stateful key sequences include transient fields, so their fixture belongs beside the GTK editor checks. */
    static const struct { const char *keys, *entry, *value; } cases[] = {
        {"1|2",             "½",           "1/2"},
        {"1|3",             "⅓",           "1/3"},
        {"2|3",             "⅔",           "2/3"},
        {"1|4",             "¼",           "1/4"},
        {"3|4",             "¾",           "3/4"},
        {"1|5",             "⅕",           "1/5"},
        {"2|5",             "⅖",           "2/5"},
        {"3|5",             "⅗",           "3/5"},
        {"4|5",             "⅘",           "4/5"},
        {"1|6",             "⅙",           "1/6"},
        {"5|6",             "⅚",           "5/6"},
        {"1|7",             "⅐",           "1/7"},
        {"1|8",             "⅛",           "1/8"},
        {"3|8",             "⅜",           "3/8"},
        {"5|8",             "⅝",           "5/8"},
        {"7|8",             "⅞",           "7/8"},
        {"1|9",             "⅑",           "1/9"},
        {"1|10",            "⅒",           "1/10"},
        {"1|2|3",           "1⅔",          "5/3"},
        {"1|12|35",         "1¹²⁄₃₅",       "47/35"},
        {"23|45|67",        "23⁴⁵⁄₆₇",      "1586/67"},
        {"-1|2|3",          "-1⅔",         "-5/3"},
        {"1|2|3|",          "1⅔",          "5/3"},
        {"1|2|3~4",         "1²⁄₄",        "3/2"},
        {"1|2|~",           "½",           "1/2"},
        {"2|~",             "2",           "2"},
        {"1|10~2",          "¹⁄₁₂",         "1/12"},
        {"1|102",           "¹⁄₁₀₂",        "1/102"},
        {"1|10|30",         "1¹⁰⁄₃₀",       "4/3"},
        {"2|03",            "²⁄₀₃",         "2/3"},
        {"1|0|2",           "1⁰⁄₂",         "1"},
        {"1|2+1|3",         "½+⅓",         "5/6"},
        {"5+1|2|3",         "5+1⅔",        "20/3"},
        {"(1|2|3)*3",       "(1⅔)*3",      "5"},
        {"1/2",             "1/2",         "1/2"},
        {"0.5|3",           "0.5⁄3",       NULL},
        {"1e-2|5",          "1e-2⁄5",      NULL},
    };
    bool ok = true;
    for (unsigned mode = 0; mode < 2; ++mode) {
        calc_display_set_infix(display, mode != 0);
        ok = calc_set_mode(calculator, mode ? CALC_INFIX : CALC_RPN) && ok;
        for (unsigned i = 0; i < G_N_ELEMENTS(cases); ++i) {
            ok = calc_action(calculator, "clear") && calc_display_set_input(display, "") && ok;
            bool entered = fraction_entry_keys(display, cases[i].keys, mode != 0);
            bool matches = entered && !strcmp(calc_display_input(display), cases[i].entry);
            string_t *source = calc_display_source(display);
            bool evaluated = cases[i].value && source && calc_enter(calculator, string_c_str(source));
            number_t actual = calc_result(calculator);
            number_t expected = cases[i].value ? num_create_from_string(cases[i].value) : NUM_NAN;
            bool exact = !cases[i].value || (evaluated && num_eq(actual, expected) && num_is_exact(actual));
            if (!matches || !exact)
                g_printerr("Fraction keys %s (%s): entry %s; wanted %s; exact=%d\n", cases[i].keys,
                           mode ? "keyboard" : "keypad", calc_display_input(display), cases[i].entry, exact);
            ok = matches && exact && ok;
            num_destroy(&actual);
            num_destroy(&expected);
            string_free(source);
        }
    }
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(display)));
    GtkTextIter at;
    ok = calc_display_set_input(display, "1¹²⁄₃₅") && ok;
    gtk_text_buffer_get_iter_at_offset(buffer, &at, 5);
    gtk_text_buffer_place_cursor(buffer, &at);
    ok = calc_display_insert(display, "4") && !strcmp(calc_display_input(display), "1¹²⁄₃₄₅") && ok;
    ok = calc_display_set_input(display, "1⅔") && ok;
    GtkTextIter last;
    gtk_text_buffer_get_iter_at_offset(buffer, &at, 1);
    gtk_text_buffer_get_end_iter(buffer, &last);
    gtk_text_buffer_select_range(buffer, &last, &at);
    ok = calc_display_insert(display, "2") && !strcmp(calc_display_input(display), "12") && ok;
    ok = calc_display_set_input(display, "1⅔") && fraction_entry_keys(display, "~", false) &&
         !strcmp(calc_display_input(display), "1²⁄") && ok;
    calc_display_set_infix(display, false);
    calc_display_set_infix(display, true);
    ok = fraction_entry_keys(display, "3", true) && !strcmp(calc_display_input(display), "1⅔") && ok;
    ok = calc_display_set_input(display, "1⁄2") && fraction_entry_keys(display, "|3", false) &&
         !strcmp(calc_display_input(display), "1⅔") && ok;
    return ok;
}

static bool fraction_entry_session(calc_display_t *display, calc_t *calculator)
{
    string_t *temporary = string_new_with("/tmp");
    file_t *root = file_create_temp_directory(temporary);
    string_t *path = root ? fmt_string("{root}/fractions", FMT(root, file_path(root))) : NULL;
    file_t *session = path ? file_new(path) : NULL;
    static const char *const pending[] = {"²⁄", "½", "1²⁄", "1⅔", "1¹²⁄₃₅", "1⁄2"};
    bool ok = session && calc_action(calculator, "clear");
    for (unsigned i = 0; ok && i < G_N_ELEMENTS(pending); ++i) {
        calc_session_view_t saved = {0}, restored = {0};
        calc_t *loaded = calc_new();
        bool found = false;
        ok = loaded && calc_display_set_input(display, pending[i]) && calc_display_capture_session(display, &saved) &&
             calc_session_save(path, calculator, &saved) && calc_session_load(path, &loaded, &restored, &found) && found &&
             calc_display_set_input(display, "unrelated") && calc_display_restore_session(display, loaded, &restored) &&
             !strcmp(calc_display_input(display), pending[i]);
        if (i == 2)
            ok = fraction_entry_keys(display, "3", false) && !strcmp(calc_display_input(display), "1⅔") && ok;
        calc_session_view_clear(&restored);
        calc_session_view_clear(&saved);
        calc_free(loaded);
    }
    if (session && file_exists(session)) ok = file_delete(session) && ok;
    if (root) ok = file_remove_directory(root) && ok;
    file_free(session);
    file_free(root);
    string_free(path);
    string_free(temporary);
    return ok;
}

static bool fraction_key_states(calc_display_t *display, calc_t *calculator)
{
    /* Stateful entry and cursor positions determine the next action; no parallel saved flag is needed. */
    static const struct { const char *input, *caption; } cases[] = {
        {"", "a/b"}, {"1", "a/b"}, {"¹⁄", "a/b"}, {"½", "a b/c"}, {"1²⁄", "a b/c"},
        {"1⅔", "a b/c"}, {"1⅔+", "a/b"}, {"1⅔+2", "a/b"}, {"1⅔+²⁄", "a/b"},
        {"1⅔+⅔", "a b/c"}, {"1¹²⁄₃₅", "a b/c"}, {"1/2", "a/b"}, {"-1⅔", "a b/c"},
        {"1e-20", "a/b"}, {"(1⅔)", "a/b"}, {"1⁄2", "a b/c"},
    };
    GtkWidget *button = g_object_ref_sink(gtk_button_new_with_label("a/b"));
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(display)));
    bool ok = true;
    for (unsigned mode = 0; mode < 2; ++mode) {
        calc_display_set_infix(display, mode != 0);
        for (unsigned i = 0; i < G_N_ELEMENTS(cases); ++i) {
            ok = calc_display_set_input(display, cases[i].input) && ok;
            calc_fraction_key_update(GTK_BUTTON(button), buffer, calc_display_editing(display), "Frac");
            bool matches = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), cases[i].caption);
            if (!matches) g_printerr("Fraction key for %s: wanted %s\n", cases[i].input, cases[i].caption);
            ok = matches && ok;
        }
    }
    ok = calc_display_set_input(display, "1⅔") && ok;
    calc_fraction_key_update(GTK_BUTTON(button), buffer, true, "Frac");
    PangoLayout *layout = gtk_label_get_layout(GTK_LABEL(gtk_button_get_child(GTK_BUTTON(button))));
    PangoRectangle whole, part;
    pango_layout_index_to_pos(layout, 0, &whole);
    pango_layout_index_to_pos(layout, 2, &part);
    ok = part.height > 0 && whole.height > part.height && ok;
    GtkTextIter start, end;
    gtk_text_buffer_get_bounds(buffer, &start, &end);
    gtk_text_buffer_select_range(buffer, &end, &start);
    calc_fraction_key_update(GTK_BUTTON(button), buffer, true, "Frac");
    ok = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "a/b") && ok;
    gtk_text_buffer_place_cursor(buffer, &end);
    calc_fraction_key_update(GTK_BUTTON(button), buffer, true, "Frac");
    ok = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "a b/c") && ok;
    ok = calc_display_set_input(display, "½") && fraction_entry_keys(display, "~", false) && ok;
    calc_fraction_key_update(GTK_BUTTON(button), buffer, true, "Frac");
    ok = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "a/b") && ok;
    ok = fraction_entry_keys(display, "2", false) && ok;
    calc_fraction_key_update(GTK_BUTTON(button), buffer, true, "Frac");
    ok = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "a b/c") && ok;
    for (unsigned operation = 0; operation < 2; ++operation) {
        ok = calc_action(calculator, "clear") && calc_set_mode(calculator, CALC_RPN) &&
             (operation ? calc_apply(calculator, "square", "1⅔") : calc_enter(calculator, "1⅔")) && ok;
        string_t *result = calc_result_text(calculator);
        ok = result && calc_display_show_value(display, calculator, string_c_str(result), CALC_DECIMAL) && ok;
        calc_fraction_key_update(GTK_BUTTON(button), buffer, calc_display_editing(display), "Frac");
        ok = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "Frac") && ok;
        calc_fraction_key_update(GTK_BUTTON(button), buffer, false, "Dec");
        ok = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "Dec") && ok;
        ok = calc_display_set_input(display, "1") && ok;
        calc_fraction_key_update(GTK_BUTTON(button), buffer, calc_display_editing(display), "Frac");
        ok = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(button)), "a/b") && ok;
        layout = gtk_label_get_layout(GTK_LABEL(gtk_button_get_child(GTK_BUTTON(button))));
        pango_layout_index_to_pos(layout, 0, &whole);
        pango_layout_index_to_pos(layout, 2, &part);
        ok = whole.height == part.height && ok;
        string_free(result);
    }
    g_object_unref(button);
    return ok;
}

static GtkWidget *answer_unit(GtkWidget *editor)
{
    GtkWidget *scroll = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
    GtkWidget *unit = gtk_grid_get_child_at(GTK_GRID(gtk_widget_get_ancestor(scroll, GTK_TYPE_GRID)), 2, 2);
    return GTK_IS_OVERLAY(unit) ? gtk_overlay_get_child(GTK_OVERLAY(unit)) : unit;
}

static bool answer_centred(GtkWidget *editor)
{
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor));
    GtkTextIter first, last;
    gtk_text_buffer_get_bounds(buffer, &first, &last);
    GdkRectangle bounds, visible;
    gtk_text_view_get_iter_location(GTK_TEXT_VIEW(editor), &first, &bounds);
    /* Inspect every displayed glyph: a fraction between ordinary digits can be taller than either endpoint. */
    GtkTextIter at = first;
    while (gtk_text_iter_compare(&at, &last) < 0) {
        GdkRectangle glyph;
        gtk_text_iter_forward_char(&at);
        gtk_text_view_get_iter_location(GTK_TEXT_VIEW(editor), &at, &glyph);
        gdk_rectangle_union(&bounds, &glyph, &bounds);
    }
    gtk_text_view_get_visible_rect(GTK_TEXT_VIEW(editor), &visible);
    int first_y, last_y;
    gtk_text_view_buffer_to_window_coords(GTK_TEXT_VIEW(editor), GTK_TEXT_WINDOW_WIDGET, 0, bounds.y, NULL, &first_y);
    gtk_text_view_buffer_to_window_coords(GTK_TEXT_VIEW(editor), GTK_TEXT_WINDOW_WIDGET, 0,
                                         bounds.y + bounds.height, NULL, &last_y);
    GtkWidget *pane = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
    graphene_point_t first_point = GRAPHENE_POINT_INIT(0, first_y), last_point = GRAPHENE_POINT_INIT(0, last_y);
    graphene_point_t first_in_pane = {0}, last_in_pane = {0};
    bool coordinates = gtk_widget_compute_point(editor, pane, &first_point, &first_in_pane) &&
                       gtk_widget_compute_point(editor, pane, &last_point, &last_in_pane);
    double centre = (first_in_pane.y + last_in_pane.y) / 2.0;
    double wanted = gtk_widget_get_height(pane) / 2.0;
    graphene_rect_t editor_bounds;
    bool unpadded = gtk_widget_compute_bounds(editor, pane, &editor_bounds) &&
                    fabs(editor_bounds.size.height - bounds.height) <= 1;
    bool ok = coordinates && bounds.y >= visible.y && bounds.y + bounds.height <= visible.y + visible.height &&
              fabs(centre - wanted) <= 2 && first_in_pane.y >= 0 &&
              last_in_pane.y <= gtk_widget_get_height(pane) &&
              unpadded &&
              gtk_widget_get_valign(editor) == GTK_ALIGN_CENTER &&
              gtk_text_view_get_top_margin(GTK_TEXT_VIEW(editor)) == 0 &&
              gtk_text_view_get_bottom_margin(GTK_TEXT_VIEW(editor)) == 0;
    if (!ok) g_print("Answer centre: %g; pane centre: %g; first=%g; last=%g; pane height=%d; "
                     "text=%d..%d; viewport=%d..%d; unpadded=%d\n", centre, wanted, first_in_pane.y, last_in_pane.y,
                     gtk_widget_get_height(pane), bounds.y, bounds.y + bounds.height, visible.y,
                     visible.y + visible.height, unpadded);
    return ok;
}

static bool answer_control_centred(calc_display_t *display, GtkWidget *editor)
{
    GtkWidget *button = gtk_button_new_with_label("Cancel");
    gtk_widget_set_halign(button, GTK_ALIGN_END);
    gtk_widget_set_valign(button, GTK_ALIGN_CENTER);
    gtk_widget_set_margin_end(button, 12);
    calc_display_add_answer_control(display, button);
    bool ok = true;
    for (unsigned stack = 0; stack < 2; ++stack) {
        calc_display_set_infix(display, stack == 0);
        settle();
        GtkWidget *scroll = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
        GtkWidget *overlay = gtk_widget_get_parent(scroll);
        graphene_rect_t answer, control;
        bool positioned = gtk_widget_compute_bounds(scroll, overlay, &answer) &&
                          gtk_widget_compute_bounds(button, overlay, &control);
        ok = positioned && fabs((control.origin.y + control.size.height / 2) -
                                (answer.origin.y + answer.size.height / 2)) <= 1 &&
             fabs(control.origin.x + control.size.width + 12 - answer.origin.x - answer.size.width) <= 1 && ok;
    }
    gtk_widget_set_visible(button, false);
    return ok;
}

static bool fraction_answers_visible(calc_display_t *display, calc_t *calculator)
{
    static const struct { const char *input, *answer; } cases[] = {
        {"2/3", "⅔"}, {"5/6", "⅚"}, {"17/6", "2⅚"}, {"1/24024", "¹⁄₂₄₀₂₄"}, {"5/6+i/3", "⅚ + ⅓i"},
        {"5/3", "1⅔"}, {"-17/6", "-2⅚"}, {"47/35", "1¹²⁄₃₅"}, {"5/3-17i/6", "1⅔ - 2⅚i"},
    };
    GtkWidget *root = calc_display_widget(display), *editor = calc_display_editor(display);
    GtkWidget *pane = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
    bool ok = true;
    for (unsigned mode = 0; mode < 2u; ++mode) {
        calc_display_set_infix(display, mode != 0u);
        if (mode) calc_display_hide_stack(display);
        else ok = calc_display_show_stack(display, calculator) && ok;
        settle();
        int height = gtk_widget_get_height(root), answer_height = gtk_widget_get_height(pane);
        for (unsigned i = 0; i < G_N_ELEMENTS(cases); ++i) {
            ok = calc_action(calculator, "clear") && calc_enter(calculator, cases[i].input) && ok;
            string_t *fraction = calc_result_present(calculator, CALC_FRACTION);
            ok = fraction && calc_display_show_value(display, calculator, string_c_str(fraction), CALC_FRACTION) && ok;
            if (!mode) ok = calc_display_show_stack(display, calculator) && ok;
            settle();
            char *actual = buffer_text(editor);
            bool visible = !strcmp(actual, cases[i].answer) && answer_centred(editor) &&
                           gtk_widget_get_height(root) == height && gtk_widget_get_height(pane) == answer_height;
            if (!visible) g_printerr("Fraction geometry in %s: %s\n", mode ? "Infix" : "RPN stack", actual);
            ok = visible && ok;
            if (mode) {
                ok = calc_display_set_input(display, cases[i].answer) && ok;
                settle();
                GtkTextIter first, last;
                GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor));
                gtk_text_buffer_get_bounds(buffer, &first, &last);
                GdkRectangle top, bottom, viewport;
                gtk_text_view_get_iter_location(GTK_TEXT_VIEW(editor), &first, &top);
                gtk_text_view_get_iter_location(GTK_TEXT_VIEW(editor), &last, &bottom);
                gtk_text_view_get_visible_rect(GTK_TEXT_VIEW(editor), &viewport);
                bool entry_visible = top.y >= viewport.y &&
                                     bottom.y + bottom.height <= viewport.y + viewport.height &&
                                     gtk_widget_get_height(root) == height &&
                                     gtk_widget_get_height(pane) == answer_height;
                if (!entry_visible) g_printerr("Editable Infix fraction is clipped: %s\n", cases[i].answer);
                ok = entry_visible && ok;
            }
            g_free(actual);
            string_free(fraction);
        }
    }
    /* Exercise differing native glyph metrics without relying on the host's particular fallback font. */
    ok = calc_action(calculator, "clear") && calc_enter(calculator, "17/6") && ok;
    string_t *fraction = calc_result_present(calculator, CALC_FRACTION);
    ok = fraction && calc_display_show_value(display, calculator, string_c_str(fraction), CALC_FRACTION) && ok;
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor));
    GtkTextTag *larger = gtk_text_buffer_create_tag(buffer, NULL, "scale", 1.5, NULL);
    GtkTextIter first, last;
    gtk_text_buffer_get_bounds(buffer, &first, &last);
    gtk_text_buffer_apply_tag(buffer, larger, &first, &last);
    gtk_widget_queue_resize(editor);
    settle();
    ok = answer_centred(editor) && ok;
    gtk_text_buffer_remove_tag(buffer, larger, &first, &last);
    gtk_text_tag_table_remove(gtk_text_buffer_get_tag_table(buffer), larger);
    string_free(fraction);
    return ok;
}

static bool fraction_typography(calc_display_t *display)
{
    calc_display_set_infix(display, true);
    calc_display_hide_stack(display);
    GtkTextView *editor = GTK_TEXT_VIEW(calc_display_editor(display));
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(editor);
    bool ok = calc_display_set_input(display, "0");
    settle();
    GtkTextIter at;
    GdkRectangle digit, whole, fraction, following;
    gtk_text_buffer_get_start_iter(buffer, &at);
    gtk_text_view_get_iter_location(editor, &at, &digit);
    ok = calc_display_set_input(display, "1⅔") && calc_display_insert(display, "+2") && ok;
    settle();
    gtk_text_buffer_get_start_iter(buffer, &at);
    gtk_text_view_get_iter_location(editor, &at, &whole);
    gtk_text_iter_forward_char(&at);
    gtk_text_view_get_iter_location(editor, &at, &fraction);
    gtk_text_iter_forward_chars(&at, 2);
    gtk_text_view_get_iter_location(editor, &at, &following);
    /* A whole fraction must not be squeezed into a single monospace digit cell. Normal digits stay monospace. */
    bool readable = fraction.width > digit.width && whole.width == digit.width && following.width == digit.width;
    if (!readable)
        g_printerr("Fraction typography: digit=%d; whole=%d; fraction=%d; following=%d\n",
                   digit.width, whole.width, fraction.width, following.width);
    return readable && !strcmp(calc_display_input(display), "1⅔+2") && ok;
}

static bool wheel_scroll(GtkWidget *root, GtkAdjustment *horizontal)
{
    GListModel *controllers = gtk_widget_observe_controllers(root);
    GtkEventController *wheel = NULL;
    for (unsigned i = 0; !wheel && i < g_list_model_get_n_items(controllers); ++i) {
        GtkEventController *candidate = g_list_model_get_item(controllers, i);
        if (GTK_IS_EVENT_CONTROLLER_SCROLL(candidate)) wheel = candidate;
        else g_object_unref(candidate);
    }
    g_object_unref(controllers);
    if (!wheel) return false;
    bool ok = gtk_event_controller_get_propagation_phase(wheel) == GTK_PHASE_CAPTURE &&
              gtk_event_controller_get_widget(wheel) == root;
    gtk_adjustment_set_value(horizontal, 0);
    wheel_modifiers = GDK_SHIFT_MASK;
    gboolean handled = false;
    g_signal_emit_by_name(wheel, "scroll", 0.0, 1.0, &handled);
    double right = gtk_adjustment_get_value(horizontal);
    ok = handled && right > 0 && ok;
    wheel_modifiers = 0;
    g_signal_emit_by_name(wheel, "scroll", 0.0, 1.0, &handled);
    ok = !handled && gtk_adjustment_get_value(horizontal) == right && ok;
    wheel_modifiers = GDK_SHIFT_MASK;
    g_signal_emit_by_name(wheel, "scroll", 0.0, -1.0, &handled);
    ok = handled && gtk_adjustment_get_value(horizontal) == 0 && ok;
    g_signal_emit_by_name(wheel, "scroll", -10000.0, 0.0, &handled);
    ok = handled && gtk_adjustment_get_value(horizontal) == 0 && ok;
    wheel_modifiers = 0;
    g_object_unref(wheel);
    return ok;
}

static bool pointer_wheel(GtkWidget *window, GtkWidget *target, double x, double y, unsigned button)
{
    void *library = dlopen("libXtst.so.6", RTLD_NOW | RTLD_LOCAL);
    if (!library) return false;
    Bool (*motion)(Display *, int, int, int, unsigned long) = dlsym(library, "XTestFakeMotionEvent");
    Bool (*press)(Display *, unsigned int, Bool, unsigned long) = dlsym(library, "XTestFakeButtonEvent");
    GdkSurface *surface = gtk_native_get_surface(GTK_NATIVE(window));
    /* XTEST drives this isolated X11 fixture, including on GTK versions deprecating the X11 backend. */
    G_GNUC_BEGIN_IGNORE_DEPRECATIONS
    Display *connection = gdk_x11_display_get_xdisplay(gtk_widget_get_display(window));
    Window xid = gdk_x11_surface_get_xid(surface);
    G_GNUC_END_IGNORE_DEPRECATIONS
    graphene_point_t point = GRAPHENE_POINT_INIT(x, y), translated;
    Window child;
    int left = 0, top = 0;
    bool ok = motion && press && gtk_widget_compute_point(target, window, &point, &translated) &&
              XTranslateCoordinates(connection, xid, DefaultRootWindow(connection),
                                    0, 0, &left, &top, &child);
    if (ok) {
        ok = motion(connection, DefaultScreen(connection), left + (int)translated.x, top + (int)translated.y, 0) &&
             press(connection, button, true, 0) && press(connection, button, false, 0);
        XSync(connection, false);
        settle();
    }
    dlclose(library);
    return ok;
}

static bool stack_pointer_scroll(GtkWidget *window, GtkWidget *pane, GtkWidget *answer, GtkAdjustment *horizontal)
{
    GtkAdjustment *vertical = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(pane));
    double low = gtk_adjustment_get_lower(vertical);
    double high = gtk_adjustment_get_upper(vertical) - gtk_adjustment_get_page_size(vertical);
    double width = gtk_widget_get_width(pane), y = gtk_widget_get_height(pane) / 2.0;
    double columns[] = {8, width / 2, width - 24};
    bool ok = high > low;
    for (unsigned i = 0; i < G_N_ELEMENTS(columns); ++i) {
        gtk_adjustment_set_value(vertical, high);
        ok = pointer_wheel(window, pane, columns[i], y, 4) && gtk_adjustment_get_value(vertical) < high && ok;
        gtk_adjustment_set_value(vertical, low);
        ok = pointer_wheel(window, pane, columns[i], y, 5) && gtk_adjustment_get_value(vertical) > low && ok;
    }
    gtk_adjustment_set_value(vertical, high);
    gtk_adjustment_set_value(horizontal, 0);
    wheel_modifiers = GDK_SHIFT_MASK;
    ok = pointer_wheel(window, pane, width / 2, y, 5) && gtk_adjustment_get_value(horizontal) > 0 &&
         gtk_adjustment_get_value(vertical) == high && ok;
    wheel_modifiers = 0;
    ok = pointer_wheel(window, answer, 30, gtk_widget_get_height(answer) / 2.0, 4) &&
         gtk_adjustment_get_value(vertical) == high && ok;
    return ok;
}

static bool answer_presentations(calc_display_t *display, calc_t *calculator)
{
    static const char *const registers[] = {"", "1", "3 + 4i", "0.5"};
    static const struct { calc_presentation_t kind; const char *answer; } cases[] = {
        [0] = {CALC_DMS,     "0°30′00″"},
        [1] = {CALC_DECIMAL, "0.5"},
        [2] = {CALC_PERCENT, "50%"},
        [3] = {CALC_DECIMAL, "0.5"},
        [4] = {CALC_FRACTION,"½"},
        [5] = {CALC_DECIMAL, "0.5"},
    };
    bool ok = calc_action(calculator, "clear") && calc_set_angle_mode(calculator, CALC_DEGREES) &&
              calc_enter(calculator, "1") && calc_enter(calculator, "3+4i") && calc_enter(calculator, "0.5");
    GtkWidget *editor = calc_display_editor(display);
    for (unsigned i = 0; ok && i < G_N_ELEMENTS(cases); ++i) {
        string_t *answer = calc_result_present(calculator, cases[i].kind);
        if (answer) calc_display_show_presentation(display, string_c_str(answer), cases[i].kind);
        ok = answer && !strcmp(string_c_str(answer), cases[i].answer) &&
             calc_display_show_stack(display, calculator);
        string_free(answer);
        /* Reopening Stack must preserve the selected Ans presentation and all committed register text. */
        calc_display_hide_stack(display);
        ok = calc_display_show_stack(display, calculator) && ok;
        settle();
        GtkGrid *values = calc_stack_grid_column(calc_display_stack_grid(display), CALC_STACK_VALUES);
        for (unsigned row = 0; ok && row < G_N_ELEMENTS(registers); ++row) {
            GtkWidget *cell = gtk_grid_get_child_at(values, 0, (int)row);
            ok = cell && !strcmp(gtk_label_get_text(GTK_LABEL(cell)), registers[row]);
        }
        char *text = buffer_text(editor);
        ok = !strcmp(text, cases[i].answer) && !strcmp(calc_display_text(display), cases[i].answer) &&
             calc_display_presentation(display) == cases[i].kind && calc_depth(calculator) == 3 && ok;
        g_free(text);
    }
    ok = calc_action(calculator, "clear") && calc_set_mode(calculator, CALC_RPN) &&
         calc_enter(calculator, "1") && calc_enter(calculator, "17/6") && ok;
    string_t *decimal = calc_result_text(calculator);
    string_t *fraction = calc_result_present(calculator, CALC_FRACTION);
    number_t before = calc_result(calculator);
    ok = fraction && !strcmp(string_c_str(fraction), "2⅚") &&
         calc_display_show_value(display, calculator, string_c_str(fraction), CALC_FRACTION) &&
         calc_display_show_stack(display, calculator) && ok;
    settle();
    GtkGrid *values = calc_stack_grid_column(calc_display_stack_grid(display), CALC_STACK_VALUES);
    GtkWidget *x = gtk_grid_get_child_at(values, 0, 3);
    char *answer = buffer_text(editor);
    number_t after = calc_result(calculator);
    ok = x && decimal && !strcmp(gtk_label_get_text(GTK_LABEL(x)), string_c_str(decimal)) &&
         !strcmp(answer, "2⅚") && num_eq(before, after) && calc_depth(calculator) == 2 && ok;
    num_destroy(&after);
    num_destroy(&before);
    g_free(answer);
    string_free(fraction);
    string_free(decimal);
    for (unsigned unit = CALC_RADIANS; unit <= CALC_DEGREES; ++unit) {
        ok = calc_action(calculator, "clear") && calc_set_angle_mode(calculator, unit) &&
             calc_enter(calculator, "1") && calc_enter(calculator, "⅔") && ok;
        decimal = calc_result_text(calculator);
        string_t *dms = calc_result_present(calculator, CALC_DMS);
        before = calc_result(calculator);
        bool converted = dms && (unit == CALC_DEGREES ? !strcmp(string_c_str(dms), "0°40′00″") :
                                  string_starts_with(dms, "38°11′49.870831"));
        ok = converted && calc_display_show_value(display, calculator, string_c_str(dms), CALC_DMS) &&
             calc_display_show_stack(display, calculator) && ok;
        settle();
        values = calc_stack_grid_column(calc_display_stack_grid(display), CALC_STACK_VALUES);
        x = gtk_grid_get_child_at(values, 0, 3);
        answer = buffer_text(editor);
        ok = x && decimal && !strcmp(gtk_label_get_text(GTK_LABEL(x)), string_c_str(decimal)) && dms &&
             !strcmp(answer, string_c_str(dms)) && ok;
        g_free(answer);
        ok = decimal && calc_display_show_value(display, calculator, string_c_str(decimal), CALC_DECIMAL) && ok;
        settle();
        answer = buffer_text(editor);
        after = calc_result(calculator);
        ok = decimal && !strcmp(answer, string_c_str(decimal)) && num_eq(before, after) && num_is_exact(after) &&
             calc_depth(calculator) == 2 && ok;
        num_destroy(&after);
        num_destroy(&before);
        g_free(answer);
        string_free(dms);
        string_free(decimal);
    }
    return calc_set_angle_mode(calculator, CALC_RADIANS) && ok;
}

typedef struct {
    calc_display_t *display;
    unsigned frames, unstable;
    bool split;
} frame_check_t;

/* Inspect frames actually presented, rather than accepting a correct layout only after a settling delay. */
static void check_presented_frame(GdkFrameClock *clock, gpointer data)
{
    (void)clock;
    frame_check_t *check = data;
    GtkWidget *grid = calc_display_stack_grid(check->display);
    GtkGrid *values = calc_stack_grid_column(grid, CALC_STACK_VALUES);
    GtkScrolledWindow *pane = GTK_SCROLLED_WINDOW(gtk_widget_get_ancestor(grid, GTK_TYPE_SCROLLED_WINDOW));
    GtkAdjustment *vertical = gtk_scrolled_window_get_vadjustment(pane);
    bool unstable = false;
    for (unsigned i = 0; i < 6; ++i) {
        GtkWidget *cell = gtk_grid_get_child_at(values, 0, (int)i);
        unstable |= !cell || (strchr(gtk_label_get_text(GTK_LABEL(cell)), '\n') != NULL) != check->split;
    }
    double bottom = MAX(0, gtk_adjustment_get_upper(vertical) - gtk_adjustment_get_page_size(vertical));
    unstable |= fabs(gtk_adjustment_get_value(vertical) - bottom) > 0.5;
    GtkWidget *editor = calc_display_editor(check->display);
    char *answer = buffer_text(editor);
    unstable |= (strchr(answer, '\n') != NULL) != check->split || !answer_centred(editor);
    g_free(answer);
    if (unstable)
        g_print("Unstable frame %u: expected %s; first row %s; scroll %g/%g\n", check->frames,
                check->split ? "split" : "compact",
                strchr(gtk_label_get_text(GTK_LABEL(gtk_grid_get_child_at(values, 0, 0))), '\n') ? "split" : "compact",
                gtk_adjustment_get_value(vertical), bottom);
    ++check->frames;
    check->unstable += unstable;
}

static bool precision_frames(calc_display_t *display, calc_t *calculator, GtkWidget *window)
{
    bool ok = calc_action(calculator, "clear") && calc_set_precision(calculator, 106);
    for (unsigned i = 0; i < 6; ++i)
        ok = calc_enter(calculator, "1/3+1/7i") && ok;
    string_t *initial = calc_result_text(calculator);
    ok = initial && calc_display_show_value(display, calculator, string_c_str(initial), CALC_DECIMAL) &&
         calc_display_show_stack(display, calculator) && ok;
    string_free(initial);
    settle();
    GdkFrameClock *clock = gtk_widget_get_frame_clock(window);
    frame_check_t frames = {.display = display};
    gulong handler = g_signal_connect(clock, "after-paint", G_CALLBACK(check_presented_frame), &frames);
    static const unsigned precisions[] = {106, 128, 106, 256, 106};
    for (unsigned i = 0; i < G_N_ELEMENTS(precisions); ++i) {
        frames.split = precisions[i] == 256;
        ok = calc_set_precision(calculator, precisions[i]) && ok;
        string_t *answer = calc_result_text(calculator);
        ok = answer && calc_display_show_value(display, calculator, string_c_str(answer), CALC_DECIMAL) &&
             calc_display_show_stack(display, calculator) && ok;
        string_free(answer);
        settle();
    }
    g_signal_handler_disconnect(clock, handler);
    g_print("Precision refresh: %u presented frames, %u unstable\n", frames.frames, frames.unstable);
    return calc_set_precision(calculator, 256) && ok && frames.frames && !frames.unstable;
}

static bool large_integer_answer(calc_display_t *display, calc_t *calculator)
{
    bool ok = calc_set_mode(calculator, CALC_RPN) && calc_set_precision(calculator, 256);
    calc_display_set_infix(display, false);
    ok = show_value(display, calculator, "fibonacci(1000000)") && ok;
    GtkWidget *editor = calc_display_editor(display);
    GtkWidget *grid = calc_display_stack_grid(display);
    GtkWidget *x = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_VALUES), 0, 3);
    char *text = buffer_text(editor);
    number_t value = calc_result(calculator);
    ok = x && strlen(text) < 100 && strstr(text, "e+208987") &&
         !strcmp(text, gtk_label_get_text(GTK_LABEL(x))) && answer_centred(editor) && !num_is_exact(value) && ok;
    g_free(text);
    calc_display_hide_stack(display);
    settle();
    ok = answer_centred(editor) && ok;
    ok = calc_set_mode(calculator, CALC_INFIX) && ok;
    calc_display_set_infix(display, true);
    settle();
    text = buffer_text(editor);
    ok = strlen(text) < 100 && strstr(text, "e+208987") && answer_centred(editor) && ok;
    g_free(text);
    num_destroy(&value);
    return ok;
}

static bool phone_display_image(GtkWidget *widget, const char *orientation)
{
    const char *directory = g_getenv("MARS_CALCULATOR_DISPLAY_IMAGES");
    if (!directory) return true;
    string_t *path = fmt_string("{directory}/phone-{orientation}.png", FMT(directory), FMT(orientation));
    GdkPaintable *paintable = gtk_widget_paintable_new(widget);
    GtkSnapshot *snapshot = gtk_snapshot_new();
    gdk_paintable_snapshot(paintable, snapshot, gtk_widget_get_width(widget), gtk_widget_get_height(widget));
    GskRenderNode *node = gtk_snapshot_free_to_node(snapshot);
    GskRenderer *renderer = gtk_native_get_renderer(gtk_widget_get_native(widget));
    GdkTexture *texture = node && renderer ? gsk_renderer_render_texture(renderer, node, NULL) : NULL;
    bool ok = path && texture && gdk_texture_save_to_png(texture, string_c_str(path));
    g_clear_object(&texture);
    if (node) gsk_render_node_unref(node);
    g_object_unref(paintable);
    string_free(path);
    return ok;
}

static bool phone_answer_unit_alignment(calc_display_t *display, calc_t *calculator, GtkWidget *window)
{
    const char *values[] = {"sqrt(3)+sqrt(2)i", "sqrt(3)-sqrt(2)i", "sqrt(2)i", "-sqrt(2)i", "2+3i"};
    GtkWidget *editor = calc_display_editor(display);
    GtkWidget *expand = gtk_button_new_from_icon_name("view-fullscreen-symbolic");
    gtk_widget_add_css_class(expand, "answer-expand");
    gtk_widget_set_halign(expand, GTK_ALIGN_CENTER);
    gtk_widget_set_valign(expand, GTK_ALIGN_START);
    calc_display_set_answer_accessory(display, expand);
    bool ok = calc_set_precision(calculator, 320);
    for (unsigned landscape = 0; landscape < 2; ++landscape) {
        calc_display_set_phone_landscape(display, landscape != 0);
        gtk_window_set_default_size(GTK_WINDOW(window), landscape ? 800 : 369, landscape ? 360 : 722);
        for (unsigned i = 0; i < G_N_ELEMENTS(values); ++i) {
            ok = show_value(display, calculator, values[i]) && ok;
            GtkWidget *unit = answer_unit(editor);
            GtkTextIter at;
            gtk_text_buffer_get_end_iter(gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor)), &at);
            gtk_text_iter_backward_char(&at);
            GdkRectangle character;
            gtk_text_view_get_iter_location(GTK_TEXT_VIEW(editor), &at, &character);
            int y, layout_y;
            gtk_text_view_buffer_to_window_coords(GTK_TEXT_VIEW(editor), GTK_TEXT_WINDOW_WIDGET,
                                                 0, character.y, NULL, &y);
            graphene_point_t source = GRAPHENE_POINT_INIT(0, y + character.height / 2.0), target;
            PangoRectangle ink, logical;
            pango_layout_get_pixel_extents(gtk_label_get_layout(GTK_LABEL(unit)), &ink, &logical);
            gtk_label_get_layout_offsets(GTK_LABEL(unit), NULL, &layout_y);
            bool aligned = gtk_widget_compute_point(editor, unit, &source, &target) &&
                           fabs(target.y - layout_y - logical.y - logical.height / 2.0) <= 1;
            graphene_rect_t button;
            source.y = layout_y + ink.y;
            bool clear = gtk_widget_compute_point(unit, window, &source, &target) &&
                         gtk_widget_compute_bounds(expand, window, &button) &&
                         target.y >= button.origin.y + button.size.height - 0.5;
            bool clipped = gtk_widget_get_opacity(unit) > 0;
            bool valid = i + 1 == G_N_ELEMENTS(values) ? !clipped : clipped && aligned && clear;
            if (!valid) g_printerr("Phone unit %s/%u: clipped=%d aligned=%d clear=%d\n",
                                  landscape ? "landscape" : "portrait", i, clipped, aligned, clear);
            ok = valid && ok;
            if (!i) ok = phone_display_image(calc_display_widget(display),
                                            landscape ? "landscape-unit" : "portrait-unit") && ok;
        }
    }
    calc_display_set_answer_accessory(display, NULL);
    return check(ok, "Phone overflow i follows one- and two-line answers, clear of Expand in both orientations");
}

static bool phone_complex_layouts(calc_display_t *display, calc_t *calculator, GtkWidget *window)
{
    const char *values[] = {"1", "2", "1.975385188166635379076458867456848049981085890348470173203",
                           "1.975385188166635379076458867456848049981085890348470173203"
                           "+43.32707328091499951949612216540680578264566837183687144688i"};
    bool ok = calc_action(calculator, "clear") && calc_set_precision(calculator, 192);
    for (unsigned i = 0; i < G_N_ELEMENTS(values); ++i) ok = calc_enter(calculator, values[i]) && ok;
    string_t *stored = calc_result_text(calculator);
    string_t *canonical = calc_result_present(calculator, CALC_DECIMAL);
    ok = canonical && calc_display_show_value(display, calculator, string_c_str(canonical), CALC_DECIMAL) &&
         calc_display_show_stack(display, calculator) && ok;
    GtkWidget *editor = calc_display_editor(display);
    GtkWidget *grid = GTK_WIDGET(calc_display_stack_grid(display));
    GtkWidget *scroll = gtk_widget_get_ancestor(grid, GTK_TYPE_SCROLLED_WINDOW);
    GtkGrid *column = calc_stack_grid_column(grid, CALC_STACK_VALUES);
    for (unsigned landscape = 0; landscape < 2; ++landscape) {
        calc_display_set_phone_landscape(display, landscape != 0);
        gtk_window_set_default_size(GTK_WINDOW(window), landscape ? 800 : 369, landscape ? 360 : 722);
        settle();
        bool complete = calc_depth(calculator) == 4;
        for (unsigned i = 0; i < G_N_ELEMENTS(values); ++i) {
            GtkWidget *row = gtk_grid_get_child_at(column, 0, (int)i);
            graphene_rect_t bounds;
            complete = row && gtk_widget_compute_bounds(row, scroll, &bounds) && bounds.origin.y >= -0.5 &&
                       bounds.origin.y + bounds.size.height <= gtk_widget_get_height(scroll) + 0.5 && complete;
            if (i == 3) complete = row && pango_layout_get_line_count(gtk_label_get_layout(GTK_LABEL(row))) == 2 &&
                                   complete;
        }
        ok = check(complete && answer_centred(editor), landscape ?
                   "Landscape shows all four registers and both complex X/Ans lines without vertical clipping" :
                   "Portrait shows all four registers and both complex X/Ans lines without vertical clipping") && ok;
        if (!landscape) {
            PangoLayout *digits = gtk_widget_create_pango_layout(editor, "12345678901234567890123456789012345678");
            int width = 0;
            pango_layout_get_pixel_size(digits, &width, NULL);
            GdkRectangle visible;
            gtk_text_view_get_visible_rect(GTK_TEXT_VIEW(editor), &visible);
            g_print("Phone answer digit capacity: 38 digits need %d pixels; available %d\n", width, visible.width);
            ok = check(width <= visible.width, "Portrait answer displays at least 38 ordinary decimal digits across") && ok;
            g_object_unref(digits);
        }
        ok = phone_display_image(calc_display_widget(display), landscape ? "landscape" : "portrait") && ok;
    }
    string_t *after = calc_result_text(calculator);
    ok = check(stored && after && !strcmp(string_c_str(stored), string_c_str(after)),
               "Compact phone typography and rotation preserve every stored and copied digit") && ok;
    bool filled = calc_action(calculator, "clear");
    for (unsigned i = 0; i < G_N_ELEMENTS(values); ++i) filled = calc_enter(calculator, values[3]) && filled;
    filled = canonical && calc_display_show_value(display, calculator, string_c_str(canonical), CALC_DECIMAL) &&
             calc_display_show_stack(display, calculator) && filled;
    grid = calc_display_stack_grid(display);
    scroll = gtk_widget_get_ancestor(grid, GTK_TYPE_SCROLLED_WINDOW);
    for (unsigned landscape = 0; landscape < 2; ++landscape) {
        calc_display_set_phone_landscape(display, landscape != 0);
        gtk_window_set_default_size(GTK_WINDOW(window), landscape ? 800 : 369, landscape ? 360 : 722);
        settle();
        GtkAdjustment *vertical = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(scroll));
        GtkPolicyType policy;
        gtk_scrolled_window_get_policy(GTK_SCROLLED_WINDOW(scroll), NULL, &policy);
        column = calc_stack_grid_column(grid, CALC_STACK_VALUES);
        GtkWidget *last = gtk_grid_get_child_at(column, 0, 3);
        graphene_rect_t bounds = GRAPHENE_RECT_INIT(0, 0, 0, 0);
        bool accessible = last && gtk_widget_compute_bounds(last, scroll, &bounds) && bounds.origin.y >= -0.5 &&
                          bounds.origin.y + bounds.size.height <= gtk_widget_get_height(scroll) + 0.5;
        g_print("Complex overflow %s: filled=%d policy=%d value=%g upper=%g page=%g; X %.1f + %.1f in %d\n",
                landscape ? "landscape" : "portrait", filled, policy, gtk_adjustment_get_value(vertical),
                gtk_adjustment_get_upper(vertical), gtk_adjustment_get_page_size(vertical),
                bounds.origin.y, bounds.size.height, gtk_widget_get_height(scroll));
        ok = check(filled && policy == GTK_POLICY_AUTOMATIC &&
                   gtk_adjustment_get_upper(vertical) > gtk_adjustment_get_page_size(vertical) &&
                   gtk_adjustment_get_value(vertical) > 0 && accessible,
                   landscape ? "Four complex landscape registers scroll while keeping the complete X value visible" :
                               "Four complex portrait registers scroll while keeping the complete X value visible") && ok;
        ok = phone_display_image(calc_display_widget(display),
                                 landscape ? "landscape-complex" : "portrait-complex") && ok;
    }
    string_free(after);
    string_free(canonical);
    string_free(stored);
    return ok;
}

static bool phone_layouts(calc_display_t *display, calc_t *calculator, GtkWidget *window)
{
    bool ok = calc_action(calculator, "clear") && calc_set_mode(calculator, CALC_RPN);
    const char *values[] = {"1", "2", "3", "4"};
    for (unsigned i = 0; i < G_N_ELEMENTS(values); ++i) ok = calc_enter(calculator, values[i]) && ok;
    string_t *before = calc_result_text(calculator);
    calc_display_set_infix(display, false);
    calc_display_set_phone(display, true);
    gtk_widget_add_css_class(window, "phone");
    gtk_window_set_decorated(GTK_WINDOW(window), false);
    ok = before && calc_display_show_value(display, calculator, string_c_str(before), CALC_DECIMAL) &&
         calc_display_show_stack(display, calculator) && ok;
    calc_display_set_phone_landscape(display, true);
    gtk_window_set_default_size(GTK_WINDOW(window), 720, 362);
    settle();
    GtkWidget *grid = GTK_WIDGET(calc_display_stack_grid(display));
    GtkWidget *scroll = gtk_widget_get_ancestor(grid, GTK_TYPE_SCROLLED_WINDOW);
    GtkGrid *column = calc_stack_grid_column(grid, CALC_STACK_VALUES);
    bool complete = scroll && calc_depth(calculator) == 4;
    g_print("Phone landscape: %zu registers; viewport %d pixels\n", calc_depth(calculator),
            scroll ? gtk_widget_get_height(scroll) : 0);
    for (unsigned i = 0; i < G_N_ELEMENTS(values); ++i) {
        GtkWidget *row = gtk_grid_get_child_at(column, 0, (int)i);
        graphene_rect_t bounds = GRAPHENE_RECT_INIT(0, 0, 0, 0);
        bool positioned = row && scroll && gtk_widget_compute_bounds(row, scroll, &bounds);
        g_print("Phone row %u: %s at %.1f + %.1f\n", i,
                row && GTK_IS_LABEL(row) ? gtk_label_get_text(GTK_LABEL(row)) : "missing",
                bounds.origin.y, bounds.size.height);
        complete = row && GTK_IS_LABEL(row) && !strcmp(gtk_label_get_text(GTK_LABEL(row)), values[i]) &&
            !gtk_label_get_selectable(GTK_LABEL(row)) &&
            positioned && bounds.origin.y >= -0.5 &&
            bounds.origin.y + bounds.size.height <= gtk_widget_get_height(scroll) + 0.5 && complete;
    }
    ok = check(complete, "Phone landscape shows all four real registers completely above Ans") && ok;
    ok = calc_display_set_input(display, "123.5") && ok;
    calc_display_set_phone_landscape(display, false);
    gtk_window_set_default_size(GTK_WINDOW(window), 369, 722);
    settle();
    ok = check(!strcmp(calc_display_input(display), "123.5") && calc_depth(calculator) == 4,
               "Portrait restores the stack allocation without changing pending entry or committed registers") && ok;
    GtkWidget *editor = calc_display_editor(display);
    char *input_method = NULL;
    g_object_get(editor, "im-module", &input_method, NULL);
    ok = check(!g_strcmp0(input_method, "simple") &&
               (gtk_text_view_get_input_hints(GTK_TEXT_VIEW(editor)) & GTK_INPUT_HINT_INHIBIT_OSK),
               "Mobile display focus suppresses the phone keyboard while preserving hardware-keyboard editing") && ok;
    g_free(input_method);
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor));
    GtkTextIter start, end;
    gtk_text_buffer_get_bounds(buffer, &start, &end);
    gtk_text_buffer_select_range(buffer, &end, &start);
    ok = check(!gtk_text_buffer_get_has_selection(buffer) && gtk_text_view_get_editable(GTK_TEXT_VIEW(editor)),
               "Mobile entry retains editing but cannot highlight text") && ok;
    gtk_text_buffer_insert_at_cursor(buffer, "6", 1);
    ok = check(!strcmp(calc_display_input(display), "123.56"), "Mobile typing still inserts at the entry caret") && ok;
    ok = calc_display_set_input(display, "123.5") && ok;
    calc_display_set_phone_landscape(display, true);
    gtk_window_set_default_size(GTK_WINDOW(window), 720, 362);
    settle();
    string_t *after = calc_result_text(calculator);
    ok = check(before && after && !strcmp(string_c_str(before), string_c_str(after)) &&
               !strcmp(calc_display_input(display), "123.5") && calc_depth(calculator) == 4,
               "Repeated phone rotation retains the answer, entry and complete RPN stack") && ok;
    const char *long_entry = "123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890";
    ok = calc_display_set_input(display, long_entry) && ok;
    settle();
    GtkWidget *bar = find_name(window, "marscalc-stack-horizontal");
    GtkAdjustment *horizontal = gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(bar));
    GtkWidget *answer_scroll = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
    GListModel *controllers = gtk_widget_observe_controllers(answer_scroll);
    GtkGestureDrag *pan = NULL;
    for (unsigned i = 0; i < g_list_model_get_n_items(controllers); ++i) {
        GtkEventController *controller = g_list_model_get_item(controllers, i);
        if (!g_strcmp0(gtk_event_controller_get_name(controller), "marscalc-phone-pan")) pan = GTK_GESTURE_DRAG(controller);
        else g_object_unref(controller);
    }
    if (pan) {
        gtk_adjustment_set_value(horizontal, 0);
        g_signal_emit_by_name(pan, "drag-begin", 0.0, 0.0);
        g_signal_emit_by_name(pan, "drag-update", -60.0, 0.0);
    }
    ok = check(pan && gtk_gesture_single_get_touch_only(GTK_GESTURE_SINGLE(pan)) &&
               gtk_adjustment_get_value(horizontal) > 20 && !gtk_text_buffer_get_has_selection(buffer) &&
               !strcmp(calc_display_input(display), long_entry),
               "Horizontal mobile entry drags pan the shared display without selecting or changing text") && ok;
    g_object_unref(controllers);
    ok = phone_complex_layouts(display, calculator, window) && ok;
    ok = phone_answer_unit_alignment(display, calculator, window) && ok;
    calc_display_set_phone(display, false);
    input_method = NULL;
    g_object_get(editor, "im-module", &input_method, NULL);
    ok = check(!input_method && gtk_text_view_get_input_hints(GTK_TEXT_VIEW(editor)) == GTK_INPUT_HINT_NONE,
               "Returning to desktop restores its normal display input method and keyboard policy") && ok;
    g_free(input_method);
    gtk_widget_remove_css_class(window, "phone");
    gtk_text_buffer_get_bounds(buffer, &start, &end);
    gtk_text_buffer_select_range(buffer, &end, &start);
    ok = check(gtk_text_buffer_get_has_selection(buffer) && pan &&
               gtk_event_controller_get_propagation_phase(GTK_EVENT_CONTROLLER(pan)) == GTK_PHASE_NONE,
               "Desktop text selection remains available and the phone pan gesture is disabled") && ok;
    g_clear_object(&pan);
    string_free(before);
    string_free(after);
    return ok;
}

int main(int argc, char **argv)
{
    bool precision_only = argc == 3 && !strcmp(argv[2], "--precision-frames");
    bool phone_only = argc == 3 && !strcmp(argv[2], "--phone-layouts");
    if (argc != 2 && !precision_only && !phone_only) return 2;
    gtk_init();
    calc_t *calculator = calc_new();
    if (!calculator || !calc_set_mode(calculator, CALC_RPN) || !calc_set_precision(calculator, 256)) return 1;
    calc_display_t *display = calc_display_new();
    calc_display_set_infix(display, false);
    GtkWidget *root = calc_display_widget(display), *editor = calc_display_editor(display);
    GtkWidget *window = g_object_ref_sink(gtk_window_new()), *body = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_widget_add_css_class(window, "calculator");
    gtk_window_set_default_size(GTK_WINDOW(window), 520, 600);
    gtk_window_set_child(GTK_WINDOW(window), body);
    gtk_box_append(GTK_BOX(body), root);
    GtkWidget *spare = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_widget_set_vexpand(spare, true);
    gtk_box_append(GTK_BOX(body), spare);
    GtkCssProvider *style = gtk_css_provider_new(), *palette = gtk_css_provider_new();
    GdkDisplay *screen = gtk_widget_get_display(window);
    gtk_style_context_add_provider_for_display(screen, GTK_STYLE_PROVIDER(style), GTK_STYLE_PROVIDER_PRIORITY_APPLICATION);
    gtk_style_context_add_provider_for_display(screen, GTK_STYLE_PROVIDER(palette),
                                               GTK_STYLE_PROVIDER_PRIORITY_APPLICATION + 1);
    string_t *path = fmt_string("{assets}/calculator.css", FMT(assets, argv[1]));
    gtk_css_provider_load_from_path(style, string_c_str(path));
    string_free(path);
    calc_skins_t *skins = calc_skins_new(argv[1]);
    GtkWidget *picture = g_object_ref_sink(gtk_picture_new());
    bool ok = skins && calc_skin_apply(skins, 0, palette, GTK_PICTURE(picture));
    ok = calc_display_show_stack(display, calculator) && ok;
    gtk_window_present(GTK_WINDOW(window));
    settle();
    if (phone_only) {
        ok = phone_layouts(display, calculator, window) && ok;
        goto done;
    }
    if (precision_only) {
        gtk_window_set_default_size(GTK_WINDOW(window), 1000, 600);
        settle();
        ok = check(precision_frames(display, calculator, window),
                   "Precision refreshes present stable register layouts from the first frame") && ok;
        goto done;
    }
    int height = gtk_widget_get_height(root);
    ok = check(answer_control_centred(display, editor),
               "Cancel stays right-aligned and is vertically centred within Ans in Stack and standalone views") && ok;
    ok = calc_display_show_stack(display, calculator) && ok;
    settle();
    GtkWidget *answer_scroll = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
    int answer_height = gtk_widget_get_height(answer_scroll);
    ok = check(show_value(display, calculator, "3+4i") && gtk_widget_get_height(root) == height,
               "Complex answers retain the empty stack display's compact height") && ok;
    char *text = buffer_text(editor);
    GtkWidget *grid = calc_display_stack_grid(display);
    GtkWidget *x = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_VALUES), 0, 3);
    GtkWidget *unit = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_UNITS), 0, 3);
    ok = check(!strcmp(text, "3 + 4i") && !strcmp(text, gtk_label_get_text(GTK_LABEL(x))) &&
               !strcmp(calc_display_text(display), "3 + 4i") && gtk_widget_get_opacity(unit) == 0 &&
               gtk_widget_get_opacity(answer_unit(editor)) == 0 &&
               gtk_widget_has_css_class(editor, "stack-answer"),
               "Short imaginary parts keep inline i in both rows, without a second marker or changed copy text") && ok;
    g_free(text);
    ok = show_value(display, calculator, "0.25+0.2i") && ok;
    text = buffer_text(editor);
    grid = calc_display_stack_grid(display);
    x = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_VALUES), 0, 3);
    ok = check(!strcmp(text, "0.25 + 0.2i") && !strcmp(text, gtk_label_get_text(GTK_LABEL(x))) &&
               answer_centred(editor) && gtk_widget_get_height(root) == height &&
               gtk_widget_get_height(answer_scroll) == answer_height,
               "Short complex results share one centred line without shrinking Ans or the display") && ok;
    g_free(text);
    static const char *const alignment_values[] = {"pi", "log(-1)", "pi+e*i", "0.25+0.2i"};
    bool alignment_ok = true;
    for (unsigned i = 0; i < G_N_ELEMENTS(alignment_values); ++i) {
        alignment_ok = show_value(display, calculator, alignment_values[i]) && alignment_ok;
        gtk_widget_grab_focus(editor);
        settle();
        alignment_ok = answer_centred(editor) && gtk_widget_get_height(root) == height &&
                       gtk_widget_get_height(answer_scroll) == answer_height && alignment_ok;
    }
    for (unsigned i = 0; i < G_N_ELEMENTS(alignment_values); ++i) {
        calc_display_set_input(display, "123456789\n123456789\n123456789\n123456789\n123456789\n123456789");
        GtkTextIter end;
        gtk_text_buffer_get_end_iter(gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor)), &end);
        gtk_text_buffer_place_cursor(gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor)), &end);
        gtk_text_view_scroll_to_iter(GTK_TEXT_VIEW(editor), &end, 0, false, 0, 0);
        settle();
        alignment_ok = show_value(display, calculator, alignment_values[i]) && answer_centred(editor) && alignment_ok;
    }
    ok = check(alignment_ok,
               "GTK centres unpadded real, imaginary and two-line answers, including after scrolled input") && ok;
    calc_display_show_error(display, "An operation failed");
    settle();
    ok = calc_display_dismiss_error(display) && ok;
    settle();
    text = buffer_text(editor);
    ok = check(!strcmp(text, "0.25 + 0.2i") && answer_centred(editor) &&
               gtk_widget_get_height(root) == height && gtk_widget_get_height(answer_scroll) == answer_height,
               "Dismissing a diagnostic restores the centred compact answer and both fixed heights") && ok;
    g_free(text);
    ok = show_value(display, calculator, "1234567890123456789012345678+9876543210987654321098765432i") && ok;
    text = buffer_text(editor);
    grid = calc_display_stack_grid(display);
    x = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_VALUES), 0, 3);
    ok = check(strchr(text, '\n') && strchr(gtk_label_get_text(GTK_LABEL(x)), '\n') && answer_centred(editor),
               "Longer complex answers and registers retain two component lines") && ok;
    int two_line_row_height = gtk_widget_get_height(x);
    g_free(text);
    gtk_window_set_default_size(GTK_WINDOW(window), 1000, 600);
    settle();
    text = buffer_text(editor);
    ok = check(!strchr(text, '\n') && !strchr(gtk_label_get_text(GTK_LABEL(x)), '\n') &&
               answer_centred(editor) && gtk_widget_get_height(root) == height &&
               gtk_widget_get_height(answer_scroll) == answer_height,
               "Widening the window compacts both rows and preserves both display heights") && ok;
    graphene_rect_t compact_row_bounds, pinned_answer_bounds;
    bool compact_bounds = gtk_widget_compute_bounds(x, root, &compact_row_bounds) &&
                          gtk_widget_compute_bounds(answer_scroll, root, &pinned_answer_bounds);
    ok = check(compact_bounds && gtk_widget_get_height(x) < two_line_row_height &&
               pinned_answer_bounds.origin.y > compact_row_bounds.origin.y + compact_row_bounds.size.height + 8,
               "Compact registers may shrink and leave a gap above the pinned, unchanged Ans area") && ok;
    g_free(text);
    gtk_window_set_default_size(GTK_WINDOW(window), 520, 600);
    settle();
    text = buffer_text(editor);
    ok = check(strchr(text, '\n') && strchr(gtk_label_get_text(GTK_LABEL(x)), '\n') &&
               answer_centred(editor) && gtk_widget_get_height(root) == height &&
               gtk_widget_get_height(answer_scroll) == answer_height,
               "Narrowing restores two lines without changing Ans or the total display height") && ok;
    g_free(text);
    ok = calc_action(calculator, "clear") && ok;
    for (unsigned i = 0; i < 6; ++i)
        ok = calc_enter(calculator, "1234567890123456789012345678+9876543210987654321098765432i") && ok;
    string_t *stack_answer = calc_result_text(calculator);
    ok = stack_answer && calc_display_show_value(display, calculator, string_c_str(stack_answer), CALC_DECIMAL) &&
         calc_display_show_stack(display, calculator) && ok;
    string_free(stack_answer);
    settle();
    grid = calc_display_stack_grid(display);
    GtkScrolledWindow *stack_pane = GTK_SCROLLED_WINDOW(gtk_widget_get_ancestor(grid, GTK_TYPE_SCROLLED_WINDOW));
    GtkAdjustment *fitted_stack = gtk_scrolled_window_get_vadjustment(stack_pane);
    ok = check(gtk_adjustment_get_upper(fitted_stack) > gtk_adjustment_get_page_size(fitted_stack) &&
               gtk_widget_get_mapped(gtk_scrolled_window_get_vscrollbar(stack_pane)),
               "Six two-line registers show a vertical scrollbar when their rows overflow") && ok;
    gtk_window_set_default_size(GTK_WINDOW(window), 1000, 600);
    settle();
    GtkWidget *last_register = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_VALUES), 0, 5);
    graphene_rect_t fitted_rows, fitted_answer;
    bool fitted_bounds = gtk_widget_compute_bounds(last_register, root, &fitted_rows) &&
                         gtk_widget_compute_bounds(answer_scroll, root, &fitted_answer);
    ok = check(fitted_bounds && calc_depth(calculator) == 6 &&
               fitted_answer.origin.y > fitted_rows.origin.y + fitted_rows.size.height + 8 &&
               gtk_adjustment_get_upper(fitted_stack) <= gtk_adjustment_get_page_size(fitted_stack) + 0.5 &&
               !gtk_widget_get_mapped(gtk_scrolled_window_get_vscrollbar(stack_pane)) &&
               gtk_widget_get_height(root) == height && gtk_widget_get_height(answer_scroll) == answer_height,
               "Compacting six registers leaves a gap above Ans and removes the vertical scrollbar") && ok;
    ok = check(precision_frames(display, calculator, window),
               "Precision refreshes present the final compact or split registers and scroll position from the first frame") && ok;
    gtk_window_set_default_size(GTK_WINDOW(window), 520, 600);
    settle();
    ok = show_value(display, calculator, "log(-1)") && ok;
    grid = calc_display_stack_grid(display);
    x = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_VALUES), 0, 3);
    unit = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_UNITS), 0, 3);
    text = buffer_text(editor);
    ok = check(!strchr(text, '\n') && *text != '+' &&
               !strcmp(text, gtk_label_get_text(GTK_LABEL(x))) && !strcmp(text, calc_display_text(display)) &&
               !strcmp(gtk_label_get_text(GTK_LABEL(unit)), "i") &&
               !strcmp(gtk_label_get_text(GTK_LABEL(answer_unit(editor))), "i") &&
               gtk_widget_get_opacity(unit) == 1 && gtk_widget_get_opacity(answer_unit(editor)) == 1 &&
               gtk_widget_get_height(root) == height,
               "Pure imaginary log(-1) omits the zero real line in X and Ans, with aligned overflow units") && ok;
    g_free(text);
    ok = show_value(display, calculator, "-2i") && ok;
    grid = calc_display_stack_grid(display);
    x = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_VALUES), 0, 3);
    unit = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_UNITS), 0, 3);
    text = buffer_text(editor);
    ok = check(!strcmp(text, "-2i") && !strcmp(text, gtk_label_get_text(GTK_LABEL(x))) &&
               gtk_widget_get_opacity(unit) == 0 && gtk_widget_get_opacity(answer_unit(editor)) == 0,
               "Short purely imaginary answers retain their sign and inline i without an extra row") && ok;
    g_free(text);
    ok = calc_display_set_input(display, "12.5") && ok;
    settle();
    ok = check(gtk_widget_get_height(root) == height && !strcmp(calc_display_input(display), "12.5"),
               "A separate pending entry leaves compact geometry and committed registers unchanged") && ok;
    calc_display_show_error(display, "An operation failed");
    settle();
    ok = check(gtk_widget_get_height(root) == height && calc_display_dismiss_error(display) &&
               !strcmp(calc_display_input(display), "12.5"),
               "Diagnostics keep the same display height and restore pending input") && ok;
    static const char long_value[] =
        "1+0.123456789012345678901234567890123456789012345678901234567890123456789012345678i";
    ok = show_value(display, calculator, long_value) && ok;
    grid = calc_display_stack_grid(display);
    unit = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_UNITS), 0, 3);
    GtkWidget *bar = find_name(root, "marscalc-stack-horizontal");
    GtkAdjustment *shared = gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(bar));
    GtkAdjustment *stack = calc_stack_grid_horizontal(grid);
    GtkAdjustment *answer = gtk_scrolled_window_get_hadjustment(GTK_SCROLLED_WINDOW(
        gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW)));
    graphene_rect_t bar_bounds, answer_bounds;
    bool measured = gtk_widget_compute_bounds(bar, root, &bar_bounds) &&
                    gtk_widget_compute_bounds(editor, root, &answer_bounds);
    ok = check(gtk_widget_get_visible(bar) && measured && bar_bounds.origin.y >=
               answer_bounds.origin.y + answer_bounds.size.height && gtk_widget_get_height(root) == height &&
               gtk_widget_get_opacity(unit) == 1 && gtk_widget_get_opacity(answer_unit(editor)) == 1,
               "Clipped imaginary units stay visible and the sole horizontal scrollbar sits below Ans") && ok;
    ok = check(wheel_scroll(root, shared),
               "Shift-wheel is captured across the display, scrolls horizontally, clamps and leaves plain wheel alone") && ok;
    gtk_adjustment_set_value(shared, 50);
    settle();
    ok = check(fabs(gtk_adjustment_get_value(stack) - 50) < 1 &&
               fabs(gtk_adjustment_get_value(answer) - 50) < 1,
               "One horizontal scrollbar moves both native value panes together") && ok;
    gtk_adjustment_set_value(shared, gtk_adjustment_get_upper(shared) - gtk_adjustment_get_page_size(shared));
    settle();
    if (gtk_widget_get_opacity(unit) || gtk_widget_get_opacity(answer_unit(editor)))
        g_print("Unit visibility at horizontal end: stack=%g; answer=%g; shared=%g/%g; stack=%g/%g; answer=%g/%g\n",
                 gtk_widget_get_opacity(unit), gtk_widget_get_opacity(answer_unit(editor)),
                 gtk_adjustment_get_value(shared), gtk_adjustment_get_upper(shared),
                 gtk_adjustment_get_value(stack), gtk_adjustment_get_upper(stack),
                 gtk_adjustment_get_value(answer), gtk_adjustment_get_upper(answer));
    ok = check(gtk_widget_get_opacity(unit) == 0 && gtk_widget_get_opacity(answer_unit(editor)) == 0,
               "Revealing inline i hides each right-hand fallback marker") && ok;
    for (unsigned i = 0; i < 7; ++i)
        ok = calc_enter(calculator, long_value) && ok;
    ok = calc_display_show_stack(display, calculator) && ok;
    settle();
    grid = calc_display_stack_grid(display);
    GtkAdjustment *vertical = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(
        gtk_widget_get_ancestor(grid, GTK_TYPE_SCROLLED_WINDOW)));
    gtk_adjustment_set_value(vertical, 0);
    gtk_adjustment_set_value(shared, 50);
    settle();
    ok = check(gtk_adjustment_get_upper(vertical) > gtk_adjustment_get_page_size(vertical) &&
               gtk_adjustment_get_value(vertical) == 0 && gtk_widget_get_height(root) == height,
               "Horizontal browsing preserves the chosen older registers and fixed display height") && ok;
    GtkWidget *pointer_stack = gtk_widget_get_ancestor(grid, GTK_TYPE_SCROLLED_WINDOW);
    ok = check(stack_pointer_scroll(window, pointer_stack, editor, shared),
               "Pointer wheel scrolls over register labels, values and units; Shift-wheel and Ans stay independent") && ok;
    ok = show_value(display, calculator,
        "0.123456789012345678901234567890123456789012345678901234567890123456789012345678+2i") && ok;
    grid = calc_display_stack_grid(display);
    unit = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_UNITS), 0, 3);
    ok = check(gtk_widget_get_visible(bar) && gtk_widget_get_opacity(unit) == 0 &&
               gtk_widget_get_opacity(answer_unit(editor)) == 0 && gtk_widget_get_height(root) == height,
               "A long real part never moves a short imaginary part's i to the right gutter") && ok;
    char *stack_text = buffer_text(editor);
    calc_display_hide_stack(display);
    settle();
    text = buffer_text(editor);
    GtkWidget *editor_scroll = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
    GtkWidget *header = gtk_grid_get_child_at(GTK_GRID(gtk_widget_get_ancestor(editor_scroll, GTK_TYPE_GRID)), 0, 2);
    ok = check(!strcmp(text, stack_text) && !gtk_widget_get_visible(header) &&
               gtk_text_view_get_wrap_mode(GTK_TEXT_VIEW(editor)) == GTK_WRAP_NONE &&
               gtk_widget_has_css_class(editor, "stack-answer") && gtk_widget_get_visible(bar) &&
               wheel_scroll(root, shared),
               "Standalone output shares Ans font, two component lines and Shift-wheel without a header column") && ok;
    g_free(text);
    g_free(stack_text);
    calc_display_set_infix(display, true);
    settle();
    int standalone_height = gtk_widget_get_height(root);
    graphene_rect_t standalone_bounds;
    bool standalone_visible = gtk_widget_compute_bounds(root, body, &standalone_bounds);
    ok = check(!gtk_widget_get_visible(header) && !calc_display_showing_stack(display) &&
               standalone_visible && standalone_bounds.size.height >= 120 && wheel_scroll(root, shared),
               "Infix has room for editing above the shared scrollbar, without a register-label column") && ok;
    int standalone_answer_height = gtk_widget_get_height(answer_scroll);
    ok = calc_enter(calculator, "0.25+0.2i") && ok;
    string_t *short_answer = calc_result_text(calculator);
    ok = short_answer && calc_display_show_value(display, calculator, string_c_str(short_answer), CALC_DECIMAL) && ok;
    string_free(short_answer);
    settle();
    text = buffer_text(editor);
    ok = check(!strcmp(text, "0.25 + 0.2i") && answer_centred(editor) &&
               !gtk_widget_get_visible(header) && gtk_widget_get_height(root) == standalone_height &&
               gtk_widget_get_height(answer_scroll) == standalone_answer_height,
               "Standalone Infix results use one centred line while keeping their full answer area") && ok;
    g_free(text);
    ok = calc_display_set_input(display, "sin(pi/2)") && ok;
    settle();
    ok = check(!strcmp(calc_display_input(display), "sin(pi/2)") &&
               !gtk_widget_has_css_class(editor, "stack-answer") && gtk_widget_get_height(root) == standalone_height,
               "Standalone input remains editable with ordinary weight") && ok;
    calc_display_set_infix(display, false);
    ok = calc_display_show_stack(display, calculator) && ok;
    settle();
    ok = check(answer_presentations(display, calculator) && gtk_widget_get_height(root) == height,
               "Fraction, DMS, percentage and decimal toggles change only Ans, including after reopening Stack") && ok;
    ok = show_value(display, calculator, "sin(pi)") && ok;
    grid = calc_display_stack_grid(display);
    GtkWidget *zero = gtk_grid_get_child_at(calc_stack_grid_column(grid, CALC_STACK_VALUES), 0, 3);
    text = buffer_text(editor);
    number_t value = calc_result(calculator);
    ok = check(!strcmp(text, "0.0") && !strcmp(gtk_label_get_text(GTK_LABEL(zero)), "0.0") &&
               num_is_zero(value) && num_is_exact(value),
               "Exact sin(pi) is shown as 0.0 in both X and Ans without changing its native exact value") && ok;
    num_destroy(&value);
    g_free(text);
    ok = check(fraction_answers_visible(display, calculator),
               "Ordinary and mixed fractions fit editable Infix and centred answers, including larger glyph metrics") && ok;
    ok = check(fraction_typography(display),
               "Fractions have readable proportional glyphs while whole parts and subsequent digits retain their normal font") && ok;
    ok = check(fraction_entry_cases(display, calculator),
               "Fraction keys retain exact ordinary and mixed operands through typing, backspace, cursor edits and mode changes") && ok;
    ok = check(fraction_entry_session(display, calculator),
               "Complete and unfinished fraction fields survive transactional session recovery without numeric conversion") && ok;
    ok = check(fraction_key_states(display, calculator),
               "The mixed-number key follows entry, cursor edits and Backspace; commits reset it and retain Frac/Dec answers") && ok;
    ok = check(large_integer_answer(display, calculator),
               "Fibonacci at one million is rounded and has complete centred scientific output in X, Ans and Infix") && ok;
    ok = phone_layouts(display, calculator, window) && ok;
done:
    gtk_window_destroy(GTK_WINDOW(window));
    calc_display_free(display);
    calc_free(calculator);
    calc_skins_free(skins);
    g_object_unref(picture);
    gtk_style_context_remove_provider_for_display(screen, GTK_STYLE_PROVIDER(style));
    gtk_style_context_remove_provider_for_display(screen, GTK_STYLE_PROVIDER(palette));
    g_object_unref(style);
    g_object_unref(palette);
    g_object_unref(window);
    return ok ? 0 : 1;
}
