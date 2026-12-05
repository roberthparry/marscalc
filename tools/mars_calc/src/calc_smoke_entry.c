/**
 * @file calc_smoke_entry.c
 * @brief Optional GTK self-checks for prefix function entry, literal operators and retained constant identities.
 *
 * Uses an independent text surface and disposable session to verify ordinary digits remain editable while
 * explicitly selected constants retain their identities through operators, the persistent stack pane,
 * diagnostics and reopening. Named functions and aliases insert calls for following input, including after
 * answers; operator shortcuts preserve ordinary text editing. Session checks include the enabled Stack choice
 * while Infix hides its pane, and blank entry capture preserves its visible cursor at the beginning.
 * Invoked only by the calculator's smoke-test route; it never changes the live calculator or user preferences.
 */
#include <gtk/gtk.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#include "calc_functions.h"
#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_constants_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_display_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_entry_internal.h"

static bool smoke_entry_source(calc_display_t *display, const char *expected)
{
    string_t *source = calc_display_source(display);
    bool ok = source && !strcmp(string_c_str(source), expected);
    if (!ok)
        g_printerr("Constant source: got %s; expected %s\n", source ? string_c_str(source) : "(null)", expected);
    string_free(source);
    return ok;
}

static bool smoke_infix_operations(void)
{
    static const struct { const char *input, *operation, *expected; int cursor, selection; } cases[] = {
        {"3+π/8",      "sin",       "3+π/8sin(",       -1, -1},
        {"(3+π/8)",    "sqrt",      "(3+π/8)sqrt(",     -1, -1},
        {"(3+π/8",     "inv",       "(3+π/8inv(",       -1, -1},
        {"",           "sqrt",      "sqrt(",            -1, -1},
        {"2+3",        "square",    "2+3^2",            -1, -1},
        {"2*-3",       "square",    "2*-3^2",           -1, -1},
        {"2^3",        "square",    "2^3^2",            -1, -1},
        {"3+π/8",      "square",    "3+π/8^2",          -1, -1},
        {"(3+π/8)",    "square",    "(3+π/8)^2",        -1, -1},
        {"2+3*4",      "square",    "2+3^2*4",           3, -1},
        {"2+3",        "square",    "^2",                0,  3},
        {"-3",         "factorial", "-3!",              -1, -1},
        {"2+3",        "sin",       "2+sin(3",           2, -1},
        {"2+3",        "sqrt",      "sqrt(",             0,  3},
        {"2+",         "sqrt",      "2+sqrt(",          -1, -1},
        {"1e122",      "neg",       "1e-122",           -1, -1},
        {"2⁄3",        "square",    "2⁄3^2",            -1, -1},
    };
    calc_display_t *display = calc_display_new();
    if (!display) return false;
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(display)));
    bool ok = true;
    for (unsigned i = 0; i < sizeof cases / sizeof *cases; ++i) {
        ok = calc_display_set_input(display, cases[i].input) && ok;
        if (cases[i].cursor >= 0) {
            GtkTextIter first, last;
            gtk_text_buffer_get_iter_at_offset(buffer, &first, cases[i].cursor);
            gtk_text_buffer_get_iter_at_offset(buffer, &last,
                cases[i].selection >= 0 ? cases[i].selection : cases[i].cursor);
            gtk_text_buffer_select_range(buffer, &last, &first);
        }
        bool valid = calc_display_insert_operation(display, cases[i].operation, 1);
        bool matches = valid && !strcmp(calc_display_input(display), cases[i].expected);
        if (!matches) g_printerr("Infix insertion: %s [%s] -> %s; expected %s\n", cases[i].input,
                                 cases[i].operation, calc_display_input(display), cases[i].expected);
        ok = matches && ok;
    }
    /* Every catalogue function and alias uses the same prefix rule, regardless of arity or prior result. */
    for (size_t i = 0; i < calc_function_count(); ++i) {
        const calc_function_t *function = calc_function_at(i);
        const char *name = function->name;
        if (!name[1] || !strcmp(name, "square") || !strcmp(name, "factorial") || !strcmp(name, "neg")) continue;
        string_t *call = fmt_string("{name}({end}", FMT(name), FMT(end, function->minimum_arity ? "" : ")"));
        for (unsigned context = 0; context < 3; ++context) {
            if (context == 2) calc_display_show_result(display, "0.5");
            else ok = calc_display_set_input(display, context ? "3+π/8" : "") && ok;
            string_t *expected = fmt_string("{before}{call}", FMT(before, context == 1 ? "3+π/8" : ""), FMT(call));
            ok = expected && call && calc_display_insert_operation(display, name, function->minimum_arity) &&
                 calc_display_editing(display) && !strcmp(calc_display_input(display), string_c_str(expected)) && ok;
            string_free(expected);
        }
        string_free(call);
    }
    static const struct { const char *operation, *expected; } continuations[] = {
        {"square", "ans^2"}, {"factorial", "ans!"}, {"^", "ans^"},
        {"+", "ans+"}, {"neg", "ans-"}, {"*", "ans*"}, {"/", "ans/"}
    };
    for (unsigned i = 0; i < sizeof continuations / sizeof *continuations; ++i) {
        calc_display_show_result(display, "0.5");
        ok = calc_display_insert_operation(display, continuations[i].operation, 1) &&
             !strcmp(calc_display_input(display), continuations[i].expected) && ok;
    }
    ok = calc_display_set_input(display, "2+") && calc_display_insert_constant(display, "π", "pi") &&
         calc_display_insert_operation(display, "square", 1) && !strcmp(calc_display_input(display), "2+π^2") &&
         smoke_entry_source(display, "2+(pi)^2") && ok;
    ok = calc_display_set_input(display, "") && ok;
    GtkTextIter cursor;
    gtk_text_buffer_get_iter_at_mark(buffer, &cursor, gtk_text_buffer_get_insert(buffer));
    calc_session_view_t view = {0};
    ok = !*calc_display_text(display) && gtk_text_iter_get_offset(&cursor) == 0 &&
         gtk_text_view_get_cursor_visible(GTK_TEXT_VIEW(calc_display_editor(display))) &&
         calc_display_capture_session(display, &view) && view.editing && !*string_c_str(view.input) &&
         !view.cursor && !view.anchor && ok;
    calc_session_view_clear(&view);
    calc_display_free(display);
    g_print("Calculator Infix entry: %s (prefix calls, literal operators, cursor, selection, answer and blank entry)\n",
            ok ? "passed" : "failed");
    return ok;
}

bool calc_smoke_entry_sources(void)
{
    calc_display_t *display = calc_display_new();
    calc_t *calculator = calc_new(), *loaded = calc_new(), *reference = calc_new();
    bool ok = smoke_infix_operations() && display && calc_display_insert_constant(display, "π", "pi") &&
              !strcmp(calc_display_text(display), "π") && smoke_entry_source(display, "(pi)") &&
              calc_display_insert(display, "+2") && smoke_entry_source(display, "(pi)+2");
    ok = calc_display_show_stack(display, calculator) && ok;
    calc_display_set_infix(display, false);
    ok = calc_display_showing_stack(display) && calc_display_editing(display) &&
         !strcmp(calc_display_text(display), "π+2") && ok;
    calc_display_hide_stack(display);
    ok = smoke_entry_source(display, "(pi)+2") && ok;
    ok = calc_display_show_stack(display, calculator) && ok;
    calc_display_show_error(display, "test diagnostic");
    ok = calc_display_showing_stack(display) && calc_display_dismiss_error(display) &&
         smoke_entry_source(display, "(pi)+2") && ok;
    calc_display_set_infix(display, true);
    ok = !calc_display_showing_stack(display) && smoke_entry_source(display, "(pi)+2") && ok;
    calc_session_view_t view = {0}, restored = {0};
    string_t *source = calc_display_source(display);
    ok = calc_display_capture_session(display, &view) && view.stack && source && calc_set_precision(calculator, 53) &&
         calc_enter(calculator, string_c_str(source)) && ok;
    string_free(source);
    string_t *temporary = string_new_with("/tmp");
    file_t *root = file_create_temp_directory(temporary);
    string_t *path = root ? fmt_string("{root}/session", FMT(root, file_path(root))) : NULL;
    file_t *session = path ? file_new(path) : NULL;
    bool found = false;
    ok = session && calc_session_save(path, calculator, &view) &&
         calc_session_load(path, &loaded, &restored, &found) && found && restored.stack &&
         calc_display_set_input(display, "unrelated") && calc_display_restore_session(display, loaded, &restored) &&
         smoke_entry_source(display, "(pi)+2") && calc_set_precision(loaded, 1024) &&
         calc_set_precision(reference, 1024) && calc_enter(reference, "pi+2") && ok;
    number_t value = calc_result(loaded), expected = calc_result(reference);
    ok = num_eq(value, expected) && ok;
    num_destroy(&expected);
    num_destroy(&value);
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(display)));
    GtkTextIter first, last;
    ok = !strcmp(calc_display_text(display), "π+2") &&
         calc_display_set_input(display, "") && calc_display_insert_constant(display, "3.14159", "pi") &&
         calc_display_insert(display, "+2") && ok;
    gtk_text_buffer_get_iter_at_offset(buffer, &first, 2);
    gtk_text_buffer_get_iter_at_offset(buffer, &last, 3);
    gtk_text_buffer_delete(buffer, &first, &last);
    gtk_text_buffer_insert(buffer, &first, "9", 1);
    ok = smoke_entry_source(display, "3.94159+2") && ok;
    ok = calc_display_set_input(display, "3.14159") && smoke_entry_source(display, "3.14159") &&
         calc_display_set_input(display, "2+") && calc_display_insert_constant(display, "2.71828", "e") &&
         calc_display_insert(display, "+") && calc_display_insert_constant(display, "3.14159", "pi") &&
         smoke_entry_source(display, "2+(e)+(pi)") && ok;
    string_t *annotations = calc_display_annotations(display), *visible = string_new_with(calc_display_input(display));
    ok = annotations && visible && calc_display_set_input(display, string_c_str(visible)) &&
         calc_display_annotate(display, annotations) && smoke_entry_source(display, "2+(e)+(pi)") && ok;
    string_free(visible);
    string_free(annotations);
    calc_display_set_infix(display, false);
    ok = calc_display_showing_stack(display) && ok;
    ok = calc_display_set_input(display, "") && calc_display_insert_constant(display, "3.14159", "pi") &&
         calc_display_insert(display, "5") && smoke_entry_source(display, "3.141595") &&
         calc_display_showing_stack(display) && ok;
    calc_display_hide_stack(display);
    calc_display_set_infix(display, true);
    ok = calc_display_set_input(display, "sin(") && calc_display_insert_constant(display, "π", "pi") &&
         calc_display_insert(display, "/2)") && !strcmp(calc_display_input(display), "sin(π/2)") &&
         smoke_entry_source(display, "sin((pi)/2)") && ok;
    string_t *angle_source = calc_display_source(display);
    ok = angle_source && calc_set_mode(reference, CALC_INFIX) && calc_set_angle_mode(reference, CALC_RADIANS) &&
         calc_enter(reference, string_c_str(angle_source)) && ok;
    string_t *answer = calc_result_text(reference);
    calc_display_show_result(display, answer ? string_c_str(answer) : NULL);
    ok = answer && !strcmp(string_c_str(answer), "1.0") && calc_display_presentation(display) == CALC_DECIMAL &&
         !strstr(calc_display_text(display), "π") && ok;
    string_free(answer);
    string_free(angle_source);
    ok = calc_display_set_input(display, "23") && ok;
    gtk_text_buffer_get_iter_at_offset(buffer, &first, 1);
    gtk_text_buffer_place_cursor(buffer, &first);
    ok = calc_display_insert_constant(display, "π", "pi") && !strcmp(calc_display_input(display), "2*π*3") &&
         smoke_entry_source(display, "2*(pi)*3") && ok;
    static const char *const names[] = {"pi", "e", "i", "phi", "@gamma", "catalan", "apery"};
    for (unsigned i = 0; i < sizeof names / sizeof *names; ++i) {
        const char *symbol = calc_constant_symbol(names[i]);
        string_t *expected_source = fmt_string("({name})", FMT(name, names[i]));
        ok = symbol && expected_source && calc_display_set_input(display, "") &&
             calc_display_insert_constant(display, symbol, names[i]) &&
             !strcmp(calc_display_input(display), symbol) &&
             smoke_entry_source(display, string_c_str(expected_source)) && ok;
        string_t *origins = calc_display_annotations(display);
        ok = origins && expected_source && calc_display_set_input(display, symbol) && calc_display_annotate(display, origins) &&
             smoke_entry_source(display, string_c_str(expected_source)) && ok;
        string_free(origins);
        string_free(expected_source);
    }
    calc_session_view_t disabled = {0};
    ok = calc_display_capture_session(display, &disabled) && !disabled.stack && ok;
    calc_session_view_clear(&disabled);
    if (session)
        ok = file_delete(session) && ok;
    ok = root && file_remove_directory(root) && ok;
    file_free(session);
    file_free(root);
    string_free(path);
    string_free(temporary);
    calc_free(reference);
    calc_free(loaded);
    calc_free(calculator);
    calc_session_view_clear(&restored);
    calc_session_view_clear(&view);
    calc_display_free(display);
    g_print("Calculator constant origins: %s (π entry, decimal answers, numeric edits, operators and saved sources)\n",
            ok ? "passed" : "failed");
    return ok;
}
