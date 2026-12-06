/**
 * @file test_calc_display.c
 * @brief Native stack-display geometry and shared-scroll regression checks.
 *
 * Uses a disposable GTK window and controller, without reading or saving a user session. Exercises real,
 * complex, pending and diagnostic views at fixed compact height, inline and overflow imaginary units,
 * a single bottom scrollbar moving the answer and stack together, answer-only percentage/DMS views,
 * compact standalone/Infix output, real pointer-wheel routing over stack columns and display-wide Shift-wheel handling.
 * Run sequentially in the GUI suite.
 */
#include <X11/Xlib.h>
#include <dlfcn.h>
#include <gdk/x11/gdkx.h>
#include <math.h>
#include <string.h>
#include <gtk/gtk.h>

#include "format-t.h"
#include "calc_engine.h"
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

static GtkWidget *answer_unit(GtkWidget *editor)
{
    GtkWidget *scroll = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
    return gtk_grid_get_child_at(GTK_GRID(gtk_widget_get_parent(scroll)), 2, 2);
}

static bool answer_centred(GtkWidget *editor)
{
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor));
    GtkTextIter first, last;
    gtk_text_buffer_get_bounds(buffer, &first, &last);
    GdkRectangle top, bottom, visible;
    gtk_text_view_get_iter_location(GTK_TEXT_VIEW(editor), &first, &top);
    gtk_text_view_get_iter_location(GTK_TEXT_VIEW(editor), &last, &bottom);
    gtk_text_view_get_visible_rect(GTK_TEXT_VIEW(editor), &visible);
    int first_y, last_y;
    gtk_text_view_buffer_to_window_coords(GTK_TEXT_VIEW(editor), GTK_TEXT_WINDOW_WIDGET, 0, top.y, NULL, &first_y);
    gtk_text_view_buffer_to_window_coords(GTK_TEXT_VIEW(editor), GTK_TEXT_WINDOW_WIDGET, 0,
                                         bottom.y + bottom.height, NULL, &last_y);
    GtkWidget *pane = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
    graphene_point_t first_point = GRAPHENE_POINT_INIT(0, first_y), last_point = GRAPHENE_POINT_INIT(0, last_y);
    graphene_point_t first_in_pane = {0}, last_in_pane = {0};
    bool coordinates = gtk_widget_compute_point(editor, pane, &first_point, &first_in_pane) &&
                       gtk_widget_compute_point(editor, pane, &last_point, &last_in_pane);
    double centre = (first_in_pane.y + last_in_pane.y) / 2.0;
    double wanted = gtk_widget_get_height(pane) / 2.0;
    graphene_rect_t editor_bounds;
    bool unpadded = gtk_widget_compute_bounds(editor, pane, &editor_bounds) &&
                    fabs(editor_bounds.size.height - (bottom.y + bottom.height - top.y)) <= 1;
    bool ok = coordinates && top.y >= visible.y && bottom.y + bottom.height <= visible.y + visible.height &&
              fabs(centre - wanted) <= 2 && first_in_pane.y >= 0 &&
              last_in_pane.y <= gtk_widget_get_height(pane) &&
              unpadded &&
              gtk_widget_get_valign(editor) == GTK_ALIGN_CENTER &&
              gtk_text_view_get_top_margin(GTK_TEXT_VIEW(editor)) == 0 &&
              gtk_text_view_get_bottom_margin(GTK_TEXT_VIEW(editor)) == 0;
    if (!ok) g_print("Answer centre: %g; pane centre: %g; first=%g; last=%g; pane height=%d; "
                     "text=%d..%d; viewport=%d..%d; unpadded=%d\n", centre, wanted, first_in_pane.y, last_in_pane.y,
                     gtk_widget_get_height(pane), top.y, bottom.y + bottom.height, visible.y,
                     visible.y + visible.height, unpadded);
    return ok;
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

int main(int argc, char **argv)
{
    bool precision_only = argc == 3 && !strcmp(argv[2], "--precision-frames");
    if (argc != 2 && !precision_only) return 2;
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
    if (precision_only) {
        gtk_window_set_default_size(GTK_WINDOW(window), 1000, 600);
        settle();
        ok = check(precision_frames(display, calculator, window),
                   "Precision refreshes present stable register layouts from the first frame") && ok;
        goto done;
    }
    int height = gtk_widget_get_height(root);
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
    GtkWidget *header = gtk_grid_get_child_at(GTK_GRID(gtk_widget_get_parent(editor_scroll)), 0, 2);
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
