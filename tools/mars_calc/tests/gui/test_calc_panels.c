/**
 * @file test_calc_panels.c
 * @brief Exercise the mobile function screen, palette bridge and keyboard-sized native layouts.
 *
 * Uses disposable preferences and public GTK inspection to check a dedicated function page, pinned controls,
 * retained queries, real wheel scrolling, theme changes and unchanged calculator geometry. Optional wire mode waits for a browser
 * client to type through GTK's existing input protocol. No user calculation or desktop configuration is accessed.
 */
#include <dlfcn.h>
#include <gdk/x11/gdkx.h>
#include <gtk/gtk.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_application_internal.h"

static GtkWindow *window;
static GtkWidget *menu, *search;
static unsigned phase, scenario, attempts, capture_attempts;
static int original_width, original_height;
static bool failed, wire;
static void *pointer_runtime, *x11_runtime;
static Bool (*move_pointer)(Display *, int, int, int, unsigned long);
static Bool (*wheel_button)(Display *, unsigned int, Bool, unsigned long);
static Bool (*translate_pointer)(Display *, Window, Window, int, int, int *, int *, Window *);
static int (*flush_pointer)(Display *);
static unsigned scroll_phase, scroll_attempts;
static double previous_scroll;

static const struct {
    unsigned width, height, available, list_minimum;
    const char *name;
} layouts[] = {
    {800, 360, 140, 32, "landscape"},
    {800, 360, 96, 32, "landscape-short"},
    {369, 722, 350, 160, "portrait"},
    {369, 722, 294, 120, "portrait-short"},
    {369, 722, 514, 350, "portrait-keyboard"},
    {369, 722, 722, 500, "portrait-full"}
};

static GtkWidget *find_widget(GtkWidget *widget, GType type, const char *caption)
{
    if (g_type_is_a(G_OBJECT_TYPE(widget), type)) {
        const char *label = GTK_IS_MENU_BUTTON(widget) ? gtk_menu_button_get_label(GTK_MENU_BUTTON(widget)) :
                            GTK_IS_BUTTON(widget) ? gtk_button_get_label(GTK_BUTTON(widget)) : NULL;
        if (!caption || !g_strcmp0(label, caption)) return widget;
    }
    /* Inspection stays within this disposable calculator's bounded widget hierarchy. */
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = find_widget(child, type, caption);
        if (found) return found;
    }
    return NULL;
}

static GtkWidget *function_screen(void)
{
    GtkWidget *screens = gtk_window_get_child(window);
    return GTK_IS_STACK(screens) ? gtk_stack_get_child_by_name(GTK_STACK(screens), "functions") : NULL;
}

static GtkListBoxRow *function_row(GtkWidget *list, const char *signature)
{
    /* Inspect only this fixture's bounded list through the public GTK row and label APIs. */
    for (GtkWidget *row = gtk_widget_get_first_child(list); row; row = gtk_widget_get_next_sibling(row)) {
        GtkWidget *label = find_widget(row, GTK_TYPE_LABEL, NULL);
        if (label && !strcmp(gtk_label_get_text(GTK_LABEL(label)), signature)) return GTK_LIST_BOX_ROW(row);
    }
    return NULL;
}

static bool contained(GtkWidget *widget, GtkWidget *panel, unsigned height)
{
    graphene_rect_t bounds;
    return widget && gtk_widget_get_mapped(widget) && gtk_widget_compute_bounds(widget, panel, &bounds) &&
           bounds.origin.x >= -0.5 && bounds.origin.x + bounds.size.width <= gtk_widget_get_width(panel) + 0.5 &&
           bounds.origin.y >= -0.5 && bounds.origin.y + bounds.size.height <= height + 0.5;
}

static void check(bool passed, const char *description)
{
    printf("%s: %s\n", passed ? "PASS" : "FAIL", description);
    failed = !passed || failed;
}

static bool native_scroll(GtkWidget *scroll, bool down)
{
    GdkDisplay *native_display = gtk_widget_get_display(GTK_WIDGET(window));
    graphene_rect_t bounds;
    if (!GDK_IS_X11_DISPLAY(native_display) ||
        !gtk_widget_compute_bounds(scroll, GTK_WIDGET(window), &bounds)) return false;
    G_GNUC_BEGIN_IGNORE_DEPRECATIONS
    Display *display = gdk_x11_display_get_xdisplay(native_display);
    Window surface = gdk_x11_surface_get_xid(gtk_native_get_surface(GTK_NATIVE(window)));
    G_GNUC_END_IGNORE_DEPRECATIONS
    int x, y;
    Window child;
    if (!translate_pointer(display, surface, DefaultRootWindow(display), 0, 0, &x, &y, &child)) return false;
    bool ok = move_pointer(display, DefaultScreen(display), x + (int)bounds.origin.x + 20,
                            y + (int)bounds.origin.y + 20, 0);
    for (unsigned i = 0; i < 3; ++i)
        ok = wheel_button(display, down ? 5 : 4, true, 0) &&
             wheel_button(display, down ? 5 : 4, false, 0) && ok;
    flush_pointer(display);
    return ok;
}

static bool inspect_scrolling(GtkWidget *panel)
{
    GtkWidget *list = find_widget(panel, GTK_TYPE_LIST_BOX, NULL);
    GtkWidget *scroll = gtk_widget_get_ancestor(list, GTK_TYPE_SCROLLED_WINDOW);
    GtkAdjustment *adjustment = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(scroll));
    GtkWidget *apply = find_widget(panel, GTK_TYPE_BUTTON, "Use function");
    double value = gtk_adjustment_get_value(adjustment);
    if (!scroll_phase) {
        check(gtk_adjustment_get_upper(adjustment) > gtk_adjustment_get_page_size(adjustment),
              "The complete function catalogue exceeds the viewport and supports scrolling");
        check(native_scroll(scroll, true), "Native pointer motion and downward wheel input reach the function list");
        ++scroll_phase;
        return false;
    }
    if (scroll_phase == 1) {
        if (value <= 0 && ++scroll_attempts < 8) return false;
        check(value > 0, "Real GTK wheel input moves the function list down");
        check(!gtk_widget_get_mapped(apply), "Scrolling the catalogue does not stage a function choice");
        previous_scroll = value;
        check(native_scroll(scroll, false), "Reverse wheel input reaches the same function list");
        scroll_attempts = 0;
        ++scroll_phase;
        return false;
    }
    if (value >= previous_scroll && ++scroll_attempts < 8) return false;
    check(value < previous_scroll, "Real GTK wheel input moves the function list back up");
    ++scroll_phase;
    return true;
}

static bool capture(GtkWidget *widget, const char *suffix)
{
    const char *base = g_getenv("MARS_CALC_PANEL_CAPTURE");
    if (!base || *base != '/') return true;
    GdkPaintable *paintable = gtk_widget_paintable_new(widget);
    GtkSnapshot *snapshot = gtk_snapshot_new();
    gdk_paintable_snapshot(paintable, snapshot, gtk_widget_get_width(widget), gtk_widget_get_height(widget));
    GskRenderNode *node = gtk_snapshot_free_to_node(snapshot);
    GskRenderer *renderer = gtk_native_get_renderer(gtk_widget_get_native(widget));
    GdkTexture *texture = node && renderer ? gsk_renderer_render_texture(renderer, node, NULL) : NULL;
    char *path = g_strdup_printf("%s.%s.png", base, suffix);
    bool ok = texture && gdk_texture_save_to_png(texture, path);
    g_free(path);
    g_clear_object(&texture);
    if (node) gsk_render_node_unref(node);
    g_object_unref(paintable);
    return ok;
}

static GtkWidget *skin_selector(GtkWidget *widget)
{
    if (GTK_IS_DROP_DOWN(widget) && g_list_model_get_n_items(gtk_drop_down_get_model(GTK_DROP_DOWN(widget))) > 2)
        return widget;
    /* Skin is the only calculator settings selector with more than two options. */
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = skin_selector(child);
        if (found) return found;
    }
    return NULL;
}

static void theme_changes(GtkApplication *application)
{
    GtkWidget *skin = skin_selector(GTK_WIDGET(window));
    check(skin != NULL, "The disposable calculator exposes its normal skin selector");
    if (!skin) return;
    unsigned saved = gtk_drop_down_get_selected(GTK_DROP_DOWN(skin));
    unsigned count = g_list_model_get_n_items(gtk_drop_down_get_model(GTK_DROP_DOWN(skin)));
    char *previous = NULL;
    bool ok = true, different = false;
    for (unsigned i = 0; i < count; ++i) {
        gtk_drop_down_set_selected(GTK_DROP_DOWN(skin), i);
        g_action_group_activate_action(G_ACTION_GROUP(application), "phone-theme", g_variant_new_boolean(false));
        GVariant *state = g_action_group_get_action_state(G_ACTION_GROUP(application), "phone-theme");
        const char *css = state && g_variant_is_of_type(state, G_VARIANT_TYPE_STRING) ?
                          g_variant_get_string(state, NULL) : NULL;
        ok = css && g_str_has_prefix(css, ":root{") && strstr(css, "--calc-paper:") &&
             strstr(css, "--calc-panel:") && strstr(css, "--calc-ink:") && strstr(css, "--calc-accent:") && ok;
        if (previous && css && strcmp(previous, css)) different = true;
        g_free(previous);
        previous = g_strdup(css);
        if (state) g_variant_unref(state);
    }
    gtk_drop_down_set_selected(GTK_DROP_DOWN(skin), saved);
    g_free(previous);
    check(ok && different, "Every selected skin supplies its own native colours to the served controls");
}

static gboolean inspect(gpointer data)
{
    (void)data;
    GtkApplication *application = GTK_APPLICATION(g_application_get_default());
    if (++attempts > 80) {
        check(false, "Function screen fixture completed within its bounded wait");
        if (window) gtk_window_close(window);
        else if (application) g_application_quit(G_APPLICATION(application));
        return G_SOURCE_REMOVE;
    }
    if (!application) return G_SOURCE_CONTINUE;
    if (!window) {
        GtkWindow *candidate = gtk_application_get_active_window(application);
        if (!candidate || !gtk_widget_get_mapped(GTK_WIDGET(candidate))) return G_SOURCE_CONTINUE;
        menu = find_widget(GTK_WIDGET(candidate), GTK_TYPE_BUTTON, "ƒ(x)");
        if (!menu) return G_SOURCE_CONTINUE;
        window = candidate;
        theme_changes(application);
    }
    GActionGroup *actions = G_ACTION_GROUP(application);
    if (phase == 0) {
        g_action_group_activate_action(actions, "phone-size",
            g_variant_new("(uu)", layouts[scenario].width, layouts[scenario].height));
        original_width = original_height = 0;
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    if (phase == 1) {
        int width = gtk_widget_get_width(GTK_WIDGET(window)), height = gtk_widget_get_height(GTK_WIDGET(window));
        if (width != (int)layouts[scenario].width || height != (int)layouts[scenario].height) {
            /* Startup can finish applying saved geometry after the first request, as it can for the viewer. */
            g_action_group_activate_action(actions, "phone-size",
                g_variant_new("(uu)", layouts[scenario].width, layouts[scenario].height));
            return G_SOURCE_CONTINUE;
        }
        if (width != original_width || height != original_height) {
            original_width = width;
            original_height = height;
            return G_SOURCE_CONTINUE;
        }
        g_action_group_activate_action(actions, "phone-panels-size",
            g_variant_new("(uu)", layouts[scenario].width, layouts[scenario].available));
        g_signal_emit_by_name(menu, "clicked");
        GtkWidget *apply = find_widget(function_screen(), GTK_TYPE_BUTTON, "Use function");
        check(apply && !gtk_widget_get_visible(apply), "Every phone opening starts with Use function itself hidden");
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    GtkWidget *panel = function_screen();
    if (!panel || !gtk_widget_get_mapped(panel)) return G_SOURCE_CONTINUE;
    search = find_widget(panel, GTK_TYPE_SEARCH_ENTRY, NULL);
    if (!search) { check(false, "The function screen contains Search"); gtk_window_close(window); return G_SOURCE_REMOVE; }
    if (phase == 2) {
        if (!scenario && !wire && scroll_phase < 3 && !inspect_scrolling(panel)) return G_SOURCE_CONTINUE;
        if (!scenario && !wire) gtk_editable_set_text(GTK_EDITABLE(search), "zetainv");
        GtkWidget *list = find_widget(panel, GTK_TYPE_LIST_BOX, NULL);
        gtk_list_box_unselect_all(GTK_LIST_BOX(list));
        capture_attempts = 0;
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    if (wire && g_strcmp0(gtk_editable_get_text(GTK_EDITABLE(search)), "zetainv")) return G_SOURCE_CONTINUE;
    GtkWidget *content = gtk_widget_get_first_child(panel);
    graphene_rect_t content_bounds;
    bool content_measured = gtk_widget_compute_bounds(content, panel, &content_bounds);
    unsigned height = content_measured ? (unsigned)content_bounds.size.height : 0;
    unsigned width = (unsigned)gtk_widget_get_width(panel);
    GtkWidget *apply = find_widget(panel, GTK_TYPE_BUTTON, "Use function");
    GtkWidget *back = find_widget(panel, GTK_TYPE_BUTTON, "‹ Calculator");
    GtkWidget *list = find_widget(panel, GTK_TYPE_LIST_BOX, NULL);
    GtkWidget *scroll = list ? gtk_widget_get_ancestor(list, GTK_TYPE_SCROLLED_WINDOW) : NULL;
    if (phase == 3) {
        check(apply && !gtk_widget_get_visible(apply) &&
              !gtk_widget_get_visible(gtk_widget_get_parent(apply)) && !gtk_widget_get_mapped(apply),
              "Use function is absent before an explicit choice");
        GtkListBoxRow *row = function_row(list, "zetainv(y)");
        check(row != NULL, "The filtered function can be chosen through its normal native row");
        if (!row) { gtk_window_close(window); return G_SOURCE_REMOVE; }
        gtk_list_box_select_row(GTK_LIST_BOX(list), row);
        check(!gtk_widget_get_mapped(apply), "A press that may become a scroll does not expose Use function");
        g_signal_emit_by_name(list, "row-activated", row);
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    bool captured = capture(GTK_WIDGET(window), layouts[scenario].name);
    if (!captured && ++capture_attempts <= 8) return G_SOURCE_CONTINUE;
    printf("Function screen %s: %ux%u, list=%d\n", layouts[scenario].name, width, height,
           scroll ? gtk_widget_get_height(scroll) : 0);
    printf("Calculator: %dx%d before, %dx%d with selector\n", original_width, original_height,
           gtk_widget_get_width(GTK_WIDGET(window)), gtk_widget_get_height(GTK_WIDGET(window)));
    check(content_measured && content_bounds.origin.y == 0 && width == layouts[scenario].width &&
          height == layouts[scenario].available,
          "The selector occupies its own complete portrait or landscape screen");
    GtkStack *screens = GTK_STACK(gtk_window_get_child(window));
    GtkWidget *calculator = gtk_stack_get_child_by_name(screens, "calculator");
    check(gtk_stack_get_visible_child(screens) == panel && !gtk_widget_get_mapped(calculator) &&
          !gtk_widget_get_mapped(menu) && gtk_widget_get_native(panel) == GTK_NATIVE(window) &&
          g_list_length(gtk_application_get_windows(application)) == 1,
          "Functions replaces the calculator page without creating an overlay or another window");
    check(contained(search, panel, height) && contained(apply, panel, height) && contained(back, panel, height) &&
          contained(scroll, panel, height) && gtk_widget_get_height(scroll) >= (int)layouts[scenario].list_minimum,
          "Search, Back and Use function remain visible around the scrolling results");
    graphene_rect_t apply_bounds;
    bool apply_measured = gtk_widget_compute_bounds(apply, panel, &apply_bounds);
    check(apply_measured && apply_bounds.origin.y + apply_bounds.size.height <= height - 8 &&
          apply_bounds.size.height >= (layouts[scenario].width < 600 ? 44 : 32),
          "The selected action has a complete touch target and a clear gap above the keyboard");
    check(gtk_widget_get_width(GTK_WIDGET(window)) == original_width &&
          gtk_widget_get_height(GTK_WIDGET(window)) == original_height,
          "The function screen and keyboard do not resize the calculator");
    check(!g_strcmp0(gtk_editable_get_text(GTK_EDITABLE(search)), "zetainv"),
          "Reopening and resizing the function screen retain the search query");
    g_action_group_activate_action(actions, "phone-copy", g_variant_new_boolean(true));
    GVariant *state = g_action_group_get_action_state(actions, "phone-copy");
    GVariant *areas = g_variant_get_child_value(state, 1), *text = g_variant_get_child_value(state, 2);
    int copy_width, copy_height;
    g_variant_get_child(areas, 0, "(iiii)", NULL, NULL, &copy_width, &copy_height);
    check(!copy_width && !copy_height && !*g_variant_get_string(text, NULL),
          "The hidden answer cannot intercept function-page taps or provide stale Copy targets");
    g_variant_unref(text);
    g_variant_unref(areas);
    g_variant_unref(state);
    check(captured, "The actual function screen can be captured");
    if (back) g_signal_emit_by_name(back, "clicked");
    g_signal_emit_by_name(menu, "clicked");
    check(!gtk_widget_get_visible(apply) && !gtk_widget_get_visible(gtk_widget_get_parent(apply)) &&
          !gtk_list_box_get_selected_row(GTK_LIST_BOX(list)) &&
          !strcmp(gtk_editable_get_text(GTK_EDITABLE(search)), "zetainv"),
          "Reopening after a selected function clears confirmation while retaining the search");
    gtk_widget_grab_focus(search);
    check(!gtk_widget_get_visible(apply), "Focusing search cannot expose Use function");
    GtkListBoxRow *row = function_row(list, "zetainv(y)");
    g_signal_emit_by_name(list, "row-activated", row);
    check(!gtk_widget_get_visible(apply), "An activation without a selected row cannot expose Use function");
    gtk_list_box_select_row(GTK_LIST_BOX(list), row);
    g_signal_emit_by_name(list, "row-activated", row);
    check(gtk_widget_get_visible(apply) && gtk_widget_get_sensitive(apply),
          "A fresh explicit selection exposes the usable confirmation button");
    gtk_editable_set_text(GTK_EDITABLE(search), "no_matching_function_for_fixture");
    g_signal_emit_by_name(search, "search-changed");
    check(!gtk_widget_get_visible(apply) && !gtk_widget_get_mapped(apply),
          "Changing the search hides the old function action");
    gtk_editable_set_text(GTK_EDITABLE(search), "zetainv");
    g_signal_emit_by_name(search, "search-changed");
    if (back) g_signal_emit_by_name(back, "clicked");
    check(gtk_stack_get_visible_child(screens) == calculator && !gtk_widget_get_mapped(panel) &&
          gtk_widget_get_mapped(menu), "Back restores the calculator without clearing the query");
    if (wire || ++scenario == G_N_ELEMENTS(layouts)) {
        gtk_window_close(window);
        return G_SOURCE_REMOVE;
    }
    phase = 0;
    return G_SOURCE_CONTINUE;
}

/* Drive native controls against an explicitly isolated profile, without desktop interaction. */
int main(int argc, char **argv)
{
    wire = argc == 2 && !strcmp(argv[1], "--wire");
    const char *configuration = g_getenv("MARS_CALCULATOR_CONFIG");
    if ((argc != 1 && !wire) || !configuration || !g_path_is_absolute(configuration)) return 2;
    if (!wire) {
        pointer_runtime = dlopen("libXtst.so.6", RTLD_NOW | RTLD_LOCAL);
        x11_runtime = dlopen("libX11.so.6", RTLD_NOW | RTLD_LOCAL);
        if (!pointer_runtime || !x11_runtime) return 2;
        move_pointer = dlsym(pointer_runtime, "XTestFakeMotionEvent");
        wheel_button = dlsym(pointer_runtime, "XTestFakeButtonEvent");
        translate_pointer = dlsym(x11_runtime, "XTranslateCoordinates");
        flush_pointer = dlsym(x11_runtime, "XFlush");
        if (!move_pointer || !wheel_button || !translate_pointer || !flush_pointer) return 2;
    }
    g_setenv("MARS_CALCULATOR_LAYOUT", "phone", true);
    g_setenv("MARS_CALCULATOR_PHONE_ID", "org.mars.marscalc.PanelFixture", true);
    guint source = g_timeout_add(250, inspect, NULL);
    int status = calc_gui_run(1, argv, NULL);
    if (g_main_context_find_source_by_id(NULL, source)) g_source_remove(source);
    if (pointer_runtime) dlclose(pointer_runtime);
    if (x11_runtime) dlclose(x11_runtime);
    return status || failed || (!wire && scenario < G_N_ELEMENTS(layouts));
}
