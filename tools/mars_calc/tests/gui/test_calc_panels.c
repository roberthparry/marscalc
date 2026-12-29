/**
 * @file test_calc_panels.c
 * @brief Exercise the application's compact function panel above a mobile keyboard.
 *
 * Runs the ordinary calculator against disposable preferences. Public GTK inspection checks the actual search,
 * Apply button, native surface height, unchanged calculator geometry and restored search after keyboard dismissal.
 * The optional wire fixture lets an isolated Broadway client supply real key events instead of setting search text.
 * No user calculation, desktop configuration or test database is read or changed.
 */
#include <gtk/gtk.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_application_internal.h"

static GtkWindow *window;
static GtkWidget *menu, *search;
static unsigned phase, attempts;
static int original_width, original_height;
static bool failed, wire;

static GtkWidget *find_widget(GtkWidget *widget, GType type, const char *caption)
{
    if (g_type_is_a(G_OBJECT_TYPE(widget), type)) {
        const char *label = GTK_IS_MENU_BUTTON(widget) ? gtk_menu_button_get_label(GTK_MENU_BUTTON(widget)) :
                            GTK_IS_BUTTON(widget) ? gtk_button_get_label(GTK_BUTTON(widget)) : NULL;
        if (!caption || !g_strcmp0(label, caption)) return widget;
    }
    /* Inspection is confined to this disposable calculator's bounded widget hierarchy. */
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = find_widget(child, type, caption);
        if (found) return found;
    }
    return NULL;
}

static bool contained(GtkWidget *widget, GtkPopover *popover, unsigned height)
{
    graphene_rect_t bounds;
    GdkSurface *surface = gtk_native_get_surface(GTK_NATIVE(popover));
    int width = surface ? gdk_surface_get_width(surface) : 0;
    return widget && gtk_widget_get_mapped(widget) &&
           gtk_widget_compute_bounds(widget, GTK_WIDGET(popover), &bounds) &&
           bounds.origin.x >= -0.5 && bounds.origin.x + bounds.size.width <= width + 0.5 && bounds.origin.y >= -0.5 &&
           bounds.origin.y + bounds.size.height <= height + 0.5;
}

static void check(bool passed, const char *description)
{
    printf("%s: %s\n", passed ? "PASS" : "FAIL", description);
    failed = !passed || failed;
}

static gboolean inspect(gpointer data)
{
    (void)data;
    GtkApplication *application = GTK_APPLICATION(g_application_get_default());
    if (++attempts > 30) {
        check(false, "Mobile panel fixture completed within its bounded wait");
        if (window) gtk_window_close(window);
        else if (application) g_application_quit(G_APPLICATION(application));
        return G_SOURCE_REMOVE;
    }
    if (!application) return G_SOURCE_CONTINUE;
    if (!phase) {
        window = gtk_application_get_active_window(application);
        if (!window) return G_SOURCE_CONTINUE;
        menu = find_widget(GTK_WIDGET(window), GTK_TYPE_MENU_BUTTON, "ƒ(x)");
        if (!menu) return G_SOURCE_CONTINUE;
        GVariant *size = g_variant_ref_sink(g_variant_new("(uu)", 800u, 360u));
        g_action_group_activate_action(G_ACTION_GROUP(application), "phone-size", size);
        g_variant_unref(size);
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    if (phase == 1) {
        original_width = gtk_widget_get_width(GTK_WIDGET(window));
        original_height = gtk_widget_get_height(GTK_WIDGET(window));
        GVariant *size = g_variant_ref_sink(g_variant_new("(uu)", 800u, 140u));
        g_action_group_activate_action(G_ACTION_GROUP(application), "phone-panels-size", size);
        g_variant_unref(size);
        gtk_menu_button_popup(GTK_MENU_BUTTON(menu));
        search = find_widget(GTK_WIDGET(gtk_menu_button_get_popover(GTK_MENU_BUTTON(menu))), GTK_TYPE_SEARCH_ENTRY, NULL);
        if (!search) {
            check(false, "The actual native function panel contains its search entry");
            gtk_window_close(window);
            return G_SOURCE_REMOVE;
        }
        if (!wire) gtk_editable_set_text(GTK_EDITABLE(search), "zetainv");
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    if (phase == 2 || phase == 3) {
        if (wire && g_strcmp0(gtk_editable_get_text(GTK_EDITABLE(search)), "zetainv")) return G_SOURCE_CONTINUE;
        GtkPopover *popover = gtk_menu_button_get_popover(GTK_MENU_BUTTON(menu));
        GdkSurface *surface = gtk_native_get_surface(GTK_NATIVE(popover));
        unsigned height = surface ? (unsigned)gdk_surface_get_height(surface) : 0;
        unsigned available = phase == 2 ? 140 : 96;
        GtkWidget *apply = find_widget(GTK_WIDGET(popover), GTK_TYPE_BUTTON, "Use function");
        printf("Compact native function panel: %u pixels high; visible space %u\n", height, available);
        check(height > 0 && height <= available, "The native function panel fits above the landscape keyboard");
        check(contained(search, popover, height) && contained(apply, popover, height),
              "Search and Apply stay inside the compact visible panel");
        check(gtk_widget_get_width(GTK_WIDGET(window)) == original_width &&
              gtk_widget_get_height(GTK_WIDGET(window)) == original_height,
              "Opening the keyboard does not resize the calculator or change its orientation");
        check(!g_strcmp0(gtk_editable_get_text(GTK_EDITABLE(search)), "zetainv"),
              "The compact search receives and retains its query");
        GVariant *size = g_variant_ref_sink(g_variant_new("(uu)", 800u, phase == 2 ? 96u : 360u));
        g_action_group_activate_action(G_ACTION_GROUP(application), "phone-panels-size", size);
        g_variant_unref(size);
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    check(!g_strcmp0(gtk_editable_get_text(GTK_EDITABLE(search)), "zetainv"),
          "Dismissing the keyboard restores panel space without clearing the search");
    gtk_menu_button_popdown(GTK_MENU_BUTTON(menu));
    gtk_window_close(window);
    return G_SOURCE_REMOVE;
}

/* Use the real application entry point; the caller supplies an isolated display and preference directory. */
int main(int argc, char **argv)
{
    wire = argc == 2 && !strcmp(argv[1], "--wire");
    if (argc != 1 && !wire) return 2;
    g_setenv("MARS_CALCULATOR_LAYOUT", "phone", true);
    g_setenv("MARS_CALCULATOR_PHONE_ID", "org.mars.marscalc.PanelFixture", true);
    guint source = g_timeout_add(250, inspect, NULL);
    int status = calc_gui_run(1, argv, NULL);
    if (g_main_context_find_source_by_id(NULL, source)) g_source_remove(source);
    return status || failed || phase < 4;
}
