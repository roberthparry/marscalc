/**
 * @file test_calc_gtk_baseline.c
 * @brief Isolate system GTK text-rendering and shutdown allocations without linking MARS.
 *
 * The desktop memory target runs this minimal native window under the same sanitiser and virtual-display
 * settings as Marscalc. Dependency leak reports remain failures and are never suppressed or subtracted
 * from the application report. It owns no preferences, database, desktop launcher or numerical state.
 */
#include <gtk/gtk.h>

static gboolean close_window(gpointer data)
{
    gtk_window_destroy(GTK_WINDOW(data));
    return G_SOURCE_REMOVE;
}

/* Render representative calculator glyphs, destroy the sole window and drain already queued callbacks. */
int main(void)
{
    /* Match the standalone calculator's two-dimensional rendering policy without linking its implementation. */
    g_setenv("GSK_RENDERER", "cairo", true);
    g_setenv("GDK_DISABLE", "gl,vulkan", true);
    gtk_init();
    GtkWidget *window = gtk_window_new();
    g_object_ref(window);
    gtk_window_set_child(GTK_WINDOW(window), gtk_label_new("0123456789 π ± ° ′ ″ sin⁻¹"));
    gtk_window_present(GTK_WINDOW(window));
    g_timeout_add(100, close_window, window);
    while (gtk_widget_get_visible(window))
        g_main_context_iteration(NULL, true);
    g_object_unref(window);
    while (g_main_context_pending(NULL))
        g_main_context_iteration(NULL, false);
    gdk_display_close(gdk_display_get_default());
    pango_cairo_font_map_set_default(NULL);
    return 0;
}
