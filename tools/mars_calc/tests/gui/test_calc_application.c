/**
 * @file test_calc_application.c
 * @brief Run the real calculator GUI with read-only position observations for native pointer fixtures.
 *
 * The fixture links the application's ordinary GUI objects and starts its normal entry point. Public GTK
 * geometry is published as an X11 property, allowing another test process to click the rendered precision
 * controls without assuming font metrics, decoration margins or a particular GTK release. Hit testing verifies
 * that each observed target is the mapped button rather than an unfinished layout allocation. This observer
 * is linked only into the fixture executable; the distributed calculator contains no observation code.
 * Completed application activations are also published so remote-launch checks can wait for GTK to handle
 * activation before sending a close request to the existing window.
 */
#include <X11/Xatom.h>
#include <gdk/x11/gdkx.h>
#include <gtk/gtk.h>
#include <math.h>
#include <stdbool.h>
#include <string.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_application_internal.h"

static unsigned long completed_activations;

static void application_activated(GtkApplication *application, gpointer data)
{
    (void)application;
    (void)data;
    ++completed_activations;
}

static unsigned mapped_keys(GtkWidget *widget)
{
    unsigned count = gtk_widget_get_mapped(widget) &&
                     (gtk_widget_has_css_class(widget, "key") || gtk_widget_has_css_class(widget, "key-menu"));
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        count += mapped_keys(child);
    return count;
}

static void precision_positions(GtkWidget *widget, GtkWidget *window, double dx, double dy,
                                unsigned long positions[4], unsigned *found)
{
    if (GTK_IS_SCALE(widget) && gtk_widget_get_mapped(widget)) {
        GtkNative *native = gtk_widget_get_native(widget);
        GdkSurface *surface = native ? gtk_native_get_surface(native) : NULL;
        graphene_rect_t bounds;
        double nx, ny;
        if (GDK_IS_X11_SURFACE(surface) && gtk_widget_compute_bounds(widget, GTK_WIDGET(native), &bounds)) {
            gtk_native_get_surface_transform(native, &nx, &ny);
            unsigned long track[] = {(unsigned long)lround(bounds.origin.x + nx),
                                     (unsigned long)lround(bounds.origin.y + ny),
                                     (unsigned long)lround(bounds.size.width),
                                     (unsigned long)lround(bounds.size.height),
                                     gtk_widget_is_sensitive(widget)};
            G_GNUC_BEGIN_IGNORE_DEPRECATIONS
            Display *display = gdk_x11_display_get_xdisplay(gdk_surface_get_display(surface));
            Window xid = gdk_x11_surface_get_xid(surface);
            G_GNUC_END_IGNORE_DEPRECATIONS
            Atom property = XInternAtom(display, "_MARS_CALC_TEST_TRACK_BOUNDS", false);
            XChangeProperty(display, xid, property, XA_CARDINAL, 32, PropModeReplace,
                            (const unsigned char *)track, 5);
            XFlush(display);
        }
    }
    if (GTK_IS_BUTTON(widget) && gtk_widget_has_css_class(widget, "precision-step")) {
        const char *label = gtk_button_get_label(GTK_BUTTON(widget));
        unsigned index = label && !strcmp(label, "−") ? 0 : label && !strcmp(label, "+") ? 1 : 2;
        graphene_rect_t bounds;
        if (index < 2 && gtk_widget_compute_bounds(widget, window, &bounds) &&
            gtk_widget_get_mapped(widget) && bounds.size.width > 0 && bounds.size.height > 0) {
            GtkWidget *picked = gtk_widget_pick(window, bounds.origin.x + bounds.size.width / 2,
                                               bounds.origin.y + bounds.size.height / 2, GTK_PICK_INSENSITIVE);
            if (!picked || (picked != widget && !gtk_widget_is_ancestor(picked, widget)))
                return;
            positions[index * 2] = (unsigned long)lround(bounds.origin.x + bounds.size.width / 2 + dx);
            positions[index * 2 + 1] = (unsigned long)lround(bounds.origin.y + bounds.size.height / 2 + dy);
            *found |= 1u << index;
        }
    }
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        precision_positions(child, window, dx, dy, positions, found);
}

static gboolean publish_positions(gpointer unused)
{
    (void)unused;
    static Window previous_window;
    static unsigned long previous[4];
    GListModel *windows = gtk_window_get_toplevels();
    for (guint i = 0; i < g_list_model_get_n_items(windows); ++i) {
        GtkWindow *window = g_list_model_get_item(windows, i);
        const char *title = gtk_window_get_title(window);
        GdkSurface *surface = gtk_native_get_surface(GTK_NATIVE(window));
        if (title && !strcmp(title, "Mars Desktop Calculator") && GDK_IS_X11_SURFACE(surface) &&
            gtk_widget_get_mapped(GTK_WIDGET(window))) {
            double dx, dy;
            gtk_native_get_surface_transform(GTK_NATIVE(window), &dx, &dy);
            unsigned long positions[4] = {0};
            unsigned found = 0;
            precision_positions(GTK_WIDGET(window), GTK_WIDGET(window), dx, dy, positions, &found);
            /* This pointer fixture deliberately observes X11 windows, including on newer GTK releases. */
            G_GNUC_BEGIN_IGNORE_DEPRECATIONS
            Window xid = gdk_x11_surface_get_xid(surface);
            Display *display = gdk_x11_display_get_xdisplay(gdk_surface_get_display(surface));
            G_GNUC_END_IGNORE_DEPRECATIONS
            unsigned long keys = mapped_keys(GTK_WIDGET(window));
            GtkApplication *application = gtk_window_get_application(window);
            if (application && !g_object_get_data(G_OBJECT(application), "calc-test-activation-observer")) {
                g_signal_connect_after(application, "activate", G_CALLBACK(application_activated), NULL);
                g_object_set_data(G_OBJECT(application), "calc-test-activation-observer", GINT_TO_POINTER(1));
            }
            Atom activations = XInternAtom(display, "_MARS_CALC_TEST_COMPLETED_ACTIVATIONS", false);
            XChangeProperty(display, xid, activations, XA_CARDINAL, 32, PropModeReplace,
                            (const unsigned char *)&completed_activations, 1);
            Atom key_count = XInternAtom(display, "_MARS_CALC_TEST_VISIBLE_KEYS", false);
            XChangeProperty(display, xid, key_count, XA_CARDINAL, 32, PropModeReplace,
                            (const unsigned char *)&keys, 1);
            XFlush(display);
            if (found == 3 && (xid != previous_window || memcmp(previous, positions, sizeof(previous)))) {
                Atom property = XInternAtom(display, "_MARS_CALC_TEST_PRECISION_POSITIONS", false);
                XChangeProperty(display, xid, property, XA_CARDINAL, 32, PropModeReplace,
                                (const unsigned char *)positions, 4);
                XFlush(display);
                previous_window = xid;
                memcpy(previous, positions, sizeof(previous));
            }
        }
        g_object_unref(window);
    }
    return G_SOURCE_CONTINUE;
}

/* Observe the real application without reaching into its controller or invoking its button callbacks. */
int main(int argc, char **argv)
{
    guint source = g_timeout_add(30, publish_positions, NULL);
    int status = calc_gui_run(argc, argv, NULL);
    g_source_remove(source);
    return status;
}
