/**
 * @file calc_text_view.c
 * @brief Current-buffer measurement for genuinely centred calculator results.
 *
 * GtkTextView normally refreshes its cached content height during idle validation. A result that gains
 * or loses a component line must instead report its complete new height during the same layout pass.
 * This private subclass measures the current buffer with Pango for centred results, leaving CSS sizing and
 * vertical placement to GTK. Ordinary editable inputs retain the base class's vertical measurement and scrolling.
 */
#include <gtk/gtk.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_text_view_internal.h"

static GtkWidgetClass *calc_text_view_parent;

static void calc_text_view_changed(GtkTextBuffer *buffer, gpointer data)
{
    (void)buffer;
    gtk_widget_queue_resize(GTK_WIDGET(data));
}

static void calc_text_view_measure(GtkWidget *widget, GtkOrientation orientation, int for_size,
                                   int *minimum, int *natural, int *minimum_baseline, int *natural_baseline)
{
    /* Long values belong to the horizontal adjustment, not the display's minimum window width. */
    if (orientation == GTK_ORIENTATION_HORIZONTAL) {
        *minimum = *natural = 0;
        *minimum_baseline = *natural_baseline = -1;
        return;
    }
    if (gtk_widget_get_valign(widget) != GTK_ALIGN_CENTER) {
        calc_text_view_parent->measure(widget, orientation, for_size, minimum, natural,
                                      minimum_baseline, natural_baseline);
        return;
    }
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(widget));
    GtkTextIter start, end;
    gtk_text_buffer_get_bounds(buffer, &start, &end);
    char *text = gtk_text_buffer_get_text(buffer, &start, &end, false);
    PangoLayout *layout = gtk_widget_create_pango_layout(widget, text);
    int height;
    pango_layout_get_pixel_size(layout, NULL, &height);
    *minimum = *natural = MAX(1, height);
    *minimum_baseline = *natural_baseline = -1;
    g_object_unref(layout);
    g_free(text);
}

static void calc_text_view_class_init(gpointer klass, gpointer data)
{
    (void)data;
    calc_text_view_parent = g_type_class_peek_parent(klass);
    GTK_WIDGET_CLASS(klass)->measure = calc_text_view_measure;
}

/* Create the display-owned editor with native content measurement and alignment. */
GtkWidget *calc_text_view_new(void)
{
    static gsize type;
    if (g_once_init_enter(&type)) {
        GType registered = g_type_register_static_simple(GTK_TYPE_TEXT_VIEW, "MarsCalcTextView",
            sizeof(GtkTextViewClass), calc_text_view_class_init, sizeof(GtkTextView), NULL, 0);
        g_once_init_leave(&type, registered);
    }
    GtkWidget *view = g_object_new((GType)type, NULL);
    g_signal_connect_object(gtk_text_view_get_buffer(GTK_TEXT_VIEW(view)), "changed",
                            G_CALLBACK(calc_text_view_changed), view, 0);
    return view;
}
