/**
 * @file calc_text_view.c
 * @brief Current-buffer measurement for genuinely centred calculator results.
 *
 * GtkTextView normally refreshes its cached content height during idle validation. A result that gains
 * or loses a component line must instead report its complete new height during the same layout pass.
 * This private subclass measures GtkTextView's current rendered lines for centred results, including its
 * fallback fonts and text tags. A separate Pango layout can have different glyph metrics and clip fractions.
 * Fraction glyphs use the normal proportional sans-serif face: monospace fonts squeeze a complete vulgar
 * fraction into one digit's width, making its numerator look clipped. Other text retains the display's font.
 * Only newly inserted text is inspected; ordinary edits never rescan the entire buffer for typography.
 * CSS sizing and vertical placement stay with GTK. Editable inputs retain ordinary measurement and scrolling.
 */
#include <stdbool.h>
#include <gtk/gtk.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_text_view_internal.h"

static GtkWidgetClass *calc_text_view_parent;

static bool calc_text_view_fraction(gunichar c)
{
    return (c >= 0xbc && c <= 0xbe) || (c >= 0x2150 && c <= 0x215e) || c == 0x2044 ||
           c == 0xb9 || c == 0xb2 || c == 0xb3 || c == 0x2070 ||
           (c >= 0x2074 && c <= 0x2079) || (c >= 0x2080 && c <= 0x2089);
}

static void calc_text_view_inserted(GtkTextBuffer *buffer, GtkTextIter *end, char *text, int length, gpointer data)
{
    GtkTextTag *tag = g_object_get_data(G_OBJECT(data), "calc-fraction-font");
    GtkTextIter at = *end;
    gtk_text_iter_backward_chars(&at, (int)g_utf8_strlen(text, length));
    /* Clear inherited typography on ordinary newly typed digits, operators and constant names. */
    gtk_text_buffer_remove_tag(buffer, tag, &at, end);
    while (gtk_text_iter_compare(&at, end) < 0) {
        bool fraction = calc_text_view_fraction(gtk_text_iter_get_char(&at));
        GtkTextIter start = at;
        do {
            gtk_text_iter_forward_char(&at);
        } while (gtk_text_iter_compare(&at, end) < 0 &&
                 calc_text_view_fraction(gtk_text_iter_get_char(&at)) == fraction);
        if (fraction) gtk_text_buffer_apply_tag(buffer, tag, &start, &at);
    }
    gtk_widget_queue_resize(GTK_WIDGET(data));
}

/* Measure candidate answer lines with the same fraction face used by the editable display. */
PangoLayout *calc_text_view_layout(GtkWidget *view, const char *text)
{
    PangoLayout *layout = gtk_widget_create_pango_layout(view, text);
    PangoAttrList *attributes = pango_attr_list_new();
    const char *at = text;
    while (*at) {
        bool fraction = calc_text_view_fraction(g_utf8_get_char(at));
        const char *start = at;
        do {
            at = g_utf8_next_char(at);
        } while (*at && calc_text_view_fraction(g_utf8_get_char(at)) == fraction);
        if (fraction) {
            PangoAttribute *family = pango_attr_family_new("sans-serif");
            family->start_index = (unsigned)(start - text);
            family->end_index = (unsigned)(at - text);
            pango_attr_list_insert(attributes, family);
        }
    }
    pango_layout_set_attributes(layout, attributes);
    pango_attr_list_unref(attributes);
    return layout;
}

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
    GdkRectangle first, last;
    gtk_text_view_get_iter_location(GTK_TEXT_VIEW(widget), &start, &first);
    gtk_text_view_get_iter_location(GTK_TEXT_VIEW(widget), &end, &last);
    int height = MAX(first.y + first.height, last.y + last.height);
    GtkTextIter at = end;
    gtk_text_iter_set_line_offset(&at, 0);
    /* A fraction between ordinary digits can exceed both endpoint glyphs. Inspect font runs on the
     * last line, not every digit or GtkTextView's line-height cache, which can still describe the old text. */
    do {
        GdkRectangle glyph;
        gtk_text_view_get_iter_location(GTK_TEXT_VIEW(widget), &at, &glyph);
        height = MAX(height, glyph.y + glyph.height);
    } while (gtk_text_iter_forward_to_tag_toggle(&at, NULL) && gtk_text_iter_compare(&at, &end) <= 0);
    *minimum = *natural = MAX(1, height);
    *minimum_baseline = *natural_baseline = -1;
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
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(view));
    GtkTextTag *fraction = gtk_text_buffer_create_tag(buffer, "calc-fraction-font", "family", "sans-serif", NULL);
    g_object_set_data(G_OBJECT(view), "calc-fraction-font", fraction);
    g_signal_connect_object(buffer, "insert-text", G_CALLBACK(calc_text_view_inserted), view, G_CONNECT_AFTER);
    g_signal_connect_object(buffer, "changed",
                            G_CALLBACK(calc_text_view_changed), view, 0);
    return view;
}
