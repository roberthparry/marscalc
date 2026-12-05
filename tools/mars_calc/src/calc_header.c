/**
 * @file calc_header.c
 * @brief Common GTK constructors for the calculator's title-bar controls and faithful Help illustrations.
 *
 * Mode and angle indicators share a compact text style; precision steps add a small border. Icon menus
 * use the same native button and outline wherever they are illustrated. The Help question mark has fixed
 * vector geometry so desktop icon themes cannot replace it with another symbol. Colours follow the palette.
 */
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"

/* Construct the same small native indicator for the title bar and the illustrated guide. */
GtkWidget *calc_header_indicator_new(const char *caption, bool precision_step)
{
    GtkWidget *button = gtk_button_new_with_label(caption ? caption : "");
    gtk_widget_add_css_class(button, "titlebar-control");
    gtk_widget_add_css_class(button, "setting-indicator");
    if (precision_step) gtk_widget_add_css_class(button, "precision-step");
    gtk_widget_set_focus_on_click(button, false);
    gtk_widget_set_cursor_from_name(button, "pointer");
    return button;
}

/* Keep the icon-menu widget and style identical in the application and its Help illustrations. */
GtkWidget *calc_header_menu_new(const char *icon_name, const char *description)
{
    GtkWidget *button = gtk_menu_button_new();
    gtk_widget_add_css_class(button, "titlebar-menu");
    gtk_menu_button_set_icon_name(GTK_MENU_BUTTON(button), icon_name);
    gtk_widget_set_tooltip_text(button, description);
    return button;
}

static void calc_header_help_draw(GtkDrawingArea *area, cairo_t *cr, int width, int height, gpointer data)
{
    (void)data;
    GdkRGBA colour;
    gtk_widget_get_color(GTK_WIDGET(area), &colour);
    gdk_cairo_set_source_rgba(cr, &colour);
    cairo_scale(cr, width / 16.0, height / 16.0);
    cairo_set_line_width(cr, 1.1);
    cairo_arc(cr, 8, 8, 7, 0, 2 * G_PI);
    cairo_stroke(cr);
    cairo_set_line_cap(cr, CAIRO_LINE_CAP_ROUND);
    cairo_set_line_width(cr, 1.5);
    cairo_move_to(cr, 5.8, 5.6);
    cairo_curve_to(cr, 5.8, 2.9, 10.4, 2.9, 10.4, 5.6);
    cairo_curve_to(cr, 10.4, 7.2, 8, 7.2, 8, 9.3);
    cairo_stroke(cr);
    cairo_arc(cr, 8, 11.9, 0.8, 0, 2 * G_PI);
    cairo_fill(cr);
}

/* Keep Help recognisable as a question mark regardless of the desktop's symbolic icon theme. */
GtkWidget *calc_header_help_new(void)
{
    GtkWidget *button = calc_header_menu_new(NULL, "Help and About");
    GtkWidget *symbol = gtk_drawing_area_new();
    gtk_drawing_area_set_content_width(GTK_DRAWING_AREA(symbol), 16);
    gtk_drawing_area_set_content_height(GTK_DRAWING_AREA(symbol), 16);
    gtk_drawing_area_set_draw_func(GTK_DRAWING_AREA(symbol), calc_header_help_draw, NULL, NULL);
    gtk_widget_set_halign(symbol, GTK_ALIGN_CENTER);
    gtk_widget_set_valign(symbol, GTK_ALIGN_CENTER);
    gtk_menu_button_set_child(GTK_MENU_BUTTON(button), symbol);
    return button;
}
