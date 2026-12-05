/**
 * @file calc_icon.c
 * @brief Skin-coloured SVG decoding and native calculator window/header icon ownership.
 *
 * calc_desktop.c updates the launcher's SVG when the skin changes. The running window uses the same geometry recoloured by
 * calc_skin.c, retaining only the current raster icon and a scalable header image. GDK publishes the native
 * icon on supported desktop backends. This decoder retains only in-memory widget images and textures.
 */
#include <gdk-pixbuf/gdk-pixbuf.h>
#include <gio/gio.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_gui_internal.h"

static GdkTexture *calc_icon_decode(GBytes *bytes, unsigned size)
{
    GInputStream *stream = g_memory_input_stream_new_from_bytes(bytes);
    GdkPixbuf *pixbuf = gdk_pixbuf_new_from_stream_at_scale(stream, (int)size, (int)size, true, NULL, NULL);
    g_object_unref(stream);
    if (!pixbuf)
        return NULL;
    GBytes *pixels = gdk_pixbuf_read_pixel_bytes(pixbuf);
    GdkMemoryFormat format = gdk_pixbuf_get_has_alpha(pixbuf) ? GDK_MEMORY_R8G8B8A8 : GDK_MEMORY_R8G8B8;
    GdkTexture *texture = gdk_memory_texture_new(gdk_pixbuf_get_width(pixbuf), gdk_pixbuf_get_height(pixbuf),
                                                format, pixels, (gsize)gdk_pixbuf_get_rowstride(pixbuf));
    g_bytes_unref(pixels);
    g_object_unref(pixbuf);
    return texture;
}

/* Decode without file I/O; callers own the returned texture independently of the SVG source. */
GdkTexture *calc_icon_texture(const string_t *svg, unsigned size)
{
    if (!svg || size < 16 || size > 1024)
        return NULL;
    GBytes *bytes = g_bytes_new(string_c_str(svg), string_byte_length(svg));
    GdkTexture *texture = calc_icon_decode(bytes, size);
    g_bytes_unref(bytes);
    return texture;
}

static void calc_icon_surface(GtkWidget *widget, gpointer data)
{
    (void)data;
    GdkTexture *texture = g_object_get_data(G_OBJECT(widget), "calc-icon-texture");
    GdkSurface *surface = gtk_native_get_surface(GTK_NATIVE(widget));
    if (texture && GDK_IS_TOPLEVEL(surface)) {
        GList icons = {texture, NULL, NULL};
        gdk_toplevel_set_icon_list(GDK_TOPLEVEL(surface), &icons);
    }
}

/* Keep the visible header and native window icon in step with the selected palette. */
bool calc_icon_apply(GtkWindow *window, GtkImage *image, const string_t *svg)
{
    if (!window || !image || !svg)
        return false;
    GBytes *bytes = g_bytes_new(string_c_str(svg), string_byte_length(svg));
    GdkTexture *texture = calc_icon_decode(bytes, 128);
    if (!texture) {
        g_bytes_unref(bytes);
        return false;
    }
    if (!g_object_get_data(G_OBJECT(window), "calc-icon-texture")) {
        gtk_window_set_icon_name(window, "org.mars.marscalc");
        g_signal_connect(window, "realize", G_CALLBACK(calc_icon_surface), NULL);
    }
    GIcon *icon = g_bytes_icon_new(bytes);
    gtk_image_set_from_gicon(image, icon);
    gtk_image_set_pixel_size(image, 24);
    g_object_unref(icon);
    g_bytes_unref(bytes);
    g_object_set_data_full(G_OBJECT(window), "calc-icon-texture", texture, g_object_unref);
    calc_icon_surface(GTK_WIDGET(window), NULL);
    return true;
}
