/**
 * @file capture_calc_help.c
 * @brief Capture native Help illustrations without running calculator tests or touching saved state.
 *
 * This developer tool opens the ordinary native Help controller on an isolated display, selects its first
 * topic in the Saturn skin and nests a fixed number of still captures into the illustration. Only the final image is saved.
 * No calculator operations, test suites, preferences or saved sessions are created or read. Production Help
 * loads the resulting PNG without any capture callbacks. Optional shortcuts, entry and entry-square arguments capture their
 * respective pages once instead; about captures the ordinary About dialogue. The corresponding calculator-*-image
 * Make targets run only this tool.
 */
#include <gtk/gtk.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_help_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_skin_internal.h"

static void render_frames(void)
{
    gint64 deadline = g_get_monotonic_time() + 250000;
    do {
        while (g_main_context_iteration(NULL, false)) {}
        g_usleep(1000);
    } while (g_get_monotonic_time() < deadline);
}

static GtkWidget *find_name(GtkWidget *widget, const char *name)
{
    if (!strcmp(gtk_widget_get_name(widget), name)) return widget;
    /* Developer-only traversal of this bounded Help window, never a production dispatch lookup. */
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = find_name(child, name);
        if (found) return found;
    }
    return NULL;
}

static GdkTexture *capture(GtkWidget *window)
{
    GdkPaintable *paintable = gtk_widget_paintable_new(window);
    GtkSnapshot *snapshot = gtk_snapshot_new();
    gdk_paintable_snapshot(paintable, snapshot, gtk_widget_get_width(window), gtk_widget_get_height(window));
    GskRenderNode *node = gtk_snapshot_free_to_node(snapshot);
    GskRenderer *renderer = gtk_native_get_renderer(gtk_widget_get_native(window));
    GdkTexture *texture = node && renderer ? gsk_renderer_render_texture(renderer, node, NULL) : NULL;
    if (node) gsk_render_node_unref(node);
    g_object_unref(paintable);
    return texture;
}

int main(int argc, char **argv)
{
    if (argc != 3 && argc != 4) return 2;
    bool shortcuts = argc == 4 && !strcmp(argv[3], "shortcuts");
    bool square = argc == 4 && !strcmp(argv[3], "entry-square");
    bool entry = square || (argc == 4 && !strcmp(argv[3], "entry"));
    bool about = argc == 4 && !strcmp(argv[3], "about");
    if (argc == 4 && !shortcuts && !entry && !about) return 2;
    bool recursive = argc == 3;
    g_setenv("MARS_CALCULATOR_ASSETS", argv[1], true);
    gtk_init();
    GtkApplication *application = gtk_application_new("org.mars.help-capture", G_APPLICATION_NON_UNIQUE);
    if (!g_application_register(G_APPLICATION(application), NULL, NULL)) {
        g_object_unref(application);
        return 1;
    }
    GtkWidget *parent = g_object_ref_sink(gtk_application_window_new(application));
    gtk_widget_add_css_class(parent, "calculator");
    calc_help_t *help = calc_help_new(GTK_APPLICATION_WINDOW(parent));
    gtk_window_set_child(GTK_WINDOW(parent), calc_help_button(help));
    GtkCssProvider *style = gtk_css_provider_new(), *palette = gtk_css_provider_new();
    GdkDisplay *display = gtk_widget_get_display(parent);
    gtk_style_context_add_provider_for_display(display, GTK_STYLE_PROVIDER(style), GTK_STYLE_PROVIDER_PRIORITY_APPLICATION);
    gtk_style_context_add_provider_for_display(display, GTK_STYLE_PROVIDER(palette),
                                               GTK_STYLE_PROVIDER_PRIORITY_APPLICATION + 1);
    string_t *path = fmt_string("{assets}/calculator.css", FMT(assets, argv[1]));
    file_t *file = path ? file_new(path) : NULL;
    string_t *css = file ? file_read_all_text(file) : NULL;
    calc_skins_t *skins = calc_skins_new(argv[1]);
    GtkWidget *art = g_object_ref_sink(gtk_picture_new());
    /* Saturn is palette 5 in the shared skin catalogue; fail rather than silently capture another skin. */
    const unsigned saturn = 5;
    bool ok = css && skins && !g_strcmp0(calc_skin_name(skins, saturn), "Saturn") &&
              calc_skin_apply(skins, saturn, palette, GTK_PICTURE(art));
    if (css) gtk_css_provider_load_from_string(style, string_c_str(css));
    string_t *logo = skins ? calc_skin_icon_svg(skins, saturn) : NULL;
    ok = logo && calc_help_set_icon(help, logo) && ok;
    if (!ok) g_printerr("Help capture: could not prepare the Saturn palette and logo.\n");
    string_free(logo);
    gtk_window_present(GTK_WINDOW(parent));
    g_action_group_activate_action(G_ACTION_GROUP(parent), about ? "about" : shortcuts ? "shortcuts" : "help", NULL);
    render_frames();
    GtkWidget *guide = NULL;
    const char *title = about ? "About Marscalc" : "Marscalc Help";
    for (GList *item = gtk_application_get_windows(application); item; item = item->next)
        if (!g_strcmp0(gtk_window_get_title(GTK_WINDOW(item->data)), title)) guide = item->data;
    if (shortcuts && guide) gtk_window_set_default_size(GTK_WINDOW(guide), 900, 1680);
    if (entry && guide) {
        gtk_window_set_default_size(GTK_WINDOW(guide), 900, 1200);
        GtkWidget *pages = find_name(guide, "marscalc-help-pages");
        if (!GTK_IS_STACK(pages)) {
            g_printerr("Help capture: the topic stack could not be found.\n");
            ok = false;
        }
        else {
            gtk_stack_set_visible_child_name(GTK_STACK(pages), "entry");
            render_frames();
            GtkWidget *page = gtk_stack_get_visible_child(GTK_STACK(pages));
            GtkWidget *lessons = find_name(page, "marscalc-help-sequences"), *part = NULL;
            unsigned index = 0;
            /* Select one of two fixed lessons and frame its native heading, formula and interactive card together. */
            for (GtkWidget *child = lessons ? gtk_widget_get_first_child(lessons) : NULL; child;
                 child = gtk_widget_get_next_sibling(child))
                if (g_object_get_data(G_OBJECT(child), "calc-infix-tutorial") && index++ == (square ? 1u : 0u)) {
                    part = child;
                    break;
                }
            GtkWidget *next = part ? find_name(part, "marscalc-sequence-next") : NULL;
            if (!next) {
                g_printerr("Help capture: no sequence controls on topic %s.\n",
                           gtk_stack_get_visible_child_name(GTK_STACK(pages)));
                ok = false;
            }
            else {
                for (unsigned i = 0; i < (square ? 9u : 4u); ++i) g_signal_emit_by_name(next, "clicked");
                gtk_widget_grab_focus(next);
                render_frames();
                {
                    GtkWidget *scroll = gtk_overlay_get_child(GTK_OVERLAY(page));
                    GtkWidget *viewport = gtk_scrolled_window_get_child(GTK_SCROLLED_WINDOW(scroll));
                    GtkWidget *content = GTK_IS_VIEWPORT(viewport) ? gtk_viewport_get_child(GTK_VIEWPORT(viewport)) : viewport;
                    graphene_rect_t bounds;
                    if (gtk_widget_compute_bounds(part, content, &bounds))
                        gtk_adjustment_set_value(gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(scroll)),
                                                 bounds.origin.y);
                    else {
                        g_printerr("Help capture: the illustrated key sequence has no allocated bounds.\n");
                        ok = false;
                    }
                }
            }
        }
    }
    GtkWidget *picture = guide ? find_name(guide, "marscalc-help-recursive-screenshot") : NULL;
    ok = guide && (!recursive || GTK_IS_PICTURE(picture)) && ok;
    GdkTexture *texture = NULL;
    if (ok) {
        if (recursive) gtk_picture_set_paintable(GTK_PICTURE(picture), NULL);
        /* Each pass is an ordinary screenshot; twelve reductions take the nested details below legibility. */
        unsigned passes = recursive ? 12 : 1;
        for (unsigned i = 0; ok && i < passes; ++i) {
            g_clear_object(&texture);
            /* A topic change and native resize can invalidate the window's cached node for several frames. */
            for (unsigned attempt = 0; !texture && attempt < 8; ++attempt) {
                render_frames();
                texture = capture(guide);
            }
            if (!texture)
                g_printerr("Help capture: no rendered texture for %dx%d window (mapped=%d, visible=%d).\n",
                           gtk_widget_get_width(guide), gtk_widget_get_height(guide),
                           gtk_widget_get_mapped(guide), gtk_widget_get_visible(guide));
            ok = texture != NULL;
            if (texture && recursive) gtk_picture_set_paintable(GTK_PICTURE(picture), GDK_PAINTABLE(texture));
        }
    }
    GBytes *png = texture ? gdk_texture_save_to_png_bytes(texture) : NULL;
    gsize size = 0;
    const void *bytes = png ? g_bytes_get_data(png, &size) : NULL;
    string_t *output = string_new_with(argv[2]);
    file_t *destination = output ? file_new(output) : NULL;
    ok = ok && bytes && destination && file_write_all_bytes(destination, bytes, size);
    if (ok) fmt_print("Help illustration: {output}\n", FMT(output));
    file_free(destination); string_free(output);
    g_clear_pointer(&png, g_bytes_unref);
    g_clear_object(&texture);
    calc_help_free(help);
    gtk_window_destroy(GTK_WINDOW(parent));
    g_object_unref(parent);
    g_object_unref(art);
    gtk_style_context_remove_provider_for_display(display, GTK_STYLE_PROVIDER(style));
    gtk_style_context_remove_provider_for_display(display, GTK_STYLE_PROVIDER(palette));
    g_object_unref(style); g_object_unref(palette);
    calc_skins_free(skins);
    string_free(css); file_free(file); string_free(path);
    g_object_unref(application);
    return ok ? 0 : 1;
}
