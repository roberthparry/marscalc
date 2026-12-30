/**
 * @file test_calc_phone_copy.c
 * @brief Verify mobile Ans copying, its expanded view and the dedicated nth-root key using the real GUI.
 *
 * Runs the ordinary application in an isolated profile. Public GTK observations check answer hit targets,
 * full-screen wrapping, live precision steps, restoration and complete copied text in both orientations.
 * The fixture never reads or writes the user's calculation, desktop clipboard or phone-server services.
 */
#include <gtk/gtk.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "calc_preferences.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_application_internal.h"

static bool passed;
static unsigned phase;
static gint64 started;
static GtkWindow *main_window;
static char *previous_precision;
static unsigned capture_retries;
static graphene_rect_t number_allocation;
static const char *const cases[] = {
    "12345", "5/6", "47/11 + (2/11)*i",
    "1.234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890123456789e+123456"
};

static GtkWidget *find_class(GtkWidget *root, const char *name)
{
    if (gtk_widget_get_mapped(root) && gtk_widget_has_css_class(root, name)) return root;
    /* The fixed calculator widget tree is small; inspect only its own children, never a global catalogue. */
    for (GtkWidget *child = gtk_widget_get_first_child(root); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *found = find_class(child, name);
        if (found) return found;
    }
    return NULL;
}

static GtkWindow *expanded_window(GtkApplication *application)
{
    /* This fixture creates only the calculator and its optional answer window. */
    for (GList *item = gtk_application_get_windows(application); item; item = item->next)
        if (gtk_widget_has_css_class(GTK_WIDGET(item->data), "expanded-answer")) return item->data;
    return NULL;
}

static bool capture(GtkWidget *widget, const char *suffix)
{
    const char *base = g_getenv("MARS_CALC_PHONE_CAPTURE");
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

static bool snapshot(GtkWindow *window, const char *expected, bool copy, bool expanded)
{
    GActionGroup *application = G_ACTION_GROUP(gtk_window_get_application(window));
    g_action_group_activate_action(application, "phone-copy", g_variant_new_boolean(copy));
    GVariant *state = g_action_group_get_action_state(application, "phone-copy");
    int x = 0, y = 0, width = 0, height = 0;
    const char *text = NULL;
    gboolean actual_expanded = false;
    GVariant *areas = NULL;
    bool ok = state && g_variant_is_of_type(state, G_VARIANT_TYPE("(ba(iiii)s)"));
    if (ok) g_variant_get(state, "(b@a(iiii)&s)", &actual_expanded, &areas, &text);
    if (areas && g_variant_n_children(areas)) g_variant_get_child(areas, 0, "(iiii)", &x, &y, &width, &height);
    GtkWindow *owner = expanded ? expanded_window(gtk_window_get_application(window)) : window;
    GtkWidget *region = owner ? find_class(GTK_WIDGET(owner), expanded ? "expanded-answer-area" : "display-frame") : NULL;
    double dx = 0, dy = 0;
    if (owner) gtk_native_get_surface_transform(GTK_NATIVE(owner), &dx, &dy);
    GtkWidget *picked = ok && owner && width > 0 && height > 0 ? gtk_widget_pick(GTK_WIDGET(owner),
        x + dx + width / 2.0, y + dy + height / 2.0, GTK_PICK_DEFAULT) : NULL;
    ok = actual_expanded == expanded && region && picked && (picked == region || gtk_widget_is_ancestor(picked, region)) &&
         !g_strcmp0(text, copy ? expected : "") && ok;
    if (copy) {
        GdkClipboard *clipboard = gtk_widget_get_clipboard(GTK_WIDGET(window));
        GdkContentProvider *provider = gdk_clipboard_get_content(clipboard);
        GValue value = G_VALUE_INIT;
        g_value_init(&value, G_TYPE_STRING);
        ok = provider && gdk_content_provider_get_value(provider, &value, NULL) &&
             !g_strcmp0(g_value_get_string(&value), expected) && ok;
        g_value_unset(&value);
    }
    if (!ok) fprintf(stderr, "Ans snapshot mismatch: expanded=%d/%d, bounds=%d,%d %dx%d, region=%s, picked=%s, text=%d\n",
        actual_expanded, expanded, x, y, width, height, region ? G_OBJECT_TYPE_NAME(region) : "none",
        picked ? G_OBJECT_TYPE_NAME(picked) : "none", text && !strcmp(text, copy ? expected : ""));
    if (areas) g_variant_unref(areas);
    if (state) g_variant_unref(state);
    return ok;
}

static bool fills_parent(GtkWindow *expanded)
{
    GdkSurface *parent = gtk_native_get_surface(GTK_NATIVE(main_window));
    GdkSurface *child = gtk_native_get_surface(GTK_NATIVE(expanded));
    bool ok = gdk_surface_get_width(child) >= gdk_surface_get_width(parent) - 2 &&
              gdk_surface_get_height(child) >= gdk_surface_get_height(parent) - 2;
    if (!ok) fprintf(stderr, "Expanded surface %dx%d does not fill parent %dx%d\n",
                     gdk_surface_get_width(child), gdk_surface_get_height(child),
                     gdk_surface_get_width(parent), gdk_surface_get_height(parent));
    return ok;
}

static gboolean exercise(gpointer data)
{
    (void)data;
    GtkApplication *application = GTK_APPLICATION(g_application_get_default());
    GtkWindow *window = main_window ? main_window : application ? gtk_application_get_active_window(application) : NULL;
    if (!window || !gtk_widget_get_mapped(GTK_WIDGET(window))) {
        if (g_get_monotonic_time() - started < 5 * G_TIME_SPAN_SECOND) return G_SOURCE_CONTINUE;
        if (application) g_application_quit(G_APPLICATION(application));
        return G_SOURCE_REMOVE;
    }
    GActionGroup *actions = G_ACTION_GROUP(application);
    if (phase == 0) {
        main_window = window;
        g_action_group_activate_action(actions, "phone-size", g_variant_new("(uu)", 369u, 722u));
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    GtkWindow *expanded = expanded_window(application);
    bool ok = true;
    if (phase == 1 || phase == 5) {
        bool image = capture(GTK_WIDGET(window), phase == 1 ? "portrait" : "landscape");
        if (!image && capture_retries++ < 8) return G_SOURCE_CONTINUE;
        capture_retries = 0;
        GtkWidget *editor = find_class(GTK_WIDGET(window), "display");
        GtkWidget *root = find_class(GTK_WIDGET(window), "root-control");
        GtkWidget *expand = find_class(GTK_WIDGET(window), "answer-expand");
        GtkWidget *copy = find_class(GTK_WIDGET(window), "answer-copy");
        GtkWidget *viewport = editor ? gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW) : NULL;
        graphene_rect_t control_bounds, number_bounds, intersection;
        bool measured = expand && viewport && gtk_widget_compute_bounds(expand, GTK_WIDGET(window), &control_bounds) &&
                        gtk_widget_compute_bounds(viewport, GTK_WIDGET(window), &number_bounds);
        bool overlaps = measured && graphene_rect_intersection(&control_bounds, &number_bounds, &intersection) &&
                        intersection.size.width > 0.5 && intersection.size.height > 0.5;
        GtkWidget *unit_column = find_class(GTK_WIDGET(window), "answer-unit-column");
        GtkWidget *unit = unit_column ? find_class(unit_column, "stack-unit") : NULL;
        graphene_rect_t unit_bounds;
        bool above_unit = measured && unit && gtk_widget_compute_bounds(unit, GTK_WIDGET(window), &unit_bounds) &&
            control_bounds.origin.x >= number_bounds.origin.x + number_bounds.size.width - 0.5 &&
            control_bounds.origin.y >= unit_bounds.origin.y - 0.5 &&
            control_bounds.origin.y + control_bounds.size.height <= unit_bounds.origin.y + unit_bounds.size.height + 0.5;
        graphene_rect_t copy_bounds;
        bool copy_target = measured && GTK_IS_BUTTON(copy) &&
            gtk_widget_compute_bounds(copy, GTK_WIDGET(window), &copy_bounds) &&
            !graphene_rect_intersection(&copy_bounds, &number_bounds, &intersection) &&
            !g_strcmp0(gtk_actionable_get_action_name(GTK_ACTIONABLE(copy)), "app.phone-copy");
        if (copy_target) {
            g_action_group_activate_action(actions, "phone-copy", g_variant_new_boolean(false));
            GVariant *state = g_action_group_get_action_state(actions, "phone-copy");
            GVariant *areas = state ? g_variant_get_child_value(state, 1) : NULL;
            int x = 0, y = 0, width = 0, height = 0;
            if (areas && g_variant_n_children(areas)) g_variant_get_child(areas, 0, "(iiii)", &x, &y, &width, &height);
            double dx = 0, dy = 0;
            gtk_native_get_surface_transform(GTK_NATIVE(window), &dx, &dy);
            copy_target = abs(x + (int)dx - (int)copy_bounds.origin.x) <= 1 &&
                          abs(y + (int)dy - (int)copy_bounds.origin.y) <= 1 &&
                          abs(width - (int)copy_bounds.size.width) <= 1 &&
                          abs(height - (int)copy_bounds.size.height) <= 1;
            if (areas) g_variant_unref(areas);
            if (state) g_variant_unref(state);
        }
        ok = image && GTK_IS_TEXT_VIEW(editor) && GTK_IS_BUTTON(root) && copy_target &&
             !g_strcmp0(g_object_get_data(G_OBJECT(root), "calc-key"), "root") &&
             !find_class(GTK_WIDGET(window), "copy-control") && measured && !overlaps && above_unit;
        printf("Ans expand above right-hand i and clear of number viewport %s: %s\n",
               phase == 1 ? "portrait" : "landscape", measured && !overlaps && above_unit ? "PASS" : "FAIL");
        for (size_t i = 0; ok && i < G_N_ELEMENTS(cases); ++i) {
            gtk_text_buffer_set_text(gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor)), cases[i], -1);
            ok = snapshot(window, cases[i], false, false) && snapshot(window, cases[i], true, false);
        }
        printf("Native mobile Ans %s: %s (root key and complete integer, fraction, complex and exponent copies)\n",
               phase == 1 ? "portrait" : "landscape", ok ? "PASS" : "FAIL");
        if (ok && phase == 1) {
            ok = GTK_IS_BUTTON(expand);
            if (ok) g_signal_emit_by_name(expand, "clicked");
        } else if (ok && phase == 5) {
            GtkWidget *clear = find_class(GTK_WIDGET(window), "clear-control");
            ok = GTK_IS_BUTTON(clear);
            if (ok) { g_signal_emit_by_name(clear, "clicked"); started = g_get_monotonic_time(); }
        }
    } else if (phase == 2) {
        GtkWidget *label = expanded ? find_class(GTK_WIDGET(expanded), "expanded-answer-text") : NULL;
        GtkWidget *more = expanded ? find_class(GTK_WIDGET(expanded), "expanded-precision-more") : NULL;
        GtkWidget *precision = expanded ? find_class(GTK_WIDGET(expanded), "expanded-precision") : NULL;
        ok = expanded && fills_parent(expanded) && GTK_IS_LABEL(label) && gtk_label_get_wrap(GTK_LABEL(label)) &&
             !gtk_label_get_selectable(GTK_LABEL(label)) && more && gtk_widget_get_sensitive(more) && precision &&
             snapshot(window, cases[G_N_ELEMENTS(cases) - 1], true, true) && capture(GTK_WIDGET(expanded), "expanded-portrait");
        if (ok) {
            previous_precision = g_strdup(gtk_label_get_text(GTK_LABEL(precision)));
            g_signal_emit_by_name(more, "clicked");
            started = g_get_monotonic_time();
        }
        printf("Expanded portrait Ans: %s (full screen, wrapping, no text selection, whole-value Copy)\n", ok ? "PASS" : "FAIL");
    } else if (phase == 3) {
        GtkWidget *more = expanded ? find_class(GTK_WIDGET(expanded), "expanded-precision-more") : NULL;
        GtkWidget *precision = expanded ? find_class(GTK_WIDGET(expanded), "expanded-precision") : NULL;
        if (more && precision && (!gtk_widget_get_sensitive(more) ||
            !g_strcmp0(previous_precision, gtk_label_get_text(GTK_LABEL(precision)))) &&
            g_get_monotonic_time() - started < 5 * G_TIME_SPAN_SECOND) return G_SOURCE_CONTINUE;
        ok = more && precision && gtk_widget_get_sensitive(more) &&
             g_strcmp0(previous_precision, gtk_label_get_text(GTK_LABEL(precision)));
        printf("Expanded Ans precision increase: %s\n", ok ? "PASS" : "FAIL");
        g_action_group_activate_action(actions, "phone-size", g_variant_new("(uu)", 800u, 360u));
        started = g_get_monotonic_time();
    } else if (phase == 4) {
        GtkWidget *restore = expanded ? find_class(GTK_WIDGET(expanded), "answer-restore") : NULL;
        bool ready = expanded && restore && fills_parent(expanded);
        /* Native resize acknowledgements and frame allocation can arrive in different event-loop iterations. */
        if (!ready && g_get_monotonic_time() - started < 5 * G_TIME_SPAN_SECOND) return G_SOURCE_CONTINUE;
        ok = ready &&
             snapshot(window, cases[G_N_ELEMENTS(cases) - 1], true, true) && capture(GTK_WIDGET(expanded), "expanded-landscape");
        printf("Expanded landscape Ans: %s (full screen and preserved copied value)\n", ok ? "PASS" : "FAIL");
        if (ok) g_signal_emit_by_name(restore, "clicked");
    } else if (phase >= 6) {
        GtkWidget *root = find_class(GTK_WIDGET(window), "root-control");
        GtkWidget *editor = find_class(GTK_WIDGET(window), "display");
        if (root && !gtk_widget_get_sensitive(root) &&
            g_get_monotonic_time() - started < 5 * G_TIME_SPAN_SECOND) return G_SOURCE_CONTINUE;
        ok = root && gtk_widget_get_sensitive(root) && GTK_IS_TEXT_VIEW(editor);
        if (ok && phase == 6) {
            GtkWidget *enter = gtk_grid_get_child_at(GTK_GRID(gtk_widget_get_parent(root)), 11, 3);
            ok = GTK_IS_BUTTON(enter) && !g_strcmp0(gtk_button_get_label(GTK_BUTTON(enter)), "Enter");
            if (ok) {
                gtk_text_buffer_set_text(gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor)), "9", -1);
                g_signal_emit_by_name(enter, "clicked");
            }
        } else if (ok && phase == 7) {
            gtk_text_buffer_set_text(gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor)), "2", -1);
            g_signal_emit_by_name(root, "clicked");
        } else if (phase == 8) {
            ok = snapshot(window, "3", true, false) && ok;
            GtkWidget *viewport = gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW);
            ok = gtk_widget_compute_bounds(viewport, GTK_WIDGET(window), &number_allocation) && ok;
            g_action_group_activate_action(actions, "phone-copied", g_variant_new_boolean(true));
            g_action_group_activate_action(actions, "phone-copied", g_variant_new_boolean(true));
        } else if (phase == 9) {
            GtkWidget *notice = find_class(GTK_WIDGET(window), "answer-copy-notice");
            GtkWidget *copy = find_class(GTK_WIDGET(window), "answer-copy");
            graphene_rect_t current;
            ok = GTK_IS_LABEL(notice) && !g_strcmp0(gtk_label_get_text(GTK_LABEL(notice)), "Copied") && copy &&
                 gtk_widget_compute_bounds(gtk_widget_get_ancestor(editor, GTK_TYPE_SCROLLED_WINDOW),
                                           GTK_WIDGET(window), &current) &&
                 graphene_rect_equal(&current, &number_allocation) && capture(GTK_WIDGET(window), "copied");
            printf("Ans button confirms Copied without shifting the digits: %s\n", ok ? "PASS" : "FAIL");
        } else if (phase == 10) {
            if (g_get_monotonic_time() - started < 2 * G_TIME_SPAN_SECOND) return G_SOURCE_CONTINUE;
            ok = !find_class(GTK_WIDGET(window), "answer-copy-notice") && snapshot(window, "3", false, false) && ok;
            printf("Ans button restores its label after confirmation: %s\n", ok ? "PASS" : "FAIL");
            /* Closing immediately after another acknowledgement must cancel the display-owned notice timeout. */
            g_action_group_activate_action(actions, "phone-copied", g_variant_new_boolean(true));
            printf("README mobile example 9 Enter 2 x-th-root gives 3: %s\n", ok ? "PASS" : "FAIL");
        }
        started = g_get_monotonic_time();
    }
    if (ok && phase < 10) {
        ++phase;
        return G_SOURCE_CONTINUE;
    }
    passed = ok;
    gtk_window_close(window);
    return G_SOURCE_REMOVE;
}

/* Drive only native Copy and orientation actions; no desktop-only smoke assumptions or external services. */
int main(int argc, char **argv)
{
    const char *configuration = g_getenv("MARS_CALCULATOR_CONFIG");
    if (!configuration || !g_path_is_absolute(configuration)) {
        fputs("This fixture requires an isolated temporary MARS_CALCULATOR_CONFIG.\n", stderr);
        return 2;
    }
    char *directory = g_path_get_dirname(configuration);
    char *parent = g_path_get_dirname(directory);
    char *data = g_build_filename(directory, "share", NULL), *cache = g_build_filename(directory, "cache", NULL);
    struct stat metadata;
    bool private_profile = !stat(directory, &metadata) && S_ISDIR(metadata.st_mode) && metadata.st_uid == getuid() &&
        (metadata.st_mode & 0777) == 0700 && !strcmp(parent, g_get_tmp_dir()) &&
        !g_strcmp0(g_getenv("XDG_DATA_HOME"), data) && !g_strcmp0(g_getenv("XDG_CACHE_HOME"), cache);
    g_free(cache); g_free(data); g_free(parent); g_free(directory);
    if (!private_profile) return 2;
    calc_preferences_t preferences;
    calc_preferences_defaults(&preferences);
    preferences.width = 369;
    preferences.height = 722;
    string_t *path = string_new_with(configuration);
    bool configured = path && calc_preferences_save(path, &preferences);
    string_free(path);
    if (!configured) return 2;
    started = g_get_monotonic_time();
    g_timeout_add(400, exercise, NULL);
    int result = calc_gui_run(argc, argv, NULL);
    g_free(previous_precision);
    return result || !passed;
}
