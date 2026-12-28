/**
 * @file test_calc_remote.c
 * @brief Check application-icon server status and start/stop actions using isolated controller scripts.
 *
 * The fixture preserves the supplied image and checks read-only status, both toggle directions, pending-request
 * suppression, diagnostics and completion after closing the parent. No real server or user calculation is changed.
 */
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_remote_internal.h"

static void pulse(void)
{
    while (g_main_context_iteration(NULL, false)) {}
    g_usleep(1000);
}

static bool wait_for(GtkWidget *button, const char *text)
{
    gint64 deadline = g_get_monotonic_time() + 4 * G_TIME_SPAN_SECOND;
    do {
        const char *tooltip = gtk_widget_get_tooltip_text(button);
        if (tooltip && strstr(tooltip, text)) return true;
        pulse();
    } while (g_get_monotonic_time() < deadline);
    return false;
}

static bool write_launcher(file_t *file, bool succeed)
{
    string_t *script = string_new_with(succeed ?
        "if [ \"$1\" = status ]; then\n"
        "    if [ -f \"$0.state\" ]; then printf running; else printf stopped; fi\n"
        "else\n"
        "    printf x >> \"$0.calls\"\nsleep 0.2\n"
        "    if [ -f \"$0.state\" ]; then rm \"$0.state\"; printf stopped;\n"
        "    else : > \"$0.state\"; printf running; fi\nfi\n" :
        "printf x >> \"$0.calls\"\nprintf 'Test controller refused.' >&2\nexit 7\n");
    bool ok = script && file_write_all_text(file, script);
    string_free(script);
    return ok;
}

static bool call_count(file_t *calls, size_t expected)
{
    string_t *text = file_read_all_text(calls);
    bool ok = text && string_length(text) == expected;
    string_free(text);
    return ok;
}

static gboolean mark_responsive(gpointer data)
{
    *(bool *)data = true;
    return G_SOURCE_REMOVE;
}

/* Exercise the icon's real asynchronous handlers without touching the user's private serving setup. */
int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    gtk_init();
    file_t *launcher = file_new_cstr(argv[1]);
    string_t *calls_path = fmt_string("{launcher}.calls", FMT(launcher, argv[1]));
    string_t *state_path = fmt_string("{launcher}.state", FMT(launcher, argv[1]));
    file_t *calls = calls_path ? file_new(calls_path) : NULL;
    file_t *state = state_path ? file_new(state_path) : NULL;
    GtkWidget *window = g_object_ref_sink(gtk_window_new());
    GtkWidget *header = gtk_header_bar_new(), *icon = gtk_image_new();
    GtkWidget *button = calc_remote_button_new(icon);
    gtk_header_bar_pack_start(GTK_HEADER_BAR(header), button);
    gtk_window_set_titlebar(GTK_WINDOW(window), header);
    gtk_window_set_child(GTK_WINDOW(window), gtk_entry_new());
    gtk_window_present(GTK_WINDOW(window));
    bool ok = launcher && calls && state && gtk_button_get_child(GTK_BUTTON(button)) == icon &&
              wait_for(button, "not configured") && write_launcher(launcher, true);
    g_signal_emit_by_name(button, "clicked");
    ok = !gtk_widget_get_sensitive(button) && ok;
    bool responsive = false;
    g_timeout_add(20, mark_responsive, &responsive);
    g_signal_emit_by_name(button, "clicked");
    ok = wait_for(button, "Stop iPhone access") && responsive && call_count(calls, 1) &&
         gtk_widget_has_css_class(button, "server-running") && ok;
    GtkWidget *observer = g_object_ref_sink(calc_remote_button_new(gtk_image_new()));
    ok = wait_for(observer, "Stop iPhone access") && call_count(calls, 1) && ok;
    g_object_unref(observer);
    g_signal_emit_by_name(button, "clicked");
    ok = wait_for(button, "Start iPhone access") && call_count(calls, 2) &&
         !gtk_widget_has_css_class(button, "server-running") && ok;
    ok = write_launcher(launcher, false) && ok;
    g_signal_emit_by_name(button, "clicked");
    ok = wait_for(button, "Test controller refused.") && call_count(calls, 3) && ok;
    ok = write_launcher(launcher, true) && ok;
    GWeakRef lifetime;
    g_weak_ref_init(&lifetime, G_OBJECT(button));
    g_signal_emit_by_name(button, "clicked");
    gtk_window_destroy(GTK_WINDOW(window));
    g_object_unref(window);
    gint64 deadline = g_get_monotonic_time() + 4 * G_TIME_SPAN_SECOND;
    bool released = false;
    do {
        pulse();
        GObject *pending = g_weak_ref_get(&lifetime);
        released = pending == NULL;
        g_clear_object(&pending);
    } while (!released && g_get_monotonic_time() < deadline);
    g_weak_ref_clear(&lifetime);
    ok = released && call_count(calls, 4) && ok;
    fmt_print("Calculator icon server control: {outcome} (image preserved, read-only status, start, stop, "
              "pending guard, diagnostics and closed parent)\n", FMT(outcome, ok ? "PASS" : "FAIL"));
    file_delete(state); file_delete(launcher); file_delete(calls);
    file_free(state); file_free(calls); file_free(launcher);
    string_free(state_path); string_free(calls_path);
    return ok ? 0 : 1;
}
