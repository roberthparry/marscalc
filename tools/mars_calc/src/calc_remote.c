/**
 * @file calc_remote.c
 * @brief Use the existing desktop calculator icon to start and stop configured private iPhone access.
 *
 * A private script reports the actual server state and toggles it asynchronously. The button retains the
 * skin-coloured application image and shows the current action or an error in its tooltip. Pending requests
 * are not duplicated, and callbacks retain the button until completion even if its parent window closes.
 */
#include <string.h>

#include "format-t.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_remote_internal.h"

typedef struct {
    bool pending;
} calc_remote_t;

static void calc_remote_finished(GObject *source, GAsyncResult *result, gpointer data)
{
    GtkWidget *button = data;
    calc_remote_t *remote = g_object_get_data(G_OBJECT(button), "calc-remote");
    char *output = NULL, *diagnostic = NULL;
    GError *error = NULL;
    bool completed = g_subprocess_communicate_utf8_finish(G_SUBPROCESS(source), result, &output, &diagnostic, &error);
    const char *state = output ? g_strstrip(output) : "";
    bool known = !strcmp(state, "running") || !strcmp(state, "stopped");
    if (completed && g_subprocess_get_successful(G_SUBPROCESS(source)) && known) {
        bool running = !strcmp(state, "running");
        if (running) gtk_widget_add_css_class(button, "server-running");
        else gtk_widget_remove_css_class(button, "server-running");
        const char *caption = running ? "Stop iPhone access" : "Start iPhone access";
        calc_header_tooltip(button, caption);
        gtk_accessible_update_property(GTK_ACCESSIBLE(button), GTK_ACCESSIBLE_PROPERTY_LABEL, caption, -1);
    } else {
        const char *reason = error ? error->message : diagnostic && *diagnostic ? diagnostic :
            "The server controller did not report running or stopped.";
        char *short_reason = g_utf8_substring(reason, 0, MIN(g_utf8_strlen(reason, -1), 1024));
        string_t *message = fmt_string("Could not control iPhone access.\n{reason}", FMT(reason, short_reason));
        calc_header_tooltip(button, message ? string_c_str(message) : "Could not control iPhone access.");
        string_free(message);
        g_free(short_reason);
    }
    remote->pending = false;
    gtk_widget_set_sensitive(button, true);
    g_clear_error(&error);
    g_free(diagnostic);
    g_free(output);
    g_object_unref(button);
}

static void calc_remote_run(GtkWidget *button, const char *action)
{
    calc_remote_t *remote = g_object_get_data(G_OBJECT(button), "calc-remote");
    if (remote->pending) return;
    const char *configured = g_getenv("MARS_CALCULATOR_PHONE_START");
    char *launcher = configured && *configured ? g_strdup(configured) :
        g_build_filename(g_get_user_config_dir(), "marscalc", "phone-server-start", NULL);
    if (!g_path_is_absolute(launcher) || !g_file_test(launcher, G_FILE_TEST_IS_REGULAR)) {
        calc_header_tooltip(button, "iPhone access is not configured on this computer.");
        g_free(launcher);
        return;
    }
    GError *error = NULL;
    GSubprocess *process = g_subprocess_new(G_SUBPROCESS_FLAGS_STDOUT_PIPE | G_SUBPROCESS_FLAGS_STDERR_PIPE,
                                           &error, "/bin/sh", launcher, action, NULL);
    g_free(launcher);
    if (!process) {
        calc_header_tooltip(button, error ? error->message : "Could not control iPhone access.");
        g_clear_error(&error);
        return;
    }
    remote->pending = true;
    gtk_widget_set_sensitive(button, false);
    calc_header_tooltip(button, !strcmp(action, "status") ? "Checking iPhone access…" : "Updating iPhone access…");
    g_subprocess_communicate_utf8_async(process, NULL, NULL, calc_remote_finished, g_object_ref(button));
    g_object_unref(process);
}

static void calc_remote_clicked(GtkButton *button, gpointer unused)
{
    (void)unused;
    calc_remote_run(GTK_WIDGET(button), "toggle");
}

/* Make the existing application image clickable without retaining the calculator or changing its state. */
GtkWidget *calc_remote_button_new(GtkWidget *icon)
{
    GtkWidget *button = gtk_button_new();
    gtk_widget_add_css_class(button, "remote-access");
    gtk_widget_set_valign(button, GTK_ALIGN_CENTER);
    gtk_widget_set_focus_on_click(button, false);
    gtk_widget_set_cursor_from_name(button, "pointer");
    gtk_widget_set_has_tooltip(icon, false);
    gtk_button_set_child(GTK_BUTTON(button), icon);
    gtk_accessible_update_property(GTK_ACCESSIBLE(button), GTK_ACCESSIBLE_PROPERTY_LABEL, "Toggle iPhone access", -1);
    g_object_set_data_full(G_OBJECT(button), "calc-remote", g_new0(calc_remote_t, 1), g_free);
    g_signal_connect(button, "clicked", G_CALLBACK(calc_remote_clicked), NULL);
    calc_remote_run(button, "status");
    return button;
}
