/**
 * @file test_calc_touch.c
 * @brief Execute the served calculator's real touch handler against controlled browser event fixtures.
 *
 * Reads the maintained viewer and gesture fixtures with the file module, then evaluates the original
 * handlers in an isolated JavaScriptCore context. Touch sequences check taps, swipes, repaint-retargeted
 * releases, mobile keyboard focus, unobscured panel geometry and complete landscape width without a network
 * server, GPU or browser profile.
 * JavaScriptCore is an optional verification runtime loaded dynamically; neither the calculator nor ordinary
 * controller tests require it.
 */
#include <dlfcn.h>
#include <glib-object.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"

static string_t *read_source(const char *name)
{
    string_t *path = string_new_with(name);
    file_t *file = path ? file_new(path) : NULL;
    string_t *text = file ? file_read_all_text(file) : NULL;
    file_free(file);
    string_free(path);
    return text;
}

/* Exercise the maintained browser handler rather than a reimplementation of its gesture decisions. */
int main(int argc, char **argv)
{
    bool viewport = argc == 4 && !strcmp(argv[3], "--viewport");
    bool version = argc == 4 && !strcmp(argv[3], "--version");
    bool layout = argc == 4 && !strcmp(argv[3], "--layout");
    if (argc != 3 && !viewport && !version && !layout) return 2;
    void *runtime = dlopen("libjavascriptcoregtk-6.0.so.1", RTLD_NOW | RTLD_LOCAL);
    if (!runtime) {
        fputs("SKIP: Optional JavaScriptCore GTK runtime is unavailable\n", stderr);
        return 77;
    }
    gpointer (*create)(void) = dlsym(runtime, "jsc_context_new");
    gpointer (*evaluate)(gpointer, const char *, gssize) = dlsym(runtime, "jsc_context_evaluate");
    gpointer (*exception)(gpointer) = dlsym(runtime, "jsc_context_get_exception");
    char *(*exception_text)(gpointer) = dlsym(runtime, "jsc_exception_to_string");
    char *(*value_text)(gpointer) = dlsym(runtime, "jsc_value_to_string");
    if (!create || !evaluate || !exception || !exception_text || !value_text) return 2;
    string_t *page = read_source(argv[1]), *script = read_source(argv[2]);
    const char *begin_marker = layout ? "        function calculatorSize(main, landscape) {" :
                               version ? "        function viewerUpdateNeeded(revision) {" :
                               viewport ? "        function installCoordinates(remote) {" :
                                          "        function installKeyboardEvents(remote) {";
    const char *end_marker = layout ? "\n        function layoutCalculator() {" :
                             version ? "\n        function showStatus(message) {" :
                             viewport ? "\n        function installKeyboardEvents(remote) {" :
                                        "\n        function layoutCalculator() {";
    const char *start = page ? strstr(string_c_str(page), begin_marker) : NULL;
    const char *end = start ? strstr(start, end_marker) : NULL;
    bool ok = script && start && end && string_append_cstr(script, "\n") >= 0 &&
              string_append_bytes(script, start, (size_t)(end - start)) >= 0;
    gpointer context = ok ? create() : NULL;
    const char *body = page ? strstr(string_c_str(page), "<script>") : NULL;
    const char *body_end = body ? strstr(body, "</script>") : NULL;
    string_t *syntax = context && body_end ? string_new_with("function check_viewer_syntax() {\n") : NULL;
    bool parsed = syntax && string_append_bytes(syntax, body + 8, (size_t)(body_end - body - 8)) >= 0 &&
                  string_append_cstr(syntax, "\n}") >= 0;
    gpointer checked = parsed ? evaluate(context, string_c_str(syntax), -1) : NULL;
    parsed = checked && !exception(context);
    if (checked) g_object_unref(checked);
    string_free(syntax);
    gpointer result = parsed ? evaluate(context, string_c_str(script), -1) : NULL;
    gpointer error = context ? exception(context) : NULL;
    if (error) {
        char *message = exception_text(error);
        fprintf(stderr, "Touch regression failed: %s\n", message ? message : "unknown exception");
        g_free(message);
    }
    ok = context && result && !error && ok;
    if (result) g_object_unref(result);
    if (ok) {
        result = evaluate(context, "JSON.stringify(testResults)", -1);
        char *report = result ? value_text(result) : NULL;
        ok = report && !exception(context);
        if (report) fmt_print("{report}\n", FMT(report));
        g_free(report);
        if (result) g_object_unref(result);
    }
    if (context) g_object_unref(context);
    string_free(script);
    string_free(page);
    /* Registered GObject type callbacks keep their runtime code resident until process exit. */
    return ok ? 0 : 1;
}
