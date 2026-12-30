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
 * The keyboard and touch checks accept an optional installed GTK browser script to verify native input translation
 * against that implementation without making the reference a calculator or ordinary test dependency.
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

static bool append_reference_chunk(string_t *target, const string_t *source, const char *first, const char *last)
{
    const char *start = source ? strstr(string_c_str(source), first) : NULL;
    const char *end = start ? strstr(start, last) : NULL;
    return end && string_append_bytes(target, start, (size_t)(end - start)) >= 0 &&
           string_append_cstr(target, "\n") >= 0;
}

static string_t *with_keyboard_reference(string_t *script, const char *path)
{
    string_t *reference = read_source(path);
    string_t *joined = string_new_with("var keyDownList = [], inputList = [], wireKeys = [];\n"
        "var lastState = 0, lastTimeStamp = 0, isAndroidChrome = false;\n"
        "function sendInput(command, args) { wireKeys.push([command, ...args]); }\n");
    bool ok = joined && reference &&
        append_reference_chunk(joined, reference, "const BROADWAY_EVENT_KEY_PRESS =", "const BROADWAY_EVENT_GRAB_NOTIFY") &&
        append_reference_chunk(joined, reference, "const GDK_SHIFT_MASK", "var useDataUrls") &&
        append_reference_chunk(joined, reference, "function updateForEvent(ev)", "function onMouseMove") &&
        append_reference_chunk(joined, reference, "var unicodeTable =", "function onMouseWheel") &&
        string_append_cstr(joined, string_c_str(script)) >= 0;
    string_free(reference);
    if (!ok) { string_free(joined); return NULL; }
    return joined;
}

static string_t *with_pointer_reference(string_t *script, const char *path)
{
    string_t *reference = read_source(path);
    string_t *joined = string_new_with("var wirePointerEvents = [], surfaces = {}, grab = {surface:null};\n"
        "var realSurfaceWithMouse = 1, lastState = 0, lastTimeStamp = 0, lastX = 0, lastY = 0;\n"
        "function sendInput(command, args) { wirePointerEvents.push([command, ...args]); }\n");
    bool ok = joined && reference &&
        append_reference_chunk(joined, reference, "const BROADWAY_EVENT_ENTER =", "var useDataUrls") &&
        append_reference_chunk(joined, reference, "function getSurfaceId(ev)", "function sendInput") &&
        append_reference_chunk(joined, reference, "function getPositionsFromAbsCoord", "function updateKeyboardStatus") &&
        append_reference_chunk(joined, reference, "function updateForEvent(ev)", "function onMouseOver") &&
        append_reference_chunk(joined, reference, "function cancelEvent(ev)", "function onTouchStart") &&
        string_append_cstr(joined, string_c_str(script)) >= 0;
    string_free(reference);
    if (!ok) { string_free(joined); return NULL; }
    return joined;
}

/* Exercise the maintained browser handler rather than a reimplementation of its gesture decisions. */
int main(int argc, char **argv)
{
    bool viewport = argc == 4 && !strcmp(argv[3], "--viewport");
    bool version = argc == 4 && !strcmp(argv[3], "--version");
    bool layout = argc == 4 && !strcmp(argv[3], "--layout");
    bool transport = argc == 4 && !strcmp(argv[3], "--transport");
    bool clipboard = argc == 4 && !strcmp(argv[3], "--clipboard");
    bool theme = argc == 4 && !strcmp(argv[3], "--theme");
    bool keyboard = (argc == 4 || argc == 5) && !strcmp(argv[3], "--keyboard");
    bool touch = argc == 5 && !strcmp(argv[3], "--touch");
    if (argc != 3 && !viewport && !version && !layout && !transport && !clipboard && !theme && !keyboard && !touch)
        return 2;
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
    if (keyboard && argc == 5 && script) {
        string_t *joined = with_keyboard_reference(script, argv[4]);
        string_free(script);
        script = joined;
    } else if (touch && script) {
        string_t *joined = with_pointer_reference(script, argv[4]);
        string_free(script);
        script = joined;
    }
    const char *begin_marker = keyboard ? "        function createScreenKeyboard() {" :
                               theme ? "        function installTheme() {" :
                               clipboard ? "        function installCopyControl() {" :
                               transport ? "        async function requestSize(state = bridge, route = \"size\") {" :
                               layout ? "        function calculatorSize(main, landscape) {" :
                               version ? "        function viewerUpdateNeeded(revision) {" :
                               viewport ? "        function installCoordinates(remote) {" :
                                          "        function installKeyboardEvents(remote) {";
    const char *end_marker = keyboard ? "\n        function installKeyboardEvents(remote) {" :
                             theme ? "\n        function createScreenKeyboard() {" :
                             clipboard ? "\n        function createScreenKeyboard() {" :
                             transport ? "\n        function sizeMatches(main, target) {" :
                             layout ? "\n        function layoutCalculator() {" :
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
        const char *report_script = theme ?
            "if (!themeCompleted || themeFailure) throw new Error(themeFailure || 'Checks incomplete');"
            "JSON.stringify(testResults)" : clipboard ?
            "if (!clipboardCompleted || clipboardFailure) throw new Error(clipboardFailure || 'Checks incomplete');"
            "JSON.stringify(testResults)" : transport ?
            "if (!transportCompleted || transportFailure) throw new Error(transportFailure || 'Checks incomplete');"
            "JSON.stringify(testResults)" : "JSON.stringify(testResults)";
        result = evaluate(context, report_script, -1);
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
