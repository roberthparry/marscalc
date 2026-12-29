/**
 * @file test_calc_runtime.c
 * @brief Check calculator GTK input and renderer preparation without opening a display or a user session.
 *
 * Each fixture selects a process-local backend and input method before calling the same preparation operation
 * as the application. Broadway must replace a host input service; desktop backends and explicit renderers remain intact.
 * The process is disposable and no settings files or application preferences are read or written.
 */
#include <glib.h>
#include <stdbool.h>
#include <stdio.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_application_internal.h"

/* Exercise startup policy before GTK or worker threads can cache an input-method choice. */
int main(void)
{
    static const struct {
        const char *backend, *method, *renderer, *expected_method, *expected_renderer;
    } cases[] = {
        {"broadway", "ibus", "broadway", "broadway", "broadway"},
        {"broadway", NULL, "broadway", "broadway", "broadway"},
        {"broadway", "simple", NULL, "broadway", "cairo"},
        {"wayland", "ibus", "cairo", "ibus", "cairo"},
        {"x11", "xim", "cairo", "xim", "cairo"},
        {NULL, "ibus", "cairo", "ibus", "cairo"},
        {NULL, NULL, NULL, NULL, "cairo"}
    };
    bool ok = true;
    for (size_t i = 0; i < G_N_ELEMENTS(cases); ++i) {
        if (cases[i].backend) g_setenv("GDK_BACKEND", cases[i].backend, true);
        else g_unsetenv("GDK_BACKEND");
        if (cases[i].method) g_setenv("GTK_IM_MODULE", cases[i].method, true);
        else g_unsetenv("GTK_IM_MODULE");
        if (cases[i].renderer) g_setenv("GSK_RENDERER", cases[i].renderer, true);
        else g_unsetenv("GSK_RENDERER");
        g_setenv("GDK_DISABLE", "vulkan", true);
        calc_gui_prepare_runtime();
        bool passed = !g_strcmp0(g_getenv("GTK_IM_MODULE"), cases[i].expected_method) &&
                      !g_strcmp0(g_getenv("GSK_RENDERER"), cases[i].expected_renderer);
        printf("%s: GTK startup backend=%s input=%s renderer=%s\n", passed ? "PASS" : "FAIL",
               cases[i].backend ? cases[i].backend : "automatic",
               cases[i].expected_method ? cases[i].expected_method : "automatic", cases[i].expected_renderer);
        ok = passed && ok;
    }
    return ok ? 0 : 1;
}
