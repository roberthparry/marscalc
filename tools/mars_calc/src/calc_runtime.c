/**
 * @file calc_runtime.c
 * @brief Own the calculator's GTK input and renderer policies and final display/font-cache teardown.
 *
 * The calculator uses native two-dimensional Cairo rendering by default, avoiding unused GPU-driver
 * initialisation for its controls and skin artwork. Broadway uses its browser input method so text fields
 * request the remote keyboard rather than the host desktop's input service. An explicit GSK_RENDERER override
 * remains available to developers. These operations belong to the main thread, before GTK starts and after its final window
 * and calculation worker have finished, respectively; they never change machine-wide graphics settings.
 */
#include <string.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_gui_internal.h"

/* Match browser text input to Broadway and preserve explicit renderer overrides. */
void calc_gui_prepare_runtime(void)
{
    if (!g_strcmp0(g_getenv("GDK_BACKEND"), "broadway"))
        g_setenv("GTK_IM_MODULE", "broadway", true);
    const char *renderer = g_getenv("GSK_RENDERER");
    if (!renderer || !*renderer) {
        g_setenv("GSK_RENDERER", "cairo", true);
        renderer = "cairo";
    }
    if (!strcmp(renderer, "cairo")) {
        const char *disabled = g_getenv("GDK_DISABLE");
        char *features = g_strconcat(disabled && *disabled ? disabled : "", disabled && *disabled ? "," : "",
                                    "gl,vulkan", NULL);
        g_setenv("GDK_DISABLE", features, true);
        g_free(features);
    }
}

/* Release the standalone process's display connection and the main thread's cached font map. */
void calc_gui_release_runtime(void)
{
    /* Finish queued widget destruction while its display and settings are still available. */
    for (unsigned i = 0; i < 64 && g_main_context_pending(NULL); ++i)
        g_main_context_iteration(NULL, false);
    GdkDisplay *display = gdk_display_get_default();
    if (display && !gdk_display_is_closed(display))
        gdk_display_close(display);
    pango_cairo_font_map_set_default(NULL);
}
