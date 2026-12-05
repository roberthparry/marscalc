/**
 * @file calc_runtime.c
 * @brief Own the standalone calculator's GTK renderer policy and final display/font-cache teardown.
 *
 * The calculator uses native two-dimensional Cairo rendering by default, avoiding unused GPU-driver
 * initialisation for its controls and skin artwork. An explicit GSK_RENDERER override remains available
 * to developers. These operations belong to the main thread, before GTK starts and after its final window
 * and calculation worker have finished, respectively; they never change machine-wide graphics settings.
 */
#include <string.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_gui_internal.h"

/* Choose the lightweight native renderer without replacing an explicit developer override. */
void calc_gui_prepare_runtime(void)
{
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
    GdkDisplay *display = gdk_display_get_default();
    if (display && !gdk_display_is_closed(display))
        gdk_display_close(display);
    pango_cairo_font_map_set_default(NULL);
}
