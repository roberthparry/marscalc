/**
 * @file snap_launcher.c
 * @brief Native Snap entry point selecting the tested desktop backend and resolving desktop sockets.
 *
 * Snap metadata supplies library, asset and private data paths. This small libc-only launcher preserves an
 * explicitly selected backend, cursor and audio server. The lean runtime defaults to X11 (including Xwayland
 * in a Wayland session) and its bundled Adwaita cursors. A relative Wayland display is resolved against the
 * real per-user runtime directory for explicit backend overrides. It then replaces itself with Marscalc;
 * no interpreter, persistent background process or network service is required.
 */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static bool environment_default(const char *name, const char *fallback)
{
    const char *value = getenv(name);
    return (value && *value) || setenv(name, fallback, 1) == 0;
}

static bool desktop_socket(const char *name, const char *prefix, const char *socket)
{
    char *path = NULL;
    if (asprintf(&path, "%s/run/user/%lu/%s", prefix, (unsigned long)getuid(), socket) < 0)
        return false;
    bool ok = setenv(name, path, 1) == 0;
    free(path);
    return ok;
}

/* Resolve desktop endpoints, then transfer the unchanged argument vector to the native application. */
int main(int argc, char **argv)
{
    (void)argc;
    const char *snap = getenv("SNAP");
    if (!snap || snap[0] != '/') {
        fputs("Marscalc's Snap launcher requires an absolute SNAP directory.\n", stderr);
        return EXIT_FAILURE;
    }
    char *icons = NULL;
    bool ok = asprintf(&icons, "%s/usr/share/icons", snap) >= 0 &&
              environment_default("GDK_BACKEND", "x11") && environment_default("XCURSOR_THEME", "Adwaita") &&
              environment_default("XCURSOR_SIZE", "24") && environment_default("XCURSOR_PATH", icons);
    free(icons);
    const char *wayland = getenv("WAYLAND_DISPLAY");
    ok = ok && (!wayland || !*wayland || *wayland == '/' || desktop_socket("WAYLAND_DISPLAY", "", wayland));
    const char *pulse = getenv("PULSE_SERVER");
    ok = ok && ((pulse && *pulse) || desktop_socket("PULSE_SERVER", "unix:", "pulse/native"));
    char *application = NULL;
    ok = ok && asprintf(&application, "%s/usr/bin/marscalc", snap) >= 0;
    if (ok) {
        argv[0] = application;
        execv(application, argv);
    }
    perror("Cannot start Marscalc");
    free(application);
    return EXIT_FAILURE;
}
