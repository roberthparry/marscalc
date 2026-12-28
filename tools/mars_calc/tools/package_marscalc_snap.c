/**
 * @file package_marscalc_snap.c
 * @brief Build and verify a calculator-only Snap using native tools and a read-only Ubuntu 24.04 SDK.
 *
 * Exports an allow-listed source snapshot, builds in a disposable namespace, stages the required GTK runtime
 * and packs strict-confinement metadata without Snapcraft or a Python interpreter. Failed work remains for
 * inspection. The coordinator never installs a Snap, changes the host or publishes to a store.
 */
#include <limits.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/utsname.h>
#include <unistd.h>

#include "file-t.h"
#include "format-t.h"
#include "string-t.h"
#define MARS_CALC_RELEASE_INTERNAL_ACCESS
#include "release_marscalc_internal.h"
#define MARS_CALC_SNAP_INTERNAL_ACCESS
#include "package_marscalc_snap_internal.h"

static string_t *texts[4096];
static size_t text_count;
static const char *workspace, *snapshot, *payload, *logs, *sdk, *base;
static const char guest[] = "/tmp/marscalc-snap";
static const char runtime[] = "/snap/marscalc/test";
static const char desktop_filename[] = "org.mars.marscalc.desktop";

static void free_texts(void)
{
    for (size_t i = 0; i < text_count; ++i)
        string_free(texts[i]);
}

static const char *keep(string_t *text)
{
    if (!text || text_count == sizeof texts / sizeof *texts) {
        string_free(text);
        fputs("Cannot allocate calculator Snap paths.\n", stderr);
        exit(EXIT_FAILURE);
    }
    texts[text_count++] = text;
    return string_c_str(text);
}

static const char *join(const char *root, const char *name)
{
    return keep(fmt_string("{root}/{name}", FMT(root), FMT(name)));
}

static const char *setting(const char *name, const char *fallback)
{
    const char *value = getenv(name);
    return value && *value ? value : fallback;
}

static bool exists(const char *path)
{
    file_t *file = file_new_cstr(path);
    bool ok = file && file_exists(file);
    file_free(file);
    return ok;
}

static bool directory(const char *path)
{
    file_t *file = file_new_cstr(path);
    bool ok = file && (file_exists(file) || file_create_directory(file, 0755, true));
    file_free(file);
    return ok;
}

static string_t *read_text(const char *path)
{
    file_t *file = file_new_cstr(path);
    string_t *text = file ? file_read_all_text(file) : NULL;
    file_free(file);
    return text;
}

static bool write_text(const char *path, const string_t *text)
{
    file_t *file = file_new_cstr(path);
    bool ok = file && text && file_write_all_text(file, text);
    file_free(file);
    return ok;
}

static bool copy(const char *source, const char *target)
{
    file_t *from = file_new_cstr(source), *to = file_new_cstr(target);
    bool ok = from && to && file_copy(from, to, false);
    if (!ok)
        fmt_print("Cannot copy Snap resource {source} to {target}\n", FMT(source), FMT(target));
    file_free(from);
    file_free(to);
    return ok;
}

static const char *absolute(const char *path)
{
    char current[PATH_MAX];
    return *path == '/' ? path : getcwd(current, sizeof current) ? join(current, path) : NULL;
}

static bool run(const char *name, const char *const arguments[])
{
    fmt_print("SNAP: {name}\n", FMT(name));
    return release_process_run(NULL, join(logs, name), arguments);
}

static bool isolated(const char *name, const char *const command[])
{
    const char *arguments[128] = {
        "/usr/bin/bwrap", "--unshare-user", "--uid", "0", "--gid", "0", "--die-with-parent",
        "--ro-bind", sdk, "/", "--dev", "/dev", "--proc", "/proc", "--tmpfs", "/tmp",
        "--dir", guest, "--ro-bind", snapshot, join(guest, "source"),
        "--bind", workspace, join(guest, "out"), "--chdir", join(guest, "source"),
        "--clearenv", "--setenv", "PATH", "/usr/bin:/bin", "--setenv", "HOME", "/tmp",
        "--setenv", "LC_ALL", "C.UTF-8", "--setenv", "TMPDIR", "/tmp", NULL
    };
    size_t count = 0;
    while (arguments[count])
        ++count;
    for (size_t i = 0; command[i]; ++i) {
        if (count + 1 >= sizeof arguments / sizeof *arguments)
            return false;
        arguments[count++] = command[i];
    }
    arguments[count] = NULL;
    return run(name, arguments);
}

static bool metadata(const char *version)
{
    bool ok = directory(join(payload, "meta/gui")) && directory(join(payload, "etc/fonts")) &&
              directory(join(payload, "usr/share/doc/marscalc"));
    string_t *yaml = read_text(join(snapshot, "packaging/marscalc/snap.yaml.in"));
    const char *desktop_source = keep(fmt_string("tools/mars_calc/assets/{desktop_filename}", FMT(desktop_filename)));
    const char *desktop_target = keep(fmt_string("meta/gui/{desktop_filename}", FMT(desktop_filename)));
    const char *desktop_declaration = keep(fmt_string("desktop-file-ids: [{desktop_filename}]", FMT(desktop_filename)));
    string_t *desktop = read_text(join(snapshot, desktop_source));
    if (!yaml || !strstr(string_c_str(yaml), desktop_declaration)) {
        fputs("Snap desktop-file-ids must name the staged .desktop file, including its suffix.\n", stderr);
        ok = false;
    }
    ok = ok && yaml && desktop && string_replace(yaml, "@VERSION@", version) >= 0 &&
         string_replace(desktop, "Icon=org.mars.marscalc", "Icon=${SNAP}/meta/gui/icon.svg") >= 0 &&
         write_text(join(payload, "meta/snap.yaml"), yaml) &&
         write_text(join(payload, desktop_target), desktop) &&
         copy(join(snapshot, "tools/mars_calc/assets/org.mars.marscalc.svg"), join(payload, "meta/gui/icon.svg")) &&
         copy(join(snapshot, "packaging/marscalc/snap-fonts.conf"), join(payload, "etc/fonts/fonts.conf")) &&
         copy(join(snapshot, "SOURCE-REVISION"), join(payload, "usr/share/doc/marscalc/SOURCE-REVISION")) &&
         exists(join(payload, "usr/share/doc/marscalc/copyright"));
    string_free(yaml);
    string_free(desktop);
    return ok;
}

static bool runtime_library_layout(const char *merged)
{
    file_t *libraries = file_new_cstr(join(base, "usr/lib/x86_64-linux-gnu"));
    bool ok = directory(merged) && libraries && file_open_directory(libraries);
    while (ok) {
        file_info_t *entry = NULL;
        ok = file_read_directory(libraries, &entry);
        if (!ok || !entry) {
            file_info_free(entry);
            break;
        }
        const char *name = file_info_name(entry);
        if (strcmp(name, ".") && strcmp(name, "..")) {
            const char *target = !strcmp(name, "gdk-pixbuf-2.0") ?
                join(runtime, "usr/lib/x86_64-linux-gnu/gdk-pixbuf-2.0") : join(join(base, "usr/lib/x86_64-linux-gnu"), name);
            file_t *from = file_new_cstr(target), *to = file_new_cstr(join(merged, name));
            ok = from && to && file_create_symlink(from, to);
            file_free(from);
            file_free(to);
        }
        file_info_free(entry);
    }
    file_free(libraries);
    const char *loader = join(merged, "gdk-pixbuf-2.0");
    if (ok && !exists(loader)) {
        file_t *from = file_new_cstr(join(runtime, "usr/lib/x86_64-linux-gnu/gdk-pixbuf-2.0"));
        file_t *to = file_new_cstr(loader);
        ok = from && to && file_create_symlink(from, to);
        file_free(from);
        file_free(to);
    }
    return ok;
}

static bool verify_runtime(void)
{
    const char *merged = join(workspace, "base-libraries");
    if (!runtime_library_layout(merged))
        return false;
    const char *arguments[256] = {
        "/usr/bin/env", keep(fmt_string("PATH={sdk}/usr/bin:/usr/bin:/bin", FMT(sdk))),
        join(sdk, "usr/bin/xvfb-run"), "-a", "-f", join(workspace, "Xauthority"),
        "-s", "-screen 0 1200x1100x24 -nolisten tcp",
        "/usr/bin/bwrap", "--unshare-user", "--uid", "0", "--gid", "0", "--die-with-parent",
        "--ro-bind", base, "/", "--dev", "/dev", "--proc", "/proc", "--tmpfs", "/tmp", "--tmpfs", "/snap",
        "--perms", "0700", "--dir", "/tmp/runtime",
        "--dir", "/snap/marscalc", "--ro-bind", payload, runtime, "--ro-bind", base, base,
        "--ro-bind", merged, "/usr/lib/x86_64-linux-gnu",
        "--bind", "/tmp/.X11-unix", "/tmp/.X11-unix", "--bind", workspace, "/tmp/output",
        "--ro-bind", join(snapshot, "tools/mars_calc/tests/gui/session-bus.conf"), "/tmp/session-bus.conf",
        "--unsetenv", "LOCPATH", "--unsetenv", "GIO_MODULE_DIR", "--unsetenv", "GIO_EXTRA_MODULES",
        "--unsetenv", "GTK_PATH", "--unsetenv", "GTK_EXE_PREFIX", "--unsetenv", "GTK_DATA_PREFIX",
        "--unsetenv", "DBUS_SESSION_BUS_ADDRESS", "--unsetenv", "WAYLAND_DISPLAY",
        "--setenv", "SNAP", runtime, "--setenv", "SNAP_USER_DATA", "/tmp/state",
        "--setenv", "HOME", "/tmp/state", "--setenv", "PATH", "/usr/bin:/bin",
        "--setenv", "XAUTHORITY", "/tmp/output/Xauthority",
        "--setenv", "LC_ALL", "C.UTF-8", "--setenv", "XDG_RUNTIME_DIR", "/tmp/runtime",
        "--setenv", "XDG_CONFIG_HOME", "/tmp/state/.config", "--setenv", "XDG_DATA_HOME", "/tmp/state/.local/share",
        "--setenv", "XDG_CACHE_HOME", "/tmp/state/.cache", "--setenv", "GTK_A11Y", "none",
        "--setenv", "GIO_USE_VFS", "local", "--setenv", "GSETTINGS_BACKEND", "memory",
        "--unsetenv", "GDK_BACKEND", "--unsetenv", "XCURSOR_THEME", "--unsetenv", "XCURSOR_SIZE",
        "--unsetenv", "XCURSOR_PATH", "--setenv", "GSK_RENDERER", "cairo",
        "--setenv", "GDK_DISABLE", "gl,vulkan", "--setenv", "G_DEBUG", "fatal-criticals", NULL
    };
    size_t count = 0;
    while (arguments[count])
        ++count;
    const char *environment[][2] = {
        {"LD_LIBRARY_PATH", keep(fmt_string("{runtime}/usr/lib/x86_64-linux-gnu:"
                                           "{runtime}/usr/lib/x86_64-linux-gnu/pulseaudio", FMT(runtime)))},
        {"MARS_CALCULATOR_ASSETS", join(runtime, "usr/share/mars/calculator")},
        {"XDG_DATA_DIRS", keep(fmt_string("{runtime}/usr/share:/usr/share", FMT(runtime)))},
        {"GSETTINGS_SCHEMA_DIR", join(runtime, "usr/share/glib-2.0/schemas")},
        {"GDK_PIXBUF_MODULE_FILE", join(runtime, "usr/lib/x86_64-linux-gnu/gdk-pixbuf-2.0/2.10.0/loaders.cache")},
        {"FONTCONFIG_FILE", join(runtime, "etc/fonts/fonts.conf")},
    };
    for (size_t i = 0; i < sizeof environment / sizeof *environment; ++i) {
        arguments[count++] = "--setenv";
        arguments[count++] = environment[i][0];
        arguments[count++] = environment[i][1];
    }
    const char *command[] = {"/usr/bin/timeout", "90", "/usr/bin/dbus-run-session", "--config-file",
        "/tmp/session-bus.conf", "--", join(runtime, "usr/bin/marscalc-launch"), "--smoke-test", "/tmp/output/smoke.png", NULL};
    for (size_t i = 0; command[i]; ++i) {
        if (count + 1 >= sizeof arguments / sizeof *arguments)
            return false;
        arguments[count++] = command[i];
    }
    arguments[count] = NULL;
    return run("runtime-smoke.log", arguments);
}

static bool publish_candidate(const char *output, const char *filename, const char *source_name)
{
    const char *candidate = join(workspace, "assets"), *destination = join(output, "assets");
    bool ok = directory(candidate);
    const char *artifacts[] = {filename, source_name};
    string_t *checksums = string_new();
    for (size_t i = 0; ok && i < sizeof artifacts / sizeof *artifacts; ++i) {
        file_t *from = file_new_cstr(join(workspace, artifacts[i])), *to = file_new_cstr(join(candidate, artifacts[i]));
        string_t *hash = from ? file_sha256(from) : NULL;
        string_t *row = hash ? fmt_string("{hash}  {name}\n", FMT(hash), FMT(name, artifacts[i])) : NULL;
        ok = row && checksums && string_append_string(checksums, row) >= 0 && from && to && file_move(from, to, false);
        string_free(row);
        string_free(hash);
        file_free(from);
        file_free(to);
    }
    string_t *validation = string_new_with(
        "Marscalc lean Snap candidate\n\n"
        "Built with the Ubuntu 24.04 GTK runtime; base: core24; architecture: amd64.\n"
        "Includes GTK, numerical libraries, SVG rendering, fonts, icons and PulseAudio clients.\n"
        "No GNOME or Mesa content-runtime dependency is declared.\n\n"
        "Fresh-launch defaults: Saturn; RPN; 97 digits / 320 bits; Stack enabled.\n"
        "Compact full keypad: 830 x 942 logical pixels. Saved settings take precedence.\n\n"
        "Built the calculator, catalogue generator, source exporter and distribution tools\n"
        "from the standalone source tree. The Make target also runs release-tool\n"
        "preflight/failure checks on the build host, where Bubblewrap is required.\n\n"
        "Passed: Snap metadata skeleton validation; calculator GUI smoke test using only\n"
        "the staged runtime and core24, including all 14 skins and saved-session checks.\n"
        "A separate native GUI fixture resizes, closes and reopens with settings below\n"
        "an unreadable ancestor, preserving its calculation and window dimensions.\n"
        "Native Help checks cover practice formulas and grouped keypad sequences in RPN/Infix\n"
        "and DEG/RAD, the interactive lessons, all skins and Help/About ownership.\n"
        "Native display checks include real mouse-wheel events over stack labels, values and\n"
        "the right-hand gutter on Ubuntu 24.04, plus independent Ans and Shift-wheel scrolling.\n"
        "This check uses a private X11 display and reproduces the declared filesystem layouts.\n"
        "It is not a snapd/AppArmor confinement, Wayland or desktop audio-playback test.\n"
        "The package has not been installed or published. Grade: devel; confinement: strict.\n\n"
        "The launcher defaults to X11, using Xwayland on a Wayland desktop, with bundled\n"
        "Adwaita cursors at 24 pixels. Explicit backend and cursor overrides are retained.\n"
        "Exact bundled binary/source package versions: usr/share/doc/marscalc/RUNTIME-PACKAGES.tsv.\n"
        "Individual copyright records: usr/share/doc/marscalc/runtime/.\n"
        "The companion source archive contains calculator/support sources and build tooling;\n"
        "Ubuntu library sources are separate and identified by the package inventory.\n");
    string_t *install = fmt_string(
        "Local unsigned Snap candidate\n\n"
        "Install for testing: sudo snap install --dangerous ./{filename}\n"
        "Launch: snap run marscalc\nRemove: sudo snap remove marscalc\n\n"
        "Fresh-launch defaults: Saturn; RPN; 97 digits / 320 bits; Stack enabled.\n"
        "The initial 830 x 942 window shows the full keypad. Saved settings take precedence.\n\n"
        "core24 is the only shared runtime required. The calculator works without network access.\n"
        "The tested desktop backend is X11 (Xwayland in a Wayland session).\n"
        "Snap preferences/session use ~/snap/marscalc/current/.config/marscalc/.\n"
        "These are separate from an existing native installation.\n"
        "Nothing is submitted to the Snap Store by the build target.\n", FMT(filename));
    string_t *marker = string_new_with("MARS calculator Snap artifacts\n");
    ok = ok && write_text(join(candidate, "SHA256SUMS"), checksums) &&
         write_text(join(candidate, "VALIDATION.txt"), validation) && write_text(join(candidate, "INSTALL.txt"), install) &&
         write_text(join(candidate, ".marscalc-snap-artifacts"), marker) &&
         copy(join(payload, "usr/share/doc/marscalc/RUNTIME-PACKAGES.tsv"), join(candidate, "RUNTIME-PACKAGES.tsv"));
    const char *documents[] = {"INSTALL.txt", "VALIDATION.txt", "RUNTIME-PACKAGES.tsv"};
    for (size_t i = 0; ok && i < sizeof documents / sizeof *documents; ++i) {
        file_t *file = file_new_cstr(join(candidate, documents[i]));
        string_t *hash = file ? file_sha256(file) : NULL;
        string_t *row = hash ? fmt_string("{hash}  {name}\n", FMT(hash), FMT(name, documents[i])) : NULL;
        ok = row && string_append_string(checksums, row) >= 0;
        string_free(row);
        string_free(hash);
        file_free(file);
    }
    ok = ok && write_text(join(candidate, "SHA256SUMS"), checksums);
    bool previous = exists(destination);
    const char *backup = join(workspace, "previous-assets");
    if (ok && previous) {
        file_t *from = file_new_cstr(destination), *to = file_new_cstr(backup);
        ok = exists(join(destination, ".marscalc-snap-artifacts")) && from && to && file_move(from, to, false);
        file_free(from);
        file_free(to);
    }
    if (ok) {
        file_t *from = file_new_cstr(candidate), *to = file_new_cstr(destination);
        ok = from && to && file_move(from, to, false);
        file_free(from);
        file_free(to);
        if (!ok && previous) {
            from = file_new_cstr(backup);
            to = file_new_cstr(destination);
            bool restored = from && to && file_move(from, to, false);
            if (!restored)
                fmt_print("Previous Snap artifacts remain at {backup}\n", FMT(backup));
            file_free(from);
            file_free(to);
        }
    }
    string_free(checksums);
    string_free(validation);
    string_free(install);
    string_free(marker);
    return ok;
}

/* Export, build, validate and pack a local candidate; store publication is deliberately separate. */
int main(int argc, char **argv)
{
    atexit(free_texts);
    const char *version = setting("CALC_SNAP_VERSION", "0.1.0-snap");
    bool check = argc == 2 && !strcmp(argv[1], "--check");
    if ((argc != 1 && !check) || !*version || strlen(version) > 32 || *version == '-' ||
        strspn(version, "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz.+~_-") != strlen(version)) {
        fputs("Usage: package_marscalc_snap [--check]; set CALC_SNAP_VERSION to a valid Snap version.\n", stderr);
        return EXIT_FAILURE;
    }
    char *resolved_sdk = realpath(setting("CALC_SNAP_ROOT", "third_party/marscalc-release-work.tmp/ubuntu24"), NULL);
    char *resolved_base = realpath(setting("CALC_SNAP_BASE", "/snap/core24/current"), NULL);
    if (!resolved_sdk || !resolved_base || !strcmp(resolved_sdk, "/") || !strcmp(resolved_base, "/")) {
        free(resolved_sdk);
        free(resolved_base);
        fputs("Snap preparation needs a disposable Ubuntu 24.04 SDK and a mounted core24 base.\n", stderr);
        return EXIT_FAILURE;
    }
    sdk = keep(string_new_with(resolved_sdk));
    base = keep(string_new_with(resolved_base));
    free(resolved_sdk);
    free(resolved_base);
    string_t *os = read_text(join(sdk, "usr/lib/os-release")), *base_meta = read_text(join(base, "meta/snap.yaml"));
    struct utsname machine;
    bool ok = os && strstr(string_c_str(os), "VERSION_ID=\"24.04\"") && base_meta &&
              strstr(string_c_str(base_meta), "name: core24\n") && !uname(&machine) && !strcmp(machine.machine, "x86_64") &&
              !access("/usr/bin/bwrap", X_OK) && !access("/usr/bin/snap", X_OK) &&
              exists(join(sdk, "usr/bin/gcc")) && exists(join(sdk, "usr/bin/xvfb-run"));
    string_free(os);
    string_free(base_meta);
    if (!ok || check) {
        fmt_print("Snap prerequisites: {state}\n", FMT(state, ok ? "ready" : "unavailable"));
        return ok ? EXIT_SUCCESS : EXIT_FAILURE;
    }
    const char *output = absolute(setting("CALC_SNAP_DIR", "build/packages/marscalc-snap"));
    if (!output || !directory(output) || !release_process_init())
        return EXIT_FAILURE;
    int lock = release_process_lock(join(output, ".marscalc-snap.lock"));
    if (lock < 0) {
        fputs("Another Snap build owns this output directory.\n", stderr);
        return EXIT_FAILURE;
    }
    string_t *parent = string_new_with(output);
    file_t *temporary = file_create_temp_directory(parent);
    workspace = temporary ? keep(string_new_with(file_path(temporary))) : NULL;
    file_free(temporary);
    string_free(parent);
    if (!workspace) {
        close(lock);
        return EXIT_FAILURE;
    }
    snapshot = join(workspace, "source");
    payload = join(workspace, "payload");
    logs = join(workspace, "logs");
    const char *exporter = absolute(setting("CALC_SNAP_EXPORTER", "build/release/tools/package_marscalc_source"));
    const char *export[] = {exporter, snapshot, version, NULL};
    ok = directory(logs) && exporter && run("source-export.log", export);
    const char *build[] = {
        "make", "-j2", "install-marscalc", "CALC_LINK=static", "CALC_PHONE_SERVER=0",
        "/tmp/marscalc-snap/out/library/tools/package_marscalc_source",
        "/tmp/marscalc-snap/out/library/tools/package_marscalc_snap",
        "/tmp/marscalc-snap/out/library/tools/release_marscalc",
        "/tmp/marscalc-snap/out/library/tools/test_release_marscalc",
        "/tmp/marscalc-snap/out/calculator/generate_calc_functions",
        "PREFIX=/usr", "DATADIR=/usr/share",
        "BUILD_DIR=/tmp/marscalc-snap/out/library", "CALC_BUILD_DIR=/tmp/marscalc-snap/out/calculator",
        "DESTDIR=/tmp/marscalc-snap/out/payload", "CALC_BUILD_ASSETS=/usr/share/mars/calculator",
        "RELEASE_OPT_FLAGS=-O2 -fstack-protector-strong -D_FORTIFY_SOURCE=2", "LDFLAGS=-Wl,-z,relro,-z,now -pie", NULL
    };
    const char *launcher[] = {
        "gcc", "-std=gnu17", "-D_GNU_SOURCE", "-Wall", "-Wextra", "-Werror", "-O2", "-fstack-protector-strong",
        "-D_FORTIFY_SOURCE=2", "-Wl,-z,relro,-z,now", "-pie", "packaging/marscalc/snap_launcher.c",
        "-o", "/tmp/marscalc-snap/out/payload/usr/bin/marscalc-launch", NULL
    };
    const char *strip[] = {"strip", "--strip-unneeded", "/tmp/marscalc-snap/out/payload/usr/bin/marscalc",
                           "/tmp/marscalc-snap/out/payload/usr/bin/marscalc-launch", NULL};
    const char *dependencies[] = {"ldd", "/tmp/marscalc-snap/out/payload/usr/bin/marscalc",
        "/usr/lib/x86_64-linux-gnu/gdk-pixbuf-2.0/2.10.0/loaders/libpixbufloader-svg.so",
        "/usr/lib/x86_64-linux-gnu/libpulse.so.0", "/usr/lib/x86_64-linux-gnu/libpulse-mainloop-glib.so.0", NULL};
    ok = ok && isolated("build.log", build) && isolated("launcher.log", launcher) && isolated("strip.log", strip) &&
         isolated("dependencies.log", dependencies) &&
         calc_snap_stage_runtime(sdk, base, payload, join(logs, "dependencies.log"), logs) && metadata(version);
    const char *private_storage[] = {
        "make", "-j1", "test_calculator_gui_private_storage", "PREFIX=/usr", "DATADIR=/usr/share",
        "BUILD_DIR=/tmp/marscalc-snap/out/library", "CALC_BUILD_DIR=/tmp/marscalc-snap/out/calculator",
        "CALC_BUILD_ASSETS=/usr/share/mars/calculator",
        "MARS_CALCULATOR_ASSETS=/tmp/marscalc-snap/out/payload/usr/share/mars/calculator",
        "RELEASE_OPT_FLAGS=-O2 -fstack-protector-strong -D_FORTIFY_SOURCE=2", "LDFLAGS=-Wl,-z,relro,-z,now -pie", NULL
    };
    const char *skeleton[] = {"/usr/bin/snap", "pack", "--check-skeleton", payload, NULL};
    const char *help_gui[] = {
        "make", "-j1", "test_calculator_gui_help", "test_calculator_gui_display", "PREFIX=/usr", "DATADIR=/usr/share",
        "BUILD_DIR=/tmp/marscalc-snap/out/library", "CALC_BUILD_DIR=/tmp/marscalc-snap/out/calculator",
        "CALC_BUILD_ASSETS=/usr/share/mars/calculator",
        "MARS_CALCULATOR_ASSETS=/tmp/marscalc-snap/out/payload/usr/share/mars/calculator",
        "RELEASE_OPT_FLAGS=-O2 -fstack-protector-strong -D_FORTIFY_SOURCE=2", "LDFLAGS=-Wl,-z,relro,-z,now -pie", NULL
    };
    ok = ok && isolated("private-storage-gui.log", private_storage) && isolated("help-gui.log", help_gui) &&
         run("metadata.log", skeleton) && verify_runtime();
    const char *filename = keep(fmt_string("marscalc_{version}_amd64.snap", FMT(version)));
    const char *pack[] = {"/usr/bin/snap", "pack", "--compression=xz", payload, workspace, NULL};
    ok = ok && run("pack.log", pack);
    const char *source_name = keep(fmt_string("marscalc-{version}-source.tar.xz", FMT(version)));
    const char *archive[] = {"tar", "--sort=name", "--owner=0", "--group=0", "--numeric-owner", "-cJf",
        join(workspace, source_name), "-C", workspace, "source", NULL};
    ok = ok && run("source-archive.log", archive);
    ok = ok && publish_candidate(output, filename, source_name);
    fmt_print("Snap {state}: {output}\nBuild work and validation logs: {workspace}\nNothing was installed or published.\n",
              FMT(state, ok ? "prepared" : "preparation failed"), FMT(output, join(output, "assets")), FMT(workspace));
    close(lock);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
