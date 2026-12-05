/**
 * @file calc_desktop.c
 * @brief Publish the selected calculator skin through the user's existing desktop launcher.
 *
 * Ubuntu's dock reads the launcher's Icon key instead of the window's in-memory icon. A stable themed
 * icon name preserves the running application's identity when a skin changes. Atomic file-module replacements
 * publish the SVG before a revision marker notifies desktop caches; the icon-theme directory timestamp
 * invalidates cached drawings. A lock serialises calculator instances. Previous generated SVGs are removed
 * during migration rather than retained as a skin history. Explicit data roots and launcher templates isolate
 * GUI regression fixtures.
 */
#include <gio/gdesktopappinfo.h>
#include <stdlib.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_gui_internal.h"

static string_t *calc_desktop_read(file_t *file)
{
    if (!file || !file_open_read(file))
        return NULL;
    string_t *text = string_new();
    bool ok = text != NULL;
    char bytes[1024];
    while (ok) {
        size_t count = 0;
        ok = file_read(file, bytes, sizeof bytes, &count);
        if (!ok || !count)
            break;
        ok = string_byte_length(text) + count <= 65536 && string_append_bytes(text, bytes, count) >= 0;
    }
    ok = file_close(file) && ok;
    if (!ok) {
        string_free(text);
        text = NULL;
    }
    return text;
}

static bool calc_desktop_write(file_t *destination, const string_t *text)
{
    string_t *existing = calc_desktop_read(destination);
    bool same = existing && string_byte_length(existing) == string_byte_length(text) &&
                !memcmp(string_c_str(existing), string_c_str(text), string_byte_length(text));
    string_free(existing);
    if (same)
        return true;
    const char *path = file_path(destination);
    const char *slash = strrchr(path, '/');
    string_t *parent = slash ? string_new() : NULL;
    if (parent && string_append_bytes(parent, path, (size_t)(slash - path)) < 0) {
        string_free(parent);
        parent = NULL;
    }
    file_t *directory = parent ? file_new(parent) : NULL;
    bool ok = directory && file_create_directory(directory, 0755, true);
    file_t *stage = ok ? file_create_temp_directory(parent) : NULL;
    string_t *temporary = stage ? fmt_string("{directory}/value", FMT(directory, file_path(stage))) : NULL;
    file_t *output = temporary ? file_new(temporary) : NULL;
    ok = output && file_open(output, FILE_MODE_CREATE_NEW, FILE_ACCESS_WRITE);
    size_t written = 0;
    while (ok && written < string_byte_length(text)) {
        size_t count = 0;
        ok = file_write(output, string_c_str(text) + written, string_byte_length(text) - written, &count) && count > 0;
        written += count;
    }
    ok = ok && file_sync(output, false);
    if (output)
        ok = file_close(output) && ok;
    if (ok)
        ok = file_chmod(output, 0644) && file_move(output, destination, true);
    if (output && !ok)
        file_delete(output);
    if (stage)
        file_remove_directory(stage);
    file_free(output);
    string_free(temporary);
    file_free(stage);
    file_free(directory);
    string_free(parent);
    return ok;
}

static string_t *calc_desktop_root(void)
{
    const char *root = getenv("XDG_DATA_HOME");
    if (root && *root == '/')
        return string_new_with(root);
    root = getenv("HOME");
    return root && *root == '/' ? fmt_string("{root}/.local/share", FMT(root)) : NULL;
}

static bool calc_desktop_owned_icon(const string_t *directory, const char *path)
{
    size_t length = string_byte_length(directory);
    if (!path || strncmp(path, string_c_str(directory), length) || path[length] != '/' ||
        strlen(path + length + 1) != 68 || strcmp(path + length + 65, ".svg"))
        return false;
    for (unsigned i = 1; i <= 64; ++i) {
        unsigned char byte = (unsigned char)path[length + i];
        if (!((byte >= '0' && byte <= '9') || (byte >= 'a' && byte <= 'f')))
            return false;
    }
    return true;
}

static bool calc_desktop_refresh_theme(file_t *theme)
{
    file_info_t *info = file_get_info(theme);
    int64_t accessed = 0, written = 0;
    long access_nanoseconds = 0, write_nanoseconds = 0;
    bool ok = info && file_info_last_access_time(info, &accessed, &access_nanoseconds) &&
              file_info_last_write_time(info, &written, &write_nanoseconds);
    int64_t now = g_get_real_time() / G_USEC_PER_SEC;

    /* Desktop theme caches compare whole seconds, including rapid successive skin changes. */
    if (ok)
        ok = file_set_times(theme, accessed, access_nanoseconds, now > written ? now : written + 1, 0);
    file_info_free(info);
    return ok;
}

static bool calc_desktop_publish_locked(file_t *desktop, file_t *source, const string_t *root,
                                        const string_t *directory, const string_t *svg)
{
    string_t *text = calc_desktop_read(file_exists(desktop) ? desktop : source);
    GKeyFile *entry = g_key_file_new();
    bool ok = text && g_key_file_load_from_data(entry, string_c_str(text), string_byte_length(text),
                                               G_KEY_FILE_KEEP_COMMENTS | G_KEY_FILE_KEEP_TRANSLATIONS, NULL);
    char *previous = ok ? g_key_file_get_string(entry, "Desktop Entry", "Icon", NULL) : NULL;
    char *hash = g_compute_checksum_for_data(G_CHECKSUM_SHA256, (const guchar *)string_c_str(svg), string_byte_length(svg));
    string_t *theme_path = fmt_string("{root}/icons/hicolor", FMT(root));
    file_t *theme = theme_path ? file_new(theme_path) : NULL;
    string_t *path = theme_path ? fmt_string("{theme_path}/scalable/apps/org.mars.marscalc.svg", FMT(theme_path)) : NULL;
    file_t *icon = path ? file_new(path) : NULL;
    string_t *previous_svg = icon ? calc_desktop_read(icon) : NULL;
    bool changed = !previous_svg || string_compare(previous_svg, svg);
    bool created = icon && !file_exists(icon);
    ok = ok && hash && icon && theme && calc_desktop_write(icon, svg) &&
         (!changed || calc_desktop_refresh_theme(theme));
    if (ok) {
        g_key_file_set_string(entry, "Desktop Entry", "Icon", "org.mars.marscalc");
        g_key_file_set_string(entry, "Desktop Entry", "X-Marscalc-Icon-Revision", hash);
        char *serialized = g_key_file_to_data(entry, NULL, NULL);
        string_t *updated = serialized ? string_new_with(serialized) : NULL;
        ok = updated && calc_desktop_write(desktop, updated);
        string_free(updated);
        g_free(serialized);
    }
    if (ok && previous && strcmp(previous, string_c_str(path)) && calc_desktop_owned_icon(directory, previous)) {
        string_t *old_path = string_new_with(previous);
        file_t *old_icon = old_path ? file_new(old_path) : NULL;
        ok = old_icon && file_delete(old_icon);
        file_free(old_icon);
        string_free(old_path);
    } else if (!ok && created)
        file_delete(icon);
    file_free(icon);
    string_free(path);
    file_free(theme);
    string_free(theme_path);
    string_free(previous_svg);
    g_free(hash);
    g_free(previous);
    g_key_file_unref(entry);
    string_free(text);
    return ok;
}

/* Override only this application's launcher icon; the user's global icon theme and pinned identity are untouched. */
bool calc_desktop_icon_publish(const string_t *svg, const string_t *data_root, const string_t *launcher_template)
{
    if (!svg || !string_byte_length(svg) || string_byte_length(svg) > 65536)
        return false;
    string_t *root = data_root ? string_clone(data_root) : calc_desktop_root();
    if (!root || string_c_str(root)[0] != '/') {
        string_free(root);
        return false;
    }
    string_t *desktop_path = fmt_string("{root}/applications/org.mars.marscalc.desktop", FMT(root));
    file_t *desktop = desktop_path ? file_new(desktop_path) : NULL;
    GDesktopAppInfo *registered = !launcher_template ? g_desktop_app_info_new("org.mars.marscalc.desktop") : NULL;
    const char *template_path = launcher_template ? string_c_str(launcher_template) :
                                registered ? g_desktop_app_info_get_filename(registered) : NULL;
    string_t *source_path = template_path ? string_new_with(template_path) : NULL;
    file_t *source = source_path ? file_new(source_path) : NULL;
    bool installed = desktop && (file_exists(desktop) || source);
    string_t *directory = installed ? fmt_string("{root}/marscalc/icons", FMT(root)) : NULL;
    file_t *folder = directory ? file_new(directory) : NULL;
    string_t *lock_path = directory ? fmt_string("{directory}/.lock", FMT(directory)) : NULL;
    file_t *lock = lock_path ? file_new(lock_path) : NULL;
    bool ok = desktop && (!template_path || source) &&
              (!installed || (folder && lock && file_create_directory(folder, 0700, true) &&
                              file_open(lock, FILE_MODE_OPEN_OR_CREATE, FILE_ACCESS_READ_WRITE) &&
                              file_lock(lock, true, true) && calc_desktop_publish_locked(desktop, source, root, directory, svg)));
    if (lock)
        ok = file_close(lock) && ok;
    file_free(lock);
    string_free(lock_path);
    file_free(folder);
    string_free(directory);
    file_free(source);
    string_free(source_path);
    g_clear_object(&registered);
    file_free(desktop);
    string_free(desktop_path);
    string_free(root);
    return ok;
}
