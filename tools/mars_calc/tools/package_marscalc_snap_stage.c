/**
 * @file package_marscalc_snap_stage.c
 * @brief Stage a lean GTK runtime and package provenance for the calculator Snap.
 *
 * Reads the trusted Ubuntu SDK's resolved dependency listing, excludes libraries supplied by core24, and
 * copies only the selected desktop resources. SDK symlinks are resolved within that SDK; escaping targets
 * and special files are rejected. Native dpkg queries identify exact binary/source package versions and
 * their copyright records. This tool does not download libraries or modify installed packages.
 */
#include <stdlib.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#include "string-t.h"
#define MARS_CALC_RELEASE_INTERNAL_ACCESS
#include "release_marscalc_internal.h"
#define MARS_CALC_SNAP_INTERNAL_ACCESS
#include "package_marscalc_snap_internal.h"

static string_t *join(const char *root, const char *name)
{
    return fmt_string("{root}/{name}", FMT(root), FMT(name, *name == '/' ? name + 1 : name));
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

static bool copy_regular(const char *source, const char *destination)
{
    const char *slash = strrchr(destination, '/');
    string_t *parent = slash ? string_new() : NULL;
    bool ok = parent && string_append_bytes(parent, destination, (size_t)(slash - destination)) >= 0 &&
              directory(string_c_str(parent));
    file_t *from = file_new_cstr(source), *to = file_new_cstr(destination);
    ok = ok && from && to && file_copy(from, to, false) && file_chmod(to, 0644);
    if (!ok)
        fmt_print("Cannot stage {source} as {destination}\n", FMT(source), FMT(destination));
    file_free(from);
    file_free(to);
    string_free(parent);
    return ok;
}

static bool copy_tree(const char *root, const char *source, const char *destination, unsigned depth)
{
    if (depth > 32)
        return false;
    char *resolved = realpath(source, NULL);
    size_t length = strlen(root);
    bool ok = resolved && !strncmp(resolved, root, length) && resolved[length] == '/';
    file_t *from = ok ? file_new_cstr(resolved) : NULL;
    file_info_t *info = from ? file_get_info(from) : NULL;
    file_type_t type = info ? file_info_type(info) : FILE_TYPE_UNKNOWN;
    if (ok && type == FILE_TYPE_REGULAR)
        ok = copy_regular(resolved, destination);
    else if (ok && type == FILE_TYPE_DIRECTORY) {
        ok = directory(destination) && file_open_directory(from);
        while (ok) {
            file_info_t *entry = NULL;
            ok = file_read_directory(from, &entry);
            if (!ok || !entry) {
                file_info_free(entry);
                break;
            }
            const char *name = file_info_name(entry);
            if (strcmp(name, ".") && strcmp(name, "..")) {
                string_t *child = join(resolved, name), *target = join(destination, name);
                ok = child && target && copy_tree(root, string_c_str(child), string_c_str(target), depth + 1);
                string_free(child);
                string_free(target);
            }
            file_info_free(entry);
        }
    } else {
        ok = false;
    }
    file_info_free(info);
    file_free(from);
    free(resolved);
    return ok;
}

static int compare_text(const void *first, const void *last)
{
    return strcmp(string_c_str(*(string_t *const *)first), string_c_str(*(string_t *const *)last));
}

static bool package_records(const char *root, const char *stage, const char *logs,
                            const char *const *paths, size_t count)
{
    string_t *admin = fmt_string("--admindir={root}/var/lib/dpkg", FMT(root));
    string_t *owners_path = join(logs, "runtime-owners.log"), *versions_path = join(logs, "runtime-versions.log");
    const char *arguments[512] = {"dpkg-query", admin ? string_c_str(admin) : "", "--search", NULL};
    bool ok = admin && owners_path && versions_path && count < 500;
    for (size_t i = 0; ok && i < count; ++i)
        arguments[3 + i] = paths[i];
    arguments[3 + count] = NULL;
    ok = ok && release_process_run(NULL, string_c_str(owners_path), arguments);
    string_t *owners = ok ? read_text(string_c_str(owners_path)) : NULL;
    size_t line_count = 0;
    string_t **lines = owners ? string_split(owners, "\n", &line_count) : NULL;
    string_t *packages[512] = {0};
    size_t package_count = 0;
    ok = ok && lines;
    for (size_t i = 0; ok && i < line_count; ++i) {
        const char *line = string_c_str(lines[i]), *separator = strstr(line, ": ");
        if (!*line)
            continue;
        string_t *prefix = string_new();
        ok = separator && prefix && string_append_bytes(prefix, line, (size_t)(separator - line)) >= 0;
        size_t names_count = 0;
        string_t **names = ok ? string_split(prefix, ",", &names_count) : NULL;
        for (size_t j = 0; ok && j < names_count; ++j) {
            string_trim(names[j]);
            const char *name = string_c_str(names[j]);
            ok = package_count < 512 && *name && *name != '-' &&
                 strspn(name, "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789.+:-") == strlen(name);
            if (ok)
                packages[package_count++] = string_clone(names[j]);
            ok = ok && packages[package_count - 1] != NULL;
        }
        string_split_free(names, names_count);
        string_free(prefix);
    }
    if (ok)
        qsort(packages, package_count, sizeof *packages, compare_text);
    const char *query[516] = {"dpkg-query", admin ? string_c_str(admin) : "", "--show",
        "--showformat=${binary:Package}\t${Version}\t${source:Package}\t${source:Version}\n", NULL};
    size_t selected = 0;
    for (size_t i = 0; ok && i < package_count; ++i) {
        if (i && !string_compare(packages[i], packages[i - 1]))
            continue;
        const char *name = string_c_str(packages[i]);
        query[4 + selected++] = name;
        string_t *plain = string_new();
        if (plain && string_append_bytes(plain, name, strcspn(name, ":")) < 0) {
            string_free(plain);
            plain = NULL;
        }
        string_t *source = plain ? fmt_string("{root}/usr/share/doc/{name}/copyright", FMT(root), FMT(name, plain)) : NULL;
        string_t *target = fmt_string("{stage}/usr/share/doc/marscalc/runtime/{name}/copyright", FMT(stage), FMT(name));
        ok = source && target && copy_tree(root, string_c_str(source), string_c_str(target), 0);
        string_free(source);
        string_free(target);
        string_free(plain);
    }
    query[4 + selected] = NULL;
    ok = ok && selected && release_process_run(NULL, string_c_str(versions_path), query);
    string_t *inventory = join(stage, "usr/share/doc/marscalc/RUNTIME-PACKAGES.tsv");
    ok = ok && inventory && copy_regular(string_c_str(versions_path), string_c_str(inventory));
    for (size_t i = 0; i < package_count; ++i)
        string_free(packages[i]);
    string_split_free(lines, line_count);
    string_free(owners);
    string_free(inventory);
    string_free(admin);
    string_free(owners_path);
    string_free(versions_path);
    return ok;
}

/* Add runtime dependencies and desktop data without bringing in the shared GNOME or Mesa runtimes. */
bool calc_snap_stage_runtime(const char *root, const char *base, const char *stage,
                             const char *dependencies, const char *logs)
{
    string_t *listing = read_text(dependencies), *paths[256] = {0}, *owned[272] = {0};
    size_t count = 0, owned_count = 0, line_count = 0;
    const char *ownership[272];
    bool ok = listing && !strstr(string_c_str(listing), "not found");
    string_t **lines = ok ? string_split(listing, "\n", &line_count) : NULL;
    for (size_t i = 0; ok && i < line_count; ++i) {
        const char *arrow = strstr(string_c_str(lines[i]), "=> /");
        if (!arrow)
            continue;
        const char *path = arrow + 3;
        size_t length = strcspn(path, " \t\r");
        ok = count < 252;
        if (ok) {
            paths[count] = string_new();
            ok = paths[count] && string_append_bytes(paths[count], path, length) >= 0;
            if (ok && !strncmp(string_c_str(paths[count]), "/lib/", 5)) {
                string_t *normal = fmt_string("/usr{path}", FMT(path, paths[count]));
                string_free(paths[count]);
                paths[count] = normal;
                ok = normal != NULL;
            }
            ++count;
        }
    }
    static const char *const modules[] = {
        "/usr/lib/x86_64-linux-gnu/libpulse.so.0",
        "/usr/lib/x86_64-linux-gnu/libpulse-mainloop-glib.so.0",
    };
    for (size_t i = 0; ok && i < sizeof modules / sizeof *modules; ++i) {
        paths[count++] = string_new_with(modules[i]);
        ok = paths[count - 1] != NULL;
    }
    if (ok)
        qsort(paths, count, sizeof *paths, compare_text);
    for (size_t i = 0; ok && i < count; ++i) {
        if (i && !string_compare(paths[i], paths[i - 1]))
            continue;
        const char *path = string_c_str(paths[i]);
        string_t *normal = !strncmp(path, "/lib/", 5) ? fmt_string("/usr{path}", FMT(path)) : string_clone(paths[i]);
        string_t *provided = normal ? join(base, string_c_str(normal)) : NULL;
        if (provided && exists(string_c_str(provided))) {
            string_free(provided);
            string_free(normal);
            continue;
        }
        string_t *source = normal ? join(root, string_c_str(normal)) : NULL;
        string_t *target = normal ? join(stage, string_c_str(normal)) : NULL;
        char *resolved = source ? realpath(string_c_str(source), NULL) : NULL;
        size_t length = strlen(root);
        ok = resolved && !strncmp(resolved, root, length) && resolved[length] == '/' && target &&
             copy_regular(resolved, string_c_str(target));
        if (ok) {
            owned[owned_count] = string_new_with(resolved + length);
            ok = owned[owned_count] != NULL;
            ownership[owned_count] = owned[owned_count] ? string_c_str(owned[owned_count]) : NULL;
            ++owned_count;
        }
        free(resolved);
        string_free(source);
        string_free(target);
        string_free(provided);
        string_free(normal);
    }
    static const char *const data[] = {
        "usr/share/icons/Adwaita", "usr/share/fonts/truetype/dejavu", "usr/share/mime",
        "usr/share/X11/xkb", "usr/share/glib-2.0/schemas",
        "usr/lib/x86_64-linux-gnu/gdk-pixbuf-2.0/2.10.0",
        "usr/share/common-licenses",
    };
    for (size_t i = 0; ok && i < sizeof data / sizeof *data; ++i) {
        string_t *source = join(root, data[i]), *target = join(stage, data[i]);
        ok = source && target && copy_tree(root, string_c_str(source), string_c_str(target), 0);
        owned[owned_count] = fmt_string("/{path}", FMT(path, data[i]));
        ok = ok && owned[owned_count] != NULL;
        ownership[owned_count] = owned[owned_count] ? string_c_str(owned[owned_count]) : NULL;
        ++owned_count;
        string_free(source);
        string_free(target);
    }
    ok = ok && package_records(root, stage, logs, ownership, owned_count);
    for (size_t i = 0; i < count; ++i)
        string_free(paths[i]);
    for (size_t i = 0; i < owned_count; ++i)
        string_free(owned[i]);
    string_split_free(lines, line_count);
    string_free(listing);
    return ok;
}
