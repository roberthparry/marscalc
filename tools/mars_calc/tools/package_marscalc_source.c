/**
 * @file package_marscalc_source.c
 * @brief Export the calculator and its required native support sources as a self-contained build tree.
 *
 * Explicit source/resource roots and individual shared interfaces define the distribution boundary.
 * The exporter never walks the repository root or copies Git, local guidance, databases or build output.
 * It rejects symlinks, refuses existing destinations, and records a sorted SHA-256 manifest from which
 * the calculator's snapshot identity is derived. Ordinary system-library dependencies remain external.
 */

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "string-t.h"
#include "file-t.h"
#include "format-t.h"

static string_t *copied_paths[8192];
static size_t copied_count;

static bool ensure_directory(const char *path)
{
    file_t *directory = file_new_cstr(path);
    bool ok = directory && (file_exists(directory) || file_create_directory(directory, 0755, true));
    file_free(directory);
    return ok;
}

static bool copy_one(const char *destination_root, const char *source_path, const char *destination_path)
{
    if (copied_count == sizeof(copied_paths) / sizeof(copied_paths[0]))
        return false;
    string_t *path = fmt_string("{root}/{path}", FMT(root, destination_root), FMT(path, destination_path));
    if (!path)
        return false;
    const char *last_slash = strrchr(string_c_str(path), '/');
    string_t *directory = last_slash ? string_substr(path, 0, (size_t)(last_slash - string_c_str(path))) : NULL;
    file_t *source = file_new_cstr(source_path);
    file_t *target = file_new(path);
    bool ok = directory && source && target && ensure_directory(string_c_str(directory)) &&
              file_copy(source, target, false);
    if (ok) {
        copied_paths[copied_count] = string_new_with(destination_path);
        ok = copied_paths[copied_count] != NULL;
        if (ok)
            ++copied_count;
    }
    if (!ok)
        fmt_print("Could not export {path}\n", FMT(path, source_path));
    file_free(source);
    file_free(target);
    string_free(directory);
    string_free(path);
    return ok;
}

static bool supported_file(const char *name)
{
    /* Currency policy is a full-MARS extension and is deliberately outside the numerical source closure. */
    if (!strcmp(name, "src/format/format_currency.c"))
        return false;
    static const char *const extensions[] = {
        ".c", ".css", ".csv", ".def", ".desktop", ".h", ".inc", ".png", ".s", ".supp", ".svg", ".txt", ".wav"
    };
    const char *extension = strrchr(name, '.');
    if (!extension)
        return false;
    /* This fixed thirteen-entry set bounds the per-file check independently of repository size. */
    for (size_t i = 0; i < sizeof(extensions) / sizeof(extensions[0]); ++i)
        if (!strcmp(extension, extensions[i]))
            return true;
    return false;
}

static bool copy_tree(const char *destination_root, const char *relative)
{
    file_t *directory = file_new_cstr(relative);
    if (!directory || !file_open_directory(directory)) {
        file_free(directory);
        return false;
    }
    bool ok = true;
    while (ok) {
        file_info_t *entry = NULL;
        ok = file_read_directory(directory, &entry);
        if (!ok || !entry) {
            file_info_free(entry);
            break;
        }
        const char *name = file_info_name(entry);
        if (name[0] != '.') {
            string_t *path = fmt_string("{relative}/{name}", FMT(relative), FMT(name));
            file_type_t type = file_info_type(entry);
            if (!path || type == FILE_TYPE_SYMLINK)
                ok = false;
            else if (type == FILE_TYPE_DIRECTORY)
                ok = copy_tree(destination_root, string_c_str(path));
            else if (type == FILE_TYPE_REGULAR && supported_file(string_c_str(path)))
                ok = copy_one(destination_root, string_c_str(path), string_c_str(path));
            else if (type != FILE_TYPE_REGULAR)
                ok = false;
            string_free(path);
        }
        file_info_free(entry);
    }
    file_free(directory);
    return ok;
}

static int compare_paths(const void *left, const void *right)
{
    return strcmp(string_c_str(*(string_t *const *)left), string_c_str(*(string_t *const *)right));
}

static bool write_identity(const char *root, const char *version)
{
    qsort(copied_paths, copied_count, sizeof(copied_paths[0]), compare_paths);
    string_t *manifest_path = fmt_string("{root}/SOURCE-SHA256SUMS", FMT(root));
    file_t *manifest = manifest_path ? file_new(manifest_path) : NULL;
    bool ok = manifest && file_open_write(manifest);
    for (size_t i = 0; ok && i < copied_count; ++i) {
        string_t *path = fmt_string("{root}/{relative}", FMT(root), FMT(relative, copied_paths[i]));
        file_t *source = path ? file_new(path) : NULL;
        string_t *digest = source ? file_sha256(source) : NULL;
        string_t *record = digest ? fmt_string("{digest}  {relative}", FMT(digest),
                                               FMT(relative, copied_paths[i])) : NULL;
        ok = record && file_write_line(manifest, record);
        string_free(record);
        string_free(digest);
        file_free(source);
        string_free(path);
    }
    if (manifest && !file_close(manifest))
        ok = false;
    string_t *digest = ok ? file_sha256(manifest) : NULL;
    string_t *identity = digest ? fmt_string("marscalc-{version}-{hash:.12s}\n", FMT(version), FMT(hash, digest)) : NULL;
    string_t *identity_path = fmt_string("{root}/SOURCE-REVISION", FMT(root));
    file_t *identity_file = identity_path ? file_new(identity_path) : NULL;
    ok = identity && identity_file && file_write_all_text(identity_file, identity);
    file_free(identity_file);
    string_free(identity_path);
    string_free(identity);
    string_free(digest);
    file_free(manifest);
    string_free(manifest_path);
    return ok;
}

/* Export only the explicit calculator source closure, then identify the resulting snapshot. */
int main(int argc, char **argv)
{
    if (argc != 3 || !argv[2][0] || strspn(argv[2], "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz.+~-_") !=
                                         strlen(argv[2])) {
        fputs("Usage: package_marscalc_source new-directory version\n", stderr);
        return EXIT_FAILURE;
    }
    file_t *destination = file_new_cstr(argv[1]);
    bool ok = destination && !file_exists(destination) && file_create_directory(destination, 0755, true);
    file_free(destination);
    static const char *const trees[] = {
        "src/array",
        "src/computation",
        "src/diagnostic",
        "src/dictionary",
        "src/format",
        "src/number",
        "src/process",
        "src/qcomplex",
        "src/qfloat",
        "src/string",
        "tools/mars_calc/include",
        "tools/mars_calc/internal",
        "tools/mars_calc/src",
        "tools/mars_calc/data",
        "tools/mars_calc/assets",
        "tools/mars_calc/tools",
        "tools/mars_calc/tests/gui",
        "tools/mars_calc/tests/packaging",
        "tools/mars_lab/assets/skins"
    };
    for (size_t i = 0; ok && i < sizeof(trees) / sizeof(trees[0]); ++i)
        ok = copy_tree(argv[1], trees[i]);
    static const char *const files[] = {
        "LICENSE",
        "docs/images/marscalc/startup-saturn.png",
        "docs/images/marscalc/scientific_stack_saturn.png",
        "docs/images/marscalc/scientific_infix_earth.png",
        "include/array-t.h",
        "include/attributes-t.h",
        "include/computation-t.h",
        "include/diagnostic-t.h",
        "include/dictionary-t.h",
        "include/file-t.h",
        "include/format-t.h",
        "include/number-t.h",
        "include/process-t.h",
        "include/qcomplex-t.h",
        "include/qfloat-t.h",
        "include/string-t.h",
        "src/file/file_directory.c",
        "src/file/file_hash.c",
        "src/file/file_info.c",
        "src/file/file_ops.c",
        "src/file/file_stream.c",
        "src/file/file_text.c",
        "src/file/file_internal.h",
        "src/internal/computation_internal.h",
        "src/internal/format_precision_internal.h",
        "src/internal/format_rational_internal.h",
        "src/internal/number_format_internal.h",
        "src/internal/number_internal.h",
        "src/internal/number_storage_internal.h",
        "src/internal/qcomplex_format_internal.h",
        "src/internal/qfloat_format_internal.h",
        "src/internal/qfloat_internal.h",
        "tools/common/mars_precision.c",
        "tools/common/mars_precision.h",
        "tools/generate_format_colours.c",
        "tools/mars_calc/Makefile",
        "tools/mars_calc/tests/gui/session-bus.conf",
        "tools/mars_lab/assets/css/theme.css",
        "tools/mars_lab/assets/css/skins.css",
        "packaging/number.mk",
        "packaging/marscalc/Makefile",
        "packaging/marscalc/control",
        "packaging/marscalc/copyright",
        "packaging/marscalc/marscalc.1",
        "packaging/marscalc/standalone.mk",
        "packaging/marscalc/README.source",
        "packaging/marscalc/README.github",
        "packaging/marscalc/snap.yaml.in",
        "packaging/marscalc/snap-fonts.conf",
        "packaging/marscalc/snap_launcher.c"
    };
    for (size_t i = 0; ok && i < sizeof(files) / sizeof(files[0]); ++i)
        ok = copy_one(argv[1], files[i], files[i]);
    ok = ok && copy_one(argv[1], "packaging/marscalc/standalone.mk", "Makefile") &&
         copy_one(argv[1], "packaging/marscalc/README.github", "README.md") &&
         copy_one(argv[1], "packaging/marscalc/README.source", "README.txt") &&
         copy_one(argv[1], "packaging/marscalc/copyright", "THIRD_PARTY_NOTICES.md") && write_identity(argv[1], argv[2]);
    for (size_t i = 0; i < copied_count; ++i)
        string_free(copied_paths[i]);
    if (ok)
        fmt_print("Exported {count} calculator source/resource files to {path}\n", FMT(count, copied_count), FMT(path, argv[1]));
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
