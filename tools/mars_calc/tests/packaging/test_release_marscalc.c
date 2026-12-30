/**
 * @file test_release_marscalc.c
 * @brief Exercise calculator release preflight and failure preservation through the public command line.
 *
 * Uses private filesystem fixtures rather than distribution installations. Minimal os-release documents and
 * tool placeholders describe the two SDK roots without running them. A deliberately failing exporter and a
 * held workspace lock prove that unsuccessful preparation cannot replace the preceding release. No test
 * database, numerical baseline, host package or desktop session is accessed.
 */
#include <fcntl.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/wait.h>
#include <unistd.h>

#include "file-t.h"
#include "format-t.h"
#include "string-t.h"
#define MARS_CALC_RELEASE_INTERNAL_ACCESS
#include "release_marscalc_internal.h"

static string_t *path(const char *root, const char *name)
{
    return fmt_string("{root}/{name}", FMT(root), FMT(name));
}

static bool mkdir_at(const char *root, const char *name)
{
    string_t *name_text = path(root, name);
    file_t *file = name_text ? file_new(name_text) : NULL;
    bool ok = file && file_create_directory(file, 0700, true);
    file_free(file); string_free(name_text);
    return ok;
}

static bool write_at(const char *root, const char *name, const char *contents)
{
    string_t *name_text = path(root, name), *text = string_new_with(contents);
    file_t *file = name_text ? file_new(name_text) : NULL;
    bool ok = file && text && file_write_all_text(file, text);
    file_free(file); string_free(text); string_free(name_text);
    return ok;
}

static bool fake_root(const char *root, const char *version)
{
    string_t *record = fmt_string("ID=ubuntu\nVERSION_ID=\"{version}\"\n", FMT(version));
    bool ok = record && mkdir_at(root, "etc") && mkdir_at(root, "usr/bin") && mkdir_at(root, "usr/lib") &&
              write_at(root, "usr/lib/os-release", string_c_str(record));
    string_t *os_link = path(root, "etc/os-release");
    ok = ok && os_link && !symlink("../usr/lib/os-release", string_c_str(os_link));
    string_free(os_link);
    const char *tools[] = {"gcc", "make", "dpkg-deb", "lintian", "xvfb-run"};
    for (size_t i = 0; ok && i < sizeof tools / sizeof *tools; ++i) {
        string_t *name = fmt_string("usr/bin/{name}", FMT(name, tools[i]));
        ok = name && write_at(root, string_c_str(name), "");
        string_free(name);
    }
    string_free(record);
    return ok;
}

static int run(const char *tool, const char *root, const char *root24, const char *root26,
               const char *version, bool check, bool bad_sdk, bool installed)
{
    string_t *output = path(root, "candidate"), *work = path(root, "work"), *log = path(root, "command.log");
    if (!output || !work || !log) return -1;
    pid_t child = fork();
    if (!child) {
        int descriptor = open(string_c_str(log), O_WRONLY | O_CREAT | O_TRUNC, 0600);
        if (descriptor < 0 || dup2(descriptor, STDOUT_FILENO) < 0 || dup2(descriptor, STDERR_FILENO) < 0) _exit(126);
        close(descriptor);
        setenv("CALC_RELEASE_VERSION", version, 1);
        setenv("CALC_RELEASE_REVISION", "1", 1);
        setenv("CALC_RELEASE_EPOCH", "0", 1);
        setenv("CALC_RELEASE_JOBS", "2", 1);
        setenv("CALC_RELEASE_DIR", string_c_str(output), 1);
        setenv("CALC_RELEASE_WORK", string_c_str(work), 1);
        setenv("CALC_RELEASE_24_ROOT", root24, 1);
        setenv("CALC_RELEASE_26_ROOT", root26, 1);
        setenv("CALC_RELEASE_26_BUILD_ROOT", bad_sdk ? root24 : root26, 1);
        setenv("CALC_RELEASE_EXPORTER", "/bin/false", 1);
        if (installed) execl(tool, tool, "--installed", "24", "0.1.0", "1", "fixture", (char *)NULL);
        else if (check) execl(tool, tool, "--check", (char *)NULL);
        else execl(tool, tool, (char *)NULL);
        _exit(127);
    }
    int status = 0;
    bool ok = child > 0 && waitpid(child, &status, 0) == child && WIFEXITED(status);
    string_free(output); string_free(work); string_free(log);
    return ok ? WEXITSTATUS(status) : -1;
}

static bool unchanged(const char *root)
{
    string_t *name = path(root, "candidate/previous.txt");
    file_t *file = name ? file_new(name) : NULL;
    string_t *text = file ? file_read_all_text(file) : NULL;
    bool ok = text && !strcmp(string_c_str(text), "keep this release\n");
    string_free(text); file_free(file); string_free(name);
    return ok;
}

static bool remove_tree(const char *root)
{
    file_t *file = file_new_cstr(root);
    bool ok = file && file_open_directory(file);
    while (ok) {
        file_info_t *entry = NULL;
        ok = file_read_directory(file, &entry);
        if (!ok || !entry) { file_info_free(entry); break; }
        const char *name = file_info_name(entry);
        if (strcmp(name, ".") && strcmp(name, "..")) {
            string_t *child = path(root, name);
            file_t *child_file = child ? file_new(child) : NULL;
            ok = child && child_file && (file_info_type(entry) == FILE_TYPE_DIRECTORY ?
                 remove_tree(string_c_str(child)) : file_delete(child_file));
            file_free(child_file); string_free(child);
        }
        file_info_free(entry);
    }
    if (file && !file_close(file)) ok = false;
    ok = ok && file_remove_directory(file);
    file_free(file);
    return ok;
}

static bool check(bool condition, const char *name)
{
    fmt_print("{result}: {name}\n", FMT(result, condition ? "PASS" : "FAIL"), FMT(name));
    return condition;
}

static bool test_phase_environment(const char *root)
{
    const char *previous = getenv("MAKEOVERRIDES");
    char *saved = previous ? strdup(previous) : NULL;
    bool ready = !previous || saved;
    string_t *log = path(root, "phase.log"), *lock_path = path(root, "phase.lock");
    int lock = ready && lock_path ? release_process_lock(string_c_str(lock_path)) : -1;
    char descriptor[32];
    snprintf(descriptor, sizeof descriptor, "%d", lock);
    const char *arguments[] = {"/bin/sh", "-c",
        "test -z \"${MAKEOVERRIDES+x}\" && test \"$PWD\" = \"$1\" && "
        "test ! -e /proc/self/fd/\"$2\" && printf stdout && printf stderr >&2", "phase", root, descriptor, NULL};
    bool ok = ready && log && lock >= 0 && !setenv("MAKEOVERRIDES", "parent-value", 1) &&
              release_process_init() && release_process_run(root, string_c_str(log), arguments);
    const char *retained = getenv("MAKEOVERRIDES");
    ok = retained && !strcmp(retained, "parent-value") && ok;
    file_t *file = log ? file_new(log) : NULL;
    string_t *contents = file ? file_read_all_text(file) : NULL;
    ok = contents && !strcmp(string_c_str(contents), "stdoutstderr") && ok;
    bool restored = saved ? !setenv("MAKEOVERRIDES", saved, 1) : ready && !unsetenv("MAKEOVERRIDES");
    if (lock >= 0) close(lock);
    string_free(contents); file_free(file); string_free(lock_path); string_free(log); free(saved);
    return check(ok && restored, "Release phases isolate their environment, directory, locks and merged output");
}

/* Check only temporary fixtures and the release command's observable failure contract. */
int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    string_t *parent = string_new_with("/tmp");
    file_t *fixture = parent ? file_create_temp_directory(parent) : NULL;
    string_free(parent);
    if (!fixture) return 1;
    const char *root = file_path(fixture);
    string_t *root24 = path(root, "Ubuntu 24 SDK"), *root26 = path(root, "Ubuntu 26 SDK");
    bool ok = root24 && root26 && fake_root(string_c_str(root24), "24.04") &&
              fake_root(string_c_str(root26), "26.04") && mkdir_at(root, "candidate/assets") &&
              mkdir_at(root, "work") && write_at(root, "candidate/assets/SHA256SUMS", "fixture\n") &&
              write_at(root, "candidate/PUBLISHING.txt", "fixture\n") &&
              write_at(root, "candidate/previous.txt", "keep this release\n");
    if (ok) {
        ok = test_phase_environment(root) && ok;
        const char *r24 = string_c_str(root24), *r26 = string_c_str(root26);
        ok = check(run(argv[1], root, r24, r26, "0.1.0", true, false, false) == 0 && unchanged(root),
                   "Preflight accepts root paths containing spaces without changing the release") && ok;
        ok = check(run(argv[1], root, r24, r26, "../invalid", true, false, false) > 0 && unchanged(root),
                   "Invalid release versions cannot change the preceding candidate") && ok;
        ok = check(run(argv[1], root, "/", r26, "0.1.0", true, false, false) > 0 && unchanged(root),
                   "The host root cannot be selected for package installation") && ok;
        ok = check(run(argv[1], root, r24, r26, "0.1.0", true, true, false) > 0 && unchanged(root),
                   "A mismatched Ubuntu SDK is rejected before building") && ok;
        ok = check(run(argv[1], root, r24, r26, "0.1.0", false, false, true) > 0 && unchanged(root),
                   "The installed-package route refuses ordinary host execution") && ok;
        ok = check(run(argv[1], root, r24, r26, "0.1.0", false, false, false) > 0 && unchanged(root),
                   "Exporter failure retains the preceding release and diagnostic work") && ok;
        string_t *lock_path = path(root, "work/.marscalc-release.lock");
        int lock = lock_path ? open(string_c_str(lock_path), O_WRONLY | O_CREAT | O_CLOEXEC, 0600) : -1;
        bool locked = lock >= 0 && !flock(lock, LOCK_EX | LOCK_NB);
        ok = check(locked && run(argv[1], root, r24, r26, "0.1.0", false, false, false) > 0 && unchanged(root),
                   "A concurrent release cannot acquire an occupied workspace") && ok;
        if (lock >= 0) close(lock);
        string_free(lock_path);
    }
    string_free(root24); string_free(root26);
    bool removed = remove_tree(root);
    file_free(fixture);
    return ok && removed ? 0 : 1;
}
