/**
 * @file release_marscalc.c
 * @brief Coordinate a verified, calculator-only Ubuntu release without installing on the host.
 *
 * Freezes one allow-listed source snapshot, builds distribution-specific installers, runs sequential GUI
 * checks in disposable Ubuntu userspaces, captures the current interface and verifies installed packages.
 * Native file/string APIs produce the notices, metadata and SHA-256 manifests. External tools receive
 * argument vectors, never shell command strings. A completed candidate replaces the preceding release
 * only after every phase succeeds; interrupted and failed work remains available for inspection.
 */
#include <errno.h>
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

typedef struct {
    const char *version, *revision, *output, *work, *root24, *root26, *build26, *exporter, *epoch;
    unsigned jobs;
} release_config_t;

typedef struct {
    const release_config_t *config;
    const char *workspace, *candidate, *snapshot, *check, *identity, *source_name, *package24, *package26;
} release_state_t;

/* Command arguments and generated text live until the single-threaded coordinator finishes. */
static string_t *strings[512];
static size_t string_count;
static const char guest_work[] = "/tmp/marscalc-release/work";
static const char guest_out[] = "/tmp/marscalc-release/out";
static const char guest_check[] = "/tmp/marscalc-release/check";

static void release_strings_free(void)
{
    for (size_t i = 0; i < string_count; ++i) string_free(strings[i]);
}

static const char *retain(string_t *text)
{
    if (!text || string_count == sizeof strings / sizeof *strings) {
        string_free(text);
        fputs("Cannot allocate calculator release text.\n", stderr);
        exit(EXIT_FAILURE);
    }
    strings[string_count++] = text;
    return string_c_str(text);
}

static const char *join(const char *directory, const char *name)
{
    return retain(fmt_string("{directory}/{name}", FMT(directory), FMT(name)));
}

static const char *prefix(const char *text, size_t length)
{
    string_t *value = string_new();
    if (value && string_append_bytes(value, text, length) < 0) {
        string_free(value);
        value = NULL;
    }
    return retain(value);
}

static bool exists(const char *path)
{
    file_t *file = file_new_cstr(path);
    bool present = file && file_exists(file);
    file_free(file);
    return present;
}

static bool directory(const char *path)
{
    file_t *file = file_new_cstr(path);
    bool ok = file && file_create_directory(file, 0755, true);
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

static bool write_text(const char *path, const char *text)
{
    file_t *file = file_new_cstr(path);
    string_t *value = string_new_with(text);
    bool ok = file && value && file_write_all_text(file, value);
    string_free(value);
    file_free(file);
    return ok;
}

static bool copy(const char *source, const char *destination)
{
    file_t *from = file_new_cstr(source), *to = file_new_cstr(destination);
    bool ok = from && to && file_copy(from, to, false);
    file_free(from);
    file_free(to);
    return ok;
}

static bool move(const char *source, const char *destination)
{
    file_t *from = file_new_cstr(source), *to = file_new_cstr(destination);
    bool ok = from && to && file_move(from, to, false);
    file_free(from);
    file_free(to);
    return ok;
}

static const char *digest(const char *path)
{
    file_t *file = file_new_cstr(path);
    string_t *hash = file ? file_sha256(file) : NULL;
    file_free(file);
    return hash ? retain(hash) : NULL;
}

static const char *temporary(const char *parent)
{
    string_t *name = string_new_with(parent);
    file_t *file = name ? file_create_temp_directory(name) : NULL;
    const char *path = file ? retain(string_new_with(file_path(file))) : NULL;
    file_free(file);
    string_free(name);
    return path;
}

static bool field(const char *text, const char *line)
{
    size_t length = strlen(line);
    /* Parse the small, standard os-release document; this is not a dispatch-table lookup. */
    for (const char *found = strstr(text, line); found; found = strstr(found + 1, line))
        if ((found == text || found[-1] == '\n') && (!found[length] || found[length] == '\n')) return true;
    return false;
}

static bool ubuntu(const char *root, const char *version)
{
    string_t *text = read_text(join(root, "etc/os-release"));
    if (!text) text = read_text(join(root, "usr/lib/os-release"));
    const char *quoted = retain(fmt_string("VERSION_ID=\"{version}\"", FMT(version)));
    const char *plain = retain(fmt_string("VERSION_ID={version}", FMT(version)));
    const char *value = text ? string_c_str(text) : "";
    bool ok = (field(value, "ID=ubuntu") || field(value, "ID=\"ubuntu\"")) &&
              (field(value, quoted) || field(value, plain));
    string_free(text);
    return ok;
}

static const char *setting(const char *name, const char *fallback)
{
    const char *value = getenv(name);
    return value && *value ? value : fallback;
}

static const char *absolute(const char *path)
{
    if (*path == '/') return path;
    char current[PATH_MAX];
    return getcwd(current, sizeof current) ? join(current, path) : NULL;
}

static bool token(const char *value)
{
    return *value && *value != '-' && strlen(value) <= 80 &&
           strspn(value, "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz.+~_-") == strlen(value);
}

static bool preflight(release_config_t *config)
{
    *config = (release_config_t){
        .version = setting("CALC_RELEASE_VERSION", "0.1.0"),
        .revision = setting("CALC_RELEASE_REVISION", "1"),
        .output = setting("CALC_RELEASE_DIR", ""),
        .work = setting("CALC_RELEASE_WORK", "third_party/marscalc-release-work.tmp/automated"),
        .root24 = setting("CALC_RELEASE_24_ROOT", "third_party/marscalc-release-work.tmp/ubuntu24"),
        .root26 = setting("CALC_RELEASE_26_ROOT", "third_party/marscalc-release-work.tmp/ubuntu26"),
        .build26 = setting("CALC_RELEASE_26_BUILD_ROOT", ""),
        .exporter = setting("CALC_RELEASE_EXPORTER", "build/release/tools/package_marscalc_source"),
        .epoch = setting("CALC_RELEASE_EPOCH", "0")
    };
    unsigned jobs = 0;
    unsigned long long epoch = 0;
    bool ok = token(config->version) && token(config->revision) &&
              fmt_scan(setting("CALC_RELEASE_JOBS", "2"), "{jobs}", SCAN(jobs)) && jobs && jobs <= 64 &&
              fmt_scan(config->epoch, "{epoch}", SCAN(epoch)) && epoch <= LLONG_MAX;
    if (!ok) {
        fputs("Invalid release version, revision, epoch or build-job count (1..64).\n", stderr);
        return false;
    }
    config->jobs = jobs;
    if (!*config->output)
        config->output = retain(fmt_string("build/releases/marscalc-{version}", FMT(version, config->version)));
    config->output = absolute(config->output);
    config->work = absolute(config->work);
    config->exporter = absolute(config->exporter);
    char *root24 = realpath(config->root24, NULL), *root26 = realpath(config->root26, NULL);
    char *build26 = *config->build26 ? realpath(config->build26, NULL) : NULL;
    ok = root24 && root26 && strcmp(root24, "/") && strcmp(root26, "/") &&
         (!*config->build26 || (build26 && strcmp(build26, "/")));
    if (ok) {
        config->root24 = retain(string_new_with(root24));
        config->root26 = retain(string_new_with(root26));
        config->build26 = build26 ? retain(string_new_with(build26)) : "";
    }
    free(root24); free(root26); free(build26);
    struct utsname machine;
    ok = ok && !uname(&machine) && !strcmp(machine.machine, "x86_64") &&
         ubuntu(config->root24, "24.04") && ubuntu(config->root26, "26.04") &&
         ubuntu(*config->build26 ? config->build26 : "/", "26.04");
    const char *build_tools[] = {"usr/bin/gcc", "usr/bin/make", "usr/bin/dpkg-deb"};
    for (size_t i = 0; ok && i < sizeof build_tools / sizeof *build_tools; ++i)
        ok = exists(join(config->root24, build_tools[i])) &&
             exists(join(*config->build26 ? config->build26 : "/", build_tools[i]));
    ok = ok && !access("/usr/bin/bwrap", X_OK) && exists(join(config->root24, "usr/bin/lintian")) &&
         exists(join(config->root24, "usr/bin/xvfb-run")) && exists(join(config->root26, "usr/bin/xvfb-run"));
    if (!ok) {
        fputs("Release needs prepared, disposable amd64 Ubuntu 24.04 and 26.04 roots.\n"
              "The 24.04 root needs build, GUI-test and Lintian tools. The 26.04 root needs runtime/test tools.\n"
              "Set CALC_RELEASE_26_BUILD_ROOT to a 26.04 SDK root when the host is not Ubuntu 26.04.\n"
              "See docs/marscalc.md#automated-release. No host packages were installed.\n", stderr);
        return false;
    }
    if (exists(config->output) && (!exists(join(config->output, "assets/SHA256SUMS")) ||
                                   !exists(join(config->output, "PUBLISHING.txt")))) {
        fputs("Refusing to replace a directory which is not an existing Marscalc release.\n", stderr);
        return false;
    }
    return true;
}

static bool phase(const release_state_t *state, const char *name, const char *cwd, const char *const arguments[])
{
    fmt_print("RELEASE: {name}\n", FMT(name));
    return release_process_run(cwd, join(join(state->candidate, "logs"), name), arguments);
}

static bool isolated(const release_state_t *state, const char *name, const char *root, bool writable,
                     const char *const command[])
{
    /* UID 0 exists in every prepared root; an unmapped host username would break D-Bus authentication. */
    const char *uid = "0", *gid = "0";
    const char *arguments[100] = {
        "bwrap", "--unshare-user", "--uid", uid, "--gid", gid, "--die-with-parent",
        writable ? "--bind" : "--ro-bind", root, "/", "--dev", "/dev", "--proc", "/proc", "--tmpfs", "/tmp",
        "--dir", "/tmp/marscalc-release", "--ro-bind", state->snapshot, guest_work,
        "--bind", state->candidate, guest_out, "--bind", state->check, guest_check,
        "--chdir", guest_work, "--clearenv", "--setenv", "PATH", "/usr/sbin:/usr/bin:/sbin:/bin",
        "--setenv", "HOME", "/tmp", "--setenv", "LC_ALL", "C.UTF-8", "--setenv", "TMPDIR", "/tmp",
        "--setenv", "XDG_DATA_HOME", "/tmp/data", "--setenv", "XDG_CACHE_HOME", "/tmp/cache",
        "--setenv", "XDG_CONFIG_HOME", "/tmp/config", "--setenv", "G_DEBUG", "fatal-criticals",
        "--setenv", "CALC_RELEASE_GUEST", "1", NULL
    };
    size_t count = 0;
    while (arguments[count]) ++count;
    for (size_t i = 0; command[i]; ++i) {
        if (count + 1 == sizeof arguments / sizeof *arguments) return false;
        arguments[count++] = command[i];
    }
    arguments[count] = NULL;
    return phase(state, name, NULL, arguments);
}

static const char *package_version(const release_config_t *config, unsigned ubuntu_version)
{
    return retain(fmt_string("{version}-{revision}~ubuntu{ubuntu}.04", FMT(version, config->version),
                            FMT(revision, config->revision), FMT(ubuntu, ubuntu_version)));
}

static const char *package_filename(const release_config_t *config, unsigned ubuntu_version)
{
    string_t *name = fmt_string("marscalc_{version}_amd64.deb", FMT(version, package_version(config, ubuntu_version)));
    if (name && (string_replace(name, "~", ".") < 0 || string_replace(name, "+", ".") < 0)) {
        string_free(name);
        name = NULL;
    }
    return retain(name);
}

static bool build_package(const release_state_t *state, unsigned distribution)
{
    const release_config_t *config = state->config;
    const char *version = retain(fmt_string("PACKAGE_VERSION={version}",
                                           FMT(version, package_version(config, distribution))));
    const char *epoch = retain(fmt_string("SOURCE_DATE_EPOCH={epoch}", FMT(epoch, config->epoch)));
    const char *jobs = retain(fmt_string("-j{jobs}", FMT(jobs, config->jobs)));
    const char *package_out = retain(fmt_string("PACKAGE_DIR={out}/assets", FMT(out, guest_out)));
    const char *arguments[] = {"make", jobs, "package-marscalc", version, package_out, epoch,
                               "TMPDIR=/tmp", NULL};
    const char *name = retain(fmt_string("ubuntu{distribution}-build.log", FMT(distribution)));
    const char *compiler[] = {"gcc", "-dumpfullversion", NULL};
    const char *gtk[] = {"pkg-config", "--modversion", "gtk4", NULL};
    const char *compiler_log = retain(fmt_string("ubuntu{distribution}-compiler.log", FMT(distribution)));
    const char *gtk_log = retain(fmt_string("ubuntu{distribution}-gtk.log", FMT(distribution)));
    const char *root = distribution == 24 ? config->root24 : *config->build26 ? config->build26 : "/";
    return isolated(state, compiler_log, root, false, compiler) && isolated(state, gtk_log, root, false, gtk) &&
           isolated(state, name, root, false, arguments);
}

static bool installed(const char *distribution, const char *version, const char *revision, const char *identity)
{
    string_t *mapping = read_text("/proc/self/uid_map");
    unsigned inside = 0, outside = 0, count = 0;
    if (mapping) string_trim(mapping);
    size_t field_count = 0;
    string_t **fields = mapping ? string_split(mapping, " ", &field_count) : NULL;
    bool guest = !strcmp(setting("CALC_RELEASE_GUEST", ""), "1") && !getuid() && fields && field_count == 3 &&
                 fmt_scan(fields[0], "{inside}", SCAN(inside)) && fmt_scan(fields[1], "{outside}", SCAN(outside)) &&
                 fmt_scan(fields[2], "{count}", SCAN(count)) &&
                 !inside && outside && count == 1;
    string_split_free(fields, field_count);
    string_free(mapping);
    if (!guest) {
        fputs("Installed-package verification is restricted to a disposable release namespace.\n", stderr);
        return false;
    }
    if (strcmp(distribution, "24") && strcmp(distribution, "26")) return false;
    const release_config_t config = {.version = version, .revision = revision};
    const char *package = join(join(guest_out, "assets"), package_filename(&config, !strcmp(distribution, "24") ? 24 : 26));
    const char *prefix = retain(fmt_string("{out}/logs/ubuntu{distribution}", FMT(out, guest_out), FMT(distribution)));
    const char *install[] = {"dpkg", "--install", package, NULL};
    const char *audit[] = {"dpkg", "--audit", NULL};
    const char *find[] = {"grep", "-aFo", identity, "/usr/bin/marscalc", NULL};
    const char *dependencies[] = {"ldd", "/usr/bin/marscalc", NULL};
    const char *install_log = retain(fmt_string("{prefix}-install.log", FMT(prefix)));
    const char *audit_log = retain(fmt_string("{prefix}-audit.log", FMT(prefix)));
    const char *identity_log = retain(fmt_string("{prefix}-identity.log", FMT(prefix)));
    const char *dependency_log = retain(fmt_string("{prefix}-dependencies.log", FMT(prefix)));
    bool ok = release_process_run(NULL, install_log, install) && release_process_run(NULL, audit_log, audit) &&
              release_process_run(NULL, identity_log, find) &&
              release_process_run(NULL, dependency_log, dependencies);
    string_t *audit_text = ok ? read_text(audit_log) : NULL;
    string_t *identity_text = ok ? read_text(identity_log) : NULL;
    string_t *dependency_text = ok ? read_text(dependency_log) : NULL;
    if (audit_text) string_trim(audit_text);
    if (identity_text) string_trim(identity_text);
    const char *dependency_value = dependency_text ? string_c_str(dependency_text) : "";
    ok = ok && audit_text && !string_length(audit_text) && identity_text &&
         !strcmp(string_c_str(identity_text), identity) && dependency_text &&
         !strstr(dependency_value, "not found") && !strstr(dependency_value, "libmars.so") &&
         !strstr(dependency_value, "libsqlcipher") && !strstr(dependency_value, "libcurl");
    string_free(audit_text); string_free(identity_text); string_free(dependency_text);
    const char *source_notice = digest(join(guest_work, "packaging/marscalc/copyright"));
    const char *installed_notice = digest("/usr/share/doc/marscalc/copyright");
    ok = ok && source_notice && installed_notice && !strcmp(source_notice, installed_notice);
    static const struct { const char *input; const char *output; } evaluations[] = {
        {"2+3*4", "14"}, {"sin(pi)", "0.0"}, {"cos(0)", "1.0"}, {"(2+3i)^2", "-5 + 12i"},
        {"gamma(5)", "24.0"}, {"5!", "120"}, {"zetainv(zeta(2))", "2.0"},
        {"xexp(lambert_wm1(5.0))", "5.0"}, {"xexp(lambert_w0(-2))", "-2.0"},
        {"xexp(lambert_wn(2,5.0))", "5.0"},
        {"gammainv(1)", "2.0"}, {"gammainv_m1(1)", "1.0"},
        {"lgammainv(0)", "2.0"}, {"lgammainv_m1(0)", "1.0"},
        {"gammainv_m1(gamma(0.5))", "0.5"}
    };
    for (size_t i = 0; ok && i < sizeof evaluations / sizeof *evaluations; ++i) {
        const char *log = retain(fmt_string("{prefix}-evaluation-{i}.log", FMT(prefix), FMT(i)));
        const char *arguments[] = {"/usr/bin/marscalc", "--evaluate", evaluations[i].input, NULL};
        ok = release_process_run(NULL, log, arguments);
        string_t *result = ok ? read_text(log) : NULL;
        if (result) string_trim(result);
        ok = ok && result && !strcmp(string_c_str(result), evaluations[i].output);
        string_free(result);
    }
    setenv("GIO_USE_VFS", "local", 1); setenv("GDK_BACKEND", "x11", 1); setenv("GTK_A11Y", "none", 1);
    setenv("GSK_RENDERER", "cairo", 1); setenv("GDK_DISABLE", "gl,vulkan", 1);
    const char *image = retain(fmt_string("{prefix}-installed.png", FMT(prefix)));
    const char *smoke[] = {"timeout", "90", "xvfb-run", "-a", "-s",
                           "-screen 0 1100x1000x24 -nolisten tcp", "/usr/bin/marscalc", "--smoke-test", image, NULL};
    return ok && release_process_run(NULL, retain(fmt_string("{prefix}-smoke.log", FMT(prefix))), smoke);
}

static bool manifest(const char *root, const char *const names[], const char *destination)
{
    string_t *text = string_new();
    bool ok = text != NULL;
    for (size_t i = 0; ok && names[i]; ++i) {
        const char *hash = digest(join(root, names[i]));
        string_t *line = hash ? fmt_string("{hash}  {name}\n", FMT(hash), FMT(name, names[i])) : NULL;
        ok = line && string_append_string(text, line) >= 0;
        string_free(line);
    }
    ok = ok && write_text(destination, string_c_str(text));
    string_free(text);
    return ok;
}

static bool documents(const release_state_t *state)
{
    const char *version = state->config->version, *identity = state->identity;
    const char *install = retain(fmt_string(
        "Mars Desktop Calculator {version} — installation\n\n"
        "Choose the amd64 package matching Ubuntu 24.04 LTS or Ubuntu 26.04 LTS:\n"
        "  {package24}\n  {package26}\n\n"
        "Check the downloaded files with: sha256sum --ignore-missing -c SHA256SUMS\n"
        "Install the matching package with: sudo apt install --reinstall ./<package-filename>.deb\n"
        "The --reinstall option also replaces an earlier build carrying the same package version.\n"
        "Run marscalc or open Mars Desktop Calculator from Applications. Help works offline.\n"
        "Remove the package with: sudo apt remove marscalc\n"
        "Your preferences and saved calculation remain in your account.\n\n"
        "An earlier ~/.local/bin or /usr/local/bin installation may take precedence.\n"
        "Check command -v marscalc and uninstall the old manual copy using its original prefix.\n\n"
        "For source builds, extract marscalc-{version}.tar.xz and follow README.txt.\n"
        "No separate MARS library package, database or internet account is needed.\n",
        FMT(version), FMT(package24, state->package24), FMT(package26, state->package26)));
    const char *notes = retain(fmt_string(
        "Marscalc {version} — Mars Desktop Calculator\n\n"
        "Native GTK desktop scientific calculator with RPN and Infix entry, adjustable\n"
        "multiprecision real/complex arithmetic and fourteen shared skins. Exact values,\n"
        "fractions, percentage and DMS views, symbolic constants, saved sessions,\n"
        "precision replay, Undo/Redo and interactive offline Help are included.\n\n"
        "Changing precision and Undo/Redo now allow enough calculation work to replay\n"
        "the whole retained session, including several large partition calculations.\n"
        "The Cancel button and ten-second deadline remain active; ordinary operations\n"
        "retain their existing individual work allowance.\n\n"
        "Large integers use scientific notation at the selected display precision.\n"
        "Oversized integer results, including 1000000!, now retain a 6656-bit floating\n"
        "mantissa, or a higher custom precision. The surplus stored digits provide\n"
        "guards beyond the chosen display precision; excess integer digits are\n"
        "discarded. This keeps saved calculations manageable and allows normal\n"
        "closing and reopening. Ordinary integers and exact fractions remain exact.\n"
        "Precision replay retains the original calculation for recomputation.\n\n"
        "Partition counting now uses a certified Rademacher series for large indices,\n"
        "rather than building every preceding count. Results remain exact integers.\n"
        "Both partition algorithms honour cancellation and calculation budgets.\n"
        "Cancel stays on the right, vertically centred within the answer display.\n\n"
        "This refresh adds gammainv_m1 and lgammainv_m1, the decreasing positive\n"
        "inverse branches of gamma and log gamma, alongside their increasing\n"
        "branches. The Gamma and beta function menu and Help describe their domains.\n"
        "Real inverse calculations are faster, and complex gamma calculations retain\n"
        "the selected numerical precision.\n\n"
        "The a/b key and Ctrl+/ enter exact fractions and mixed numbers: 2, a/b, 3\n"
        "shows ⅔; 1, a/b, 2, a b/c, 3 shows 1⅔. The key changes to a b/c while\n"
        "entering a mixed fraction, then returns to Frac for a completed answer.\n"
        "Enter, equals or an operator completes entry. Help illustrates the changing\n"
        "key and worked fraction calculations in both entry modes.\n\n"
        "This refreshed build fixes complex Lambert W precision: W0, W-1 and numbered\n"
        "branches retain the selected arbitrary precision. At 105 digits, the sequence\n"
        "5 -> W-1 -> x*exp(x) now displays 5.0. Fresh installations open with the Saturn\n"
        "skin, RPN, the stack visible and 97 digits of precision.\n\n"
        "Mouse-wheel scrolling now works throughout the stack on Ubuntu 24.04 and in\n"
        "the Snap, including over register labels and numbers. Shift-wheel continues\n"
        "to scroll horizontally; scrolling over Ans does not move the stack.\n\n"
        "MARS supplies exact integer, rational, real and complex arithmetic. GNU GMP,\n"
        "GNU MPFR and GNU MPC remain independent numerical references and supplied\n"
        "the earlier arithmetic backend. About credits the desktop/supporting libraries\n"
        "and data sources; full artwork attributions are in the distributed notice.\n"
        "https://gmplib.org/  https://www.mpfr.org/  https://www.multiprecision.org/mpc/\n\n"
        "Choose the Ubuntu 24.04 or 26.04 amd64 installer. See INSTALL.txt for installation\n"
        "and VALIDATION.txt for the checks performed. Special-function inverse branches\n"
        "are described in the calculator's Help.\n\nSource snapshot: {identity}\n\n"
        "Copyright 2026 Rob Parry. MARS code uses the MIT Licence;\n"
        "applicable third-party notices are retained in the installers and sources.\n",
        FMT(version), FMT(identity)));
    const char *validation = retain(fmt_string(
        "Marscalc {version} — automated release validation\n\nSource snapshot: {identity}\n\n"
        "Both amd64 installers were compiled afresh from the one supplied calculator-only\n"
        "source archive, with distribution hardening, PIE and link-time optimisation.\n"
        "Ubuntu 24.04 and 26.04 build details are recorded in environment log files.\n\n"
        "Completed sequential checks:\n"
        "* Source/resource SHA-256 manifest verification.\n"
        "* Full native GUI suite on Ubuntu 24.04, followed by current-interface captures.\n"
        "* Real mouse-wheel events over stack labels, numbers and the right-hand gutter,\n"
        "  with independent Ans and Shift-wheel scrolling.\n"
        "* Million-factorial GUI save, close and reopen, including stored memory.\n"
        "* Whole-stack precision replay through the header control, save and reopen.\n"
        "* Both packages installed with dpkg in prepared, disposable Ubuntu userspaces.\n"
        "* Clean dpkg audits; both executables contain the matching source identity.\n"
        "* Installed copyright notices match the exported source notice.\n"
        "* Arithmetic, exact trigonometry, complex power, gamma/factorial, inverse-zeta\n"
        "  and complex Lambert W round-trip checks in both installed packages.\n"
        "* Both installed packages verify increasing and decreasing gamma/log-gamma\n"
        "  inverse branches and the decreasing gamma branch's round trip.\n"
        "* Both installed production executables pass the fourteen-skin GUI smoke workflow.\n"
        "* No missing runtime library or dependency on full libmars, SQLCipher or curl.\n"
        "* Lintian audits of both installers and verification of final attachment checksums.\n\n"
        "GUI fixtures and README captures run sequentially. Full library module suites\n"
        "and instrumented memory tools are not part of this target. Existing timing\n"
        "records, outlier flags and baselines are not changed. Logs are kept separately\n"
        "from publication attachments; a failed phase prevents candidate promotion.\n\n"
        "The userspaces share the host kernel and use virtual X11 displays. Dependencies\n"
        "must already be provisioned; this is not a fresh network APT installation test.\n"
        "Single-user namespaces may log a man-db setpriv warning while dpkg still\n"
        "completes with a clean audit. Physical-desktop testing remains separate.\n\n"
        "Nothing has been committed, tagged, uploaded or published by this target.\n",
        FMT(version), FMT(identity)));
    const char *publishing = retain(fmt_string(
        "Local release preparation — not published\n\nSource snapshot: {identity}\n\n"
        "Review INSTALL.txt, RELEASE-NOTES.txt, VALIDATION.txt and the screenshots.\n"
        "Upload only assets/ and optional screenshots, never developer logs or build roots.\n"
        "Use the exported calculator-only source tree for any public release repository\n"
        "and tag, so automatically generated source downloads match the installers.\n"
        "Create a draft GitHub release, attach the assets and review it before publishing.\n"
        "No repository, tag, commit, upload or publication is created by this target.\n\n"
        "The manifest-derived identity includes uncommitted exported changes. Rebuild\n"
        "the release whenever its sources or resources change. A PPA additionally\n"
        "requires Debian source-package metadata and its own publication workflow.\n",
        FMT(identity)));
    const char *names[] = {"INSTALL.txt", "RELEASE-NOTES.txt", "VALIDATION.txt", "PUBLISHING.txt"};
    const char *contents[] = {install, notes, validation, publishing};
    bool ok = true;
    for (size_t i = 0; ok && i < sizeof names / sizeof *names; ++i) {
        ok = write_text(join(state->candidate, names[i]), contents[i]);
        if (i < 3) ok = ok && write_text(join(join(state->candidate, "assets"), names[i]), contents[i]);
    }
    return ok && write_text(join(join(state->candidate, "screenshots"), "CAPTIONS.txt"),
        "Native calculator, Help, shortcuts and function-reference captures from this source snapshot.\n"
        "Each filename identifies the scene and skin. Screenshots use the Ubuntu 24.04 GTK runtime.\n");
}

static bool assemble(const release_state_t *state)
{
    const char *assets = join(state->candidate, "assets");
    const char *source = retain(fmt_string("{name}.tar.xz", FMT(name, state->source_name)));
    const char *attachments[] = {"INSTALL.txt", "RELEASE-NOTES.txt", "VALIDATION.txt", source,
                                 state->package24, state->package26, NULL};
    bool ok = documents(state) && manifest(assets, attachments, join(assets, "SHA256SUMS"));
    const char *verify[] = {"sha256sum", "-c", "SHA256SUMS", NULL};
    ok = ok && phase(state, "attachment-checksums.log", assets, verify);
    const char *bundle_name = retain(fmt_string("{name}-release", FMT(name, state->source_name)));
    const char *archive = retain(fmt_string("{name}.tar.xz", FMT(name, bundle_name)));
    const char *transform = retain(fmt_string("s,^\\.,{name},", FMT(name, bundle_name)));
    const char *mtime = retain(fmt_string("--mtime=@{epoch}", FMT(epoch, state->config->epoch)));
    const char *pack[] = {"tar", "--sort=name", mtime, "--owner=0", "--group=0", "--numeric-owner",
        "--mode=u+rwX,go+rX,go-w", "--transform", transform, "-cJf", join(state->workspace, archive),
        "-C", state->candidate, "./assets", "./screenshots", "./INSTALL.txt", "./RELEASE-NOTES.txt",
        "./VALIDATION.txt", "./PUBLISHING.txt", NULL};
    ok = ok && phase(state, "bundle.log", NULL, pack) &&
         copy(join(state->workspace, archive), join(state->candidate, archive));
    const char *unpacked = join(state->workspace, "bundle-verification");
    const char *unpack[] = {"tar", "-xJf", join(state->candidate, archive), "-C", unpacked, NULL};
    ok = ok && directory(unpacked) && phase(state, "bundle-extraction.log", NULL, unpack) &&
         phase(state, "bundle-attachments.log", join(join(unpacked, bundle_name), "assets"), verify);
    const char *bundle_files[] = {archive, NULL};
    ok = ok && manifest(state->candidate, bundle_files,
                        join(state->candidate, retain(fmt_string("{archive}.sha256", FMT(archive)))));
    const char *check_bundle[] = {"sha256sum", "-c", retain(fmt_string("{archive}.sha256", FMT(archive))), NULL};
    return ok && phase(state, "bundle-checksum.log", state->candidate, check_bundle);
}

static bool pipeline(release_state_t *state)
{
    const release_config_t *config = state->config;
    const char *export[] = {config->exporter, state->snapshot, config->version, NULL};
    const char *verify[] = {"sha256sum", "-c", "SOURCE-SHA256SUMS", NULL};
    bool ok = phase(state, "source-export.log", NULL, export) &&
              phase(state, "source-manifest.log", state->snapshot, verify);
    string_t *identity = ok ? read_text(join(state->snapshot, "SOURCE-REVISION")) : NULL;
    if (identity) string_trim(identity);
    if (!identity || !token(string_c_str(identity))) { string_free(identity); return false; }
    state->identity = retain(identity);
    const char *mtime = retain(fmt_string("--mtime=@{epoch}", FMT(epoch, config->epoch)));
    const char *archive = retain(fmt_string("{name}.tar.xz", FMT(name, state->source_name)));
    const char *source[] = {"tar", "--sort=name", mtime, "--owner=0", "--group=0", "--numeric-owner",
        "--mode=u+rwX,go+rX,go-w", "-cJf", join(join(state->candidate, "assets"), archive),
        "-C", state->workspace, state->source_name, NULL};
    ok = ok && phase(state, "source-archive.log", NULL, source) && build_package(state, 24) && build_package(state, 26);
    const char *helper = join(guest_check, "numeric/tools/release_marscalc");
    const char *numeric = retain(fmt_string("BUILD_DIR={check}/numeric", FMT(check, guest_check)));
    const char *calculator = retain(fmt_string("CALC_BUILD_DIR={check}/calculator", FMT(check, guest_check)));
    const char *assets = retain(fmt_string("CALC_BUILD_ASSETS={check}/calculator/assets", FMT(check, guest_check)));
    const char *screenshots = retain(fmt_string("CALC_SCREENSHOT_DIR={out}/screenshots", FMT(out, guest_out)));
    const char *checks[] = {"make", "-j1", "test_calculator_gui", "calculator-screenshots", helper,
                            numeric, calculator, assets, screenshots, NULL};
    ok = ok && isolated(state, "ubuntu24-gui.log", config->root24, false, checks);
    const char *installed24[] = {helper, "--installed", "24", config->version,
                                 config->revision, state->identity, NULL};
    const char *installed26[] = {helper, "--installed", "26", config->version,
                                 config->revision, state->identity, NULL};
    ok = ok && isolated(state, "ubuntu24-installed.log", config->root24, true, installed24) &&
         isolated(state, "ubuntu26-installed.log", config->root26, true, installed26);
    const char *lint[] = {"lintian", "--allow-root", "--fail-on", "error,warning",
        join(join(guest_out, "assets"), state->package24), join(join(guest_out, "assets"), state->package26), NULL};
    return ok && isolated(state, "lintian.log", config->root24, false, lint) && assemble(state);
}

/* Prepare one locally reviewable release; the internal installed route is used only in disposable roots. */
int main(int argc, char **argv)
{
    atexit(release_strings_free);
    if (!release_process_init()) return EXIT_FAILURE;
    if (argc == 6 && !strcmp(argv[1], "--installed")) {
        if (!token(argv[3]) || !token(argv[4]) || !token(argv[5])) return EXIT_FAILURE;
        return installed(argv[2], argv[3], argv[4], argv[5]) ? EXIT_SUCCESS : EXIT_FAILURE;
    }
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--check"))) {
        fputs("Usage: release_marscalc [--check]\n", stderr);
        return EXIT_FAILURE;
    }
    release_config_t config;
    if (!preflight(&config)) return EXIT_FAILURE;
    if (argc == 2) {
        fmt_print("Release prerequisites: ready (Ubuntu 24.04 and 26.04, version {version}).\n", FMT(version, config.version));
        return EXIT_SUCCESS;
    }
    if (!directory(config.work)) return EXIT_FAILURE;
    int locks[3] = {-1, -1, -1};
    const char *lock_roots[] = {config.work, config.root24, config.root26};
    bool ok = true;
    for (size_t i = 0; ok && i < sizeof locks / sizeof *locks; ++i) {
        locks[i] = release_process_lock(join(lock_roots[i], ".marscalc-release.lock"));
        ok = locks[i] >= 0;
    }
    const char *slash = strrchr(config.output, '/');
    const char *parent = slash ? prefix(config.output, (size_t)(slash - config.output)) : NULL;
    ok = ok && parent && directory(parent);
    const char *workspace = ok ? temporary(config.work) : NULL;
    const char *stage = workspace ? temporary(parent) : NULL;
    release_state_t state = {.config = &config, .workspace = workspace, .candidate = stage};
    if (stage) {
        state.source_name = retain(fmt_string("marscalc-{version}", FMT(version, config.version)));
        state.snapshot = join(workspace, state.source_name);
        state.check = join(workspace, "check");
        state.package24 = package_filename(&config, 24);
        state.package26 = package_filename(&config, 26);
        ok = directory(join(stage, "assets")) && directory(join(stage, "screenshots")) &&
             directory(join(stage, "logs")) && directory(state.check) && directory(join(workspace, "tmp")) && pipeline(&state);
        ok = ok && !release_process_interrupted();
        if (ok && exists(config.output)) {
            const char *backup = retain(fmt_string("{stage}.previous", FMT(stage)));
            ok = move(config.output, backup);
            if (ok && !move(stage, config.output)) {
                move(backup, config.output);
                ok = false;
            }
            if (ok) fmt_print("Previous release retained at {backup}\n", FMT(backup));
        } else if (ok) ok = move(stage, config.output);
    } else ok = false;
    for (size_t i = 0; i < sizeof locks / sizeof *locks; ++i) if (locks[i] >= 0) close(locks[i]);
    if (!ok) {
        fmt_print("Release not replaced. Work/logs retained at {path}\n", FMT(path, stage ? stage : config.work));
        return EXIT_FAILURE;
    }
    fmt_print("Release ready: {path}\nSource snapshot: {identity}\nNothing has been published.\n",
              FMT(path, config.output), FMT(identity, state.identity));
    return EXIT_SUCCESS;
}
