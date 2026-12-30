/**
 * @file release_marscalc_process.c
 * @brief Run release phases sequentially with private logs, argument vectors and interrupt-safe locks.
 *
 * This single-threaded native process adapter never invokes a shell or accepts a command-language string.
 * The public process module stops child groups when the coordinator is interrupted. Descriptor-level operations
 * are confined to output redirection and advisory locks; release documents use the public file module.
 */
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>

#include "process-t.h"
#define MARS_CALC_RELEASE_INTERNAL_ACCESS
#include "release_marscalc_internal.h"

extern char **environ;

static volatile sig_atomic_t interrupted;

static void release_interrupt(int signal_number)
{
    (void)signal_number;
    interrupted = 1;
}

/* Arrange termination of the active phase when a release is cancelled. */
bool release_process_init(void)
{
    struct sigaction action = {.sa_handler = release_interrupt};
    sigemptyset(&action.sa_mask);
    return !sigaction(SIGINT, &action, NULL) && !sigaction(SIGTERM, &action, NULL);
}

/* Hold each workspace/root lock independently of child process lifetimes. */
int release_process_lock(const char *path)
{
    int descriptor = open(path, O_WRONLY | O_CREAT | O_CLOEXEC | O_NOFOLLOW | O_NONBLOCK, 0600);
    struct stat metadata;
    if (descriptor >= 0 && (fstat(descriptor, &metadata) || !S_ISREG(metadata.st_mode) ||
                            flock(descriptor, LOCK_EX | LOCK_NB))) {
        int saved = errno;
        close(descriptor);
        errno = saved;
        return -1;
    }
    return descriptor;
}

/* Prevent promotion after an interruption between process phases. */
bool release_process_interrupted(void)
{
    return interrupted != 0;
}

static bool release_cancelled(void *argument)
{
    (void)argument;
    return release_process_interrupted();
}

static bool release_environment_allowed(const char *entry)
{
    static const char *const removed[] = {
        "MAKEFLAGS", "MFLAGS", "MAKEOVERRIDES", "CALC_SOURCE_ID", "LOCPATH", "GIO_MODULE_DIR",
        "GIO_EXTRA_MODULES", "GTK_PATH", "GTK_EXE_PREFIX", "GTK_DATA_PREFIX", "GDK_PIXBUF_MODULE_FILE",
        "GDK_PIXBUF_MODULEDIR", "LD_PRELOAD", "LD_LIBRARY_PATH", "PKG_CONFIG_PATH", "PKG_CONFIG_LIBDIR"
    };
    /* This fixed sixteen-name policy is applied only while copying one command's environment. */
    for (size_t i = 0; i < sizeof removed / sizeof *removed; ++i) {
        size_t size = strlen(removed[i]);
        if (!strncmp(entry, removed[i], size) && entry[size] == '=') return false;
    }
    return true;
}

/* Start exactly one phase, with a private output file and no shell expansion. */
bool release_process_run(const char *directory, const char *log, const char *const arguments[])
{
    if (interrupted) { errno = ECANCELED; return false; }
    size_t count = 0;
    while (environ[count]) ++count;
    const char **environment = calloc(count + 1, sizeof(*environment));
    if (!environment) return false;
    size_t retained = 0;
    for (size_t i = 0; i < count; ++i)
        if (release_environment_allowed(environ[i])) environment[retained++] = environ[i];
    int output = open(log, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC | O_NOFOLLOW, 0600);
    if (output < 0) { free(environment); return false; }
    fflush(NULL);
    process_options_t options = {
        .directory = directory, .environment = environment,
        .output = {.mode = PROCESS_IO_DESCRIPTOR, .descriptor = output},
        .errors = {.mode = PROCESS_IO_STDOUT}, .stop_grace_ms = 1000, .cancelled = release_cancelled
    };
    process_t *child = process_new(arguments, &options);
    int error = child ? 0 : errno;
    close(output);
    free(environment);
    process_result_t result;
    bool ok = child && process_wait(child) && process_result(child, &result) &&
              !result.signal_number && !result.exit_code && !interrupted;
    if (!ok && !error) error = errno;
    ok = process_free(child) && ok;
    if (!ok) {
        fprintf(stderr, "Release phase failed; see %s\n", log);
        errno = error;
        return false;
    }
    return true;
}
