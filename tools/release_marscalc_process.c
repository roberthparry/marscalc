/**
 * @file release_marscalc_process.c
 * @brief Run release phases sequentially with private logs, argument vectors and interrupt-safe locks.
 *
 * This single-threaded native process adapter never invokes a shell or accepts a command-language string.
 * Child process groups receive termination when the coordinator is interrupted. Descriptor-level operations
 * are confined to output redirection and advisory locks; release documents use the public file module.
 */
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#define MARS_CALC_RELEASE_INTERNAL_ACCESS
#include "release_marscalc_internal.h"

static volatile sig_atomic_t child_group;
static volatile sig_atomic_t interrupted;

static void release_interrupt(int signal_number)
{
    (void)signal_number;
    interrupted = 1;
    if (child_group > 0) kill(-(pid_t)child_group, SIGTERM);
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

/* Start exactly one phase, with a private output file and no shell expansion. */
bool release_process_run(const char *directory, const char *log, const char *const arguments[])
{
    if (interrupted) return false;
    int output = open(log, O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC | O_NOFOLLOW, 0600);
    if (output < 0) return false;
    fflush(NULL);
    pid_t child = fork();
    if (!child) {
        setpgid(0, 0);
        if (dup2(output, STDOUT_FILENO) < 0 || dup2(output, STDERR_FILENO) < 0) _exit(126);
        close(output);
        if (directory && chdir(directory)) _exit(126);
        const char *removed[] = {
            "MAKEFLAGS", "MFLAGS", "MAKEOVERRIDES", "CALC_SOURCE_ID", "LOCPATH", "GIO_MODULE_DIR",
            "GIO_EXTRA_MODULES", "GTK_PATH", "GTK_EXE_PREFIX", "GTK_DATA_PREFIX", "GDK_PIXBUF_MODULE_FILE",
            "GDK_PIXBUF_MODULEDIR", "LD_PRELOAD", "LD_LIBRARY_PATH", "PKG_CONFIG_PATH", "PKG_CONFIG_LIBDIR"
        };
        for (size_t i = 0; i < sizeof removed / sizeof *removed; ++i) unsetenv(removed[i]);
        execvp(arguments[0], (char *const *)arguments);
        perror(arguments[0]);
        _exit(127);
    }
    close(output);
    if (child < 0) return false;
    setpgid(child, child);
    child_group = (sig_atomic_t)child;
    if (interrupted) kill(-child, SIGTERM);
    int status = 0;
    pid_t waited;
    do { waited = waitpid(child, &status, 0); } while (waited < 0 && errno == EINTR);
    child_group = 0;
    if (waited != child || interrupted || !WIFEXITED(status) || WEXITSTATUS(status)) {
        fprintf(stderr, "Release phase failed; see %s\n", log);
        return false;
    }
    return true;
}
