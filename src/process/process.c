/**
 * @file process.c
 * @brief Native spawn, child identity ownership and common supervision for MARS applications.
 *
 * Keeps child leaders waitable until group cleanup finishes, centralises literal argument execution and standard
 * descriptor setup, and shares monotonic stopping checks between pipe collectors and ordinary waiters. Applications
 * own stream collection and its limits. No process-wide signal dispositions or current directories are changed.
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif

#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <poll.h>
#include <signal.h>
#include <spawn.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#include "process-t.h"

extern char **environ;

struct _process_t {
    pid_t owner, child;
    struct timespec started;
    uint64_t timeout_ms, grace_ms;
    process_cleanup_t cleanup;
    computation_t *computation;
    process_cancel_callback_t cancelled;
    void *argument;
    atomic_bool cancel_requested;
    bool exited, reaped, lost;
    int error;
    process_result_t result;
};

static bool process_owner(const process_t *process)
{
    if (!process) { errno = EINVAL; return false; }
    if (process->owner != getpid()) { errno = ECHILD; return false; }
    return true;
}

static bool process_valid(const process_t *process)
{
    if (!process_owner(process)) return false;
    if (process->lost) { errno = ECHILD; return false; }
    return true;
}

static bool process_duration_valid(uint64_t milliseconds)
{
    if (milliseconds > (uint64_t)INT64_MAX / 1000000u) { errno = EOVERFLOW; return false; }
    return true;
}

static int process_record_error(process_t *process, int error)
{
    if (!process->error) process->error = error;
    errno = error;
    return -1;
}

static int process_io_action(posix_spawn_file_actions_t *actions, const process_io_t *stream, int target, int copy)
{
    if (stream->mode == PROCESS_IO_INHERIT) return 0;
    if (stream->mode == PROCESS_IO_STDOUT)
        return posix_spawn_file_actions_adddup2(actions, STDOUT_FILENO, target);
    if (stream->mode == PROCESS_IO_DESCRIPTOR)
        return posix_spawn_file_actions_adddup2(actions, copy, target);
    bool input = target == STDIN_FILENO;
    const char *path = stream->mode == PROCESS_IO_NULL ? "/dev/null" : stream->path;
    int flags = input ? O_RDONLY : O_WRONLY | O_CREAT | O_TRUNC;
    return posix_spawn_file_actions_addopen(actions, target, path, flags | O_NOFOLLOW, 0600);
}

static bool process_io_valid(const process_io_t *stream, int target)
{
    if (stream->mode < PROCESS_IO_INHERIT || stream->mode > PROCESS_IO_STDOUT ||
        (stream->mode == PROCESS_IO_STDOUT && target != STDERR_FILENO) ||
        (stream->mode == PROCESS_IO_FILE && (!stream->path || !*stream->path))) {
        errno = EINVAL;
        return false;
    }
    if (stream->mode == PROCESS_IO_DESCRIPTOR && stream->descriptor < 0) { errno = EBADF; return false; }
    return true;
}

static int process_spawn(process_t *process, const char *const arguments[], const process_options_t *options)
{
    const process_io_t *streams[] = {&options->input, &options->output, &options->errors};
    size_t count = options->descriptor_count + 3;
    int standard_copies[] = {-1, -1, -1}, error = 0;
    int *copies = standard_copies;
    posix_spawn_file_actions_t actions;
    posix_spawnattr_t attributes;
    bool actions_ready = false, attributes_ready = false;
    /* Validate originals before allocating copies: a new copy must not fill another invalid original's slot. */
    for (int i = 0; i < 3; ++i) {
        if (!process_io_valid(streams[i], i)) { error = errno; goto cleanup; }
        if (streams[i]->mode == PROCESS_IO_DESCRIPTOR && fcntl(streams[i]->descriptor, F_GETFD) < 0) {
            error = errno;
            goto cleanup;
        }
    }
    for (size_t i = 0; i < options->descriptor_count; ++i) {
        if (fcntl(options->descriptors[i], F_GETFD) < 0) { error = errno; goto cleanup; }
    }
    if (count > 3) {
        copies = malloc(count * sizeof(*copies));
        if (!copies) { error = errno; goto cleanup; }
        for (size_t i = 0; i < count; ++i) copies[i] = -1;
    }
    /* Copy every borrowed descriptor first, so redirection cycles and closed standard descriptors are safe. */
    for (int i = 0; i < 3; ++i) {
        if (streams[i]->mode == PROCESS_IO_DESCRIPTOR) {
            copies[i] = fcntl(streams[i]->descriptor, F_DUPFD_CLOEXEC, (int)count);
            if (copies[i] < 0) { error = errno; goto cleanup; }
        }
    }
    for (size_t i = 0; i < options->descriptor_count; ++i) {
        copies[i + 3] = fcntl(options->descriptors[i], F_DUPFD_CLOEXEC, (int)count);
        if (copies[i + 3] < 0) { error = errno; goto cleanup; }
    }
    error = posix_spawn_file_actions_init(&actions);
    actions_ready = !error;
    if (!error) { error = posix_spawnattr_init(&attributes); attributes_ready = !error; }
    if (!error && options->directory)
        error = posix_spawn_file_actions_addchdir_np(&actions, options->directory);
    for (int i = 0; !error && i < 3; ++i)
        error = process_io_action(&actions, streams[i], i, copies[i]);
    for (size_t i = 3; !error && i < count; ++i)
        error = posix_spawn_file_actions_adddup2(&actions, copies[i], (int)i);
    if (!error) error = posix_spawn_file_actions_addclosefrom_np(&actions, (int)count);
    if (!error) error = posix_spawnattr_setflags(&attributes, POSIX_SPAWN_SETPGROUP);
    if (!error) error = posix_spawnattr_setpgroup(&attributes, 0);
    if (!error) error = posix_spawnp(&process->child, arguments[0], &actions, &attributes,
                                    (char *const *)arguments,
                                    options->environment ? (char *const *)options->environment : environ);
cleanup:
    if (attributes_ready) posix_spawnattr_destroy(&attributes);
    if (actions_ready) posix_spawn_file_actions_destroy(&actions);
    for (size_t i = 0; copies && i < (copies == standard_copies ? 3u : count); ++i)
        if (copies[i] >= 0) close(copies[i]);
    if (copies != standard_copies) free(copies);
    return error;
}

/* Start an independently owned programme without retaining its argument vector or stream descriptions. */
process_t *process_new(const char *const arguments[], const process_options_t *options)
{
    process_options_t defaults = {0};
    if (!options) options = &defaults;
    if (!arguments || !arguments[0] || !*arguments[0] ||
        (options->descriptor_count && !options->descriptors) ||
        options->cleanup < PROCESS_CLEANUP_ALWAYS || options->cleanup > PROCESS_CLEANUP_ON_FAILURE) {
        errno = EINVAL;
        return NULL;
    }
    if (options->descriptor_count > INT_MAX - 3u || options->descriptor_count > SIZE_MAX / sizeof(int) - 3u) {
        errno = EOVERFLOW;
        return NULL;
    }
    if (!process_duration_valid(options->timeout_ms) || !process_duration_valid(options->stop_grace_ms)) return NULL;
    struct sigaction disposition;
    if (sigaction(SIGCHLD, NULL, &disposition)) return NULL;
    if (disposition.sa_handler == SIG_IGN || (disposition.sa_flags & SA_NOCLDWAIT)) { errno = EINVAL; return NULL; }
    process_t *process = calloc(1, sizeof(*process));
    if (!process) return NULL;
    process->owner = getpid();
    process->child = -1;
    process->timeout_ms = options->timeout_ms;
    process->grace_ms = options->stop_grace_ms;
    process->cleanup = options->cleanup;
    process->cancelled = options->cancelled;
    process->argument = options->argument;
    atomic_init(&process->cancel_requested, false);
    computation_t *control = options->computation ? options->computation : computation_current();
    if (control) process->computation = computation_retain(control);
    int error = control && !process->computation ? errno : 0;
    if (!error && clock_gettime(CLOCK_MONOTONIC, &process->started)) error = errno;
    if (!error && process_interval(process, 0) < 0) error = errno;
    if (!error) error = process_spawn(process, arguments, options);
    if (error) {
        computation_free(process->computation);
        free(process);
        errno = error;
        return NULL;
    }
    return process;
}

/* Observe completion while reserving the leader's identity for subsequent group cleanup. */
bool process_poll(process_t *process, bool *exited)
{
    if (!process_valid(process)) return false;
    if (!exited) { errno = EINVAL; return false; }
    if (!process->reaped) {
        siginfo_t information = {0};
        int observed;
        do { observed = waitid(P_PID, (id_t)process->child, &information, WEXITED | WNOHANG | WNOWAIT); }
        while (observed < 0 && errno == EINTR);
        if (observed < 0) {
            int error = errno;
            if (error == ECHILD) process->lost = true;
            process_record_error(process, error);
            return false;
        }
        process->exited = information.si_pid == process->child;
    }
    *exited = process->exited;
    return true;
}

/* Inspect elapsed time independently of the child's current running/completed state. */
double process_elapsed_seconds(const process_t *process)
{
    if (!process_owner(process)) return -1;
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now)) return -1;
    return (double)(now.tv_sec - process->started.tv_sec) + (double)(now.tv_nsec - process->started.tv_nsec) / 1e9;
}

/* Share stop checks between caller-managed pipe polling and the ordinary wait loop. */
int process_interval(process_t *process, unsigned maximum_ms)
{
    if (!process_valid(process)) return -1;
    if (maximum_ms > INT_MAX) { errno = EINVAL; return -1; }
    if (process->error) return process_record_error(process, process->error);
    if (process->reaped) return 0;
    if (atomic_load(&process->cancel_requested) || (process->cancelled && process->cancelled(process->argument)))
        return process_record_error(process, ECANCELED);
    if (process->computation) {
        static const int errors[] = {
            [COMPUTATION_ACTIVE]           = 0,
            [COMPUTATION_COMPLETED]        = EALREADY,
            [COMPUTATION_CANCELLED]        = ECANCELED,
            [COMPUTATION_TIMED_OUT]        = ETIMEDOUT,
            [COMPUTATION_BUDGET_EXHAUSTED]  = E2BIG,
            [COMPUTATION_FAILED]           = EIO
        };
        computation_status_t state = computation_status(process->computation);
        if (state < COMPUTATION_ACTIVE || state > COMPUTATION_FAILED) return process_record_error(process, EINVAL);
        if (errors[state]) return process_record_error(process, errors[state]);
    }
    if (!process->timeout_ms) return (int)maximum_ms;
    double elapsed = process_elapsed_seconds(process);
    if (elapsed < 0) return process_record_error(process, errno);
    double remaining = (double)process->timeout_ms - elapsed * 1000;
    if (remaining <= 0) return process_record_error(process, ETIMEDOUT);
    if (remaining >= maximum_ms) return (int)maximum_ms;
    int interval = (int)remaining;
    return interval + (remaining > interval);
}

static bool process_signal(process_t *process, int signal_number, bool group)
{
    if (kill(group ? -process->child : process->child, signal_number) == 0 || errno == ESRCH) return true;
    process_record_error(process, errno);
    return false;
}

static bool process_reap(process_t *process)
{
    int status;
    pid_t reaped;
    do { reaped = waitpid(process->child, &status, 0); } while (reaped < 0 && errno == EINTR);
    if (reaped < 0) {
        int error = errno;
        if (error == ECHILD) process->lost = true;
        process_record_error(process, error);
        return false;
    }
    process->result.exit_code = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
    process->result.signal_number = WIFSIGNALED(status) ? WTERMSIG(status) : 0;
    process->exited = process->reaped = true;
    return true;
}

/* Retain identity throughout optional cooperative termination, then stop the group before reaping. */
bool process_stop(process_t *process, uint64_t grace_ms)
{
    if (!process_valid(process) || !process_duration_valid(grace_ms)) return false;
    if (process->reaped) return true;
    bool exited;
    if (!process_poll(process, &exited)) return false;
    if (grace_ms && !exited) {
        if (!process_signal(process, SIGTERM, false)) return false;
        struct timespec start, now;
        bool clock = clock_gettime(CLOCK_MONOTONIC, &start) == 0;
        while (clock) {
            if (!process_poll(process, &exited)) return false;
            if (exited || clock_gettime(CLOCK_MONOTONIC, &now)) break;
            double elapsed = (double)(now.tv_sec - start.tv_sec) * 1000 +
                             (double)(now.tv_nsec - start.tv_nsec) / 1000000;
            if (elapsed >= grace_ms) break;
            poll(NULL, 0, elapsed + 5 < grace_ms ? 5 : 1);
        }
    }
    if (!process_signal(process, SIGKILL, true) || !process_signal(process, SIGKILL, false)) return false;
    return process_reap(process);
}

/* Wait under shared stop conditions, preserving child exit codes independently of collection success. */
bool process_wait(process_t *process)
{
    if (!process_valid(process)) return false;
    if (process->reaped) { if (process->error) errno = process->error; return !process->error; }
    if (process->error) {
        int error = process->error;
        process_stop(process, error == ECANCELED || error == ETIMEDOUT ? process->grace_ms : 0);
        errno = error;
        return false;
    }
    if (process->exited) {
        bool exited;
        if (!process_poll(process, &exited)) return false;
        if (process->cleanup == PROCESS_CLEANUP_ALWAYS && !process_signal(process, SIGKILL, true)) return false;
        return process_reap(process);
    }
    for (;;) {
        int interval = process_interval(process, 10);
        int error = interval < 0 ? errno : 0;
        bool exited = false;
        if (!error && !process_poll(process, &exited)) error = errno;
        if (error) {
            process_stop(process, error == ECANCELED || error == ETIMEDOUT ? process->grace_ms : 0);
            errno = error;
            return false;
        }
        if (exited) {
            if (process->cleanup == PROCESS_CLEANUP_ALWAYS && !process_signal(process, SIGKILL, true)) return false;
            return process_reap(process);
        }
        if (poll(NULL, 0, interval) < 0 && errno != EINTR) {
            error = errno;
            process_record_error(process, error);
            process_stop(process, 0);
            errno = error;
            return false;
        }
    }
}

/* Request a sticky local stop without racing child signalling or waiting. */
void process_cancel(process_t *process)
{
    if (process) atomic_store(&process->cancel_requested, true);
}

/* Copy a completed status without exposing the owned child identity. */
bool process_result(const process_t *process, process_result_t *result)
{
    if (!process_valid(process)) return false;
    if (!result) { errno = EINVAL; return false; }
    if (!process->reaped) { errno = EBUSY; return false; }
    *result = process->result;
    return true;
}

/* Snapshot failure information without copying any application arguments or captured text. */
diagnostic_t *process_diagnostic(const process_t *process)
{
    if (!process_owner(process)) return NULL;
    int saved = errno;
    const char *domain = "process", *message = "Programme supervision failed";
    int code = process->error;
    if (!code && !process->reaped) { errno = EBUSY; return NULL; }
    if (!code && process->result.signal_number) {
        domain = "process.signal"; message = "Programme terminated by a signal"; code = process->result.signal_number;
    } else if (!code && process->result.exit_code) {
        domain = "process.exit"; message = "Programme returned a non-zero exit status"; code = process->result.exit_code;
    }
    diagnostic_t *diagnostic = code ? diagnostic_new(DIAGNOSTIC_ERROR, domain, code, message, NULL, NULL) : NULL;
    if (!code || diagnostic) errno = saved;
    return diagnostic;
}

/* Release ownership only after ordinary child cleanup; inherited or externally reaped copies cannot signal. */
bool process_free(process_t *process)
{
    if (!process) return true;
    int saved = errno;
    if (process->owner == getpid() && !process->lost && !process->reaped && !process_stop(process, 0)) {
        if (!process->lost) return false;
    }
    computation_free(process->computation);
    free(process);
    errno = saved;
    return true;
}
