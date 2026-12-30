/**
 * @file release_marscalc_internal.h
 * @brief Controlled process interface for the calculator's native distribution tools.
 *
 * Shared by the release and Snap coordinators and their process implementation under tools/mars_calc/tools/.
 * This declaration-only application interface exposes no process storage. Commands are passed as argument
 * vectors without a shell. POSIX descriptors are used solely for process-output redirection and advisory
 * locks; ordinary release content is read and written through the public file and string modules.
 */
#if !defined(MARS_CALC_RELEASE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_RELEASE_INTERNAL_ACCESS immediately before including release_marscalc_internal.h"
#endif
#ifndef MARS_CALC_RELEASE_INTERNAL_H
#define MARS_CALC_RELEASE_INTERNAL_H

#include <stdbool.h>

/**
 * @brief Install interrupt handlers which request cancellation of the current release phase.
 * @return True on success; false if a POSIX signal handler cannot be installed, with errno set.
 * Call once in the single-threaded coordinator before launching children. No ownership is transferred.
 */
bool release_process_init(void);

/**
 * @brief Execute one command synchronously, recording its output without interpreting shell text.
 * @param directory Borrowed working directory, or NULL to retain the current directory.
 * @param log Borrowed output pathname; created or truncated with private permissions.
 * @param arguments Borrowed NULL-terminated argument vector, including the executable name.
 * @return True only for a zero exit status; false on interruption, non-zero exit or process/I/O failure.
 * Strings remain caller-owned. A handled interruption requests termination of the child process group. Make jobserver and
 * inherited SDK overrides are removed from the copied child environment; the parent remains unchanged.
 * Phases specify their own build/test parallelism. Cancellation grants the child leader one second to stop,
 * then stops any remaining members of its owned group before collecting it.
 */
bool release_process_run(const char *directory, const char *log, const char *const arguments[]);

/**
 * @brief Acquire a non-blocking exclusive advisory lock for a release workspace or disposable root.
 * @param path Borrowed lock pathname; a private regular file is created if absent, never through a final symlink.
 * @return Owned close-on-exec descriptor, or -1 with errno set. Close the descriptor to release the lock.
 * The lock is released by the kernel on process termination; the empty lock file may remain on disk.
 */
int release_process_lock(const char *path);

/**
 * @brief Report whether the coordinator has received an interrupt or termination request.
 * @return True after a handled signal, otherwise false. Safe in the single-threaded coordinator; no ownership changes.
 */
bool release_process_interrupted(void);

#endif
