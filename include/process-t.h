/**
 * @file process-t.h
 * @brief Owned native child processes with explicit streams, stopping and completion.
 *
 * process_t launches one programme from literal arguments, supervises its lifetime and owns reaping it.
 * Standard streams may be inherited, discarded, redirected to files or connected to borrowed descriptors.
 * Applications retain control of output collection and its size limits. No shell, background thread, global
 * signal handler or change to the parent's environment or working directory is introduced.
 *
 * Each child starts in its own process group. Ordinary waits can terminate remaining members before reaping
 * the leader; cancellation and explicit stopping always do so. Descendants which leave the group are outside
 * this guarantee. The caller must not reap the child elsewhere or ignore SIGCHLD/use SA_NOCLDWAIT while it lives.
 * This native Linux interface does not provide a security sandbox or impose memory/CPU limits.
 *
 * Serialise operations on a handle, except process_cancel(), which may overlap another operation while its
 * lifetime is protected. Call process_free() for each owned handle. Processes do not complete or fail a shared
 * computation_t automatically. UTF-8 interpretation, application protocols and service management belong to callers.
 */
#ifndef MARS_PROCESS_H
#define MARS_PROCESS_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "computation-t.h"
#include "diagnostic-t.h"

/** @brief Owned child and completion state; release with process_free(), never with free(). */
typedef struct _process_t process_t;

/** @brief Source or destination for one standard stream; zero initialisation inherits that stream. */
typedef enum {
    PROCESS_IO_INHERIT,    /**< Retain the corresponding standard descriptor. */
    PROCESS_IO_NULL,       /**< Read or write the system null device. */
    PROCESS_IO_FILE,       /**< Open path in the child's working directory; output is created/truncated privately. */
    PROCESS_IO_DESCRIPTOR, /**< Duplicate descriptor without transferring or closing the caller's descriptor. */
    PROCESS_IO_STDOUT      /**< Standard error only: share the child's configured standard output and file offset. */
} process_io_mode_t;

/** @brief Copied stream description; path and descriptor are borrowed only during process_new(). */
typedef struct {
    process_io_mode_t mode; /**< Required valid mode; irrelevant fields are ignored. */
    const char *path; /**< Non-empty path for PROCESS_IO_FILE; a final symbolic link is rejected. */
    int descriptor; /**< Non-negative open descriptor for PROCESS_IO_DESCRIPTOR, including 0, 1 or 2. */
} process_io_t;

/** @brief Policy for remaining group members after direct-child status is collected without a supervision error. */
typedef enum {
    PROCESS_CLEANUP_ALWAYS,    /**< Terminate the owned group before every reap, including successful collection. */
    PROCESS_CLEANUP_ON_FAILURE /**< Leave the group alone on successful wait, including a non-zero exit or signal. */
} process_cleanup_t;

/**
 * @brief Poll application cancellation in ordinary calling code.
 * @param argument Borrowed context supplied in process_options_t; never released by this module.
 * @return True to stop waiting with ECANCELED, otherwise false. Return promptly and do not re-enter this handle.
 * A signal handler may set a signal-safe flag for this callback to read; it must not invoke process operations.
 */
typedef bool (*process_cancel_callback_t)(void *argument);

/** @brief Constructor options; NULL or zero initialisation inherits streams/environment and gives no local deadline. */
typedef struct {
    const char *directory; /**< Optional child working directory; borrowed only during construction. */
    const char *const *environment; /**< Optional complete NULL-terminated environment; NULL inherits the parent. */
    process_io_t input; /**< Standard input configuration. */
    process_io_t output; /**< Standard output configuration. */
    process_io_t errors; /**< Standard error configuration. */
    const int *descriptors; /**< Optional borrowed sources copied to child descriptors 3, 4, ... in array order. */
    size_t descriptor_count; /**< Number of descriptor sources; array and open sources are borrowed during construction. */
    uint64_t timeout_ms; /**< Zero disables the local deadline; otherwise measured from construction. */
    uint64_t stop_grace_ms; /**< Grace before hard stopping on cancellation/timeout; zero stops immediately. */
    process_cleanup_t cleanup; /**< Remaining-child policy for successful waits. */
    computation_t *computation; /**< Optional retained control; NULL inherits computation_current() if present. */
    process_cancel_callback_t cancelled; /**< Optional borrowed cancellation observer, retained until release. */
    void *argument; /**< Borrowed observer context, valid until release or the observer's last call. */
} process_options_t;

/** @brief Completed direct-child status; a non-zero signal distinguishes signal termination from normal exit. */
typedef struct {
    int exit_code; /**< Normal exit code, or minus one when terminated by a signal. */
    int signal_number; /**< Terminating signal number, or zero for normal exit. */
} process_result_t;

/**
 * @brief Start one programme without shell interpretation and acquire ownership of its child.
 * @param arguments Required NULL-terminated literal argument vector with non-empty arguments[0]; borrowed during call.
 * @param options Optional copied settings; input strings/vectors are not retained, except the documented observer context.
 * @return Owned handle, or NULL with errno on invalid input, allocation, clock, descriptor or spawn failure.
 * ENOENT covers a missing executable or required path; EOVERFLOW rejects unrepresentable durations/descriptor counts.
 * No child is left on failure. Bare executable names use the parent's PATH, even with a replacement child environment.
 * A stopped control or a true cancellation observer prevents launching and reports its stop error.
 * File outputs use mode 0600 when created; existing permissions are retained. Stream files may be truncated before
 * an unsuccessful exec. Filesystem operations and spawning themselves cannot be interrupted by the local deadline.
 * Explicit extra descriptors survive execution at 3 plus their array index; unrelated descriptors are closed.
 * Sources may repeat or overlap standard descriptors. Invalid sources report EBADF without launching a child.
 * Calls may run concurrently for independent handles; environment mutation and SIGCHLD policy remain caller-owned.
 */
process_t *process_new(const char *const arguments[], const process_options_t *options);

/**
 * @brief Observe direct-child termination without reaping it or ending output collection.
 * @param process Borrowed live handle, serialised against other lifecycle operations.
 * @param exited Required destination, changed only on success; true means the direct child has terminated.
 * @return True on observation, false with errno on invalid input, lost child ownership or operating-system failure.
 * An exited leader remains owned until process_wait(), process_stop() or process_free(). This reserves its identity
 * while a caller drains pipes or cleans up its group. This query does not poll cancellation or deadlines.
 */
bool process_poll(process_t *process, bool *exited);

/**
 * @brief Check stop conditions and obtain a polling interval within the local deadline.
 * @param process Borrowed live handle, serialised against lifecycle operations.
 * @param maximum_ms Maximum desired interval, from zero to INT_MAX; zero performs only a stop check.
 * @return Milliseconds to wait, or minus one with errno (including ECANCELED/ETIMEDOUT or a computation stop reason).
 * No sleeping, signalling or reaping occurs. Callers collecting output must check this between bounded reads and
 * stop/reap on failure. The observer and shared computation are polled even after direct-child exit, for pipe draining.
 */
int process_interval(process_t *process, unsigned maximum_ms);

/**
 * @brief Wait for the direct child, apply its cleanup policy and reap it exactly once.
 * @param process Borrowed live handle; exclude concurrent lifecycle calls and protect callback lifetimes.
 * @return True for a collected child status, including non-zero exits/signals; false with errno for infrastructure
 * failure or a stop condition. Cancellation/timeout first allows stop_grace_ms, then hard-stops the owned group.
 * Partial/output streams remain caller-owned. Repeated calls after successful collection are harmless. This does
 * not drain caller-owned pipes: collect them concurrently or use process_poll()/process_interval() before waiting.
 */
bool process_wait(process_t *process);

/**
 * @brief Stop the owned child/group and reap the direct child, independently of cancellation or deadlines.
 * @param process Borrowed live handle; exclude concurrent lifecycle operations.
 * @param grace_ms Zero sends SIGKILL immediately; otherwise first send SIGTERM to the leader and allow this many ms.
 * @return True after collection, including an already collected child; false with errno on invalid input, an
 * unrepresentable grace period, lost child ownership or signalling/reaping failure. The leader stays waitable until
 * final group cleanup. Descendants receive the final hard stop even when the leader exits during its grace period.
 */
bool process_stop(process_t *process, uint64_t grace_ms);

/**
 * @brief Request cancellation of this handle from another thread without signalling directly.
 * @param process Borrowed handle whose lifetime is protected; NULL is ignored.
 * @return No value. process_interval()/process_wait() observe the sticky request; other shared computations are unchanged.
 * This is not a signal-handler operation and does not itself wait for or reap a child.
 */
void process_cancel(process_t *process);

/**
 * @brief Inspect the collected direct-child status.
 * @param process Borrowed handle, serialised against lifecycle operations.
 * @param result Required output, changed only on success.
 * @return True after a wait/stop collected the child, otherwise false with EBUSY, EINVAL or ECHILD.
 * No signalling, reaping or ownership transfer occurs; the copied result outlives the handle.
 */
bool process_result(const process_t *process, process_result_t *result);

/**
 * @brief Read elapsed monotonic seconds since construction, including time spent collecting output.
 * @param process Borrowed live handle, serialised against destruction; NULL is rejected.
 * @return Non-negative seconds, or minus one with errno on invalid input, inherited-handle or clock failure.
 * No ownership transfers; this does not test cancellation or complete the process.
 */
double process_elapsed_seconds(const process_t *process);

/**
 * @brief Create an independent diagnostic for a recorded control error or unsuccessful child status.
 * @param process Borrowed live handle, serialised against lifecycle operations; NULL is rejected.
 * @return Owned diagnostic released with diagnostic_free(), or NULL for success, unfinished execution or allocation
 * failure. Success preserves errno; an unfinished handle sets EBUSY. Domains process, process.exit and process.signal
 * distinguish infrastructure errno, normal non-zero exit and signal termination. No arguments, environment or output
 * are copied into diagnostics. The returned object can outlive the handle and may be shared by retained references.
 */
diagnostic_t *process_diagnostic(const process_t *process);

/**
 * @brief Release an owned handle, hard-stopping and reaping any still-owned child first.
 * @param process Owned handle, or NULL; exclude concurrent access, including process_cancel().
 * @return True on release/NULL; false with errno if cleanup fails, retaining the handle for retry. An inherited copy
 * after fork is freed without signalling or reaping its parent's child. A foreign reaper is reported by other
 * operations as ECHILD; release still discards that no-longer-owned handle without signalling a reused identity.
 */
bool process_free(process_t *process);

#endif
