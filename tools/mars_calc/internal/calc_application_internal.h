/**
 * @file calc_application_internal.h
 * @brief Controlled application entry point shared by the desktop launcher and native GUI fixtures.
 *
 * Exposes only the blocking GUI entry operation. Controller storage, window representations and callback
 * state remain private to the GUI implementation. Headless numeric clients use calc_engine.h instead.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_application_internal.h"
#endif
#ifndef MARS_CALC_APPLICATION_INTERNAL_H
#define MARS_CALC_APPLICATION_INTERNAL_H

/**
 * @brief Run the native calculator application until its windows close or an optional smoke test finishes.
 * @param argc Number of arguments supplied to GTK.
 * @param argv Borrowed argument vector, valid throughout the call; GTK may process its options.
 * @param smoke_path Optional borrowed PNG output path. When non-NULL, exercise widgets, save a verification
 * image and exit; the caller must keep the path valid throughout the call. NULL starts ordinary desktop use.
 * @return Process status: zero on success, non-zero on application, asset or smoke-test failure.
 * GTK and window resources are released before returning. Call on the process's GTK main thread.
 * Allocation exhaustion follows GTK's process-fatal policy. No ownership of arguments is transferred.
 */
int calc_gui_run(int argc, char **argv, const char *smoke_path);

#endif
