/**
 * @file package_marscalc_snap_internal.h
 * @brief Controlled staging interface shared by the calculator's native Snap distribution tools.
 *
 * Exposes operations on an already-built calculator payload, without exposing process, directory traversal
 * or dependency-parser storage. Only the calculator distribution tools under tools/mars_calc/tools/
 * consume this declaration-only application interface.
 */
#if !defined(MARS_CALC_SNAP_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_SNAP_INTERNAL_ACCESS immediately before including package_marscalc_snap_internal.h"
#endif
#ifndef MARS_CALC_SNAP_INTERNAL_H
#define MARS_CALC_SNAP_INTERNAL_H

#include <stdbool.h>

/**
 * @brief Stage the calculator's runtime libraries, desktop data and exact package attribution records.
 * @param root Borrowed absolute path to the read-only Ubuntu 24.04 SDK/runtime tree.
 * @param base Borrowed absolute path to the mounted core24 base used for dependency exclusion.
 * @param stage Borrowed absolute path to a private payload already containing the freshly built calculator.
 * @param dependencies Borrowed pathname of the isolated ldd output for the calculator and dynamic modules.
 * @param logs Borrowed existing private directory receiving package-query output and diagnostics.
 * @return True on complete staging; false on missing dependencies, escaped paths, unsupported file types,
 * allocation, process or file failures. Partial payloads remain for inspection. No SDK/base files are modified.
 * Call sequentially before packing. No ownership is transferred and no borrowed strings are retained.
 */
bool calc_snap_stage_runtime(const char *root, const char *base, const char *stage,
                             const char *dependencies, const char *logs);

#endif
