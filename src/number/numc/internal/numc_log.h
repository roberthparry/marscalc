/**
 * @file numc_log.h
 * @brief Private exact-source logarithm coordinator shared by Numc's elementary dispatch.
 *
 * Only Numc's implementation consumes this declaration. Integer/rational source components retain
 * their exact squared norm before finite logarithm evaluation. Public callers use number-t.h and
 * other modules use the controlled numerical facade without access to this implementation header.
 */
#pragma once
#if !defined(MARS_NUMC_LOG_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMC_LOG_INTERNAL_ACCESS immediately before this header"
#endif

#include <stddef.h>

/** @brief Opaque Cartesian owner containing two independently owned Numr components. */
typedef struct _numc_t numc_t;

/**
 * @brief Try a logarithm-family operation using the exact norm of integer/rational components.
 * @param source Borrowed valid Cartesian source, unchanged and never retained.
 * @param operation Valid internal elementary identity; unsupported families are declined.
 * @param precision Valid final significant precision for both result components.
 * @param[out] result Required fresh slot assigned an independent numc_free() owner on success.
 * @return One on success, zero for another family or floating source components, minus one with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. Exact arithmetic proves radial zeros before finite work; guarded
 * logarithm and angular enclosures decide final rounding. Default precision and host mode are
 * unchanged; temporary workspace results are captured before return and immutable calls are reentrant.
 */
int numc_log_exact(const numc_t *source, unsigned operation, size_t precision, numc_t **result);
