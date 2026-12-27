/**
 * @file numc_error.h
 * @brief Module-private direct complementary-error tail with an explicit Cartesian radius.
 *
 * Numc's entire forward error family and its inverse residual coordinator share this bounded
 * tail. No concrete storage is exposed. Value-layer callers use number_numeric.h;
 * ordinary users use the public number-t.h mathematical entries.
 */
#pragma once
#if !defined(MARS_NUMC_ERROR_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMC_ERROR_INTERNAL_ACCESS immediately before this header"
#endif

#include <stddef.h>

/** @brief Opaque finite component owner; release work results with numf_free(). */
typedef struct _numf_t numf_t;

/**
 * @brief Attempt a bounded direct complementary tail without subtraction from one.
 * @param real Borrowed live finite real argument, unchanged and never retained.
 * @param imaginary Borrowed live finite imaginary argument, unchanged and never retained.
 * @param working Valid requested significant binary work budget.
 * @param[out] result Required two-slot destination changed only on success; release both owners with numf_free().
 * @param[out] error Required destination for a strict absolute component-error exponent, written only on success.
 * @return One for an enclosed approximation, zero outside the proved region or resource bound, minus one
 * with allocation/range failure. No public owner is created, scratch does not escape, and independent
 * immutable calls with separate destinations are reentrant. Defaults and host mode are unchanged.
 */
int numc_error_tail_work(const numf_t *real, const numf_t *imaginary, size_t working,
                           numf_t **result, __int128 *error);
