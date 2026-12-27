/**
 * @file number_lerch.h
 * @brief Declaration-only finite Lerch work shared by the numerical and Cartesian modules.
 *
 * Captured finite pairs and an absolute error exponent cross this controlled boundary. Storage,
 * source descriptors and callback controllers remain private. Ordinary users include number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_LERCH_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_LERCH_INTERNAL_ACCESS immediately before this controlled interface"
#endif

#include <stdbool.h>
#include <stddef.h>

#include "number-t.h"

/** @brief Opaque finite work owner; independent returned owners require numf_free(). */
typedef struct _numf_t numf_t;

/**
 * @brief Evaluate the exact rational generating function for shifted non-negative integer powers.
 * @param z Borrowed valid exact real or Cartesian argument, unchanged and never retained; one is a pole.
 * @param shift Borrowed valid exact real or Cartesian shift, unchanged and never retained.
 * @param degree Non-negative power through64, established by the composing family's admission checks.
 * @return Independent exact owner released with num_destroy(), or invalid with EDOM/ENOMEM/EOVERFLOW.
 * The rational continuation of sum_{n>=0}(n+shift)^degree*z^n is evaluated without floating capture
 * or numerical differentiation. Callers establish exactness and degree bounds; both inputs may alias.
 * Ordinary temporary scopes own the returned value. No precision-default or host-mode change occurs;
 * immutable independent calls are reentrant.
 */
number_t num_lerch_generating_polynomial(number_t z, number_t shift, unsigned degree);

/**
 * @brief Evaluate finite Lerch defining-series work with an analytic omitted-tail majorant.
 * @param sources Three borrowed coordinate pairs for z, s and a, captured at least32 bits wider
 * than working. Inputs remain live, unchanged and never retained. Real non-positive shifts are excluded.
 * @param real Whether every original source is mathematically real with positive shift.
 * @param working Guarded significant budget from64 through15936; final rounding belongs to the caller.
 * @param[out] result Required fresh pair assigned independent numf_free() owners only on success.
 * @param[out] error Required destination for the shared absolute arithmetic/tail error exponent.
 * @return True assigning both owners, or false with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE, preserving
 * destinations. Initial admission requires0<|z|<.99 and |s|,|a|<=128. At most65536 terms are used.
 * Integer powers avoid elementary logarithms. Conservative arithmetic allowances accompany the tail;
 * enclosing independent wider agreement remains experimental rather than universal rounding certification.
 * Work owners need capture or escape before workspace expiry. No external numerical engine, source/default
 * mutation or host-mode change occurs; immutable independent calls are reentrant.
 */
bool numc_lerch_work_parts(const numf_t *const sources[3][2], bool real, size_t working,
                           numf_t *result[2], __int128 *error);
