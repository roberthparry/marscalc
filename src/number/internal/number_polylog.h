/**
 * @file number_polylog.h
 * @brief Controlled native integer-polylogarithm work and immutable lower coefficients.
 *
 * The public mathematical coordinator and the Cartesian implementation consume this declaration-only
 * facade. Real coefficients remain owned by Numf; no concrete real or complex layouts are exposed.
 * Public callers use number-t.h. Work results require the enclosing caller's final error rounding.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_POLYLOG_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_POLYLOG_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>

#include "number-t.h"

/** @brief Private finite owner; returned independent values are released with numf_free(). */
typedef struct _numf_t numf_t;

/**
 * @brief Evaluate a dilogarithm from its original public source at an explicit composing budget.
 * @param source Borrowed live original source, unchanged and never retained.
 * @param precision Valid requested final significant bits, independent of source storage.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Exact and named source coordinates and branch offsets survive refinement. No defaults or host mode
 * change; the ordinary scope policy applies and immutable calls are reentrant.
 */
number_t num_dilog_precision(number_t source, size_t precision);

/**
 * @brief Evaluate a non-negative integer polylogarithm at a composing family's explicit budget.
 * @param order Non-negative integer order through4096, unchanged; zero retains its exact identity.
 * @param source Borrowed original real or Cartesian source, unchanged and never retained.
 * @param precision Valid non-zero requested significant bits, independent of source storage.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Original exact offsets and named coordinates survive capture; explicit Cartesian zeros choose the
 * branch bank. Ordinary scope ownership applies. Sources, defaults and host mode stay unchanged;
 * immutable independent calls are reentrant. This does not extend the public negative-order domain.
 */
number_t num_polylog_precision(unsigned order, number_t source, size_t precision);

/**
 * @brief Prove a fractional-bit contraction for a captured finite magnitude.
 * @param source Borrowed finite capture, unchanged and never retained; either sign is allowed.
 * @param uncertain True admits an additional relative sixteen64-bit-grid units of capture uncertainty,
 * as used by a separately rounded squared Cartesian norm. False treats the supplied capture as exact.
 * @param[out] decay Required destination assigned d with |source|^256<2^-d on admission; zero
 * declines the contraction. Exact dyadic powers may attain the bound when uncertain is false.
 * @return True assigning a bound or decline, false with EINVAL/ENOMEM/EOVERFLOW on failure,
 * preserving decay. Zero and non-contracting inputs decline. Eight native rounded squares and
 * an explicit gap allowance prove the bound without host logarithms. No scratch pointer escapes,
 * defaults/host mode stay unchanged and independent immutable calls are reentrant.
 */
bool numf_polylog_decay_work(const numf_t *source, bool uncertain, size_t *decay);

/**
 * @brief Attempt real contracting integer-polylogarithm work on the shared fixed-word series grid.
 * @param order Positive integer order, at most4096.
 * @param source Borrowed finite real capture with magnitude at least2^-17 and below one, unchanged.
 * @param odd True selects Legendre chi's odd powers, false the ordinary polylogarithm.
 * @param working Guarded significant bits from128 through2048; source has32 extra capture bits.
 * @param[out] result Required fresh destination assigned an independent numf_free() work owner.
 * @param[out] error Required destination assigned the absolute arithmetic and omitted-tail exponent.
 * @return One after enclosed work, zero outside the admitted region, minus one with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. A single bounded word workspace reuses the existing series
 * multiplication, shifting and coefficient import. A proved power-of-two upper bound on |source|^256
 * decides admission and truncation. Source sign survives; only final publication needs an owning
 * finite value. The caller supplies final rounding from the returned absolute radius.
 * Workspace values need escape before retention; no source/default/host-mode change occurs and
 * immutable calls are reentrant.
 */
int numf_polylog_series_work(unsigned order, const numf_t *source, bool odd, size_t working,
                              numf_t **result, __int128 *error);

/**
 * @brief Attempt a contracting integer polylogarithm or odd-power Legendre chi series.
 * @param order Positive integer order, at most4096.
 * @param source Two borrowed finite source coordinates captured32 bits wider than working.
 * @param odd True selects only odd powers, false all positive powers.
 * @param working Valid guarded precision from64 through15936.
 * @param[out] result Required fresh pair assigned independent numf_free() owners only on success.
 * @param[out] error Required destination assigned the absolute omitted-tail/arithmetic exponent.
 * @return One on enclosure, zero outside |Re|,|Im|<1 or when an upper squared-norm contraction
 * does not prove |source|<1/sqrt(2); the real fixed-word path may admit its wider proved region. Return minus
 * one with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Final rounding and capture uncertainty belong to the caller.
 * Scratch needs capture or escape before workspace expiry. Inputs/defaults/host mode remain unchanged;
 * immutable calls are reentrant.
 */
int numc_polylog_disk_work(unsigned order, const numf_t *const source[2], bool odd, size_t working,
                           numf_t **result, __int128 *error);

/**
 * @brief Borrow the lower Jonquiere polynomial for a positive integer polylogarithm.
 * @param order Integer order from three through4096.
 * @param working Valid guarded precision, at most15936 bits.
 * @return Immutable process-lifetime array of order-1 coefficients zeta(order-k)/k!, or NULL
 * with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Never mutate or free a borrowed owner. Precision growth
 * preserves existing views and is synchronised; no default or source mutation occurs. Independent
 * immutable consumers are reentrant.
 */
const numf_t *const *numf_polylog_lower_borrow(unsigned order, size_t working);

/**
 * @brief Evaluate native principal integer-polylogarithm work on a finite Cartesian capture.
 * @param order Integer order from three through4096.
 * @param source Two borrowed finite coordinates, captured at least32 bits wider than working.
 * @param offset Optional original-source pair for source-1, with the same capture guarantee;
 * supply it near one to retain offsets lost by rounding source itself.
 * @param working Valid guarded significant bits from64 through15936.
 * @param[out] result Required fresh two-slot destination assigned independent numf_free() work owners.
 * @param[out] error Required destination assigned a common absolute error exponent on success.
 * @return True on success, false with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE, preserving destinations.
 * Contracting series, a logarithmic expansion and a reciprocal inversion polynomial use native
 * coefficients. Signed Cartesian zero chooses a cut bank; scalar callers supply negative zero for
 * the canonical lower bank. Final component rounding and exact real-axis zero identities belong to
 * the caller. Scratch follows its workspace and must escape before retention. Inputs, defaults and
 * host mode remain unchanged; immutable calls are reentrant.
 */
bool numc_polylog_integer_work(unsigned order, const numf_t *const source[2], const numf_t *const offset[2],
                                size_t working, numf_t **result, __int128 *error);
