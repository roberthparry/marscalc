/**
 * @file number_hurwitz_inverse.h
 * @brief Declaration-only boundary for the native real inverse Hurwitz engine.
 *
 * The numerical controller borrows original sources through staged refinement and receives an escaped
 * independent result. This controlled interface exposes no private finite, collective-real, numerical
 * controller or callback representation; ordinary callers use number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_HURWITZ_INVERSE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_HURWITZ_INVERSE_INTERNAL_ACCESS immediately before this controlled interface"
#endif

#include <stdbool.h>
#include <stddef.h>

/** @brief Borrowed original real-only numerical component, whose storage remains in its owning module. */
typedef struct _numr_t numr_t;

/** @brief Private native finite result owner, whose representation remains hidden. */
typedef struct _numf_t numf_t;

/** @brief Private monotone inverse selection; no storage or public execution policy is exposed. */
typedef enum _number_zeta_inverse_kind_t {
    NUMBER_INVERSE_HURWITZ_SHIFT, /**< Positive shift root at a fixed real exponent above one. */
    NUMBER_INVERSE_HURWITZ_EXPONENT, /**< Exponent root above one at a fixed real shift at least one. */
    NUMBER_INVERSE_ZETA_DERIVATIVE, /**< Exponent root above one at a negative real Riemann-slope target. */
    NUMBER_INVERSE_ZETA_COUNT /**< Exclusive bound for private dispatch. */
} number_zeta_inverse_kind_t;

/**
 * @brief Solve a native monotone Hurwitz inverse or its Riemann derivative member at an explicit budget.
 * @param target Borrowed live positive real Hurwitz target, or a negative real zeta-derivative target,
 * unchanged and never retained. Named inputs regenerate
 * at each work budget; original exact near-one differences must be formed before finite capture.
 * @param parameter Borrowed fixed real exponent greater than one for a shift root, or fixed shift at least
 * one for an exponent root. At shift one the target must exceed one. Supply exact one for the derivative
 * member; its fixed parameter is not a public argument. The original owner remains unchanged.
 * @param kind Valid private branch selection, unchanged.
 * @param precision Requested significant result bits, from one through8192, unchanged together with defaults.
 * @return Independent escaped numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Fixed exponents two and three reuse monotone Gamma-family enclosures. Other branches retain bracketed
 * Newton work and independent wider agreement, an experimental rather than universal rounding certificate.
 * No external numerical engine, original-source mutation, retained caller pointer or temporary address escape
 * is permitted. Immutable independent calls are reentrant; neither host rounding nor defaults may change.
 */
numf_t *numf_hurwitz_inverse(const numr_t *target, const numr_t *parameter,
                             number_zeta_inverse_kind_t kind, size_t precision);
