/**
 * @file number_inverse.h
 * @brief Declaration-only continuation policy shared by native inverse-function coordinators.
 *
 * Number's mathematical families share a selected real germ, a straight target path and guarded
 * Cartesian Newton refinement. Concrete finite storage and temporary owners remain private. Ordinary
 * callers use the named inverse functions in number-t.h rather than this implementation interface.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_INVERSE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_INVERSE_INTERNAL_ACCESS immediately before including number_inverse.h"
#endif

#include <stddef.h>

#include "number-t.h"

/** @brief Direct indices identifying the supported real germs and their analytic continuations. */
typedef enum _number_inverse_kind_t {
    NUMBER_INVERSE_ZETA, /**< Continue the real Riemann-zeta inverse above its pole. */
    NUMBER_INVERSE_ZETA_SLOPE, /**< Continue the negative-target real inverse zeta derivative. */
    NUMBER_INVERSE_HURWITZ_S, /**< Continue the exponent inverse at a fixed shift. */
    NUMBER_INVERSE_HURWITZ_A, /**< Continue the shift inverse at a fixed exponent. */
    NUMBER_INVERSE_SINC, /**< Continue the decreasing normalised sinc branch on zero through one. */
    NUMBER_INVERSE_DILOG, /**< Continue the real principal dilogarithm inverse. */
    NUMBER_INVERSE_COUNT /**< Exclusive direct-dispatch bound. */
} number_inverse_kind_t;

/**
 * @brief Continue a selected inverse germ to a finite Cartesian target without changing caller precision.
 * @param target Borrowed finite target, unchanged and never retained.
 * @param parameter Borrowed fixed Hurwitz parameter, or exact one for a parameter-free family.
 * @param kind Valid direct-dispatch family index; its real germ selects the branch.
 * @param precision Requested significant bits from one through8192 for both final coordinates.
 * @return Independent scoped Number owner, released with num_destroy(), or an invalid handle with
 * EINVAL/EDOM/ERANGE or allocation errors. A real germ is continued along the straight target segment;
 * unresolved stationary points or step limits fail rather than select another branch. Independent
 * guarded solves must agree after final rounding; this experimental policy is not universal rounding
 * certification. No source/default/host-mode mutation occurs. Computation cancellation and work budgets
 * apply at bounded iteration boundaries, and immutable independent calls are reentrant.
 */
number_t number_inverse_continued(number_t target, number_t parameter,
                                   number_inverse_kind_t kind, size_t precision);

/**
 * @brief Share independently guarded Hurwitz value and exponent-slope work for inverse refinement.
 * @param exponent Borrowed original exponent, unchanged and never retained.
 * @param shift Borrowed original shift, unchanged and never retained.
 * @param[out] slope Required fresh destination for an independent num_destroy() owner; unchanged on failure.
 * @return Independent value owner released with num_destroy(), or invalid with EINVAL, EDOM, ERANGE or an
 * allocation error. Finite positive-real shifts share both expansions and their wider agreement; other inputs
 * retain the ordinary public families' limits and domain rules. Caller precision, scopes and host rounding
 * remain unchanged; independent immutable calls are reentrant and no temporary-region storage escapes.
 */
number_t number_inverse_hurwitz_pair(number_t exponent, number_t shift, number_t *slope);
