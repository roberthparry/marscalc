/**
 * @file numf_error_inverse.h
 * @brief Module-private bounded short inverse-error kernels and their planning controls.
 *
 * Only numf's real inverse family consumes these declarations. The Number coordinator uses
 * the declaration-only number_math.h facade instead. These helpers retain source bits,
 * return independent work owners and never publish a public number or change numerical defaults.
 */
#pragma once
#if !defined(MARS_NUMF_ERROR_INVERSE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMF_ERROR_INVERSE_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>

/** @brief Opaque finite work owner; release independent results with numf_free(). */
typedef struct _numf_t numf_t;

/**
 * @brief Attempt a bounded two-word inverse series retaining the original dyadic source.
 * @param target Borrowed live captured finite target, unchanged and never retained.
 * @param complement True for inverse erfc, false for inverse erf.
 * @param precision Requested nearest-even budget through106 bits.
 * @param[out] result Required fresh slot assigned a numf_free() owner only on acceptance.
 * @return One for common endpoint rounding, zero for unsupported or ambiguous work, minus one
 * with EINVAL/ENOMEM/EOVERFLOW on failure. No source, defaults or host mode change; independent
 * immutable calls with separate destinations are reentrant.
 */
int numf_error_inverse_pair(const numf_t *target, bool complement, size_t precision, numf_t **result);

/**
 * @brief Attempt one enclosed complementary-tail correction at a short stored target.
 * @param target Borrowed exact positive dyadic complementary probability, unchanged and not retained.
 * @param point Borrowed positive53-bit seed in[5,100], unchanged and never trusted without a residual bound.
 * @param negative Whether to negate the enclosed positive inverse before rounding.
 * @param precision Requested nearest-even budget through106 bits.
 * @param[out] result Required fresh slot assigned a numf_free() owner only on acceptance.
 * @return One for common endpoint rounding, zero for unsupported or ambiguous work, minus one
 * with EINVAL/ENOMEM/EOVERFLOW on failure. No source, defaults or host mode change; scratch does
 * not escape and immutable inputs with separate destinations permit concurrent calls.
 */
int numf_error_inverse_tail(const numf_t *target, const numf_t *point, bool negative,
                              size_t precision, numf_t **result);

/**
 * @brief Plan a positive continued-fraction length with division-free continuants.
 * @param point Binary64-exact starting point in[5,100], borrowed by value and unchanged.
 * @return A positive length below80 with strict gap below2^-116, or zero outside the proved range.
 * Inflated arithmetic bounds apply in every host rounding mode; this allocation-free helper changes
 * no state and is reentrant. The caller must separately bound finite recurrence and residual work.
 */
unsigned numf_error_inverse_tail_length(long double point);
