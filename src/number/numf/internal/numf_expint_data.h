/**
 * @file numf_expint_data.h
 * @brief Private native generated coefficients for Numf's bounded short E1 evaluation.
 *
 * Only the owning Numf implementation reads these immutable fixed-grid digits. Regenerate them
 * with tools/generate_expint_data.c; independent developer checks use wider numerical references.
 * Other modules consume the declaration-only numerical facade and public callers use number-t.h.
 */
#pragma once
#if !defined(MARS_NUMF_EXPINT_DATA_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMF_EXPINT_DATA_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdint.h>

/**
 * @brief Fixed shape of the directly indexed dyadic E1 moment and exponential tables.
 */
enum {
    /** @brief Sixteen dyadic anchors per binade from1/16 through the inclusive1024 endpoint. */
    NUMF_EXPINT_E1_ROWS = 225,
    /** @brief Stored factorial/moment prefix length; bounded runtime paths choose their required degree. */
    NUMF_EXPINT_SERIES_TERMS = 33
};

/**
 * @brief Immutable positive Stieltjes moments in least-significant-word-first126-fractional-bit form.
 *
 * Each coefficient differs from its mathematical moment by at most two grid units. Row indexing is
 * direct, with33 adjacent degrees per anchor. Storage has static lifetime and is never released.
 */
extern const uint64_t numf_expint_e1_digits[NUMF_EXPINT_E1_ROWS * NUMF_EXPINT_SERIES_TERMS][2];

/**
 * @brief Immutable exact floors of2^126/n! in least-significant-word-first word pairs.
 *
 * Exponential reduction uses the necessary initial prefix only. Storage has static lifetime,
 * contains no reference-engine digits and is never released or mutated.
 */
extern const uint64_t numf_expint_exp_digits[NUMF_EXPINT_SERIES_TERMS][2];
