/**
 * @file numf_logint_data.h
 * @brief Controlled native scaled-Ei coefficient data for the isolated short Li experiment.
 *
 * Native1024-bit seed values and a derivative recurrence generate all entries. Read-only arrays
 * have static lifetime; reference engines are used solely by independent developer checks.
 */
#pragma once
#if !defined(MARS_NUMF_LOGINT_DATA_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMF_LOGINT_DATA_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdint.h>

/** @brief Number of directly indexed dyadic anchors from1/16 through1024. */
enum { NUMF_LOGINT_ROWS = 225 };

/** @brief Number of scaled-Ei Taylor coefficients retained at each anchor. */
enum { NUMF_LOGINT_TERMS = 34 };

/**
 * @brief Immutable magnitudes of scaled-Ei Taylor coefficients in126-fractional-bit word pairs.
 * Each magnitude has at most two grid units of absolute error; the corresponding mask supplies signs.
 * Storage is borrowed permanently and must never be changed or released.
 */
extern const uint64_t numf_logint_digits[NUMF_LOGINT_ROWS * NUMF_LOGINT_TERMS][2];

/**
 * @brief Immutable per-anchor coefficient sign masks; bit n denotes a negative degree-n coefficient.
 * Storage has static lifetime and is never modified or released.
 */
extern const uint64_t numf_logint_signs[NUMF_LOGINT_ROWS];
