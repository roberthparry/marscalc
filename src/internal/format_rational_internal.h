/**
 * @file format_rational_internal.h
 * @brief Controlled exact-rational bridge from numerical adapters to compiled format masks.
 *
 * Numerical adapters pass borrowed exact values without decimal conversion or access to the formatter's private
 * representation. Ordinary callers use format-t.h and FMT(); this interface owns no numerical state.
 */
#ifndef MARS_SHARED_FORMAT_RATIONAL_INTERNAL_H
#define MARS_SHARED_FORMAT_RATIONAL_INTERNAL_H
#if !defined(MARS_SHARED_FORMAT_RATIONAL_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Controlled facade requires MARS_SHARED_FORMAT_RATIONAL_INTERNAL_ACCESS."
#endif

#include "format-t.h"
#include "number-t.h"

/**
 * @brief Identify masks containing a numerical fraction section.
 * @param options Borrowed field options, possibly NULL or without a mask.
 * @return True when at least one section formats a fraction; false otherwise. Allocates nothing, retains no
 * inputs and is reentrant. The bounded section list is independent of the numerical value.
 */
bool fmt_mask_has_fraction(const fmt_options_t *options);

/**
 * @brief Render a borrowed canonical rational with exact section comparisons and fraction approximation.
 * @param options Borrowed field options containing a compiled mask, valid throughout this call.
 * @param value Borrowed canonical rational, not modified or retained; its denominator must be positive.
 * @param[out] error Optional diagnostic destination; failure messages have static lifetime.
 * @return Owned text released with string_free(), or NULL for invalid input, unsupported range or allocation
 * failure. Scratch is local and released before returning; independent calls are reentrant.
 */
string_t *fmt_mask_rational(const fmt_options_t *options, number_t value, fmt_error_t *error);

#endif
