/**
 * @file format_precision.h
 * @brief Private numerical display-budget synchronisation without mathematical type dependencies.
 *
 * The number module updates the shared display budget through the controlled internal facade whenever its global
 * arithmetic precision changes. Mask rendering reads the budget without retaining backend objects or callbacks.
 */
#ifndef MARS_FORMAT_PRECISION_H
#define MARS_FORMAT_PRECISION_H
#if !defined(MARS_FORMAT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Private header requires MARS_FORMAT_INTERNAL_ACCESS."
#endif

#include <stddef.h>

/** @brief Initial shared arithmetic and mask precision, measured in binary significand bits. */
enum { FMT_DEFAULT_PRECISION_BITS = 1024 };

/**
 * @brief Supply a validated global arithmetic precision for subsequent mask rendering.
 * @param bits Non-zero binary significand precision; copied without taking ownership.
 * @note Allocates nothing and publishes atomically; callers retain their arithmetic setter's threading rules.
 */
void fmt_precision_set_bits(size_t bits);

/**
 * @brief Read the global mask budget as decimal significant digits.
 * @return At least one decimal digit, using the arithmetic module's binary-to-decimal convention.
 * @note Allocates nothing, retains no inputs and is safe for concurrent readers.
 */
size_t fmt_precision_digits(void);

#endif
