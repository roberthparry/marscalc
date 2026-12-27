/**
 * @file format_precision_internal.h
 * @brief Controlled precision synchronisation from the number module to format masks.
 *
 * Exposes only the type-independent display-budget contract. Public formatting callers use format-t.h;
 * numerical callers configure the existing number-t.h precision API.
 */
#ifndef MARS_SHARED_FORMAT_PRECISION_INTERNAL_H
#define MARS_SHARED_FORMAT_PRECISION_INTERNAL_H
#if !defined(MARS_SHARED_FORMAT_PRECISION_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Controlled facade requires MARS_SHARED_FORMAT_PRECISION_INTERNAL_ACCESS."
#endif

#include <stddef.h>

/** @brief Initial arithmetic and wildcard-mask precision, in significant binary bits. */
enum { FMT_DEFAULT_PRECISION_BITS = 1024 };

/**
 * @brief Publish the validated arithmetic budget used by subsequent wildcard mask rendering.
 * @param bits Non-zero significant binary precision, copied without retaining storage.
 * @return No value. This allocation-free atomic publication cannot fail and is safe for concurrent callers.
 * Existing compiled masks retain their syntax; their next rendering reads the updated budget.
 */
void fmt_precision_set_bits(size_t bits);

/**
 * @brief Read the wildcard-mask budget as a guaranteed decimal significant-digit count.
 * @return At least one digit, using the Number binary-to-decimal convention. Allocates nothing,
 * retains no storage and permits concurrent readers and precision publications.
 */
size_t fmt_precision_digits(void);

#endif
