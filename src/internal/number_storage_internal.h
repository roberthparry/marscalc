/**
 * @file number_storage_internal.h
 * @brief Controlled, lossless numeric storage boundary for native application sessions.
 *
 * Numerical representation details remain in the number module. This interface preserves complete finite
 * values independently of mathematical display or expression parsing. Application callers must grant this
 * specific private access; ordinary callers should use number-t.h for numeric operations and display text.
 */
#if !defined(MARS_SHARED_NUMBER_STORAGE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_NUMBER_STORAGE_INTERNAL_ACCESS before including number_storage_internal.h"
#endif
#ifndef MARS_SHARED_NUMBER_STORAGE_INTERNAL_H
#define MARS_SHARED_NUMBER_STORAGE_INTERNAL_H

#include "number-t.h"

/**
 * @brief Encode a finite numeric value without rounding, expression evaluation or locale-dependent text.
 * @param value Borrowed value, including exact fractions and independently precise complex components.
 * @return Owned versioned storage record, released with string_free(), or NULL on failure or excessive size.
 * Complete binary values, signed zeros, significands and precisions are retained. Floating and complex values
 * use common record categories independently of their construction. Records are intended for bounded application
 * snapshots, not mathematical display. Access the value exclusively during encoding.
 */
string_t *number_storage_encode(number_t value);

/**
 * @brief Decode a bounded numeric storage record without changing the caller's working precision.
 * @param text Borrowed complete record returned by number_storage_encode(); never evaluated as an expression.
 * @return Owned finite number released with num_destroy(), or an invalid number for malformed/oversized input.
 * Accepts at most one MiB of encoded data and precision up to 1048576 bits, including earlier machine-specific
 * floating and complex records. No ownership is transferred.
 */
number_t number_storage_decode(const string_t *text);

#endif
