/**
 * @file number_format_internal.h
 * @brief Controlled precision-preserving numeric presentation for typed format consumers.
 *
 * Exposes the number module's established pretty/scientific rendering without disclosing backend storage.
 * Define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS immediately before inclusion. Ordinary callers use number-t.h.
 */
#ifndef MARS_SHARED_NUMBER_FORMAT_INTERNAL_H
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_H

#if !defined(MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Private header requires MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS."
#endif

#include "string-t.h"
#include "number-t.h"

/**
 * @brief Render a borrowed numeric value with the established n/N presentation conventions.
 * @param value Borrowed shallow numeric handle; not retained, mutated or destroyed.
 * @param presentation 'n' for native pretty output or 'N' for native scientific output.
 * @param precision Non-negative requested precision, or -1 for backend defaults; exact values retain their exact form.
 * @return Owned text released with string_free(), or NULL for an unsupported presentation, invalid value or allocation failure.
 * @note Preserves backend precision and native complex conventions. Independent calls use no shared scratch state.
 */
string_t *numi_format_value_text(number_t value, char presentation, int precision);

/**
 * @brief Render an integer exactly unless its size makes a bounded scientific display necessary.
 * @param value Borrowed finite real integer; never changed, retained or destroyed.
 * @param digits Positive number of significant decimal digits for an oversized integer.
 * @return Owned text released with string_free(), or NULL for unsuitable input, precision or allocation failure.
 * Integers below max(65536, current working precision) bits retain their complete exact spelling. Larger
 * integers use a temporary floating-point copy with guard bits, rounded only for display. Arithmetic and
 * ordinary number conversions remain exact. Independent calls use local scratch storage.
 */
string_t *numi_format_integer_display_text(number_t value, int digits);

/**
 * @brief Borrow real and imaginary components for presentation without applying the rational-size budget.
 * @param value Borrowed numeric handle; must remain alive and unchanged while either component is used.
 * @param[out] real Required destination for a borrowed real component; never destroy, retain or mutate this alias.
 * @param[out] imaginary Required distinct destination for a borrowed imaginary component, with the same lifetime.
 * @return True on success, false for invalid input or destinations; failure leaves destinations unchanged.
 * @note Exact components keep their exact storage irrespective of the current default precision. Fixed-precision
 * complex parts are returned as inline scalar values, and real inputs have an exact zero imaginary component.
 * No allocation or numeric-context change occurs; independent calls follow the input's ordinary threading rules.
 */
bool numi_format_borrow_parts(number_t value, number_t *real, number_t *imaginary);

/**
 * @brief Present an exact rational or a convincing rational approximation without changing the operand.
 * @param value Borrowed finite real; never retained, mutated or destroyed.
 * @param precision Selected binary precision from 53 to 262144; agreement uses this full precision.
 * @param digits Selected significant decimal digits, from 17 to 78914, used to recognise terminal repetition.
 * @param mixed True to render improper fractions as a signed whole part followed by a proper Unicode fraction.
 * @return Owned native fraction text, released with string_free(), or NULL when no convincing bounded fraction
 * is available, the input is unsuitable, allocation fails or the current computation is stopped.
 * @note Exact operands are rendered without a denominator-size limit or rounding. For inexact inputs,
 * reduced denominators have at most floor(2*digits/3) digits. Large terminating-decimal denominators
 * containing both factors two and five are rejected from 10000 upwards. Continued fractions require a strong
 * error margin; repeated groups must reach the selected digit
 * boundary and still pass the full-precision agreement check. Scratch state is local, the caller's numeric
 * precision is preserved, and computation checkpoints bound the search to 8192 continued-fraction terms.
 */
string_t *numi_format_fraction_text(number_t value, unsigned precision, unsigned digits, bool mixed);

#endif
