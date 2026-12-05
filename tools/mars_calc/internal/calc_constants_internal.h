/**
 * @file calc_constants_internal.h
 * @brief Controlled internal symbolic constant descriptions and precision-aware calculator materialisation.
 *
 * Shares the additional named constants between the parser, numeric constant buttons and discovery menu.
 * Native number_t operations provide all digits; no fixed decimal approximations or mathematical text
 * evaluation is used. Calls follow the calculator's serialised numeric-context convention.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_constants_internal.h"
#endif
#ifndef MARS_CALC_CONSTANTS_INTERNAL_H
#define MARS_CALC_CONSTANTS_INTERNAL_H

#include "calc_engine.h"

/** @brief Additional symbolic constants displayed after the two function groups. */
enum { CALC_NAMED_CONSTANTS = 4 };

/** @brief Immutable description of a mathematical constant, not a function call. */
typedef struct {
    const char *symbol; /**< Compact button caption. */
    const char *name; /**< Parseable calculator constant name. */
    const char *description; /**< Full name for discovery, tooltips and accessibility. */
} calc_named_constant_t;

/**
 * @brief Borrow an additional constant in fixed priority order.
 * @param index Zero-based position, less than CALC_NAMED_CONSTANTS.
 * @return Immutable process-lifetime description, or NULL outside the range. No ownership transfers.
 */
const calc_named_constant_t *calc_constant_at(unsigned index);

/**
 * @brief Resolve a calculator constant-button identity to its symbolic Infix entry spelling.
 * @param name Borrowed canonical button name; NULL and unknown names are accepted.
 * @return Borrowed process-lifetime symbol, or NULL when no constant-button identity matches.
 * Uses a fully occupied static perfect hash, performs no numerical work and changes no precision or state.
 */
const char *calc_constant_symbol(const char *name);

/**
 * @brief Resolve native named constants, including Catalan and Apéry, at working precision.
 * @param name Borrowed exact name.
 * @param bits Working precision from 53 to 262176 bits, including guards; used for finite inexact constants.
 * @param value Required output receiving a live number; release with num_destroy(), including immortal aliases.
 * @return True for a recognised name; numerical failure/cancellation then yields NUM_NAN. False for an unknown
 * name, invalid precision or NULL output, with NUM_NAN stored when an output is available.
 * @note Includes every constant supported by num_constant_value(), without changing the caller's default.
 * Exact and non-finite immortal constants are
 * shared without allocation. Finite inexact constants retain their native identities at the requested precision.
 * No text is parsed as mathematics.
 */
bool calc_constant_value(const char *name, unsigned bits, number_t *value);

#endif
