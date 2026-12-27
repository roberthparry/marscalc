/**
 * @file number_presentation.h
 * @brief Controlled human numerical presentation shared by Number's optional output adapters.
 *
 * The printf extension and typed formatter consume this declaration-only interface. It retains exact
 * scalar fraction spelling and rounds finite decimal output natively. Applications use number-t.h;
 * neither private numerical storage nor formatter dispatch representations cross this boundary.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_PRESENTATION_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_PRESENTATION_INTERNAL_ACCESS immediately before this header"
#endif

#include "number-t.h"

/**
 * @brief Produce human numerical text without mutating a borrowed value.
 * @param value Live Number handle borrowed for this call, never retained or consumed.
 * @param precision Significant decimal digits for general output or decimal places for scientific output;
 * a negative value requests the stored source budget. Exact scalar values ignore this parameter.
 * @param scientific Whether floating and non-real complex coordinates use scientific notation.
 * @return Independent string_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW on failure. Named identities
 * refine decimal endpoints; ordinary points and exact fractions retain their value. Sources and defaults
 * remain unchanged. Independent immutable inputs are reentrant; the optional MARS string module is required.
 */
string_t *num_format_presentation(number_t value, int precision, bool scientific);
