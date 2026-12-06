/**
 * @file calc_help_formula_internal.h
 * @brief Private native mathematical illustrations shared by worked lessons and practice exercises.
 *
 * The Help sequence builder uses these widgets to display authored algebra with centred fraction bars,
 * nested fractions and superscripts. Rendering uses GTK and Pango only, without evaluating or parsing
 * calculator input, loading a browser or changing the calculation. Call on the GTK main thread.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_help_formula_internal.h"
#endif
#ifndef MARS_CALC_HELP_FORMULA_INTERNAL_H
#define MARS_CALC_HELP_FORMULA_INTERNAL_H

#include <gtk/gtk.h>
#include <stdbool.h>
#include <stddef.h>

/**
 * @brief Illustrate one worked lesson using its authored fraction and trailing algebra.
 * @param algebra Borrowed complete Unicode expression, also used as the accessible description.
 * @param numerator Borrowed numerator, or NULL for a single-line expression.
 * @param denominator Borrowed denominator when numerator is supplied; otherwise ignored.
 * @param suffix Borrowed algebra following the fraction, or NULL for none.
 * @return Floating themed panel for parenting; GTK owns all descendants afterwards. Strings are copied.
 * GTK allocation exhaustion follows its fatal policy. Long formulas scroll horizontally without wrapping.
 */
GtkWidget *calc_help_algebra_new(const char *algebra, const char *numerator,
                                const char *denominator, const char *suffix);

/**
 * @brief Illustrate a practice exercise's authored mathematical structure, including nested fractions.
 * @param index Zero-based practice index, shared by both entry modes.
 * @param degrees True for DEG formulas; false for RAD formulas.
 * @return Floating themed panel for exercises 8 onwards, or NULL for an earlier/invalid index.
 * Parent the returned widget; GTK owns its descendants. No state is accessed or evaluated. Allocation
 * exhaustion follows GTK's fatal policy. The accessible description retains the full question text.
 */
GtkWidget *calc_help_practice_algebra_new(size_t index, bool degrees);

#endif
