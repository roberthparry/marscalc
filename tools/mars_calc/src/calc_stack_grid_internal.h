/**
 * @file calc_stack_grid_internal.h
 * @brief Private native register-grid rendering for the calculator display.
 *
 * The display requests a replacement grid from a committed controller snapshot. Row headers identify
 * registers and native formatting supplies complex components that share a line when they fit. This helper never evaluates
 * entries or changes the numerical stack; callers normally use the owning display interface.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_stack_grid_internal.h"
#endif
#ifndef MARS_CALC_STACK_GRID_INTERNAL_H
#define MARS_CALC_STACK_GRID_INTERNAL_H

#include <gtk/gtk.h>

#include "calc_engine.h"

/**
 * @brief Lay out native complex component text within a measured value viewport.
 * @param layout Borrowed Pango layout supplying the actual widget font and attributes; left unchanged.
 * @param components Borrowed native text, with at most one component-separating newline.
 * @param width Available viewport width in pixels, including the value cell's horizontal padding.
 * @return Newly allocated text with a space replacing the component newline when the complete value fits
 * with padding, or the original two-line layout otherwise. Release with g_free(). NULL input returns NULL.
 * This changes presentation only, measures at most one candidate and must run on the GTK main thread.
 */
char *calc_stack_value_text(PangoLayout *layout, const char *components, int width);

/**
 * @brief Prepare a parented register snapshot's component layout before its first painted frame.
 * @param grid Borrowed widget returned by calc_stack_grid_new(), with its display CSS ancestors installed.
 * @param width Existing value viewport width in pixels; unallocated widths leave the prepared text unchanged.
 * Updates labels using their inherited fonts without changing operands or widget ownership. Call only on the
 * GTK main thread. Subsequent viewport changes continue to reflow the snapshot automatically.
 */
void calc_stack_grid_reflow(GtkWidget *grid, int width);

/**
 * @brief Build the committed register grid, with X last and older registers above it.
 * @param calculator Borrowed controller, accessed exclusively on the GTK main thread while formatting.
 * @return Floating GtkGrid widget to parent, or NULL for invalid input or formatting/allocation failure.
 * Always contains at least T, Z, Y and X, with blank values for unused registers. Registers always use decimal
 * presentation; fraction, percentage and DMS affect only Ans. Short complex values share one line;
 * longer values use one line per visible component and follow viewport resizing.
 * Register rows keep their natural height, so compact rows can leave space below X without shrinking the display.
 * An italic i follows each imaginary component. A fixed right-hand marker
 * appears only while that inline unit is beyond the viewport. The display's shared bottom scrollbar moves
 * values and its answer together, leaving register headers fixed. No operands change.
 */
GtkWidget *calc_stack_grid_new(const calc_t *calculator);

/** @brief Direct indices of the register grid's three synchronised columns. */
typedef enum {
    CALC_STACK_HEADERS, /**< Register names, centred alongside their component lines. */
    CALC_STACK_VALUES, /**< Native value text, compacted to one line when it fits the viewport. */
    CALC_STACK_UNITS /**< Imaginary-unit markers aligned with the final component line. */
} calc_stack_column_t;

/**
 * @brief Borrow one column for owning-display integration and authorised GUI checks.
 * @param grid Borrowed widget returned by calc_stack_grid_new(); NULL is accepted.
 * @param column One of the three declared column indices.
 * @return Borrowed GtkGrid, or NULL for an invalid argument; valid until the snapshot is replaced or destroyed.
 * Each visual register occupies the same row index in all three columns. No ownership is transferred.
 */
GtkGrid *calc_stack_grid_column(GtkWidget *grid, calc_stack_column_t column);

/**
 * @brief Borrow the shared value-column horizontal adjustment for the display's single scrollbar.
 * @param grid Borrowed register snapshot; NULL is accepted.
 * @return Borrowed adjustment, or NULL for an invalid grid; valid while the grid exists. Do not unref it.
 * Call only on the GTK main thread; a scrollbar takes its own reference when this adjustment is installed.
 */
GtkAdjustment *calc_stack_grid_horizontal(GtkWidget *grid);

#endif
