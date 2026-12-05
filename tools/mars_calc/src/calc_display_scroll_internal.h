/**
 * @file calc_display_scroll_internal.h
 * @brief Private shared horizontal scrolling for committed stack values and the editable answer row.
 *
 * The display owns one coordinator. Each native scrollable retains its own content extent, while the visible
 * bottom scrollbar spans the largest extent and moves both numeric panes. Register and unit columns stay fixed.
 * This interface changes presentation only; use the owning display rather than accessing it from window code.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_display_scroll_internal.h"
#endif
#ifndef MARS_CALC_DISPLAY_SCROLL_INTERNAL_H
#define MARS_CALC_DISPLAY_SCROLL_INTERNAL_H

#include <stdbool.h>
#include <gtk/gtk.h>

/** @brief Owned adjustment coordinator; all access belongs to the GTK main thread. */
typedef struct _calc_display_scroll_t calc_display_scroll_t;

/**
 * @brief Connect the answer editor and visible bottom scrollbar.
 * @param entry Borrowed editor scroller, alive until the coordinator is freed.
 * @param scrollbar Borrowed visible scrollbar; receives an independently owned shared adjustment.
 * @return Owned coordinator, released with calc_display_scroll_free(). No calculator values are accessed.
 */
calc_display_scroll_t *calc_display_scroll_new(GtkScrolledWindow *entry, GtkScrollbar *scrollbar);

/**
 * @brief Replace the committed stack's horizontal adjustment after a snapshot refresh.
 * @param scroll Borrowed coordinator. @param stack Borrowed adjustment, retained until replaced; NULL detaches it.
 * @note Old callbacks and references are released. Native panes may have different content widths. Passing
 * NULL leaves only the standalone entry/answer connected to the bottom scrollbar.
 */
void calc_display_scroll_stack(calc_display_scroll_t *scroll, GtkAdjustment *stack);

/**
 * @brief Release callbacks and owned adjustment references before destroying the display widgets.
 * @param scroll Owned coordinator; NULL is accepted. No calculator state or preferences change.
 */
void calc_display_scroll_free(calc_display_scroll_t *scroll);

#endif
