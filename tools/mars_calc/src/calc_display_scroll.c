/**
 * @file calc_display_scroll.c
 * @brief One bottom horizontal scrollbar for independently sized stack and answer content.
 *
 * The shared adjustment spans the widest native scrollable. A short row can reach its own end while a longer
 * row continues scrolling; its clamp must never shorten the global range. Re-entrancy guards keep allocation,
 * caret scrolling and user scrolling from feeding adjustment changes back into each other.
 */
#include <gtk/gtk.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_display_scroll_internal.h"

struct _calc_display_scroll_t {
    GtkAdjustment *shared, *entry, *stack;
    bool syncing;
};

static double calc_scroll_limit(GtkAdjustment *adjustment)
{
    return adjustment ? MAX(0, gtk_adjustment_get_upper(adjustment) - gtk_adjustment_get_page_size(adjustment)) : 0;
}

static void calc_scroll_apply(calc_display_scroll_t *scroll, double value)
{
    scroll->syncing = true;
    gtk_adjustment_set_value(scroll->entry, MIN(value, calc_scroll_limit(scroll->entry)));
    if (scroll->stack)
        gtk_adjustment_set_value(scroll->stack, MIN(value, calc_scroll_limit(scroll->stack)));
    scroll->syncing = false;
}

static void calc_scroll_shared(GtkAdjustment *adjustment, gpointer data)
{
    calc_display_scroll_t *scroll = data;
    if (!scroll->syncing)
        calc_scroll_apply(scroll, gtk_adjustment_get_value(adjustment));
}

static void calc_scroll_range(GtkAdjustment *adjustment, gpointer data)
{
    (void)adjustment;
    calc_display_scroll_t *scroll = data;
    if (scroll->syncing)
        return;
    double page = MAX(1, gtk_adjustment_get_page_size(scroll->entry));
    double limit = MAX(calc_scroll_limit(scroll->entry), calc_scroll_limit(scroll->stack));
    double value = MIN(gtk_adjustment_get_value(scroll->shared), limit);
    scroll->syncing = true;
    gtk_adjustment_configure(scroll->shared, value, 0, limit + page, 20, MAX(20, page * 0.9), page);
    scroll->syncing = false;
    calc_scroll_apply(scroll, value);
}

static void calc_scroll_source(GtkAdjustment *adjustment, gpointer data)
{
    calc_display_scroll_t *scroll = data;
    if (scroll->syncing)
        return;
    double value = gtk_adjustment_get_value(adjustment), limit = calc_scroll_limit(adjustment);
    /* A shorter pane's allocation clamp is not a request to move the longer pane back to its end. */
    if (value >= limit && gtk_adjustment_get_value(scroll->shared) > limit)
        return;
    gtk_adjustment_set_value(scroll->shared, value);
}

static void calc_scroll_connect(calc_display_scroll_t *scroll, GtkAdjustment *adjustment)
{
    g_signal_connect(adjustment, "changed", G_CALLBACK(calc_scroll_range), scroll);
    g_signal_connect(adjustment, "value-changed", G_CALLBACK(calc_scroll_source), scroll);
}

/* Give the visible scrollbar a range independent of either individual pane's content width. */
calc_display_scroll_t *calc_display_scroll_new(GtkScrolledWindow *entry, GtkScrollbar *scrollbar)
{
    calc_display_scroll_t *scroll = g_new0(calc_display_scroll_t, 1);
    scroll->entry = g_object_ref(gtk_scrolled_window_get_hadjustment(entry));
    scroll->shared = g_object_ref_sink(gtk_adjustment_new(0, 0, 1, 20, 1, 1));
    gtk_scrollbar_set_adjustment(scrollbar, scroll->shared);
    calc_scroll_connect(scroll, scroll->entry);
    g_signal_connect(scroll->shared, "value-changed", G_CALLBACK(calc_scroll_shared), scroll);
    return scroll;
}

/* Retain only the current snapshot's adjustment, disconnecting every replaced snapshot. */
void calc_display_scroll_stack(calc_display_scroll_t *scroll, GtkAdjustment *stack)
{
    if (scroll->stack == stack) return;
    if (scroll->stack) {
        g_signal_handlers_disconnect_by_data(scroll->stack, scroll);
        g_object_unref(scroll->stack);
    }
    scroll->stack = stack ? g_object_ref(stack) : NULL;
    if (scroll->stack)
        calc_scroll_connect(scroll, scroll->stack);
    calc_scroll_range(NULL, scroll);
}

/* Release all callbacks before the native widgets and their adjustments disappear. */
void calc_display_scroll_free(calc_display_scroll_t *scroll)
{
    if (!scroll)
        return;
    calc_display_scroll_stack(scroll, NULL);
    g_signal_handlers_disconnect_by_data(scroll->entry, scroll);
    g_signal_handlers_disconnect_by_data(scroll->shared, scroll);
    g_object_unref(scroll->entry);
    g_object_unref(scroll->shared);
    g_free(scroll);
}
