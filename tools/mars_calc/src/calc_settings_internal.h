/**
 * @file calc_settings_internal.h
 * @brief Private native calculator settings popover and its borrowed widget bindings.
 *
 * The window wires these controls to the existing calculator controller and bounded preference store.
 * Settings construction owns layout only; it never evaluates expressions or changes persisted settings.
 * All calls and widget access belong to the GTK main thread. The parented menu button owns its popover.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_settings_internal.h"
#endif
#ifndef MARS_CALC_SETTINGS_INTERNAL_H
#define MARS_CALC_SETTINGS_INTERNAL_H

#include <gtk/gtk.h>

#include "calc_preferences.h"

/**
 * @brief Build the native precision slider shared by Settings and the isolated Help demonstration.
 * @param bits Initial selection; values above 6656 remain recorded while the thumb is clamped to its maximum.
 * @return Floating GtkScale for parenting, with native dragging and shared offered-step track/keyboard behaviour.
 * Allocation exhaustion is process-fatal. Requires the GTK main thread. No calculator controller or persistent
 * settings are accessed; callers connect value-changed to their own display or precision application handler.
 */
GtkWidget *calc_settings_precision_new(unsigned bits);

/** @brief Borrowed controls owned by button; no individual widget references need releasing after parenting. */
typedef struct {
    GtkWidget *button; /**< Floating gear menu button, transferred to the window header. */
    GtkWidget *popover; /**< Owned settings surface containing every persistent calculator setting. */
    GtkWidget *close_button; /**< Direct dismissal button, kept alongside the settings heading. */
    GtkWidget *mode; /**< Infix/RPN selector. */
    GtkWidget *skin; /**< Shared appearance selector. */
    GtkWidget *angles; /**< Radians/degrees selector. */
    GtkWidget *sound; /**< Optional keypad-click switch; off by default. */
    GtkWidget *precision; /**< Shared precision-step slider. */
    GtkWidget *custom; /**< Custom precision value editor. */
    GtkWidget *custom_units; /**< Custom precision bits/digits selector. */
    GtkWidget *custom_apply; /**< Explicit custom precision application button. */
} calc_settings_widgets_t;

/**
 * @brief Build the gear menu and initialise all settings without connecting application callbacks.
 * @param preferences Borrowed validated initial values, not retained.
 * @param skins Borrowed NULL-terminated skin-name array in stable catalogue order; strings are copied by GTK.
 * @return Widget bindings; button is a floating GTK widget for parenting. Invalid arguments return zeroed bindings.
 * @note After parenting, the caller borrows these widgets until the window is destroyed. No separate state is allocated.
 */
calc_settings_widgets_t calc_settings_new(const calc_preferences_t *preferences, const char *const *skins);

/**
 * @brief Project the selected precision without replacing an above-range custom value by its thumb position.
 * @param range Borrowed precision slider, or NULL for no action; used only on the GTK main thread.
 * @param bits Selected binary precision, retained independently of the clamped visual position.
 * @return Nothing. Records above-range selection so the next slider interaction adopts its maximum first.
 * Does not change calculator state or transfer ownership. Programmatic value notifications remain synchronous;
 * callers suppress their own change callbacks while projecting settings.
 */
void calc_settings_precision_sync(GtkRange *range, unsigned bits);

#endif
