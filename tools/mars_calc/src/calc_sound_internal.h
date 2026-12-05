/**
 * @file calc_sound_internal.h
 * @brief Private immediate keypad feedback using a prepared desktop audio stream.
 *
 * The calculator window binds capture-phase press handlers and a scoped accessibility activation hook to
 * its keypad, including resizing additions. The keypad owns this state. Desktop audio is prepared when
 * enabled and is never required by libmarscalc or numerical calculations. All calls belong to the GTK main
 * thread. No sound process, connection setup, file read or intentional delay occurs on a key press.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_sound_internal.h"
#endif
#ifndef MARS_CALC_SOUND_INTERNAL_H
#define MARS_CALC_SOUND_INTERNAL_H

#include <gtk/gtk.h>
#include <stdbool.h>

/** @brief Opaque sound state owned by the keypad; never free the borrowed handle. */
typedef struct _calc_sound_t calc_sound_t;

/**
 * @brief Attach immediate press feedback to every sensitive keypad button without changing button dispatch.
 * @param keypad Borrowed keypad widget, which owns the new hook and returned state.
 * @param assets Borrowed asset directory, copied immediately to locate the packaged button-tap.wav.
 * @param enabled Initial preference; true prepares audio before the first press, false leaves audio unloaded.
 * @return Borrowed state valid until keypad destruction; repeated binding reuses it. GLib allocation exhaustion is process-fatal.
 * Missing audio libraries, devices or assets leave calculation input usable and silent. No ownership transfers
 * to the caller, no network resources are accessed and no preferences are written. Pointer, touch and keyboard
 * presses share the prepared output; release does not sound twice. Popover contents and controls outside the
 * keypad are excluded. Call on the GTK main thread.
 */
calc_sound_t *calc_sound_bind(GtkWidget *keypad, const char *assets, bool enabled);

/**
 * @brief Prepare immediate feedback or disable it and close the audio stream.
 * @param sound Borrowed main-thread state from calc_sound_bind(); NULL is accepted.
 * @param enabled Whether future keypad button activations should sound.
 * No ownership transfers or preferences are written. Enabling opens audio asynchronously without an audible
 * preview; disabled or unavailable output stays silent and never queues a late click.
 */
void calc_sound_set_enabled(calc_sound_t *sound, bool enabled);

#endif
