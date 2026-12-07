/**
 * @file calc_sound_output_internal.h
 * @brief Private prepared PCM output for immediate calculator key feedback.
 *
 * The owning keypad supplies its decoded click once. A persistent, asynchronous desktop audio stream keeps
 * the output awake while enabled and mixes new presses into its next small buffer. All calls and audio
 * callbacks use the GTK main thread. This interface never evaluates input, saves preferences or opens files.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_sound_output_internal.h"
#endif
#ifndef MARS_CALC_SOUND_OUTPUT_INTERNAL_H
#define MARS_CALC_SOUND_OUTPUT_INTERNAL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/** @brief Owned main-thread audio stream state; release with calc_sound_output_free(). */
typedef struct _calc_sound_output_t calc_sound_output_t;

/**
 * @brief Retain a copy of one 48 kHz mono, native-endian signed 16-bit click.
 * @param samples Borrowed PCM frames, copied immediately. @param count Number of frames; must be non-zero.
 * @return Owned initially disabled output, or NULL for invalid input. GLib allocation exhaustion is process-fatal.
 * No audio connection is opened until enabled; the caller may release samples after this call.
 */
calc_sound_output_t *calc_sound_output_new(const int16_t *samples, size_t count);

/**
 * @brief Prepare or close the persistent desktop audio stream without blocking calculator input.
 * @param output Borrowed main-thread state. @param enabled True to connect and keep the audio device awake.
 * Disabling discards outstanding clicks and releases the connection. Missing audio remains silent and retries
 * in the background while enabled. No sound is played merely by enabling, and no ownership transfers.
 */
void calc_sound_output_enable(calc_sound_output_t *output, bool enabled);

/**
 * @brief Start one click in the next audio buffer, overlapping any preceding click rather than queuing it.
 * @param output Borrowed main-thread state; NULL is accepted.
 * Has no intentional delay, performs no file I/O or connection setup, and never blocks for playback. Disabled
 * or unavailable output drops the click immediately; it is never replayed after a connection is restored.
 */
void calc_sound_output_press(calc_sound_output_t *output);

/**
 * @brief Cancel callbacks, close desktop audio and release PCM and output state.
 * @param output Owned main-thread state; NULL is accepted. No application or calculator state changes.
 */
void calc_sound_output_free(calc_sound_output_t *output);

#endif
