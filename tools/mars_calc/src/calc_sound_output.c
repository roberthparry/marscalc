/**
 * @file calc_sound_output.c
 * @brief Persistent low-latency PCM playback for calculator key presses.
 *
 * Uses PulseAudio's asynchronous GLib integration, also supported by PipeWire's PulseAudio service. The
 * stream remains active with silent buffers while feedback is enabled, so an idle output need not wake for
 * each press. Eight bounded overlapping voices avoid serialised clicks. Optional runtime ABI declarations
 * keep audio development packages out of the build; no player process, worker thread or per-key I/O is used.
 */
#include <dlfcn.h>
#include <glib.h>
#include <limits.h>
#include <string.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_sound_output_internal.h"

/* Stable libpulse ABI types; only the fields and calls used by this optional backend are declared here. */
typedef struct _calc_pa_context_t calc_pa_context_t;
typedef struct _calc_pa_stream_t calc_pa_stream_t;
typedef struct _calc_pa_loop_t calc_pa_loop_t;
typedef struct { int format; uint32_t rate; uint8_t channels; } calc_pa_spec_t;
typedef struct { uint32_t maximum, target, prebuffer, request, fragment; } calc_pa_buffer_t;

enum { CALC_AUDIO_RATE = 48000, CALC_AUDIO_BLOCK = 120, CALC_AUDIO_VOICES = 8, CALC_AUDIO_ADJUST_LATENCY = 0x2000 };

struct _calc_sound_output_t {
    void *pulse, *glib;
    calc_pa_loop_t *loop;
    calc_pa_context_t *context;
    calc_pa_stream_t *stream;
    calc_pa_loop_t *(*loop_new)(GMainContext *);
    void *(*loop_api)(calc_pa_loop_t *);
    void (*loop_free)(calc_pa_loop_t *);
    calc_pa_context_t *(*context_new)(void *, const char *);
    void (*context_callback)(calc_pa_context_t *, void (*)(calc_pa_context_t *, void *), void *);
    int (*context_connect)(calc_pa_context_t *, const char *, int, const void *);
    int (*context_state)(const calc_pa_context_t *);
    void (*context_disconnect)(calc_pa_context_t *);
    void (*context_unref)(calc_pa_context_t *);
    calc_pa_stream_t *(*stream_new)(calc_pa_context_t *, const char *, const calc_pa_spec_t *, const void *);
    void (*stream_callback)(calc_pa_stream_t *, void (*)(calc_pa_stream_t *, void *), void *);
    void (*stream_writer)(calc_pa_stream_t *, void (*)(calc_pa_stream_t *, size_t, void *), void *);
    int (*stream_state)(const calc_pa_stream_t *);
    int (*stream_connect)(calc_pa_stream_t *, const char *, const calc_pa_buffer_t *, int, const void *, void *);
    int (*stream_write)(calc_pa_stream_t *, const void *, size_t, void (*)(void *), int64_t, int);
    int (*stream_disconnect)(calc_pa_stream_t *);
    void (*stream_unref)(calc_pa_stream_t *);
    int16_t *samples;
    size_t count, voices[CALC_AUDIO_VOICES];
    unsigned next;
    guint retry;
    bool enabled, ready;
};

static bool calc_audio_load(calc_sound_output_t *out)
{
    if (out->pulse && out->glib) return true;
    out->pulse = dlopen("libpulse.so.0", RTLD_NOW | RTLD_LOCAL);
    out->glib = dlopen("libpulse-mainloop-glib.so.0", RTLD_NOW | RTLD_LOCAL);
    if (out->pulse && out->glib) {
        out->loop_new = dlsym(out->glib, "pa_glib_mainloop_new");
        out->loop_api = dlsym(out->glib, "pa_glib_mainloop_get_api");
        out->loop_free = dlsym(out->glib, "pa_glib_mainloop_free");
        out->context_new = dlsym(out->pulse, "pa_context_new");
        out->context_callback = dlsym(out->pulse, "pa_context_set_state_callback");
        out->context_connect = dlsym(out->pulse, "pa_context_connect");
        out->context_state = dlsym(out->pulse, "pa_context_get_state");
        out->context_disconnect = dlsym(out->pulse, "pa_context_disconnect");
        out->context_unref = dlsym(out->pulse, "pa_context_unref");
        out->stream_new = dlsym(out->pulse, "pa_stream_new");
        out->stream_callback = dlsym(out->pulse, "pa_stream_set_state_callback");
        out->stream_writer = dlsym(out->pulse, "pa_stream_set_write_callback");
        out->stream_state = dlsym(out->pulse, "pa_stream_get_state");
        out->stream_connect = dlsym(out->pulse, "pa_stream_connect_playback");
        out->stream_write = dlsym(out->pulse, "pa_stream_write");
        out->stream_disconnect = dlsym(out->pulse, "pa_stream_disconnect");
        out->stream_unref = dlsym(out->pulse, "pa_stream_unref");
        if (out->loop_new && out->loop_api && out->loop_free && out->context_new && out->context_callback &&
            out->context_connect && out->context_state && out->context_disconnect && out->context_unref &&
            out->stream_new && out->stream_callback && out->stream_writer && out->stream_state &&
            out->stream_connect && out->stream_write && out->stream_disconnect && out->stream_unref)
            return true;
    }
    if (out->glib) dlclose(out->glib);
    if (out->pulse) dlclose(out->pulse);
    out->glib = out->pulse = NULL;
    return false;
}

static void calc_audio_clear(calc_sound_output_t *out)
{
    out->ready = false;
    for (unsigned i = 0; i < CALC_AUDIO_VOICES; ++i) out->voices[i] = out->count;
}

static void calc_audio_close(calc_sound_output_t *out)
{
    calc_audio_clear(out);
    if (out->stream) {
        out->stream_callback(out->stream, NULL, NULL);
        out->stream_writer(out->stream, NULL, NULL);
        out->stream_disconnect(out->stream);
        out->stream_unref(out->stream);
        out->stream = NULL;
    }
    if (out->context) {
        out->context_callback(out->context, NULL, NULL);
        out->context_disconnect(out->context);
        out->context_unref(out->context);
        out->context = NULL;
    }
    if (out->loop) out->loop_free(out->loop);
    out->loop = NULL;
}

static gboolean calc_audio_connect(gpointer data);

static void calc_audio_failed(calc_sound_output_t *out)
{
    calc_audio_clear(out);
    /* Defer teardown until after the audio library has returned from its callback. */
    if (out->enabled && !out->retry)
        out->retry = g_timeout_add(250, calc_audio_connect, out);
}

static void calc_audio_write(calc_pa_stream_t *stream, size_t bytes, void *data)
{
    calc_sound_output_t *out = data;
    int16_t block[CALC_AUDIO_BLOCK];
    while (bytes >= sizeof(int16_t) && out->enabled) {
        size_t frames = MIN(bytes / sizeof(int16_t), G_N_ELEMENTS(block));
        for (size_t i = 0; i < frames; ++i) {
            int mixed = 0;
            for (unsigned voice = 0; voice < CALC_AUDIO_VOICES; ++voice)
                if (out->voices[voice] < out->count) mixed += out->samples[out->voices[voice]++];
            block[i] = (int16_t)CLAMP(mixed, INT16_MIN, INT16_MAX);
        }
        if (out->stream_write(stream, block, frames * sizeof(int16_t), NULL, 0, 0) < 0) {
            calc_audio_failed(out);
            return;
        }
        bytes -= frames * sizeof(int16_t);
    }
}

static void calc_audio_stream_state(calc_pa_stream_t *stream, void *data)
{
    calc_sound_output_t *out = data;
    int state = out->stream_state(stream);
    if (state == 2) out->ready = out->enabled;
    else if (state == 3 || state == 4) calc_audio_failed(out);
}

static void calc_audio_context_state(calc_pa_context_t *context, void *data)
{
    calc_sound_output_t *out = data;
    int state = out->context_state(context);
    if (state == 4 && !out->stream) {
        const calc_pa_spec_t spec = {G_BYTE_ORDER == G_LITTLE_ENDIAN ? 3 : 4, CALC_AUDIO_RATE, 1};
        /* Request 5 ms overall latency and 2.5 ms writes; keep prebuffering short rather than waiting for a click. */
        const calc_pa_buffer_t buffer = {1920, 480, 240, 240, UINT32_MAX};
        out->stream = out->stream_new(context, "Calculator key feedback", &spec, NULL);
        if (!out->stream) {
            calc_audio_failed(out);
            return;
        }
        out->stream_callback(out->stream, calc_audio_stream_state, out);
        out->stream_writer(out->stream, calc_audio_write, out);
        if (out->stream_connect(out->stream, NULL, &buffer, CALC_AUDIO_ADJUST_LATENCY, NULL, NULL) < 0)
            calc_audio_failed(out);
    } else if (state == 5 || state == 6)
        calc_audio_failed(out);
}

static gboolean calc_audio_connect(gpointer data)
{
    calc_sound_output_t *out = data;
    out->retry = 0;
    calc_audio_close(out);
    if (!out->enabled) return G_SOURCE_REMOVE;
    if (calc_audio_load(out)) {
        out->loop = out->loop_new(g_main_context_default());
        out->context = out->loop ? out->context_new(out->loop_api(out->loop), "Mars Desktop Calculator") : NULL;
        if (out->context) {
            out->context_callback(out->context, calc_audio_context_state, out);
            if (out->context_connect(out->context, NULL, 0, NULL) >= 0) return G_SOURCE_REMOVE;
        }
    }
    calc_audio_close(out);
    if (!out->retry) out->retry = g_timeout_add_seconds(1, calc_audio_connect, out);
    return G_SOURCE_REMOVE;
}

/* Keep an owned native PCM copy; numerical state and preferences are never accessed here. */
calc_sound_output_t *calc_sound_output_new(const int16_t *samples, size_t count)
{
    if (!samples || !count || count > 4096) return NULL;
    calc_sound_output_t *out = g_new0(calc_sound_output_t, 1);
    out->samples = g_memdup2(samples, count * sizeof *samples);
    out->count = count;
    calc_audio_clear(out);
    return out;
}

/* Open asynchronously before a key is pressed; disabling releases the prepared stream immediately. */
void calc_sound_output_enable(calc_sound_output_t *out, bool enabled)
{
    if (!out || enabled == out->enabled) return;
    out->enabled = enabled;
    if (out->retry) g_source_remove(out->retry);
    out->retry = 0;
    if (enabled) calc_audio_connect(out);
    else calc_audio_close(out);
}

/* A new voice starts at its first sample in the next buffer; no serial playback queue or timer is created. */
void calc_sound_output_press(calc_sound_output_t *out)
{
    if (!out || !out->enabled || !out->ready) return;
    out->voices[out->next] = 0;
    out->next = (out->next + 1) % CALC_AUDIO_VOICES;
}

/* Remove callbacks before unloading optional runtime libraries and their GLib integration. */
void calc_sound_output_free(calc_sound_output_t *out)
{
    if (!out) return;
    calc_sound_output_enable(out, false);
    if (out->glib) dlclose(out->glib);
    if (out->pulse) dlclose(out->pulse);
    g_free(out->samples);
    g_free(out);
}
