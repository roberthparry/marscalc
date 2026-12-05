/**
 * @file test_calc_sound_output.c
 * @brief Silent prepared-audio checks for startup, immediate mixing, idle operation and reconnection.
 *
 * Linker stand-ins replace the optional PulseAudio ABI and retry sources. No real audio server, device,
 * sleeping or test injection interface is needed. The fixture observes PCM written through production
 * callbacks and explicitly advances connection states, including dropped clicks during disconnection.
 */
#include <glib.h>
#include <stdint.h>
#include <string.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_sound_output_internal.h"

static unsigned loads, closes, connects, contexts, streams, loops, writes, cancels;
static bool missing, failed_write, valid = true;
static int context_state, stream_state;
static int context_handle, stream_handle, loop_handle, pulse_handle, glib_handle;
static void (*context_callback)(void *, void *), (*stream_callback)(void *, void *);
static void (*writer)(void *, size_t, void *);
static void *context_data, *stream_data, *writer_data, *retry_data;
static GSourceFunc retry;
static int16_t last[120];
static size_t last_count;

static void *loop_new(GMainContext *context)
{
    valid = context != NULL && valid;
    ++loops;
    return &loop_handle;
}

static void *loop_api(void *loop)
{
    valid = loop == &loop_handle && valid;
    return loop;
}

static void loop_free(void *loop)
{
    valid = loop == &loop_handle && !context_callback && !stream_callback && !writer && valid;
    --loops;
}

static void *context_new(void *api, const char *name)
{
    valid = api == &loop_handle && !strcmp(name, "Mars Desktop Calculator") && valid;
    ++contexts;
    context_state = 1;
    return &context_handle;
}

static void set_context_callback(void *context, void (*callback)(void *, void *), void *data)
{
    valid = context == &context_handle && valid;
    context_callback = callback;
    context_data = data;
}

static int connect_context(void *context, const char *server, int flags, const void *spawn)
{
    valid = context == &context_handle && !server && !flags && !spawn && valid;
    ++connects;
    return 0;
}

static int get_context_state(const void *context)
{
    valid = context == &context_handle && valid;
    return context_state;
}

static void context_disconnect(void *context)
{
    valid = context == &context_handle && !context_callback && valid;
}

static void context_unref(void *context)
{
    valid = context == &context_handle && valid;
    --contexts;
}

static void *stream_new(void *context, const char *name, const void *format, const void *map)
{
    const struct { int format; uint32_t rate; uint8_t channels; } *spec = format;
    valid = context == &context_handle && name && !map && spec->rate == 48000 && spec->channels == 1 &&
            spec->format == (G_BYTE_ORDER == G_LITTLE_ENDIAN ? 3 : 4) && valid;
    ++streams;
    stream_state = 1;
    return &stream_handle;
}

static void set_stream_callback(void *stream, void (*callback)(void *, void *), void *data)
{
    valid = stream == &stream_handle && valid;
    stream_callback = callback;
    stream_data = data;
}

static void set_writer(void *stream, void (*callback)(void *, size_t, void *), void *data)
{
    valid = stream == &stream_handle && valid;
    writer = callback;
    writer_data = data;
}

static int get_stream_state(const void *stream)
{
    valid = stream == &stream_handle && valid;
    return stream_state;
}

static int connect_stream(void *stream, const char *device, const void *attributes, int flags,
                          const void *volume, void *sync)
{
    const struct { uint32_t maximum, target, prebuffer, request, fragment; } *buffer = attributes;
    valid = stream == &stream_handle && !device && !volume && !sync && (flags & 0x2000) &&
            buffer->target <= 960 && buffer->prebuffer <= buffer->target && buffer->request <= 480 && valid;
    return 0;
}

static int stream_write(void *stream, const void *pcm, size_t size, void (*release)(void *), int64_t offset, int seek)
{
    valid = stream == &stream_handle && size <= sizeof last && !release && !offset && !seek && valid;
    ++writes;
    last_count = MIN(size, sizeof last) / sizeof *last;
    memcpy(last, pcm, last_count * sizeof *last);
    return failed_write ? -1 : 0;
}

static int stream_disconnect(void *stream)
{
    valid = stream == &stream_handle && !stream_callback && !writer && valid;
    return 0;
}

static void stream_unref(void *stream)
{
    valid = stream == &stream_handle && valid;
    --streams;
}

/* Runtime symbols are bounded ABI stand-ins; neither library is opened on the host. */
void *__wrap_dlopen(const char *name, int flags)
{
    (void)flags;
    if (missing) return NULL;
    ++loads;
    return !strcmp(name, "libpulse.so.0") ? &pulse_handle :
           !strcmp(name, "libpulse-mainloop-glib.so.0") ? &glib_handle : NULL;
}

/* Count matching releases of the fake library handles. */
int __wrap_dlclose(void *library)
{
    valid = (library == &pulse_handle || library == &glib_handle) && valid;
    ++closes;
    return 0;
}

/* The fixed ABI vocabulary is kept explicit in this test fixture. */
void *__wrap_dlsym(void *library, const char *name)
{
    valid = (library == &pulse_handle || library == &glib_handle) && valid;
    if (!strcmp(name, "pa_glib_mainloop_new")) return loop_new;
    if (!strcmp(name, "pa_glib_mainloop_get_api")) return loop_api;
    if (!strcmp(name, "pa_glib_mainloop_free")) return loop_free;
    if (!strcmp(name, "pa_context_new")) return context_new;
    if (!strcmp(name, "pa_context_set_state_callback")) return set_context_callback;
    if (!strcmp(name, "pa_context_connect")) return connect_context;
    if (!strcmp(name, "pa_context_get_state")) return get_context_state;
    if (!strcmp(name, "pa_context_disconnect")) return context_disconnect;
    if (!strcmp(name, "pa_context_unref")) return context_unref;
    if (!strcmp(name, "pa_stream_new")) return stream_new;
    if (!strcmp(name, "pa_stream_set_state_callback")) return set_stream_callback;
    if (!strcmp(name, "pa_stream_set_write_callback")) return set_writer;
    if (!strcmp(name, "pa_stream_get_state")) return get_stream_state;
    if (!strcmp(name, "pa_stream_connect_playback")) return connect_stream;
    if (!strcmp(name, "pa_stream_write")) return stream_write;
    if (!strcmp(name, "pa_stream_disconnect")) return stream_disconnect;
    if (!strcmp(name, "pa_stream_unref")) return stream_unref;
    return NULL;
}

/* Record retry callbacks without waiting or letting them run unexpectedly. */
guint __wrap_g_timeout_add(guint interval, GSourceFunc callback, gpointer data)
{
    valid = interval >= 100 && !retry && valid;
    retry = callback;
    retry_data = data;
    return 42;
}

/* Seconds-based retry uses the same single fake source. */
guint __wrap_g_timeout_add_seconds(guint interval, GSourceFunc callback, gpointer data)
{
    return __wrap_g_timeout_add(interval * 1000, callback, data);
}

/* Ensure destruction removes every retained retry callback. */
gboolean __wrap_g_source_remove(guint id)
{
    valid = id == 42 && retry && valid;
    retry = NULL;
    retry_data = NULL;
    ++cancels;
    return true;
}

static void ready(void)
{
    context_state = 4;
    if (context_callback) context_callback(&context_handle, context_data);
    stream_state = 2;
    if (stream_callback) stream_callback(&stream_handle, stream_data);
}

static bool write_frames(size_t count)
{
    if (!writer) return false;
    writer(&stream_handle, count * sizeof(int16_t), writer_data);
    return true;
}

static bool zero_output(void)
{
    for (size_t i = 0; i < last_count; ++i) if (last[i]) return false;
    return true;
}

static bool reconnect(void)
{
    if (!retry) return false;
    GSourceFunc callback = retry;
    void *data = retry_data;
    retry = NULL;
    retry_data = NULL;
    return callback(data) == G_SOURCE_REMOVE;
}

int main(void)
{
    const int16_t click[] = {1000, -2000, 1000};
    calc_sound_output_t *out = calc_sound_output_new(click, G_N_ELEMENTS(click));
    bool ok = out && !loads && !contexts;
    calc_sound_output_press(out);
    calc_sound_output_enable(out, true);
    ok = connects == 1 && !writes && ok;
    calc_sound_output_press(out); /* A press before readiness must not be replayed later. */
    ready();
    ok = write_frames(4) && zero_output() && ok;
    calc_sound_output_press(out);
    ok = write_frames(1) && last[0] == 1000 && ok;
    calc_sound_output_press(out);
    ok = write_frames(4) && last[0] == -1000 && last[1] == -1000 && last[2] == 1000 && !last[3] && ok;
    for (unsigned i = 0; i < 100; ++i) ok = write_frames(120) && zero_output() && ok;
    calc_sound_output_press(out);
    ok = connects == 1 && write_frames(4) && last[0] == 1000 && ok;
    failed_write = true;
    ok = write_frames(4) && retry && ok;
    calc_sound_output_press(out);
    failed_write = false;
    ok = reconnect() && ok;
    ready();
    ok = write_frames(4) && zero_output() && ok;
    calc_sound_output_press(out);
    ok = write_frames(4) && last[0] == 1000 && ok;
    calc_sound_output_enable(out, false);
    ok = !contexts && !streams && !loops && !writer && !retry && ok;
    calc_sound_output_enable(out, true);
    ready();
    ok = write_frames(4) && zero_output() && ok;
    stream_state = 3;
    if (stream_callback) stream_callback(&stream_handle, stream_data);
    calc_sound_output_free(out);
    ok = cancels == 1 && !retry && !contexts && !streams && !loops && loads == closes && ok;
    missing = true;
    out = calc_sound_output_new(click, G_N_ELEMENTS(click));
    calc_sound_output_enable(out, true);
    ok = retry && !contexts && ok;
    calc_sound_output_press(out);
    missing = false;
    ok = reconnect() && ok;
    ready();
    ok = write_frames(4) && zero_output() && ok;
    calc_sound_output_free(out);
    ok = valid && loads == closes && !contexts && !streams && !loops && !retry && ok;
    g_print("%s: prepared audio (immediate PCM, overlap, idle readiness, reconnect, no late clicks and cleanup)\n",
            ok ? "PASS" : "FAIL");
    return !ok;
}
