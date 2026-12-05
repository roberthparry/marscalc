/**
 * @file calc_sound.c
 * @brief Immediate optional feedback for physical calculator keypad presses.
 *
 * A capture-phase pointer/touch gesture starts the click on press, before button dispatch. Focused-button
 * keyboard presses use the same route; a scoped activation hook covers accessibility without double sounds
 * on release. The packaged PCM is decoded once and supplied to a prepared asynchronous output. No audio
 * connection, asset read, artificial delay or blocking playback is performed by a button-press handler.
 */
#include <stdint.h>
#include <string.h>

#include "file-t.h"
#include "string-t.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_sound_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_sound_output_internal.h"

struct _calc_sound_t {
    GtkWidget *keypad;
    GtkEventController *pointer, *keyboard;
    guint signal, clear;
    gulong hook;
    GWeakRef pressed;
    char *filename;
    calc_sound_output_t *output;
    bool enabled;
};

static uint32_t calc_sound_u32(const unsigned char *bytes)
{
    return (uint32_t)bytes[0] | (uint32_t)bytes[1] << 8 | (uint32_t)bytes[2] << 16 | (uint32_t)bytes[3] << 24;
}

static unsigned calc_sound_u16(const unsigned char *bytes)
{
    return (unsigned)bytes[0] | (unsigned)bytes[1] << 8;
}

static calc_sound_output_t *calc_sound_load(const char *filename)
{
    string_t *path = string_new_with(filename);
    file_t *file = path ? file_new(path) : NULL;
    unsigned char wav[8192];
    size_t size = 0, count = 0;
    bool ok = file && file_open_read(file);
    do {
        if (ok) ok = file_read(file, wav + size, sizeof wav - size, &count);
        size += count;
    } while (ok && count && size < sizeof wav);
    file_free(file);
    string_free(path);
    /* This is the maintained asset's deliberately small PCM format, not a general-purpose audio-file parser. */
    if (!ok || size < 46 || memcmp(wav, "RIFF", 4) || memcmp(wav + 8, "WAVEfmt ", 8) ||
        calc_sound_u32(wav + 4) != size - 8 || calc_sound_u32(wav + 16) != 16 ||
        calc_sound_u16(wav + 20) != 1 || calc_sound_u16(wav + 22) != 1 ||
        calc_sound_u32(wav + 24) != 48000 || calc_sound_u32(wav + 28) != 96000 ||
        calc_sound_u16(wav + 32) != 2 || calc_sound_u16(wav + 34) != 16 ||
        memcmp(wav + 36, "data", 4) || calc_sound_u32(wav + 40) != size - 44 || (size - 44) % 2)
        return NULL;
    int16_t pcm[(sizeof wav - 44) / 2];
    size_t frames = (size - 44) / 2;
    for (size_t i = 0; i < frames; ++i)
        pcm[i] = (int16_t)((unsigned)wav[44 + i * 2] | (unsigned)wav[45 + i * 2] << 8);
    return calc_sound_output_new(pcm, frames);
}

static bool calc_sound_button(calc_sound_t *sound, GtkWidget *button)
{
    return button && GTK_IS_BUTTON(button) && gtk_widget_is_ancestor(button, sound->keypad) &&
           !gtk_widget_get_ancestor(button, GTK_TYPE_POPOVER) && gtk_widget_is_sensitive(button);
}

static gboolean calc_sound_clear(gpointer data)
{
    calc_sound_t *sound = data;
    sound->clear = 0;
    g_weak_ref_set(&sound->pressed, NULL);
    return G_SOURCE_REMOVE;
}

static void calc_sound_press(calc_sound_t *sound, GtkWidget *button)
{
    if (!sound->enabled || !calc_sound_button(sound, button)) return;
    if (sound->clear) g_source_remove(sound->clear);
    sound->clear = 0;
    g_weak_ref_set(&sound->pressed, button);
    calc_sound_output_press(sound->output);
}

static void calc_sound_pressed(GtkGestureClick *gesture, int presses, double x, double y, gpointer data)
{
    (void)gesture;
    (void)presses;
    calc_sound_t *sound = data;
    GtkWidget *picked = gtk_widget_pick(sound->keypad, x, y, GTK_PICK_DEFAULT);
    GtkWidget *button = picked ? gtk_widget_get_ancestor(picked, GTK_TYPE_BUTTON) : NULL;
    calc_sound_press(sound, button);
}

static void calc_sound_release(calc_sound_t *sound)
{
    /* Clear after the event's normal release/activation handlers, which suppress the duplicate click. */
    if (!sound->clear) sound->clear = g_idle_add(calc_sound_clear, sound);
}

static void calc_sound_released(GtkGestureClick *gesture, int presses, double x, double y, gpointer data)
{
    (void)gesture;
    (void)presses;
    (void)x;
    (void)y;
    calc_sound_release(data);
}

static void calc_sound_cancelled(GtkGesture *gesture, GdkEventSequence *sequence, gpointer data)
{
    (void)gesture;
    (void)sequence;
    calc_sound_release(data);
}

static gboolean calc_sound_key_pressed(GtkEventControllerKey *controller, guint key, guint code,
                                       GdkModifierType modifiers, gpointer data)
{
    (void)controller;
    (void)code;
    if (modifiers & (GDK_CONTROL_MASK | GDK_ALT_MASK | GDK_SUPER_MASK)) return false;
    if (key == GDK_KEY_space || key == GDK_KEY_Return || key == GDK_KEY_KP_Enter) {
        calc_sound_t *sound = data;
        GtkRoot *root = gtk_widget_get_root(sound->keypad);
        GtkWidget *focus = root ? gtk_root_get_focus(root) : NULL;
        GtkWidget *button = focus ? gtk_widget_get_ancestor(focus, GTK_TYPE_BUTTON) : NULL;
        calc_sound_press(sound, button);
    }
    return false;
}

static void calc_sound_key_released(GtkEventControllerKey *controller, guint key, guint code,
                                    GdkModifierType modifiers, gpointer data)
{
    (void)controller;
    (void)code;
    (void)modifiers;
    if (key == GDK_KEY_space || key == GDK_KEY_Return || key == GDK_KEY_KP_Enter) calc_sound_release(data);
}

static gboolean calc_sound_clicked(GSignalInvocationHint *hint, guint count, const GValue *arguments, gpointer data)
{
    (void)hint;
    calc_sound_t *sound = data;
    if (!count || !sound->enabled) return true;
    GtkWidget *button = g_value_get_object(arguments);
    GtkWidget *pressed = g_weak_ref_get(&sound->pressed);
    bool duplicate = button && button == pressed;
    g_clear_object(&pressed);
    if (duplicate) g_weak_ref_set(&sound->pressed, NULL);
    else if (calc_sound_button(sound, button)) calc_sound_output_press(sound->output);
    return true;
}

static void calc_sound_free(gpointer data)
{
    calc_sound_t *sound = data;
    if (sound->hook) g_signal_remove_emission_hook(sound->signal, sound->hook);
    if (sound->clear) g_source_remove(sound->clear);
    g_signal_handlers_disconnect_by_data(sound->pointer, sound);
    g_signal_handlers_disconnect_by_data(sound->keyboard, sound);
    g_object_unref(sound->pointer);
    g_object_unref(sound->keyboard);
    g_weak_ref_clear(&sound->pressed);
    calc_sound_output_free(sound->output);
    g_free(sound->filename);
    g_free(sound);
}

/* Scope capture and accessibility feedback to this keypad, including keys added by resizing. */
calc_sound_t *calc_sound_bind(GtkWidget *keypad, const char *assets, bool enabled)
{
    calc_sound_t *existing = g_object_get_data(G_OBJECT(keypad), "calc-sound");
    if (existing) {
        calc_sound_set_enabled(existing, enabled);
        return existing;
    }
    calc_sound_t *sound = g_new0(calc_sound_t, 1);
    sound->keypad = keypad;
    sound->filename = g_build_filename(assets, "button-tap.wav", NULL);
    g_weak_ref_init(&sound->pressed, NULL);
    sound->pointer = GTK_EVENT_CONTROLLER(gtk_gesture_click_new());
    gtk_event_controller_set_propagation_phase(sound->pointer, GTK_PHASE_CAPTURE);
    gtk_gesture_single_set_button(GTK_GESTURE_SINGLE(sound->pointer), GDK_BUTTON_PRIMARY);
    g_signal_connect(sound->pointer, "pressed", G_CALLBACK(calc_sound_pressed), sound);
    g_signal_connect(sound->pointer, "released", G_CALLBACK(calc_sound_released), sound);
    g_signal_connect(sound->pointer, "cancel", G_CALLBACK(calc_sound_cancelled), sound);
    gtk_widget_add_controller(keypad, g_object_ref(sound->pointer));
    sound->keyboard = gtk_event_controller_key_new();
    gtk_event_controller_set_propagation_phase(sound->keyboard, GTK_PHASE_CAPTURE);
    g_signal_connect(sound->keyboard, "key-pressed", G_CALLBACK(calc_sound_key_pressed), sound);
    g_signal_connect(sound->keyboard, "key-released", G_CALLBACK(calc_sound_key_released), sound);
    gtk_widget_add_controller(keypad, g_object_ref(sound->keyboard));
    gpointer button_class = g_type_class_ref(GTK_TYPE_BUTTON);
    sound->signal = g_signal_lookup("clicked", GTK_TYPE_BUTTON);
    sound->hook = g_signal_add_emission_hook(sound->signal, 0, calc_sound_clicked, sound, NULL);
    g_type_class_unref(button_class);
    g_object_set_data_full(G_OBJECT(keypad), "calc-sound", sound, calc_sound_free);
    calc_sound_set_enabled(sound, enabled);
    return sound;
}

/* Prepare audio on enabling, never in a press handler; muting drops voices and closes the stream. */
void calc_sound_set_enabled(calc_sound_t *sound, bool enabled)
{
    if (!sound) return;
    sound->enabled = enabled;
    if (enabled && !sound->output) sound->output = calc_sound_load(sound->filename);
    calc_sound_output_enable(sound->output, enabled);
    if (!enabled) g_weak_ref_set(&sound->pressed, NULL);
}
