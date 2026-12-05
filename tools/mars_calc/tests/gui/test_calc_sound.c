/**
 * @file test_calc_sound.c
 * @brief Silent native routing checks for immediate keypad-press feedback.
 *
 * A counted prepared-output stand-in receives clicks instead of the host audio service. The fixture checks
 * pointer and focused-button keyboard press timing, suppression of release duplicates, responsive additions,
 * toggle/menu buttons, disabled keys, popover scope, muting and cleanup without playing any real sound.
 */
#include <gtk/gtk.h>
#include <stdint.h>
#include <string.h>

#define MARS_CALC_INTERNAL_ACCESS
#include "calc_sound_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_sound_output_internal.h"

struct _calc_sound_output_t { bool enabled; };
static unsigned creates, plays, destroys;
static bool valid_sample = true;

/* Link-time output stand-in: the production backend is checked separately without a real audio server. */
calc_sound_output_t *calc_sound_output_new(const int16_t *samples, size_t count)
{
    ++creates;
    valid_sample = samples && count == 1344 && samples[1] != 0 && valid_sample;
    return g_new0(calc_sound_output_t, 1);
}

/* Muting remains observable without opening a device. */
void calc_sound_output_enable(calc_sound_output_t *output, bool enabled)
{
    if (output) output->enabled = enabled;
}

/* Count feedback synchronously at the input event, before normal button dispatch. */
void calc_sound_output_press(calc_sound_output_t *output)
{
    if (output && output->enabled) ++plays;
}

/* Record the owning keypad's release of the prepared output. */
void calc_sound_output_free(calc_sound_output_t *output)
{
    if (output) ++destroys;
    g_free(output);
}

static void settle(void)
{
    gint64 until = g_get_monotonic_time() + 150000;
    do {
        while (g_main_context_iteration(NULL, false)) {}
        g_usleep(1000);
    } while (g_get_monotonic_time() < until);
}

static void click(GtkWidget *button)
{
    g_signal_emit_by_name(button, "clicked");
}

static GtkWidget *inner_button(GtkWidget *widget)
{
    if (GTK_IS_BUTTON(widget)) return widget;
    /* Only this bounded menu subtree is inspected; production routing uses ancestor lookup. */
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child)) {
        GtkWidget *button = inner_button(child);
        if (button) return button;
    }
    return NULL;
}

static GObject *controller(GtkWidget *widget, GType type)
{
    GListModel *controllers = gtk_widget_observe_controllers(widget);
    GObject *found = NULL;
    for (unsigned i = 0; !found && i < g_list_model_get_n_items(controllers); ++i) {
        GObject *candidate = g_list_model_get_item(controllers, i);
        if (g_type_is_a(G_OBJECT_TYPE(candidate), type)) found = candidate;
        else g_object_unref(candidate);
    }
    g_object_unref(controllers);
    return found;
}

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    gtk_init();
    GtkWidget *window = g_object_ref_sink(gtk_window_new()), *outer = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    GtkWidget *grid = gtk_grid_new(), *outside = gtk_button_new_with_label("Settings");
    GtkWidget *key = gtk_button_new_with_label("7");
    gtk_grid_attach(GTK_GRID(grid), key, 0, 0, 1, 1);
    gtk_box_append(GTK_BOX(outer), grid);
    gtk_box_append(GTK_BOX(outer), outside);
    gtk_window_set_child(GTK_WINDOW(window), outer);
    calc_sound_t *sound = calc_sound_bind(grid, argv[1], false);
    gtk_window_present(GTK_WINDOW(window));
    settle();
    click(key);
    bool ok = !creates && !plays;
    calc_sound_set_enabled(sound, true);
    ok = creates == 1 && !plays && valid_sample && ok;
    GObject *pointer = controller(grid, GTK_TYPE_GESTURE_CLICK);
    GObject *keyboard = controller(grid, GTK_TYPE_EVENT_CONTROLLER_KEY);
    graphene_rect_t bounds;
    if (pointer && keyboard && gtk_widget_compute_bounds(key, grid, &bounds)) {
        double x = bounds.origin.x + bounds.size.width / 2, y = bounds.origin.y + bounds.size.height / 2;
        g_signal_emit_by_name(pointer, "pressed", 1, x, y);
        ok = plays == 1 && ok; /* Feedback precedes release and the clicked signal. */
        g_signal_emit_by_name(pointer, "released", 1, x, y);
        click(key);
        settle();
        ok = plays == 1 && ok;
        gtk_widget_grab_focus(key);
        gboolean handled = true;
        g_signal_emit_by_name(keyboard, "key-pressed", GDK_KEY_space, 0, 0, &handled);
        ok = plays == 2 && !handled && ok;
        g_signal_emit_by_name(keyboard, "key-released", GDK_KEY_space, 0, 0);
        click(key);
        settle();
        ok = plays == 2 && ok;
    } else ok = false;
    g_clear_object(&pointer);
    g_clear_object(&keyboard);
    unsigned expected = plays;
    for (unsigned i = 0; i < 12; ++i) click(key);
    expected += 12;
    ok = plays == expected && creates == 1 && ok;
    gtk_widget_set_sensitive(key, false);
    click(key);
    ok = plays == expected && ok;
    gtk_widget_set_sensitive(key, true);
    static const char *const labels[] = {
        "0", ".", "±", "+", "−", "×", "÷", "yˣ", "x²", "!", "1/x", "sin", "EE", "Frac", "%",
        "° ′ ″", "MS", "MR", "AC", "Copy", "Swap", "Drop", "Roll ↓", "Roll ↑", "Dup", "Enter↑", "φ"
    };
    for (unsigned i = 0; i < G_N_ELEMENTS(labels); ++i) {
        GtkWidget *button = gtk_button_new_with_label(labels[i]);
        gtk_grid_attach(GTK_GRID(grid), button, (int)(i % 6), (int)(i / 6 + 1), 1, 1);
        click(button);
        ok = plays == ++expected && ok;
    }
    static const char *const toggles[] = {"Inv", "Hyp", "Stack"};
    for (unsigned i = 0; i < G_N_ELEMENTS(toggles); ++i) {
        GtkWidget *button = gtk_toggle_button_new_with_label(toggles[i]);
        gtk_grid_attach(GTK_GRID(grid), button, (int)i, 7, 1, 1);
        click(button);
        ok = plays == ++expected && gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(button)) && ok;
        click(button);
        ok = plays == ++expected && !gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(button)) && ok;
    }
    GtkWidget *menu = gtk_menu_button_new(), *popover = gtk_popover_new();
    GtkWidget *option = gtk_button_new_with_label("Function-menu content");
    gtk_popover_set_child(GTK_POPOVER(popover), option);
    gtk_menu_button_set_popover(GTK_MENU_BUTTON(menu), popover);
    gtk_menu_button_set_label(GTK_MENU_BUTTON(menu), "ƒ(x)");
    gtk_grid_attach(GTK_GRID(grid), menu, 4, 7, 1, 1);
    settle();
    GtkWidget *menu_key = inner_button(menu);
    if (menu_key) click(menu_key);
    ok = menu_key && plays == ++expected && ok;
    click(option);
    click(outside);
    ok = plays == expected && ok;
    gtk_menu_button_popdown(GTK_MENU_BUTTON(menu));
    settle();
    ok = calc_sound_bind(grid, argv[1], true) == sound && creates == 1 && ok;
    calc_sound_set_enabled(sound, false);
    click(key);
    ok = plays == expected && ok;
    calc_sound_set_enabled(sound, true);
    click(key);
    ok = plays == ++expected && creates == 1 && ok;
    gtk_window_destroy(GTK_WINDOW(window));
    g_object_unref(window);
    ok = destroys == creates && ok;
    g_print("%s: keypad feedback (press timing, release suppression, scope, all key classes, mute and cleanup)\n",
            ok ? "PASS" : "FAIL");
    return !ok;
}
