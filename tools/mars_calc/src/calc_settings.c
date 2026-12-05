/**
 * @file calc_settings.c
 * @brief Compact native gear menu for entry mode, angles, appearance, sound and precision.
 *
 * All persistent controls are available in one labelled popover; compact header shortcuts also switch entry
 * mode and angle units. The window applies settings through its controller and saves preferences. This file
 * constructs the controls and handles native precision-track and keyboard gestures using the shared Lab policy.
 * The isolated Help slider reuses the same constructor without connecting it to calculator or preference state.
 */
#include "mars_precision.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_settings_internal.h"

static void calc_settings_row(GtkGrid *grid, int row, const char *name, GtkWidget *control)
{
    GtkWidget *label = gtk_label_new(name);
    gtk_label_set_xalign(GTK_LABEL(label), 0);
    gtk_label_set_mnemonic_widget(GTK_LABEL(label), control);
    gtk_widget_set_hexpand(control, true);
    gtk_grid_attach(grid, label, 0, row, 1, 1);
    gtk_grid_attach(grid, control, 1, row, 1, 1);
}

static void calc_settings_close(GtkButton *button, gpointer data)
{
    (void)button;
    gtk_menu_button_popdown(GTK_MENU_BUTTON(data));
}

/* Keep the actual selection separate from a thumb clamped at the numerical axis limit. */
void calc_settings_precision_sync(GtkRange *range, unsigned bits)
{
    if (!range)
        return;
    g_object_set_data(G_OBJECT(range), "calc-precision-bits", GUINT_TO_POINTER(bits));
    gtk_range_set_value(range, mars_precision_slider_position(bits));
}

static bool calc_precision_adopt_limit(GtkRange *range)
{
    unsigned selected = GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(range), "calc-precision-bits"));
    double maximum = gtk_adjustment_get_upper(gtk_range_get_adjustment(range));
    if (selected <= maximum)
        return false;
    unsigned bits = mars_precision_step(selected, -1);
    g_object_set_data(G_OBJECT(range), "calc-precision-bits", GUINT_TO_POINTER(bits));
    bool unchanged = gtk_range_get_value(range) == bits;
    gtk_range_set_value(range, bits);
    /* Adopting the displayed limit changes the selection even when the thumb cannot move. */
    if (unchanged)
        g_signal_emit_by_name(range, "value-changed");
    return true;
}

static void calc_precision_track_pressed(GtkGestureClick *gesture, int presses, double x, double y, gpointer data)
{
    (void)presses;
    GtkRange *range = GTK_RANGE(data);
    GtkWidget *widget = GTK_WIDGET(range);
    if (!gtk_widget_is_sensitive(widget))
        return;
    if (calc_precision_adopt_limit(range)) {
        gtk_gesture_set_state(GTK_GESTURE(gesture), GTK_EVENT_SEQUENCE_CLAIMED);
        gtk_widget_grab_focus(widget);
        return;
    }
    int start = 0, end = 0;
    gtk_range_get_slider_range(range, &start, &end);
    GtkWidget *picked = gtk_widget_pick(widget, x, y, GTK_PICK_DEFAULT);
    if (end <= start ||
        (picked && !g_strcmp0(gtk_widget_get_css_name(picked), "slider")))
        return; /* Leave presses on the actual themed thumb to GTK's native drag gesture. */
    int direction = x > (start + end) * 0.5 ? 1 : -1;
    bool reversed = gtk_range_get_inverted(range) !=
                    (gtk_range_get_flippable(range) && gtk_widget_get_direction(widget) == GTK_TEXT_DIR_RTL);
    gtk_gesture_set_state(GTK_GESTURE(gesture), GTK_EVENT_SEQUENCE_CLAIMED);
    gtk_widget_grab_focus(widget);
    gtk_range_set_value(range, mars_precision_step(gtk_range_get_value(range), reversed ? -direction : direction));
}

static gboolean calc_precision_scroll(GtkRange *range, GtkScrollType scroll, double value, gpointer data)
{
    (void)data;
    if (calc_precision_adopt_limit(range))
        return true;
    static const bool single_step[GTK_SCROLL_END + 1] = {
        [GTK_SCROLL_STEP_BACKWARD] = true,
        [GTK_SCROLL_STEP_FORWARD]  = true,
        [GTK_SCROLL_STEP_UP]       = true,
        [GTK_SCROLL_STEP_DOWN]     = true,
        [GTK_SCROLL_STEP_LEFT]     = true,
        [GTK_SCROLL_STEP_RIGHT]    = true,
    };
    if ((unsigned)scroll >= G_N_ELEMENTS(single_step) || !single_step[scroll])
        return false;
    double current = gtk_range_get_value(range);
    gtk_range_set_value(range, mars_precision_step(current, value > current ? 1 : -1));
    return true;
}

/* Construct one precision control without connecting it to calculator state or preference storage. */
GtkWidget *calc_settings_precision_new(unsigned bits)
{
    GtkWidget *scale = gtk_scale_new_with_range(GTK_ORIENTATION_HORIZONTAL, 53, 6656, 1);
    gtk_scale_set_draw_value(GTK_SCALE(scale), false);
    calc_settings_precision_sync(GTK_RANGE(scale), bits);
    GtkGesture *track = gtk_gesture_click_new();
    gtk_gesture_single_set_button(GTK_GESTURE_SINGLE(track), GDK_BUTTON_PRIMARY);
    gtk_event_controller_set_propagation_phase(GTK_EVENT_CONTROLLER(track), GTK_PHASE_CAPTURE);
    g_signal_connect(track, "pressed", G_CALLBACK(calc_precision_track_pressed), scale);
    gtk_widget_add_controller(scale, GTK_EVENT_CONTROLLER(track));
    g_signal_connect(scale, "change-value", G_CALLBACK(calc_precision_scroll), NULL);
    gtk_widget_set_tooltip_text(scale, "Click either side for one precision step, or drag the thumb");
    return scale;
}

/* The gear owns the complete settings subtree; the window receives only borrowed control bindings. */
calc_settings_widgets_t calc_settings_new(const calc_preferences_t *preferences, const char *const *skins)
{
    calc_settings_widgets_t widgets = {0};
    if (!preferences || !skins)
        return widgets;
    widgets.button = calc_header_menu_new("emblem-system-symbolic", "Calculator settings");
    widgets.popover = gtk_popover_new();
    gtk_popover_set_position(GTK_POPOVER(widgets.popover), GTK_POS_BOTTOM);
    /* Nested selectors must release their own grab without preventing the cog from receiving the next click. */
    gtk_popover_set_autohide(GTK_POPOVER(widgets.popover), false);
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
    gtk_widget_set_size_request(box, 320, -1);
    gtk_widget_set_margin_start(box, 14);
    gtk_widget_set_margin_end(box, 14);
    gtk_widget_set_margin_top(box, 14);
    gtk_widget_set_margin_bottom(box, 14);
    GtkWidget *heading_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    GtkWidget *heading = gtk_label_new("Settings");
    gtk_label_set_xalign(GTK_LABEL(heading), 0);
    gtk_widget_set_hexpand(heading, true);
    gtk_widget_add_css_class(heading, "settings-heading");
    gtk_box_append(GTK_BOX(heading_row), heading);
    widgets.close_button = gtk_button_new_from_icon_name("window-close-symbolic");
    gtk_widget_add_css_class(widgets.close_button, "settings-close");
    gtk_widget_set_tooltip_text(widgets.close_button, "Close settings");
    g_signal_connect(widgets.close_button, "clicked", G_CALLBACK(calc_settings_close), widgets.button);
    gtk_box_append(GTK_BOX(heading_row), widgets.close_button);
    gtk_box_append(GTK_BOX(box), heading_row);
    GtkWidget *grid = gtk_grid_new();
    gtk_grid_set_row_spacing(GTK_GRID(grid), 8);
    gtk_grid_set_column_spacing(GTK_GRID(grid), 16);
    const char *modes[] = {"Infix", "RPN", NULL}, *angles[] = {"Radians", "Degrees", NULL};
    widgets.mode = gtk_drop_down_new_from_strings(modes);
    gtk_drop_down_set_selected(GTK_DROP_DOWN(widgets.mode), preferences->mode);
    calc_settings_row(GTK_GRID(grid), 0, "Entry mode", widgets.mode);
    widgets.angles = gtk_drop_down_new_from_strings(angles);
    gtk_drop_down_set_selected(GTK_DROP_DOWN(widgets.angles), preferences->angles);
    calc_settings_row(GTK_GRID(grid), 1, "Angles", widgets.angles);
    widgets.skin = gtk_drop_down_new_from_strings(skins);
    gtk_drop_down_set_selected(GTK_DROP_DOWN(widgets.skin), preferences->skin);
    calc_settings_row(GTK_GRID(grid), 2, "Skin", widgets.skin);
    widgets.sound = gtk_switch_new();
    gtk_switch_set_active(GTK_SWITCH(widgets.sound), preferences->sound);
    calc_settings_row(GTK_GRID(grid), 3, "Button sounds", widgets.sound);
    gtk_widget_set_halign(widgets.sound, GTK_ALIGN_END);
    gtk_widget_set_hexpand(widgets.sound, false);
    gtk_widget_set_tooltip_text(widgets.sound, "Play a soft tap when activating any keypad button");
    gtk_box_append(GTK_BOX(box), grid);
    gtk_box_append(GTK_BOX(box), gtk_separator_new(GTK_ORIENTATION_HORIZONTAL));
    GtkWidget *precision = gtk_label_new("Working precision");
    gtk_label_set_xalign(GTK_LABEL(precision), 0);
    gtk_box_append(GTK_BOX(box), precision);
    widgets.precision = calc_settings_precision_new(preferences->precision);
    gtk_widget_set_tooltip_text(widgets.precision,
        "Click either side for one precision step, or drag; lowering precision also rounds the current answer");
    gtk_box_append(GTK_BOX(box), widgets.precision);
    GtkWidget *custom = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
    widgets.custom = gtk_spin_button_new_with_range(17, 262144, 1);
    gtk_widget_add_css_class(widgets.custom, "precision-input");
    gtk_spin_button_set_value(GTK_SPIN_BUTTON(widgets.custom), mars_precision_digits(preferences->precision));
    gtk_widget_set_hexpand(widgets.custom, true);
    gtk_box_append(GTK_BOX(custom), widgets.custom);
    const char *units[] = {"bits", "digits", NULL};
    widgets.custom_units = gtk_drop_down_new_from_strings(units);
    gtk_drop_down_set_selected(GTK_DROP_DOWN(widgets.custom_units), 1);
    gtk_box_append(GTK_BOX(custom), widgets.custom_units);
    widgets.custom_apply = gtk_button_new_with_label("Apply");
    gtk_box_append(GTK_BOX(custom), widgets.custom_apply);
    gtk_box_append(GTK_BOX(box), custom);
    gtk_popover_set_child(GTK_POPOVER(widgets.popover), box);
    gtk_menu_button_set_popover(GTK_MENU_BUTTON(widgets.button), widgets.popover);
    return widgets;
}
