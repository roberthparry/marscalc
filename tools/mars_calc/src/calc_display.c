/**
 * @file calc_display.c
 * @brief Editable calculator display with an independently scrolling, optional RPN stack pane.
 *
 * Stores presentation state rather than mathematical operands. Result text never becomes a calculation
 * input implicitly: new typing starts an entry, while Infix operator continuation inserts ans. Native text
 * buffer signals enforce the input bound and keep mouse, keyboard, paste and keypad edits consistent.
 * Diagnostics retain the preceding view for Escape recovery and never enter the numerical parser.
 * The optional stack is a compact register grid above a pinned entry/result pane. Short complex values share
 * one line; longer values use separate component lines, with Ans slightly bolder and vertically centred.
 * An italic i follows the imaginary component, with a fixed right
 * marker only when that inline unit is clipped. One bottom scrollbar moves stack and answer values together.
 * The standalone answer uses the same compact component rendering without register headers. Both layouts
 * keep their height fixed across entry, results and diagnostics. The stack captures vertical wheel events
 * before its nested horizontal scroller, including with the older GTK runtime supported by Ubuntu 24.04.
 */
#include <math.h>
#include <string.h>

#include "format-t.h"
#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_core_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_display_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_entry_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_fraction_entry_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_stack_grid_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_display_scroll_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_text_view_internal.h"

typedef enum { CALC_DISPLAY_RESULT, CALC_DISPLAY_INPUT, CALC_DISPLAY_ERROR } calc_display_mode_t;

struct _calc_display_t {
    GtkWidget *root, *scroll, *view, *stack_scroll, *stack_rows, *panes, *entry_header, *horizontal;
    GtkWidget *horizontal_strip, *entry_unit, *answer_separator, *answer_overlay, *unit_column, *answer_accessory;
    GtkWidget *answer_copy, *copy_notice;
    guint copied_timeout;
    GtkEventController *wheel, *stack_wheel;
    GtkGesture *phone_pan;
    double phone_pan_start;
    GtkSizeGroup *header_width, *unit_width;
    calc_display_scroll_t *scrolling;
    GtkTextTag *imaginary_tag;
    string_t *canonical, *grid_answer;
    bool grid_rendered, answer_split;
    int answer_layout_width;
    guint answer_layout_serial;
    unsigned answer_imaginary_line;
    GtkTextBuffer *buffer;
    string_t *cache, *saved, *saved_annotations;
    calc_display_mode_t mode, saved_mode;
    calc_presentation_t presentation, saved_presentation;
    guint scroll_tick;
    unsigned scroll_frames;
    bool scroll_to_bottom;
    unsigned saved_cursor, saved_anchor;
    size_t stack_depth;
    bool updating, infix, has_answer, editing_signal, stack_enabled, phone, phone_landscape;
};

enum { CALC_STACK_HEIGHT = 256, CALC_SINGLE_HEIGHT = 120, CALC_ANSWER_HEIGHT = 52 };

static void calc_display_render_answer(calc_display_t *display);
static void calc_display_queue_scroll(calc_display_t *display);
static void calc_display_schedule_scroll(calc_display_t *display, bool bottom);

static void calc_display_phone_selection(GObject *object, GParamSpec *property, gpointer data)
{
    (void)property;
    calc_display_t *display = data;
    GtkTextBuffer *buffer = GTK_TEXT_BUFFER(object);
    if (!display->phone || !gtk_text_buffer_get_has_selection(buffer)) return;
    GtkTextIter cursor;
    gtk_text_buffer_get_iter_at_mark(buffer, &cursor, gtk_text_buffer_get_insert(buffer));
    gtk_text_buffer_place_cursor(buffer, &cursor);
}

static void calc_display_stack_selection(GtkWidget *rows, bool phone)
{
    GtkGrid *values = calc_stack_grid_column(rows, CALC_STACK_VALUES);
    if (!values) return;
    /* Each rendered label must change once when the viewport mode or stack snapshot changes. */
    for (GtkWidget *label = gtk_widget_get_first_child(GTK_WIDGET(values)); label;
         label = gtk_widget_get_next_sibling(label)) gtk_label_set_selectable(GTK_LABEL(label), !phone);
}

static void calc_display_phone_pan_begin(GtkGestureDrag *gesture, double x, double y, gpointer data)
{
    (void)gesture; (void)x; (void)y;
    calc_display_t *display = data;
    display->phone_pan_start = gtk_adjustment_get_value(gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(display->horizontal)));
}

static void calc_display_phone_pan_update(GtkGestureDrag *gesture, double dx, double dy, gpointer data)
{
    calc_display_t *display = data;
    if (!display->phone || (fabs(dx) <= 8 && fabs(dy) <= 8)) return;
    gtk_gesture_set_state(GTK_GESTURE(gesture), GTK_EVENT_SEQUENCE_CLAIMED);
    GtkAdjustment *horizontal = gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(display->horizontal));
    double low = gtk_adjustment_get_lower(horizontal);
    double high = MAX(low, gtk_adjustment_get_upper(horizontal) - gtk_adjustment_get_page_size(horizontal));
    gtk_adjustment_set_value(horizontal, CLAMP(display->phone_pan_start - dx, low, high));
}

static void calc_display_stack_range(GtkAdjustment *adjustment, gpointer data)
{
    calc_display_t *display = data;
    if (display->scroll_to_bottom)
        gtk_adjustment_set_value(adjustment, gtk_adjustment_get_upper(adjustment) -
                                             gtk_adjustment_get_page_size(adjustment));
}

static void calc_display_horizontal(GtkAdjustment *adjustment, gpointer data)
{
    calc_display_t *display = data;
    bool needed = gtk_adjustment_get_upper(adjustment) > gtk_adjustment_get_page_size(adjustment) + 0.5;
    gtk_widget_set_visible(display->horizontal, needed);
    calc_display_schedule_scroll(display, false);
}

static void calc_display_scroll_adjustment(GtkEventControllerScroll *controller, GtkAdjustment *adjustment, double delta)
{
    if (gtk_event_controller_scroll_get_unit(controller) == GDK_SCROLL_UNIT_WHEEL)
        delta *= 3 * gtk_adjustment_get_step_increment(adjustment);
    double low = gtk_adjustment_get_lower(adjustment);
    double high = MAX(low, gtk_adjustment_get_upper(adjustment) - gtk_adjustment_get_page_size(adjustment));
    gtk_adjustment_set_value(adjustment, CLAMP(gtk_adjustment_get_value(adjustment) + delta, low, high));
}

static gboolean calc_display_wheel(GtkEventControllerScroll *controller, double dx, double dy, gpointer data)
{
    GdkModifierType state = gtk_event_controller_get_current_event_state(GTK_EVENT_CONTROLLER(controller));
    if (!(state & GDK_SHIFT_MASK)) return false;
    calc_display_t *display = data;
    GtkAdjustment *horizontal = gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(display->horizontal));
    calc_display_scroll_adjustment(controller, horizontal, dx ? dx : dy);
    return true;
}

static gboolean calc_display_stack_wheel(GtkEventControllerScroll *controller, double dx, double dy, gpointer data)
{
    (void)dx;
    GdkModifierType state = gtk_event_controller_get_current_event_state(GTK_EVENT_CONTROLLER(controller));
    if (!dy || (state & GDK_SHIFT_MASK)) return false;
    calc_display_t *display = data;
    GtkAdjustment *vertical = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(display->stack_scroll));
    if (gtk_adjustment_get_upper(vertical) <= gtk_adjustment_get_page_size(vertical)) return false;
    calc_display_scroll_adjustment(controller, vertical, dy);
    return true;
}

static void calc_display_layout(calc_display_t *display)
{
    bool grid = calc_display_showing_stack(display);
    gtk_widget_set_visible(display->stack_rows, grid);
    bool heading = grid || display->answer_accessory;
    gtk_widget_set_visible(display->entry_header, heading);
    if (display->answer_copy) gtk_widget_set_visible(display->answer_copy, heading);
    gtk_label_set_text(GTK_LABEL(display->entry_header), display->mode == CALC_DISPLAY_ERROR ? "!" :
                       display->mode == CALC_DISPLAY_RESULT ? "Ans" : "E");
    gtk_accessible_update_property(GTK_ACCESSIBLE(display->entry_header), GTK_ACCESSIBLE_PROPERTY_LABEL,
        display->mode == CALC_DISPLAY_ERROR ? "Calculation error" :
        display->mode == CALC_DISPLAY_RESULT ? "Answer" : "Pending entry", -1);
    gtk_widget_set_size_request(display->scroll, -1, display->phone ? 40 : CALC_ANSWER_HEIGHT);
    gtk_widget_set_size_request(display->stack_scroll, -1, grid ?
        (display->phone ? (display->phone_landscape ? 88 : 96) : 156) : -1);
    gtk_widget_set_size_request(display->root, -1, -1);
    gtk_scrolled_window_set_max_content_height(GTK_SCROLLED_WINDOW(display->root), -1);
    int height = (display->phone ? (grid ? (display->phone_landscape ? 148 : 176) : 80) :
                  (grid ? CALC_STACK_HEIGHT : CALC_SINGLE_HEIGHT)) - 2;
    gtk_scrolled_window_set_min_content_height(GTK_SCROLLED_WINDOW(display->root), height);
    gtk_scrolled_window_set_max_content_height(GTK_SCROLLED_WINDOW(display->root), height);
    gtk_scrolled_window_set_propagate_natural_height(GTK_SCROLLED_WINDOW(display->scroll), false);
    gtk_widget_set_vexpand(display->scroll, !grid);
    gtk_widget_set_valign(display->view, display->mode == CALC_DISPLAY_RESULT ? GTK_ALIGN_CENTER : GTK_ALIGN_FILL);
    gtk_text_view_set_wrap_mode(GTK_TEXT_VIEW(display->view), GTK_WRAP_NONE);
    gtk_text_view_set_cursor_visible(GTK_TEXT_VIEW(display->view), display->mode == CALC_DISPLAY_INPUT);
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(display->scroll),
                                  GTK_POLICY_EXTERNAL, GTK_POLICY_AUTOMATIC);
    gtk_scrolled_window_set_overlay_scrolling(GTK_SCROLLED_WINDOW(display->stack_scroll), display->phone);
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(display->stack_scroll),
        GTK_POLICY_NEVER, grid && (display->phone || display->stack_depth > 4) ?
        GTK_POLICY_AUTOMATIC : GTK_POLICY_NEVER);
    gtk_widget_set_visible(display->stack_scroll, grid);
    gtk_widget_set_visible(display->answer_separator, grid);
    gtk_widget_set_visible(display->entry_unit, true);
    gtk_widget_set_visible(display->horizontal_strip, true);
    calc_display_scroll_stack(display->scrolling, grid ? calc_stack_grid_horizontal(display->stack_rows) : NULL);
    calc_display_horizontal(gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(display->horizontal)), display);
    if (grid) gtk_widget_add_css_class(display->root, "stack-mode");
    else gtk_widget_remove_css_class(display->root, "stack-mode");
    if (display->infix) gtk_widget_add_css_class(display->root, "infix-mode");
    else gtk_widget_remove_css_class(display->root, "infix-mode");
    calc_display_render_answer(display);
    calc_display_queue_scroll(display);
}

static gboolean calc_display_copy_reset(gpointer data)
{
    calc_display_t *display = data;
    display->copied_timeout = 0;
    gtk_widget_set_opacity(display->entry_header, 1);
    gtk_widget_set_visible(display->copy_notice, false);
    gtk_accessible_update_property(GTK_ACCESSIBLE(display->answer_copy), GTK_ACCESSIBLE_PROPERTY_LABEL,
                                   "Copy complete answer", -1);
    return G_SOURCE_REMOVE;
}

static void calc_display_copy_button(calc_display_t *display, bool phone)
{
    if (phone == (display->answer_copy != NULL)) return;
    g_object_ref(display->entry_header);
    if (phone) {
        gtk_size_group_remove_widget(display->header_width, display->entry_header);
        gtk_grid_remove(GTK_GRID(display->panes), display->entry_header);
        GtkWidget *overlay = gtk_overlay_new();
        gtk_overlay_set_child(GTK_OVERLAY(overlay), display->entry_header);
        display->copy_notice = gtk_label_new("Copied");
        gtk_widget_add_css_class(display->copy_notice, "answer-copy-notice");
        gtk_widget_set_visible(display->copy_notice, false);
        gtk_overlay_add_overlay(GTK_OVERLAY(overlay), display->copy_notice);
        gtk_overlay_set_measure_overlay(GTK_OVERLAY(overlay), display->copy_notice, false);
        display->answer_copy = gtk_button_new();
        gtk_widget_add_css_class(display->answer_copy, "answer-copy");
        gtk_button_set_child(GTK_BUTTON(display->answer_copy), overlay);
        gtk_actionable_set_action_name(GTK_ACTIONABLE(display->answer_copy), "app.phone-copy");
        gtk_actionable_set_action_target_value(GTK_ACTIONABLE(display->answer_copy), g_variant_new_boolean(true));
        gtk_accessible_update_property(GTK_ACCESSIBLE(display->answer_copy), GTK_ACCESSIBLE_PROPERTY_LABEL,
                                       "Copy complete answer", -1);
        gtk_size_group_add_widget(display->header_width, display->answer_copy);
        gtk_grid_attach(GTK_GRID(display->panes), display->answer_copy, 0, 2, 1, 1);
    } else {
        if (display->copied_timeout) g_source_remove(display->copied_timeout);
        calc_display_copy_reset(display);
        GtkWidget *overlay = gtk_button_get_child(GTK_BUTTON(display->answer_copy));
        gtk_overlay_set_child(GTK_OVERLAY(overlay), NULL);
        gtk_size_group_remove_widget(display->header_width, display->answer_copy);
        gtk_grid_remove(GTK_GRID(display->panes), display->answer_copy);
        display->answer_copy = display->copy_notice = NULL;
        gtk_size_group_add_widget(display->header_width, display->entry_header);
        gtk_grid_attach(GTK_GRID(display->panes), display->entry_header, 0, 2, 1, 1);
    }
    g_object_unref(display->entry_header);
}

/* Apply compact phone sizing and touch scrolling without changing values or entry text. */
void calc_display_set_phone(calc_display_t *display, bool phone)
{
    if (!display || display->phone == phone) return;
    display->phone = phone;
    calc_display_copy_button(display, phone);
    gtk_text_view_set_input_hints(GTK_TEXT_VIEW(display->view), phone ? GTK_INPUT_HINT_INHIBIT_OSK : GTK_INPUT_HINT_NONE);
    /* The display keeps hardware-keyboard editing; only search and settings should request the phone keyboard. */
    g_object_set(display->view, "im-module", phone ? "simple" : NULL, NULL);
    calc_display_stack_selection(display->stack_rows, phone);
    calc_display_phone_selection(G_OBJECT(display->buffer), NULL, display);
    gtk_event_controller_set_propagation_phase(GTK_EVENT_CONTROLLER(display->phone_pan),
                                               phone ? GTK_PHASE_CAPTURE : GTK_PHASE_NONE);
    calc_display_layout(display);
}

/* Acknowledge a completed browser clipboard write without changing the number viewport's allocation. */
void calc_display_copy_confirm(calc_display_t *display)
{
    if (!display || !display->answer_copy) return;
    if (display->copied_timeout) g_source_remove(display->copied_timeout);
    gtk_widget_set_opacity(display->entry_header, 0);
    gtk_widget_set_visible(display->copy_notice, true);
    gtk_accessible_update_property(GTK_ACCESSIBLE(display->answer_copy), GTK_ACCESSIBLE_PROPERTY_LABEL, "Copied", -1);
    display->copied_timeout = g_timeout_add(1800, calc_display_copy_reset, display);
}

/* The title-bar-free landscape layout gives its recovered height to the register viewport. */
void calc_display_set_phone_landscape(calc_display_t *display, bool landscape)
{
    if (!display || !display->phone || display->phone_landscape == landscape) return;
    display->phone_landscape = landscape;
    calc_display_layout(display);
}

static void calc_display_selection(calc_display_t *display, unsigned *cursor, unsigned *anchor)
{
    GtkTextIter insert, bound;
    gtk_text_buffer_get_iter_at_mark(display->buffer, &insert, gtk_text_buffer_get_insert(display->buffer));
    gtk_text_buffer_get_iter_at_mark(display->buffer, &bound, gtk_text_buffer_get_selection_bound(display->buffer));
    *cursor = (unsigned)gtk_text_iter_get_offset(&insert);
    *anchor = (unsigned)gtk_text_iter_get_offset(&bound);
}

static void calc_display_select(calc_display_t *display, unsigned cursor, unsigned anchor)
{
    GtkTextIter insert, bound;
    unsigned count = (unsigned)gtk_text_buffer_get_char_count(display->buffer);
    gtk_text_buffer_get_iter_at_offset(display->buffer, &insert, (int)MIN(cursor, count));
    gtk_text_buffer_get_iter_at_offset(display->buffer, &bound, (int)MIN(anchor, count));
    gtk_text_buffer_select_range(display->buffer, &insert, &bound);
}

bool calc_display_capture_session(calc_display_t *display, calc_session_view_t *view)
{
    if (!display || !view || view->input)
        return false;
    bool retained = display->mode == CALC_DISPLAY_ERROR;
    calc_display_mode_t mode = retained ? display->saved_mode : display->mode;
    const char *input = calc_display_input(display);
    string_t *text = string_new();
    if (!text || string_append_bytes(text, input, strlen(input)) != 0) {
        string_free(text);
        return false;
    }
    view->input = text;
    view->annotations = calc_display_annotations(display);
    if (!view->annotations)
        return false;
    view->editing = mode == CALC_DISPLAY_INPUT;
    view->presentation = retained ? display->saved_presentation : display->presentation;
    view->stack = display->stack_enabled;
    if (retained) {
        view->cursor = display->saved_cursor;
        view->anchor = display->saved_anchor;
    } else if (view->editing)
        calc_display_selection(display, &view->cursor, &view->anchor);
    return true;
}

bool calc_display_restore_session(calc_display_t *display, const calc_t *calculator, const calc_session_view_t *view)
{
    if (!display || !calculator || !view || !view->input)
        return false;
    if (view->editing) {
        if (!calc_display_set_input(display, string_c_str(view->input)))
            return false;
        if (!calc_display_annotate(display, view->annotations))
            return false;
        calc_display_select(display, view->cursor, view->anchor);
    } else {
        string_t *text = calc_result_present(calculator, view->presentation);
        if (!text && view->presentation != CALC_DECIMAL)
            return false;
        bool ok = calc_display_show_value(display, calculator, text ? string_c_str(text) : NULL, view->presentation);
        string_free(text);
        if (!ok) return false;
    }
    return true;
}

static void calc_display_changed(GtkTextBuffer *buffer, gpointer data)
{
    (void)buffer;
    calc_display_t *display = data;
    string_free(display->cache);
    display->cache = NULL;
    if (!display->updating)
        calc_display_queue_scroll(display);
}

static void calc_display_align_unit(calc_display_t *display, const GdkRectangle *glyph)
{
    if (!display->answer_accessory) return;
    GtkLabel *unit = GTK_LABEL(display->entry_unit);
    PangoLayout *layout = gtk_label_get_layout(unit);
    int layout_y, height, view_y;
    gtk_label_get_layout_offsets(unit, NULL, &layout_y);
    pango_layout_get_pixel_size(layout, NULL, &height);
    int available = gtk_widget_get_height(display->entry_unit) - height;
    if (available <= 0) return;
    gtk_text_view_buffer_to_window_coords(GTK_TEXT_VIEW(display->view), GTK_TEXT_WINDOW_WIDGET,
                                         0, glyph->y, NULL, &view_y);
    graphene_point_t source = GRAPHENE_POINT_INIT(0, view_y + glyph->height / 2.0), target;
    if (!gtk_widget_compute_point(display->view, display->entry_unit, &source, &target)) return;
    double difference = target.y - layout_y - height / 2.0;
    if (fabs(difference) > 0.5)
        gtk_label_set_yalign(unit, CLAMP(gtk_label_get_yalign(unit) + difference / available, 0, 1));
}

static void calc_display_measure_unit_column(calc_display_t *display)
{
    if (!display->answer_accessory || !gtk_widget_get_visible(display->answer_accessory)) return;
    int control_height, unit_height, requested_height;
    gtk_widget_measure(display->answer_accessory, GTK_ORIENTATION_VERTICAL, -1, &control_height, NULL, NULL, NULL);
    gtk_widget_measure(display->entry_unit, GTK_ORIENTATION_VERTICAL, -1, &unit_height, NULL, NULL, NULL);
    gtk_widget_get_size_request(display->unit_column, NULL, &requested_height);
    /* A centred single-line marker needs the same free space above and below the accessory's height. */
    int height = 2 * control_height + unit_height;
    if (requested_height != height) gtk_widget_set_size_request(display->unit_column, -1, height);
}

static gboolean calc_display_scroll_bottom(GtkWidget *widget, GdkFrameClock *clock, gpointer data)
{
    (void)widget;
    (void)clock;
    calc_display_t *display = data;
    calc_display_render_answer(display);
    calc_display_measure_unit_column(display);
    {
        GtkTextIter start, end;
        gtk_text_buffer_get_bounds(display->buffer, &start, &end);
        char *text = gtk_text_buffer_get_text(display->buffer, &start, &end, false);
        PangoLayout *layout = gtk_widget_create_pango_layout(display->view, text);
        int width;
        pango_layout_get_pixel_size(layout, &width, NULL);
        int common_width = width + 20;
        GtkGrid *values = calc_display_showing_stack(display) ?
                          calc_stack_grid_column(display->stack_rows, CALC_STACK_VALUES) : NULL;
        /* Every visible snapshot has at most CALC_STACK_LIMIT (64) register rows. */
        for (GtkWidget *cell = values ? gtk_widget_get_first_child(GTK_WIDGET(values)) : NULL; cell;
             cell = gtk_widget_get_next_sibling(cell)) {
            int cell_width, cell_height;
            pango_layout_get_pixel_size(gtk_label_get_layout(GTK_LABEL(cell)), &cell_width, &cell_height);
            common_width = MAX(common_width, cell_width + 20);
        }
        if (values) {
            int requested_width, requested_height;
            gtk_widget_get_size_request(GTK_WIDGET(values), &requested_width, &requested_height);
            if (requested_width != common_width)
                gtk_widget_set_size_request(GTK_WIDGET(values), common_width, -1);
        }
        int right = MAX(0, common_width - width - 20);
        if (gtk_text_view_get_right_margin(GTK_TEXT_VIEW(display->view)) != right)
            gtk_text_view_set_right_margin(GTK_TEXT_VIEW(display->view), right);
        bool imaginary = display->grid_rendered && display->answer_imaginary_line;
        GdkRectangle bounds = {0}, visible = {0};
        if (imaginary) {
            GtkTextIter unit;
            gtk_text_buffer_get_end_iter(display->buffer, &unit);
            gtk_text_iter_backward_char(&unit);
            gtk_text_view_get_iter_location(GTK_TEXT_VIEW(display->view), &unit, &bounds);
            gtk_text_view_get_visible_rect(GTK_TEXT_VIEW(display->view), &visible);
            calc_display_align_unit(display, &bounds);
        }
        gtk_widget_set_opacity(display->entry_unit,
            imaginary && bounds.x + bounds.width > visible.x + visible.width ? 1 : 0);
        g_object_unref(layout);
        g_free(text);
    }
    /* Font reflow and focus scrolling must settle before the final stack position is selected. */
    if (display->scroll_frames++ < 2)
        return G_SOURCE_CONTINUE;
    if (calc_display_showing_stack(display) && display->scroll_to_bottom) {
        GtkAdjustment *adjustment = gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(display->stack_scroll));
        gtk_adjustment_set_value(adjustment, gtk_adjustment_get_upper(adjustment) -
                                             gtk_adjustment_get_page_size(adjustment));
        /* A range callback can set the value during allocation, before the viewport applies its new offset. */
        gtk_widget_queue_allocate(gtk_widget_get_parent(display->stack_rows));
    }
    display->scroll_to_bottom = false;
    display->scroll_tick = 0;
    return G_SOURCE_REMOVE;
}

static void calc_display_schedule_scroll(calc_display_t *display, bool bottom)
{
    display->scroll_to_bottom |= bottom;
    if (bottom) display->scroll_frames = 0;
    if (!display->scroll_tick)
        display->scroll_tick = gtk_widget_add_tick_callback(display->root, calc_display_scroll_bottom, display, NULL);
}

static void calc_display_queue_scroll(calc_display_t *display)
{
    calc_display_schedule_scroll(display, true);
}

static void calc_display_buffer_replace(calc_display_t *display, const char *text)
{
    char *copy = g_strdup(text);
    calc_entry_clear(display->buffer);
    if (display->mode == CALC_DISPLAY_ERROR)
        gtk_widget_add_css_class(display->view, "error");
    else
        gtk_widget_remove_css_class(display->view, "error");
    display->updating = true;
    if (display->editing_signal) {
        /* A native edit already owns a user action; set_text would begin an incompatible irreversible action. */
        GtkTextIter start, end;
        gtk_text_buffer_get_bounds(display->buffer, &start, &end);
        gtk_text_buffer_delete(display->buffer, &start, &end);
        gtk_text_buffer_insert(display->buffer, &start, copy, -1);
    } else
        gtk_text_buffer_set_text(display->buffer, copy, -1);
    g_free(copy);
    GtkTextIter end;
    gtk_text_buffer_get_end_iter(display->buffer, &end);
    if (display->mode != CALC_DISPLAY_INPUT)
        gtk_text_buffer_get_start_iter(display->buffer, &end);
    gtk_text_buffer_place_cursor(display->buffer, &end);
    display->updating = false;
}

/* Native component text controls the answer layout; the canonical value remains available to copy/session callers. */
static void calc_display_render_answer(calc_display_t *display)
{
    bool structured = display->mode == CALC_DISPLAY_RESULT && display->grid_answer;
    GtkAdjustment *horizontal = gtk_scrolled_window_get_hadjustment(GTK_SCROLLED_WINDOW(display->scroll));
    int width = (int)gtk_adjustment_get_page_size(horizontal);
    guint serial = pango_context_get_serial(gtk_widget_get_pango_context(display->view));
    if (structured && (!display->grid_rendered || width != display->answer_layout_width ||
                       serial != display->answer_layout_serial)) {
        PangoLayout *layout = calc_text_view_layout(display->view, string_c_str(display->grid_answer));
        char *text = calc_stack_value_text(layout, string_c_str(display->grid_answer), width);
        g_object_unref(layout);
        display->answer_split = text && strchr(text, '\n');
        display->answer_layout_width = width;
        display->answer_layout_serial = serial;
        GtkTextIter start, end;
        gtk_text_buffer_get_bounds(display->buffer, &start, &end);
        char *previous = gtk_text_buffer_get_text(display->buffer, &start, &end, false);
        if (text && (!display->grid_rendered || strcmp(text, previous))) {
            unsigned cursor = 0, anchor = 0;
            bool retain_selection = display->grid_rendered;
            if (retain_selection) calc_display_selection(display, &cursor, &anchor);
            calc_display_buffer_replace(display, text);
            display->grid_rendered = true;
            if (display->answer_imaginary_line) {
                gtk_text_buffer_get_end_iter(display->buffer, &end);
                start = end;
                gtk_text_iter_backward_char(&start);
                gtk_text_buffer_apply_tag(display->buffer, display->imaginary_tag, &start, &end);
            }
            if (retain_selection) calc_display_select(display, cursor, anchor);
        }
        g_free(previous);
        g_free(text);
    } else if (!structured && display->grid_rendered) {
        if (display->mode == CALC_DISPLAY_RESULT && display->canonical)
            calc_display_buffer_replace(display, string_c_str(display->canonical));
        display->grid_rendered = false;
    }
    gtk_label_set_text(GTK_LABEL(display->entry_unit), !structured || !display->answer_imaginary_line ? "" :
                       display->answer_split && !display->answer_accessory ? "\ni" : "i");
    gtk_widget_set_opacity(display->entry_unit, 0);
    GtkWidget *widgets[] = {display->view, display->entry_header, display->entry_unit};
    for (unsigned i = 0; i < G_N_ELEMENTS(widgets); ++i) {
        if (display->mode == CALC_DISPLAY_RESULT)
            gtk_widget_add_css_class(widgets[i], "stack-answer");
        else
            gtk_widget_remove_css_class(widgets[i], "stack-answer");
    }
}

static void calc_display_replace(calc_display_t *display, const char *text)
{
    string_t *canonical = display->mode == CALC_DISPLAY_RESULT ? string_new_with(text) : NULL;
    string_t *previous = display->canonical;
    display->canonical = canonical;
    display->grid_rendered = false;
    calc_display_buffer_replace(display, text);
    string_free(previous);
    gtk_adjustment_set_value(gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(display->horizontal)), 0);
    calc_display_layout(display);
}

static bool calc_display_continuation(const char *text, size_t length)
{
    return (length == 1 && strchr("+-*/^!%", *text)) || (length == 2 && !memcmp(text, "^2", 2));
}

static void calc_display_inserted(GtkTextBuffer *buffer, GtkTextIter *location, char *text, int length, gpointer data)
{
    calc_display_t *display = data;
    if (display->updating)
        return;
    if (display->mode != CALC_DISPLAY_INPUT) {
        g_signal_stop_emission_by_name(buffer, "insert-text");
        display->editing_signal = true;
        string_t *input = string_new();
        if (display->infix && calc_display_continuation(text, (size_t)length))
            string_append_cstr(input, display->has_answer ? "ans" : "0");
        if (input && string_append_bytes(input, text, (size_t)length) >= 0)
            calc_display_set_input(display, string_c_str(input));
        string_free(input);
        display->editing_signal = false;
        gtk_text_buffer_get_end_iter(buffer, location);
        return;
    }
    size_t bytes = strlen(calc_display_text(display));
    if ((size_t)length > CALC_INPUT_LIMIT || bytes > CALC_INPUT_LIMIT - (size_t)length) {
        g_signal_stop_emission_by_name(buffer, "insert-text");
        gtk_widget_error_bell(display->view);
    } else if (calc_fraction_entry_insert(buffer, location, text, length))
        g_signal_stop_emission_by_name(buffer, "insert-text");
}

static void calc_display_backspace(GtkTextView *view, gpointer data)
{
    calc_display_t *display = data;
    if (!display->updating && display->mode == CALC_DISPLAY_INPUT && calc_fraction_entry_backspace(view))
        g_signal_stop_emission_by_name(view, "backspace");
}

static void calc_display_deleted(GtkTextBuffer *buffer, GtkTextIter *start, GtkTextIter *end, gpointer data)
{
    calc_display_t *display = data;
    if (display->updating || display->mode == CALC_DISPLAY_INPUT)
        return;
    g_signal_stop_emission_by_name(buffer, "delete-range");
    display->editing_signal = true;
    calc_display_set_input(display, "");
    display->editing_signal = false;
    gtk_text_buffer_get_end_iter(buffer, start);
    *end = *start;
}

/* Own the shared frame so delayed window jobs cannot outlive either display pane. */
calc_display_t *calc_display_new(void)
{
    calc_display_t *display = g_new0(calc_display_t, 1);
    display->root = gtk_scrolled_window_new();
    g_object_ref_sink(display->root);
    gtk_widget_add_css_class(display->root, "display-frame");
    gtk_widget_set_overflow(display->root, GTK_OVERFLOW_HIDDEN);
    gtk_widget_set_vexpand(display->root, false);
    display->panes = gtk_grid_new();
    gtk_widget_set_hexpand(display->panes, true);
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(display->root), GTK_POLICY_NEVER, GTK_POLICY_EXTERNAL);
    gtk_scrolled_window_set_propagate_natural_height(GTK_SCROLLED_WINDOW(display->root), true);
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(display->root), display->panes);
    display->stack_scroll = gtk_scrolled_window_new();
    g_signal_connect(gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(display->stack_scroll)),
                     "changed", G_CALLBACK(calc_display_stack_range), display);
    gtk_widget_add_css_class(display->stack_scroll, "stack-pane");
    gtk_scrolled_window_set_overlay_scrolling(GTK_SCROLLED_WINDOW(display->stack_scroll), false);
    gtk_widget_set_vexpand(display->stack_scroll, true);
    display->stack_rows = gtk_grid_new();
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(display->stack_scroll), display->stack_rows);
    gtk_grid_attach(GTK_GRID(display->panes), display->stack_scroll, 0, 0, 3, 1);
    display->answer_separator = gtk_separator_new(GTK_ORIENTATION_HORIZONTAL);
    gtk_widget_add_css_class(display->answer_separator, "stack-answer-separator");
    gtk_grid_attach(GTK_GRID(display->panes), display->answer_separator, 0, 1, 3, 1);
    display->horizontal = gtk_scrollbar_new(GTK_ORIENTATION_HORIZONTAL, NULL);
    gtk_widget_set_name(display->horizontal, "marscalc-stack-horizontal");
    gtk_widget_add_css_class(display->horizontal, "stack-horizontal");
    calc_header_tooltip(display->horizontal,
        "Scroll stack values and the entry or answer together to reveal remaining digits.");
    display->horizontal_strip = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 0);
    gtk_widget_add_css_class(display->horizontal_strip, "stack-horizontal-strip");
    gtk_widget_set_size_request(display->horizontal_strip, -1, 12);
    gtk_widget_set_hexpand(display->horizontal, true);
    gtk_box_append(GTK_BOX(display->horizontal_strip), display->horizontal);
    gtk_grid_attach(GTK_GRID(display->panes), display->horizontal_strip, 0, 3, 3, 1);
    display->entry_header = gtk_label_new("E");
    gtk_label_set_width_chars(GTK_LABEL(display->entry_header), 3);
    calc_header_tooltip(display->entry_header, "Pending entry; committed register labels remain unchanged");
    gtk_accessible_update_property(GTK_ACCESSIBLE(display->entry_header), GTK_ACCESSIBLE_PROPERTY_LABEL,
                                   "Pending entry", -1);
    gtk_widget_add_css_class(display->entry_header, "stack-register");
    display->header_width = gtk_size_group_new(GTK_SIZE_GROUP_HORIZONTAL);
    gtk_size_group_add_widget(display->header_width, display->entry_header);
    display->unit_width = gtk_size_group_new(GTK_SIZE_GROUP_HORIZONTAL);
    display->entry_unit = gtk_label_new("");
    gtk_label_set_xalign(GTK_LABEL(display->entry_unit), 0);
    gtk_label_set_width_chars(GTK_LABEL(display->entry_unit), 1);
    gtk_widget_add_css_class(display->entry_unit, "stack-unit");
    gtk_size_group_add_widget(display->unit_width, display->entry_unit);
    gtk_grid_attach(GTK_GRID(display->panes), display->entry_unit, 2, 2, 1, 1);
    gtk_grid_attach(GTK_GRID(display->panes), display->entry_header, 0, 2, 1, 1);
    display->scroll = gtk_scrolled_window_new();
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(display->scroll), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
    gtk_scrolled_window_set_overlay_scrolling(GTK_SCROLLED_WINDOW(display->scroll), false);
    gtk_widget_set_hexpand(display->scroll, true);
    display->view = calc_text_view_new();
    display->buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(display->view));
    display->imaginary_tag = gtk_text_buffer_create_tag(display->buffer, "calc-answer-unit", "style", PANGO_STYLE_ITALIC, NULL);
    display->infix = true;
    gtk_widget_add_css_class(display->view, "display");
    gtk_text_view_set_wrap_mode(GTK_TEXT_VIEW(display->view), GTK_WRAP_NONE);
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(display->scroll), display->view);
    display->answer_overlay = gtk_overlay_new();
    gtk_overlay_set_child(GTK_OVERLAY(display->answer_overlay), display->scroll);
    gtk_grid_attach(GTK_GRID(display->panes), display->answer_overlay, 1, 2, 1, 1);
    display->scrolling = calc_display_scroll_new(GTK_SCROLLED_WINDOW(display->scroll), GTK_SCROLLBAR(display->horizontal));
    g_signal_connect(gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(display->horizontal)), "changed",
                     G_CALLBACK(calc_display_horizontal), display);
    g_signal_connect(gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(display->horizontal)), "value-changed",
                     G_CALLBACK(calc_display_horizontal), display);
    g_signal_connect(display->buffer, "changed", G_CALLBACK(calc_display_changed), display);
    g_signal_connect(display->buffer, "notify::has-selection", G_CALLBACK(calc_display_phone_selection), display);
    g_signal_connect(display->buffer, "insert-text", G_CALLBACK(calc_display_inserted), display);
    g_signal_connect(display->buffer, "delete-range", G_CALLBACK(calc_display_deleted), display);
    g_signal_connect_after(display->buffer, "insert-text", G_CALLBACK(calc_entry_inserted), display);
    g_signal_connect(display->view, "backspace", G_CALLBACK(calc_display_backspace), display);
    display->wheel = gtk_event_controller_scroll_new(GTK_EVENT_CONTROLLER_SCROLL_BOTH_AXES);
    gtk_event_controller_set_propagation_phase(display->wheel, GTK_PHASE_CAPTURE);
    g_signal_connect(display->wheel, "scroll", G_CALLBACK(calc_display_wheel), display);
    gtk_widget_add_controller(display->root, g_object_ref(display->wheel));
    display->stack_wheel = gtk_event_controller_scroll_new(GTK_EVENT_CONTROLLER_SCROLL_BOTH_AXES);
    gtk_event_controller_set_propagation_phase(display->stack_wheel, GTK_PHASE_CAPTURE);
    g_signal_connect(display->stack_wheel, "scroll", G_CALLBACK(calc_display_stack_wheel), display);
    gtk_widget_add_controller(display->stack_scroll, g_object_ref(display->stack_wheel));
    display->phone_pan = gtk_gesture_drag_new();
    gtk_gesture_single_set_touch_only(GTK_GESTURE_SINGLE(display->phone_pan), true);
    gtk_event_controller_set_name(GTK_EVENT_CONTROLLER(display->phone_pan), "marscalc-phone-pan");
    gtk_event_controller_set_propagation_phase(GTK_EVENT_CONTROLLER(display->phone_pan), GTK_PHASE_NONE);
    g_signal_connect(display->phone_pan, "drag-begin", G_CALLBACK(calc_display_phone_pan_begin), display);
    g_signal_connect(display->phone_pan, "drag-update", G_CALLBACK(calc_display_phone_pan_update), display);
    gtk_widget_add_controller(display->scroll, g_object_ref(GTK_EVENT_CONTROLLER(display->phone_pan)));
    calc_display_show_result(display, NULL);
    return display;
}

/* Parent a main-thread control in the answer's own allocation, independently of stack height. */
void calc_display_add_answer_control(calc_display_t *display, GtkWidget *control)
{
    if (!display || !control)
        return;
    gtk_overlay_add_overlay(GTK_OVERLAY(display->answer_overlay), control);
    gtk_overlay_set_measure_overlay(GTK_OVERLAY(display->answer_overlay), control, false);
}

/* Reserve the top of the right-hand unit column for accessories, above the imaginary marker. */
void calc_display_set_answer_accessory(calc_display_t *display, GtkWidget *control)
{
    if (!display || (control && gtk_widget_get_parent(control))) return;
    if (!display->unit_column) {
        g_object_ref(display->entry_unit);
        gtk_size_group_remove_widget(display->unit_width, display->entry_unit);
        gtk_grid_remove(GTK_GRID(display->panes), display->entry_unit);
        display->unit_column = gtk_overlay_new();
        gtk_widget_add_css_class(display->unit_column, "answer-unit-column");
        gtk_widget_set_vexpand(display->entry_unit, true);
        gtk_overlay_set_child(GTK_OVERLAY(display->unit_column), display->entry_unit);
        g_object_unref(display->entry_unit);
        gtk_size_group_add_widget(display->unit_width, display->unit_column);
        gtk_grid_attach(GTK_GRID(display->panes), display->unit_column, 2, 2, 1, 1);
    }
    if (display->answer_accessory)
        gtk_overlay_remove_overlay(GTK_OVERLAY(display->unit_column), display->answer_accessory);
    display->answer_accessory = control;
    if (control) {
        gtk_overlay_add_overlay(GTK_OVERLAY(display->unit_column), control);
        gtk_overlay_set_measure_overlay(GTK_OVERLAY(display->unit_column), control, true);
    } else gtk_widget_set_size_request(display->unit_column, -1, -1);
    gtk_label_set_yalign(GTK_LABEL(display->entry_unit), 0.5);
    calc_display_layout(display);
}

/* Disconnect borrowed callbacks before releasing the widget tree and cached text. */
void calc_display_free(calc_display_t *display)
{
    if (!display)
        return;
    if (display->copied_timeout) g_source_remove(display->copied_timeout);
    g_signal_handlers_disconnect_by_data(display->buffer, display);
    g_signal_handlers_disconnect_by_data(display->view, display);
    g_signal_handlers_disconnect_by_data(display->wheel, display);
    g_object_unref(display->wheel);
    g_signal_handlers_disconnect_by_data(display->stack_wheel, display);
    g_object_unref(display->stack_wheel);
    g_signal_handlers_disconnect_by_data(display->phone_pan, display);
    g_object_unref(display->phone_pan);
    g_signal_handlers_disconnect_by_data(gtk_scrollbar_get_adjustment(GTK_SCROLLBAR(display->horizontal)), display);
    g_signal_handlers_disconnect_by_data(
        gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(display->stack_scroll)), display);
    if (display->scroll_tick)
        gtk_widget_remove_tick_callback(display->root, display->scroll_tick);
    calc_display_scroll_free(display->scrolling);
    g_object_unref(display->header_width);
    g_object_unref(display->unit_width);
    g_object_unref(display->root);
    string_free(display->canonical);
    string_free(display->grid_answer);
    string_free(display->cache);
    string_free(display->saved);
    string_free(display->saved_annotations);
    g_free(display);
}

/* Borrow the fixed-height calculator surface. */
GtkWidget *calc_display_widget(const calc_display_t *display)
{
    return display ? display->root : NULL;
}

/* Borrow the editable entry, result and diagnostic view. */
GtkWidget *calc_display_editor(const calc_display_t *display)
{
    return display ? display->view : NULL;
}

/* Measure the phone's labelled Copy target without treating the scrollable digits as a button. */
bool calc_display_answer_copy_bounds(const calc_display_t *display, GtkWidget *target, graphene_rect_t *bounds)
{
    return display && target && bounds && display->answer_copy && gtk_widget_get_mapped(display->answer_copy) &&
           gtk_widget_compute_bounds(display->answer_copy, target, bounds);
}

/* Borrow the independently scrollable, read-only stack view. */
GtkWidget *calc_display_stack_grid(const calc_display_t *display)
{
    return display ? display->stack_rows : NULL;
}

/* Cache a native buffer copy until the next edit, without reparsing mathematical output. */
const char *calc_display_text(calc_display_t *display)
{
    if (!display)
        return "";
    if (display->mode == CALC_DISPLAY_RESULT && display->canonical)
        return string_c_str(display->canonical);
    if (!display->cache) {
        GtkTextIter start, end;
        gtk_text_buffer_get_bounds(display->buffer, &start, &end);
        char *text = gtk_text_buffer_get_text(display->buffer, &start, &end, false);
        display->cache = string_new_with(text);
        g_free(text);
    }
    return display->cache ? string_c_str(display->cache) : "";
}

/* Only actual entry text is supplied to the numerical controller. */
const char *calc_display_input(calc_display_t *display)
{
    if (!display)
        return "";
    if (display->mode == CALC_DISPLAY_ERROR)
        return display->saved_mode == CALC_DISPLAY_INPUT && display->saved ? string_c_str(display->saved) : "";
    return display->mode == CALC_DISPLAY_INPUT ? calc_display_text(display) : "";
}

/* Replace the editable input; this never changes calculator operands. */
bool calc_display_set_input(calc_display_t *display, const char *input)
{
    if (!display || !input || strnlen(input, CALC_INPUT_LIMIT + 1) > CALC_INPUT_LIMIT)
        return false;
    display->mode = CALC_DISPLAY_INPUT;
    display->presentation = CALC_DECIMAL;
    calc_display_replace(display, input);
    string_free(display->saved);
    display->saved = NULL;
    string_free(display->saved_annotations);
    display->saved_annotations = NULL;
    return true;
}

/* Render one of the four temporary answer views while leaving every calculation operand in the controller. */
void calc_display_show_presentation(calc_display_t *display, const char *text, calc_presentation_t presentation)
{
    if (!display || (unsigned)presentation >= CALC_PRESENTATION_COUNT)
        return;
    display->mode = CALC_DISPLAY_RESULT;
    display->presentation = text ? presentation : CALC_DECIMAL;
    string_free(display->grid_answer);
    display->grid_answer = NULL;
    display->has_answer = text != NULL;
    calc_display_replace(display, text ? text : "0");
    string_free(display->saved);
    display->saved = NULL;
    string_free(display->saved_annotations);
    display->saved_annotations = NULL;
}

/* Render a result at full stored precision and wait for a new entry or ans continuation. */
void calc_display_show_result(calc_display_t *display, const char *text)
{
    calc_display_show_presentation(display, text, CALC_DECIMAL);
}

/* Retain the DMS presentation kind separately from the numeric answer and pending entry. */
void calc_display_show_dms(calc_display_t *display, const char *text)
{
    if (text)
        calc_display_show_presentation(display, text, CALC_DMS);
}

/* Preserve the cursor and explicit selection while using the same buffer signals as native typing. */
bool calc_display_insert(calc_display_t *display, const char *text)
{
    if (!display || !text)
        return false;
    size_t length = strnlen(text, CALC_INPUT_LIMIT + 1);
    if (length > CALC_INPUT_LIMIT)
        return false;
    GtkTextIter start, end;
    bool selection = display->mode == CALC_DISPLAY_INPUT &&
                     gtk_text_buffer_get_selection_bounds(display->buffer, &start, &end);
    size_t existing = display->mode == CALC_DISPLAY_INPUT ? strlen(calc_display_text(display)) : 0;
    if (selection) {
        char *selected = gtk_text_buffer_get_text(display->buffer, &start, &end, false);
        existing -= strlen(selected);
        g_free(selected);
    } else if (calc_display_showing_result(display) && display->infix && calc_display_continuation(text, length)) {
        existing = display->has_answer ? 3 : 1;
    }
    if (existing > CALC_INPUT_LIMIT - length)
        return false;
    gtk_widget_grab_focus(display->view);
    if (selection)
        gtk_text_buffer_delete(display->buffer, &start, &end);
    gtk_text_buffer_get_iter_at_mark(display->buffer, &start, gtk_text_buffer_get_insert(display->buffer));
    gtk_text_buffer_insert(display->buffer, &start, text, (int)length);
    gtk_text_buffer_place_cursor(display->buffer, &start);
    return true;
}

/* Named functions always open a call for following input; operator keys insert literal syntax. */
bool calc_display_insert_operation(calc_display_t *display, const char *operation, unsigned argument_count)
{
    if (!display || !operation || !*operation)
        return false;
    static const struct { const char *name, *text; } operators[] = {
        [0] = {"factorial", "!"},
        [1] = {"square", "^2"},
        [2] = {"neg", "-"},
    };
    /* All three initial-letter residues are distinct; complete names reject unrelated functions. */
    unsigned slot = (unsigned char)*operation % (sizeof operators / sizeof *operators);
    if (!strcmp(operators[slot].name, operation)) {
        if (!strcmp(operation, "neg") && calc_display_toggle_exponent_sign(display))
            return true;
        return calc_display_insert(display, operators[slot].text);
    }
    if (!operation[1] && strchr("+-*/^!", *operation))
        return calc_display_insert(display, operation);
    string_t *text = fmt_string("{operation}({closing}", FMT(operation), FMT(closing, argument_count ? "" : ")"));
    bool ok = text && calc_display_insert(display, string_c_str(text));
    string_free(text);
    return ok;
}

static bool calc_display_operand_edge(GtkTextIter at, bool before)
{
    if (before && !gtk_text_iter_backward_char(&at))
        return false;
    /* Only the nearest non-space character matters; each walk is bounded by CALC_INPUT_LIMIT. */
    while (!gtk_text_iter_is_end(&at)) {
        gunichar c = gtk_text_iter_get_char(&at);
        if (!g_unichar_isspace(c))
            return g_unichar_isalnum(c) || c == '_' || c == '.' || c == (before ? ')' : '(') ||
                   (before && c == '!');
        if (!(before ? gtk_text_iter_backward_char(&at) : gtk_text_iter_forward_char(&at)))
            break;
    }
    return false;
}

/* Keep constant digits separate from neighbouring operands without changing cursor or selection semantics. */
static bool calc_display_insert_numeric(calc_display_t *display, const char *text, const char *name)
{
    if (!display || !text || !*text)
        return false;
    bool left = false, right = false;
    if (display->mode == CALC_DISPLAY_INPUT) {
        GtkTextIter start, end;
        if (!gtk_text_buffer_get_selection_bounds(display->buffer, &start, &end)) {
            gtk_text_buffer_get_iter_at_mark(display->buffer, &start, gtk_text_buffer_get_insert(display->buffer));
            end = start;
        }
        left = calc_display_operand_edge(start, true);
        right = calc_display_operand_edge(end, false);
    }
    string_t *insertion = fmt_string("{prefix}{text}{suffix}", FMT(prefix, left ? "*" : ""), FMT(text),
                                    FMT(suffix, right ? "*" : ""));
    bool ok = insertion && calc_display_insert(display, string_c_str(insertion));
    if (ok && name) {
        GtkTextIter cursor;
        gtk_text_buffer_get_iter_at_mark(display->buffer, &cursor, gtk_text_buffer_get_insert(display->buffer));
        unsigned end = (unsigned)gtk_text_iter_get_offset(&cursor) - (right ? 1 : 0);
        ok = calc_entry_mark(display->buffer, end - (unsigned)g_utf8_strlen(text, -1), end, name);
    }
    string_free(insertion);
    return ok;
}

/* Insert ordinary numeric text without attributing a constant identity to coincident digits. */
bool calc_display_insert_number(calc_display_t *display, const char *text)
{
    return calc_display_insert_numeric(display, text, NULL);
}

/* Explicit keypad constants keep their identities independently of the displayed approximation. */
bool calc_display_insert_constant(calc_display_t *display, const char *text, const char *name)
{
    return name && calc_display_insert_numeric(display, text, name);
}

string_t *calc_display_annotations(calc_display_t *display)
{
    bool retained = display->mode == CALC_DISPLAY_ERROR;
    return retained ? (display->saved_annotations ? string_clone(display->saved_annotations) : string_new()) :
                     calc_display_editing(display) ? calc_entry_export(display->buffer) : string_new();
}

bool calc_display_annotate(calc_display_t *display, const string_t *annotations)
{
    return calc_entry_import(display->buffer, annotations);
}

string_t *calc_display_source(calc_display_t *display)
{
    return calc_display_editing(display) ? calc_entry_source(display->buffer) : string_new();
}

/* Recognise only a decimal mantissa, with an input-size-bounded backward walk from the cursor. */
static bool calc_display_mantissa_before(GtkTextIter at)
{
    bool digit = false, point = false;
    while (gtk_text_iter_backward_char(&at)) {
        gunichar c = gtk_text_iter_get_char(&at);
        if (c >= '0' && c <= '9')
            digit = true;
        else if (c == '.' && !point)
            point = true;
        else
            return digit && !g_unichar_isalnum(c) && c != '_' && c != '.';
    }
    return digit;
}

/* EE edits a decimal literal; it never invokes the exponential function or Euler's constant. */
bool calc_display_insert_exponent(calc_display_t *display)
{
    if (!display)
        return false;
    if (!calc_display_editing(display) || !*calc_display_input(display))
        return calc_display_insert(display, "1e");
    GtkTextIter start, end;
    if (gtk_text_buffer_get_selection_bounds(display->buffer, &start, &end))
        return false;
    gtk_text_buffer_get_iter_at_mark(display->buffer, &start, gtk_text_buffer_get_insert(display->buffer));
    gunichar next = gtk_text_iter_get_char(&start);
    return next != 'e' && next != 'E' && calc_display_mantissa_before(start) && calc_display_insert(display, "e");
}

/* A bounded local token walk distinguishes exponent signs from signs of whole operands. */
bool calc_display_toggle_exponent_sign(calc_display_t *display)
{
    if (!display || !calc_display_editing(display))
        return false;
    GtkTextIter at, end;
    if (gtk_text_buffer_get_selection_bounds(display->buffer, &at, &end))
        return false;
    gtk_text_buffer_get_iter_at_mark(display->buffer, &at, gtk_text_buffer_get_insert(display->buffer));
    while (gtk_text_iter_backward_char(&at)) {
        gunichar c = gtk_text_iter_get_char(&at);
        if (c >= '0' && c <= '9')
            continue;
        if ((c == '+' || c == '-') && !gtk_text_iter_backward_char(&at))
            return false;
        c = gtk_text_iter_get_char(&at);
        if ((c != 'e' && c != 'E') || !calc_display_mantissa_before(at))
            return false;
        gtk_text_iter_forward_char(&at);
        c = gtk_text_iter_get_char(&at);
        if (c == '+' || c == '-') {
            end = at;
            gtk_text_iter_forward_char(&end);
            gtk_text_buffer_delete(display->buffer, &at, &end);
        } else if (strlen(calc_display_input(display)) == CALC_INPUT_LIMIT) {
            gtk_widget_error_bell(display->view);
            return true;
        }
        if (c != '-')
            gtk_text_buffer_insert(display->buffer, &at, "-", 1);
        gtk_widget_grab_focus(display->view);
        return true;
    }
    return false;
}

/* Store the entry convention without evaluating or modifying display text. */
void calc_display_set_infix(calc_display_t *display, bool infix)
{
    if (!display) return;
    bool was_visible = gtk_widget_get_visible(display->stack_rows);
    display->infix = infix;
    bool visible = calc_display_showing_stack(display);
    calc_display_layout(display);
    if (visible && !was_visible) calc_display_queue_scroll(display);
}

/* Distinguish rendered answers from a pending editable input. */
bool calc_display_showing_result(const calc_display_t *display)
{
    return display && display->mode == CALC_DISPLAY_RESULT;
}

/* The stack pane never changes the main display's presentation. */
calc_presentation_t calc_display_presentation(const calc_display_t *display)
{
    return !display || display->mode == CALC_DISPLAY_ERROR ? CALC_DECIMAL : display->presentation;
}

/* Distinguish entry from answer without treating stack text as a new mathematical input. */
bool calc_display_editing(const calc_display_t *display)
{
    return display && display->mode == CALC_DISPLAY_INPUT;
}

/* Inspect the main display's DMS presentation independently of stack visibility. */
bool calc_display_showing_dms(const calc_display_t *display)
{
    return display && calc_display_presentation(display) == CALC_DMS;
}

/* Format the native answer once for both standalone and stack layouts, retaining canonical copy text separately. */
bool calc_display_show_value(calc_display_t *display, const calc_t *calculator, const char *canonical,
                              calc_presentation_t presentation)
{
    if (!display || !calculator || (unsigned)presentation >= CALC_PRESENTATION_COUNT) return false;
    number_t answer = calc_result(calculator);
    bool finite = num_is_finite(answer);
    unsigned imaginary_line = 0;
    string_t *text = !finite ? string_new_with("0") :
        presentation == CALC_PERCENT || presentation == CALC_DMS ?
            (canonical ? string_new_with(canonical) : NULL) :
            calc_value_grid_text(answer, calc_precision(calculator), presentation == CALC_FRACTION, &imaginary_line);
    num_destroy(&answer);
    if (!text || (imaginary_line && string_append_cstr(text, "i") < 0)) {
        string_free(text);
        return false;
    }
    calc_display_show_presentation(display, canonical, presentation);
    display->grid_answer = text;
    display->answer_imaginary_line = imaginary_line;
    display->grid_rendered = false;
    calc_display_layout(display);
    return true;
}

/* Replace the committed register grid without changing the separate pending entry or numerical controller. */
bool calc_display_show_stack(calc_display_t *display, const calc_t *calculator)
{
    if (!display || !calculator) return false;
    GtkWidget *rows = calc_stack_grid_new(calculator);
    if (!rows) return false;
    calc_display_stack_selection(rows, display->phone);
    if (!display->grid_answer && display->mode == CALC_DISPLAY_RESULT &&
        !calc_display_show_value(display, calculator,
                                 display->has_answer && display->canonical ? string_c_str(display->canonical) : NULL,
                                 display->presentation)) {
        g_object_ref_sink(rows);
        g_object_unref(rows);
        return false;
    }
    bool was_visible = gtk_widget_get_visible(display->stack_rows);
    GtkAdjustment *previous_horizontal = calc_stack_grid_horizontal(display->stack_rows);
    int width = previous_horizontal ? (int)gtk_adjustment_get_page_size(previous_horizontal) : 0;
    gtk_widget_set_visible(rows, was_visible);
    GtkGrid *old_headers = calc_stack_grid_column(display->stack_rows, CALC_STACK_HEADERS);
    GtkGrid *old_units = calc_stack_grid_column(display->stack_rows, CALC_STACK_UNITS);
    if (old_headers) gtk_size_group_remove_widget(display->header_width, GTK_WIDGET(old_headers));
    if (old_units) gtk_size_group_remove_widget(display->unit_width, GTK_WIDGET(old_units));
    gtk_size_group_add_widget(display->header_width, GTK_WIDGET(calc_stack_grid_column(rows, CALC_STACK_HEADERS)));
    gtk_size_group_add_widget(display->unit_width, GTK_WIDGET(calc_stack_grid_column(rows, CALC_STACK_UNITS)));
    GtkRoot *root = gtk_widget_get_root(display->stack_rows);
    GtkWidget *focus = root ? gtk_root_get_focus(root) : NULL;
    if (focus && gtk_widget_is_ancestor(focus, display->stack_rows))
        gtk_widget_grab_focus(display->view);
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(display->stack_scroll), NULL);
    display->stack_rows = rows;
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(display->stack_scroll), rows);
    calc_stack_grid_reflow(rows, width);
    display->stack_depth = calc_depth(calculator);
    display->stack_enabled = true;
    calc_display_set_infix(display, display->infix);
    if (calc_display_showing_stack(display)) calc_display_queue_scroll(display);
    return true;
}

static void calc_display_restore(calc_display_t *display)
{
    display->mode = display->saved_mode;
    display->presentation = display->saved_presentation;
    calc_display_replace(display, display->saved ? string_c_str(display->saved) : "");
    calc_display_annotate(display, display->saved_annotations);
    string_free(display->saved_annotations);
    display->saved_annotations = NULL;
    if (display->mode == CALC_DISPLAY_INPUT)
        calc_display_select(display, display->saved_cursor, display->saved_anchor);
    string_free(display->saved);
    display->saved = NULL;
}

/* Disable the stack pane without altering the independent editable display. */
void calc_display_hide_stack(calc_display_t *display)
{
    if (display) {
        display->stack_enabled = false;
        calc_display_set_infix(display, display->infix);
    }
}

/* Reuse the single temporary-view snapshot so diagnostics never become arithmetic input. */
void calc_display_show_error(calc_display_t *display, const char *message)
{
    if (!display || !message || !*message)
        return;
    if (display->mode != CALC_DISPLAY_ERROR) {
        display->saved = string_new_with(calc_display_text(display));
        string_free(display->saved_annotations);
        display->saved_annotations = calc_display_annotations(display);
        display->saved_mode = display->mode;
        display->saved_presentation = display->presentation;
        calc_display_selection(display, &display->saved_cursor, &display->saved_anchor);
    }
    display->mode = CALC_DISPLAY_ERROR;
    calc_display_replace(display, message);
}

/* Dismiss a diagnostic without changing the retained entry, numerical answer or presentation. */
bool calc_display_dismiss_error(calc_display_t *display)
{
    if (!display || display->mode != CALC_DISPLAY_ERROR)
        return false;
    calc_display_restore(display);
    return true;
}

/* Distinguish a visible diagnostic from editable mathematical input. */
bool calc_display_showing_error(const calc_display_t *display)
{
    return display && display->mode == CALC_DISPLAY_ERROR;
}

/* Report actual visibility; an enabled stack is temporarily hidden in Infix mode. */
bool calc_display_showing_stack(const calc_display_t *display)
{
    return display && display->stack_enabled && !display->infix;
}
