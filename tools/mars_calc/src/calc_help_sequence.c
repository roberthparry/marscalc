/**
 * @file calc_help_sequence.c
 * @brief Native, theme-aware entry walkthroughs with a mode-appropriate display after every key press.
 *
 * Each lesson provides a selectable Infix equivalent and an interactive viewer covering every key press.
 * RPN shows committed values from deepest to X and separate pending digits. Infix shows one expression display
 * during keyboard or keypad entry, then the evaluated answer. Data is shared with headless guide checks. Viewing or advancing
 * a lesson performs no mathematical evaluation and leaves the user's live calculation untouched.
 */
#include <gtk/gtk.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_tutorial_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_topics_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_formula_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_sequence_internal.h"

typedef struct {
    const calc_tutorial_t *lesson;
    calc_infix_trace_t *traces[2];
    GtkWidget **sources[2];
    size_t counts[2];
    size_t count;
    size_t position;
    GtkWidget *states, **panes, *counter, *previous, *next;
} calc_sequence_view_t;

typedef struct {
    const calc_tutorial_t *lesson;
    const calc_practice_t *practice;
    size_t practice_index;
    bool degrees;
    GtkWidget *body, *formula;
} calc_sequence_section_t;

typedef struct {
    size_t count;
    calc_sequence_section_t *items;
} calc_sequence_sections_t;

typedef struct {
    GtkWidget *pinned;
    const void *current;
    GWeakRef lessons;
    guint source;
} calc_sequence_pin_t;

static const char walkthrough_intro[] =
    "Try the interactive examples below. Click the highlighted Next key button to reveal each calculator key "
    "and its resulting stack. Click Previous key to go back.\n\n"
    "Help stays open while you use the calculator. Place the two windows side by side and click the calculator "
    "before typing. The Previous key and Next key buttons explore this guide; press the illustrated keys "
    "on your calculator to practise. Switch on Stack to keep your operands visible above the entry display. "
    "The Stack key changes colour while enabled; the calculator remembers this choice.\n\n"
    "The stack is shown after each key press, with X at the bottom, just like the calculator. Pending digits "
    "are separate from committed values. Exploring the example leaves your own calculation unchanged.\n\n"
    "The snapshots show mathematical values; π, e and their expressions retain symbolic names for readability. "
    "Your calculator displays their numerical values at the precision you selected.";

static const char walkthrough_hint[] =
    "Click Next key to reveal the next step. The illustrated key below shows what to press when following "
    "along on your calculator.";

static const char infix_intro[] =
    "Try these interactive key sequences in Infix. Click Next key to see each press and the single display "
    "after it; Previous key goes back.\n\n"
    "Choose Keyboard or Keypad using the switch at the top centre of each interactive card. Keyboard shows "
    "physical keys to type; Keypad shows buttons to click on your calculator. They have different sequences. "
    "Changing the switch restarts that example.\n\n"
    "Keypad functions insert their names and opening parentheses in one click. Constant buttons insert their "
    "symbols into the expression; = evaluates them and displays the numerical result at the selected precision.\n\n"
    "Keep Help beside your calculator and click the calculator before typing. The guide's navigation leaves "
    "your own calculation unchanged. The longer example follows your current DEG or RAD setting.";

static const char infix_first_title[] = "Enter an expression in mathematical order";
static const char *const infix_setup[] = {
    "Keep RAD selected, with Inv and Hyp off. Choose Keyboard or Keypad in the interactive card and follow that sequence.",
    "Keep DEG selected, with Inv and Hyp off. Choose Keyboard or Keypad in the interactive card and follow that sequence."
};
static const char *const infix_working[] = {
    "Multiplication precedes addition: 3×4=12, then 2+12=14.",
    "Parentheses group the numerator and denominator. On the keyboard, type functions and their parentheses. "
    "On the keypad, function buttons insert the name and opening parenthesis in one click. "
    "Use ^2 on the keyboard or x² on the keypad: the button simply inserts ^2. Use parentheses to group "
    "a base; neither powers nor functions wrap earlier input automatically. After =, operators continue "
    "from ans; a function button starts a new call for following input. "
    "The expression remains in the display until = evaluates it to 1.25+3.75i."
};

static const char walkthrough_complete[] =
    "Example complete. Click Previous key to review the calculation.";

static GtkWidget *calc_sequence_label(const char *text, const char *style)
{
    GtkWidget *label = gtk_label_new(text);
    gtk_label_set_wrap(GTK_LABEL(label), true);
    gtk_label_set_wrap_mode(GTK_LABEL(label), PANGO_WRAP_WORD_CHAR);
    gtk_label_set_selectable(GTK_LABEL(label), true);
    gtk_label_set_xalign(GTK_LABEL(label), 0);
    if (style) gtk_widget_add_css_class(label, style);
    return label;
}

static char *calc_sequence_stack_text(const calc_tutorial_step_t *step)
{
    if (!step->depth) return g_strdup("Stack is empty");
    static const char *const registers[] = {"X", "Y", "Z", "T"};
    GString *text = g_string_new(NULL);
    for (unsigned i = 0; i < step->depth; ++i)
        g_string_append_printf(text, "%s%s: %s", i ? "\n" : "", registers[step->depth - i - 1], step->values[i]);
    return g_string_free(text, false);
}

static GtkWidget *calc_sequence_snapshot(const calc_tutorial_step_t *step)
{
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
    gtk_widget_add_css_class(box, "help-stack");
    char *entry = g_strdup_printf("Pending entry: %s", *step->entry ? step->entry : "none");
    GtkWidget *entry_label = calc_sequence_label(entry, "caption");
    gtk_widget_set_name(entry_label, "marscalc-rpn-entry");
    gtk_box_append(GTK_BOX(box), entry_label);
    g_free(entry);
    char *text = calc_sequence_stack_text(step);
    GtkWidget *stack_label = calc_sequence_label(text, "help-stack-values");
    gtk_widget_set_name(stack_label, "marscalc-rpn-stack");
    gtk_box_append(GTK_BOX(box), stack_label);
    g_free(text);
    return box;
}

static void calc_sequence_update(calc_sequence_view_t *view)
{
    char *counter = g_strdup_printf("%zu / %zu", view->position + 1, view->count);
    gtk_label_set_text(GTK_LABEL(view->counter), counter);
    g_free(counter);
    char *description = g_strdup_printf("Step %zu of %zu", view->position + 1, view->count);
    gtk_accessible_update_property(GTK_ACCESSIBLE(view->counter), GTK_ACCESSIBLE_PROPERTY_LABEL, description, -1);
    g_free(description);
    gtk_stack_set_visible_child(GTK_STACK(view->states), view->panes[view->position]);
    gtk_widget_set_sensitive(view->previous, view->position > 0);
    gtk_widget_set_sensitive(view->next, view->position + 1 < view->count);
}

static void calc_sequence_previous(GtkButton *button, gpointer data)
{
    (void)button;
    calc_sequence_view_t *view = g_object_get_data(G_OBJECT(data), "calc-sequence-view");
    if (view->position) --view->position;
    calc_sequence_update(view);
}

static void calc_sequence_next(GtkButton *button, gpointer data)
{
    (void)button;
    calc_sequence_view_t *view = g_object_get_data(G_OBJECT(data), "calc-sequence-view");
    if (view->position + 1 < view->count) ++view->position;
    calc_sequence_update(view);
}

static void calc_sequence_view_free(gpointer data)
{
    calc_sequence_view_t *view = data;
    for (unsigned i = 0; i < 2; ++i) {
        calc_infix_trace_free(view->traces[i]);
        g_free(view->sources[i]);
    }
    g_free(view);
}

static GtkWidget *calc_sequence_step_new(const calc_tutorial_step_t *step, bool last, GtkSizeGroup *key_heights)
{
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
    gtk_widget_set_valign(box, GTK_ALIGN_START);
    gtk_box_append(GTK_BOX(box), calc_sequence_label(last ? walkthrough_complete : walkthrough_hint, NULL));
    GtkWidget *heading = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 10);
    gtk_box_append(GTK_BOX(heading), calc_sequence_label("After pressing", "caption"));
    GtkWidget *key = calc_help_key_new(step->key, step->style);
    gtk_size_group_add_widget(key_heights, key);
    gtk_widget_set_name(key, "marscalc-rpn-key");
    gtk_box_append(GTK_BOX(heading), key);
    gtk_box_append(GTK_BOX(box), heading);
    gtk_box_append(GTK_BOX(box), calc_sequence_snapshot(step));
    gtk_box_append(GTK_BOX(box), calc_sequence_label(step->note, NULL));
    return box;
}

static GtkWidget *calc_sequence_infix_step_new(const calc_infix_step_t *step, bool last, GtkSizeGroup *key_heights)
{
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
    gtk_widget_set_valign(box, GTK_ALIGN_START);
    gtk_box_append(GTK_BOX(box), calc_sequence_label(last ? walkthrough_complete : walkthrough_hint, NULL));
    GtkWidget *heading = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 10);
    bool keypad = step->style != NULL;
    bool typing = step->action == CALC_INFIX_TYPE;
    gtk_box_append(GTK_BOX(heading), calc_sequence_label(keypad ? "After clicking" :
                                                       typing ? "After typing" : "After pressing", "caption"));
    GtkWidget *key = keypad ? calc_help_key_new(step->key, step->style) : gtk_label_new(step->key);
    if (!keypad) gtk_widget_add_css_class(key, "keyboard-key");
    gtk_size_group_add_widget(key_heights, key);
    gtk_widget_set_name(key, "marscalc-infix-key");
    gtk_box_append(GTK_BOX(heading), key);
    gtk_box_append(GTK_BOX(box), heading);
    GtkWidget *display = calc_sequence_label(step->display, "help-display-values");
    gtk_label_set_wrap_mode(GTK_LABEL(display), PANGO_WRAP_WORD_CHAR);
    gtk_label_set_max_width_chars(GTK_LABEL(display), 72);
    gtk_widget_set_name(display, "marscalc-infix-display");
    GtkWidget *frame = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_widget_add_css_class(frame, "help-display");
    gtk_box_append(GTK_BOX(frame), display);
    gtk_box_append(GTK_BOX(box), frame);
    gtk_box_append(GTK_BOX(box), calc_sequence_label(step->note, NULL));
    return box;
}

static void calc_sequence_source_changed(GObject *object, GParamSpec *spec, gpointer data)
{
    (void)spec;
    GtkWidget *box = data;
    calc_sequence_view_t *view = g_object_get_data(G_OBJECT(box), "calc-sequence-view");
    unsigned source = gtk_switch_get_active(GTK_SWITCH(object));
    view->count = view->counts[source];
    view->panes = view->sources[source];
    view->position = 0;
    g_object_set_data(G_OBJECT(box), "calc-infix-trace", view->traces[source]);
    calc_sequence_update(view);
}

static GtkWidget *calc_sequence_view_new(const calc_tutorial_t *lesson, size_t index, bool rpn, bool degrees)
{
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
    gtk_widget_add_css_class(box, "help-lesson");
    gtk_widget_add_css_class(box, "help-sequence-view");
    calc_sequence_view_t *view = g_new0(calc_sequence_view_t, 1);
    view->lesson = lesson;
    if (!rpn) {
        view->traces[0] = calc_infix_trace_new(lesson->infix, lesson->answer);
        view->traces[1] = calc_infix_keypad_trace_new(index, degrees);
    }
    view->counts[0] = rpn ? lesson->count : calc_infix_trace_count(view->traces[0]);
    view->counts[1] = rpn ? 0 : calc_infix_trace_count(view->traces[1]);
    if (!view->counts[0] || (!rpn && !view->counts[1])) {
        calc_sequence_view_free(view);
        gtk_box_append(GTK_BOX(box), calc_sequence_label("The key sequence could not be loaded.", NULL));
        return box;
    }
    view->count = view->counts[rpn ? 0 : 1];
    g_object_set_data(G_OBJECT(box), "calc-infix-trace", view->traces[rpn ? 0 : 1]);
    g_object_set_data_full(G_OBJECT(box), "calc-sequence-view", view, calc_sequence_view_free);
    GtkWidget *header = gtk_center_box_new();
    gtk_center_box_set_start_widget(GTK_CENTER_BOX(header), calc_sequence_label("Interactive example", "settings-heading"));
    if (!rpn) {
        GtkWidget *choice = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
        gtk_widget_add_css_class(choice, "help-input-source");
        GtkWidget *selector = gtk_switch_new();
        gtk_widget_set_name(selector, "marscalc-sequence-input-source");
        gtk_switch_set_active(GTK_SWITCH(selector), true);
        gtk_widget_set_valign(selector, GTK_ALIGN_CENTER);
        calc_header_tooltip(selector, "Off: physical keyboard; on: calculator keypad. Restarts this example.");
        gtk_accessible_update_property(GTK_ACCESSIBLE(selector), GTK_ACCESSIBLE_PROPERTY_LABEL,
                                       "Use calculator keypad instead of physical keyboard", -1);
        gtk_box_append(GTK_BOX(choice), gtk_label_new("Keyboard"));
        gtk_box_append(GTK_BOX(choice), selector);
        gtk_box_append(GTK_BOX(choice), gtk_label_new("Keypad"));
        gtk_center_box_set_center_widget(GTK_CENTER_BOX(header), choice);
        g_signal_connect_object(selector, "notify::active", G_CALLBACK(calc_sequence_source_changed), box, 0);
    }
    gtk_box_append(GTK_BOX(box), header);
    view->counter = calc_sequence_label(NULL, "caption");
    gtk_label_set_wrap(GTK_LABEL(view->counter), false);
    gtk_label_set_xalign(GTK_LABEL(view->counter), 0.5);
    gtk_widget_set_hexpand(view->counter, true);
    char width[64];
    size_t maximum = MAX(view->counts[0], view->counts[1]);
    int characters = g_snprintf(width, sizeof width, "%zu / %zu", maximum, maximum);
    gtk_label_set_width_chars(GTK_LABEL(view->counter), characters);
    GtkWidget *navigation = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    view->previous = gtk_button_new_with_label("Previous key");
    view->next = gtk_button_new_with_label("Next key");
    gtk_widget_add_css_class(view->previous, "help-step-button");
    gtk_widget_add_css_class(view->next, "help-step-button");
    gtk_widget_add_css_class(view->next, "help-step-next");
    GtkSizeGroup *button_widths = gtk_size_group_new(GTK_SIZE_GROUP_HORIZONTAL);
    gtk_size_group_add_widget(button_widths, view->previous);
    gtk_size_group_add_widget(button_widths, view->next);
    g_object_unref(button_widths);
    gtk_widget_set_cursor_from_name(view->previous, "pointer");
    gtk_widget_set_cursor_from_name(view->next, "pointer");
    calc_header_tooltip(view->previous, "Go back one illustrated key press");
    calc_header_tooltip(view->next, "Advance the illustrated calculation by one key press");
    gtk_widget_set_name(view->previous, "marscalc-sequence-previous");
    gtk_widget_set_name(view->next, "marscalc-sequence-next");
    g_signal_connect_object(view->previous, "clicked", G_CALLBACK(calc_sequence_previous), box, 0);
    g_signal_connect_object(view->next, "clicked", G_CALLBACK(calc_sequence_next), box, 0);
    gtk_box_append(GTK_BOX(navigation), view->previous);
    gtk_box_append(GTK_BOX(navigation), view->counter);
    gtk_box_append(GTK_BOX(navigation), view->next);
    gtk_box_append(GTK_BOX(box), navigation);
    view->states = gtk_stack_new();
    gtk_widget_set_name(view->states, "marscalc-sequence-states");
    gtk_stack_set_hhomogeneous(GTK_STACK(view->states), true);
    gtk_stack_set_vhomogeneous(GTK_STACK(view->states), true);
    gtk_stack_set_transition_type(GTK_STACK(view->states), GTK_STACK_TRANSITION_TYPE_NONE);
    /* Reserve the tallest step at the current width, so navigation and page scrolling stay still. */
    GtkSizeGroup *key_heights = gtk_size_group_new(GTK_SIZE_GROUP_VERTICAL);
    for (unsigned source = 0; source < (rpn ? 1u : 2u); ++source) {
        view->sources[source] = g_new0(GtkWidget *, view->counts[source]);
        for (size_t i = 0; i < view->counts[source]; ++i) {
            bool last = i + 1 == view->counts[source];
            GtkWidget *pane = rpn ? calc_sequence_step_new(calc_tutorial_step_at(lesson, i), last, key_heights) :
                                   calc_sequence_infix_step_new(calc_infix_trace_step(view->traces[source], i), last, key_heights);
            view->sources[source][i] = pane;
            gtk_stack_add_child(GTK_STACK(view->states), pane);
        }
    }
    view->panes = view->sources[rpn ? 0 : 1];
    g_object_unref(key_heights);
    gtk_box_append(GTK_BOX(box), view->states);
    calc_sequence_update(view);
    return box;
}

static GtkWidget *calc_sequence_algebra(const calc_tutorial_t *lesson)
{
    return calc_help_algebra_new(lesson->algebra, lesson->numerator, lesson->denominator, lesson->suffix);
}

static void calc_sequence_sections_free(gpointer data)
{
    calc_sequence_sections_t *sections = data;
    g_free(sections->items);
    g_free(sections);
}

static void calc_sequence_pin_free(gpointer data)
{
    calc_sequence_pin_t *pin = data;
    if (pin->source) g_source_remove(pin->source);
    g_weak_ref_clear(&pin->lessons);
    g_free(pin);
}

static calc_sequence_section_t *calc_sequence_section_at(calc_sequence_sections_t *sections, GtkWidget *content,
                                                        double top, double *bottom)
{
    size_t low = 0, high = sections->count;
    /* Registered formulas follow document order; locate the last one above the viewport without a widget scan. */
    while (low < high) {
        size_t middle = low + (high - low) / 2;
        graphene_rect_t bounds;
        if (!gtk_widget_compute_bounds(sections->items[middle].formula, content, &bounds)) return NULL;
        if (bounds.origin.y < top) low = middle + 1;
        else high = middle;
    }
    if (!low) return NULL;
    calc_sequence_section_t *section = &sections->items[low - 1];
    graphene_rect_t bounds;
    if (!gtk_widget_compute_bounds(section->body, content, &bounds)) return NULL;
    *bottom = bounds.origin.y + bounds.size.height;
    return *bottom > top ? section : NULL;
}

static gboolean calc_sequence_pin_update(gpointer data)
{
    GtkWidget *wrapper = data;
    calc_sequence_pin_t *pin = g_object_get_data(G_OBJECT(wrapper), "calc-sequence-pin");
    pin->source = 0;
    GtkWidget *scroll = gtk_overlay_get_child(GTK_OVERLAY(wrapper));
    if (!scroll || !gtk_widget_get_mapped(wrapper)) return G_SOURCE_REMOVE;
    GtkWidget *viewport = gtk_scrolled_window_get_child(GTK_SCROLLED_WINDOW(scroll));
    GtkWidget *content = GTK_IS_VIEWPORT(viewport) ? gtk_viewport_get_child(GTK_VIEWPORT(viewport)) : viewport;
    GObject *lessons = g_weak_ref_get(&pin->lessons);
    calc_sequence_sections_t *sections = lessons ? g_object_get_data(lessons, "calc-sequence-sections") : NULL;
    calc_sequence_section_t *active = NULL;
    double bottom = 0;
    double top = gtk_adjustment_get_value(gtk_scrolled_window_get_vadjustment(GTK_SCROLLED_WINDOW(scroll)));
    if (content && sections && gtk_widget_get_parent(GTK_WIDGET(lessons)))
        active = calc_sequence_section_at(sections, content, top, &bottom);
    if (!active) {
        g_clear_object(&lessons);
        gtk_widget_set_visible(pin->pinned, false);
        return G_SOURCE_REMOVE;
    }
    const void *identity = active->lesson ? (const void *)active->lesson : (const void *)active->practice;
    if (identity != pin->current) {
        GtkWidget *old = gtk_widget_get_first_child(pin->pinned);
        if (old) gtk_box_remove(GTK_BOX(pin->pinned), old);
        GtkWidget *formula = active->lesson ? calc_sequence_algebra(active->lesson) :
            calc_help_practice_algebra_new(active->practice_index, active->degrees);
        gtk_box_append(GTK_BOX(pin->pinned), formula);
        calc_header_tooltip(pin->pinned, active->lesson ? active->lesson->algebra : active->practice->algebra);
        pin->current = identity;
        gtk_widget_set_size_request(pin->pinned, -1, -1);
    }
    g_clear_object(&lessons);
    gtk_widget_set_visible(pin->pinned, true);
    int height = 0;
    /* An unmeasured overlay receives its minimum height. The horizontal scroller only propagates its natural
     * height, so reserve that complete height explicitly, including the fraction's denominator and padding. */
    gtk_widget_measure(pin->pinned, GTK_ORIENTATION_VERTICAL, gtk_widget_get_width(scroll), NULL, &height, NULL, NULL);
    gtk_widget_set_size_request(pin->pinned, -1, height);
    /* Release the pin before it would cover the next section's heading. */
    gtk_widget_set_visible(pin->pinned, bottom - top > height);
    return G_SOURCE_REMOVE;
}

static void calc_sequence_pin_queue(GtkWidget *wrapper)
{
    calc_sequence_pin_t *pin = g_object_get_data(G_OBJECT(wrapper), "calc-sequence-pin");
    if (!pin->source && gtk_widget_get_mapped(wrapper)) pin->source = g_idle_add(calc_sequence_pin_update, wrapper);
}

static void calc_sequence_pin_changed(GtkAdjustment *adjustment, gpointer data)
{
    (void)adjustment;
    calc_sequence_pin_queue(GTK_WIDGET(data));
}

static void calc_sequence_pin_mapped(GtkWidget *wrapper, gpointer data)
{
    (void)data;
    calc_sequence_pin_queue(wrapper);
}

/* Keep the current formula visible without changing document height or scroll position. */
GtkWidget *calc_help_sequence_pin_wrap(GtkScrolledWindow *scroll)
{
    GtkWidget *wrapper = gtk_overlay_new();
    gtk_widget_set_name(wrapper, "marscalc-entry-page");
    gtk_overlay_set_child(GTK_OVERLAY(wrapper), GTK_WIDGET(scroll));
    calc_sequence_pin_t *pin = g_new0(calc_sequence_pin_t, 1);
    g_weak_ref_init(&pin->lessons, NULL);
    g_object_set_data_full(G_OBJECT(wrapper), "calc-sequence-pin", pin, calc_sequence_pin_free);
    pin->pinned = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_widget_set_name(pin->pinned, "marscalc-entry-pinned-formula");
    gtk_widget_add_css_class(pin->pinned, "help-pinned-formula");
    gtk_widget_set_valign(pin->pinned, GTK_ALIGN_START);
    gtk_widget_set_halign(pin->pinned, GTK_ALIGN_FILL);
    gtk_widget_set_margin_end(pin->pinned, 12);
    gtk_widget_set_visible(pin->pinned, false);
    gtk_overlay_add_overlay(GTK_OVERLAY(wrapper), pin->pinned);
    gtk_overlay_set_measure_overlay(GTK_OVERLAY(wrapper), pin->pinned, false);
    GtkAdjustment *adjustment = gtk_scrolled_window_get_vadjustment(scroll);
    g_signal_connect_object(adjustment, "value-changed", G_CALLBACK(calc_sequence_pin_changed), wrapper, 0);
    g_signal_connect_object(adjustment, "changed", G_CALLBACK(calc_sequence_pin_changed), wrapper, 0);
    g_signal_connect(wrapper, "map", G_CALLBACK(calc_sequence_pin_mapped), NULL);
    return wrapper;
}

/* Retain only a weak reference to the newly built, angle-appropriate lesson widgets. */
void calc_help_sequence_pin_bind(GtkWidget *wrapper, GtkWidget *lessons)
{
    calc_sequence_pin_t *pin = wrapper ? g_object_get_data(G_OBJECT(wrapper), "calc-sequence-pin") : NULL;
    if (!pin) return;
    g_weak_ref_set(&pin->lessons, lessons);
    pin->current = NULL;
    gtk_widget_set_visible(pin->pinned, false);
    gtk_widget_set_size_request(pin->pinned, -1, -1);
    GtkWidget *old = gtk_widget_get_first_child(pin->pinned);
    if (old) gtk_box_remove(GTK_BOX(pin->pinned), old);
    calc_sequence_pin_queue(wrapper);
}

static void calc_sequence_answer_toggled(GtkToggleButton *button, gpointer data)
{
    bool show = gtk_toggle_button_get_active(button);
    gtk_button_set_label(GTK_BUTTON(button), show ? "Hide answer" : "Show answer");
    gtk_revealer_set_reveal_child(GTK_REVEALER(data), show);
}

static GtkWidget *calc_sequence_practice_keys_new(size_t index, bool rpn, bool degrees)
{
    const calc_practice_t *practice = calc_practice_at(index, degrees);
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 14);
    gtk_widget_set_name(box, "marscalc-practice-keypad");
    size_t count = calc_practice_group_count(index, rpn);
    if (count > 1)
        gtk_box_append(GTK_BOX(box), calc_sequence_label(
            "Follow the numbered groups in order. Continue from the preceding group; only the first group clears "
            "the calculator. Press only the keys shown, with no extra Enter between groups.", "caption"));
    for (size_t i = 0; i < count; ++i) {
        calc_practice_group_t group;
        if (!calc_practice_group_at(index, rpn, degrees, i, &group)) break;
        GtkWidget *stage = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
        gtk_widget_set_name(stage, "marscalc-practice-key-group");
        if (group.title) {
            char *heading = g_strdup_printf("%zu. %s", i + 1, group.title);
            gtk_box_append(GTK_BOX(stage), calc_sequence_label(heading, "settings-heading"));
            g_free(heading);
        }
        GtkWidget *keys = gtk_flow_box_new();
        gtk_widget_add_css_class(keys, "help-controls");
        gtk_flow_box_set_selection_mode(GTK_FLOW_BOX(keys), GTK_SELECTION_NONE);
        gtk_flow_box_set_homogeneous(GTK_FLOW_BOX(keys), false);
        gtk_flow_box_set_max_children_per_line(GTK_FLOW_BOX(keys), 32);
        gtk_flow_box_set_column_spacing(GTK_FLOW_BOX(keys), 4);
        gtk_flow_box_set_row_spacing(GTK_FLOW_BOX(keys), 4);
        for (size_t j = group.first; j < group.first + group.count; ++j) {
            const calc_practice_key_t *key = rpn ? calc_practice_key_at(practice, j) :
                                                 calc_practice_infix_key_at(index, degrees, j);
            gtk_flow_box_append(GTK_FLOW_BOX(keys), calc_help_key_new(key->caption, key->style));
        }
        gtk_box_append(GTK_BOX(stage), keys);
        gtk_box_append(GTK_BOX(box), stage);
    }
    return box;
}

static GtkWidget *calc_sequence_practice_new(bool rpn, bool degrees, calc_sequence_sections_t *sections)
{
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 16);
    gtk_widget_set_name(box, "marscalc-sequence-practice");
    gtk_box_append(GTK_BOX(box), gtk_separator_new(GTK_ORIENTATION_HORIZONTAL));
    gtk_box_append(GTK_BOX(box), calc_sequence_label("Practise on your calculator", "help-title"));
    gtk_box_append(GTK_BOX(box), calc_sequence_label(rpn ?
        "Keep Help beside the calculator and try these in RPN, with Inv and Hyp off. Each suggested sequence "
        "starts with AC, which clears the stack and memory. Solve the question first, then click Show answer "
        "to reveal the result, working and one possible key sequence. The illustrated keys do not operate "
        "your calculator. You can also try the same algebra in Infix.\n\n"
        "Work through the questions in order: arithmetic and functions first, then stack reuse and complex values, "
        "followed by combined calculations. The final challenge is a nested complex fraction requiring several "
        "intermediate results. The angle questions follow your current DEG or RAD setting." :
        "Keep Help beside the calculator and try these in Infix, with Inv and Hyp off. Start each question with "
        "AC. Solve it first, then click Show answer to reveal the result, mathematical working and every "
        "calculator button to press, ending with =. Each illustrated function button includes its opening "
        "parenthesis; click the closing ) where shown. The illustrated keys do not operate your calculator. "
        "You can also type the equivalent Infix input and press keyboard Enter.\n\n"
        "The same twelve questions progress from arithmetic and functions through grouped and complex "
        "expressions to a final nested complex fraction. Preserve the parentheses and follow the current DEG "
        "or RAD angle convention.", NULL));
    for (size_t i = 0; i < calc_practice_count(); ++i) {
        const calc_practice_t *practice = calc_practice_at(i, degrees);
        GtkWidget *question = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
        gtk_widget_add_css_class(question, "help-lesson");
        g_object_set_data(G_OBJECT(question), "calc-sequence-practice", (gpointer)practice);
        gtk_box_append(GTK_BOX(question), calc_sequence_label(practice->title, "settings-heading"));
        GtkWidget *formula = calc_help_practice_algebra_new(i, degrees);
        if (formula)
            sections->items[sections->count++] = (calc_sequence_section_t){
                .practice = practice, .practice_index = i, .degrees = degrees, .body = question, .formula = formula
            };
        if (!formula) formula = calc_sequence_label(practice->algebra, "help-signature");
        gtk_widget_set_name(formula, "marscalc-practice-formula");
        gtk_box_append(GTK_BOX(question), formula);
        GtkWidget *button = gtk_toggle_button_new_with_label("Show answer");
        gtk_widget_set_name(button, "marscalc-rpn-show-answer");
        gtk_widget_set_halign(button, GTK_ALIGN_START);
        gtk_box_append(GTK_BOX(question), button);
        GtkWidget *reveal = gtk_revealer_new();
        gtk_widget_set_name(reveal, "marscalc-rpn-answer");
        gtk_revealer_set_transition_type(GTK_REVEALER(reveal), GTK_REVEALER_TRANSITION_TYPE_NONE);
        GtkWidget *answer = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
        char *text = g_strdup_printf("Answer: %s", practice->answer);
        gtk_box_append(GTK_BOX(answer), calc_sequence_label(text, "help-signature"));
        g_free(text);
        gtk_box_append(GTK_BOX(answer), calc_sequence_label(rpn ? practice->working : practice->infix_working, NULL));
        gtk_box_append(GTK_BOX(answer), calc_sequence_label("Keypad sequence — click these buttons in order", "caption"));
        gtk_box_append(GTK_BOX(answer), calc_sequence_practice_keys_new(i, rpn, degrees));
        gtk_box_append(GTK_BOX(answer), calc_sequence_label("Equivalent keyboard input", "caption"));
        gtk_box_append(GTK_BOX(answer), calc_sequence_label(practice->infix, "help-signature"));
        gtk_revealer_set_child(GTK_REVEALER(reveal), answer);
        gtk_box_append(GTK_BOX(question), reveal);
        g_signal_connect_object(button, "toggled", G_CALLBACK(calc_sequence_answer_toggled), reveal, 0);
        gtk_box_append(GTK_BOX(box), question);
    }
    return box;
}

/* Show immutable worked examples without applying any lesson key to the live calculator. */
GtkWidget *calc_help_sequence_new(bool rpn, bool degrees)
{
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 22);
    gtk_widget_set_name(box, "marscalc-help-sequences");
    calc_sequence_sections_t *sections = g_new0(calc_sequence_sections_t, 1);
    sections->items = g_new0(calc_sequence_section_t, calc_tutorial_count() + calc_practice_count());
    g_object_set_data_full(G_OBJECT(box), "calc-sequence-sections", sections, calc_sequence_sections_free);
    gtk_box_append(GTK_BOX(box), calc_sequence_label(rpn ? walkthrough_intro : infix_intro, NULL));
    for (size_t i = 0; i < calc_tutorial_count(); ++i) {
        const calc_tutorial_t *lesson = calc_tutorial_at(i, degrees);
        GtkWidget *part = gtk_box_new(GTK_ORIENTATION_VERTICAL, 12);
        g_object_set_data(G_OBJECT(part), rpn ? "calc-rpn-tutorial" : "calc-infix-tutorial", (gpointer)lesson);
        gtk_box_append(GTK_BOX(part), gtk_separator_new(GTK_ORIENTATION_HORIZONTAL));
        const char *title = !rpn && !i ? infix_first_title : lesson->title;
        gtk_box_append(GTK_BOX(part), calc_sequence_label(title, "settings-heading"));
        GtkWidget *formula = calc_sequence_algebra(lesson);
        gtk_box_append(GTK_BOX(part), formula);
        sections->items[sections->count++] = (calc_sequence_section_t){.lesson = lesson, .body = part, .formula = formula};
        gtk_box_append(GTK_BOX(part), calc_sequence_label(rpn ? lesson->setup : infix_setup[degrees], NULL));
        gtk_box_append(GTK_BOX(part), calc_sequence_label(rpn ? "Equivalent Infix input" : "Infix input", "caption"));
        gtk_box_append(GTK_BOX(part), calc_sequence_label(lesson->infix, "help-signature"));
        gtk_box_append(GTK_BOX(part), calc_sequence_label(rpn ? lesson->explanation : infix_working[i], NULL));
        gtk_box_append(GTK_BOX(part), calc_sequence_view_new(lesson, i, rpn, degrees));
        gtk_box_append(GTK_BOX(box), part);
    }
    gtk_box_append(GTK_BOX(box), calc_sequence_practice_new(rpn, degrees, sections));
    return box;
}

/* Index the actual teaching data, including intermediate values and explanations. */
char *calc_help_sequence_search(bool rpn, bool degrees)
{
    GString *text = g_string_new(rpn ? "RPN worked examples pending entry stack X Y Z T numerator denominator" :
                                     "Infix key sequence entry single display keyboard typing equals parentheses");
    g_string_append_printf(text, "\nInteractive example\n%s\n%s\n%s", rpn ? walkthrough_intro : infix_intro, walkthrough_hint,
                           walkthrough_complete);
    for (size_t i = 0; i < calc_tutorial_count(); ++i) {
        const calc_tutorial_t *lesson = calc_tutorial_at(i, degrees);
        g_string_append_printf(text, "\n%s\n%s\n%s\n%s", rpn ? lesson->title : "Infix input", lesson->algebra,
                               lesson->infix, lesson->answer);
        if (rpn) g_string_append_printf(text, "\n%s\n%s", lesson->setup, lesson->explanation);
        else g_string_append_printf(text, "\n%s\n%s\n%s", i ? lesson->title : infix_first_title,
                                    infix_setup[degrees], infix_working[i]);
        for (size_t j = 0; rpn && j < lesson->count; ++j) {
            const calc_tutorial_step_t *step = calc_tutorial_step_at(lesson, j);
            g_string_append_printf(text, "\n%s\n%s\n%s", step->key, step->entry, step->note);
            for (unsigned k = 0; k < step->depth; ++k) g_string_append_printf(text, "\n%s", step->values[k]);
        }
        for (unsigned source = 0; !rpn && source < 2; ++source) {
            calc_infix_trace_t *trace = source ? calc_infix_keypad_trace_new(i, degrees) :
                                                calc_infix_trace_new(lesson->infix, lesson->answer);
            for (size_t j = 0; j < calc_infix_trace_count(trace); ++j) {
                const calc_infix_step_t *step = calc_infix_trace_step(trace, j);
                g_string_append_printf(text, "\n%s\n%s\n%s", step->key, step->display, step->note);
            }
            calc_infix_trace_free(trace);
        }
    }
    g_string_append(text, "\nPractise on your calculator\nExercises\nShow answer\nHide answer");
    for (size_t i = 0; i < calc_practice_count(); ++i) {
        const calc_practice_t *practice = calc_practice_at(i, degrees);
        g_string_append_printf(text, "\n%s\n%s\n%s\n%s\n%s", practice->title, practice->algebra,
                               practice->infix, practice->answer, rpn ? practice->working : practice->infix_working);
    }
    return g_string_free(text, false);
}
