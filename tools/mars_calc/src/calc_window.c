/**
 * @file calc_window.c
 * @brief Native GTK calculator window, precision controls and cancellable worker transactions.
 *
 * Buttons and keyboard entry share the C controller. A worker computes on an independent calculator clone;
 * the main thread commits it only after success, keeping cancellation and errors from damaging the live stack.
 * The display alternates ordinary entry/results and a persistent optional register grid with a pending-entry row.
 * Tables dispatch keypad actions, keyboard events and worker jobs, identifying jobs which may replay earlier work.
 * The phone landscape layout hides the title bar so the register display and keypad use the complete safe width.
 * A separate mobile answer window wraps long values and shares the calculator's precision and Copy actions.
 * GTK owns widget lifetimes; each task retains the window until completion.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "computation-t.h"
#include "file-t.h"
#include "format-t.h"
#include "mars_precision.h"
#include "calc_preferences.h"
#include "calc_session.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_fraction_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_gui_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_display_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_stack_grid_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_sound_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_entry_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_chooser_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_settings_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_help_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#ifdef MARS_CALC_PHONE_SERVER
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_remote_internal.h"
#endif
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_keypad_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_shortcuts_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_layout_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_constants_internal.h"

typedef struct {
    GtkApplication *application;
    GtkWidget *window, *body, *footer, *cancel, *enter, *copy, *stack_toggle, *backspace, *functions, *keypad;
    calc_display_t *display;
    calc_help_t *help;
    GtkWidget *mode, *skin, *precision, *precision_label, *custom, *custom_units, *custom_apply;
    GtkWidget *settings, *settings_close, *mode_indicator, *angle_indicator, *precision_less, *precision_more, *app_icon;
    GtkWidget *header;
    GtkStack *phone_screens;
    GtkWidget *answer_expand, *answer_window, *answer_text, *answer_scroll;
    GtkWidget *answer_precision, *answer_less, *answer_more, *answer_cancel;
    GtkWidget *angles, *dms, *percent, *sound_switch;
    calc_sound_t *sound;
    GtkWidget *inverse, *hyperbolic, *factorial, *fraction, *pi, *exponent, *negate, *inverse_keys[CALC_TRIG_KEYS];
    GtkWidget *mode_keys[3], *answer;
    GtkPicture *picture;
    GtkCssProvider *style, *palette;
    GdkDisplay *native_display;
    calc_skins_t *skins;
    calc_t *calculator;
    computation_t *control;
    string_t *drafts[2], *draft_annotations[2], *busy_copy;
    string_t *preferences_path;
    string_t *session_path;
    string_t *desktop_root, *desktop_template;
    calc_preferences_t preferences;
    guint preferences_source, cancel_source, precision_source, session_source;
    bool preferences_enabled, preferences_dirty, preferences_failed, session_ready;
    const char *smoke_path;
    unsigned smoke_phase, smoke_presentation_stage, smoke_display_phase, smoke_shortcut_phase;
    int smoke_display_height;
    graphene_rect_t smoke_keypad_bounds;
    gint64 smoke_capture_deadline;
    unsigned function_arguments;
    unsigned custom_bits, custom_digits, custom_unit, requested_bits;
    calc_presentation_t requested_presentation;
    bool busy, cancel_ready, closed, close_requested, updating, failed, smoke_settings, phone, phone_landscape;
} calc_window_t;

typedef enum {
    CALC_JOB_ENTER, CALC_JOB_OPERATION, CALC_JOB_CONTROL, CALC_JOB_FUNCTION,
    CALC_JOB_PRESENTATION, CALC_JOB_CONSTANT, CALC_JOB_PRECISION
} calc_job_kind_t;

typedef struct {
    calc_window_t *window;
    calc_t *work;
    string_t *input, *operation, *presentation, *annotations;
    const char *error;
    calc_job_kind_t kind;
    unsigned argument_count, precision;
    calc_presentation_t presentation_kind;
    bool ok, editing, reprecision, slider_focus;
} calc_job_t;

static void calc_start(calc_window_t *window, calc_job_kind_t kind, const char *operation);
static gboolean calc_smoke_capture(gpointer data);
static void calc_smoke_next(calc_window_t *window, bool completed);
static void calc_stack_refresh(calc_window_t *window);
static void calc_stack_changed(GtkToggleButton *button, gpointer data);
static void calc_preferences_changed(calc_window_t *window);
static bool calc_smoke_precision_wait(calc_window_t *window);
static void calc_precision_controls_sync(calc_window_t *window);
static string_t *calc_precision_entry(calc_window_t *window, unsigned bits);
static void calc_precision_pending_clear(calc_window_t *window);
static void calc_session_schedule(calc_window_t *window);
static void calc_copy(GtkButton *button, gpointer data);
static string_t *calc_copy_text(calc_window_t *window);
static string_t *calc_copy_snapshot(calc_window_t *window);
static void calc_answer_refresh(calc_window_t *window);
static gboolean calc_key_pressed(GtkEventControllerKey *controller, guint keyval, guint keycode,
                                  GdkModifierType modifiers, gpointer data);

enum { CALC_SMOKE_FONT_MAP = 6, CALC_SMOKE_LIFETIMES = 8 };
enum { CALC_CANCEL_DELAY_MS = 500 };

static void calc_cancel_delay_clear(calc_window_t *window)
{
    window->cancel_ready = false;
    guint source = window->cancel_source;
    window->cancel_source = 0;
    if (source)
        g_source_remove(source);
}

static void calc_window_show_answer(calc_window_t *window)
{
    string_t *result = calc_result_text(window->calculator);
    if (!calc_display_show_value(window->display, window->calculator, result ? string_c_str(result) : NULL, CALC_DECIMAL))
        calc_display_show_error(window->display, "Cannot display the answer");
    string_free(result);
}

static void calc_window_message(calc_window_t *window, const char *message)
{
    if (message && *message) {
        calc_display_show_error(window->display, message);
    }
    bool visible = window->busy && window->cancel_ready && !window->closed;
    gtk_widget_set_visible(window->cancel, visible);
    gtk_widget_set_visible(window->footer, visible);
    if (window->answer_expand) gtk_widget_set_visible(window->answer_expand, !visible);
    calc_answer_refresh(window);
}

static gboolean calc_cancel_delay_elapsed(gpointer data)
{
    calc_window_t *window = g_object_get_data(G_OBJECT(data), "calc-window");
    window->cancel_source = 0;
    if (window->busy && !window->closed) {
        window->cancel_ready = true;
        calc_window_message(window, NULL);
    }
    return G_SOURCE_REMOVE;
}

static void calc_cancel_delay_start(calc_window_t *window)
{
    calc_cancel_delay_clear(window);
    /* Process an already-queued worker completion before showing a button for work that has finished. */
    window->cancel_source = g_timeout_add_full(G_PRIORITY_DEFAULT_IDLE, CALC_CANCEL_DELAY_MS,
                                              calc_cancel_delay_elapsed, g_object_ref(window->window), g_object_unref);
}

static void calc_window_busy_controls(calc_window_t *window)
{
    GtkWidget *controls[] = {window->mode, window->angles, window->skin, window->precision, window->custom,
                            window->custom_units, window->custom_apply, window->mode_indicator, window->angle_indicator,
                            calc_display_editor(window->display), window->keypad};
    for (size_t i = 0; i < sizeof controls / sizeof *controls; ++i)
        gtk_widget_set_sensitive(controls[i], !window->busy);
    gtk_widget_set_sensitive(window->precision_less, !window->busy && calc_precision(window->calculator) > 53);
    gtk_widget_set_sensitive(window->precision_more, !window->busy && calc_precision(window->calculator) < 6656);
    gtk_widget_set_sensitive(window->cancel, window->busy);
    calc_answer_refresh(window);
}

static void calc_presentation_labels_changed(GtkTextBuffer *buffer, gpointer data)
{
    (void)buffer;
    calc_window_t *window = data;
    calc_answer_refresh(window);
    calc_session_schedule(window);
    static const struct { const char *dms, *percent, *fraction; } labels[CALC_PRESENTATION_COUNT] = {
        [CALC_DECIMAL ] = {"° ′ ″", "%",   "Frac"},
        [CALC_FRACTION] = {"° ′ ″", "%",   "Dec" },
        [CALC_PERCENT ] = {"° ′ ″", "Dec", "Frac"},
        [CALC_DMS     ] = {"Dec",   "%",   "Frac"}
    };
    calc_presentation_t view = calc_display_presentation(window->display);
    if (window->dms) {
        gtk_button_set_label(GTK_BUTTON(window->dms), labels[view].dms);
        calc_header_tooltip(window->dms, view == CALC_DMS ? "Restore decimal display" :
                                    "Show the angle as degrees, minutes and seconds (converts radians in RAD mode)");
    }
    if (window->percent) {
        gtk_button_set_label(GTK_BUTTON(window->percent), labels[view].percent);
        calc_header_tooltip(window->percent, view == CALC_PERCENT ? "Restore decimal display" :
                                    "Display the value as a percentage without changing the stored number");
    }
    if (window->fraction) {
        GtkTextBuffer *entry = gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(window->display)));
        calc_fraction_key_update(GTK_BUTTON(window->fraction), entry, calc_display_editing(window->display),
                                 labels[view].fraction);
    }
}

static void calc_fraction_cursor_changed(GtkTextBuffer *buffer, GtkTextIter *location, GtkTextMark *mark, gpointer data)
{
    (void)location;
    if (mark == gtk_text_buffer_get_insert(buffer) || mark == gtk_text_buffer_get_selection_bound(buffer))
        calc_presentation_labels_changed(buffer, data);
}

static void calc_window_refresh(calc_window_t *window)
{
    bool rpn = calc_mode(window->calculator) == CALC_RPN;
    gtk_widget_set_visible(window->stack_toggle, rpn);
    if (!window->busy)
        calc_stack_refresh(window);
    gtk_widget_set_visible(window->backspace, !rpn);
    gtk_button_set_label(GTK_BUTTON(window->enter), rpn ? (window->phone ? "Enter" : "Enter ↑") : "=");
    unsigned bits = calc_precision(window->calculator);
    unsigned digits = mars_precision_digits(bits);
    string_t *precision = window->phone ? fmt_string("{digits} d", FMT(digits)) :
                          fmt_string("{digits} dig. / {bits} bits", FMT(digits), FMT(bits));
    gtk_label_set_text(GTK_LABEL(window->precision_label), string_c_str(precision));
    gtk_widget_set_sensitive(window->precision_less, !window->busy && bits > 53);
    gtk_widget_set_sensitive(window->precision_more, !window->busy && bits < 6656);
    gtk_button_set_label(GTK_BUTTON(window->mode_indicator), rpn ? "RPN" : "INFIX");
    bool degrees = calc_angle_mode(window->calculator) == CALC_DEGREES;
    calc_help_set_angle_mode(window->help, degrees);
    gtk_button_set_label(GTK_BUTTON(window->angle_indicator), degrees ? "DEG" : "RAD");
    const char *mode_tip = rpn ? "RPN; switch to Infix entry" : "Infix entry; switch to RPN";
    const char *angle_tip = degrees ? "Degrees; switch to radians" : "Radians; switch to degrees";
    calc_header_tooltip(window->mode_indicator, mode_tip);
    calc_header_tooltip(window->angle_indicator, angle_tip);
    gtk_accessible_update_property(GTK_ACCESSIBLE(window->mode_indicator), GTK_ACCESSIBLE_PROPERTY_LABEL, mode_tip, -1);
    gtk_accessible_update_property(GTK_ACCESSIBLE(window->angle_indicator), GTK_ACCESSIBLE_PROPERTY_LABEL, angle_tip, -1);
    calc_window_message(window, window->preferences_failed ?
                        "Preferences unavailable; check the configuration directory" : NULL);
    calc_answer_refresh(window);
    string_free(precision);
}

static bool calc_job_present(calc_job_t *job)
{
    if (*string_c_str(job->input) && !calc_enter(job->work, string_c_str(job->input)))
        return false;
    static const char *const errors[CALC_PRESENTATION_COUNT] = {
        [CALC_DECIMAL ] = "Cannot display this value in decimal",
        [CALC_FRACTION] = "Cannot display this value as a fraction",
        [CALC_PERCENT ] = "Percentage display requires a finite real value",
        [CALC_DMS     ] = "DMS requires a finite real decimal angle"
    };
    job->presentation = calc_result_present(job->work, job->presentation_kind);
    if (!job->presentation)
        job->error = errors[job->presentation_kind];
    return job->presentation != NULL;
}

static bool calc_job_enter(calc_job_t *job)
{
    return calc_enter(job->work, string_c_str(job->input));
}

static bool calc_job_apply(calc_job_t *job)
{
    return calc_apply(job->work, string_c_str(job->operation), string_c_str(job->input));
}

static bool calc_job_action(calc_job_t *job)
{
    return calc_action(job->work, string_c_str(job->operation));
}

static bool calc_job_function(calc_job_t *job)
{
    return calc_apply_n(job->work, string_c_str(job->operation), job->argument_count, string_c_str(job->input));
}

static bool calc_job_constant(calc_job_t *job)
{
    return calc_push(job->work, string_c_str(job->operation), string_c_str(job->input));
}

static bool calc_job_precision(calc_job_t *job)
{
    if (!calc_set_precision(job->work, job->precision))
        return false;
    if (!job->editing) {
        job->presentation = calc_result_present(job->work, job->presentation_kind);
        /* An empty calculator has no answer to render. */
        number_t value = calc_result(job->work);
        bool ok = job->presentation || !num_is_finite(value);
        num_destroy(&value);
        return ok;
    }
    return true;
}

/* Control jobs include Undo/Redo; both they and precision jobs may replay the whole retained calculation. */
static const struct {
    bool (*run)(calc_job_t *job);
    bool replay;
} calc_jobs[] = {
    [CALC_JOB_ENTER]        = {calc_job_enter,     false},
    [CALC_JOB_OPERATION]    = {calc_job_apply,     false},
    [CALC_JOB_CONTROL]      = {calc_job_action,    true },
    [CALC_JOB_FUNCTION]     = {calc_job_function,  false},
    [CALC_JOB_PRESENTATION] = {calc_job_present,   false},
    [CALC_JOB_CONSTANT]     = {calc_job_constant,  false},
    [CALC_JOB_PRECISION]    = {calc_job_precision, true }
};

static bool calc_job_execute(void *data)
{
    calc_job_t *job = data;
    if (job->reprecision && !calc_set_precision(job->work, job->precision))
        return false;
    return (unsigned)job->kind < sizeof calc_jobs / sizeof *calc_jobs && calc_jobs[job->kind].run(job);
}

static void calc_job_worker(GTask *task, gpointer source, gpointer data, GCancellable *cancellable)
{
    (void)source;
    (void)cancellable;
    calc_job_t *job = data;
    job->work = calc_clone(job->window->calculator);
    job->ok = job->work && computation_run(job->window->control, calc_job_execute, job) &&
              computation_complete(job->window->control);
    g_task_return_boolean(task, job->ok);
}

static void calc_job_free(gpointer data)
{
    calc_job_t *job = data;
    calc_free(job->work);
    string_free(job->input);
    string_free(job->operation);
    string_free(job->presentation);
    string_free(job->annotations);
    g_free(job);
}

static void calc_job_finished(GObject *source, GAsyncResult *result, gpointer data)
{
    (void)source;
    calc_window_t *window = data;
    calc_job_t *job = g_task_get_task_data(G_TASK(result));
    bool ok = g_task_propagate_boolean(G_TASK(result), NULL);
    window->busy = false;
    string_free(window->busy_copy);
    window->busy_copy = NULL;
    calc_cancel_delay_clear(window);
    bool close_requested = window->close_requested;
    window->close_requested = false;
    if (!window->closed && !close_requested) {
        if (ok) {
            calc_free(window->calculator);
            window->calculator = job->work;
            job->work = NULL;
            if (job->kind == CALC_JOB_PRECISION && job->editing) {
                calc_display_set_input(window->display, string_c_str(job->input));
                calc_display_annotate(window->display, job->annotations);
            } else if (job->kind == CALC_JOB_CONTROL && !strcmp(string_c_str(job->operation), "clear") &&
                       calc_mode(window->calculator) == CALC_INFIX)
                calc_display_set_input(window->display, "");
            else if (job->presentation) {
                if (!calc_display_show_value(window->display, window->calculator, string_c_str(job->presentation),
                                             job->presentation_kind))
                    calc_display_show_error(window->display, "Cannot display the answer");
            }
            else if (job->kind != CALC_JOB_CONTROL || !strcmp(string_c_str(job->operation), "clear") ||
                     !*string_c_str(job->input))
                calc_window_show_answer(window);
            if (job->kind == CALC_JOB_CONTROL && !strcmp(string_c_str(job->operation), "clear")) {
                for (unsigned i = 0; i < 2; ++i) {
                    string_free(window->drafts[i]);
                    window->drafts[i] = NULL;
                    string_free(window->draft_annotations[i]);
                    window->draft_annotations[i] = NULL;
                }
            }
            if (job->kind == CALC_JOB_PRECISION || job->reprecision) {
                calc_precision_controls_sync(window);
                calc_preferences_changed(window);
            }
            calc_window_refresh(window);
            calc_session_schedule(window);
        } else {
            const char *error = job->error ? job->error :
                                job->work ? calc_error(job->work) : "Cannot allocate calculator transaction";
            calc_window_message(window, *error ? error : "Calculation cancelled or timed out");
            if (job->kind == CALC_JOB_PRECISION || job->reprecision)
                calc_precision_controls_sync(window);
        }
        calc_window_busy_controls(window);
        gtk_widget_grab_focus(job->slider_focus && gtk_widget_get_mapped(window->precision) ?
                              window->precision : calc_display_editor(window->display));
    }
    computation_free(window->control);
    window->control = NULL;
    if (close_requested && !window->closed) {
        calc_window_busy_controls(window);
        gtk_window_close(GTK_WINDOW(window->window));
    }
    if (window->smoke_path && !window->closed)
        calc_smoke_next(window, ok);
    g_application_release(G_APPLICATION(window->application));
}

static void calc_start(calc_window_t *window, calc_job_kind_t kind, const char *operation)
{
    if (window->busy || window->closed || (unsigned)kind >= sizeof calc_jobs / sizeof *calc_jobs)
        return;
    calc_display_dismiss_error(window->display);
    if (kind != CALC_JOB_PRESENTATION && kind != CALC_JOB_PRECISION &&
        calc_display_presentation(window->display) != CALC_DECIMAL)
        calc_window_show_answer(window);
    calc_job_t *job = g_new0(calc_job_t, 1);
    job->window = window;
    job->kind = kind;
    GtkWidget *focus = gtk_window_get_focus(GTK_WINDOW(window->window));
    job->slider_focus = kind == CALC_JOB_PRECISION && focus &&
                        (focus == window->precision || gtk_widget_is_ancestor(focus, window->precision));
    job->argument_count = window->function_arguments;
    job->presentation_kind = window->requested_presentation;
    job->precision = window->requested_bits;
    job->reprecision = kind != CALC_JOB_PRECISION && window->precision_source;
    if (job->reprecision)
        calc_precision_pending_clear(window);
    job->editing = calc_display_editing(window->display);
    const char *input = calc_display_input(window->display);
    if (kind == CALC_JOB_ENTER && calc_mode(window->calculator) == CALC_INFIX &&
        calc_display_showing_result(window->display)) {
        number_t answer = calc_result(window->calculator);
        input = num_is_finite(answer) ? "ans" : "0";
        num_destroy(&answer);
    }
    job->input = string_new_with(input);
    if (kind != CALC_JOB_PRECISION && calc_display_editing(window->display)) {
        string_free(job->input);
        job->input = calc_display_source(window->display);
    }
    if (kind == CALC_JOB_PRECISION) {
        job->annotations = calc_display_annotations(window->display);
        job->presentation_kind = calc_display_presentation(window->display);
        string_t *rounded = job->precision < calc_precision(window->calculator) &&
                            !string_byte_length(job->annotations) ?
                            calc_precision_entry(window, job->precision) : NULL;
        if (rounded) {
            string_free(job->input);
            job->input = rounded;
        }
    }
    job->operation = string_new_with(operation);
    bool replay = job->reprecision || calc_jobs[kind].replay;
    computation_options_t options = {.work_limit = calc_work_limit(window->calculator, replay), .timeout_ms = 10000};
    window->control = computation_new(&options);
    window->busy_copy = calc_copy_text(window);
    if (!job->input || !job->operation || !window->control || !window->busy_copy ||
        (kind == CALC_JOB_PRECISION && !job->annotations)) {
        calc_job_free(job);
        computation_free(window->control);
        window->control = NULL;
        string_free(window->busy_copy);
        window->busy_copy = NULL;
        calc_window_message(window, "Cannot allocate calculation");
        return;
    }
    window->busy = true;
    calc_cancel_delay_start(window);
    if (kind != CALC_JOB_PRECISION)
        gtk_menu_button_popdown(GTK_MENU_BUTTON(window->settings));
    calc_window_busy_controls(window);
    calc_window_message(window, NULL);
    g_application_hold(G_APPLICATION(window->application));
    GTask *task = g_task_new(window->window, NULL, calc_job_finished, window);
    g_task_set_task_data(task, job, calc_job_free);
    g_task_run_in_thread(task, calc_job_worker);
    g_object_unref(task);
}

static void calc_presentation_toggle(calc_window_t *window, calc_presentation_t presentation)
{
    if (window->busy || window->closed)
        return;
    if (calc_display_presentation(window->display) == presentation) {
        calc_window_show_answer(window);
        calc_window_message(window, NULL);
        gtk_widget_grab_focus(calc_display_editor(window->display));
    } else {
        window->requested_presentation = presentation;
        calc_start(window, CALC_JOB_PRESENTATION, "");
    }
}

static void calc_fraction_insert(calc_window_t *window)
{
    if (window->busy || window->closed)
        return;
    calc_display_dismiss_error(window->display);
    if (calc_display_showing_result(window->display)) {
        number_t answer = calc_result(window->calculator);
        calc_display_set_input(window->display, num_is_finite(answer) ? "ans⁄" : "0⁄");
        num_destroy(&answer);
        gtk_widget_grab_focus(calc_display_editor(window->display));
    } else
        calc_display_insert(window->display, "⁄");
}

static gboolean calc_keyboard_escape(calc_window_t *window, gunichar key)
{
    (void)key;
    /* An owned menu can remain mapped after focus moves outside it during a transition. */
    if (!window->busy && calc_chooser_dismiss(window->functions)) return true;
    GtkWidget *menus[] = {window->settings, calc_help_button(window->help)};
    for (size_t i = 0; !window->busy && i < sizeof menus / sizeof *menus; ++i) {
        GtkWidget *popover = GTK_WIDGET(gtk_menu_button_get_popover(GTK_MENU_BUTTON(menus[i])));
        if (gtk_widget_get_visible(popover)) {
            gtk_menu_button_popdown(GTK_MENU_BUTTON(menus[i]));
            return true;
        }
    }
    if (window->busy)
        computation_cancel(window->control);
    else if (calc_display_dismiss_error(window->display))
        gtk_widget_grab_focus(calc_display_editor(window->display));
    else
        calc_window_show_answer(window);
    return true;
}

static gboolean calc_keyboard_history(calc_window_t *window, gunichar shifted)
{
    calc_start(window, CALC_JOB_CONTROL, shifted ? "redo" : "undo");
    return true;
}

static gboolean calc_keyboard_redo(calc_window_t *window, gunichar key)
{
    (void)key;
    calc_start(window, CALC_JOB_CONTROL, "redo");
    return true;
}

static gboolean calc_keyboard_fraction(calc_window_t *window, gunichar key)
{
    (void)key;
    calc_fraction_insert(window);
    return true;
}

static gboolean calc_keyboard_enter(calc_window_t *window, gunichar key)
{
    (void)key;
    calc_start(window, CALC_JOB_ENTER, "");
    return true;
}

static gboolean calc_keyboard_percent(calc_window_t *window, gunichar key)
{
    (void)key;
    calc_presentation_toggle(window, CALC_PERCENT);
    return true;
}

static gboolean calc_keyboard_factorial(calc_window_t *window, gunichar key)
{
    (void)key;
    if (calc_mode(window->calculator) != CALC_RPN)
        return false;
    calc_start(window, CALC_JOB_OPERATION, "factorial");
    return true;
}

static gboolean calc_keyboard_copy(calc_window_t *window, gunichar key)
{
    (void)key;
    GtkWidget *focus = gtk_window_get_focus(GTK_WINDOW(window->window));
    GtkWidget *label = focus && GTK_IS_LABEL(focus) ? focus :
                       focus ? gtk_widget_get_ancestor(focus, GTK_TYPE_LABEL) : NULL;
    int first, last;
    if (label && gtk_label_get_selection_bounds(GTK_LABEL(label), &first, &last))
        return false;
    GtkWidget *editor = calc_display_editor(window->display);
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(editor));
    if (gtk_text_buffer_get_has_selection(buffer))
        return false;
    calc_copy(NULL, window);
    return true;
}

static gboolean calc_keyboard_binary(calc_window_t *window, gunichar key)
{
    if (calc_mode(window->calculator) == CALC_INFIX) {
        if (!calc_display_showing_result(window->display))
            return false;
        char operation[2] = {(char)key, 0};
        calc_display_insert(window->display, operation);
        return true;
    }
    const char *input = calc_display_input(window->display);
    size_t length = strlen(input);
    if ((key == '-' && !length && calc_depth(window->calculator) < 2) ||
        ((key == '-' || key == '+') && length && (input[length - 1] == 'e' || input[length - 1] == 'E')))
        return false;
    char operation[2] = {(char)key, 0};
    calc_start(window, CALC_JOB_OPERATION, operation);
    return true;
}

enum {
    CALC_COMMAND_MODIFIERS = GDK_CONTROL_MASK | GDK_ALT_MASK | GDK_SUPER_MASK,
    CALC_ALTERNATE_MODIFIERS = GDK_ALT_MASK | GDK_SUPER_MASK,
    CALC_UNDO_FORBIDDEN = GDK_SHIFT_MASK | GDK_ALT_MASK | GDK_SUPER_MASK,
    CALC_SHORTCUT_EDITOR = 1,
    CALC_SHORTCUT_BUSY = 2
};

typedef struct {
    guint keyval, required, forbidden;
    unsigned flags;
    gboolean (*run)(calc_window_t *, gunichar);
} calc_shortcut_t;

static const calc_shortcut_t calc_shortcuts[] = {
    [0] = {GDK_KEY_KP_Enter, 0,                CALC_COMMAND_MODIFIERS,   CALC_SHORTCUT_EDITOR, calc_keyboard_enter},
    [1] = {GDK_KEY_y,        GDK_CONTROL_MASK, CALC_UNDO_FORBIDDEN,      0,                    calc_keyboard_redo},
    [2] = {GDK_KEY_z,        GDK_CONTROL_MASK, CALC_ALTERNATE_MODIFIERS, 0,                    calc_keyboard_history},
    [3] = {GDK_KEY_slash,    GDK_CONTROL_MASK, CALC_ALTERNATE_MODIFIERS, CALC_SHORTCUT_EDITOR, calc_keyboard_fraction},
    [4] = {GDK_KEY_c,        GDK_CONTROL_MASK, CALC_UNDO_FORBIDDEN,      CALC_SHORTCUT_BUSY,   calc_keyboard_copy},
    [5] = {GDK_KEY_Return,   0,                CALC_COMMAND_MODIFIERS,   CALC_SHORTCUT_EDITOR, calc_keyboard_enter},
    [6] = {GDK_KEY_Escape,   0,                0,                        CALC_SHORTCUT_BUSY,   calc_keyboard_escape},
};

typedef struct {
    gunichar key;
    gboolean (*run)(calc_window_t *, gunichar);
} calc_keyboard_operator_t;

static const calc_keyboard_operator_t calc_keyboard_operators[] = {
    [0] = {'%', calc_keyboard_percent},
    [1] = {'*', calc_keyboard_binary},
    [2] = {'!', calc_keyboard_factorial},
    [3] = {'/', calc_keyboard_binary},
    [4] = {'-', calc_keyboard_binary},
    [5] = {'+', calc_keyboard_binary},
    [6] = {'^', calc_keyboard_binary},
};

static gboolean calc_key_pressed(GtkEventControllerKey *controller, guint keyval, guint keycode,
                                  GdkModifierType modifiers, gpointer data)
{
    (void)controller;
    (void)keycode;
    calc_window_t *window = data;
    /* The function page owns its text, navigation and shortcuts while the calculator page is absent. */
    if (window->phone_screens &&
        strcmp(gtk_stack_get_visible_child_name(window->phone_screens), "calculator")) return false;
    GtkWidget *focus = gtk_window_get_focus(GTK_WINDOW(window->window));
    /* Popovers, including nested selectors, own their keyboard bindings before calculator shortcuts. */
    if (!window->busy && focus && gtk_widget_get_ancestor(focus, GTK_TYPE_POPOVER))
        return false;
    GtkWidget *editor = calc_display_editor(window->display);
    bool entry_focus = focus && (focus == editor || gtk_widget_is_ancestor(focus, editor));
    /* Seven fixed keyvals occupy all slots; normalise shifted letters before checking the complete key. */
    guint shortcut_key = gdk_keyval_to_lower(keyval);
    unsigned slot = ((shortcut_key * 71u) >> 6) % (sizeof calc_shortcuts / sizeof *calc_shortcuts);
    const calc_shortcut_t *shortcut = &calc_shortcuts[slot];
    if (shortcut->keyval == shortcut_key && (modifiers & shortcut->required) == shortcut->required &&
        !(modifiers & shortcut->forbidden) && (entry_focus || !(shortcut->flags & CALC_SHORTCUT_EDITOR)) &&
        (!window->busy || (shortcut->flags & CALC_SHORTCUT_BUSY)))
        return shortcut->run(window, modifiers & GDK_SHIFT_MASK);
    if (window->busy || !entry_focus || (modifiers & CALC_COMMAND_MODIFIERS))
        return false;
    gunichar key = gdk_keyval_to_unicode(keyval);
    /* The seven operator characters also use a fully occupied perfect hash. */
    slot = ((key * 195u) >> 6) % (sizeof calc_keyboard_operators / sizeof *calc_keyboard_operators);
    const calc_keyboard_operator_t *operation = &calc_keyboard_operators[slot];
    return operation->key == key ? operation->run(window, key) : false;
}

static void calc_insert(calc_window_t *window, const char *text)
{
    calc_display_insert(window->display, text);
}

static void calc_function_selected(void *context, const calc_function_t *function, unsigned argument_count)
{
    calc_window_t *window = context;
    if (window->busy || window->closed)
        return;
    if (calc_mode(window->calculator) == CALC_RPN) {
        window->function_arguments = argument_count;
        calc_start(window, CALC_JOB_FUNCTION, function->name);
        return;
    }
    if (!strcmp(function->name, "%"))
        calc_presentation_toggle(window, CALC_PERCENT);
    else if (!calc_display_insert_operation(window->display, function->name, argument_count))
        calc_window_message(window, "Cannot insert this function");
}

static void calc_insert_constant(calc_window_t *window, const char *key)
{
    const char *symbol = calc_constant_symbol(key);
    if (symbol) {
        if (!calc_display_insert_constant(window->display, symbol, key))
            calc_window_message(window, "Cannot insert this constant");
        return;
    }
    calc_insert(window, key);
}

static void calc_key_exponent(calc_window_t *window, const char *key)
{
    (void)key;
    if (!calc_display_insert_exponent(window->display))
        gtk_widget_error_bell(calc_display_editor(window->display));
}

static void calc_key_fraction(calc_window_t *window, const char *key)
{
    (void)key;
    if (calc_display_editing(window->display))
        calc_fraction_insert(window);
    else
        calc_presentation_toggle(window, CALC_FRACTION);
}

static void calc_key_percent(calc_window_t *window, const char *key)
{
    (void)key;
    calc_presentation_toggle(window, CALC_PERCENT);
}

static void calc_backspace_clicked(GtkButton *button, gpointer data)
{
    (void)button;
    calc_window_t *window = data;
    if (!window->busy)
        g_signal_emit_by_name(calc_display_editor(window->display), "backspace");
}

static void calc_key_constant(calc_window_t *window, const char *key)
{
    if (calc_mode(window->calculator) == CALC_RPN)
        calc_start(window, CALC_JOB_CONSTANT, key);
    else
        calc_insert_constant(window, key);
}

static void calc_constant_selected(void *context, const char *name)
{
    calc_key_constant(context, name);
}

static void calc_key_enter(calc_window_t *window, const char *key)
{
    (void)key;
    calc_start(window, CALC_JOB_ENTER, "");
}

static void calc_key_control(calc_window_t *window, const char *key)
{
    calc_start(window, CALC_JOB_CONTROL, key);
}

static void calc_key_operation(calc_window_t *window, const char *key)
{
    if (!strcmp(key, "neg") && calc_display_toggle_exponent_sign(window->display))
        return;
    if (calc_mode(window->calculator) == CALC_RPN) {
        calc_start(window, CALC_JOB_OPERATION, key);
        return;
    }
    const calc_function_t *function = calc_function_find(key);
    if (!calc_display_insert_operation(window->display, key, function ? function->maximum_arity : 1))
        calc_window_message(window, "Cannot insert this operation");
}

static void calc_key_clicked(GtkButton *button, gpointer data)
{
    calc_window_t *window = data;
    const char *key = g_object_get_data(G_OBJECT(button), "calc-key");
    unsigned trig = GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(button), "calc-trig-key"));
    if (trig) {
        unsigned mode = (gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->inverse)) ? CALC_TRIG_INVERSE : 0) |
                        (gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->hyperbolic)) ? CALC_TRIG_HYPERBOLIC : 0);
        key = calc_keypad_trig(mode, trig - 1)->operation;
    }
    static void (*const handlers[])(calc_window_t *, const char *) = {
        [CALC_KEY_INPUT]     = calc_insert,
        [CALC_KEY_OPERATION] = calc_key_operation,
        [CALC_KEY_CONTROL]   = calc_key_control,
        [CALC_KEY_ENTER]     = calc_key_enter,
        [CALC_KEY_CONSTANT]  = calc_key_constant,
        [CALC_KEY_FRACTION]  = calc_key_fraction,
        [CALC_KEY_PERCENT]   = calc_key_percent,
        [CALC_KEY_EXPONENT]  = calc_key_exponent,
    };
    unsigned kind = GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(button), "calc-kind"));
    if (key)
        (kind < sizeof handlers / sizeof *handlers ? handlers[kind] : calc_insert)(window, key);
}

static void calc_inverse_changed(GtkToggleButton *button, gpointer data)
{
    (void)button;
    calc_window_t *window = data;
    unsigned mode = (gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->inverse)) ? CALC_TRIG_INVERSE : 0) |
                    (gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->hyperbolic)) ? CALC_TRIG_HYPERBOLIC : 0);
    /* Only the fixed visible function keys change; numerical dispatch remains in the controller. */
    for (unsigned i = 0; i < CALC_TRIG_KEYS; ++i) {
        const calc_trig_key_t *key = calc_keypad_trig(mode, i);
        gtk_button_set_label(GTK_BUTTON(window->inverse_keys[i]), key->label);
        calc_header_tooltip(window->inverse_keys[i], key->operation);
    }
}

static void calc_smoke_inverse_labels(calc_window_t *window, unsigned mode)
{
    gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->inverse), (mode & CALC_TRIG_INVERSE) != 0);
    gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->hyperbolic), (mode & CALC_TRIG_HYPERBOLIC) != 0);
    for (unsigned i = 0; i < CALC_TRIG_KEYS; ++i) {
        const char *expected = calc_keypad_trig(mode, i)->label;
        window->failed = strcmp(gtk_button_get_label(GTK_BUTTON(window->inverse_keys[i])), expected) || window->failed;
    }
}

static unsigned calc_smoke_display_count(GtkWidget *widget)
{
    unsigned count = GTK_IS_TEXT_VIEW(widget);
    for (GtkWidget *child = gtk_widget_get_first_child(widget); child; child = gtk_widget_get_next_sibling(child))
        count += calc_smoke_display_count(child);
    return count;
}

static bool calc_smoke_stack_matches(calc_display_t *display, const char *expected)
{
    GtkWidget *grid = calc_display_stack_grid(display);
    GtkGrid *headers = calc_stack_grid_column(grid, CALC_STACK_HEADERS);
    GtkGrid *values = calc_stack_grid_column(grid, CALC_STACK_VALUES);
    string_t *text = string_new();
    bool ok = text && headers && values;
    /* GUI checks inspect the bounded visual rows directly; production never parses a stack transcript. */
    for (unsigned row = 0; ok && row < CALC_STACK_LIMIT; ++row) {
        GtkWidget *header = gtk_grid_get_child_at(headers, 0, (int)row);
        if (!header) break;
        GtkWidget *value = gtk_grid_get_child_at(values, 0, (int)row);
        ok = value && GTK_IS_LABEL(header) && GTK_IS_LABEL(value) &&
             fmt_append(text, "{separator}{header}: {value}", FMT(separator, row ? "\n" : ""),
                        FMT(header, gtk_label_get_text(GTK_LABEL(header))),
                        FMT(value, gtk_label_get_text(GTK_LABEL(value)))) >= 0;
    }
    ok = ok && !strcmp(string_c_str(text), expected);
    if (!ok)
        g_printerr("Stack snapshot mismatch: actual [%s], expected [%s]\n", string_c_str(text), expected);
    string_free(text);
    return ok;
}

static bool calc_smoke_stack_registers(calc_window_t *window)
{
    static const char *const inputs[] = {"1", "2", "3", "4", "5"};
    static const struct { size_t depth; const char *text; } cases[] = {
        [0] = {5, "R5: 1\nT: 2\nZ: 3\nY: 4\nX: 5"},
        [1] = {4, "T: 1\nZ: 2\nY: 3\nX: 4"},
        [2] = {3, "T: \nZ: 1\nY: 2\nX: 3"},
        [3] = {1, "T: \nZ: \nY: \nX: 1"},
        [4] = {0, "T: \nZ: \nY: \nX: "},
    };
    calc_t *live = window->calculator, *fixture = calc_new();
    GtkWidget *editor = calc_display_editor(window->display);
    GtkScrolledWindow *scroll = GTK_SCROLLED_WINDOW(gtk_widget_get_ancestor(
        calc_display_stack_grid(window->display), GTK_TYPE_SCROLLED_WINDOW));
    bool ok = fixture && calc_set_mode(fixture, CALC_RPN);
    for (size_t i = 0; ok && i < sizeof inputs / sizeof *inputs; ++i)
        ok = calc_enter(fixture, inputs[i]);
    if (ok) {
        window->calculator = fixture;
        calc_display_set_infix(window->display, false);
        calc_display_set_input(window->display, "12.5");
        for (size_t i = 0; ok && i < sizeof cases / sizeof *cases; ++i) {
            while (ok && calc_depth(fixture) > cases[i].depth)
                ok = calc_action(fixture, "drop");
            gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), true);
            /* Earlier keyboard checks may already have enabled Stack, so refresh the swapped controller explicitly. */
            calc_stack_refresh(window);
            GtkPolicyType horizontal, vertical;
            gtk_scrolled_window_get_policy(scroll, &horizontal, &vertical);
            ok = calc_display_showing_stack(window->display) &&
                 gtk_widget_has_css_class(calc_display_stack_grid(window->display), "stack-grid") &&
                 horizontal == GTK_POLICY_NEVER &&
                 vertical == (cases[i].depth > 4 ? GTK_POLICY_AUTOMATIC : GTK_POLICY_NEVER) &&
                 !gtk_scrolled_window_get_overlay_scrolling(scroll) &&
                 calc_smoke_stack_matches(window->display, cases[i].text) &&
                 !strcmp(calc_display_text(window->display), "12.5") &&
                 gtk_text_view_get_editable(GTK_TEXT_VIEW(editor)) &&
                 !strcmp(calc_display_input(window->display), "12.5") &&
                 calc_depth(fixture) == cases[i].depth && ok;
            if (!ok)
                g_printerr("Stack case %zu: visible=%d, horizontal=%d, vertical=%d, overlay=%d, text=[%s], input=[%s]\n",
                           i, calc_display_showing_stack(window->display), horizontal, vertical,
                           gtk_scrolled_window_get_overlay_scrolling(scroll), calc_display_text(window->display),
                           calc_display_input(window->display));
            gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), false);
            ok = !strcmp(calc_display_input(window->display), "12.5") &&
                 !gtk_widget_has_css_class(editor, "stack") &&
                 !gtk_widget_get_visible(calc_display_stack_grid(window->display)) && ok;
        }
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), true);
        ok = calc_action(fixture, "clear") && calc_enter(fixture, "2") && calc_enter(fixture, "3") && ok;
        calc_window_refresh(window);
        ok = calc_display_showing_stack(window->display) &&
             calc_smoke_stack_matches(window->display, "T: \nZ: \nY: 2\nX: 3") &&
             !strcmp(calc_display_input(window->display), "12.5") && ok;
        ok = calc_action(fixture, "swap") && ok;
        calc_window_refresh(window);
        ok = calc_smoke_stack_matches(window->display, "T: \nZ: \nY: 3\nX: 2") && ok;
        calc_window_message(window, "Stack remains visible after an error");
        ok = calc_display_showing_stack(window->display) && calc_display_showing_error(window->display) && ok;
        ok = calc_display_dismiss_error(window->display) && ok;
        ok = calc_set_mode(fixture, CALC_INFIX) && ok;
        calc_display_set_infix(window->display, true);
        calc_session_view_t view = {0};
        ok = !calc_display_showing_stack(window->display) &&
             gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->stack_toggle)) &&
             calc_display_capture_session(window->display, &view) && view.stack && ok;
        calc_session_view_clear(&view);
        ok = calc_set_mode(fixture, CALC_RPN) && ok;
        calc_display_set_infix(window->display, false);
        ok = calc_action(fixture, "clear") && ok;
        calc_window_refresh(window);
        ok = calc_display_showing_stack(window->display) &&
             calc_smoke_stack_matches(window->display, "T: \nZ: \nY: \nX: ") && ok;
        ok = calc_enter(fixture, "5") && calc_enter(fixture, "3+4i") &&
             calc_display_set_input(window->display, "9") && ok;
        calc_window_refresh(window);
        GtkGrid *grid = GTK_GRID(calc_display_stack_grid(window->display));
        GtkGrid *values = calc_stack_grid_column(GTK_WIDGET(grid), CALC_STACK_VALUES);
        GtkGrid *units = calc_stack_grid_column(GTK_WIDGET(grid), CALC_STACK_UNITS);
        GtkWidget *component = gtk_grid_get_child_at(values, 0, 3);
        GtkWidget *unit = gtk_grid_get_child_at(units, 0, 3);
        ok = calc_smoke_stack_matches(window->display, "T: \nZ: \nY: 5\nX: 3\n+ 4i") &&
             component && GTK_IS_LABEL(component) && !gtk_label_get_wrap(GTK_LABEL(component)) &&
             unit && !strcmp(gtk_label_get_text(GTK_LABEL(unit)), "\ni") &&
             !strcmp(calc_display_input(window->display), "9") && ok;
        calc_window_show_answer(window);
        ok = !strcmp(calc_display_text(window->display), "3 + 4i") &&
             calc_display_showing_stack(window->display) && ok;
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), false);
        window->calculator = live;
    }
    calc_free(fixture);
    g_print("Calculator stack registers: %s (grid components, pinned entry/result, errors, AC and saved toggle)\n",
            ok ? "passed" : "failed");
    return ok;
}

static void calc_smoke_single_display(calc_window_t *window)
{
    calc_display_t *display = window->display;
    window->failed = !calc_smoke_stack_registers(window) || window->failed;
    window->failed = calc_smoke_display_count(window->window) != 1 || window->failed;
    calc_display_show_dms(display, "12°30′00″");
    window->failed = strcmp(gtk_button_get_label(GTK_BUTTON(window->dms)), "Dec") || window->failed;
    calc_display_insert(display, "7");
    window->failed = strcmp(gtk_button_get_label(GTK_BUTTON(window->dms)), "° ′ ″") ||
                     calc_display_showing_dms(display) || strcmp(calc_display_input(display), "7") || window->failed;
    calc_display_set_input(display, "12.5");
    gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), true);
    window->failed = !calc_display_showing_stack(display) || strcmp(calc_display_input(display), "12.5") || window->failed;
    calc_display_insert(display, "7");
    window->failed = !calc_display_showing_stack(display) || strcmp(calc_display_input(display), "12.57") || window->failed;
    calc_display_set_input(display, "12.5");
    gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), false);
    window->failed = strcmp(calc_display_input(display), "12.5") || window->failed;
    calc_window_message(window, "Operation failed");
    calc_window_message(window, "Another diagnostic");
    window->failed = !calc_display_showing_error(display) || strcmp(calc_display_text(display), "Another diagnostic") ||
                     strcmp(calc_display_input(display), "12.5") || gtk_widget_get_visible(window->footer) || window->failed;
    window->failed = !calc_key_pressed(NULL, GDK_KEY_Escape, 0, 0, window) ||
                     strcmp(calc_display_text(display), "12.5") || calc_display_showing_error(display) || window->failed;
    calc_window_message(window, "Operation failed");
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(display)));
    gtk_text_buffer_insert_at_cursor(buffer, "7", -1);
    window->failed = strcmp(calc_display_input(display), "7") || calc_display_showing_error(display) ||
                     gtk_widget_has_css_class(calc_display_editor(display), "error") || window->failed;
    calc_display_show_dms(display, "12°30′00″");
    calc_window_message(window, "Operation failed");
    window->failed = !calc_display_dismiss_error(display) || !calc_display_showing_dms(display) ||
                     strcmp(calc_display_text(display), "12°30′00″") || window->failed;
    calc_window_show_answer(window);
    gtk_text_buffer_insert_at_cursor(buffer, "7", -1);
    window->failed = strcmp(calc_display_input(display), "7") || window->failed;
    calc_display_set_infix(display, true);
    calc_display_set_input(display, "23");
    GtkTextIter start, end;
    gtk_text_buffer_get_iter_at_offset(buffer, &start, 1);
    gtk_text_buffer_place_cursor(buffer, &start);
    window->failed = !calc_display_insert_number(display, "0.5") ||
                     strcmp(calc_display_input(display), "2*0.5*3") || window->failed;
    gtk_text_buffer_get_bounds(buffer, &start, &end);
    gtk_text_buffer_select_range(buffer, &start, &end);
    window->failed = !calc_display_insert_number(display, "0.5") ||
                     strcmp(calc_display_input(display), "0.5") || window->failed;
    calc_display_set_input(display, "2 ");
    window->failed = !calc_display_insert_number(display, "0.5") ||
                     strcmp(calc_display_input(display), "2 *0.5") || window->failed;
    number_t pi = num_const_prec(NUM_PI, calc_guarded_precision(262144));
    string_t *digits = num_to_string(pi);
    calc_t *check = calc_new();
    calc_display_set_input(display, "");
    bool maximum = digits && strlen(string_c_str(digits)) > 65536 &&
                   calc_display_insert_number(display, string_c_str(digits)) &&
                   calc_set_precision(check, 262144) && calc_enter(check, calc_display_input(display));
    number_t roundtrip = calc_result(check);
    window->failed = !maximum || !num_eq(pi, roundtrip) ||
                     num_get_prec_bits(roundtrip) != calc_guarded_precision(262144) || window->failed;
    num_destroy(&roundtrip);
    calc_free(check);
    string_free(digits);
    num_destroy(&pi);
    calc_window_show_answer(window);
    calc_display_insert(display, "+");
    calc_display_insert(display, "1");
    window->failed = strcmp(calc_display_input(display), "ans+1") || window->failed;
    calc_display_set_infix(display, false);
    calc_window_show_answer(window);
}

static guint calc_smoke_icon(calc_window_t *window, unsigned index)
{
    string_t *svg = calc_skin_icon_svg(window->skins, index);
    GdkTexture *texture = g_object_get_data(G_OBJECT(window->window), "calc-icon-texture");
    GIcon *header = gtk_image_get_gicon(GTK_IMAGE(window->app_icon));
    bool ok = svg && texture && G_IS_BYTES_ICON(header) && gtk_image_get_pixel_size(GTK_IMAGE(window->app_icon)) == 24 &&
              gdk_texture_get_width(texture) == 128 && gdk_texture_get_height(texture) == 128;
    if (ok) {
        GBytes *bytes = g_bytes_icon_get_bytes(G_BYTES_ICON(header));
        ok = g_bytes_get_size(bytes) == string_byte_length(svg) &&
             !memcmp(g_bytes_get_data(bytes, NULL), string_c_str(svg), string_byte_length(svg));
    }
    string_t *launcher_path = fmt_string("{root}/applications/org.mars.marscalc.desktop", FMT(root, window->desktop_root));
    file_t *launcher = launcher_path ? file_new(launcher_path) : NULL;
    string_t *entry_text = launcher ? file_read_all_text(launcher) : NULL;
    GKeyFile *entry = g_key_file_new();
    ok = ok && entry_text && g_key_file_load_from_data(entry, string_c_str(entry_text), string_byte_length(entry_text), 0, NULL);
    char *dock_icon = ok ? g_key_file_get_string(entry, "Desktop Entry", "Icon", NULL) : NULL;
    char *command = g_key_file_get_string(entry, "Desktop Entry", "Exec", NULL);
    char *name = g_key_file_get_string(entry, "Desktop Entry", "Name", NULL);
    char *wm_class = g_key_file_get_string(entry, "Desktop Entry", "StartupWMClass", NULL);
    ok = ok && dock_icon && !strcmp(dock_icon, "org.mars.marscalc") &&
         command && !strcmp(command, "marscalc") && name && !strcmp(name, "Mars Desktop Calculator") &&
         wm_class && !strcmp(wm_class, "marscalc");
    g_free(wm_class);
    g_free(name);
    g_free(command);
    string_t *dock_name = fmt_string("{root}/icons/hicolor/scalable/apps/org.mars.marscalc.svg",
                                    FMT(root, window->desktop_root));
    file_t *dock = dock_name ? file_new(dock_name) : NULL;
    string_t *dock_svg = dock ? file_read_all_text(dock) : NULL;
    string_t *icons_path = fmt_string("{root}/marscalc/icons", FMT(root, window->desktop_root));
    file_t *icons = icons_path ? file_new(icons_path) : NULL;
    bool listed = icons && file_open_directory(icons);
    unsigned file_count = 0;
    while (listed && file_count < 3) {
        file_info_t *info = NULL;
        listed = file_read_directory(icons, &info);
        if (!listed || !info)
            break;
        ++file_count;
        file_info_free(info);
    }
    if (icons)
        listed = file_close(icons) && listed;
    ok = ok && dock_svg && string_byte_length(dock_svg) == string_byte_length(svg) &&
         !memcmp(string_c_str(dock_svg), string_c_str(svg), string_byte_length(svg)) && listed && file_count == 1;
    file_info_t *before = launcher ? file_get_info(launcher) : NULL;
    int64_t before_seconds = 0, after_seconds = 0;
    long before_nanoseconds = 0, after_nanoseconds = 0;
    ok = ok && before && file_info_last_write_time(before, &before_seconds, &before_nanoseconds) &&
         calc_desktop_icon_publish(svg, window->desktop_root, window->desktop_template);
    file_info_t *after = launcher ? file_get_info(launcher) : NULL;
    ok = ok && after && file_info_last_write_time(after, &after_seconds, &after_nanoseconds) &&
         before_seconds == after_seconds && before_nanoseconds == after_nanoseconds;
    file_info_free(after);
    file_info_free(before);
    file_free(icons);
    string_free(icons_path);
    string_free(dock_svg);
    file_free(dock);
    string_free(dock_name);
    g_free(dock_icon);
    g_key_file_unref(entry);
    string_free(entry_text);
    file_free(launcher);
    string_free(launcher_path);
    string_t *svg_path = fmt_string("{base}.icon-{index}.svg", FMT(base, window->smoke_path), FMT(index));
    string_t *png_path = fmt_string("{base}.icon-{index}.png", FMT(base, window->smoke_path), FMT(index));
    file_t *output = svg_path ? file_new(svg_path) : NULL;
    ok = ok && output && png_path && file_create(output);
    size_t written = 0;
    while (ok && written < string_byte_length(svg)) {
        size_t count = 0;
        ok = file_write(output, string_c_str(svg) + written, string_byte_length(svg) - written, &count) && count > 0;
        written += count;
    }
    if (output)
        ok = file_close(output) && ok;
    ok = ok && gdk_texture_save_to_png(texture, string_c_str(png_path));
    guint fingerprint = 0;
    if (ok) {
        unsigned char pixels[128 * 128 * 4];
        gdk_texture_download(texture, pixels, 128 * 4);
        GBytes *bytes = g_bytes_new_static(pixels, sizeof pixels);
        fingerprint = g_bytes_hash(bytes);
        g_bytes_unref(bytes);
    }
    if (!ok)
        g_printerr("Calculator GUI icon verification failed for skin %u\n", index);
    window->failed = !ok || window->failed;
    file_free(output);
    string_free(png_path);
    string_free(svg_path);
    string_free(svg);
    return fingerprint;
}

static bool calc_smoke_restore_decimal(calc_window_t *window, GtkWidget *toggle, number_t value)
{
    calc_presentation_t view = calc_display_presentation(window->display);
    if (view == CALC_DECIMAL || strcmp(gtk_button_get_label(GTK_BUTTON(toggle)), "Dec"))
        return false;
    size_t depth = calc_depth(window->calculator);
    bool valid = true;
    if (calc_mode(window->calculator) == CALC_RPN) {
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), true);
        valid = calc_display_showing_stack(window->display) && calc_display_presentation(window->display) == view &&
                !strcmp(gtk_button_get_label(GTK_BUTTON(toggle)), "Dec");
    }
    g_signal_emit_by_name(toggle, "clicked");
    number_t restored = calc_result(window->calculator);
    string_t *decimal = calc_result_text(window->calculator);
    valid = num_eq(restored, value) && num_get_prec_bits(restored) == num_get_prec_bits(value) &&
            calc_depth(window->calculator) == depth && calc_display_presentation(window->display) == CALC_DECIMAL &&
            decimal && !strcmp(calc_display_text(window->display), string_c_str(decimal)) && valid;
    string_free(decimal);
    num_destroy(&restored);
    return valid;
}

static bool calc_smoke_select_function(calc_window_t *window, const char *name, unsigned arguments)
{
    unsigned rank = calc_keypad_shortcut_rank(name);
    if (rank && (rank <= 12 || rank > 16)) {
        /* Four named constants separate the first twelve function ranks from the remaining functions. */
        unsigned index = rank <= 12 ? rank - 1 : rank - 5;
        GtkWidget *button = calc_shortcuts_button(GTK_GRID(window->keypad), index);
        if (button && gtk_widget_get_mapped(button)) {
            g_signal_emit_by_name(button, "clicked");
            return true;
        }
    }
    return calc_chooser_select(window->functions, name, arguments);
}

static void calc_smoke_next(calc_window_t *window, bool completed)
{
    enum {
        smoke_return = -27, smoke_keypad_enter = -28, smoke_percent = -29, smoke_factorial = -30,
        smoke_plus = -31, smoke_minus = -32, smoke_multiply = -33, smoke_divide = -34, smoke_power = -35
    };
    static const guint keyboard_keys[] = {
        [0] = GDK_KEY_Return,
        [1] = GDK_KEY_KP_Enter,
        [2] = GDK_KEY_percent,
        [3] = GDK_KEY_exclam,
        [4] = GDK_KEY_plus,
        [5] = GDK_KEY_minus,
        [6] = GDK_KEY_asterisk,
        [7] = GDK_KEY_slash,
        [8] = GDK_KEY_asciicircum,
    };
    /* Negative keys select Enter or keyboard division; non-negative keys select a visible trigonometric button. */
    static const struct {
        calc_mode_t mode;
        const char *input;
        int key, numerator, denominator;
        bool pi;
        const char *function;
        unsigned arguments;
        calc_angle_mode_t angles;
        unsigned trig_mode;
    } steps[] = {
        {CALC_INFIX, "2+3*4",    -2,  14, 1, false, NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN, "1", -2, 1, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "2", -1, 1, 2, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "", -19, 1, 2, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "0.355", -20, 71, 200, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "0.355", -20, 71, 200, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "1⁄3", -21, 1, 3, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "1⁄3", -21, 1, 3, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "0.5", -22, 30, 1, false, NULL, 0, CALC_DEGREES, 1},
        {CALC_RPN, "0.5", -22, 30, 1, false, NULL, 0, CALC_DEGREES, 1},
        {CALC_INFIX, "-1", -23, -1, 1, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_RPN, "-1", -23, -1, 1, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_INFIX, "1", -15, 1, 3, false, NULL, 3, CALC_RADIANS, 0},
        {CALC_INFIX, "", -17, 1, 6, false, NULL, 2, CALC_RADIANS, 0},
        {CALC_RPN, "1", -15, 1, 3, false, NULL, 3, CALC_RADIANS, 0},
        {CALC_RPN, "1⁄6", -7, 1, 2, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "1", -16, 1, 6, false, NULL, 6, CALC_RADIANS, 0},
        {CALC_RPN, "1", -16, 1, 6, false, NULL, 6, CALC_RADIANS, 0},
        {CALC_INFIX, "",        -8,   1, 1, true,  NULL,                  0, CALC_RADIANS, 0},
        {CALC_INFIX, "1",       -8,   1, 1, true,  NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "",        -8,   1, 1, true,  NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "2",       -8,   1, 1, true,  NULL,                  0, CALC_RADIANS, 0},
        {CALC_INFIX, "pi/2", -10, 1, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "pi/2", -10, 1, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "6", -11, 120, 1, false, "gamma", 1, CALC_DEGREES, 0},
        {CALC_RPN, "6", -11, 120, 1, false, "gamma", 1, CALC_DEGREES, 0},
        {CALC_INFIX, "-1", -12, -1, 1, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_RPN, "-1", -12, -1, 1, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_INFIX, "2.5", -13, 7, 2, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_INFIX, "10", -14, 120, 1, false, "binomial", 2, CALC_DEGREES, 0},
        {CALC_RPN,   "9",        -2,   9, 1, false, NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "4",        -1,   9, 4, false, NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "0.5",       0,   1, 6, true,  NULL,                  0, CALC_RADIANS, 1},
        {CALC_RPN,   "0.5",       1,   1, 3, true,  NULL,                  0, CALC_RADIANS, 1},
        {CALC_RPN,   "1",         2,   1, 4, true,  NULL,                  0, CALC_RADIANS, 1},
        {CALC_INFIX, "0.5",       0,   1, 6, true,  NULL,                  0, CALC_RADIANS, 1},
        {CALC_INFIX, "0.5",       1,   1, 3, true,  NULL,                  0, CALC_RADIANS, 1},
        {CALC_INFIX, "1",         2,   1, 4, true,  NULL,                  0, CALC_RADIANS, 1},
        {CALC_INFIX, "6",        -3, 120, 1, false, "gamma",               1, CALC_RADIANS, 0},
        {CALC_INFIX, "1,0,0.5,2",-3,   4, 1, false, "hypergeometric_pfq",  4, CALC_RADIANS, 0},
        {CALC_RPN,   "6",        -3, 120, 1, false, "gamma",               1, CALC_RADIANS, 0},
        {CALC_RPN,   "2",        -2,   2, 1, false, NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "10",       -2,  10, 1, false, NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "17",       -3,   4, 1, false, "powmod",              3, CALC_RADIANS, 0},
        {CALC_RPN,   "1",        -2,   1, 1, false, NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "0",        -2,   0, 1, false, NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "0.5",      -2,   1, 2, false, NULL,                  0, CALC_RADIANS, 0},
        {CALC_RPN,   "2",        -3,   4, 1, false, "hypergeometric_pfq",  4, CALC_RADIANS, 0},
        {CALC_INFIX, "0.5", 0, 30, 1, false, NULL, 0, CALC_DEGREES, 1},
        {CALC_RPN, "0.5", 1, 60, 1, false, NULL, 0, CALC_DEGREES, 1},
        {CALC_INFIX, "0.5", 0, 1, 6, true, NULL, 0, CALC_RADIANS, 1},
        {CALC_INFIX, "12,34,56.789", -3, 45296789, 3600000, false, "dms", 3, CALC_DEGREES, 0},
        {CALC_INFIX, "ln(2)", 0, 3, 4, false, NULL, 0, CALC_DEGREES, 2},
        {CALC_INFIX, "ln(2)", 1, 5, 4, false, NULL, 0, CALC_DEGREES, 2},
        {CALC_INFIX, "ln(2)", 2, 3, 5, false, NULL, 0, CALC_DEGREES, 2},
        {CALC_RPN, "ln(2)", 0, 3, 4, false, NULL, 0, CALC_DEGREES, 2},
        {CALC_RPN, "ln(2)", 1, 5, 4, false, NULL, 0, CALC_DEGREES, 2},
        {CALC_RPN, "ln(2)", 2, 3, 5, false, NULL, 0, CALC_DEGREES, 2},
        {CALC_INFIX, "sinh(1)", 0, 1, 1, false, NULL, 0, CALC_DEGREES, 3},
        {CALC_INFIX, "cosh(1)", 1, 1, 1, false, NULL, 0, CALC_DEGREES, 3},
        {CALC_INFIX, "tanh(1)", 2, 1, 1, false, NULL, 0, CALC_DEGREES, 3},
        {CALC_RPN, "sinh(1)", 0, 1, 1, false, NULL, 0, CALC_DEGREES, 3},
        {CALC_RPN, "cosh(1)", 1, 1, 1, false, NULL, 0, CALC_DEGREES, 3},
        {CALC_RPN, "tanh(1)", 2, 1, 1, false, NULL, 0, CALC_DEGREES, 3},
        {CALC_INFIX, "5", -6, 120, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "", -24, 1, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "5", -6, 120, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "3", -6, 6, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "", -6, 720, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "pi/2", -9, 1, 2, true, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "pi/2", -9, 1, 2, true, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "12.5", -4, 25, 2, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_INFIX, "1+1", -2, 2, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "12.5", -4, 25, 2, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_RPN, "0", -2, 0, 1, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_RPN, "", -7, 25, 2, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_RPN, "1+i", -5, 25, 2, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_RPN, "", -4, 25, 2, false, NULL, 0, CALC_DEGREES, 0},
        {CALC_RPN, "1000001", -25, 25, 2, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "1/0", -26, 2, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "2+3", smoke_return, 5, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_INFIX, "7*8", smoke_keypad_enter, 56, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "0.5", smoke_percent, 1, 2, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "5", smoke_factorial, 120, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "2", smoke_plus, 122, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "3", smoke_minus, 119, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "2", smoke_multiply, 238, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "7", smoke_divide, 34, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "2", smoke_power, 1156, 1, false, NULL, 0, CALC_RADIANS, 0},
        {CALC_RPN, "12.5", smoke_return, 25, 2, false, NULL, 0, CALC_RADIANS, 0}
    };
    unsigned count = sizeof steps / sizeof *steps;
    if (window->smoke_phase) {
        unsigned previous = window->smoke_phase - 1;
        int action = steps[previous].key;
        if (completed && action == -21 && !window->smoke_presentation_stage) {
            window->smoke_presentation_stage = 1;
            window->failed = calc_display_presentation(window->display) != CALC_DECIMAL ||
                             strcmp(gtk_button_get_label(GTK_BUTTON(window->fraction)), "Frac") || window->failed;
            g_signal_emit_by_name(window->fraction, "clicked");
            return;
        }
        if (completed && (action == -22 || action == -23) && !window->smoke_presentation_stage &&
            calc_display_presentation(window->display) == CALC_PERCENT) {
            window->smoke_presentation_stage = 1;
            const char *percentage = action == -23 ? "-100%" : "50%";
            window->failed = strcmp(calc_display_text(window->display), percentage) || window->failed;
            g_signal_emit_by_name(action == -22 ? window->inverse_keys[0] : window->factorial, "clicked");
            if (steps[previous].mode == CALC_INFIX) {
                window->failed = window->busy || window->failed;
                if (action == -22)
                    calc_insert(window, "ans)");
                g_signal_emit_by_name(window->enter, "clicked");
            }
            return;
        }
        if (completed && action <= -10 && action >= -14 && calc_display_showing_dms(window->display)) {
            window->failed = strcmp(gtk_button_get_label(GTK_BUTTON(window->dms)), "Dec") || window->failed;
            if (action == -10)
                g_signal_emit_by_name(window->inverse_keys[0], "clicked");
            else if (action == -12)
                g_signal_emit_by_name(window->factorial, "clicked");
            else if (action == -13) {
                calc_key_pressed(NULL, GDK_KEY_plus, 0, 0, window);
                calc_insert(window, "1");
                g_signal_emit_by_name(window->enter, "clicked");
            } else {
                window->failed = !calc_smoke_select_function(window, steps[previous].function,
                                                              steps[previous].arguments) || window->failed;
                if (action == -14) {
                    window->failed = strcmp(calc_display_input(window->display), "binomial(") || window->busy ||
                                     window->failed;
                    calc_insert(window, "ans,3)");
                    g_signal_emit_by_name(window->enter, "clicked");
                }
            }
            if (steps[previous].mode == CALC_INFIX && action != -13 && action != -14) {
                window->failed = window->busy || window->failed;
                if (action != -12)
                    calc_insert(window, "ans)");
                g_signal_emit_by_name(window->enter, "clicked");
            }
            return;
        }
        number_t numerator = steps[previous].pi ? num_const_prec(NUM_PI, 512) :
                             num_create_from_long(steps[previous].numerator);
        number_t denominator = num_create_from_long(steps[previous].denominator);
        number_t expected = num_div(numerator, denominator), actual = calc_result(window->calculator);
        number_t difference = num_sub(actual, expected), error = num_abs(difference);
        number_t tolerance = num_create_from_string("1e-65");
        bool valid = completed == (action != -5 && action != -12 && action != -23 && action != -25 && action != -26) &&
                     num_is_finite(actual) && num_le(error, tolerance);
        if (action <= -15 && action >= -17)
            valid = num_is_exact(actual) && calc_display_presentation(window->display) == CALC_DECIMAL && valid;
        if ((action <= -10 && action >= -14) || action == -22 || action == -23)
            valid = calc_display_presentation(window->display) == CALC_DECIMAL &&
                    !strcmp(gtk_button_get_label(GTK_BUTTON(window->dms)), "° ′ ″") &&
                    !strcmp(gtk_button_get_label(GTK_BUTTON(window->percent)), "%") && valid;
        if (steps[previous].key == -8) {
            unsigned working = calc_guarded_precision(calc_precision(window->calculator));
            number_t constant = num_const_prec(NUM_PI, working);
            valid = num_eq(actual, constant) && num_get_prec_bits(actual) == working &&
                    !*calc_display_input(window->display) && valid;
            num_destroy(&constant);
        }
        if (!completed) {
            string_t *pending = string_new_with(calc_display_input(window->display));
            valid = pending && calc_display_showing_error(window->display) &&
                    *calc_display_text(window->display) && !gtk_widget_get_visible(window->footer) && valid;
            if (action == -5)
                valid = strstr(calc_display_text(window->display), "real decimal") && valid;
            if (action == -25)
                valid = strstr(calc_display_text(window->display), "work limit") && valid;
            valid = calc_key_pressed(NULL, GDK_KEY_Escape, 0, 0, window) &&
                    !calc_display_showing_error(window->display) && pending &&
                    !strcmp(calc_display_input(window->display), string_c_str(pending)) && valid;
            string_free(pending);
        } else if (action == -19 || action == -20 || action == -21 || action == smoke_percent) {
            const char *expected_text = action == -21 ? "⅓" : action == -20 ? "35.5%" : "50%";
            valid = !strcmp(calc_display_text(window->display), expected_text) &&
                    calc_smoke_restore_decimal(window, action == -21 ? window->fraction : window->percent, actual) && valid;
        } else if (steps[previous].key == -4 || steps[previous].key == -9) {
            const char *dms = steps[previous].key == -9 ? "90°00′00″" : "12°30′00″";
            valid = !strcmp(calc_display_text(window->display), dms) &&
                    !strcmp(gtk_button_get_label(GTK_BUTTON(window->dms)), "Dec") && valid;
            valid = calc_smoke_restore_decimal(window, window->dms, actual) && valid;
        } else {
            string_t *text = calc_result_text(window->calculator);
            valid = text && !strcmp(calc_display_text(window->display), string_c_str(text)) && valid;
            string_free(text);
        }
        if (!valid) {
            string_t *actual_text = num_to_string(actual), *expected_text = num_to_string(expected);
            g_printerr("Calculator GUI step %u: actual=%s expected=%s; %s\n", window->smoke_phase,
                       actual_text ? string_c_str(actual_text) : "invalid",
                       expected_text ? string_c_str(expected_text) : "invalid", calc_error(window->calculator));
            string_free(expected_text);
            string_free(actual_text);
        }
        if (action == -25 || action == -26)
            g_print("Calculator error display: %s (%s; pending input and stored value retained)\n",
                    valid ? "passed" : "failed", action == -25 ? "factorial limit" : "undefined division");
        if (action <= smoke_return && action >= smoke_power)
            g_print("Calculator keyboard action %u: %s\n", (unsigned)(smoke_return - action), valid ? "passed" : "failed");
        window->failed = !valid || window->failed;
        num_destroy(&tolerance);
        num_destroy(&error);
        num_destroy(&difference);
        num_destroy(&actual);
        num_destroy(&expected);
        num_destroy(&denominator);
        num_destroy(&numerator);
    }
    if (window->smoke_phase == count) {
        number_t before = calc_result(window->calculator);
        calc_smoke_inverse_labels(window, 0);
        calc_smoke_inverse_labels(window, 3);
        guint previous_icon = 0;
        for (unsigned i = 0; i < calc_skins_count(window->skins); ++i) {
            gtk_drop_down_set_selected(GTK_DROP_DOWN(window->skin), i);
            guint icon = calc_smoke_icon(window, i);
            if (i && icon == previous_icon)
                g_printerr("Calculator GUI skin %u produced the previous icon fingerprint\n", i);
            window->failed = (i && icon == previous_icon) || window->failed;
            previous_icon = icon;
        }
        gtk_drop_down_set_selected(GTK_DROP_DOWN(window->skin), 1);
        gtk_drop_down_set_selected(GTK_DROP_DOWN(window->mode), CALC_RPN);
        calc_smoke_single_display(window);
        gtk_drop_down_set_selected(GTK_DROP_DOWN(window->angles), CALC_DEGREES);
        gtk_drop_down_set_selected(GTK_DROP_DOWN(window->custom_units), 0);
        gtk_spin_button_set_value(GTK_SPIN_BUTTON(window->custom), 1000);
        g_signal_emit_by_name(window->custom_apply, "clicked");
        window->failed = !calc_smoke_precision_wait(window) || window->failed;
        window->failed = calc_precision(window->calculator) != 1000 || window->failed;
        string_t *converted = calc_result_dms_text(window->calculator, 6);
        if (converted)
            calc_display_show_dms(window->display, string_c_str(converted));
        window->failed = !converted || strcmp(calc_display_text(window->display), "12°30′00″") || window->failed;
        string_free(converted);
        number_t after = calc_result(window->calculator);
        window->failed = !num_eq(before, after) ||
                         (!num_is_exact(after) && num_get_prec_bits(after) != calc_guarded_precision(1000)) ||
                         !gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->inverse)) ||
                         !gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->hyperbolic)) || window->failed;
        num_destroy(&after);
        num_destroy(&before);
        g_timeout_add_full(G_PRIORITY_DEFAULT, 400, calc_smoke_capture,
                           g_object_ref(window->window), g_object_unref);
        return;
    }
    unsigned next = window->smoke_phase++;
    window->smoke_presentation_stage = 0;
    calc_smoke_inverse_labels(window, steps[next].trig_mode);
    gtk_drop_down_set_selected(GTK_DROP_DOWN(window->mode), steps[next].mode);
    gtk_drop_down_set_selected(GTK_DROP_DOWN(window->angles), steps[next].angles);
    window->failed = gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->inverse)) !=
                         ((steps[next].trig_mode & CALC_TRIG_INVERSE) != 0) ||
                     gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->hyperbolic)) !=
                         ((steps[next].trig_mode & CALC_TRIG_HYPERBOLIC) != 0) ||
                     window->failed;
    if (steps[next].function && steps[next].key > -10 && steps[next].mode == CALC_INFIX) {
        calc_display_set_input(window->display, "");
        window->failed = !calc_smoke_select_function(window, steps[next].function, steps[next].arguments) ||
                         window->failed;
        calc_insert(window, steps[next].input);
        calc_insert(window, ")");
        g_signal_emit_by_name(window->enter, "clicked");
    } else if (steps[next].key >= 0 && steps[next].mode == CALC_INFIX) {
        calc_display_set_input(window->display, "");
        g_signal_emit_by_name(window->inverse_keys[steps[next].key], "clicked");
        string_t *prefix = fmt_string("{name}(",
                                     FMT(name, calc_keypad_trig(steps[next].trig_mode, steps[next].key)->operation));
        window->failed = strcmp(calc_display_input(window->display), string_c_str(prefix)) ||
                         window->failed;
        string_free(prefix);
        calc_insert(window, steps[next].input);
        calc_insert(window, ")");
        g_signal_emit_by_name(window->enter, "clicked");
    } else {
        if (steps[next].key == -17 || steps[next].key == -19)
            calc_window_show_answer(window);
        else
            calc_display_set_input(window->display, steps[next].input);
        if (steps[next].key == -19 || (steps[next].key == -22 && steps[next].mode == CALC_INFIX)) {
            gtk_widget_grab_focus(calc_display_editor(window->display));
            window->failed = !calc_key_pressed(NULL, GDK_KEY_percent, 0, 0, window) || window->failed;
        } else if (steps[next].key == -20 || steps[next].key == -22 || steps[next].key == -23)
            g_signal_emit_by_name(window->percent, "clicked");
        else if (steps[next].key <= -15 && steps[next].key >= -17) {
            if (steps[next].key == -16 || steps[next].key == -17) {
                gtk_widget_grab_focus(calc_display_editor(window->display));
                window->failed = !calc_key_pressed(NULL, GDK_KEY_slash, 0, GDK_CONTROL_MASK, window) || window->failed;
            } else
                g_signal_emit_by_name(window->fraction, "clicked");
            if (steps[next].key == -17)
                window->failed = strcmp(calc_display_input(window->display), "ans⁄") || window->failed;
            string_t *denominator = fmt_string("{value}", FMT(value, steps[next].arguments));
            calc_insert(window, string_c_str(denominator));
            string_free(denominator);
            g_signal_emit_by_name(window->enter, "clicked");
        } else if (steps[next].key == -8) {
            g_signal_emit_by_name(window->pi, "clicked");
            if (steps[next].mode == CALC_INFIX) {
                window->failed = !strstr(calc_display_input(window->display), "π") ||
                                 strstr(calc_display_input(window->display), "3.14159") || window->failed;
                g_signal_emit_by_name(window->enter, "clicked");
            }
        } else if (steps[next].key == -6 || steps[next].key == -25) {
            g_signal_emit_by_name(window->factorial, "clicked");
            if (steps[next].mode == CALC_INFIX)
                g_signal_emit_by_name(window->enter, "clicked");
        } else if (steps[next].key <= smoke_return && steps[next].key >= smoke_power) {
            gtk_widget_grab_focus(calc_display_editor(window->display));
            guint keyval = keyboard_keys[smoke_return - steps[next].key];
            window->failed = !calc_key_pressed(NULL, keyval, 0, 0, window) || window->failed;
        } else if (steps[next].key == -7)
            calc_key_pressed(NULL, GDK_KEY_plus, 0, 0, window);
        else if (steps[next].key == -4 || steps[next].key == -5 || steps[next].key == -9 ||
                 (steps[next].key <= -10 && steps[next].key >= -14))
            g_signal_emit_by_name(window->dms, "clicked");
        else if (steps[next].function)
            window->failed = !calc_smoke_select_function(window, steps[next].function, steps[next].arguments) ||
                             window->failed;
        else if (steps[next].key >= 0)
            g_signal_emit_by_name(window->inverse_keys[steps[next].key], "clicked");
        else if (steps[next].key == -24)
            window->failed = !calc_key_pressed(NULL, GDK_KEY_z, 0, GDK_CONTROL_MASK, window) || window->failed;
        else if (steps[next].key == -1)
            calc_key_pressed(NULL, GDK_KEY_slash, 0, 0, window);
        else
            g_signal_emit_by_name(window->enter, "clicked");
    }
}

static void calc_mode_key_set(GtkWidget *button, const calc_key_t *key)
{
    gtk_button_set_label(GTK_BUTTON(button), key->label);
    g_object_set_data(G_OBJECT(button), "calc-key", (gpointer)key->operation);
    g_object_set_data(G_OBJECT(button), "calc-kind", GUINT_TO_POINTER(key->kind));
}

static void calc_mode_stack_style(GtkWidget *button, bool rpn)
{
    if (rpn)
        gtk_widget_add_css_class(button, "stack-control");
    else
        gtk_widget_remove_css_class(button, "stack-control");
}

static void calc_mode_keys_changed(calc_window_t *window)
{
    bool rpn = calc_mode(window->calculator) == CALC_RPN;
    static const char *const tips[] = {
        "Rotate the stored RPN stack down: top to bottom",
        "Rotate the stored RPN stack up: bottom to top",
        "Raise Y (the next-to-top operand) to X (the top operand)"
    };
    for (unsigned i = 0; i < 3; ++i) {
        calc_mode_key_set(window->mode_keys[i], calc_keypad_key(i + 3, rpn));
        if (i < 2) {
            gtk_widget_remove_css_class(window->mode_keys[i], rpn ? "digit" : "utility");
            gtk_widget_add_css_class(window->mode_keys[i], rpn ? "utility" : "digit");
            calc_mode_stack_style(window->mode_keys[i], rpn);
        }
        calc_header_tooltip(window->mode_keys[i], rpn ? tips[i] : NULL);
    }
    calc_mode_key_set(window->answer, calc_keypad_answer(rpn));
    calc_mode_stack_style(window->answer, rpn);
    calc_header_tooltip(window->answer, rpn ? "Duplicate the top stored RPN operand" :
                                                   "Reuse the previous numerical answer");
    calc_shortcuts_set_mode(GTK_GRID(window->keypad), rpn);
    calc_chooser_set_rpn(window->functions, rpn);
    calc_inverse_changed(NULL, window);
    calc_help_set_key_mode(window->help, rpn);
}

static void calc_mode_changed(GObject *object, GParamSpec *spec, gpointer data)
{
    (void)spec;
    calc_window_t *window = data;
    if (window->updating || window->busy)
        return;
    unsigned old = (unsigned)calc_mode(window->calculator), next = gtk_drop_down_get_selected(GTK_DROP_DOWN(object));
    string_free(window->drafts[old]);
    window->drafts[old] = string_new_with(calc_display_input(window->display));
    string_free(window->draft_annotations[old]);
    window->draft_annotations[old] = calc_display_annotations(window->display);
    if (!calc_set_mode(window->calculator, (calc_mode_t)next)) {
        window->updating = true;
        gtk_drop_down_set_selected(GTK_DROP_DOWN(object), old);
        window->updating = false;
        calc_window_message(window, calc_error(window->calculator));
        return;
    }
    calc_mode_keys_changed(window);
    calc_display_set_infix(window->display, next == CALC_INFIX);
    if (window->drafts[next] && string_byte_length(window->drafts[next])) {
        calc_display_set_input(window->display, string_c_str(window->drafts[next]));
        calc_display_annotate(window->display, window->draft_annotations[next]);
    } else
        calc_window_show_answer(window);
    calc_window_refresh(window);
    calc_preferences_changed(window);
}

static void calc_angle_settings(calc_window_t *window)
{
    if (window->updating)
        return;
    calc_set_angle_mode(window->calculator, gtk_drop_down_get_selected(GTK_DROP_DOWN(window->angles)));
    if (calc_display_showing_result(window->display) || calc_display_showing_dms(window->display)) {
        calc_window_show_answer(window);
    }
    calc_window_refresh(window);
    calc_preferences_changed(window);
}

static void calc_angles_changed(GObject *object, GParamSpec *spec, gpointer data)
{
    (void)object;
    (void)spec;
    calc_angle_settings(data);
}

static void calc_indicator_clicked(GtkButton *button, gpointer data)
{
    calc_window_t *window = data;
    if (window->busy || window->closed)
        return;
    GtkDropDown *selector = GTK_DROP_DOWN(GTK_WIDGET(button) == window->mode_indicator ? window->mode : window->angles);
    gtk_drop_down_set_selected(selector, gtk_drop_down_get_selected(selector) == 0 ? 1 : 0);
    gtk_widget_grab_focus(calc_display_editor(window->display));
}

static void calc_dms_clicked(GtkButton *button, gpointer data)
{
    (void)button;
    calc_presentation_toggle(data, CALC_DMS);
}

static void calc_settings_closed(GtkPopover *popover, gpointer data)
{
    calc_window_t *window = data;
    GtkWidget *focus = gtk_window_get_focus(GTK_WINDOW(window->window));
    /* Restore editing without taking focus away from another menu or an outside-click target. */
    if (!window->closed && !window->busy && (!focus || focus == window->settings ||
        gtk_widget_is_ancestor(focus, GTK_WIDGET(popover)) || gtk_widget_is_ancestor(focus, window->settings)))
        gtk_widget_grab_focus(calc_display_editor(window->display));
}

static void calc_settings_outside_pressed(GtkGestureClick *gesture, int count, double x, double y, gpointer data)
{
    (void)count;
    calc_window_t *window = data;
    GtkPopover *popover = gtk_menu_button_get_popover(GTK_MENU_BUTTON(window->settings));
    GdkEvent *event = gtk_event_controller_get_current_event(GTK_EVENT_CONTROLLER(gesture));
    if (!gtk_widget_get_visible(GTK_WIDGET(popover)) || !event ||
        gdk_event_get_surface(event) != gtk_native_get_surface(GTK_NATIVE(window->window)))
        return;
    GtkWidget *target = gtk_widget_pick(window->window, x, y, GTK_PICK_DEFAULT);
    /* The cog toggles itself; clicks in other calculator controls dismiss Settings without consuming the click. */
    if (target && target != window->settings && !gtk_widget_is_ancestor(target, window->settings))
        gtk_menu_button_popdown(GTK_MENU_BUTTON(window->settings));
}

static bool calc_window_apply_skin(calc_window_t *window, unsigned index)
{
    bool ok = calc_skin_apply(window->skins, index, window->palette, window->picture);
    string_t *svg = calc_skin_icon_svg(window->skins, index);
    ok = svg && calc_icon_apply(GTK_WINDOW(window->window), GTK_IMAGE(window->app_icon), svg) && ok;
    ok = svg && calc_help_set_icon(window->help, svg) && ok;
    bool isolated = !window->smoke_path || (window->desktop_root && window->desktop_template);
    bool desktop_ok = svg && isolated && calc_desktop_icon_publish(svg, window->desktop_root, window->desktop_template);
    if (!desktop_ok)
        g_printerr("marscalc: could not update the desktop launcher icon\n");
    ok = desktop_ok && ok;
    string_free(svg);
    return ok;
}

static void calc_skin_changed(GObject *object, GParamSpec *spec, gpointer data)
{
    (void)spec;
    calc_window_t *window = data;
    unsigned index = gtk_drop_down_get_selected(GTK_DROP_DOWN(object));
    if (!calc_window_apply_skin(window, index))
        window->failed = true;
    calc_preferences_changed(window);
}

static void calc_custom_show_bits(calc_window_t *window, unsigned bits)
{
    window->custom_bits = bits;
    window->custom_digits = mars_precision_digits(bits);
    bool updating = window->updating;
    window->updating = true;
    gtk_spin_button_set_value(GTK_SPIN_BUTTON(window->custom),
                              window->custom_unit ? window->custom_digits : window->custom_bits);
    window->updating = updating;
}

static void calc_custom_value_changed(GtkSpinButton *spin, gpointer data)
{
    calc_window_t *window = data;
    if (window->updating)
        return;
    double value = gtk_spin_button_get_value(spin);
    window->custom_bits = mars_precision_bits(value, window->custom_unit);
    window->custom_digits = window->custom_unit ? (unsigned)value :
                            window->custom_bits ? mars_precision_digits(window->custom_bits) : 0;
}

static void calc_custom_units_changed(GObject *object, GParamSpec *spec, gpointer data)
{
    (void)spec;
    calc_window_t *window = data;
    if (window->updating)
        return;
    gtk_spin_button_update(GTK_SPIN_BUTTON(window->custom));
    unsigned next = gtk_drop_down_get_selected(GTK_DROP_DOWN(object));
    unsigned value = next ? window->custom_digits : window->custom_bits;
    window->updating = true;
    if (!window->custom_bits || !value) {
        gtk_drop_down_set_selected(GTK_DROP_DOWN(object), window->custom_unit);
        calc_window_message(window, "Enter a valid precision before changing units");
    } else {
        window->custom_unit = next;
        gtk_spin_button_set_value(GTK_SPIN_BUTTON(window->custom), value);
    }
    window->updating = false;
}

static string_t *calc_precision_entry(calc_window_t *window, unsigned bits)
{
    if (!calc_display_editing(window->display))
        return NULL;
    size_t saved = num_get_default_prec_bits();
    num_set_default_prec_bits(calc_guarded_precision(calc_precision(window->calculator)));
    /* Literal parsing never evaluates functions, unfinished expressions or rand(). */
    number_t value = num_create_from_string(calc_display_input(window->display));
    num_set_default_prec_bits(saved);
    string_t *text = NULL;
    if (num_is_finite(value) && !num_is_exact(value) && num_get_prec_bits(value) > calc_guarded_precision(bits) &&
        num_set_prec_bits(&value, calc_guarded_precision(bits)) == 0)
        text = calc_value_text(value, bits);
    num_destroy(&value);
    return text;
}

static bool calc_precision_apply(calc_window_t *window, unsigned bits)
{
    if (window->busy || window->closed || !calc_guarded_precision(bits))
        return false;
    if (window->precision_source) {
        g_source_remove(window->precision_source);
        window->precision_source = 0;
    }
    window->requested_bits = bits;
    if (bits == calc_precision(window->calculator)) {
        calc_precision_controls_sync(window);
        return true;
    }
    calc_start(window, CALC_JOB_PRECISION, "");
    return window->busy;
}

static void calc_precision_controls_sync(calc_window_t *window)
{
    unsigned bits = calc_precision(window->calculator);
    window->updating = true;
    calc_settings_precision_sync(GTK_RANGE(window->precision), bits);
    if (window->custom_bits != bits)
        calc_custom_show_bits(window, bits);
    window->updating = false;
}

static gboolean calc_precision_elapsed(gpointer data)
{
    calc_window_t *window = data;
    window->precision_source = 0;
    if (!calc_precision_apply(window, window->requested_bits))
        calc_precision_controls_sync(window);
    return G_SOURCE_REMOVE;
}

static void calc_precision_pending_clear(calc_window_t *window)
{
    if (window->precision_source) {
        g_source_remove(window->precision_source);
        window->precision_source = 0;
    }
}

static bool calc_precision_pending_flush(calc_window_t *window)
{
    if (!window->precision_source)
        return false;
    unsigned bits = window->requested_bits;
    calc_precision_pending_clear(window);
    calc_precision_apply(window, bits);
    return true;
}

static void calc_precision_changed(GtkRange *range, gpointer data)
{
    calc_window_t *window = data;
    if (!window->updating) {
        window->requested_bits = mars_precision_slider_bits(gtk_range_get_value(range));
        calc_precision_pending_clear(window);
        window->precision_source = g_timeout_add(150, calc_precision_elapsed, window);
    }
}

static void calc_custom_apply(GtkButton *button, gpointer data)
{
    (void)button;
    calc_window_t *window = data;
    gtk_spin_button_update(GTK_SPIN_BUTTON(window->custom));
    unsigned bits = window->custom_bits;
    if (!bits) {
        calc_window_message(window, "Custom precision must be 53–262144 bits or 17–78913 digits");
        return;
    }
    calc_precision_apply(window, bits);
}

static void calc_precision_step_clicked(GtkButton *button, gpointer data)
{
    calc_window_t *window = data;
    if (window->busy || window->closed)
        return;
    int direction = GTK_WIDGET(button) == window->precision_more || GTK_WIDGET(button) == window->answer_more ? 1 : -1;
    unsigned bits = window->precision_source ? window->requested_bits : calc_precision(window->calculator);
    if (direction > 0 && bits >= 6656)
        return;
    calc_precision_apply(window, mars_precision_step(bits, direction));
}

static void calc_stack_refresh(calc_window_t *window)
{
    if (!gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->stack_toggle))) {
        calc_display_hide_stack(window->display);
        return;
    }
    if (!calc_display_show_stack(window->display, window->calculator))
        calc_window_message(window, "Cannot display the stack");
}

static void calc_stack_changed(GtkToggleButton *button, gpointer data)
{
    (void)button;
    calc_window_t *window = data;
    calc_stack_refresh(window);
    calc_session_schedule(window);
    gtk_widget_grab_focus(calc_display_editor(window->display));
}

static gboolean calc_preferences_flush(gpointer data)
{
    calc_window_t *window = data;
    window->preferences_source = 0;
    if (window->preferences_enabled && window->preferences_dirty) {
        bool ok = window->preferences_path && calc_preferences_save(window->preferences_path, &window->preferences);
        window->preferences_failed = !ok;
        window->preferences_dirty = !ok;
        if (!ok)
            g_printerr("marscalc: could not save calculator preferences\n");
        if (!window->closed)
            calc_window_refresh(window);
    }
    return G_SOURCE_REMOVE;
}

static void calc_preferences_changed(calc_window_t *window)
{
    calc_session_schedule(window);
    if (!window->preferences_enabled || window->updating)
        return;
    window->preferences.mode = calc_mode(window->calculator);
    window->preferences.precision = calc_precision(window->calculator);
    window->preferences.skin = gtk_drop_down_get_selected(GTK_DROP_DOWN(window->skin));
    window->preferences.angles = calc_angle_mode(window->calculator);
    window->preferences.sound = gtk_switch_get_active(GTK_SWITCH(window->sound_switch));
    window->preferences_dirty = true;
    if (!window->preferences_source)
        window->preferences_source = g_timeout_add(250, calc_preferences_flush, window);
}

static void calc_sound_changed(GObject *object, GParamSpec *spec, gpointer data)
{
    (void)spec;
    calc_window_t *window = data;
    calc_sound_set_enabled(window->sound, gtk_switch_get_active(GTK_SWITCH(object)));
    calc_preferences_changed(window);
}

static string_t *calc_copy_text(calc_window_t *window)
{
    string_t *text = calc_display_showing_result(window->display) ? calc_result_input_text(window->calculator) :
                     calc_display_showing_error(window->display) ? string_new_with(calc_display_text(window->display)) :
                                                                  calc_display_source(window->display);
    if (!text)
        text = string_new_with(calc_display_text(window->display));
    return text;
}

static void calc_copy(GtkButton *button, gpointer data)
{
    (void)button;
    calc_window_t *window = data;
    string_t *text = calc_copy_snapshot(window);
    if (text)
        gdk_clipboard_set_text(gtk_widget_get_clipboard(window->window), string_c_str(text));
    string_free(text);
}

static string_t *calc_copy_snapshot(calc_window_t *window)
{
    /* Numerical precision is process-wide: a running worker must not race clipboard formatting. */
    return window->busy_copy ? string_clone(window->busy_copy) : calc_copy_text(window);
}

static void calc_cancel(GtkButton *button, gpointer data)
{
    (void)button;
    calc_window_t *window = data;
    computation_cancel(window->control);
}

static void calc_answer_refresh(calc_window_t *window)
{
    if (!window->answer_window || window->closed) return;
    unsigned bits = calc_precision(window->calculator);
    string_t *precision = fmt_string("{digits} d", FMT(digits, mars_precision_digits(bits)));
    gtk_label_set_text(GTK_LABEL(window->answer_precision), precision ? string_c_str(precision) : "");
    string_free(precision);
    gtk_widget_set_sensitive(window->answer_less, !window->busy && bits > 53);
    gtk_widget_set_sensitive(window->answer_more, !window->busy && bits < 6656);
    gtk_widget_set_visible(window->answer_cancel, window->busy && window->cancel_ready);
    gtk_label_set_text(GTK_LABEL(window->answer_text), calc_display_text(window->display));
}

static void calc_answer_resize(GdkSurface *surface, int width, int height, gpointer data)
{
    (void)surface;
    calc_window_t *window = g_object_get_data(G_OBJECT(data), "calc-window");
    if (window && window->answer_window && gtk_widget_get_visible(window->answer_window))
        gtk_window_set_default_size(GTK_WINDOW(window->answer_window), width, height);
}

static void calc_answer_close(GtkButton *button, gpointer data)
{
    (void)button;
    calc_window_t *window = data;
    gtk_widget_set_visible(window->answer_window, false);
    gtk_window_present(GTK_WINDOW(window->window));
}

static void calc_answer_expand(GtkButton *button, gpointer data)
{
    (void)button;
    calc_window_t *window = data;
    if (!window->phone || window->closed) return;
    gtk_menu_button_popdown(GTK_MENU_BUTTON(window->settings));
    calc_chooser_dismiss(window->functions);
    GdkSurface *surface = gtk_native_get_surface(GTK_NATIVE(window->window));
    if (!window->answer_window) {
        window->answer_window = gtk_application_window_new(window->application);
        g_object_add_weak_pointer(G_OBJECT(window->answer_window), (gpointer *)&window->answer_window);
        gtk_window_set_title(GTK_WINDOW(window->answer_window), "Ans");
        gtk_window_set_transient_for(GTK_WINDOW(window->answer_window), GTK_WINDOW(window->window));
        gtk_window_set_destroy_with_parent(GTK_WINDOW(window->answer_window), true);
        gtk_window_set_hide_on_close(GTK_WINDOW(window->answer_window), true);
        gtk_window_set_modal(GTK_WINDOW(window->answer_window), true);
        gtk_window_set_decorated(GTK_WINDOW(window->answer_window), false);
        gtk_widget_add_css_class(window->answer_window, "calculator");
        gtk_widget_add_css_class(window->answer_window, "phone");
        gtk_widget_add_css_class(window->answer_window, "expanded-answer");
        GtkWidget *body = gtk_box_new(GTK_ORIENTATION_VERTICAL, 4);
        gtk_widget_add_css_class(body, "content");
        gtk_window_set_child(GTK_WINDOW(window->answer_window), body);
        GtkWidget *bar = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
        gtk_box_append(GTK_BOX(body), bar);
        GtkWidget *title = gtk_label_new("Ans");
        gtk_widget_set_hexpand(title, true);
        gtk_label_set_xalign(GTK_LABEL(title), 0);
        gtk_box_append(GTK_BOX(bar), title);
        window->answer_less = calc_header_indicator_new("−", true);
        window->answer_more = calc_header_indicator_new("+", true);
        window->answer_precision = gtk_label_new("");
        gtk_widget_add_css_class(window->answer_precision, "expanded-precision");
        gtk_widget_add_css_class(window->answer_more, "expanded-precision-more");
        GtkWidget *steps[] = {window->answer_less, window->answer_more};
        const char *descriptions[] = {"Decrease working precision", "Increase working precision"};
        for (unsigned i = 0; i < G_N_ELEMENTS(steps); ++i) {
            g_signal_connect(steps[i], "clicked", G_CALLBACK(calc_precision_step_clicked), window);
            gtk_accessible_update_property(GTK_ACCESSIBLE(steps[i]), GTK_ACCESSIBLE_PROPERTY_LABEL, descriptions[i], -1);
        }
        gtk_box_append(GTK_BOX(bar), window->answer_less);
        gtk_box_append(GTK_BOX(bar), window->answer_precision);
        gtk_box_append(GTK_BOX(bar), window->answer_more);
        window->answer_cancel = gtk_button_new_with_label("Cancel");
        g_signal_connect(window->answer_cancel, "clicked", G_CALLBACK(calc_cancel), window);
        gtk_box_append(GTK_BOX(bar), window->answer_cancel);
        GtkWidget *close = gtk_button_new_from_icon_name("view-restore-symbolic");
        gtk_widget_add_css_class(close, "answer-restore");
        gtk_accessible_update_property(GTK_ACCESSIBLE(close), GTK_ACCESSIBLE_PROPERTY_LABEL, "Back to calculator", -1);
        g_signal_connect(close, "clicked", G_CALLBACK(calc_answer_close), window);
        gtk_box_append(GTK_BOX(bar), close);
        window->answer_scroll = gtk_scrolled_window_new();
        gtk_widget_set_vexpand(window->answer_scroll, true);
        gtk_widget_add_css_class(window->answer_scroll, "expanded-answer-area");
        gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(window->answer_scroll), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
        gtk_box_append(GTK_BOX(body), window->answer_scroll);
        window->answer_text = gtk_label_new("");
        gtk_label_set_wrap(GTK_LABEL(window->answer_text), true);
        gtk_label_set_wrap_mode(GTK_LABEL(window->answer_text), PANGO_WRAP_CHAR);
        gtk_label_set_xalign(GTK_LABEL(window->answer_text), 0);
        gtk_widget_set_valign(window->answer_text, GTK_ALIGN_START);
        gtk_widget_add_css_class(window->answer_text, "expanded-answer-text");
        gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(window->answer_scroll), window->answer_text);
        g_signal_connect_object(surface, "layout", G_CALLBACK(calc_answer_resize), G_OBJECT(window->window), 0);
    }
    calc_answer_refresh(window);
    gtk_window_set_default_size(GTK_WINDOW(window->answer_window), gdk_surface_get_width(surface),
                                 gdk_surface_get_height(surface));
    gtk_window_present(GTK_WINDOW(window->answer_window));
}

static bool calc_session_store(calc_window_t *window)
{
    if (!window->session_path)
        return true;
    calc_session_view_t view = {0};
    bool ok = calc_display_capture_session(window->display, &view);
    view.inverse = gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->inverse));
    view.hyperbolic = gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->hyperbolic));
    for (unsigned i = 0; i < 2; ++i) {
        view.drafts[i] = window->drafts[i] ? string_clone(window->drafts[i]) : string_new();
        view.draft_annotations[i] = window->draft_annotations[i] ? string_clone(window->draft_annotations[i]) : string_new();
        ok = view.drafts[i] && view.draft_annotations[i] && ok;
    }
    ok = ok && calc_session_save(window->session_path, window->calculator, &view);
    calc_session_view_clear(&view);
    return ok;
}

static gboolean calc_session_elapsed(gpointer data)
{
    calc_window_t *window = data;
    window->session_source = 0;
    if (window->busy || window->precision_source) {
        calc_session_schedule(window);
        return G_SOURCE_REMOVE;
    }
    if (!calc_session_store(window))
        g_printerr("marscalc: could not save the current calculation\n");
    return G_SOURCE_REMOVE;
}

static void calc_session_schedule(calc_window_t *window)
{
    if (!window->session_ready || !window->session_path || window->closed || window->updating)
        return;
    if (window->session_source)
        g_source_remove(window->session_source);
    window->session_source = g_timeout_add(1000, calc_session_elapsed, window);
}

static gboolean calc_close(GtkWindow *widget, gpointer data)
{
    calc_window_t *window = data;
    calc_precision_pending_flush(window);
    if (window->busy) {
        window->close_requested = true;
        calc_cancel_delay_clear(window);
        computation_cancel(window->control);
        gtk_widget_set_visible(window->window, false);
        return true;
    }
    if (!calc_session_store(window)) {
        calc_window_message(window, "Could not save the calculation. Check the configuration directory, then close again.");
        gtk_window_present(widget);
        return true;
    }
    int width, height;
    gtk_window_get_default_size(widget, &width, &height);
    if (window->preferences_enabled && width > 0 && height > 0 &&
        width <= CALC_WINDOW_SIZE_LIMIT && height <= CALC_WINDOW_SIZE_LIMIT) {
        window->preferences.width = (unsigned)width;
        window->preferences.height = (unsigned)height;
        window->preferences_dirty = true;
    }
    window->closed = true;
    if (window->session_source) {
        g_source_remove(window->session_source);
        window->session_source = 0;
    }
    calc_cancel_delay_clear(window);
    if (window->preferences_source) {
        g_source_remove(window->preferences_source);
        window->preferences_source = 0;
    }
    calc_preferences_flush(window);
    computation_cancel(window->control);
    calc_help_free(window->help);
    window->help = NULL;
    return false;
}

static void calc_window_free(gpointer data)
{
    calc_window_t *window = data;
    if (window->answer_window) {
        g_object_remove_weak_pointer(G_OBJECT(window->answer_window), (gpointer *)&window->answer_window);
        gtk_window_destroy(GTK_WINDOW(window->answer_window));
    }
    calc_cancel_delay_clear(window);
    calc_precision_pending_clear(window);
    if (window->session_source)
        g_source_remove(window->session_source);
    if (window->preferences_source)
        g_source_remove(window->preferences_source);
    g_signal_handlers_disconnect_by_data(gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(window->display))),
                                         window);
    calc_display_free(window->display);
    calc_help_free(window->help);
    calc_free(window->calculator);
    calc_skins_free(window->skins);
    string_free(window->drafts[0]);
    string_free(window->drafts[1]);
    string_free(window->draft_annotations[0]);
    string_free(window->draft_annotations[1]);
    string_free(window->busy_copy);
    string_free(window->preferences_path);
    string_free(window->session_path);
    string_free(window->desktop_root);
    string_free(window->desktop_template);
    gtk_style_context_remove_provider_for_display(window->native_display, GTK_STYLE_PROVIDER(window->style));
    gtk_style_context_remove_provider_for_display(window->native_display, GTK_STYLE_PROVIDER(window->palette));
    g_object_unref(window->style);
    g_object_unref(window->palette);
    g_object_unref(window->native_display);
    g_free(window);
}

static GtkWidget *calc_button(calc_window_t *window, const char *label, const char *key, unsigned kind)
{
    GtkWidget *button = gtk_button_new_with_label(label);
    gtk_widget_add_css_class(button, "key");
    bool numeric = kind == CALC_KEY_INPUT && key[0] && !key[1] &&
                   ((key[0] >= '0' && key[0] <= '9') || key[0] == '.');
    if (numeric || !strcmp(key, "neg"))
        gtk_widget_add_css_class(button, "numeric");
    g_object_set_data(G_OBJECT(button), "calc-key", (gpointer)key);
    g_object_set_data(G_OBJECT(button), "calc-kind", GUINT_TO_POINTER(kind));
    g_signal_connect(button, "clicked", G_CALLBACK(calc_key_clicked), window);
    gtk_widget_set_hexpand(button, true);
    return button;
}

static bool calc_smoke_image(GtkWidget *widget, const char *path)
{
    GdkPaintable *paintable = gtk_widget_paintable_new(widget);
    GtkSnapshot *snapshot = gtk_snapshot_new();
    gdk_paintable_snapshot(paintable, snapshot, gtk_widget_get_width(widget), gtk_widget_get_height(widget));
    GskRenderNode *node = gtk_snapshot_free_to_node(snapshot);
    GtkNative *native = gtk_widget_get_native(widget);
    GskRenderer *renderer = native ? gtk_native_get_renderer(native) : NULL;
    GdkTexture *texture = node && renderer ? gsk_renderer_render_texture(renderer, node, NULL) : NULL;
    bool saved = texture && gdk_texture_save_to_png(texture, path);
    g_clear_object(&texture);
    if (node)
        gsk_render_node_unref(node);
    g_object_unref(paintable);
    return saved;
}

static bool calc_smoke_precision_wait(calc_window_t *window)
{
    const char *path = window->smoke_path;
    window->smoke_path = NULL;
    gint64 deadline = g_get_monotonic_time() + 15000000;
    while ((window->busy || window->precision_source) && g_get_monotonic_time() < deadline) {
        while (g_main_context_iteration(NULL, false)) {}
        g_usleep(1000);
    }
    window->smoke_path = path;
    return !window->busy && !window->precision_source;
}

static bool calc_smoke_precision_steps(calc_window_t *window)
{
    static const struct { unsigned before, after; bool more; } cases[] = {
        {    53,     53, false},
        {    53,    106, true },
        {   106,    192, true },
        {   192,    256, true },
        {   256,    320, true },
        {   320,    256, false},
        {   167,    192, true },
        {   167,    106, false},
        {  1000,   1024, true },
        {  1000,    960, false},
        {  6656,   6656, true },
        {  6656,   6592, false},
        {  6657,   6657, true },
        {  8192,   6656, false},
        {262144, 262144, true },
        {262144,   6656, false}
    };
    bool ok = true;
    for (unsigned i = 0; i < G_N_ELEMENTS(cases); ++i) {
        bool ready = calc_precision_apply(window, cases[i].before) && calc_smoke_precision_wait(window);
        bool limits = gtk_widget_get_sensitive(window->precision_more) == (cases[i].before < 6656) &&
                      gtk_widget_get_sensitive(window->precision_less) == (cases[i].before > 53);
        g_signal_emit_by_name(cases[i].more ? window->precision_more : window->precision_less, "clicked");
        bool valid = ready && limits && calc_smoke_precision_wait(window) &&
                     calc_precision(window->calculator) == cases[i].after &&
                     gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(window->custom)) == (int)cases[i].after;
        if (!valid)
            g_printerr("Header precision case %u: %u -> %u; expected %u\n", i, cases[i].before,
                       calc_precision(window->calculator), cases[i].after);
        ok = valid && ok;
    }
    ok = calc_precision_apply(window, 256) && calc_smoke_precision_wait(window) && ok;
    gtk_range_set_value(GTK_RANGE(window->precision), 320);
    g_signal_emit_by_name(window->precision_more, "clicked");
    ok = calc_smoke_precision_wait(window) && calc_precision(window->calculator) == 384 && ok;
    window->busy = true;
    calc_window_busy_controls(window);
    g_signal_emit_by_name(window->precision_less, "clicked");
    ok = !gtk_widget_get_sensitive(window->precision_more) && !gtk_widget_get_sensitive(window->precision_less) &&
         calc_precision(window->calculator) == 384 && ok;
    window->busy = false;
    calc_window_busy_controls(window);
    g_print("Calculator header precision steps: %s (custom values, limits, pending slider and busy guard)\n",
            ok ? "passed" : "failed");
    return ok;
}

static bool calc_smoke_precision_units(calc_window_t *window)
{
    calc_t *live = window->calculator, *fixture = calc_new();
    calc_session_view_t view = {0};
    bool ready = fixture && calc_display_capture_session(window->display, &view) &&
                 calc_set_mode(fixture, calc_mode(live)) && calc_set_angle_mode(fixture, calc_angle_mode(live)) &&
                 calc_set_precision(fixture, calc_precision(live)) &&
                 calc_enter(fixture, "12.5");
    if (!ready) {
        calc_session_view_clear(&view);
        calc_free(fixture);
        return false;
    }
    window->calculator = fixture;
    number_t before = calc_result(window->calculator);
    size_t stored_bits = num_get_prec_bits(before), depth = calc_depth(window->calculator);
    gtk_drop_down_set_selected(GTK_DROP_DOWN(window->custom_units), 0);
    gtk_range_set_value(GTK_RANGE(window->precision), mars_precision_slider_position(256));
    bool ok = calc_smoke_precision_wait(window) && calc_precision(window->calculator) == 256 &&
              gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(window->custom)) == 256;
    static const struct { unsigned units, edit, shown, bits; bool apply; } steps[] = {
        {1,      0,     78,    256, false},
        {0,      0,    256,    256, false},
        {1,      0,     78,    256, true },
        {0,      0,    256,    256, false},
        {1,    512,    155,    256, false},
        {0,      0,    512,    256, false},
        {1,      0,    155,    512, true },
        {0,    100,    332,    512, false},
        {1,      0,    100,    332, true },
        {0,      0,    332,    332, false},
        {1,      0,    100,    332, false},
        {1,     24,     24,     79, true },
        {0,      0,     79,     79, false},
        {1,     53,     17,     53, true },
        {0,      0,     53,     53, false},
        {1, 262144,  78914, 262144, true },
        {0,      0, 262144, 262144, false},
        {1,      0,  78914, 262144, true },
        {0,      0, 262144, 262144, false}
    };
    for (unsigned i = 0; i < sizeof steps / sizeof *steps; ++i) {
        if (steps[i].edit)
            gtk_spin_button_set_value(GTK_SPIN_BUTTON(window->custom), steps[i].edit);
        gtk_drop_down_set_selected(GTK_DROP_DOWN(window->custom_units), steps[i].units);
        if (steps[i].apply)
            g_signal_emit_by_name(window->custom_apply, "clicked");
        bool valid = calc_smoke_precision_wait(window) &&
                     gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(window->custom)) == (int)steps[i].shown &&
                     calc_precision(window->calculator) == steps[i].bits;
        if (steps[i].bits == 79)
            valid = !strcmp(gtk_label_get_text(GTK_LABEL(window->precision_label)), "24 dig. / 79 bits") && valid;
        if (!valid)
            g_printerr("Precision unit case %u: displayed %.0f; working %u bits\n", i,
                        gtk_spin_button_get_value(GTK_SPIN_BUTTON(window->custom)), calc_precision(window->calculator));
        ok = valid && ok;
    }
    gtk_editable_set_text(GTK_EDITABLE(window->custom), "512");
    gtk_drop_down_set_selected(GTK_DROP_DOWN(window->custom_units), 1);
    ok = gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(window->custom)) == 155 &&
         calc_precision(window->calculator) == 262144 && ok;
    gtk_drop_down_set_selected(GTK_DROP_DOWN(window->custom_units), 0);
    g_signal_emit_by_name(window->custom_apply, "clicked");
    ok = calc_smoke_precision_wait(window) && calc_precision(window->calculator) == 512 && ok;
    gtk_spin_button_set_value(GTK_SPIN_BUTTON(window->custom), 17);
    gtk_drop_down_set_selected(GTK_DROP_DOWN(window->custom_units), 1);
    ok = !gtk_drop_down_get_selected(GTK_DROP_DOWN(window->custom_units)) &&
         gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(window->custom)) == 17 &&
         calc_precision(window->calculator) == 512 && ok;
    gtk_spin_button_set_value(GTK_SPIN_BUTTON(window->custom), 1000);
    g_signal_emit_by_name(window->custom_apply, "clicked");
    ok = calc_smoke_precision_wait(window) && ok;
    number_t after = calc_result(window->calculator);
    size_t after_bits = num_get_prec_bits(after);
    size_t retained_bits = num_is_exact(before) ? stored_bits : calc_guarded_precision(1000);
    if (!num_eq(before, after) || after_bits != retained_bits ||
        calc_depth(window->calculator) != depth)
        g_printerr("Precision retained value: equal=%d; precision=%zu -> %zu; depth=%zu -> %zu\n",
                    num_eq(before, after), stored_bits, after_bits, depth, calc_depth(window->calculator));
    ok = num_eq(before, after) && after_bits == retained_bits &&
         calc_depth(window->calculator) == depth && ok;
    num_destroy(&after);
    num_destroy(&before);
    ok = calc_smoke_precision_steps(window) && ok;
    fixture = window->calculator;
    window->calculator = live;
    calc_precision_controls_sync(window);
    ok = calc_display_restore_session(window->display, live, &view) && ok;
    calc_session_view_clear(&view);
    calc_free(fixture);
    calc_window_refresh(window);
    g_print("Calculator precision units: %s (round trips, pending edits and bounds)\n", ok ? "passed" : "failed");
    return ok;
}

static bool calc_smoke_precision_display(calc_window_t *window)
{
    calc_t *live = window->calculator, *fixture = calc_new();
    bool editing = calc_display_editing(window->display);
    calc_presentation_t view = calc_display_presentation(window->display);
    string_t *saved = string_new_with(calc_display_text(window->display));
    bool ok = saved && fixture && calc_set_mode(fixture, CALC_RPN);
    if (ok) {
        window->calculator = fixture;
        for (unsigned i = 0; i < 4; ++i) {
            bool valid = calc_set_precision(fixture, 512) && calc_enter(fixture, "sqrt(2)");
            calc_window_show_answer(window);
            if (i == 1) {
                string_t *text = calc_result_present(fixture, CALC_PERCENT);
                valid = text && valid;
                if (text)
                    calc_display_show_presentation(window->display, string_c_str(text), CALC_PERCENT);
                string_free(text);
            } else if (i == 2)
                gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), true);
            else if (i == 3)
                calc_display_set_input(window->display, "1.23456789012345678901234567890123456789");
            if (i == 0) {
                window->updating = true;
                gtk_range_set_value(GTK_RANGE(window->precision), 106);
                window->updating = false;
                gtk_range_set_value(GTK_RANGE(window->precision), 53);
            } else {
                gtk_spin_button_set_value(GTK_SPIN_BUTTON(window->custom), 53);
                g_signal_emit_by_name(window->custom_apply, "clicked");
            }
            valid = calc_smoke_precision_wait(window) && valid;
            fixture = window->calculator;
            number_t value = calc_result(fixture), x = calc_stack_value(fixture, calc_depth(fixture) - 1);
            valid = num_get_prec_bits(value) == calc_guarded_precision(53) && num_eq(value, x) && valid;
            if (i == 2) {
                valid = calc_display_showing_stack(window->display) && valid;
                gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), false);
            }
            string_t *expected = i == 3 ? NULL : calc_result_present(fixture, i == 1 ? CALC_PERCENT : CALC_DECIMAL);
            if (i == 3) {
                size_t previous = num_get_default_prec_bits();
                num_set_default_prec_bits(calc_guarded_precision(53));
                number_t literal = num_create_from_string("1.23456789012345678901234567890123456789");
                expected = calc_value_text(literal, 53);
                num_destroy(&literal);
                num_set_default_prec_bits(previous);
            }
            valid = expected && !strcmp(calc_display_text(window->display), string_c_str(expected)) && valid;
            string_free(expected);
            num_destroy(&x);
            num_destroy(&value);
            if (i < 3) {
                if (i == 2)
                    gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), true);
                valid = calc_precision_apply(window, 256) && calc_smoke_precision_wait(window) && valid;
                fixture = window->calculator;
                value = calc_result(fixture);
                valid = num_get_prec_bits(value) == calc_guarded_precision(256) && valid;
                num_destroy(&value);
                if (i == 2) {
                    valid = calc_display_showing_stack(window->display) && valid;
                    gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), false);
                }
                expected = calc_result_present(fixture, i == 1 ? CALC_PERCENT : CALC_DECIMAL);
                valid = expected && !strcmp(calc_display_text(window->display), string_c_str(expected)) && valid;
                string_free(expected);
            }
            ok = valid && ok;
        }
        calc_display_set_input(window->display, "rand()+");
        ok = calc_set_precision(fixture, 512) && calc_precision_apply(window, 53) &&
             calc_smoke_precision_wait(window) &&
             !strcmp(calc_display_input(window->display), "rand()+") && ok;
        fixture = window->calculator;
        window->calculator = live;
    }
    if (saved) {
        if (editing)
            calc_display_set_input(window->display, string_c_str(saved));
        else
            calc_display_show_presentation(window->display, string_c_str(saved), view);
    }
    window->updating = true;
    calc_settings_precision_sync(GTK_RANGE(window->precision), calc_precision(live));
    window->updating = false;
    calc_custom_show_bits(window, calc_precision(live));
    calc_window_refresh(window);
    string_free(saved);
    calc_free(fixture);
    g_print("Calculator precision display: %s (slider, Apply, percentage, stack and pending literal)\n",
            ok ? "passed" : "failed");
    return ok;
}

static bool calc_smoke_exponent_entry(calc_window_t *window)
{
    calc_mode_t saved_mode = calc_mode(window->calculator);
    size_t depth = calc_depth(window->calculator);
    bool ok = true;
    for (unsigned mode = CALC_INFIX; mode <= CALC_RPN; ++mode) {
        ok = calc_set_mode(window->calculator, mode) && ok;
        calc_display_set_infix(window->display, mode == CALC_INFIX);
        calc_display_set_input(window->display, "1");
        g_signal_emit_by_name(window->exponent, "clicked");
        ok = !strcmp(calc_display_input(window->display), "1e") && ok;
        ok = calc_display_insert(window->display, "122") && ok;
        g_signal_emit_by_name(window->negate, "clicked");
        ok = !strcmp(calc_display_input(window->display), "1e-122") &&
             !window->busy && calc_depth(window->calculator) == depth && ok;
        g_signal_emit_by_name(window->negate, "clicked");
        ok = !strcmp(calc_display_input(window->display), "1e122") && ok;
    }
    static const struct { const char *input, *expected; } signs[] = {
        {"1E+122", "1E-122"}, {"-2.5e", "-2.5e-"}, {"π+1e-122", "π+1e122"}
    };
    for (size_t i = 0; i < sizeof signs / sizeof *signs; ++i) {
        calc_display_set_input(window->display, signs[i].input);
        ok = calc_display_toggle_exponent_sign(window->display) &&
             !strcmp(calc_display_input(window->display), signs[i].expected) && ok;
    }
    calc_display_set_input(window->display, "2+1e122*3");
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(window->display)));
    GtkTextIter at;
    gtk_text_buffer_get_iter_at_offset(buffer, &at, 7);
    gtk_text_buffer_place_cursor(buffer, &at);
    ok = calc_display_toggle_exponent_sign(window->display) &&
         !strcmp(calc_display_input(window->display), "2+1e-122*3") && ok;
    static const char *const rejected[] = {"e", "rate1", "1e2", ".", "1.2.3"};
    for (size_t i = 0; i < sizeof rejected / sizeof *rejected; ++i) {
        calc_display_set_input(window->display, rejected[i]);
        ok = !calc_display_insert_exponent(window->display) &&
             !strcmp(calc_display_input(window->display), rejected[i]) && ok;
    }
    calc_display_set_input(window->display, "");
    ok = calc_display_insert_exponent(window->display) &&
         !strcmp(calc_display_input(window->display), "1e") && ok;
    ok = calc_set_mode(window->calculator, saved_mode) && ok;
    calc_display_set_infix(window->display, saved_mode == CALC_INFIX);
    calc_display_set_input(window->display, "17+4");
    g_print("Calculator EE entry: %s (Infix, RPN, exponent signs and cursor edits)\n", ok ? "passed" : "failed");
    return ok;
}

static bool calc_smoke_mode_keys(calc_window_t *window)
{
    unsigned saved = gtk_drop_down_get_selected(GTK_DROP_DOWN(window->mode));
    size_t depth = calc_depth(window->calculator);
    number_t before = calc_result(window->calculator);
    bool ok = true;
    GtkWidget *buttons[] = {window->mode_keys[0], window->mode_keys[1], window->mode_keys[2], window->answer};
    for (unsigned rpn = 0; rpn < 2; ++rpn) {
        gtk_drop_down_set_selected(GTK_DROP_DOWN(window->mode), rpn ? CALC_RPN : CALC_INFIX);
        for (unsigned i = 0; i < 4; ++i) {
            const calc_key_t *key = i < 3 ? calc_keypad_key(i + 3, rpn) : calc_keypad_answer(rpn);
            ok = !g_strcmp0(gtk_button_get_label(GTK_BUTTON(buttons[i])), key->label) &&
                 !g_strcmp0(g_object_get_data(G_OBJECT(buttons[i]), "calc-key"), key->operation) &&
                 GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(buttons[i]), "calc-kind")) == key->kind && ok;
        }
        string_t *entry = string_new_with(calc_display_input(window->display));
        g_signal_emit_by_name(window->mode_indicator, "clicked");
        unsigned opposite = rpn ? CALC_INFIX : CALC_RPN;
        ok = (unsigned)calc_mode(window->calculator) == opposite &&
             gtk_drop_down_get_selected(GTK_DROP_DOWN(window->mode)) == opposite &&
             !strcmp(gtk_button_get_label(GTK_BUTTON(window->mode_indicator)), rpn ? "INFIX" : "RPN") && ok;
        g_signal_emit_by_name(window->mode_indicator, "clicked");
        ok = (unsigned)calc_mode(window->calculator) == rpn && entry &&
             !strcmp(calc_display_input(window->display), string_c_str(entry)) && ok;
        string_free(entry);
    }
    gtk_drop_down_set_selected(GTK_DROP_DOWN(window->mode), saved);
    unsigned angles = gtk_drop_down_get_selected(GTK_DROP_DOWN(window->angles));
    g_signal_emit_by_name(window->angle_indicator, "clicked");
    unsigned opposite = angles == CALC_RADIANS ? CALC_DEGREES : CALC_RADIANS;
    ok = (unsigned)calc_angle_mode(window->calculator) == opposite &&
         gtk_drop_down_get_selected(GTK_DROP_DOWN(window->angles)) == opposite &&
         !strcmp(gtk_button_get_label(GTK_BUTTON(window->angle_indicator)), angles == CALC_RADIANS ? "DEG" : "RAD") && ok;
    g_signal_emit_by_name(window->angle_indicator, "clicked");
    ok = (unsigned)calc_angle_mode(window->calculator) == angles && ok;
    window->busy = true;
    g_signal_emit_by_name(window->mode_indicator, "clicked");
    g_signal_emit_by_name(window->angle_indicator, "clicked");
    ok = (unsigned)calc_mode(window->calculator) == saved && (unsigned)calc_angle_mode(window->calculator) == angles && ok;
    window->busy = false;
    number_t after = calc_result(window->calculator);
    ok = calc_depth(window->calculator) == depth && num_eq(before, after) && ok;
    num_destroy(&after);
    num_destroy(&before);
    g_print("Calculator mode keys: %s (header toggles, retained entries, angle selector and busy guard; "
            "Infix parentheses/ans/xʸ; RPN rolls/Dup/yˣ)\n", ok ? "passed" : "failed");
    return ok;
}

static bool calc_smoke_keyboard_guards(calc_window_t *window)
{
    static const struct { guint key; GdkModifierType modifiers; } cases[] = {
        [0] = {GDK_KEY_a,        0},
        [1] = {GDK_KEY_7,        0},
        [2] = {GDK_KEY_Greek_pi, 0},
        [3] = {GDK_KEY_Return,   GDK_CONTROL_MASK},
        [4] = {GDK_KEY_y,        GDK_CONTROL_MASK | GDK_SHIFT_MASK},
        [5] = {GDK_KEY_slash,    GDK_CONTROL_MASK | GDK_ALT_MASK},
        [6] = {GDK_KEY_percent,  GDK_CONTROL_MASK},
        [7] = {GDK_KEY_c,        GDK_CONTROL_MASK | GDK_ALT_MASK},
    };
    string_t *input = string_new_with(calc_display_input(window->display));
    size_t depth = calc_depth(window->calculator);
    bool ok = input != NULL;
    gtk_widget_grab_focus(calc_display_editor(window->display));
    for (size_t i = 0; i < sizeof cases / sizeof *cases; ++i)
        ok = !calc_key_pressed(NULL, cases[i].key, 0, cases[i].modifiers, window) && ok;
    window->busy = true;
    ok = !calc_key_pressed(NULL, GDK_KEY_Return, 0, 0, window) && ok;
    window->busy = false;
    gtk_widget_grab_focus(window->enter);
    ok = !calc_key_pressed(NULL, GDK_KEY_KP_Enter, 0, 0, window) && ok;
    gtk_widget_grab_focus(calc_display_editor(window->display));
    ok = input && !strcmp(calc_display_input(window->display), string_c_str(input)) &&
         calc_depth(window->calculator) == depth && !window->busy && ok;
    string_free(input);
    g_print("Calculator keyboard guards: %s (ordinary text, modifiers, focus and busy state)\n", ok ? "passed" : "failed");
    return ok;
}

static bool calc_smoke_clipboard_text(calc_window_t *window, const char *expected)
{
    GdkContentProvider *content = gdk_clipboard_get_content(gtk_widget_get_clipboard(window->window));
    GValue value = G_VALUE_INIT;
    g_value_init(&value, G_TYPE_STRING);
    bool ok = content && gdk_content_provider_get_value(content, &value, NULL) &&
              !g_strcmp0(g_value_get_string(&value), expected);
    g_value_unset(&value);
    return ok;
}

static bool calc_smoke_copy(calc_window_t *window)
{
    bool was_result = calc_display_showing_result(window->display);
    calc_presentation_t view = calc_display_presentation(window->display);
    string_t *saved = string_new_with(calc_display_text(window->display));
    string_t *input = string_new_with(calc_display_input(window->display));
    bool ok = saved && input && calc_display_set_input(window->display, "12345");
    gtk_widget_grab_focus(calc_display_editor(window->display));
    ok = calc_key_pressed(NULL, GDK_KEY_c, 0, GDK_CONTROL_MASK, window) &&
         calc_smoke_clipboard_text(window, "12345") && ok;
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(window->display)));
    GtkTextIter start, end;
    gtk_text_buffer_get_iter_at_offset(buffer, &start, 1);
    gtk_text_buffer_get_iter_at_offset(buffer, &end, 3);
    gtk_text_buffer_select_range(buffer, &start, &end);
    ok = !calc_key_pressed(NULL, GDK_KEY_c, 0, GDK_CONTROL_MASK, window) && ok;
    gtk_text_buffer_get_end_iter(buffer, &end);
    gtk_text_buffer_place_cursor(buffer, &end);
    calc_window_show_answer(window);
    string_t *exact = calc_result_input_text(window->calculator);
    window->busy = true;
    ok = exact && calc_key_pressed(NULL, GDK_KEY_c, 0, GDK_CONTROL_MASK, window) &&
         calc_smoke_clipboard_text(window, string_c_str(exact)) && ok;
    window->busy = false;
    ok = calc_display_show_stack(window->display, window->calculator) && ok;
    ok = calc_key_pressed(NULL, GDK_KEY_c, 0, GDK_CONTROL_MASK, window) &&
         calc_smoke_clipboard_text(window, string_c_str(exact)) && ok;
    calc_display_hide_stack(window->display);
    if (was_result)
        calc_display_show_presentation(window->display, string_c_str(saved), view);
    else if (input)
        ok = calc_display_set_input(window->display, string_c_str(input)) && ok;
    string_free(exact);
    string_free(input);
    string_free(saved);
    g_print("Calculator Ctrl+C: %s (whole entry, exact answer alongside stack and native text selection)\n",
            ok ? "passed" : "failed");
    return ok;
}

static bool calc_smoke_capture_retry(calc_window_t *window, GtkWidget *widget)
{
    gint64 now = g_get_monotonic_time();
    if (!window->smoke_capture_deadline)
        window->smoke_capture_deadline = now + 5 * G_TIME_SPAN_SECOND;
    if (now >= window->smoke_capture_deadline)
        return false;
    gtk_widget_queue_draw(widget);
    g_timeout_add_full(G_PRIORITY_DEFAULT, 25, calc_smoke_capture, g_object_ref(window->window), g_object_unref);
    return true;
}

static bool calc_smoke_display_layout(calc_window_t *window)
{
    GtkWidget *display = calc_display_widget(window->display);
    GtkWidget *keypad = window->keypad;
    if (window->smoke_display_phase == 0) {
        window->smoke_display_height = gtk_widget_get_height(display);
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), true);
    } else if (window->smoke_display_phase == 1) {
        GtkScrolledWindow *scroll = GTK_SCROLLED_WINDOW(gtk_widget_get_ancestor(
            calc_display_stack_grid(window->display), GTK_TYPE_SCROLLED_WINDOW));
        GtkAdjustment *adjustment = gtk_scrolled_window_get_vadjustment(scroll);
        graphene_rect_t bounds;
        bool visible = gtk_widget_compute_bounds(keypad, window->body, &bounds);
        GtkWidget *entry_scroll = gtk_widget_get_parent(calc_display_editor(window->display));
        bool readable = GTK_IS_GRID(calc_display_stack_grid(window->display)) &&
                        gtk_widget_get_height(entry_scroll) >= 52 && gtk_widget_get_height(GTK_WIDGET(scroll)) >= 156;
        bool ok = gtk_widget_get_height(display) > window->smoke_display_height &&
                  readable &&
                  !gtk_widget_get_vexpand(display) && gtk_widget_get_vexpand(keypad) && visible &&
                  bounds.origin.y >= 0 && bounds.origin.y + bounds.size.height <= gtk_widget_get_height(window->body) &&
                  gtk_adjustment_get_upper(adjustment) > gtk_adjustment_get_page_size(adjustment) &&
                  gtk_adjustment_get_value(adjustment) + gtk_adjustment_get_page_size(adjustment) >=
                      gtk_adjustment_get_upper(adjustment) - 1;
        window->failed = !ok || window->failed;
        if (!ok)
            g_printerr("Stack geometry: height=%d -> %d; expand=%d/%d; keypad=%g+%g/%d; "
                        "scroll=%g+%g/%g; mapped=%d\n", window->smoke_display_height, gtk_widget_get_height(display),
                        gtk_widget_get_vexpand(display), gtk_widget_get_vexpand(keypad),
                        visible ? bounds.origin.y : -1.0, visible ? bounds.size.height : -1.0,
                        gtk_widget_get_height(window->body), gtk_adjustment_get_value(adjustment),
                        gtk_adjustment_get_page_size(adjustment), gtk_adjustment_get_upper(adjustment), visible);
        g_print("Calculator fixed stack: %s (register grid, separate entry, visible keypad and scrolling to X)\n",
                ok ? "passed" : "failed");
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), false);
    } else if (window->smoke_display_phase == 2) {
        bool ok = gtk_widget_get_height(display) == window->smoke_display_height &&
                  !gtk_widget_get_vexpand(display) && gtk_widget_get_vexpand(keypad) &&
                  calc_display_showing_dms(window->display) && !strcmp(calc_display_text(window->display), "12°30′00″");
        window->failed = !ok || window->failed;
        g_print("Calculator compact display: %s (keypad fills spare height; previous answer restored)\n",
                ok ? "passed" : "failed");
        window->failed = !gtk_widget_compute_bounds(keypad, window->body, &window->smoke_keypad_bounds) || window->failed;
        window->control = computation_new(NULL);
        window->busy = true;
        calc_cancel_delay_start(window);
        calc_window_busy_controls(window);
        calc_window_message(window, NULL);
        bool hidden = window->control && window->cancel_source && !gtk_widget_get_visible(window->cancel) &&
                      !gtk_widget_get_visible(window->footer);
        window->failed = !hidden || window->failed;
        g_print("Calculator short operation: %s (Cancel initially hidden)\n", hidden ? "passed" : "failed");
    } else if (window->smoke_display_phase == 3 || window->smoke_display_phase == 4) {
        graphene_rect_t bounds = {0};
        bool ok = gtk_widget_compute_bounds(keypad, window->body, &bounds) &&
                  graphene_rect_equal(&bounds, &window->smoke_keypad_bounds) &&
                  gtk_widget_get_height(display) == window->smoke_display_height &&
                  gtk_widget_get_visible(window->footer) == window->busy &&
                  gtk_widget_get_visible(window->cancel) == window->busy &&
                  gtk_widget_is_sensitive(window->cancel) == window->busy;
        window->failed = !ok || window->failed;
        if (!ok)
            g_printerr("Cancel geometry: keypad=%g,%g %gx%g; expected=%g,%g %gx%g; display=%d/%d; "
                        "busy=%d ready=%d footer=%d cancel=%d sensitive=%d\n",
                        bounds.origin.x, bounds.origin.y, bounds.size.width, bounds.size.height,
                        window->smoke_keypad_bounds.origin.x, window->smoke_keypad_bounds.origin.y,
                        window->smoke_keypad_bounds.size.width, window->smoke_keypad_bounds.size.height,
                        gtk_widget_get_height(display), window->smoke_display_height, window->busy,
                        window->cancel_ready, gtk_widget_get_visible(window->footer),
                        gtk_widget_get_visible(window->cancel), gtk_widget_is_sensitive(window->cancel));
        g_print("Calculator %s layout: %s (display and keypad keep their size and position)\n",
                window->busy ? "busy" : "ready", ok ? "passed" : "failed");
        if (window->smoke_display_phase == 3) {
            g_signal_emit_by_name(window->cancel, "clicked");
            bool cancelled = window->cancel_source == 0 && window->cancel_ready &&
                             computation_status(window->control) == COMPUTATION_CANCELLED;
            window->failed = !cancelled || window->failed;
            g_print("Calculator delayed Cancel: %s (shown after delay; button requests cancellation)\n",
                    cancelled ? "passed" : "failed");
        } else {
            window->control = computation_new(NULL);
            window->busy = true;
            calc_cancel_delay_start(window);
            calc_window_busy_controls(window);
            calc_window_message(window, NULL);
            bool early = window->control && !gtk_widget_get_visible(window->cancel) &&
                         calc_key_pressed(NULL, GDK_KEY_Escape, 0, 0, window) &&
                         computation_status(window->control) == COMPUTATION_CANCELLED;
            window->failed = !early || window->failed;
            g_print("Calculator early Escape: %s (cancels before Cancel is shown)\n", early ? "passed" : "failed");
        }
        window->busy = false;
        calc_cancel_delay_clear(window);
        computation_free(window->control);
        window->control = NULL;
        calc_window_busy_controls(window);
        calc_window_message(window, NULL);
    } else if (window->smoke_display_phase == 5) {
        bool hidden = !window->cancel_source && !window->cancel_ready &&
                      !gtk_widget_get_visible(window->cancel) && !gtk_widget_get_visible(window->footer);
        window->failed = !hidden || window->failed;
        g_print("Calculator completed operation: %s (no stale Cancel after the delay)\n", hidden ? "passed" : "failed");
    }
    if (window->smoke_display_phase++ >= 5)
        return false;
    bool after_delay = window->smoke_display_phase == 3 || window->smoke_display_phase == 5;
    g_timeout_add_full(after_delay ? G_PRIORITY_LOW : G_PRIORITY_DEFAULT,
                       after_delay ? CALC_CANCEL_DELAY_MS + 100 : 400,
                       calc_smoke_capture, g_object_ref(window->window), g_object_unref);
    return true;
}

static bool calc_smoke_shortcut_input(calc_window_t *window, bool menu)
{
    calc_mode_t mode = calc_mode(window->calculator);
    calc_presentation_t view = calc_display_presentation(window->display);
    string_t *saved = string_new_with(calc_display_text(window->display));
    bool ok = saved && calc_set_mode(window->calculator, CALC_INFIX);
    if (!menu) {
        for (unsigned i = 0; i < CALC_SHORTCUT_KEYS; ++i) {
            const calc_key_t *key = calc_keypad_shortcut(i);
            calc_display_set_input(window->display, "");
            g_signal_emit_by_name(calc_shortcuts_button(GTK_GRID(window->keypad), i), "clicked");
            string_t *expected = fmt_string("{name}(", FMT(name, key->operation));
            ok = expected && !strcmp(calc_display_input(window->display), string_c_str(expected)) && ok;
            string_free(expected);
        }
        calc_display_set_input(window->display, "123");
        g_signal_emit_by_name(window->backspace, "clicked");
        ok = !strcmp(calc_display_input(window->display), "12") && ok;
    }
    for (unsigned i = 0; i < CALC_NAMED_CONSTANTS; ++i) {
        calc_display_set_input(window->display, "");
        if (menu)
            ok = calc_chooser_select_constant(window->functions, i) && ok;
        else
            g_signal_emit_by_name(calc_shortcuts_constant_button(GTK_GRID(window->keypad), i), "clicked");
        const char *input = calc_display_input(window->display);
        ok = !strcmp(input, calc_constant_at(i)->symbol) && !window->busy && ok;
    }
    calc_set_mode(window->calculator, mode);
    if (saved)
        calc_display_show_presentation(window->display, string_c_str(saved), view);
    string_free(saved);
    return ok;
}

static unsigned calc_smoke_cell_distance(GtkGrid *grid, GtkWidget *first, GtkWidget *second)
{
    int x1, y1, x2, y2;
    gtk_grid_query_child(grid, first, &x1, &y1, NULL, NULL);
    gtk_grid_query_child(grid, second, &x2, &y2, NULL, NULL);
    return (unsigned)(ABS(x1 - x2) + ABS(y1 - y2));
}

static bool calc_smoke_family_order(GtkGrid *grid)
{
    static const struct { unsigned first, second, distance; } related[] = {
        {CALC_SHORTCUT_ERF, CALC_SHORTCUT_ERFC, 1},
        {CALC_SHORTCUT_ERF, CALC_SHORTCUT_ERFINV, 2},
        {CALC_SHORTCUT_ERFC, CALC_SHORTCUT_ERFCINV, 2},
        {CALC_SHORTCUT_ERFINV, CALC_SHORTCUT_ERFCINV, 1},
        {CALC_SHORTCUT_NORMAL_CDF, CALC_SHORTCUT_NORMAL_INV, 1},
        {CALC_SHORTCUT_XEXP, CALC_SHORTCUT_W0, 2},
        {CALC_SHORTCUT_XEXP, CALC_SHORTCUT_WM1, 2},
        {CALC_SHORTCUT_W0, CALC_SHORTCUT_WM1, 1},
        {CALC_SHORTCUT_GAMMA, CALC_SHORTCUT_GAMMAINV, 1},
        {CALC_SHORTCUT_GAMMA, CALC_SHORTCUT_BETA, 2},
        {CALC_SHORTCUT_REAL, CALC_SHORTCUT_IMAG, 1},
        {CALC_SHORTCUT_REAL, CALC_SHORTCUT_CONJ, 2},
        {CALC_SHORTCUT_ABS, CALC_SHORTCUT_ARG, 1},
        {CALC_SHORTCUT_ABS, CALC_SHORTCUT_HYPOT, 2},
        {CALC_SHORTCUT_GCD, CALC_SHORTCUT_LCM, 1},
        {CALC_SHORTCUT_ATAN2, CALC_SHORTCUT_SINC, 1}
    };
    bool ok = true;
    for (unsigned i = 0; i < G_N_ELEMENTS(related); ++i) {
        GtkWidget *first = calc_shortcuts_button(grid, related[i].first);
        GtkWidget *second = calc_shortcuts_button(grid, related[i].second);
        if (!gtk_widget_get_visible(first) || !gtk_widget_get_visible(second))
            continue;
        int x1, y1, x2, y2;
        gtk_grid_query_child(grid, first, &x1, &y1, NULL, NULL);
        gtk_grid_query_child(grid, second, &x2, &y2, NULL, NULL);
        bool ordered = y1 < y2 || (y1 == y2 && x1 < x2);
        bool near = calc_smoke_cell_distance(grid, first, second) <= related[i].distance;
        if (!ordered || !near)
            g_printerr("Disordered family: %s (%d,%d), %s (%d,%d)\n",
                        calc_keypad_shortcut(related[i].first)->operation, x1, y1,
                        calc_keypad_shortcut(related[i].second)->operation, x2, y2);
        ok = ordered && near && ok;
    }
    return ok;
}

static bool calc_smoke_shortcut_layout(calc_window_t *window)
{
    /* Reserve the 120-pixel answer display before measuring each keypad expansion. */
    static const struct { int width, height; unsigned side, bottom; bool rpn; } sizes[] = {
        [ 0] = { 640,  698, 0, 0, true },
        [ 1] = { 780,  698, 1, 0, true },
        [ 2] = { 900,  698, 2, 0, true },
        [ 3] = {1000,  698, 3, 0, true },
        [ 4] = { 640,  778, 0, 1, true },
        [ 5] = { 640,  838, 0, 2, true },
        [ 6] = { 640,  898, 0, 3, true },
        [ 7] = { 640,  978, 0, 4, true },
        [ 8] = { 780,  778, 1, 1, true },
        [ 9] = { 820,  828, 1, 2, true },
        [10] = { 900,  778, 2, 1, true },
        [11] = { 640,  698, 0, 0, false},
        [12] = { 640,  978, 0, 4, false},
        [13] = {1000,  698, 3, 0, false},
        [14] = {1100,  698, 4, 0, true },
        [15] = { 780,  898, 1, 3, true },
        [16] = { 640, 1058, 0, 5, true },
        [17] = { 900,  838, 2, 2, true },
        [18] = {1100,  698, 4, 0, false},
        [19] = { 780,  898, 1, 3, false},
        [20] = { 640, 1058, 0, 5, false},
        [21] = { 900,  838, 2, 2, false},
        [22] = { 640,  698, 0, 0, true },
    };
    unsigned phase = window->smoke_shortcut_phase;
    if (phase > G_N_ELEMENTS(sizes))
        return false;
    if (phase) {
        unsigned index = phase - 1;
        calc_keypad_plan_t plan = {sizes[index].side, sizes[index].bottom};
        unsigned groups = calc_keypad_extra_keys(plan);
        uint64_t family_low = 0, family_high = 0;
        for (unsigned i = 3; i < CALC_SHORTCUT_KEYS; ++i) {
            GtkWidget *button = calc_shortcuts_button(GTK_GRID(window->keypad), i);
            if (!gtk_widget_get_visible(button))
                continue;
            int column, row;
            gtk_grid_query_child(GTK_GRID(window->keypad), button, &column, &row, NULL, NULL);
            unsigned cell = (unsigned)row * (CALC_KEYPAD_COLUMNS + plan.left_columns) + (unsigned)column;
            if (cell < 64)
                family_low |= UINT64_C(1) << cell;
            else
                family_high |= UINT64_C(1) << (cell - 64);
        }
        fmt_print("Family mask: {left} {top} {family_low:016x} {family_high:016x}\n",
                   FMT(left, plan.left_columns), FMT(top, plan.top_rows), FMT(family_low), FMT(family_high));
        int enter_column = 0, enter_row = 0;
        gtk_grid_query_child(GTK_GRID(window->keypad), window->enter, &enter_column, &enter_row, NULL, NULL);
        g_print("Keypad allocation %d x %d; Enter cell %d,%d\n", gtk_widget_get_width(window->keypad),
                gtk_widget_get_height(window->keypad), enter_column, enter_row);
        bool ok = true;
        for (unsigned i = 0; i < CALC_SHORTCUT_KEYS; ++i) {
            GtkWidget *button = calc_shortcuts_button(GTK_GRID(window->keypad), i);
            const calc_key_t *key = calc_keypad_shortcut(i);
            const calc_function_t *function = g_object_get_data(G_OBJECT(button), "calc-function");
            bool visible = calc_keypad_shortcut_rank(key->operation) <= groups;
            ok = gtk_widget_get_visible(button) == visible && function &&
                 !strcmp(function->name, key->operation) && ok;
            if (visible)
                ok = gtk_widget_get_parent(button) == window->keypad && ok;
        }
        for (unsigned i = 0; i < CALC_NAMED_CONSTANTS; ++i) {
            GtkWidget *button = calc_shortcuts_constant_button(GTK_GRID(window->keypad), i);
            ok = gtk_widget_is_visible(button) == (groups >= 13 + i) &&
                 calc_chooser_contains_constant(window->functions, i) == (groups < 13 + i) && ok;
        }
        for (size_t i = 0; i < calc_function_count(); ++i) {
            const calc_function_t *function = calc_function_at(i);
            unsigned level = calc_keypad_shortcut_rank(function->name);
            bool expected = !calc_keypad_has_function(function->name) && (!level || level > groups);
            ok = calc_chooser_contains(window->functions, function->name) == expected && ok;
        }
        ok = gtk_grid_get_child_at(GTK_GRID(window->keypad), (int)plan.left_columns, 2 + (int)plan.top_rows) ==
                 window->inverse_keys[0] &&
             gtk_grid_get_child_at(GTK_GRID(window->keypad), 5 + (int)plan.left_columns, 7 + (int)plan.top_rows) ==
                 window->enter && ok;
        GtkWidget *modifiers[] = {window->inverse, window->hyperbolic};
        for (unsigned i = 0; i < sizeof modifiers / sizeof *modifiers; ++i) {
            int modifier_column, modifier_row, trig_column, trig_row;
            gtk_grid_query_child(GTK_GRID(window->keypad), modifiers[i], &modifier_column, &modifier_row, NULL, NULL);
            gtk_grid_query_child(GTK_GRID(window->keypad), window->inverse_keys[i], &trig_column, &trig_row, NULL, NULL);
            ok = modifier_column == trig_column && modifier_row + 1 == trig_row && ok;
        }
        graphene_rect_t enter;
        ok = gtk_widget_compute_bounds(window->enter, window->keypad, &enter) && ok;
        bool occupied[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS] = {{false}};
        unsigned visible_keys = 0, constants = 0, stack_keys = 0;
        int first_column = 99, last_column = -1, first_row = 99, last_row = -1;
        int stack_first = 99, stack_last = -1;
        GtkWidget *square_root = NULL, *exponential = NULL;
        for (GtkWidget *child = gtk_widget_get_first_child(window->keypad); child;
             child = gtk_widget_get_next_sibling(child)) {
            const char *operation = g_object_get_data(G_OBJECT(child), "calc-key");
            if (operation && (!strcmp(operation, "swap") || !strcmp(operation, "drop")))
                ok = gtk_widget_get_visible(child) == sizes[index].rpn && ok;
            if (gtk_widget_get_visible(child)) {
                if (gtk_widget_has_css_class(child, "stack-control"))
                    ok = sizes[index].rpn && ok;
                int column, row, width, height;
                gtk_grid_query_child(GTK_GRID(window->keypad), child, &column, &row, &width, &height);
                bool position = column >= 0 && column < CALC_KEYPAD_COLUMNS + (int)plan.left_columns &&
                                row >= 0 && row < CALC_KEYPAD_ROWS + (int)plan.top_rows;
                ok = position && width == 1 && height == 1 && ok;
                if (position) {
                    ok = !occupied[row][column] && ok;
                    occupied[row][column] = true;
                }
                ++visible_keys;
                const char *key = g_object_get_data(G_OBJECT(child), "calc-key");
                if (key && !strcmp(key, "sqrt"))
                    square_root = child;
                if (key && !strcmp(key, "exp"))
                    exponential = child;
                bool stack = sizes[index].rpn && ((key && (!strcmp(key, "swap") || !strcmp(key, "drop"))) ||
                             child == window->mode_keys[0] || child == window->mode_keys[1] ||
                             child == window->stack_toggle || child == window->answer);
                if (stack) {
                    ok = gtk_widget_has_css_class(child, "stack-control") && ok;
                    ++stack_keys;
                    stack_first = MIN(stack_first, column);
                    stack_last = MAX(stack_last, column);
                    ok = row == 0 && ok;
                }
                if (g_object_get_data(G_OBJECT(child), "calc-constant") ||
                    (GPOINTER_TO_UINT(g_object_get_data(G_OBJECT(child), "calc-kind")) == CALC_KEY_CONSTANT &&
                     key && strcmp(key, "ans"))) {
                    ++constants;
                    first_column = MIN(first_column, column);
                    last_column = MAX(last_column, column);
                    first_row = MIN(first_row, row);
                    last_row = MAX(last_row, row);
                }
                graphene_rect_t allocation;
                bool measured = gtk_widget_compute_bounds(child, window->keypad, &allocation);
                bool equal = measured && ABS(allocation.size.width - enter.size.width) <= 1 &&
                             ABS(allocation.size.height - enter.size.height) <= 1;
                if (!equal)
                    g_printerr("Unequal keypad cell: %s %.1f x %.1f; Enter %.1f x %.1f\n", G_OBJECT_TYPE_NAME(child),
                                allocation.size.width, allocation.size.height, enter.size.width, enter.size.height);
                ok = equal && ok;
            }
        }
        if (sizes[index].rpn)
            ok = stack_keys == 6 && stack_last - stack_first == 5 && ok;
        if (groups) {
            GtkGrid *grid = GTK_GRID(window->keypad);
            GtkWidget *root = calc_shortcuts_button(grid, CALC_SHORTCUT_ROOT);
            int root_column, root_row;
            gtk_grid_query_child(grid, root, &root_column, &root_row, NULL, NULL);
            ok = square_root && exponential &&
                 calc_smoke_cell_distance(grid, exponential, calc_shortcuts_button(grid, 0)) == 1 &&
                 calc_smoke_cell_distance(grid, square_root, calc_shortcuts_button(grid, 1)) <= 2 &&
                 root_column == (int)sizes[index].side + 5 && root_row == (int)sizes[index].bottom + 3 && ok;
            if (groups > 6) {
                int column, row;
                gtk_grid_query_child(grid, window->copy, &column, &row, NULL, NULL);
                ok = (plan.left_columns ? column == (int)plan.left_columns - 1 && row == 0 :
                      column >= 0 && column < CALC_KEYPAD_COLUMNS && row >= 1 && row <= (int)plan.top_rows) && ok;
            }
            ok = calc_smoke_family_order(grid) && ok;
            if (plan.left_columns == 4 && !plan.top_rows) {
                GtkWidget *block[] = {square_root, calc_shortcuts_button(grid, CALC_SHORTCUT_CBRT),
                                      calc_shortcuts_button(grid, CALC_SHORTCUT_REAL),
                                      calc_shortcuts_button(grid, CALC_SHORTCUT_IMAG)};
                int column[4], row[4];
                for (unsigned i = 0; i < G_N_ELEMENTS(block); ++i)
                    gtk_grid_query_child(grid, block[i], &column[i], &row[i], NULL, NULL);
                ok = column[0] + 1 == column[1] && column[0] == column[2] && column[1] == column[3] &&
                     row[0] == row[1] && row[2] == row[3] && row[0] + 1 == row[2] && ok;
            }
        }
        ok = visible_keys == CALC_KEYPAD_COLUMNS * CALC_KEYPAD_ROWS + groups - (sizes[index].rpn ? 0 : 2) &&
             constants == 3 + (groups > 12 ? MIN(CALC_NAMED_CONSTANTS, groups - 12) : 0) &&
             (last_column - first_column + 1) * (last_row - first_row + 1) <= (int)constants + 1 && ok;
        ok = ABS(enter.origin.x + enter.size.width - gtk_widget_get_width(window->keypad)) <= 1 &&
             ABS(enter.origin.y + enter.size.height - gtk_widget_get_height(window->keypad)) <= 1 && ok;
        if (groups == CALC_KEYPAD_EXTRA_KEYS || index + 1 == G_N_ELEMENTS(sizes))
            ok = calc_smoke_shortcut_input(window, index + 1 == G_N_ELEMENTS(sizes)) && ok;
        window->failed = !ok || window->failed;
        g_print("Calculator responsive keypad %d x %d: %s (%u left, %u above; "
                "equal keys, grouped families, Inv/Hyp above sin/cos, Enter bottom right)\n",
                sizes[index].width, sizes[index].height, ok ? "passed" : "failed",
                sizes[index].side, sizes[index].bottom);
    }
    if (phase >= sizeof sizes / sizeof *sizes) {
        /* Mode transitions use decimal presentation; restore the following display fixture's DMS view. */
        string_t *text = calc_result_present(window->calculator, CALC_DMS);
        window->failed = !text || window->failed;
        if (text)
            calc_display_show_presentation(window->display, string_c_str(text), CALC_DMS);
        string_free(text);
        ++window->smoke_shortcut_phase;
        return false;
    }
    gtk_drop_down_set_selected(GTK_DROP_DOWN(window->mode), sizes[phase].rpn ? CALC_RPN : CALC_INFIX);
    gtk_window_set_default_size(GTK_WINDOW(window->window), sizes[phase].width, sizes[phase].height);
    ++window->smoke_shortcut_phase;
    g_timeout_add_full(G_PRIORITY_DEFAULT, 400, calc_smoke_capture, g_object_ref(window->window), g_object_unref);
    return true;
}

static gboolean calc_smoke_capture(gpointer data)
{
    calc_window_t *window = g_object_get_data(G_OBJECT(data), "calc-window");
    if (window->closed)
        return G_SOURCE_REMOVE;
    if (window->smoke_display_phase < 6 && calc_smoke_display_layout(window))
        return G_SOURCE_REMOVE;
    if (calc_smoke_shortcut_layout(window))
        return G_SOURCE_REMOVE;
    GtkWidget *popover = GTK_WIDGET(gtk_menu_button_get_popover(GTK_MENU_BUTTON(window->settings)));
    if (!window->smoke_settings) {
        bool image_saved = calc_smoke_image(window->window, window->smoke_path);
        if (!image_saved && calc_smoke_capture_retry(window, window->window))
            return G_SOURCE_REMOVE;
        window->smoke_capture_deadline = 0;
        if (!image_saved)
            g_printerr("Calculator GUI could not capture the main window\n");
        window->failed = !image_saved || window->failed;
        window->failed = strcmp(gtk_button_get_label(GTK_BUTTON(window->mode_indicator)), "RPN") ||
                         strcmp(gtk_button_get_label(GTK_BUTTON(window->angle_indicator)), "DEG") ||
                         strcmp(gtk_label_get_text(GTK_LABEL(window->precision_label)), "302 dig. / 1000 bits") ||
                         window->failed;
        GtkWidget *controls[] = {window->mode, window->skin, window->angles, window->precision,
                                window->custom, window->custom_units, window->custom_apply};
        for (size_t i = 0; i < sizeof controls / sizeof *controls; ++i)
            window->failed = !gtk_widget_is_ancestor(controls[i], popover) || window->failed;
        window->failed = !gtk_widget_get_ancestor(window->settings, GTK_TYPE_HEADER_BAR) ||
                         GTK_IS_TOGGLE_BUTTON(window->dms) || gtk_widget_is_ancestor(window->dms, popover) ||
                         strcmp(gtk_button_get_label(GTK_BUTTON(window->dms)), "Dec") ||
                         gtk_widget_get_parent(window->dms) != gtk_widget_get_parent(window->inverse) ||
                         gtk_widget_get_parent(window->inverse) != window->keypad ||
                         gtk_widget_get_parent(window->functions) != gtk_widget_get_parent(window->inverse) ||
                         gtk_widget_get_parent(window->stack_toggle) != gtk_widget_get_parent(window->inverse) ||
                         gtk_widget_get_parent(window->inverse_keys[0]) != window->keypad ||
                         window->failed;
        for (unsigned mode = 0; mode < 4; ++mode)
            for (unsigned key = 0; key < CALC_TRIG_KEYS; ++key)
                window->failed = calc_chooser_contains(window->functions, calc_keypad_trig(mode, key)->operation) ||
                                 window->failed;
        window->failed = calc_chooser_contains(window->functions, "factorial") ||
                         calc_chooser_contains(window->functions, "fact") ||
                         calc_chooser_contains(window->functions, "lg") ||
                         calc_chooser_contains(window->functions, "arcsin") ||
                         !calc_chooser_contains(window->functions, "gamma") ||
                         !calc_chooser_contains(window->functions, "rand") ||
                         !calc_chooser_contains(window->functions, "dms") ||
                         !calc_chooser_contains(window->functions, "mod") || window->failed;
        window->smoke_settings = true;
        gtk_menu_button_popup(GTK_MENU_BUTTON(window->settings));
        g_timeout_add_full(G_PRIORITY_DEFAULT, 400, calc_smoke_capture,
                           g_object_ref(window->window), g_object_unref);
        return G_SOURCE_REMOVE;
    }
    string_t *path = fmt_string("{base}.settings.png", FMT(base, window->smoke_path));
    bool saved = path && gtk_widget_get_mapped(popover) && calc_smoke_image(popover, string_c_str(path));
    if (path && !saved && calc_smoke_capture_retry(window, popover)) {
        string_free(path);
        return G_SOURCE_REMOVE;
    }
    window->smoke_capture_deadline = 0;
    if (!saved)
        g_printerr("Calculator GUI could not capture the mapped settings popover\n");
    string_free(path);
    /* A real editor inside the open popover must receive Escape before calculator shortcuts can alter the draft. */
    calc_display_set_input(window->display, "17+4");
    gtk_widget_grab_focus(window->custom);
    window->failed = calc_key_pressed(NULL, GDK_KEY_Escape, 0, 0, window) ||
                     strcmp(calc_display_input(window->display), "17+4") ||
                     gtk_popover_get_autohide(GTK_POPOVER(popover)) || window->failed;
    g_signal_emit_by_name(window->settings_close, "clicked");
    window->failed = !calc_smoke_entry_sources() || window->failed;
    window->failed = !calc_smoke_precision_display(window) || window->failed;
    window->failed = !calc_smoke_precision_units(window) || window->failed;
    window->failed = !calc_smoke_exponent_entry(window) || window->failed;
    window->failed = !calc_smoke_mode_keys(window) || window->failed;
    window->failed = !calc_smoke_keyboard_guards(window) || window->failed;
    window->failed = !calc_smoke_copy(window) || window->failed;
    /* The fixed sequence leaves 33 RPN operands and transfers 19 committed Infix answers above them. */
    bool ok = saved && !window->failed && calc_depth(window->calculator) == 52;
    g_object_set_data(G_OBJECT(window->application), "calc-smoke-failed", GINT_TO_POINTER(!ok));
    g_print("Calculator GUI smoke test: %s (%u shared skins)\n", ok ? "passed" : "failed",
            calc_skins_count(window->skins));
    /* Closing an error view must release its retained draft along with the sole display. */
    calc_window_message(window, "Verification diagnostic");
    gtk_window_close(GTK_WINDOW(window->window));
    return G_SOURCE_REMOVE;
}

static void calc_window_css_error(GtkCssProvider *provider, GtkCssSection *section, const GError *error, gpointer data)
{
    (void)provider;
    (void)section;
    calc_window_t *window = data;
    window->failed = true;
    g_printerr("Calculator widget CSS: %s\n", error->message);
}

static void calc_activate(GtkApplication *application, gpointer data)
{
    GtkWindow *existing = gtk_application_get_active_window(application);
    if (existing) {
        gtk_window_present(existing);
        return;
    }
    const char *smoke_path = data;
    bool persistent = !smoke_path || getenv("MARS_CALCULATOR_CONFIG");
    string_t *preferences_path = persistent ? calc_preferences_path() : NULL;
    calc_preferences_t preferences;
    calc_preferences_defaults(&preferences);
    bool preferences_ok = !persistent || (preferences_path && calc_preferences_load(preferences_path, &preferences));
    string_t *assets = calc_assets_directory();
    calc_skins_t *skins = assets ? calc_skins_new(string_c_str(assets)) : NULL;
    calc_t *calculator = calc_new();
    string_t *session_path = persistent && !smoke_path ? calc_session_path(preferences_path) : NULL;
    calc_session_view_t session_view = {0};
    bool session_found = false;
    bool session_ok = !session_path || calc_session_load(session_path, &calculator, &session_view, &session_found);
    if (session_found) {
        preferences.mode = calc_mode(calculator);
        preferences.precision = calc_precision(calculator);
        preferences.angles = calc_angle_mode(calculator);
    }
    if (!skins || !calculator) {
        g_printerr("Calculator: cannot load native calculator state or shared skin assets\n");
        g_object_set_data(G_OBJECT(application), "calc-smoke-failed", GINT_TO_POINTER(1));
        calc_free(calculator);
        calc_skins_free(skins);
        calc_session_view_clear(&session_view);
        string_free(session_path);
        string_free(preferences_path);
        string_free(assets);
        g_application_quit(G_APPLICATION(application));
        return;
    }
    calc_window_t *window = g_new0(calc_window_t, 1);
    window->phone = !g_strcmp0(g_getenv("MARS_CALCULATOR_LAYOUT"), "phone");
    calc_header_set_tooltips_enabled(!window->phone);
    window->application = application;
    window->calculator = calculator;
    window->skins = skins;
    window->smoke_path = smoke_path;
    if (smoke_path) {
        char *absolute = g_canonicalize_filename(smoke_path, NULL);
        window->desktop_root = absolute ? fmt_string("{absolute}.desktop", FMT(absolute)) : NULL;
        window->desktop_template = fmt_string("{assets}/org.mars.marscalc.desktop", FMT(assets));
        g_free(absolute);
    }
    window->preferences_path = preferences_path;
    window->session_path = session_path;
    window->preferences_enabled = persistent;
    window->preferences_failed = !preferences_ok;
    if (preferences.skin >= calc_skins_count(skins))
        preferences.skin = CALC_PREFERENCES_DEFAULT_SKIN < calc_skins_count(skins) ? CALC_PREFERENCES_DEFAULT_SKIN : 0;
    window->preferences = preferences;
    calc_set_mode(calculator, preferences.mode);
    calc_set_precision(calculator, preferences.precision);
    calc_set_angle_mode(calculator, preferences.angles);
    window->display = calc_display_new();
    calc_display_set_phone(window->display, window->phone);
    calc_display_set_infix(window->display, preferences.mode == CALC_INFIX);
    window->palette = gtk_css_provider_new();
    window->window = gtk_application_window_new(application);
    gtk_window_set_title(GTK_WINDOW(window->window), "Mars Desktop Calculator");
    gtk_window_set_default_size(GTK_WINDOW(window->window), (int)preferences.width, (int)preferences.height);
    gtk_widget_add_css_class(window->window, "calculator");
    if (window->phone) gtk_widget_add_css_class(window->window, "phone");
    g_object_set_data_full(G_OBJECT(window->window), "calc-window", window, calc_window_free);
    g_signal_connect(window->window, "close-request", G_CALLBACK(calc_close), window);
    GtkWidget *header = window->header = gtk_header_bar_new();
    gtk_header_bar_set_show_title_buttons(GTK_HEADER_BAR(header), !window->phone);
    window->app_icon = gtk_image_new();
    calc_header_tooltip(window->app_icon, "Mars Desktop Calculator in the selected skin");
    GtkWidget *icon_control = window->app_icon;
#ifdef MARS_CALC_PHONE_SERVER
    if (!window->phone) icon_control = calc_remote_button_new(window->app_icon);
#endif
    gtk_header_bar_pack_start(GTK_HEADER_BAR(header), icon_control);
    const char **skin_names = g_new0(const char *, calc_skins_count(skins) + 1);
    for (unsigned i = 0; i < calc_skins_count(skins); ++i)
        skin_names[i] = calc_skin_name(skins, i);
    calc_settings_widgets_t settings = calc_settings_new(&preferences, skin_names);
    if (window->phone) gtk_widget_add_css_class(settings.popover, "phone-settings");
    g_free(skin_names);
    window->settings = settings.button;
    window->settings_close = settings.close_button;
    window->mode = settings.mode;
    window->skin = settings.skin;
    window->angles = settings.angles;
    window->sound_switch = settings.sound;
    window->precision = settings.precision;
    window->custom = settings.custom;
    window->custom_units = settings.custom_units;
    window->custom_unit = gtk_drop_down_get_selected(GTK_DROP_DOWN(window->custom_units));
    window->custom_apply = settings.custom_apply;
    calc_custom_show_bits(window, preferences.precision);
    gtk_header_bar_pack_end(GTK_HEADER_BAR(header), window->settings);
    window->help = calc_help_new(GTK_APPLICATION_WINDOW(window->window));
    gtk_header_bar_pack_end(GTK_HEADER_BAR(header), calc_help_button(window->help));
    GtkWidget *title_box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 2);
    GtkWidget *title = gtk_label_new(window->phone ? "Marscalc" : gtk_window_get_title(GTK_WINDOW(window->window)));
    gtk_widget_add_css_class(title, "title");
    gtk_box_append(GTK_BOX(title_box), title);
    GtkWidget *indicators = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 10);
    gtk_widget_set_halign(indicators, GTK_ALIGN_CENTER);
    gtk_widget_add_css_class(indicators, "setting-indicators");
    window->mode_indicator = calc_header_indicator_new(NULL, false);
    window->angle_indicator = calc_header_indicator_new(NULL, false);
    GtkWidget *toggles[] = {window->mode_indicator, window->angle_indicator};
    for (size_t i = 0; i < sizeof toggles / sizeof *toggles; ++i) {
        g_signal_connect(toggles[i], "clicked", G_CALLBACK(calc_indicator_clicked), window);
    }
    window->precision_label = gtk_label_new("");
    gtk_box_append(GTK_BOX(indicators), window->mode_indicator);
    gtk_box_append(GTK_BOX(indicators), window->angle_indicator);
    GtkWidget *precision_controls = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 3);
    gtk_box_append(GTK_BOX(precision_controls), window->precision_label);
    GtkWidget *precision_buttons = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 3);
    window->precision_less = calc_header_indicator_new("−", true);
    window->precision_more = calc_header_indicator_new("+", true);
    GtkWidget *precision_steps[] = {window->precision_less, window->precision_more};
    const char *precision_tips[] = {"Decrease working precision by one step", "Increase working precision by one step"};
    for (unsigned i = 0; i < G_N_ELEMENTS(precision_steps); ++i) {
        calc_header_tooltip(precision_steps[i], precision_tips[i]);
        gtk_accessible_update_property(GTK_ACCESSIBLE(precision_steps[i]), GTK_ACCESSIBLE_PROPERTY_LABEL,
                                       precision_tips[i], -1);
        g_signal_connect(precision_steps[i], "clicked", G_CALLBACK(calc_precision_step_clicked), window);
        gtk_box_append(GTK_BOX(precision_buttons), precision_steps[i]);
    }
    gtk_box_append(GTK_BOX(precision_controls), precision_buttons);
    gtk_box_append(GTK_BOX(indicators), precision_controls);
    gtk_box_append(GTK_BOX(title_box), indicators);
    gtk_header_bar_set_title_widget(GTK_HEADER_BAR(header), title_box);
    GtkWidget *overlay = gtk_overlay_new();
    if (window->phone) {
        gtk_window_set_decorated(GTK_WINDOW(window->window), false);
        GtkWidget *page = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
        gtk_box_append(GTK_BOX(page), header);
        gtk_box_append(GTK_BOX(page), overlay);
        window->phone_screens = GTK_STACK(gtk_stack_new());
        gtk_stack_set_hhomogeneous(window->phone_screens, false);
        gtk_stack_set_vhomogeneous(window->phone_screens, false);
        gtk_stack_add_named(window->phone_screens, page, "calculator");
        gtk_window_set_child(GTK_WINDOW(window->window), GTK_WIDGET(window->phone_screens));
        gtk_widget_set_vexpand(overlay, true);
    } else {
        gtk_window_set_titlebar(GTK_WINDOW(window->window), header);
        gtk_window_set_child(GTK_WINDOW(window->window), overlay);
    }
    window->picture = GTK_PICTURE(gtk_picture_new());
    gtk_picture_set_content_fit(window->picture, GTK_CONTENT_FIT_COVER);
    gtk_widget_set_opacity(GTK_WIDGET(window->picture), 0.45);
    gtk_overlay_set_child(GTK_OVERLAY(overlay), GTK_WIDGET(window->picture));
    GtkWidget *outer = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
    gtk_widget_add_css_class(outer, "content");
    gtk_widget_set_hexpand(outer, true);
    gtk_widget_set_vexpand(outer, true);
    gtk_overlay_add_overlay(GTK_OVERLAY(overlay), outer);
    gtk_overlay_set_measure_overlay(GTK_OVERLAY(overlay), outer, true);
    window->body = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
    gtk_widget_set_vexpand(window->body, true);
    gtk_box_append(GTK_BOX(outer), window->body);
    calc_header_tooltip(calc_display_editor(window->display),
                                "Enter a calculation; Enter evaluates it. Stack can stay visible above the entry and result.");
    GtkWidget *display_frame = gtk_overlay_new();
    gtk_overlay_set_child(GTK_OVERLAY(display_frame), calc_display_widget(window->display));
    gtk_box_append(GTK_BOX(window->body), display_frame);
    GtkWidget *grid = window->keypad = gtk_grid_new();
    gtk_widget_set_vexpand(grid, true);
    gtk_grid_set_row_spacing(GTK_GRID(grid), CALC_KEYPAD_ROW_GAP);
    gtk_grid_set_column_spacing(GTK_GRID(grid), CALC_KEYPAD_COLUMN_GAP);
    gtk_grid_set_column_homogeneous(GTK_GRID(grid), true);
    gtk_grid_set_row_homogeneous(GTK_GRID(grid), true);
    GtkWidget *controls = grid;
    static const struct { const char *label, *operation, *role; } actions[] = {
        [0] = {"Swap", "swap",  "stack-control" },
        [1] = {"Drop", "drop",  "stack-control" },
        [2] = {"MS",   "ms",    "memory-control"},
        [3] = {"MR",   "mr",    "memory-control"},
        [4] = {"AC",   "clear", "clear-control" },
    };
    for (unsigned i = 0; i < G_N_ELEMENTS(actions); ++i) {
        GtkWidget *button = calc_button(window, actions[i].label, actions[i].operation, CALC_KEY_CONTROL);
        gtk_widget_add_css_class(button, "utility");
        gtk_widget_add_css_class(button, actions[i].role);
        gtk_widget_set_vexpand(button, true);
        gtk_grid_attach(GTK_GRID(controls), button, (int)i, 0, 1, 1);
    }
    GtkWidget *copy = window->copy = window->phone ? calc_button(window, "ˣ√y", "root", CALC_KEY_OPERATION) :
                                                   gtk_button_new_with_label("Copy");
    calc_header_tooltip(copy, window->phone ? "Take the x-th root of y" :
                                             "Copy the current entry or complete result at its stored precision");
    gtk_widget_add_css_class(copy, "key");
    gtk_widget_add_css_class(copy, "utility");
    gtk_widget_add_css_class(copy, window->phone ? "root-control" : "copy-control");
    gtk_widget_set_hexpand(copy, true);
    gtk_widget_set_vexpand(copy, true);
    gtk_grid_attach(GTK_GRID(controls), copy, 5, 0, 1, 1);
    const calc_key_t *answer = calc_keypad_answer(preferences.mode == CALC_RPN);
    window->answer = calc_button(window, answer->label, answer->operation, answer->kind);
    gtk_widget_add_css_class(window->answer, "utility");
    gtk_widget_set_vexpand(window->answer, true);
    gtk_grid_attach(GTK_GRID(controls), window->answer, 5, 1, 1, 1);
    window->inverse = gtk_toggle_button_new_with_label("Inv");
    gtk_widget_add_css_class(window->inverse, "key");
    gtk_widget_add_css_class(window->inverse, "utility");
    gtk_widget_add_css_class(window->inverse, "inv-toggle");
    calc_header_tooltip(window->inverse, "Toggle inverse sine, cosine and tangent in the selected angle mode");
    gtk_widget_set_hexpand(window->inverse, true);
    gtk_widget_set_vexpand(window->inverse, true);
    gtk_grid_attach(GTK_GRID(controls), window->inverse, 0, 1, 1, 1);
    window->hyperbolic = gtk_toggle_button_new_with_label("Hyp");
    gtk_widget_add_css_class(window->hyperbolic, "key");
    gtk_widget_add_css_class(window->hyperbolic, "utility");
    gtk_widget_add_css_class(window->hyperbolic, "inv-toggle");
    calc_header_tooltip(window->hyperbolic, "Switch to hyperbolic functions; combine with Inv for their inverses");
    gtk_widget_set_hexpand(window->hyperbolic, true);
    gtk_widget_set_vexpand(window->hyperbolic, true);
    gtk_grid_attach(GTK_GRID(controls), window->hyperbolic, 1, 1, 1, 1);
    window->dms = gtk_button_new_with_label("° ′ ″");
    gtk_widget_add_css_class(window->dms, "key");
    gtk_widget_add_css_class(window->dms, "utility");
    gtk_widget_add_css_class(window->dms, "representation-control");
    calc_presentation_labels_changed(NULL, window);
    gtk_widget_set_hexpand(window->dms, true);
    gtk_widget_set_vexpand(window->dms, true);
    gtk_grid_attach(GTK_GRID(controls), window->dms, 2, 1, 1, 1);
    window->functions = calc_chooser_new(calc_function_selected, calc_constant_selected, window, window->phone_screens);
    gtk_widget_add_css_class(window->functions, window->phone ? "key" : "key-menu");
    gtk_widget_add_css_class(window->functions, "utility");
    gtk_widget_set_hexpand(window->functions, true);
    gtk_widget_set_vexpand(window->functions, true);
    gtk_grid_attach(GTK_GRID(controls), window->functions, 3, 1, 1, 1);
    window->stack_toggle = gtk_toggle_button_new_with_label("Stack");
    calc_header_tooltip(window->stack_toggle, "Keep the RPN stack visible above the display");
    gtk_widget_add_css_class(window->stack_toggle, "key");
    gtk_widget_add_css_class(window->stack_toggle, "utility");
    gtk_widget_add_css_class(window->stack_toggle, "stack-control");
    gtk_widget_set_hexpand(window->stack_toggle, true);
    gtk_widget_set_vexpand(window->stack_toggle, true);
    gtk_grid_attach(GTK_GRID(controls), window->stack_toggle, 4, 1, 1, 1);
    window->backspace = gtk_button_new_with_label("⌫");
    calc_header_tooltip(window->backspace, "Delete the preceding character");
    gtk_widget_add_css_class(window->backspace, "key");
    gtk_widget_add_css_class(window->backspace, "utility");
    gtk_widget_set_hexpand(window->backspace, true);
    gtk_widget_set_vexpand(window->backspace, true);
    g_signal_connect(window->backspace, "clicked", G_CALLBACK(calc_backspace_clicked), window);
    gtk_grid_attach(GTK_GRID(controls), window->backspace, 4, 1, 1, 1);
    size_t key_count = 0;
    calc_keypad_keys(&key_count);
    for (unsigned i = 0; i < key_count; ++i) {
        bool paired = i < CALC_TRIG_KEYS;
        const calc_key_t *description = calc_keypad_key(i, preferences.mode == CALC_RPN);
        const char *key = description->operation;
        const char *label = description->label;
        unsigned kind = description->kind;
        GtkWidget *button = calc_button(window, label, key, kind);
        gtk_widget_set_vexpand(button, true);
        if (paired) {
            window->inverse_keys[i] = button;
            g_object_set_data(G_OBJECT(button), "calc-trig-key", GUINT_TO_POINTER(i + 1));
        }
        if (i >= 3 && i < 6)
            window->mode_keys[i - 3] = button;
        if (!strcmp(key, "factorial"))
            window->factorial = button;
        if (kind == CALC_KEY_PERCENT) {
            window->percent = button;
            gtk_widget_add_css_class(button, "representation-control");
        }
        if (kind == CALC_KEY_FRACTION) {
            window->fraction = button;
            gtk_widget_add_css_class(button, "representation-control");
            calc_header_tooltip(button, "Enter numerator, a/b, denominator (Ctrl+/); ÷ still divides");
        }
        if (!strcmp(key, "pi")) {
            window->pi = button;
            gtk_widget_add_css_class(button, "pi-symbol");
        }
        if (!strcmp(key, "i"))
            calc_header_tooltip(button, "√(-1)");
        if (kind == CALC_KEY_EXPONENT) {
            window->exponent = button;
            gtk_widget_add_css_class(button, "exponent-control");
            calc_header_tooltip(button, "Enter a power-of-ten exponent; ± changes the exponent sign");
        }
        if (!strcmp(key, "neg"))
            window->negate = button;
        bool operation = kind == CALC_KEY_OPERATION && strlen(key) == 1 && strchr("+-*/^%", *key);
        gtk_widget_add_css_class(button, operation || kind == CALC_KEY_ENTER || kind == CALC_KEY_PERCENT ? "operator" :
                                 kind == CALC_KEY_OPERATION || kind == CALC_KEY_FRACTION || kind == CALC_KEY_EXPONENT ?
                                 "function" : "digit");
        gtk_grid_attach(GTK_GRID(grid), button, (int)(i % 6), (int)(i / 6 + 2), 1, 1);
        if (kind == CALC_KEY_ENTER)
            window->enter = button;
    }
    GtkWidget *keypad_frame = calc_shortcuts_wrap(GTK_GRID(grid), window->stack_toggle, window->functions,
                                                calc_function_selected, calc_constant_selected, window);
    calc_shortcuts_set_phone(GTK_GRID(grid), window->phone);
    window->sound = calc_sound_bind(grid, string_c_str(assets), preferences.sound);
    calc_help_bind_keypad(window->help, grid);
    calc_mode_keys_changed(window);
    gtk_box_append(GTK_BOX(window->body), keypad_frame);
    GtkWidget *footer = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
    window->footer = footer;
    gtk_widget_set_halign(footer, GTK_ALIGN_END);
    gtk_widget_set_valign(footer, GTK_ALIGN_CENTER);
    gtk_widget_set_margin_end(footer, 12);
    window->cancel = gtk_button_new_with_label("Cancel");
    calc_header_tooltip(window->cancel, "Stop the current calculation (Escape)");
    gtk_widget_set_sensitive(window->cancel, false);
    gtk_box_append(GTK_BOX(footer), window->cancel);
    calc_display_add_answer_control(window->display, footer);
    if (window->phone) {
        window->answer_expand = gtk_button_new_from_icon_name("view-fullscreen-symbolic");
        gtk_widget_add_css_class(window->answer_expand, "answer-expand");
        gtk_accessible_update_property(GTK_ACCESSIBLE(window->answer_expand), GTK_ACCESSIBLE_PROPERTY_LABEL,
                                       "Expand answer", -1);
        gtk_widget_set_halign(window->answer_expand, GTK_ALIGN_CENTER);
        gtk_widget_set_valign(window->answer_expand, GTK_ALIGN_START);
        g_signal_connect(window->answer_expand, "clicked", G_CALLBACK(calc_answer_expand), window);
        calc_display_set_answer_accessory(window->display, window->answer_expand);
    }
    GtkCssProvider *style = window->style = gtk_css_provider_new();
    string_t *css = fmt_string("{assets}/calculator.css", FMT(assets));
    gulong css_handler = g_signal_connect(style, "parsing-error", G_CALLBACK(calc_window_css_error), window);
    gtk_css_provider_load_from_path(style, string_c_str(css));
    g_signal_handler_disconnect(style, css_handler);
    GdkDisplay *display = window->native_display = g_object_ref(gtk_widget_get_display(window->window));
    gtk_style_context_add_provider_for_display(display, GTK_STYLE_PROVIDER(style), GTK_STYLE_PROVIDER_PRIORITY_APPLICATION);
    gtk_style_context_add_provider_for_display(display, GTK_STYLE_PROVIDER(window->palette),
                                              GTK_STYLE_PROVIDER_PRIORITY_APPLICATION + 1);
    string_free(css);
    string_free(assets);
    g_signal_connect(window->mode, "notify::selected", G_CALLBACK(calc_mode_changed), window);
    g_signal_connect(window->sound_switch, "notify::active", G_CALLBACK(calc_sound_changed), window);
    g_signal_connect(window->inverse, "toggled", G_CALLBACK(calc_inverse_changed), window);
    g_signal_connect(window->hyperbolic, "toggled", G_CALLBACK(calc_inverse_changed), window);
    g_signal_connect(window->angles, "notify::selected", G_CALLBACK(calc_angles_changed), window);
    g_signal_connect(window->dms, "clicked", G_CALLBACK(calc_dms_clicked), window);
    g_signal_connect(gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(window->display))), "changed",
                     G_CALLBACK(calc_presentation_labels_changed), window);
    g_signal_connect(gtk_text_view_get_buffer(GTK_TEXT_VIEW(calc_display_editor(window->display))), "mark-set",
                     G_CALLBACK(calc_fraction_cursor_changed), window);
    g_signal_connect(settings.popover, "closed", G_CALLBACK(calc_settings_closed), window);
    g_signal_connect(window->stack_toggle, "toggled", G_CALLBACK(calc_stack_changed), window);
    g_signal_connect(window->skin, "notify::selected", G_CALLBACK(calc_skin_changed), window);
    g_signal_connect(window->precision, "value-changed", G_CALLBACK(calc_precision_changed), window);
    g_signal_connect(window->custom, "value-changed", G_CALLBACK(calc_custom_value_changed), window);
    g_signal_connect(window->custom_units, "notify::selected", G_CALLBACK(calc_custom_units_changed), window);
    g_signal_connect(window->custom_apply, "clicked", G_CALLBACK(calc_custom_apply), window);
    if (!window->phone) g_signal_connect(copy, "clicked", G_CALLBACK(calc_copy), window);
    g_signal_connect(window->cancel, "clicked", G_CALLBACK(calc_cancel), window);
    GtkEventController *keyboard = gtk_event_controller_key_new();
    gtk_event_controller_set_propagation_phase(keyboard, GTK_PHASE_CAPTURE);
    g_signal_connect(keyboard, "key-pressed", G_CALLBACK(calc_key_pressed), window);
    gtk_widget_add_controller(window->window, keyboard);
    GtkGesture *outside_click = gtk_gesture_click_new();
    gtk_event_controller_set_propagation_phase(GTK_EVENT_CONTROLLER(outside_click), GTK_PHASE_CAPTURE);
    g_signal_connect(outside_click, "pressed", G_CALLBACK(calc_settings_outside_pressed), window);
    gtk_widget_add_controller(window->window, GTK_EVENT_CONTROLLER(outside_click));
    window->failed = !calc_window_apply_skin(window, preferences.skin) || window->failed;
    calc_window_show_answer(window);
    calc_window_refresh(window);
    bool initial_stack = session_found ? session_view.stack : preferences.mode == CALC_RPN;
    if (session_found) {
        window->drafts[0] = session_view.drafts[0];
        window->drafts[1] = session_view.drafts[1];
        session_view.drafts[0] = session_view.drafts[1] = NULL;
        window->draft_annotations[0] = session_view.draft_annotations[0];
        window->draft_annotations[1] = session_view.draft_annotations[1];
        session_view.draft_annotations[0] = session_view.draft_annotations[1] = NULL;
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->inverse), session_view.inverse);
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->hyperbolic), session_view.hyperbolic);
        session_ok = calc_display_restore_session(window->display, window->calculator, &session_view) && session_ok;
    }
    gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), initial_stack);
    calc_session_view_clear(&session_view);
    if (!session_ok)
        calc_window_message(window, "The saved calculation could not be restored");
    window->session_ready = true;
    gtk_window_present(GTK_WINDOW(window->window));
    gtk_widget_grab_focus(calc_display_editor(window->display));
    if (smoke_path) {
        GWeakRef *lifetimes = g_object_get_data(G_OBJECT(application), "calc-smoke-lifetimes");
        GObject *objects[CALC_SMOKE_LIFETIMES] = {
            G_OBJECT(window->window), G_OBJECT(window->style), G_OBJECT(window->palette),
            G_OBJECT(calc_display_widget(window->display)), G_OBJECT(window->functions),
            G_OBJECT(g_object_get_data(G_OBJECT(window->window), "calc-icon-texture")),
            G_OBJECT(pango_cairo_font_map_get_default()), G_OBJECT(calc_help_button(window->help))
        };
        for (unsigned i = 0; i < CALC_SMOKE_LIFETIMES; ++i)
            g_weak_ref_set(&lifetimes[i], objects[i]);
        if (!g_strcmp0(getenv("MARS_CALCULATOR_TEST_CLOSE_BUSY"), "1")) {
            calc_display_set_input(window->display, "gamma(0.5)");
            calc_start(window, CALC_JOB_ENTER, "");
            gtk_window_close(GTK_WINDOW(window->window));
            return;
        }
        window->failed = gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(window->stack_toggle)) != initial_stack ||
                         calc_mode(calculator) != preferences.mode || calc_precision(calculator) != preferences.precision ||
                         calc_angle_mode(calculator) != preferences.angles ||
                         gtk_drop_down_get_selected(GTK_DROP_DOWN(window->angles)) != (unsigned)preferences.angles ||
                         gtk_drop_down_get_selected(GTK_DROP_DOWN(window->mode)) != (unsigned)preferences.mode ||
                         gtk_drop_down_get_selected(GTK_DROP_DOWN(window->skin)) != preferences.skin ||
                         gtk_drop_down_get_selected(GTK_DROP_DOWN(window->custom_units)) != 1 ||
                         gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(window->custom)) !=
                             (int)mars_precision_digits(preferences.precision) ||
                         gtk_range_get_value(GTK_RANGE(window->precision)) !=
                             mars_precision_slider_position(preferences.precision) || window->failed;
        g_print("Calculator restored preferences: mode=%s precision=%u skin=%u angles=%s\n",
                preferences.mode == CALC_RPN ? "rpn" : "infix", preferences.precision, preferences.skin,
                preferences.angles == CALC_DEGREES ? "degrees" : "radians");
        /* Numerical smoke references use 256 bits; startup restoration is checked first. */
        gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(window->stack_toggle), false);
        calc_set_precision(calculator, 256);
        window->updating = true;
        calc_set_angle_mode(calculator, CALC_RADIANS);
        gtk_drop_down_set_selected(GTK_DROP_DOWN(window->angles), CALC_RADIANS);
        calc_settings_precision_sync(GTK_RANGE(window->precision), 256);
        window->updating = false;
        calc_smoke_next(window, true);
    }
}

static void calc_phone_menu_size(GtkWidget *button, unsigned width, unsigned height)
{
    GtkPopover *popover = gtk_menu_button_get_popover(GTK_MENU_BUTTON(button));
    GtkWidget *scroll = g_object_get_data(G_OBJECT(popover), "calc-phone-scroll");
    if (!scroll) {
        GtkWidget *child = gtk_popover_get_child(popover);
        g_object_ref(child);
        gtk_popover_set_child(popover, NULL);
        scroll = gtk_scrolled_window_new();
        gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(scroll), GTK_POLICY_NEVER, GTK_POLICY_AUTOMATIC);
        gtk_scrolled_window_set_propagate_natural_height(GTK_SCROLLED_WINDOW(scroll), true);
        gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(scroll), child);
        if (GTK_IS_BOX(child)) gtk_box_set_spacing(GTK_BOX(child), 6);
        gtk_widget_set_margin_start(child, 8);
        gtk_widget_set_margin_end(child, 8);
        gtk_widget_set_margin_top(child, 8);
        gtk_widget_set_margin_bottom(child, 8);
        g_object_unref(child);
        gtk_popover_set_child(popover, scroll);
        g_object_set_data(G_OBJECT(popover), "calc-phone-scroll", scroll);
        gtk_popover_set_has_arrow(popover, false);
    }
    GtkWidget *child = gtk_scrolled_window_get_child(GTK_SCROLLED_WINDOW(scroll));
    bool compact = height < 240;
    if (compact) gtk_widget_add_css_class(GTK_WIDGET(popover), "phone-keyboard");
    else gtk_widget_remove_css_class(GTK_WIDGET(popover), "phone-keyboard");
    if (GTK_IS_BOX(child)) gtk_box_set_spacing(GTK_BOX(child), compact ? 2 : 6);
    gtk_widget_set_margin_top(child, compact ? 2 : 8);
    gtk_widget_set_margin_bottom(child, compact ? 2 : 8);
    gtk_widget_set_size_request(child, (int)MIN(320u, width - 48), -1);
    gtk_scrolled_window_set_max_content_height(GTK_SCROLLED_WINDOW(scroll), (int)height - (compact ? 16 : 32));
}

static calc_window_t *calc_phone_window(GtkApplication *application)
{
    calc_window_t *window = NULL;
    /* Auxiliary Help, function and answer windows do not carry the calculator's controller data. */
    for (GList *item = gtk_application_get_windows(application); item && !window; item = item->next)
        window = g_object_get_data(G_OBJECT(item->data), "calc-window");
    return window;
}

static void calc_phone_copy_rectangle(GVariantBuilder *areas, const graphene_rect_t *bounds, GtkWidget *owner)
{
    double dx, dy;
    gtk_native_get_surface_transform(GTK_NATIVE(owner), &dx, &dy);
    int x = (int)floor(bounds->origin.x - dx), y = (int)floor(bounds->origin.y - dy);
    int width = (int)ceil(bounds->size.width), height = (int)ceil(bounds->size.height);
    g_variant_builder_add(areas, "(iiii)", x, y, width, height);
}

static void calc_phone_copy(GSimpleAction *action, GVariant *parameter, gpointer data)
{
    calc_window_t *window = calc_phone_window(GTK_APPLICATION(data));
    if (!window || !window->phone) return;
    bool expanded = window->answer_window && gtk_widget_get_visible(window->answer_window);
    GtkWidget *owner = expanded ? window->answer_window : window->window;
    graphene_rect_t bounds;
    bool measured = expanded ? gtk_widget_compute_bounds(window->answer_scroll, owner, &bounds) :
                               calc_display_answer_copy_bounds(window->display, owner, &bounds);
    GVariantBuilder areas;
    g_variant_builder_init(&areas, G_VARIANT_TYPE("a(iiii)"));
    if (measured) calc_phone_copy_rectangle(&areas, &bounds, owner);
    else g_variant_builder_add(&areas, "(iiii)", 0, 0, 0, 0);
    GtkWidget *exclude[] = {window->answer_expand, window->footer};
    for (unsigned i = 0; !expanded && i < G_N_ELEMENTS(exclude); ++i)
        if (exclude[i] && gtk_widget_get_mapped(exclude[i]) && gtk_widget_compute_bounds(exclude[i], owner, &bounds))
            calc_phone_copy_rectangle(&areas, &bounds, owner);
    string_t *text = measured && g_variant_get_boolean(parameter) ? calc_copy_snapshot(window) : NULL;
    if (text) gdk_clipboard_set_text(gtk_widget_get_clipboard(window->window), string_c_str(text));
    g_simple_action_set_state(action, g_variant_new("(b@a(iiii)s)", expanded, g_variant_builder_end(&areas),
                                               text ? string_c_str(text) : ""));
    string_free(text);
}

static void calc_phone_copied(GSimpleAction *action, GVariant *parameter, gpointer data)
{
    calc_window_t *window = calc_phone_window(GTK_APPLICATION(data));
    bool copied = window && window->phone && g_variant_get_boolean(parameter);
    if (copied) calc_display_copy_confirm(window->display);
    g_simple_action_set_state(action, g_variant_new_boolean(copied));
}

static void calc_phone_theme(GSimpleAction *action, GVariant *parameter, gpointer data)
{
    (void)parameter;
    calc_window_t *window = calc_phone_window(GTK_APPLICATION(data));
    if (!window || !window->phone) return;
    unsigned index = gtk_drop_down_get_selected(GTK_DROP_DOWN(window->skin));
    string_t *css = calc_skin_palette_css(window->skins, index);
    if (css) g_simple_action_set_state(action, g_variant_new_string(string_c_str(css)));
    string_free(css);
}

static void calc_phone_panels_size(GSimpleAction *action, GVariant *parameter, gpointer data)
{
    calc_window_t *window = calc_phone_window(GTK_APPLICATION(data));
    unsigned width, height;
    g_variant_get(parameter, "(uu)", &width, &height);
    if (!window || !window->phone || width < 320 || width > 4096 || height < 96 || height > 4096) return;
    calc_chooser_set_phone_size(window->functions, width, height);
    calc_phone_menu_size(window->settings, width, height);
    g_simple_action_set_state(action, g_variant_new("(uuu)", width, height,
        calc_shortcuts_phone_columns(GTK_GRID(window->keypad))));
}

static void calc_phone_orientation(calc_window_t *window, bool landscape)
{
    if (window->phone_landscape == landscape) return;
    gtk_menu_button_popdown(GTK_MENU_BUTTON(window->settings));
    gtk_menu_button_popdown(GTK_MENU_BUTTON(calc_help_button(window->help)));
    gtk_widget_set_visible(window->header, !landscape);
    window->phone_landscape = landscape;
}

static void calc_phone_size(GSimpleAction *action, GVariant *parameter, gpointer data)
{
    calc_window_t *window = calc_phone_window(GTK_APPLICATION(data));
    unsigned width, height;
    g_variant_get(parameter, "(uu)", &width, &height);
    if (!window || !window->phone || width < 320 || width > 4096 || height < 240 || height > 4096) return;
    calc_shortcuts_set_phone_size(GTK_GRID(window->keypad), width - 8, height);
    bool landscape = calc_shortcuts_phone_columns(GTK_GRID(window->keypad)) == CALC_PHONE_KEYPAD_COLUMNS;
    calc_phone_orientation(window, landscape);
    calc_display_set_phone_landscape(window->display, landscape);
    calc_chooser_set_phone_size(window->functions, width, height);
    calc_phone_menu_size(window->settings, width, height);
    calc_help_set_phone_size(window->help, width, height);
    gtk_window_set_default_size(GTK_WINDOW(window->window), (int)width, (int)height);
    g_simple_action_set_state(action, g_variant_new("(uuu)", width, height,
        calc_shortcuts_phone_columns(GTK_GRID(window->keypad))));
}

/* Run one native application, with no HTTP server or embedded browser. */
int calc_gui_run(int argc, char **argv, const char *smoke_path)
{
    calc_gui_prepare_runtime();
    GWeakRef lifetimes[CALC_SMOKE_LIFETIMES];
    if (smoke_path)
        for (unsigned i = 0; i < CALC_SMOKE_LIFETIMES; ++i)
            g_weak_ref_init(&lifetimes[i], NULL);
    bool phone = !g_strcmp0(g_getenv("MARS_CALCULATOR_LAYOUT"), "phone");
    const char *phone_id = g_getenv("MARS_CALCULATOR_PHONE_ID");
    if (!phone_id || !g_application_id_is_valid(phone_id)) phone_id = "org.mars.marscalc.Phone";
    GApplicationFlags flags = smoke_path || (!phone && g_getenv("MARS_CALCULATOR_CONFIG")) ?
                              G_APPLICATION_NON_UNIQUE : G_APPLICATION_DEFAULT_FLAGS;
    GtkApplication *application = gtk_application_new(phone ? phone_id : "org.mars.marscalc", flags);
    if (phone) {
        GSimpleAction *copy = g_simple_action_new_stateful("phone-copy", G_VARIANT_TYPE_BOOLEAN,
            g_variant_new("(b@a(iiii)s)", false, g_variant_new_array(G_VARIANT_TYPE("(iiii)"), NULL, 0), ""));
        g_signal_connect(copy, "activate", G_CALLBACK(calc_phone_copy), application);
        g_action_map_add_action(G_ACTION_MAP(application), G_ACTION(copy));
        g_object_unref(copy);
        GSimpleAction *theme = g_simple_action_new_stateful("phone-theme", G_VARIANT_TYPE_BOOLEAN, g_variant_new_string(""));
        g_signal_connect(theme, "activate", G_CALLBACK(calc_phone_theme), application);
        g_action_map_add_action(G_ACTION_MAP(application), G_ACTION(theme));
        g_object_unref(theme);
        copy = g_simple_action_new_stateful("phone-copied", G_VARIANT_TYPE_BOOLEAN, g_variant_new_boolean(false));
        g_signal_connect(copy, "activate", G_CALLBACK(calc_phone_copied), application);
        g_action_map_add_action(G_ACTION_MAP(application), G_ACTION(copy));
        g_object_unref(copy);
        GSimpleAction *size = g_simple_action_new_stateful("phone-size", G_VARIANT_TYPE("(uu)"),
                                                         g_variant_new("(uuu)", 0u, 0u, 6u));
        g_signal_connect(size, "activate", G_CALLBACK(calc_phone_size), application);
        g_action_map_add_action(G_ACTION_MAP(application), G_ACTION(size));
        g_object_unref(size);
        size = g_simple_action_new_stateful("phone-panels-size", G_VARIANT_TYPE("(uu)"),
                                           g_variant_new("(uuu)", 0u, 0u, 6u));
        g_signal_connect(size, "activate", G_CALLBACK(calc_phone_panels_size), application);
        g_action_map_add_action(G_ACTION_MAP(application), G_ACTION(size));
        g_object_unref(size);
    }
    if (smoke_path)
        g_object_set_data(G_OBJECT(application), "calc-smoke-lifetimes", lifetimes);
    g_signal_connect(application, "activate", G_CALLBACK(calc_activate), (gpointer)smoke_path);
    int status = g_application_run(G_APPLICATION(application), argc, argv);
    if (g_object_get_data(G_OBJECT(application), "calc-smoke-failed"))
        status = 1;
    g_object_unref(application);
    if (smoke_path) {
        /* Finish font and tooltip callbacks while their display is still available, then verify actual release. */
        pango_cairo_font_map_set_default(NULL);
        gint64 deadline = g_get_monotonic_time() + 2 * G_TIME_SPAN_SECOND;
        while (g_get_monotonic_time() < deadline) {
            GObject *font_map = g_weak_ref_get(&lifetimes[CALC_SMOKE_FONT_MAP]);
            if (!font_map) break;
            g_object_unref(font_map);
            for (unsigned i = 0; i < 64 && g_main_context_pending(NULL); ++i)
                g_main_context_iteration(NULL, false);
            g_usleep(1000);
        }
    }
    calc_gui_release_runtime();
    if (smoke_path) {
        bool released = true;
        for (unsigned i = 0; i < CALC_SMOKE_LIFETIMES; ++i) {
            GObject *object = g_weak_ref_get(&lifetimes[i]);
            if (object) {
                g_printerr("Calculator retained GUI object at shutdown: %u (%s)\n", i, G_OBJECT_TYPE_NAME(object));
                released = false;
                g_object_unref(object);
            }
            g_weak_ref_clear(&lifetimes[i]);
        }
        g_print("Calculator GUI ownership: %s (window, styles, display, menus, icon and font map)\n",
                released ? "passed" : "failed");
        if (!released)
            status = 1;
    }
    return status;
}
