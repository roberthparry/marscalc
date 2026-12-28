/**
 * @file test_calc_settings_input.c
 * @brief Real-input regression checks for calculator settings and nested-selector dismissal.
 *
 * Runs against one disposable calculator on an isolated Xvfb display at scale one. Pointer and keyboard
 * events exercise the cog after actual selector activation, rather than calling close callbacks directly.
 * Header precision buttons must step without opening Settings. Precision track clicks move one offered step
 * in either direction while thumb dragging remains native; above-range custom precision is adopted explicitly.
 * A resize, normal close and independent relaunch verify that window dimensions survive between launches.
 * Skin changes must notify desktop caches while preserving the launcher's icon identity and running-state association.
 * A separate private D-Bus session verifies that repeat launches share one desktop process and window,
 * waiting for the remote activation to finish before checking normal window shutdown.
 * The Make target owns temporary preferences; this fixture owns its calculator child processes. No user
 * settings or test database are read or written. XTEST is loaded dynamically so ordinary calculator builds and
 * controller tests need neither the XTEST library nor its development headers.
 * Rendered button positions come from read-only fixture observations. Separate precision, menu and session
 * modes retain the same assertions when verification jobs have bounded execution times.
 */
#include <X11/Xlib.h>
#include <X11/keysym.h>
#include <X11/Xatom.h>
#include <dlfcn.h>
#include <gio/gdesktopappinfo.h>
#include <signal.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "file-t.h"
#include "format-t.h"
#include "calc_preferences.h"
#include "calc_session.h"

static Bool (*fake_key)(Display *, unsigned int, Bool, unsigned long);
static Bool (*fake_button)(Display *, unsigned int, Bool, unsigned long);
static Bool (*fake_motion)(Display *, int, int, int, unsigned long);
static unsigned desktop_changes;

static bool click_published_control(Display *display, Window window, const char *property_name,
                                     unsigned position_count, unsigned index, const char *caption)
{
    for (unsigned attempt = 0; attempt < 100; ++attempt) {
        Atom property = XInternAtom(display, property_name, true);
        Atom type = None;
        int format = 0;
        unsigned long count = 0, remaining = 0;
        unsigned char *bytes = NULL;
        XWindowAttributes bounds = {0};
        bool ok = property != None &&
                  XGetWindowProperty(display, window, property, 0, position_count, false, XA_CARDINAL,
                                                         &type, &format, &count, &remaining, &bytes) == Success &&
                  type == XA_CARDINAL && format == 32 && count == position_count && !remaining &&
                  XGetWindowAttributes(display, window, &bounds);
        if (ok) {
            const unsigned long *positions = (const unsigned long *)bytes;
            int x = (int)positions[index], y = (int)positions[index + 1];
            ok = x >= 0 && x < bounds.width && y >= 0 && y < bounds.height;
            if (ok) {
                printf("%s pointer target: %d, %d within %d x %d\n", caption,
                       x, y, bounds.width, bounds.height);
                fake_motion(display, DefaultScreen(display), bounds.x + x, bounds.y + y, 0);
                fake_button(display, 1, true, 0);
                fake_button(display, 1, false, 0);
                XFlush(display);
            }
        }
        if (bytes)
            XFree(bytes);
        if (ok) {
            usleep(250000);
            return true;
        }
        usleep(10000);
    }
    fprintf(stderr, "Rendered %s control was not available.\n", caption);
    return false;
}

static bool click_header_precision(Display *display, Window window, bool more)
{
    return click_published_control(display, window, "_MARS_CALC_TEST_PRECISION_POSITIONS", 4, more ? 2 : 0,
                                     more ? "Header plus" : "Header minus");
}
static GIcon *desktop_icon_identity;
static bool desktop_identity_stable = true;

static void desktop_changed(GAppInfoMonitor *monitor, gpointer data)
{
    (void)monitor;
    (void)data;
    ++desktop_changes;
    if (desktop_icon_identity) {
        GDesktopAppInfo *current = g_desktop_app_info_new("org.mars.marscalc.desktop");
        desktop_identity_stable = current &&
            g_icon_equal(desktop_icon_identity, g_app_info_get_icon(G_APP_INFO(current))) && desktop_identity_stable;
        g_clear_object(&current);
    }
    /* Querying the catalogue rearms GIO's coalesced desktop-change notification. */
    GList *applications = g_app_info_get_all();
    g_list_free_full(applications, g_object_unref);
}

static void observe_desktop(void)
{
    while (g_main_context_iteration(NULL, false))
        ;
}

static unsigned popup_count(Display *display, XWindowAttributes *first)
{
    Window root, parent, *children = NULL;
    unsigned count = 0, popups = 0;
    XQueryTree(display, DefaultRootWindow(display), &root, &parent, &children, &count);
    for (unsigned i = 0; i < count; ++i) {
        XWindowAttributes attributes;
        if (XGetWindowAttributes(display, children[i], &attributes) && attributes.override_redirect &&
            attributes.map_state == IsViewable) {
            if (!popups && first)
                *first = attributes;
            ++popups;
        }
    }
    if (children)
        XFree(children);
    return popups;
}

static bool expect(Display *display, const char *step, unsigned count)
{
    unsigned actual = popup_count(display, NULL);
    /* Mapping follows GTK's frame clock. Wait for the original input to settle without replaying it. */
    gint64 deadline = g_get_monotonic_time() + 2 * G_TIME_SPAN_SECOND;
    while (actual != count && g_get_monotonic_time() < deadline) {
        usleep(20000);
        observe_desktop();
        actual = popup_count(display, NULL);
    }
    printf("%s: %u popup(s), expected %u\n", step, actual, count);
    fflush(stdout);
    return actual == count;
}

static void click(Display *display, int x, int y)
{
    fake_motion(display, DefaultScreen(display), x, y, 0);
    fake_button(display, 1, True, 0);
    XFlush(display);
    usleep(50000);
    fake_button(display, 1, False, 0);
    XFlush(display);
    usleep(200000);
    observe_desktop();
}

static void click_settings(Display *display, Window window)
{
    XWindowAttributes geometry = {0};
    if (XGetWindowAttributes(display, window, &geometry))
        click(display, geometry.x + geometry.width - 170, geometry.y + 27);
}

static void escape(Display *display)
{
    unsigned code = XKeysymToKeycode(display, XK_Escape);
    fake_key(display, code, True, 0);
    fake_key(display, code, False, 0);
    XFlush(display);
    usleep(200000);
    observe_desktop();
}

static void key(Display *display, KeySym symbol)
{
    unsigned code = XKeysymToKeycode(display, symbol);
    fake_key(display, code, True, 0);
    fake_key(display, code, False, 0);
    XFlush(display);
    usleep(200000);
    observe_desktop();
}

static bool expect_precision_for(const char *step, unsigned expected, gint64 timeout)
{
    string_t *path = calc_preferences_path();
    calc_preferences_t preferences = {0};
    bool loaded = false;
    gint64 deadline = g_get_monotonic_time() + timeout;
    do {
        loaded = path && calc_preferences_load(path, &preferences);
        if (loaded && preferences.precision == expected) {
            /* The preferences rename precedes GTK sensitivity/allocation updates on a loaded virtual display.
             * Let those frames settle without replaying the input or weakening the expected value. */
            usleep(250000);
            break;
        }
        usleep(20000);
        observe_desktop();
    } while (g_get_monotonic_time() < deadline);
    printf("%s: %u bits, expected %u\n", step, preferences.precision, expected);
    fflush(stdout);
    string_free(path);
    return loaded && preferences.precision == expected;
}

static bool expect_precision(const char *step, unsigned expected)
{
    return expect_precision_for(step, expected, 3 * G_TIME_SPAN_SECOND);
}

static int precision_custom_y(const XWindowAttributes *popup)
{
    return popup->y + popup->height - 51;
}

static bool precision_track_bounds_ready(Display *display, XWindowAttributes *bounds, unsigned long *stamp,
                                        int *thumb_x, int *thumb_y)
{
    Window root, parent, *children = NULL;
    unsigned count = 0;
    bool found = false;
    XQueryTree(display, DefaultRootWindow(display), &root, &parent, &children, &count);
    Atom property = XInternAtom(display, "_MARS_CALC_TEST_TRACK_BOUNDS", false);
    for (unsigned i = 0; !found && i < count; ++i) {
        XWindowAttributes popup;
        if (!XGetWindowAttributes(display, children[i], &popup) || popup.map_state != IsViewable)
            continue;
        Atom type;
        int format;
        unsigned long items, remaining;
        unsigned char *bytes = NULL;
        if (XGetWindowProperty(display, children[i], property, 0, 8, false, XA_CARDINAL,
                               &type, &format, &items, &remaining, &bytes) == Success &&
            type == XA_CARDINAL && format == 32 && items == 8) {
            unsigned long *values = (unsigned long *)bytes;
            bounds->x = popup.x + (int)values[0];
            bounds->y = popup.y + (int)values[1];
            bounds->width = (int)values[2];
            bounds->height = (int)values[3];
            unsigned long now = (unsigned long)(g_get_monotonic_time() / 1000) & 0xffffffffUL;
            *stamp = values[5];
            *thumb_x = popup.x + (int)values[6];
            *thumb_y = popup.y + (int)values[7];
            found = bounds->width > 0 && bounds->height > 0 && values[4] &&
                    ((now - *stamp) & 0xffffffffUL) < 200;
        }
        if (bytes)
            XFree(bytes);
    }
    if (children)
        XFree(children);
    return found;
}

static bool precision_track_geometry(Display *display, XWindowAttributes *bounds, int *thumb_x, int *thumb_y)
{
    gint64 deadline = g_get_monotonic_time() + 5 * G_TIME_SPAN_SECOND;
    XWindowAttributes previous = {0};
    unsigned long previous_stamp = 0;
    int previous_thumb_x = 0, previous_thumb_y = 0;
    do {
        unsigned long stamp = 0;
        int current_thumb_x = 0, current_thumb_y = 0;
        if (precision_track_bounds_ready(display, bounds, &stamp, &current_thumb_x, &current_thumb_y)) {
            /* Require two fresh, matching allocations rather than coordinates left by an earlier frame. */
            if (stamp != previous_stamp && previous_stamp && bounds->x == previous.x && bounds->y == previous.y &&
                bounds->width == previous.width && bounds->height == previous.height &&
                current_thumb_x == previous_thumb_x && current_thumb_y == previous_thumb_y) {
                if (thumb_x) *thumb_x = current_thumb_x;
                if (thumb_y) *thumb_y = current_thumb_y;
                return true;
            }
            previous = *bounds;
            previous_stamp = stamp;
            previous_thumb_x = current_thumb_x;
            previous_thumb_y = current_thumb_y;
        } else {
            previous_stamp = 0;
        }
        usleep(20000);
        observe_desktop();
    } while (g_get_monotonic_time() < deadline);
    return false;
}

static bool precision_track_bounds(Display *display, XWindowAttributes *bounds)
{
    return precision_track_geometry(display, bounds, NULL, NULL);
}

/* Precision text can resize or reposition its popup; target the current allocation for each input. */
static bool click_precision_track(Display *display, bool right)
{
    XWindowAttributes track = {0};
    if (!precision_track_bounds(display, &track))
        return false;
    /* Stay outside the thumb even when it is close to an end of the track. */
    click(display, right ? track.x + track.width - 2 : track.x + 1, track.y + track.height / 2);
    return true;
}

static bool precision_custom(Display *display, unsigned value, bool digits, unsigned expected)
{
    XWindowAttributes popup = {0};
    if (popup_count(display, &popup) != 1)
        return false;
    /* The spin entry grows for six-digit values; the units and Apply controls remain right-aligned. */
    click(display, popup.x + popup.width - 135, precision_custom_y(&popup));
    if (!expect(display, "Precision units selector opens", 2))
        return false;
    key(display, XK_Home);
    if (digits)
        key(display, XK_Down);
    key(display, XK_Return);
    if (!expect(display, "Precision units selector closes", 1))
        return false;
    if (popup_count(display, &popup) != 1)
        return false;
    click(display, popup.x + 60, precision_custom_y(&popup));
    unsigned control = XKeysymToKeycode(display, XK_Control_L);
    fake_key(display, control, True, 0);
    key(display, XK_a);
    fake_key(display, control, False, 0);
    XFlush(display);
    string_t *text = fmt_string("{value}", FMT(value));
    if (!text)
        return false;
    for (const unsigned char *cursor = (const unsigned char *)string_c_str(text); *cursor; ++cursor)
        key(display, *cursor);
    string_free(text);
    if (popup_count(display, &popup) != 1)
        return false;
    click(display, popup.x + popup.width - 60, precision_custom_y(&popup));
    return expect_precision(digits ? "Apply custom digits" : "Apply custom bits", expected);
}

static bool precision_overflow(Display *display, bool restored)
{
    XWindowAttributes popup = {0};
    if (popup_count(display, &popup) != 1)
        return false;
    if (restored) {
        if (!expect_precision("Restored above-range precision is retained", 8192))
            return false;
        if (!click_precision_track(display, true)) return false;
        if (!expect_precision("First restored thumb click adopts the maximum", 6656))
            return false;
        if (!click_precision_track(display, false)) return false;
        if (!expect_precision("Restored precision then steps normally", 6592))
            return false;
    }
    static const struct { unsigned value, bits; bool digits, thumb; } cases[] = {
        {  6657,   6657, false, false},
        {  8192,   8192, false, true },
        {262144, 262144, false, false},
        {  2004,   6657, true,  true },
        {  3000,   9965, true,  false}
    };
    for (unsigned i = 0; i < sizeof cases / sizeof *cases; ++i) {
        if (!precision_custom(display, cases[i].value, cases[i].digits, cases[i].bits))
            return false;
        if (!click_precision_track(display, cases[i].thumb)) return false;
        if (!expect_precision("First above-range slider click adopts 6656 bits without stepping", 6656))
            return false;
        if (!click_precision_track(display, false)) return false;
        if (!expect_precision("Second slider click takes the first normal step", 6592))
            return false;
        if (!click_precision_track(display, false)) return false;
        if (!expect_precision("Third slider click continues normal stepping", 6528))
            return false;
    }
    if (!precision_custom(display, 8192, false, 8192))
        return false;
    XWindowAttributes track = {0};
    if (!precision_track_bounds(display, &track))
        return false;
    int thumb = track.x + track.width - 15, y = track.y + track.height / 2;
    /* Queue both clicks together so reapplying the unchanged value cancels the debounced slider request. */
    for (unsigned i = 0; i < 2; ++i) {
        fake_motion(display, DefaultScreen(display), i ? popup.x + popup.width - 60 : thumb,
                    i ? precision_custom_y(&popup) : y, 0);
        fake_button(display, 1, True, 0);
        fake_button(display, 1, False, 0);
    }
    XFlush(display);
    usleep(500000);
    observe_desktop();
    if (!expect_precision("Reapplying custom precision cancels the pending slider reset", 8192))
        return false;
    if (!click_precision_track(display, false)) return false;
    if (!expect_precision("Cancelled adoption restores first-click maximum selection", 6656) ||
        !precision_custom(display, 6656, false, 6656))
        return false;
    if (!click_precision_track(display, false)) return false;
    if (!expect_precision("An exact maximum needs no extra adoption click", 6592) ||
        !precision_custom(display, 1000, false, 1000))
        return false;
    if (!click_precision_track(display, false)) return false;
    return expect_precision("An in-range custom value still steps immediately", 960) &&
           precision_custom(display, 256, false, 256);
}

static bool precision_track(Display *display)
{
    XWindowAttributes popup = {0};
    if (popup_count(display, &popup) != 1)
        return false;
    bool ok = expect_precision("Initial precision before track clicks", 256);
    if (!click_precision_track(display, true)) return false;
    ok = expect_precision("Far-right track click advances one step", 320) && ok;
    if (!click_precision_track(display, true)) return false;
    ok = expect_precision("Repeated track click advances only one more step", 384) && ok;
    if (!click_precision_track(display, false)) return false;
    ok = expect_precision("Far-left track click goes back one step", 320) && ok;
    if (!ok)
        return false;
    static const unsigned lower[] = {256, 192, 106, 53};
    for (unsigned i = 0; i < sizeof lower / sizeof *lower; ++i) {
        /* At low precision the thumb covers the left end of the short track; use its focused keyboard action. */
        key(display, XK_Left);
        ok = expect_precision("Track and keyboard share the low-precision sequence", lower[i]) && ok;
        if (!ok)
            return false;
    }
    key(display, XK_Left);
    ok = expect_precision("Track stays at its lower bound", 53) && ok;
    if (!click_precision_track(display, true)) return false;
    ok = expect_precision("Track leaves the lower bound by one step", 106) && ok;
    key(display, XK_End);
    ok = expect_precision("Keyboard End retains the slider's upper bound", 6656) && ok;
    key(display, XK_Right);
    ok = expect_precision("Slider stays at its upper bound", 6656) && ok;
    key(display, XK_Home);
    ok = expect_precision("Keyboard Home retains the slider's lower bound", 53) && ok;
    /* Press the thumb at the lower bound, then send genuine motion with the primary button held. */
    XWindowAttributes track = {0};
    int thumb = 0, y = 0;
    if (!precision_track_geometry(display, &track, &thumb, &y))
        return false;
    fake_motion(display, DefaultScreen(display), thumb, y, 0);
    fake_button(display, 1, True, 0);
    /* Let GTK establish its native thumb grab before XTEST starts moving the pointer. */
    XFlush(display);
    usleep(100000);
    for (unsigned i = 1; i <= 12; ++i) {
        fake_motion(display, DefaultScreen(display), thumb + track.width * i / 12, y, 0);
        XFlush(display);
        usleep(30000);
    }
    /* Let the final motion reach GTK's frame clock while the button is still held. */
    usleep(50000);
    fake_button(display, 1, False, 0);
    XFlush(display);
    ok = expect_precision("Thumb dragging can still make a large precision change", 6656) && ok;
    key(display, XK_Home);
    ok = expect_precision("Keyboard resets precision after dragging", 53) && ok;
    static const unsigned higher[] = {106, 192, 256};
    for (unsigned i = 0; i < sizeof higher / sizeof *higher; ++i) {
        key(display, XK_Right);
        ok = expect_precision("Arrow keys retain ordinary one-step adjustment", higher[i]) && ok;
    }
    return ok;
}

static Window wait_named_window(Display *display, XWindowAttributes *main, const char *title)
{
    Window found = 0;
    for (unsigned attempt = 0; attempt < 500 && !found; ++attempt) {
        Window root, parent, *children = NULL;
        unsigned count = 0;
        XQueryTree(display, DefaultRootWindow(display), &root, &parent, &children, &count);
        for (unsigned i = 0; i < count && !found; ++i) {
            char *name = NULL;
            if (XFetchName(display, children[i], &name) && name &&
                !strcmp(name, title) && XGetWindowAttributes(display, children[i], main) &&
                main->map_state == IsViewable)
                found = children[i];
            if (name)
                XFree(name);
        }
        if (children)
            XFree(children);
        if (!found)
            usleep(10000);
    }
    return found;
}

static Window wait_window(Display *display, XWindowAttributes *main)
{
    return wait_named_window(display, main, "Mars Desktop Calculator");
}

static bool help_shortcut(Display *display, Window calculator)
{
    XSetInputFocus(display, calculator, RevertToParent, CurrentTime);
    XFlush(display);
    key(display, XK_F1);
    XWindowAttributes attributes = {0};
    Window help = wait_named_window(display, &attributes, "Marscalc Help");
    bool visible = help != 0;
    if (help) {
        /* Mapping and the window manager's focus transfer are separate events on the virtual display. */
        XSetInputFocus(display, help, RevertToParent, CurrentTime);
        XFlush(display);
        escape(display);
        if (!XGetWindowAttributes(display, help, &attributes)) return false;
        visible = attributes.map_state != IsViewable;
    }
    printf("F1 opens Help; Escape returns to calculator: %s\n", visible ? "passed" : "failed");
    XSetInputFocus(display, calculator, RevertToParent, CurrentTime);
    XFlush(display);
    return visible;
}

static void request_close(Display *display, Window window)
{
    if (window) {
        XEvent event = {0};
        event.xclient.type = ClientMessage;
        event.xclient.window = window;
        event.xclient.message_type = XInternAtom(display, "WM_PROTOCOLS", False);
        event.xclient.format = 32;
        event.xclient.data.l[0] = (long)XInternAtom(display, "WM_DELETE_WINDOW", False);
        XSendEvent(display, window, False, NoEventMask, &event);
        XFlush(display);
    }
}

static bool close_calculator(Display *display, Window window, pid_t child)
{
    request_close(display, window);
    int status = 0;
    for (unsigned attempt = 0; attempt < 200; ++attempt) {
        pid_t result = waitpid(child, &status, WNOHANG);
        if (result == child)
            return WIFEXITED(status) && !WEXITSTATUS(status);
        if (result < 0)
            return false;
        usleep(10000);
    }
    kill(child, SIGTERM);
    waitpid(child, &status, 0);
    return false;
}

static bool restore_size(Display *display, const char *executable, unsigned width, unsigned height)
{
    pid_t child = fork();
    if (!child) {
        execl(executable, executable, (char *)NULL);
        _exit(127);
    }
    if (child < 0)
        return false;
    XWindowAttributes main = {0};
    Window window = wait_window(display, &main);
    bool ok = window && main.width == (int)width && main.height == (int)height;
    printf("Window size after reopening: %d x %d; expected %u x %u: %s\n", main.width, main.height,
            width, height, ok ? "passed" : "failed");
    return close_calculator(display, window, child) && ok;
}

static bool session_same(calc_t *first, calc_t *second)
{
    bool ok = calc_mode(first) == calc_mode(second) && calc_precision(first) == calc_precision(second) &&
              calc_angle_mode(first) == calc_angle_mode(second) && calc_depth(first) == calc_depth(second);
    number_t a = calc_result(first), b = calc_result(second);
    ok = num_eq(a, b) && num_get_prec_bits(a) == num_get_prec_bits(b) && ok;
    num_destroy(&b);
    num_destroy(&a);
    for (size_t i = 0; ok && i < calc_depth(first); ++i) {
        a = calc_stack_value(first, i);
        b = calc_stack_value(second, i);
        ok = num_eq(a, b) && num_get_prec_bits(a) == num_get_prec_bits(b);
        num_destroy(&b);
        num_destroy(&a);
    }
    return ok;
}

static bool session_window(Display *display, const char *executable, unsigned action,
                            const string_t *path, calc_t **calculator, calc_session_view_t *view)
{
    pid_t child = fork();
    if (!child) {
        execl(executable, executable, (char *)NULL);
        _exit(127);
    }
    if (child < 0)
        return false;
    XWindowAttributes geometry = {0};
    Window window = wait_window(display, &geometry);
    /* Opening restores focus to the editable display, including beneath the stack pane. */
    if (window && action == 1)
        key(display, XK_Return);
    if (window && action == 2) {
        fake_key(display, XKeysymToKeycode(display, XK_Control_L), True, 0);
        key(display, XK_z);
        fake_key(display, XKeysymToKeycode(display, XK_Control_L), False, 0);
        XFlush(display);
    }
    if (window && action == 5) {
        fake_key(display, XKeysymToKeycode(display, XK_Control_L), True, 0);
        key(display, XK_y);
        fake_key(display, XKeysymToKeycode(display, XK_Control_L), False, 0);
        XFlush(display);
    }
    if (window && action == 4) {
        /* Each shortcut completes a worker transaction; its clone must carry the opposite history. */
        for (unsigned i = 0; i < 4; ++i) {
            fake_key(display, XKeysymToKeycode(display, XK_Control_L), True, 0);
            if (i == 1) fake_key(display, XKeysymToKeycode(display, XK_Shift_L), True, 0);
            key(display, i == 3 ? XK_y : XK_z);
            if (i == 1) fake_key(display, XKeysymToKeycode(display, XK_Shift_L), False, 0);
            fake_key(display, XKeysymToKeycode(display, XK_Control_L), False, 0);
            XFlush(display);
            usleep(250000);
        }
    }
    bool protected = true;
    if (window && action == 6)
        protected = click_header_precision(display, window, true) &&
                    /* The worker has a ten-second deadline; use the existing smoke completion budget. */
                    expect_precision_for("Whole-stack replay advances the header precision", 384,
                                           15 * G_TIME_SPAN_SECOND);
    if (window && action == 3) {
        string_t *backup_path = fmt_string("{path}.guard", FMT(path));
        string_t *block_path = fmt_string("{path}/block", FMT(path));
        string_t *text = string_new_with("block replacement while closing");
        file_t *session = file_new(path), *backup = backup_path ? file_new(backup_path) : NULL;
        file_t *block = block_path ? file_new(block_path) : NULL;
        bool moved = session && backup && file_move(session, backup, false);
        bool directory = moved && file_create_directory(session, 0700, false);
        bool ready = directory && block && text && file_write_all_text(block, text);
        if (ready) {
            request_close(display, window);
            usleep(400000);
        }
        int status = 0;
        bool alive = waitpid(child, &status, WNOHANG) == 0;
        XWindowAttributes actual = {0};
        protected = ready && alive && XGetWindowAttributes(display, window, &actual) && actual.map_state == IsViewable;
        if (block && file_exists(block))
            protected = file_delete(block) && protected;
        if (directory)
            protected = file_remove_directory(session) && protected;
        if (moved)
            protected = file_move(backup, session, false) && protected;
        file_free(block);
        file_free(backup);
        file_free(session);
        string_free(text);
        string_free(block_path);
        string_free(backup_path);
        if (!alive)
            return false;
    }
    usleep(200000);
    bool closed = close_calculator(display, window, child), found = false;
    return window && protected && closed && calc_session_load(path, calculator, view, &found) && found;
}

static bool session_reopen(Display *display, const char *executable)
{
    string_t *preferences = calc_preferences_path(), *path = calc_session_path(preferences);
    calc_t *source = calc_new(), *restored = calc_new();
    calc_session_view_t view = {.input = string_new_with("12"),
        .drafts = {string_new_with("1e-"), string_new_with("12")}, .editing = true,
        .stack = true, .inverse = true, .hyperbolic = true, .cursor = 1, .anchor = 0};
    calc_session_view_t loaded = {0};
    bool ok = path && source && restored && calc_set_mode(source, CALC_RPN) && calc_set_precision(source, 777) &&
              calc_enter(source, "rand()") && calc_action(source, "ms") && calc_enter(source, "1/3") &&
              calc_session_save(path, source, &view);
    ok = ok && session_window(display, executable, 0, path, &restored, &loaded) && session_same(source, restored) &&
         loaded.stack && loaded.editing && loaded.inverse && loaded.hyperbolic &&
         loaded.cursor == 1 && loaded.anchor == 0 && !string_compare(view.input, loaded.input) &&
         !string_compare(view.drafts[0], loaded.drafts[0]);
    printf("Calculation after reopening: %s (random sample, exact fraction, pending entry, drafts, stack and Inv/Hyp)\n",
           ok ? "passed" : "failed");
    ok = ok && session_window(display, executable, 1, path, &restored, &loaded) && calc_enter(source, "12") &&
         session_same(source, restored) && !loaded.editing && loaded.stack;
    printf("Enter after reopening: %s (pending operand committed once; stack stays enabled)\n", ok ? "passed" : "failed");
    ok = ok && session_window(display, executable, 4, path, &restored, &loaded) && session_same(source, restored);
    printf("Undo and Redo shortcuts: %s (Ctrl+Z, Ctrl+Shift+Z and Ctrl+Y survive worker cloning)\n",
           ok ? "passed" : "failed");
    ok = ok && session_window(display, executable, 2, path, &restored, &loaded) && calc_action(source, "undo") &&
         session_same(source, restored) && loaded.stack;
    printf("Undo after reopening: %s\n", ok ? "passed" : "failed");
    ok = ok && session_window(display, executable, 5, path, &restored, &loaded) && calc_action(source, "redo") &&
         session_same(source, restored) && loaded.stack;
    printf("Redo after reopening: %s (an Undo saved by the preceding process remains redoable)\n",
           ok ? "passed" : "failed");
    calc_session_view_clear(&view);
    view.input = string_new();
    view.stack = true;
    const calc_presentation_t presentations[] = {CALC_FRACTION, CALC_PERCENT, CALC_DMS};
    ok = calc_set_mode(source, CALC_INFIX) && calc_enter(source, "1/2") && ok;
    for (unsigned i = 0; ok && i < sizeof presentations / sizeof *presentations; ++i) {
        view.presentation = presentations[i];
        ok = calc_session_save(path, source, &view) && session_window(display, executable, 0, path, &restored, &loaded) &&
             session_same(source, restored) && !loaded.editing && loaded.stack &&
             loaded.presentation == presentations[i];
    }
    printf("Answer presentations after reopening: %s (fraction, percent and DMS; Stack stays enabled in Infix)\n",
           ok ? "passed" : "failed");
    ok = ok && session_window(display, executable, 3, path, &restored, &loaded) && session_same(source, restored) &&
         loaded.presentation == CALC_DMS;
    printf("Failed session save: %s (window stays open; retry retains the calculation)\n", ok ? "passed" : "failed");
    calc_session_view_clear(&view);
    view.stack = true;
    view.presentation = CALC_DECIMAL;
    ok = ok && calc_set_mode(source, CALC_RPN) && calc_enter(source, "factorial(1000000)") &&
         calc_action(source, "ms") && calc_session_save(path, source, &view) &&
         session_window(display, executable, 0, path, &restored, &loaded) && session_same(source, restored);
    number_t large = calc_result(restored);
    ok = !num_is_exact(large) && ok;
    num_destroy(&large);
    ok = ok && calc_action(source, "mr") && calc_action(restored, "mr") && session_same(source, restored);
    printf("Maximum factorial close/reopen: %s (rounded result and MS restored; ordinary compact numeric storage)\n",
           ok ? "passed" : "failed");
    ok = ok && calc_action(source, "clear") && calc_set_precision(source, 320);
    for (unsigned i = 0; ok && i < 4; ++i)
        ok = calc_enter(source, "partition(1000000)");
    ok = ok && calc_action(source, "ms") && calc_session_save(path, source, &view) &&
         session_window(display, executable, 6, path, &restored, &loaded) && calc_set_precision(source, 384) &&
         session_same(source, restored);
    printf("Whole-stack precision replay: %s (four large partition calculations; header pointer, save and reopen)\n",
           ok ? "passed" : "failed");
    calc_session_view_clear(&loaded);
    calc_session_view_clear(&view);
    calc_free(restored);
    calc_free(source);
    string_free(path);
    string_free(preferences);
    return ok;
}

static bool wait_activation(Display *display, Window window, unsigned long minimum, unsigned long *observed)
{
    Atom property = XInternAtom(display, "_MARS_CALC_TEST_COMPLETED_ACTIVATIONS", false);
    for (unsigned attempt = 0; attempt < 500; ++attempt) {
        Atom type = None;
        int format = 0;
        unsigned long count = 0, remaining = 0;
        unsigned char *bytes = NULL;
        bool ready = XGetWindowProperty(display, window, property, 0, 1, false, XA_CARDINAL,
                                        &type, &format, &count, &remaining, &bytes) == Success &&
                     type == XA_CARDINAL && format == 32 && count == 1 && !remaining;
        if (ready) {
            *observed = *(const unsigned long *)bytes;
            ready = *observed >= minimum;
        }
        if (bytes)
            XFree(bytes);
        if (ready)
            return true;
        usleep(10000);
    }
    fprintf(stderr, "Calculator activation did not complete before the window-close check.\n");
    return false;
}

static bool single_instance(Display *display, const char *executable)
{
    pid_t primary = fork();
    if (!primary) {
        execl(executable, executable, (char *)NULL);
        _exit(127);
    }
    if (primary < 0)
        return false;
    XWindowAttributes geometry = {0};
    Window window = wait_window(display, &geometry);
    unsigned long before = 0, after = 0;
    bool ok = window && wait_activation(display, window, 0, &before);
    pid_t remote = ok ? fork() : -1;
    if (!remote) {
        execl(executable, executable, (char *)NULL);
        _exit(127);
    }
    bool exited = false;
    int status = 0;
    for (unsigned attempt = 0; remote > 0 && attempt < 500; ++attempt) {
        if (waitpid(remote, &status, WNOHANG) == remote) {
            exited = true;
            break;
        }
        usleep(10000);
    }
    if (remote > 0 && !exited) {
        kill(remote, SIGTERM);
        waitpid(remote, &status, 0);
    }
    ok = exited && WIFEXITED(status) && !WEXITSTATUS(status) && waitpid(primary, NULL, WNOHANG) == 0 && ok;
    /* A remote process can exit before its queued activate signal is handled by the primary application. */
    ok = ok && wait_activation(display, window, before + 1, &after);
    Window root, parent, *children = NULL;
    unsigned count = 0, calculators = 0;
    XQueryTree(display, DefaultRootWindow(display), &root, &parent, &children, &count);
    for (unsigned i = 0; i < count; ++i) {
        char *name = NULL;
        if (XFetchName(display, children[i], &name) && name && !strcmp(name, "Mars Desktop Calculator"))
            ++calculators;
        if (name)
            XFree(name);
    }
    if (children)
        XFree(children);
    ok = calculators == 1 && ok;
    printf("Repeated desktop launch: %s (remote exits; one calculator window remains)\n", ok ? "passed" : "failed");
    bool closed = close_calculator(display, window, primary);
    printf("Primary closes after activation: %s\n", closed ? "passed" : "failed");
    return closed && ok;
}

/* Check actual popup mapping and resize persistence, closing only the fixture's own calculator windows. */
int main(int argc, char **argv)
{
    bool single = argc == 3 && !strcmp(argv[2], "--single-instance");
    bool precision_only = argc == 3 && !strcmp(argv[2], "--precision-track");
    bool overflow_only = argc == 3 && !strcmp(argv[2], "--precision-overflow");
    bool session_only = argc == 3 && !strcmp(argv[2], "--session-reopen");
    bool storage_only = argc == 3 && !strcmp(argv[2], "--private-storage");
    bool menus_only = argc == 3 && !strcmp(argv[2], "--menus");
    if (argc != 2 && !single && !precision_only && !overflow_only && !session_only && !storage_only && !menus_only)
        return 2;
    void *xtest = dlopen("libXtst.so.6", RTLD_NOW | RTLD_LOCAL);
    if (!xtest) {
        fputs("GUI input tests require the XTEST runtime library (libxtst6).\n", stderr);
        return 1;
    }
    fake_key = dlsym(xtest, "XTestFakeKeyEvent");
    fake_button = dlsym(xtest, "XTestFakeButtonEvent");
    fake_motion = dlsym(xtest, "XTestFakeMotionEvent");
    if (!fake_key || !fake_button || !fake_motion) {
        dlclose(xtest);
        return 1;
    }
    Display *display = XOpenDisplay(NULL);
    if (!display) {
        dlclose(xtest);
        return 1;
    }
    if (single) {
        bool ok = single_instance(display, argv[1]);
        XCloseDisplay(display);
        dlclose(xtest);
        return !ok;
    }
    if (session_only) {
        bool ok = session_reopen(display, argv[1]);
        XCloseDisplay(display);
        dlclose(xtest);
        return !ok;
    }
    GAppInfoMonitor *monitor = g_app_info_monitor_get();
    g_signal_connect(monitor, "changed", G_CALLBACK(desktop_changed), NULL);
    GList *applications = g_app_info_get_all();
    g_list_free_full(applications, g_object_unref);
    if (!storage_only) {
        string_t *path = calc_preferences_path();
        calc_preferences_t preferences;
        calc_preferences_defaults(&preferences);
        /* Precision gestures use an explicit compact fixture independently of fresh-launch defaults. */
        preferences.mode = CALC_INFIX;
        preferences.precision = overflow_only ? 8192 : 256;
        preferences.skin = 0;
        preferences.width = 640;
        preferences.height = 720;
        bool saved = path && calc_preferences_save(path, &preferences);
        string_free(path);
        if (!saved) {
            g_object_unref(monitor);
            XCloseDisplay(display);
            dlclose(xtest);
            return 1;
        }
    }
    pid_t child = fork();
    if (!child) {
        execl(argv[1], argv[1], (char *)NULL);
        _exit(127);
    }
    if (child < 0) {
        XCloseDisplay(display);
        g_object_unref(monitor);
        dlclose(xtest);
        return 1;
    }
    XWindowAttributes main = {0};
    Window found = wait_window(display, &main);
    if (!found) {
        kill(child, SIGTERM);
        waitpid(child, NULL, 0);
        XCloseDisplay(display);
        g_object_unref(monitor);
        dlclose(xtest);
        return 1;
    }
    usleep(200000);
    if (storage_only) {
        Atom property = XInternAtom(display, "_MARS_CALC_TEST_VISIBLE_KEYS", false), type;
        int format;
        unsigned long items, remaining, keys = 0;
        for (unsigned attempt = 0; keys != 80 && attempt < 100; ++attempt) {
            unsigned char *bytes = NULL;
            if (XGetWindowProperty(display, found, property, 0, 1, false, XA_CARDINAL,
                                   &type, &format, &items, &remaining, &bytes) == Success &&
                type == XA_CARDINAL && format == 32 && items == 1)
                keys = *(unsigned long *)bytes;
            if (bytes)
                XFree(bytes);
            if (keys != 80)
                usleep(20000);
        }
        bool expanded = keys == 80;
        printf("Fresh-launch full keypad: %s (%lu visible controls)\n", expanded ? "passed" : "failed", keys);
        XResizeWindow(display, found, 820, 930);
        XFlush(display);
        usleep(300000);
        bool resized = XGetWindowAttributes(display, found, &main) && main.width == 820 && main.height == 930;
        printf("Restricted storage window resize: %s\n", resized ? "passed" : "failed");
        bool closed = close_calculator(display, found, child);
        printf("Restricted storage normal close: %s\n", closed ? "passed" : "failed");
        string_t *preferences = calc_preferences_path();
        string_t *session = preferences ? calc_session_path(preferences) : NULL;
        calc_t *calculator = calc_new();
        calc_session_view_t view = {0};
        bool saved = false;
        bool defaults = closed && session && calculator &&
                        calc_session_load(session, &calculator, &view, &saved) && saved && view.stack &&
                        calc_mode(calculator) == CALC_RPN && calc_precision(calculator) == 320;
        printf("Fresh-launch RPN, 97-digit precision and Stack state: %s\n", defaults ? "passed" : "failed");
        calc_session_view_clear(&view);
        calc_free(calculator);
        string_free(session);
        string_free(preferences);
        bool ok = expanded && resized && closed && defaults && restore_size(display, argv[1], 820, 930) &&
                  session_reopen(display, argv[1]);
        g_object_unref(monitor);
        XCloseDisplay(display);
        dlclose(xtest);
        return !ok;
    }
    GDesktopAppInfo *registered = g_desktop_app_info_new("org.mars.marscalc.desktop");
    if (registered) {
        GIcon *icon = g_app_info_get_icon(G_APP_INFO(registered));
        if (icon)
            desktop_icon_identity = g_object_ref(icon);
        g_object_unref(registered);
    }
    bool ok = expect(display, "Initially closed", 0);
    ok = help_shortcut(display, found) && ok;
    if (!overflow_only) {
        ok = click_header_precision(display, found, true) &&
             expect_precision("Header plus advances without opening Settings", 320) &&
             expect(display, "Header plus keeps Settings closed", 0) && ok;
        ok = click_header_precision(display, found, false) &&
             expect_precision("Header minus restores the preceding step", 256) &&
             expect(display, "Header minus keeps Settings closed", 0) && ok;
    }
    click_settings(display, found);
    ok = expect(display, "Cog opens", 1) && ok;
    bool precision_ok = menus_only || (overflow_only ? precision_overflow(display, true) : precision_track(display));
    if (precision_ok && !precision_only && !overflow_only && !menus_only)
        precision_ok = precision_overflow(display, false);
    ok = precision_ok && ok;
    if (precision_only || overflow_only) {
        ok = close_calculator(display, found, child) && ok;
        g_clear_object(&desktop_icon_identity);
        g_object_unref(monitor);
        XCloseDisplay(display);
        dlclose(xtest);
        return !ok;
    }
    escape(display);
    ok = expect(display, "Escape closes", 0) && ok;
    click_settings(display, found);
    ok = expect(display, "Cog reopens", 1) && ok;
    click_settings(display, found);
    ok = expect(display, "Second cog click closes", 0) && ok;
    click_settings(display, found);
    ok = expect(display, "Cog opens before outside click", 1) && ok;
    click(display, main.x + 30, main.y + 180);
    ok = expect(display, "Outside click closes", 0) && ok;
    if (popup_count(display, NULL))
        escape(display);
    click_settings(display, found);
    XWindowAttributes popup = {0};
    ok = popup_count(display, &popup) == 1 && ok;
    click(display, popup.x + popup.width - 35, popup.y + 45);
    ok = expect(display, "Close button closes", 0) && ok;
    click_settings(display, found);
    ok = popup_count(display, &popup) == 1 && ok;
    click(display, popup.x + 75, precision_custom_y(&popup));
    escape(display);
    ok = expect(display, "Escape from custom precision closes", 0) && ok;
    click_settings(display, found);
    ok = popup_count(display, &popup) == 1 && ok;
    click(display, popup.x + popup.width - 100, popup.y + 160);
    ok = expect(display, "Nested angle selector opens", 2) && ok;
    escape(display);
    ok = expect(display, "Escape closes nested selector", 1) && ok;
    escape(display);
    ok = expect(display, "Next Escape closes settings", 0) && ok;
    /* Entry, angles and skin stay at the top; precision controls follow the bottom of the panel. */
    const int selector_rows[] = {110, 170, 230};
    const char *selector_names[] = {"Entry mode", "Angles", "Skin", "Precision units"};
    unsigned before_skin = 0;
    for (unsigned setting = 0; setting < sizeof selector_names / sizeof *selector_names; ++setting) {
        if (setting == 2)
            before_skin = desktop_changes;
        for (unsigned selection = 0; selection < 2; ++selection) {
            click_settings(display, found);
            ok = expect(display, "Settings opens before selection", 1) && ok;
            popup_count(display, &popup);
            int control_x = popup.x + popup.width - (setting == 3 ? 135 : 100);
            click(display, control_x, setting == 3 ? precision_custom_y(&popup) : popup.y + selector_rows[setting]);
            ok = expect(display, selector_names[setting], 2) && ok;
            key(display, selection ? XK_Up : XK_Down);
            key(display, XK_Return);
            ok = expect(display, "Selection closes its selector", 1) && ok;
            click_settings(display, found);
            ok = expect(display, "Cog closes Settings after selection", 0) && ok;
            if (popup_count(display, NULL))
                escape(display);
        }
    }
    bool refreshed = desktop_changes > before_skin;
    printf("Desktop launcher icon change notifications: %s\n", refreshed ? "passed" : "failed");
    printf("Dock icon identity across skin changes: %s\n",
           desktop_icon_identity && desktop_identity_stable ? "passed" : "failed");
    ok = refreshed && desktop_icon_identity && desktop_identity_stable && ok;
    for (unsigned custom = 0; custom < 2; ++custom) {
        click_settings(display, found);
        popup_count(display, &popup);
        if (custom) {
            click(display, popup.x + 170, precision_custom_y(&popup));
            click(display, popup.x + popup.width - 60, precision_custom_y(&popup));
        } else
            ok = click_precision_track(display, true) && ok;
        click_settings(display, found);
        ok = expect(display, "Cog closes Settings after changing precision", 0) && ok;
    }
    ok = click_published_control(display, found, "_MARS_CALC_TEST_FUNCTION_POSITION", 2, 0, "Functions") && ok;
    ok = expect(display, "Functions opens", 1) && ok;
    escape(display);
    ok = expect(display, "Escape closes Functions", 0) && ok;
    unsigned width = 820, height = 930;
    XResizeWindow(display, found, width, height);
    XFlush(display);
    usleep(300000);
    bool resized = XGetWindowAttributes(display, found, &main) && main.width == (int)width && main.height == (int)height;
    ok = resized && ok;
    bool closed = close_calculator(display, found, child);
    if (closed && resized)
        ok = restore_size(display, argv[1], width, height) && ok;
    if (closed && resized && !menus_only)
        ok = session_reopen(display, argv[1]) && ok;
    XCloseDisplay(display);
    g_object_unref(monitor);
    g_clear_object(&desktop_icon_identity);
    dlclose(xtest);
    return !(ok && closed);
}
