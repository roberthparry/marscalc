/**
 * @file capture_calc_guide.c
 * @brief Reproduce the Marscalc user guide's screenshots with native calculator windows.
 *
 * Runs on the Make target's isolated Xvfb display, using separate disposable preferences and sessions for
 * each scene, with disposable shared desktop data. Real
 * keyboard and pointer events enter the documented calculations and open the actual menus. Captures are
 * unmodified rendered pixels, framed to the calculator window or its visible popover. Native frame extents
 * exclude advertised resize borders and compositor shadows from window captures. This developer
 * tool owns its calculator children and never reads or changes the user's saved calculator settings.
 */
#include <X11/Xlib.h>
#include <X11/Xatom.h>
#include <X11/XKBlib.h>
#include <X11/Xutil.h>
#include <X11/keysym.h>
#include <dlfcn.h>
#include <gtk/gtk.h>
#include <signal.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "file-t.h"
#include "format-t.h"
#include "calc_session.h"

static Bool (*fake_key)(Display *, unsigned int, Bool, unsigned long);
static Bool (*fake_button)(Display *, unsigned int, Bool, unsigned long);
static Bool (*fake_motion)(Display *, int, int, int, unsigned long);

static bool capture_session(const string_t *preferences, const char *mode, const char *angle,
                            unsigned precision, bool stack)
{
    calc_t *calculator = calc_new();
    calc_session_view_t view = {.input = string_new(), .stack = stack};
    string_t *path = calc_session_path(preferences);
    bool ok = calculator && view.input && path &&
              calc_set_mode(calculator, !strcmp(mode, "rpn") ? CALC_RPN : CALC_INFIX) &&
              calc_set_angle_mode(calculator, !strcmp(angle, "degrees") ? CALC_DEGREES : CALC_RADIANS) &&
              calc_set_precision(calculator, precision) && calc_session_save(path, calculator, &view);
    string_free(path);
    calc_session_view_clear(&view);
    calc_free(calculator);
    return ok;
}

static void key(Display *display, KeySym symbol)
{
    unsigned code = XKeysymToKeycode(display, symbol);
    unsigned shift = XKeysymToKeycode(display, XK_Shift_L);
    bool shifted = symbol < 128 && XkbKeycodeToKeysym(display, code, 0, 0) != symbol;
    if (shifted)
        fake_key(display, shift, true, 0);
    fake_key(display, code, true, 0);
    fake_key(display, code, false, 0);
    if (shifted)
        fake_key(display, shift, false, 0);
    XFlush(display);
    usleep(25000);
}

static void type_text(Display *display, const char *text)
{
    for (const unsigned char *p = (const unsigned char *)text; *p; ++p)
        key(display, *p);
    usleep(300000);
}

static void click(Display *display, int x, int y)
{
    fake_motion(display, DefaultScreen(display), x, y, 0);
    fake_button(display, 1, true, 0);
    fake_button(display, 1, false, 0);
    XFlush(display);
    usleep(300000);
}

static Window calculator_window(Display *display, XWindowAttributes *geometry)
{
    for (unsigned attempt = 0; attempt < 500; ++attempt) {
        Window root, parent, *children = NULL, found = 0;
        unsigned count = 0;
        XQueryTree(display, DefaultRootWindow(display), &root, &parent, &children, &count);
        for (unsigned i = 0; i < count && !found; ++i) {
            char *name = NULL;
            if (XFetchName(display, children[i], &name) && name && !strcmp(name, "Mars Desktop Calculator") &&
                XGetWindowAttributes(display, children[i], geometry) && geometry->map_state == IsViewable)
                found = children[i];
            if (name)
                XFree(name);
        }
        if (children)
            XFree(children);
        if (found)
            return found;
        usleep(10000);
    }
    return 0;
}

static bool popup_geometry(Display *display, XWindowAttributes *geometry)
{
    Window root, parent, *children = NULL;
    unsigned count = 0;
    bool found = false;
    XQueryTree(display, DefaultRootWindow(display), &root, &parent, &children, &count);
    for (unsigned i = 0; i < count; ++i) {
        XWindowAttributes candidate;
        if (XGetWindowAttributes(display, children[i], &candidate) && candidate.override_redirect &&
            candidate.map_state == IsViewable &&
            (!found || candidate.width * candidate.height > geometry->width * geometry->height)) {
            *geometry = candidate;
            found = true;
        }
    }
    if (children)
        XFree(children);
    return found;
}

static bool capture(Display *display, const XWindowAttributes *area, const string_t *path)
{
    if (area->x < 0 || area->y < 0 || area->width <= 0 || area->height <= 0)
        return false;
    XImage *source = XGetImage(display, DefaultRootWindow(display), area->x, area->y,
                               (unsigned)area->width, (unsigned)area->height, AllPlanes, ZPixmap);
    if (!source)
        return false;
    size_t stride = (size_t)area->width * 4;
    unsigned char *pixels = g_malloc(stride * (size_t)area->height);
    for (int y = 0; y < area->height; ++y) {
        for (int x = 0; x < area->width; ++x) {
            unsigned long pixel = XGetPixel(source, x, y);
            unsigned char *target = pixels + (size_t)y * stride + (size_t)x * 4;
            target[0] = (unsigned char)(pixel >> 16);
            target[1] = (unsigned char)(pixel >> 8);
            target[2] = (unsigned char)pixel;
            target[3] = 255;
        }
    }
    XDestroyImage(source);
    GBytes *bytes = g_bytes_new_take(pixels, stride * (size_t)area->height);
    GdkTexture *texture = gdk_memory_texture_new(area->width, area->height, GDK_MEMORY_R8G8B8A8, bytes, stride);
    bool ok = gdk_texture_save_to_png(texture, string_c_str(path));
    g_object_unref(texture);
    g_bytes_unref(bytes);
    return ok;
}

static bool content_geometry(Display *display, Window window, XWindowAttributes *area)
{
    Atom property = XInternAtom(display, "_GTK_FRAME_EXTENTS", true), type = None;
    unsigned char *data = NULL;
    unsigned long count = 0, remaining = 0;
    int format = 0;
    if (property == None)
        return true;
    if (XGetWindowProperty(display, window, property, 0, 4, false, XA_CARDINAL,
                           &type, &format, &count, &remaining, &data) != Success)
        return false;
    bool absent = type == None && !count && !remaining;
    bool ok = absent || (type == XA_CARDINAL && format == 32 && count == 4 && !remaining);
    if (ok && !absent) {
        const unsigned long *edges = (const unsigned long *)data;
        ok = edges[0] < (unsigned)area->width && edges[1] < (unsigned)area->width - edges[0] &&
             edges[2] < (unsigned)area->height && edges[3] < (unsigned)area->height - edges[2];
        if (ok) {
            area->x += (int)edges[0];
            area->y += (int)edges[2];
            area->width -= (int)(edges[0] + edges[1]);
            area->height -= (int)(edges[2] + edges[3]);
        }
    }
    if (data)
        XFree(data);
    return ok;
}

static void prepare_infix(Display *display, const XWindowAttributes *main)
{
    (void)main;
    type_text(display, "2+3*4");
    key(display, XK_Return);
}

static void prepare_percent(Display *display, const XWindowAttributes *main)
{
    (void)main;
    type_text(display, "1");
    key(display, XK_Return);
    usleep(300000);
    type_text(display, "2");
    key(display, XK_slash);
    usleep(300000);
    key(display, XK_percent);
}

static void prepare_stack(Display *display, const XWindowAttributes *main)
{
    type_text(display, "2");
    key(display, XK_Return);
    usleep(300000);
    type_text(display, "3");
    key(display, XK_Return);
    usleep(300000);
    type_text(display, "4");
    click(display, main->x + main->width * 9 / 12, main->y + 226);
}

static void prepare_complex(Display *display, const XWindowAttributes *main)
{
    (void)main;
    type_text(display, "sqrt(2)+sqrt(3)*i");
    key(display, XK_Return);
}

static void prepare_fraction(Display *display, const XWindowAttributes *main)
{
    type_text(display, "beta(7,8)");
    key(display, XK_Return);
    usleep(300000);
    click(display, main->x + main->width * 7 / 12, main->y + main->height - 45);
}

static void resize_calculator(Display *display, unsigned width, unsigned height)
{
    XWindowAttributes geometry;
    Window window = calculator_window(display, &geometry);
    if (window) {
        XResizeWindow(display, window, width, height);
        XFlush(display);
        usleep(400000);
    }
}

static void prepare_stack_space(Display *display, const XWindowAttributes *main)
{
    prepare_stack(display, main);
    /* Select the pending entry without changing the committed stack or invoking a calculator test route. */
    fake_key(display, XKeysymToKeycode(display, XK_Control_L), true, 0);
    key(display, XK_a);
    fake_key(display, XKeysymToKeycode(display, XK_Control_L), false, 0);
    type_text(display, "1");
    /* Enter the complex example through ordinary RPN keys; arithmetic characters execute in this mode. */
    static const KeySym sequence[] = {
        XK_Return, XK_3, XK_slash, XK_2, XK_Return, XK_3, XK_slash, XK_i, XK_Return, XK_asterisk, XK_plus
    };
    for (unsigned i = 0; i < sizeof sequence / sizeof *sequence; ++i) {
        key(display, sequence[i]);
        usleep(300000);
    }
    /* Keep a long imaginary component in Y and a short one in X to illustrate both unit placements. */
    static const KeySym short_imaginary[] = {
        XK_1, XK_Return, XK_3, XK_slash, XK_2, XK_Return, XK_i, XK_Return, XK_asterisk, XK_plus
    };
    for (unsigned i = 0; i < sizeof short_imaginary / sizeof *short_imaginary; ++i) {
        key(display, short_imaginary[i]);
        usleep(300000);
    }
    resize_calculator(display, 800, 815);
}

static void prepare_scientific_stack(Display *display, const XWindowAttributes *main)
{
    prepare_stack_space(display, main);
    resize_calculator(display, 1280, 1054);
}

static void prepare_dms(Display *display, const XWindowAttributes *main)
{
    type_text(display, "12.5");
    key(display, XK_Return);
    usleep(300000);
    click(display, main->x + 270, main->y + 347);
}

static void prepare_settings(Display *display, const XWindowAttributes *main)
{
    click(display, main->x + main->width - 170, main->y + 27);
}

static void prepare_functions(Display *display, const XWindowAttributes *main)
{
    click(display, main->x + 410, main->y + 347);
    XWindowAttributes popup = {0};
    if (!popup_geometry(display, &popup))
        return;
    click(display, popup.x + 100, popup.y + 35);
    type_text(display, "zetainv");
    click(display, popup.x + 120, popup.y + 80);
}

static bool close_calculator(Display *display, Window window, pid_t child)
{
    if (window) {
        XEvent event = {0};
        event.xclient.type = ClientMessage;
        event.xclient.window = window;
        event.xclient.message_type = XInternAtom(display, "WM_PROTOCOLS", false);
        event.xclient.format = 32;
        event.xclient.data.l[0] = (long)XInternAtom(display, "WM_DELETE_WINDOW", false);
        XSendEvent(display, window, false, NoEventMask, &event);
        XFlush(display);
    }
    int status = 0;
    for (unsigned attempt = 0; attempt < 500; ++attempt) {
        if (waitpid(child, &status, WNOHANG) == child)
            return WIFEXITED(status) && !WEXITSTATUS(status);
        usleep(10000);
    }
    kill(child, SIGTERM);
    waitpid(child, &status, 0);
    return false;
}

/* Capture documented scenes on a disposable display, preserving only the requested PNG files. */
int main(int argc, char **argv)
{
    if (argc != 4 && argc != 5)
        return 2;
    void *xtest = dlopen("libXtst.so.6", RTLD_NOW | RTLD_LOCAL);
    if (!xtest)
        return 1;
    fake_key = dlsym(xtest, "XTestFakeKeyEvent");
    fake_button = dlsym(xtest, "XTestFakeButtonEvent");
    fake_motion = dlsym(xtest, "XTestFakeMotionEvent");
    Display *display = XOpenDisplay(NULL);
    if (!display || !fake_key || !fake_button || !fake_motion) {
        if (display)
            XCloseDisplay(display);
        dlclose(xtest);
        return 1;
    }
    static const struct {
        const char *name, *mode, *angle;
        unsigned skin, width, height, precision;
        bool popup, stack;
        void (*prepare)(Display *, const XWindowAttributes *);
    } scenes[] = {
        {"startup-saturn",    "rpn",   "radians", 5,  830,  942, 320, false, true,  NULL             },
        {"infix-earth",       "infix", "radians", 0,  640,  774, 256, false, false, prepare_infix    },
        {"rpn-neptune",       "rpn",   "radians", 6,  640,  774, 256, false, false, prepare_percent  },
        {"fraction-earth",    "infix", "radians", 0,  640,  774, 256, false, false, prepare_fraction },
        {"angles-mars",       "infix", "degrees", 1,  640,  774, 256, false, false, prepare_dms      },
        {"settings-mars",     "infix", "degrees", 1,  640,  774, 256, true,  false, prepare_settings },
        {"functions-neptune", "infix", "radians", 6,  640,  774, 256, true,  false, prepare_functions},
        {"wide-earth",        "infix", "radians", 0, 1100,  774, 256, false, false, prepare_infix    },
        {"tall-neptune",      "infix", "radians", 6,  640, 1134, 256, false, false, prepare_infix    },
        {"numeric-saturn",    "rpn",   "degrees", 5, 1280,  954, 256, false, false, prepare_percent  },
        {"answer-saturn",     "infix", "radians", 5,  640,  774, 256, false, false, prepare_complex  },
        {"stack-saturn",      "rpn",   "radians", 5,  640,  720, 256, false, false, prepare_stack      },
        {"stack-space-saturn","rpn",   "radians", 5,  640,  720, 256, false, false, prepare_stack_space},
        {"scientific_stack_saturn", "rpn", "radians", 5, 640, 720, 256, false, false, prepare_scientific_stack},
        {"scientific_infix_earth", "infix", "radians", 0, 1100, 874, 256, false, false, prepare_complex}
    };
    bool ok = true;
    for (unsigned i = 0; ok && i < sizeof scenes / sizeof *scenes; ++i) {
        /* The optional name selects one of this small, fixed catalogue of screenshot scenes. */
        if (argc == 5 && strcmp(argv[4], scenes[i].name))
            continue;
        string_t *path = fmt_string("{work}/{name}.conf", FMT(work, argv[3]), FMT(name, scenes[i].name));
        string_t *record = fmt_string("mode={mode}\nprecision={precision}\nskin={skin}\nangle={angle}\n"
                                      "width={width}\nheight={height}\n",
                                      FMT(mode, scenes[i].mode), FMT(skin, scenes[i].skin), FMT(angle, scenes[i].angle),
                                      FMT(width, scenes[i].width), FMT(height, scenes[i].height),
                                      FMT(precision, scenes[i].precision));
        file_t *preferences = path ? file_new(path) : NULL;
        ok = preferences && record && file_write_all_text(preferences, record) &&
             !setenv("MARS_CALCULATOR_CONFIG", string_c_str(path), 1);
        file_free(preferences);
        ok = ok && capture_session(path, scenes[i].mode, scenes[i].angle, scenes[i].precision, scenes[i].stack);
        string_free(record);
        string_free(path);
        if (!ok)
            break;
        pid_t child = fork();
        if (!child) {
            execl(argv[1], argv[1], (char *)NULL);
            _exit(127);
        }
        if (child < 0) {
            ok = false;
            break;
        }
        XWindowAttributes main = {0}, area = {0};
        Window window = calculator_window(display, &main);
        if (window) {
            usleep(300000);
            if (scenes[i].prepare)
                scenes[i].prepare(display, &main);
            fake_motion(display, DefaultScreen(display), 950, 1150, 0);
            XFlush(display);
            usleep(400000);
            ok = scenes[i].popup ? popup_geometry(display, &area) :
                 XGetWindowAttributes(display, window, &area) && content_geometry(display, window, &area);
            string_t *output = fmt_string("{directory}/{name}.png", FMT(directory, argv[2]), FMT(name, scenes[i].name));
            ok = output && ok && capture(display, &area, output);
            fmt_print("Screenshot: {output}\n", FMT(output));
            string_free(output);
        } else
            ok = false;
        ok = close_calculator(display, window, child) && ok;
    }
    XCloseDisplay(display);
    dlclose(xtest);
    return !ok;
}
