/**
 * @file calc_help_usage.c
 * @brief Orientation to native Help, practising beside the calculator and reading the function reference.
 *
 * The first page includes a screenshot of its own Help window, with the selected navigation item and
 * the screenshot visible inside it. The complete nested illustration is one packaged PNG, captured by an
 * offline developer tool. Opening Help only loads that still image; no runtime capture or refresh callbacks
 * are installed. All instructions and the search index share immutable prose records.
 */
#include <gtk/gtk.h>
#include <math.h>

#include "file-t.h"
#include "format-t.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_gui_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_usage_internal.h"

typedef struct {
    const char *heading, *text, *infix_text;
} calc_help_usage_section_t;

static const char introduction[] =
    "Choose a topic from the list or Topics screen, or search above. On a phone, close Help to return to the "
    "calculator; reopening Help keeps your place. On a desktop, place the windows side by side and click "
    "the calculator before typing.";

static const calc_help_usage_section_t sections[] = {
    {
        "Find what you need",
        "Start with Getting started, then explore RPN and the stack for worked calculations and practice exercises. "
        "Search matches topic text, names, aliases, symbols and descriptions. Clear the search to restore the full "
        "topic list. Scroll the page to see the rest of a topic.",
        "Start with Getting started, then explore Key sequence entry for worked calculations and practice exercises. "
        "Search matches topic text, names, aliases, symbols and descriptions. Clear the search to restore the full "
        "topic list. Scroll the page to see the rest of a topic."
    },
    {
        "Follow an example on your calculator",
        "The illustrated calculator keys show what to press; they do not perform calculations here. In an "
        "interactive example, click Next key to see the next press and display; Previous key goes back. "
        "Press that illustrated key on your calculator to practise. Pending entry is separate from the committed "
        "stack, with X at the bottom. Switch on Stack to keep your own operands visible above the entry while "
        "practising. The formula stays visible as you scroll. Try the exercises yourself, then "
        "use Show answer to reveal the result, working and suggested keys.",
        "In an interactive example, click Next key to see the next key and the single display after it; Previous "
        "key goes back. Use the centred Keyboard / Keypad switch: type the illustrated keyboard character, or "
        "click the illustrated calculator button. The expression remains in the display until Enter or = evaluates "
        "it. The formula stays visible as you scroll. Try the exercises yourself, "
        "then use Show answer to reveal the result and working. Exploring Help leaves your calculation unchanged."
    },
    {
        "Read the function reference",
        "Each entry shows its mathematical keypad label, typed function call, explanation and instructions "
        "for the current entry mode. Follow the shown operand order, then use the keypad when available or choose "
        "the function from the calculator's ƒ(x) menu.",
        "Each entry shows its mathematical keypad label, typed function call and explanation. Type the call with "
        "your values, close its parentheses and press = or keyboard Enter to evaluate it. You can also use the "
        "keypad when available, or choose the function from the calculator's ƒ(x) menu."
    },
    {
        "What the green ticks mean",
        "A bold green ✓ means the function is available from the calculator's current keypad. This includes "
        "functions reached by pressing Inv, Hyp or both, even when those modifiers are currently off; the entry "
        "states which settings you need. A missing tick means there is no current keypad shortcut, not that the "
        "function is unavailable. You can still use ƒ(x) or type its call. Enlarging the calculator can reveal "
        "more shortcuts, and the ticks update to match.", NULL
    },
    {
        "Keep the guide alongside your work",
        "The examples follow your current entry mode and DEG or RAD angle convention. Changing an "
        "angle setting refreshes the worked lesson, so it starts again at its first key. Help follows the selected "
        "skin and needs no internet connection. F1 opens Help; Escape closes it. Reopening Help keeps its topic "
        "and window size for this application session. Keyboard shortcuts describes physical keyboard keys, "
        "rather than the calculator's on-screen keypad.", NULL
    },
};

static GtkWidget *calc_usage_label(const char *text, const char *style)
{
    GtkWidget *label = gtk_label_new(text);
    gtk_label_set_wrap(GTK_LABEL(label), true);
    gtk_label_set_xalign(GTK_LABEL(label), 0);
    gtk_label_set_selectable(GTK_LABEL(label), true);
    if (style) gtk_widget_add_css_class(label, style);
    return label;
}

static GtkSizeRequestMode calc_usage_image_request(GtkWidget *widget)
{
    (void)widget;
    return GTK_SIZE_REQUEST_HEIGHT_FOR_WIDTH;
}

static void calc_usage_image_measure(GtkWidget *widget, GtkOrientation orientation, int for_size,
                                     int *minimum, int *natural, int *minimum_baseline, int *natural_baseline)
{
    GtkWidget *picture = gtk_widget_get_first_child(widget);
    if (orientation == GTK_ORIENTATION_HORIZONTAL) {
        gtk_widget_measure(picture, orientation, for_size, minimum, natural, minimum_baseline, natural_baseline);
        return;
    }
    GdkPaintable *image = gtk_picture_get_paintable(GTK_PICTURE(picture));
    double ratio = image ? gdk_paintable_get_intrinsic_aspect_ratio(image) : 1.5;
    int width = for_size >= 0 ? for_size : image ? gdk_paintable_get_intrinsic_width(image) : 600;
    *minimum = *natural = (int)ceil(MAX(width, 1) / (ratio > 0 ? ratio : 1.5));
    if (minimum_baseline) *minimum_baseline = -1;
    if (natural_baseline) *natural_baseline = -1;
}

static void calc_usage_image_allocate(GtkWidget *widget, int width, int height, int baseline)
{
    gtk_widget_allocate(gtk_widget_get_first_child(widget), width, height, baseline, NULL);
}

/* Present the same native Help window inside its first topic, followed by practical navigation instructions. */
GtkWidget *calc_help_usage_new(bool rpn)
{
    GtkWidget *page = gtk_box_new(GTK_ORIENTATION_VERTICAL, 14);
    gtk_widget_set_name(page, "marscalc-help-usage");
    gtk_box_append(GTK_BOX(page), calc_usage_label(introduction, NULL));
    string_t *assets = calc_assets_directory();
    string_t *path = assets ? fmt_string("{assets}/help-usage.png", FMT(assets)) : NULL;
    file_t *file = path ? file_new(path) : NULL;
    GtkWidget *picture = gtk_picture_new();
    if (file && file_exists(file)) gtk_picture_set_filename(GTK_PICTURE(picture), string_c_str(path));
    file_free(file); string_free(path); string_free(assets);
    gtk_widget_set_name(picture, "marscalc-help-recursive-screenshot");
    gtk_accessible_update_property(GTK_ACCESSIBLE(picture), GTK_ACCESSIBLE_PROPERTY_LABEL,
        "Screenshot of this Help window, with How to use this Help selected and the same screenshot nested inside", -1);
    gtk_picture_set_can_shrink(GTK_PICTURE(picture), true);
    gtk_picture_set_content_fit(GTK_PICTURE(picture), GTK_CONTENT_FIT_CONTAIN);
    gtk_widget_set_hexpand(picture, true);
    /* Reserve height from the available width: a vertically scrolling page otherwise reduces a shrinkable
     * picture to zero height. The custom layout changes geometry only; the displayed PNG stays untouched. */
    GtkWidget *image = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 0);
    gtk_box_append(GTK_BOX(image), picture);
    gtk_widget_set_layout_manager(image, gtk_custom_layout_new(calc_usage_image_request,
                                 calc_usage_image_measure, calc_usage_image_allocate));
    gtk_box_append(GTK_BOX(page), image);
    gtk_box_append(GTK_BOX(page), calc_usage_label(
        "The Help window with this first topic selected. The nested views are all part of one still image.", "caption"));
    for (size_t i = 0; i < G_N_ELEMENTS(sections); ++i) {
        gtk_box_append(GTK_BOX(page), calc_usage_label(sections[i].heading, "settings-heading"));
        if (i == 3) {
            GtkWidget *legend = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 10);
            gtk_box_append(GTK_BOX(legend), calc_usage_label("✓", "help-keypad-tick"));
            gtk_box_append(GTK_BOX(legend), calc_usage_label("Available from the current keypad", NULL));
            gtk_box_append(GTK_BOX(page), legend);
        }
        const char *text = !rpn && sections[i].infix_text ? sections[i].infix_text : sections[i].text;
        gtk_box_append(GTK_BOX(page), calc_usage_label(text, NULL));
    }
    return page;
}

/* Keep search aligned with the actual instructions, including the tick's meaning and modifier availability. */
char *calc_help_usage_search(bool rpn)
{
    GString *text = g_string_new(introduction);
    g_string_append(text, "\nScreenshot recursive image selected first topic");
    for (size_t i = 0; i < G_N_ELEMENTS(sections); ++i) {
        const char *prose = !rpn && sections[i].infix_text ? sections[i].infix_text : sections[i].text;
        g_string_append_printf(text, "\n%s\n%s", sections[i].heading, prose);
    }
    return g_string_free(text, false);
}
