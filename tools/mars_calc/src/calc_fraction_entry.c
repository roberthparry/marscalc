/**
 * @file calc_fraction_entry.c
 * @brief Lossless keypad and keyboard entry of ordinary fractions and mixed numbers.
 *
 * A first fraction separator raises the numerator; a second turns the two completed fields into a whole
 * part and a new numerator. Digits remain editable Unicode text, not rounded numeric values. Only the
 * token at the cursor is inspected. Completed single-glyph fractions expand again when edited, preserving
 * every typed digit, while unfinished fields survive the existing draft and session mechanisms unchanged.
 * The neighbouring token also supplies the mixed-number key cue, shared with native Help illustrations.
 */
#include <limits.h>
#include <string.h>

#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_fraction_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_fraction_entry_internal.h"

typedef struct {
    GtkTextIter first, last;
    char *whole, *numerator, *denominator;
    unsigned numerator_start, numerator_end, denominator_start;
    bool fraction, glyph;
} calc_fraction_fields_t;

static const gunichar fraction_superscripts[10] = {0x2070, 0xb9, 0xb2, 0xb3, 0x2074, 0x2075, 0x2076, 0x2077, 0x2078, 0x2079};
/* Direct indexing follows the two contiguous Unicode fraction blocks; there are no unused entries. */
static const unsigned char fraction_numerators[18]   = {1, 1, 3, 1, 1, 1, 1, 2, 1, 2, 3, 4, 1, 5, 1, 3, 5, 7};
static const unsigned char fraction_denominators[18] = {4, 2, 4, 7, 9, 10, 3, 3, 5, 5, 5, 5, 6, 6, 8, 8, 8, 8};

static int fraction_glyph_index(gunichar c)
{
    if (c >= 0xbc && c <= 0xbe)
        return (int)(c - 0xbc);
    return c >= 0x2150 && c <= 0x215e ? (int)(c - 0x2150 + 3) : -1;
}

static int fraction_digit(gunichar c, bool superscript)
{
    if (!superscript)
        return c >= 0x2080 && c <= 0x2089 ? (int)(c - 0x2080) : -1;
    if (c == 0xb9) return 1;
    if (c == 0xb2 || c == 0xb3) return (int)(c - 0xb2 + 2);
    if (c == 0x2070) return 0;
    return c >= 0x2074 && c <= 0x2079 ? (int)(c - 0x2074 + 4) : -1;
}

static bool fraction_character(gunichar c)
{
    return (c >= '0' && c <= '9') || c == 0x2044 || fraction_digit(c, true) >= 0 ||
           fraction_digit(c, false) >= 0 || fraction_glyph_index(c) >= 0;
}

static bool fraction_encoded_neighbour(GtkTextIter at)
{
    gunichar next = gtk_text_iter_get_char(&at);
    if (next >= 128 && fraction_character(next)) return true;
    if (!gtk_text_iter_backward_char(&at)) return false;
    gunichar previous = gtk_text_iter_get_char(&at);
    return previous >= 128 && fraction_character(previous);
}

static void fraction_fields_clear(calc_fraction_fields_t *fields)
{
    g_free(fields->whole);
    g_free(fields->numerator);
    g_free(fields->denominator);
}

static bool fraction_boundary(GtkTextIter first)
{
    if (!gtk_text_iter_backward_char(&first)) return true;
    gunichar c = gtk_text_iter_get_char(&first);
    if (c == '+' || c == '-') {
        if (gtk_text_iter_backward_char(&first)) {
            c = gtk_text_iter_get_char(&first);
            if (c == 'e' || c == 'E') return false;
        }
        return true;
    }
    return !g_unichar_isalnum(c) && c != '.' && c != '_' && !rune_is_fraction(rune_from_value(c));
}

static bool fraction_fields(GtkTextIter cursor, unsigned extra, calc_fraction_fields_t *fields)
{
    *fields = (calc_fraction_fields_t){.first = cursor, .last = cursor};
    GtkTextIter previous = cursor;
    while (gtk_text_iter_backward_char(&previous) && fraction_character(gtk_text_iter_get_char(&previous)))
        fields->first = previous;
    while (fraction_character(gtk_text_iter_get_char(&fields->last)))
        gtk_text_iter_forward_char(&fields->last);
    unsigned count = (unsigned)(gtk_text_iter_get_offset(&fields->last) - gtk_text_iter_get_offset(&fields->first));
    if (!count || count > CALC_INPUT_LIMIT || extra > CALC_INPUT_LIMIT - count || !fraction_boundary(fields->first))
        return false;
    /* The single glyph ⅒ expands to two denominator digits before any new key is applied. */
    unsigned capacity = count + extra + 2;
    fields->whole = g_new0(char, capacity);
    fields->numerator = g_new0(char, capacity);
    fields->denominator = g_new0(char, capacity);
    GtkTextIter at = fields->first;
    unsigned used = 0;
    while (gtk_text_iter_get_char(&at) >= '0' && gtk_text_iter_get_char(&at) <= '9') {
        fields->whole[used++] = (char)gtk_text_iter_get_char(&at);
        gtk_text_iter_forward_char(&at);
    }
    if (gtk_text_iter_equal(&at, &fields->last)) return true;
    fields->fraction = true;
    if (used && gtk_text_iter_get_char(&at) == 0x2044) {
        /* Older saved drafts used ordinary digits on both sides of the fraction slash. */
        strcpy(fields->numerator, fields->whole);
        *fields->whole = '\0';
        fields->numerator_start = (unsigned)gtk_text_iter_get_offset(&fields->first);
        fields->numerator_end = (unsigned)gtk_text_iter_get_offset(&at);
        gtk_text_iter_forward_char(&at);
        fields->denominator_start = (unsigned)gtk_text_iter_get_offset(&at);
        used = 0;
        while (gtk_text_iter_get_char(&at) >= '0' && gtk_text_iter_get_char(&at) <= '9') {
            fields->denominator[used++] = (char)gtk_text_iter_get_char(&at);
            gtk_text_iter_forward_char(&at);
        }
        return gtk_text_iter_equal(&at, &fields->last);
    }
    fields->numerator_start = (unsigned)gtk_text_iter_get_offset(&at);
    int glyph = fraction_glyph_index(gtk_text_iter_get_char(&at));
    if (glyph >= 0) {
        unsigned denominator = fraction_denominators[glyph];
        fields->numerator[0] = (char)('0' + fraction_numerators[glyph]);
        fields->denominator[0] = denominator == 10 ? '1' : (char)('0' + denominator);
        if (denominator == 10) fields->denominator[1] = '0';
        fields->glyph = true;
        gtk_text_iter_forward_char(&at);
    } else {
        used = 0;
        int digit;
        while ((digit = fraction_digit(gtk_text_iter_get_char(&at), true)) >= 0) {
            fields->numerator[used++] = (char)('0' + digit);
            gtk_text_iter_forward_char(&at);
        }
        if (!used || gtk_text_iter_get_char(&at) != 0x2044) return false;
        fields->numerator_end = (unsigned)gtk_text_iter_get_offset(&at);
        gtk_text_iter_forward_char(&at);
        fields->denominator_start = (unsigned)gtk_text_iter_get_offset(&at);
        used = 0;
        while ((digit = fraction_digit(gtk_text_iter_get_char(&at), false)) >= 0) {
            fields->denominator[used++] = (char)('0' + digit);
            gtk_text_iter_forward_char(&at);
        }
    }
    return gtk_text_iter_equal(&at, &fields->last);
}

static bool fraction_mixed_key(GtkTextBuffer *buffer)
{
    GtkTextIter cursor, anchor;
    if (gtk_text_buffer_get_selection_bounds(buffer, &cursor, &anchor)) return false;
    gtk_text_buffer_get_iter_at_mark(buffer, &cursor, gtk_text_buffer_get_insert(buffer));
    /* Ordinary ASCII lines need no token allocation. Older saved fields such as 1⁄2 have an ASCII
     * denominator, so a non-ASCII line must also allow the bounded field parser to inspect that token. */
    if (!fraction_encoded_neighbour(cursor) &&
        gtk_text_iter_get_bytes_in_line(&cursor) == gtk_text_iter_get_chars_in_line(&cursor)) return false;
    calc_fraction_fields_t fields;
    bool parsed = fraction_fields(cursor, 0, &fields);
    bool mixed = parsed && fields.fraction && gtk_text_iter_equal(&cursor, &fields.last) &&
                 (*fields.whole || *fields.denominator);
    fraction_fields_clear(&fields);
    return mixed;
}

/* Keep the whole-part letter full-sized and retain a plain caption for accessibility and Help search. */
void calc_fraction_key_label(GtkLabel *label, const char *caption)
{
    caption = caption ? caption : "";
    gtk_label_set_text(label, caption);
    PangoAttrList *attributes = NULL;
    if (!strcmp(caption, "a b/c")) {
        attributes = pango_attr_list_new();
        PangoAttribute *scale = pango_attr_scale_new(0.75);
        scale->start_index = 2;
        scale->end_index = 5;
        pango_attr_list_insert(attributes, scale);
    }
    gtk_label_set_attributes(label, attributes);
    if (attributes) pango_attr_list_unref(attributes);
}

/* The next fraction separator changes two entered fields into a whole part and numerator. */
void calc_fraction_key_update(GtkButton *button, GtkTextBuffer *buffer, bool editing, const char *answer_caption)
{
    bool mixed = editing && fraction_mixed_key(buffer);
    const char *caption = editing ? (mixed ? "a b/c" : "a/b") : answer_caption;
    gtk_button_set_label(button, caption);
    calc_fraction_key_label(GTK_LABEL(gtk_button_get_child(button)), caption);
    calc_header_tooltip(GTK_WIDGET(button), editing ? (mixed ?
        "Use the entered fields as the whole part and numerator, then enter the denominator (Ctrl+/)" :
        "Enter numerator, a/b, denominator (Ctrl+/)") :
        !g_strcmp0(answer_caption, "Dec") ? "Restore decimal display" :
        "Show exact or convincing approximate fractions");
}

static gunichar fraction_glyph(const char *numerator, const char *denominator)
{
    /* Entry formatting alone checks at most eighteen glyphs; arithmetic and parser dispatch do not use this scan. */
    if (!numerator[0] || numerator[1] || !denominator[0] ||
        (denominator[1] && strcmp(denominator, "10"))) return 0;
    unsigned n = (unsigned)(numerator[0] - '0');
    unsigned d = denominator[1] ? 10 : (unsigned)(denominator[0] - '0');
    for (unsigned i = 0; i < G_N_ELEMENTS(fraction_numerators); ++i)
        if (fraction_numerators[i] == n && fraction_denominators[i] == d)
            return i < 3 ? 0xbc + i : 0x2150 + i - 3;
    return 0;
}

static string_t *fraction_text(const calc_fraction_fields_t *fields, bool glyph_allowed)
{
    string_t *text = string_new_with(fields->whole);
    if (!text || !fields->fraction) return text;
    gunichar glyph = glyph_allowed ? fraction_glyph(fields->numerator, fields->denominator) : 0;
    bool ok = true;
    if (glyph)
        ok = string_append_rune(text, rune_from_value(glyph)) >= 0;
    else {
        for (const char *at = fields->numerator; ok && *at; ++at)
            ok = string_append_rune(text, rune_from_value(fraction_superscripts[*at - '0'])) >= 0;
        ok = ok && string_append_cstr(text, "⁄") >= 0;
        for (const char *at = fields->denominator; ok && *at; ++at)
            ok = string_append_rune(text, rune_from_value(0x2080 + *at - '0')) >= 0;
    }
    if (!ok) { string_free(text); return NULL; }
    return text;
}

static bool fraction_replace(GtkTextBuffer *buffer, calc_fraction_fields_t *fields, bool glyph_allowed,
                             unsigned cursor, GtkTextIter *location)
{
    string_t *text = fraction_text(fields, glyph_allowed);
    if (!text) return false;
    GtkTextIter first, last;
    gtk_text_buffer_get_bounds(buffer, &first, &last);
    char *before = gtk_text_buffer_get_text(buffer, &first, &fields->first, false);
    char *after = gtk_text_buffer_get_text(buffer, &fields->last, &last, false);
    bool ok = strlen(before) + string_byte_length(text) + strlen(after) <= CALC_INPUT_LIMIT;
    g_free(before);
    g_free(after);
    if (ok) {
        int start = gtk_text_iter_get_offset(&fields->first);
        g_object_set_data(G_OBJECT(buffer), "calc-fraction-edit", GINT_TO_POINTER(1));
        gtk_text_buffer_begin_user_action(buffer);
        gtk_text_buffer_delete(buffer, &fields->first, &fields->last);
        gtk_text_buffer_insert(buffer, &fields->first, string_c_str(text), (int)string_byte_length(text));
        unsigned count = (unsigned)g_utf8_strlen(string_c_str(text), -1);
        gtk_text_buffer_get_iter_at_offset(buffer, location, start + (int)MIN(cursor, count));
        gtk_text_buffer_place_cursor(buffer, location);
        gtk_text_buffer_end_user_action(buffer);
        g_object_set_data(G_OBJECT(buffer), "calc-fraction-edit", NULL);
    }
    string_free(text);
    return ok;
}

/* Preserve the unfinished fields as text so evaluation and persistence share the same exact input. */
bool calc_fraction_entry_insert(GtkTextBuffer *buffer, GtkTextIter *location, const char *text, int length)
{
    if (g_object_get_data(G_OBJECT(buffer), "calc-fraction-edit")) return false;
    bool separator = length == 3 && !memcmp(text, "⁄", 3);
    bool digits = length > 0;
    for (int i = 0; digits && i < length; ++i) digits = text[i] >= '0' && text[i] <= '9';
    if (!separator && !digits) return false;
    /* Ordinary decimal typing must not allocate fields or rescan an increasingly long integer. */
    if (!separator && !fraction_encoded_neighbour(*location)) return false;
    calc_fraction_fields_t fields;
    bool parsed = fraction_fields(*location, (unsigned)length, &fields);
    bool handled = false, glyph_allowed = true;
    unsigned cursor = UINT_MAX;
    if (parsed && separator && gtk_text_iter_equal(location, &fields.last)) {
        handled = true;
        if (!fields.fraction) {
            strcpy(fields.numerator, fields.whole);
            *fields.whole = '\0';
            fields.fraction = true;
        } else if (!*fields.whole && *fields.denominator) {
            strcpy(fields.whole, fields.numerator);
            strcpy(fields.numerator, fields.denominator);
            *fields.denominator = '\0';
        } else {
            fraction_fields_clear(&fields);
            return true;
        }
    } else if (parsed && digits && fields.fraction) {
        unsigned offset = (unsigned)gtk_text_iter_get_offset(location);
        char *part = NULL;
        unsigned position = 0;
        if (gtk_text_iter_equal(location, &fields.last) || (!fields.glyph && offset >= fields.denominator_start)) {
            part = fields.denominator;
            position = fields.glyph ? (unsigned)strlen(part) : offset - fields.denominator_start;
            if (!gtk_text_iter_equal(location, &fields.last)) {
                glyph_allowed = false;
                cursor = fields.denominator_start - (unsigned)gtk_text_iter_get_offset(&fields.first) + position + length;
            }
        } else if (!fields.glyph && offset > fields.numerator_start && offset <= fields.numerator_end) {
            part = fields.numerator;
            position = offset - fields.numerator_start;
            glyph_allowed = false;
            cursor = offset - (unsigned)gtk_text_iter_get_offset(&fields.first) + length;
        }
        if (part) {
            memmove(part + position + length, part + position, strlen(part + position) + 1);
            memcpy(part + position, text, (size_t)length);
            handled = true;
        }
    }
    /* If the expanded Unicode text exceeds the bound, keep the preceding entry intact. */
    if (handled) (void)fraction_replace(buffer, &fields, glyph_allowed, cursor, location);
    fraction_fields_clear(&fields);
    return handled;
}

/* Backspace removes one entered digit, even when the complete fraction occupied a single glyph. */
bool calc_fraction_entry_backspace(GtkTextView *view)
{
    GtkTextBuffer *buffer = gtk_text_view_get_buffer(view);
    GtkTextIter cursor, end;
    if (gtk_text_buffer_get_selection_bounds(buffer, &cursor, &end)) return false;
    gtk_text_buffer_get_iter_at_mark(buffer, &cursor, gtk_text_buffer_get_insert(buffer));
    if (!fraction_encoded_neighbour(cursor)) return false;
    calc_fraction_fields_t fields;
    bool parsed = fraction_fields(cursor, 0, &fields);
    bool handled = parsed && fields.fraction && gtk_text_iter_equal(&cursor, &fields.last) &&
                   (fields.glyph || !*fields.denominator);
    if (handled) {
        size_t length = strlen(fields.denominator);
        if (length) fields.denominator[length - 1] = '\0';
        else if (*fields.whole) {
            strcpy(fields.denominator, fields.numerator);
            strcpy(fields.numerator, fields.whole);
            *fields.whole = '\0';
        } else {
            strcpy(fields.whole, fields.numerator);
            fields.fraction = false;
        }
        handled = fraction_replace(buffer, &fields, true, UINT_MAX, &cursor);
    }
    fraction_fields_clear(&fields);
    return handled;
}
