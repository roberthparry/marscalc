/**
 * @file calc_entry.c
 * @brief Preserve explicitly selected constant identities behind displayed digits or symbols such as π.
 *
 * Invisible GTK tags retain the selected identity and original displayed digits. Source extraction and
 * persistence walk tag boundaries in text order; edits cannot cause numeric coincidence to infer a constant.
 * Bounds and constant identities are checked before restoring saved ranges. No result arithmetic belongs here.
 */
#include <stdio.h>
#include <string.h>

#include "number-t.h"
#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_annotations_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_entry_internal.h"

typedef struct {
    string_t *name, *digits;
} calc_entry_token_t;

static void entry_token_free(gpointer data)
{
    calc_entry_token_t *token = data;
    string_free(token->name);
    string_free(token->digits);
    g_free(token);
}

static void entry_collect(GtkTextTag *tag, gpointer data)
{
    if (g_object_get_data(G_OBJECT(tag), "calc-constant"))
        g_ptr_array_add(data, tag);
}

void calc_entry_clear(GtkTextBuffer *buffer)
{
    GtkTextTagTable *table = gtk_text_buffer_get_tag_table(buffer);
    GPtrArray *tags = g_ptr_array_new();
    gtk_text_tag_table_foreach(table, entry_collect, tags);
    for (guint i = 0; i < tags->len; ++i)
        gtk_text_tag_table_remove(table, g_ptr_array_index(tags, i));
    g_ptr_array_free(tags, true);
}

bool calc_entry_mark(GtkTextBuffer *buffer, unsigned start, unsigned end, const char *name)
{
    number_t value = NUM_NAN;
    bool known = name && (num_constant_value(name, &value) || !strcmp(name, "catalan") || !strcmp(name, "apery"));
    num_destroy(&value);
    if (!known || start >= end || end > (unsigned)gtk_text_buffer_get_char_count(buffer) || strlen(name) > 127 ||
        gtk_text_tag_table_get_size(gtk_text_buffer_get_tag_table(buffer)) >= 8192)
        return false;
    GtkTextIter first, last;
    gtk_text_buffer_get_iter_at_offset(buffer, &first, (int)start);
    gtk_text_buffer_get_iter_at_offset(buffer, &last, (int)end);
    char *digits = gtk_text_buffer_get_text(buffer, &first, &last, false);
    calc_entry_token_t *token = g_new0(calc_entry_token_t, 1);
    token->name = string_new_with(name);
    token->digits = string_new_with(digits);
    g_free(digits);
    if (!token->name || !token->digits) {
        entry_token_free(token);
        return false;
    }
    GtkTextTag *tag = gtk_text_buffer_create_tag(buffer, NULL, NULL);
    g_object_set_data_full(G_OBJECT(tag), "calc-constant", token, entry_token_free);
    gtk_text_buffer_apply_tag(buffer, tag, &first, &last);
    return true;
}

static bool entry_adjacent_number(GtkTextIter at, bool before)
{
    if (before && !gtk_text_iter_backward_char(&at))
        return false;
    gunichar c = gtk_text_iter_get_char(&at);
    return g_unichar_isalnum(c) || c == '.' || c == '_';
}

static calc_entry_token_t *entry_token_at(GtkTextBuffer *buffer, GtkTextIter first, GtkTextIter *last)
{
    GSList *tags = gtk_text_iter_get_tags(&first);
    calc_entry_token_t *found = NULL;
    /* Only tags active at this character are visited, not every constant in the entry. */
    for (GSList *at = tags; at && !found; at = at->next) {
        GtkTextTag *tag = at->data;
        calc_entry_token_t *token = g_object_get_data(G_OBJECT(tag), "calc-constant");
        if (!token || !gtk_text_iter_starts_tag(&first, tag))
            continue;
        *last = first;
        gtk_text_iter_forward_to_tag_toggle(last, tag);
        char *digits = gtk_text_buffer_get_text(buffer, &first, last, false);
        if (!strcmp(digits, string_c_str(token->digits)) && !entry_adjacent_number(first, true) &&
            !entry_adjacent_number(*last, false))
            found = token;
        g_free(digits);
    }
    g_slist_free(tags);
    return found;
}

static string_t *entry_extract(GtkTextBuffer *buffer, bool source)
{
    GtkTextIter at, end, copied;
    gtk_text_buffer_get_bounds(buffer, &at, &end);
    copied = at;
    string_t *out = string_new();
    bool ok = out != NULL;
    while (ok && !gtk_text_iter_is_end(&at)) {
        GtkTextIter last;
        calc_entry_token_t *token = entry_token_at(buffer, at, &last);
        if (token) {
            if (source) {
                char *prefix = gtk_text_buffer_get_text(buffer, &copied, &at, false);
                ok = string_append_cstr(out, prefix) >= 0 &&
                     string_append_format(out, "(%s)", string_c_str(token->name)) >= 0;
                g_free(prefix);
                copied = last;
            } else
                ok = string_append_format(out, "%u %u %s\n", (unsigned)gtk_text_iter_get_offset(&at),
                                           (unsigned)gtk_text_iter_get_offset(&last), string_c_str(token->name)) >= 0;
            at = last;
        } else if (!gtk_text_iter_forward_to_tag_toggle(&at, NULL))
            at = end;
        ok = ok && string_byte_length(out) <= CALC_INPUT_LIMIT;
    }
    if (ok && source) {
        char *suffix = gtk_text_buffer_get_text(buffer, &copied, &end, false);
        ok = string_append_cstr(out, suffix) >= 0 && string_byte_length(out) <= CALC_INPUT_LIMIT;
        g_free(suffix);
    }
    if (!ok) {
        string_free(out);
        out = NULL;
    }
    return out;
}

string_t *calc_entry_source(GtkTextBuffer *buffer)
{
    return entry_extract(buffer, true);
}

string_t *calc_entry_export(GtkTextBuffer *buffer)
{
    return entry_extract(buffer, false);
}

bool calc_entry_import(GtkTextBuffer *buffer, const string_t *annotations)
{
    calc_entry_clear(buffer);
    if (!annotations)
        return true;
    const char *cursor = string_c_str(annotations);
    GtkTextIter start, finish;
    gtk_text_buffer_get_bounds(buffer, &start, &finish);
    char *visible = gtk_text_buffer_get_text(buffer, &start, &finish, false);
    string_t *text = string_new_with(visible);
    g_free(visible);
    bool ok = text && calc_annotations_valid(text, annotations);
    string_free(text);
    while (ok && *cursor) {
        calc_annotation_t annotation;
        ok = calc_annotation_next(&cursor, &annotation) &&
             calc_entry_mark(buffer, annotation.start, annotation.end, annotation.name);
    }
    if (!ok)
        calc_entry_clear(buffer);
    return ok;
}

void calc_entry_inserted(GtkTextBuffer *buffer, GtkTextIter *end, char *text, int length, gpointer data)
{
    (void)data;
    GtkTextIter start = *end;
    gtk_text_iter_backward_chars(&start, (int)g_utf8_strlen(text, length));
    /* Constant annotations own identities, not the editor's typography or other independent tags. */
    GSList *tags = gtk_text_iter_get_tags(&start);
    for (GSList *at = tags; at; at = at->next) {
        GtkTextTag *tag = at->data;
        if (g_object_get_data(G_OBJECT(tag), "calc-constant"))
            gtk_text_buffer_remove_tag(buffer, tag, &start, end);
    }
    g_slist_free(tags);
}
