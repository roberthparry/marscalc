/**
 * @file calc_skin.c
 * @brief Adapt the existing Lab palettes and SVG artwork to GTK styling.
 *
 * Reads the maintained theme and skin stylesheets rather than duplicating their colours in C tables. The
 * bounded startup parser recognises the palette declarations, not general website CSS; GTK receives its own
 * native widget stylesheet. Asset reads never open jurisdiction or test storage. No browser engine is used.
 */
#include <ctype.h>
#include <stdlib.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_gui_internal.h"

enum { CALC_SKIN_LIMIT = 64, CALC_COLOUR_COUNT = 7 };

typedef struct {
    string_t *name, *art, *colours[CALC_COLOUR_COUNT];
} calc_skin_t;

struct _calc_skins_t {
    calc_skin_t entries[CALC_SKIN_LIMIT];
    string_t *icon_source;
    unsigned count;
};

static const char *const calc_colour_names[CALC_COLOUR_COUNT] = {
    "paper", "panel", "ink", "muted", "line", "accent", "accent-2"
};

static string_t *calc_asset_read(const char *directory, const char *relative)
{
    string_t *path = fmt_string("{directory}/{relative}", FMT(directory), FMT(relative));
    file_t *file = path ? file_new(path) : NULL;
    string_t *text = string_new();
    bool ok = file && text && file_open_read(file);
    size_t count = 0;
    char buffer[8192];
    while (ok) {
        ok = file_read(file, buffer, sizeof buffer, &count);
        if (!ok || !count)
            break;
        ok = string_byte_length(text) + count <= 262144 && string_append_bytes(text, buffer, count) >= 0;
    }
    file_free(file);
    string_free(path);
    if (!ok) {
        string_free(text);
        return NULL;
    }
    return text;
}

static string_t *calc_skin_property(const string_t *block, const char *name)
{
    string_t *key = fmt_string("--{name}:", FMT(name));
    const char *start = key ? strstr(string_c_str(block), string_c_str(key)) : NULL;
    if (start)
        start += string_byte_length(key);
    const char *end = start ? strchr(start, ';') : NULL;
    string_t *value = end ? string_new() : NULL;
    if (value && string_append_bytes(value, start, (size_t)(end - start)) < 0) {
        string_free(value);
        value = NULL;
    }
    if (value)
        string_trim(value);
    string_free(key);
    return value;
}

static string_t *calc_skin_block(const string_t *stylesheet, const char *selector)
{
    const char *text = string_c_str(stylesheet), *start = strstr(text, selector);
    start = start ? strchr(start, '{') : NULL;
    const char *end = start ? strchr(start, '}') : NULL;
    return end ? string_substr(stylesheet, (size_t)(start - text), (size_t)(end - start)) : NULL;
}

/* Read every contiguous Lab skin, retaining the Earth defaults for omitted properties. */
calc_skins_t *calc_skins_new(const char *directory)
{
    string_t *theme = calc_asset_read(directory, "css/theme.css");
    string_t *sheet = calc_asset_read(directory, "css/skins.css");
    string_t *defaults = theme ? calc_skin_block(theme, ":root") : NULL;
    calc_skins_t *skins = defaults && sheet ? calloc(1, sizeof *skins) : NULL;
    if (skins)
        skins->icon_source = calc_asset_read(directory, "org.mars.marscalc.svg");
    bool ok = skins && skins->icon_source;
    for (unsigned i = 0; ok && i < CALC_SKIN_LIMIT; ++i) {
        string_t *selector = fmt_string(":root[data-skin=\"{i}\"]", FMT(i));
        string_t *block = i ? calc_skin_block(sheet, string_c_str(selector)) : string_clone(defaults);
        string_free(selector);
        if (!block)
            break;
        calc_skin_t *skin = &skins->entries[skins->count++];
        for (unsigned colour = 0; colour < CALC_COLOUR_COUNT; ++colour) {
            skin->colours[colour] = calc_skin_property(block, calc_colour_names[colour]);
            if (!skin->colours[colour])
                skin->colours[colour] = calc_skin_property(defaults, calc_colour_names[colour]);
            ok = skin->colours[colour] && ok;
        }
        string_t *art = calc_skin_property(block, "skin-art");
        const char *begin = art ? strchr(string_c_str(art), '"') : NULL;
        const char *end = begin ? strchr(begin + 1, '"') : NULL;
        if (begin && end) {
            string_t *relative = string_new();
            ok = relative && string_append_bytes(relative, begin + 1, (size_t)(end - begin - 1)) >= 0 && ok;
            skin->art = relative ? fmt_string("{directory}{relative}", FMT(directory), FMT(relative)) : NULL;
            const char *filename = relative ? strrchr(string_c_str(relative), '/') : NULL;
            const char *dot = filename ? strchr(++filename, '.') : NULL;
            skin->name = dot ? string_new() : NULL;
            if (skin->name) {
                ok = string_append_char(skin->name, (char)toupper((unsigned char)*filename)) >= 0 && ok;
                ok = string_append_bytes(skin->name, filename + 1, (size_t)(dot - filename - 1)) >= 0 && ok;
            }
            string_free(relative);
        } else if (!i) {
            skin->name = string_new_with("Earth");
        }
        ok = skin->name && (!i || skin->art) && ok;
        string_free(art);
        string_free(block);
    }
    string_free(defaults);
    string_free(sheet);
    string_free(theme);
    if (!ok || !skins || !skins->count) {
        calc_skins_free(skins);
        return NULL;
    }
    return skins;
}

/* Release all copied palette strings. */
void calc_skins_free(calc_skins_t *skins)
{
    if (!skins)
        return;
    for (unsigned i = 0; i < skins->count; ++i) {
        string_free(skins->entries[i].name);
        string_free(skins->entries[i].art);
        for (unsigned colour = 0; colour < CALC_COLOUR_COUNT; ++colour)
            string_free(skins->entries[i].colours[colour]);
    }
    string_free(skins->icon_source);
    free(skins);
}

/* Expose the loaded catalogue size. */
unsigned calc_skins_count(const calc_skins_t *skins)
{
    return skins ? skins->count : 0;
}

/* Borrow a loaded skin's name. */
const char *calc_skin_name(const calc_skins_t *skins, unsigned index)
{
    return skins && index < skins->count ? string_c_str(skins->entries[index].name) : NULL;
}

static void calc_css_error(GtkCssProvider *provider, GtkCssSection *section, const GError *error, gpointer data)
{
    (void)provider;
    (void)section;
    bool *ok = data;
    *ok = false;
    g_printerr("Calculator CSS: %s\n", error->message);
}

/* Bind adapted colours and the existing SVG artwork to native controls. */
bool calc_skin_apply(const calc_skins_t *skins, unsigned index, GtkCssProvider *provider, GtkPicture *picture)
{
    if (!skins || index >= skins->count)
        return false;
    const calc_skin_t *skin = &skins->entries[index];
    string_t *css = string_new();
    bool ok = css != NULL;
    for (unsigned colour = 0; ok && colour < CALC_COLOUR_COUNT; ++colour) {
        string_t *line = fmt_string("@define-color calc_{name} {value};\n",
                                    FMT(name, calc_colour_names[colour]), FMT(value, skin->colours[colour]));
        ok = line && string_append_string(css, line) >= 0;
        string_free(line);
    }
    if (ok) {
        gulong handler = g_signal_connect(provider, "parsing-error", G_CALLBACK(calc_css_error), &ok);
        gtk_css_provider_load_from_string(provider, string_c_str(css));
        g_signal_handler_disconnect(provider, handler);
        gtk_picture_set_filename(picture, skin->art ? string_c_str(skin->art) : NULL);
    }
    string_free(css);
    return ok;
}

/* Share the active native palette with browser controls without duplicating theme tables. */
string_t *calc_skin_palette_css(const calc_skins_t *skins, unsigned index)
{
    if (!skins || index >= skins->count) return NULL;
    string_t *css = string_new_with(":root{");
    bool ok = css != NULL;
    for (unsigned colour = 0; ok && colour < CALC_COLOUR_COUNT; ++colour)
        ok = string_append_format(css, "--calc-%s:%s;", calc_colour_names[colour],
                                  string_c_str(skins->entries[index].colours[colour])) >= 0;
    if (!ok || string_append_cstr(css, "}") < 0) { string_free(css); return NULL; }
    return css;
}

/* Replace one palette stylesheet while retaining all SVG paths, gradients and accessible descriptions. */
string_t *calc_skin_icon_svg(const calc_skins_t *skins, unsigned index)
{
    if (!skins || index >= skins->count || !skins->icon_source)
        return NULL;
    const char *source = string_c_str(skins->icon_source);
    const char *marker = "<style id=\"marscalc-palette\">";
    const char *start = strstr(source, marker);
    const char *body = start ? start + strlen(marker) : NULL;
    const char *end = body ? strstr(body, "</style>") : NULL;
    string_t *svg = end ? string_new() : NULL;
    bool ok = svg && string_append_bytes(svg, source, (size_t)(body - source)) >= 0;
    for (unsigned colour = 0; ok && colour < CALC_COLOUR_COUNT; ++colour) {
        string_t *rule = fmt_string(".{name}-fill{{fill:{value}}}.{name}-stroke{{stroke:{value}}}"
                                    ".{name}-stop{{stop-color:{value}}}\n", FMT(name, calc_colour_names[colour]),
                                    FMT(value, skins->entries[index].colours[colour]));
        ok = rule && string_append_string(svg, rule) >= 0;
        string_free(rule);
    }
    ok = ok && string_append_cstr(svg, end) >= 0;
    if (!ok) {
        string_free(svg);
        return NULL;
    }
    return svg;
}

/* Prefer an explicit asset override, otherwise use the build tree or configured installation. */
string_t *calc_assets_directory(void)
{
    const char *override = getenv("MARS_CALCULATOR_ASSETS");
    const char *candidates[] = {override, CALC_BUILD_ASSETS, CALC_INSTALLED_ASSETS};
    for (unsigned i = override ? 0 : 1; i < sizeof candidates / sizeof *candidates; ++i) {
        if (!candidates[i])
            continue;
        string_t *theme = calc_asset_read(candidates[i], "css/theme.css");
        if (theme) {
            string_free(theme);
            return string_new_with(candidates[i]);
        }
        if (override)
            return NULL;
    }
    return NULL;
}
