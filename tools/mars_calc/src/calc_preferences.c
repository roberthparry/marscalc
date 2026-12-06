/**
 * @file calc_preferences.c
 * @brief Small native preference records with validated fields and atomic replacement.
 *
 * Calculator startup reads an existing bounded file and creates nothing. User preference changes explicitly
 * save mode, angle settings, precision, skin, button sounds and window dimensions through the file module. Private staging
 * directories keep overlapping calculator instances from sharing temporary files, and normal success/failure
 * always cleans staging resources.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "format-t.h"
#include "calc_preferences.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_storage_internal.h"

/* Defaults are independent of environment, GTK and numeric-engine precision. */
void calc_preferences_defaults(calc_preferences_t *preferences)
{
    if (preferences)
        *preferences = (calc_preferences_t){.mode = CALC_RPN, .precision = CALC_PREFERENCES_DEFAULT_PRECISION,
                                           .skin = CALC_PREFERENCES_DEFAULT_SKIN,
                                           .width = CALC_WINDOW_DEFAULT_WIDTH, .height = CALC_WINDOW_DEFAULT_HEIGHT};
}

/* Honour the desktop configuration root without creating a locator or database. */
string_t *calc_preferences_path(void)
{
    const char *override = getenv("MARS_CALCULATOR_CONFIG");
    if (override)
        return *override == '/' ? string_new_with(override) : NULL;
    const char *root = getenv("XDG_CONFIG_HOME");
    if (root && *root == '/')
        return fmt_string("{root}/marscalc/preferences.conf", FMT(root));
    root = getenv("HOME");
    return root && *root == '/' ? fmt_string("{root}/.config/marscalc/preferences.conf", FMT(root)) : NULL;
}

static bool calc_preference_unsigned(const char *text, unsigned limit, unsigned *out)
{
    if (!*text)
        return false;
    unsigned value = 0;
    for (const unsigned char *cursor = (const unsigned char *)text; *cursor; ++cursor) {
        if (*cursor < '0' || *cursor > '9' || value > limit / 10)
            return false;
        value = value * 10 + *cursor - '0';
        if (value > limit)
            return false;
    }
    *out = value;
    return true;
}

static void calc_preference_mode(calc_preferences_t *preferences, const char *value)
{
    if (!strcmp(value, "infix"))
        preferences->mode = CALC_INFIX;
    else if (!strcmp(value, "rpn"))
        preferences->mode = CALC_RPN;
}

static void calc_preference_precision(calc_preferences_t *preferences, const char *value)
{
    unsigned bits;
    if (calc_preference_unsigned(value, 262144, &bits) && bits >= 53)
        preferences->precision = bits;
}

static void calc_preference_skin(calc_preferences_t *preferences, const char *value)
{
    unsigned skin;
    if (calc_preference_unsigned(value, 63, &skin))
        preferences->skin = skin;
}

static void calc_preference_angle(calc_preferences_t *preferences, const char *value)
{
    if (!strcmp(value, "degrees"))
        preferences->angles = CALC_DEGREES;
    else if (!strcmp(value, "radians"))
        preferences->angles = CALC_RADIANS;
}

static void calc_preference_width(calc_preferences_t *preferences, const char *value)
{
    unsigned width;
    if (calc_preference_unsigned(value, CALC_WINDOW_SIZE_LIMIT, &width) && width)
        preferences->width = width;
}

static void calc_preference_height(calc_preferences_t *preferences, const char *value)
{
    unsigned height;
    if (calc_preference_unsigned(value, CALC_WINDOW_SIZE_LIMIT, &height) && height)
        preferences->height = height;
}

static void calc_preference_sound(calc_preferences_t *preferences, const char *value)
{
    if (!strcmp(value, "on"))
        preferences->sound = true;
    else if (!strcmp(value, "off"))
        preferences->sound = false;
}

static bool calc_preferences_parse(const string_t *text, calc_preferences_t *preferences)
{
    static const struct {
        const char *name;
        void (*read)(calc_preferences_t *, const char *);
    } fields[] = {
        [0] = {"precision", calc_preference_precision},
        [1] = {"height",    calc_preference_height},
        [2] = {"angle",     calc_preference_angle},
        [3] = {"mode",      calc_preference_mode},
        [4] = {"skin",      calc_preference_skin},
        [5] = {"width",     calc_preference_width},
        [6] = {"sound",     calc_preference_sound},
    };
    const char *bytes = string_c_str(text), *cursor = bytes;
    while (*cursor) {
        const char *end = strchr(cursor, '\n');
        size_t length = end ? (size_t)(end - cursor) : strlen(cursor);
        string_t *line = string_substr(text, (size_t)(cursor - bytes), length);
        if (!line)
            return false;
        const char *separator = strchr(string_c_str(line), '=');
        if (separator) {
            size_t offset = (size_t)(separator - string_c_str(line));
            string_t *name = string_substr(line, 0, offset), *value = string_substr(line, offset + 1, length - offset - 1);
            if (name && value) {
                string_trim(name);
                string_trim(value);
                /* Seven names occupy seven slots; verify the candidate to reject unknown fields. */
                uint32_t hash = UINT32_C(2166136261) ^ UINT32_C(49);
                for (const unsigned char *p = (const unsigned char *)string_c_str(name); *p; ++p)
                    hash = (hash ^ *p) * UINT32_C(16777619);
                unsigned slot = (hash ^ (hash >> 16)) % 7;
                if (slot < sizeof fields / sizeof *fields && !strcmp(string_c_str(name), fields[slot].name))
                    fields[slot].read(preferences, string_c_str(value));
            }
            bool allocated = name && value;
            string_free(value);
            string_free(name);
            if (!allocated) {
                string_free(line);
                return false;
            }
        }
        string_free(line);
        cursor += length + (end != NULL);
    }
    return true;
}

/* Load an existing record without creating directories, settings databases or history. */
bool calc_preferences_load(const string_t *path, calc_preferences_t *preferences)
{
    if (!preferences)
        return false;
    calc_preferences_defaults(preferences);
    string_t *text = NULL;
    bool ok = calc_storage_read(path, 4096, &text);
    if (ok && text)
        ok = calc_preferences_parse(text, preferences);
    if (!ok)
        calc_preferences_defaults(preferences);
    string_free(text);
    return ok;
}

/* Publish one complete replacement; saves never append or grow a history store. */
bool calc_preferences_save(const string_t *path, const calc_preferences_t *preferences)
{
    if (!path || !preferences || (unsigned)preferences->mode > CALC_RPN || preferences->precision < 53 ||
        preferences->precision > 262144 || preferences->skin > 63 || (unsigned)preferences->angles > CALC_DEGREES ||
        preferences->width > CALC_WINDOW_SIZE_LIMIT || preferences->height > CALC_WINDOW_SIZE_LIMIT)
        return false;
    string_t *text = fmt_string("mode={mode}\nprecision={precision}\nskin={skin}\nangle={angle}\n"
                               "width={width}\nheight={height}\nsound={sound}\n",
                               FMT(mode, preferences->mode == CALC_RPN ? "rpn" : "infix"),
                               FMT(precision, preferences->precision), FMT(skin, preferences->skin),
                               FMT(angle, preferences->angles == CALC_DEGREES ? "degrees" : "radians"),
                               FMT(width, preferences->width ? preferences->width : CALC_WINDOW_DEFAULT_WIDTH),
                               FMT(height, preferences->height ? preferences->height : CALC_WINDOW_DEFAULT_HEIGHT),
                               FMT(sound, preferences->sound ? "on" : "off"));
    bool ok = text && calc_storage_write(path, text);
    string_free(text);
    return ok;
}
