/**
 * @file calc_preferences.h
 * @brief Bounded per-user calculator preferences independent of GTK and calculation history.
 *
 * Stores entry mode, angular convention, working precision, skin, button sounds and window dimensions in one text file.
 * The native file API owns reads, directory creation and atomic replacement. Missing or invalid fields use
 * defaults; ordinary saves replace existing preferences rather than appending history. Calls are synchronous
 * and must be serialised by their caller. No numerical values, credentials or database files are stored.
 */
#ifndef MARS_CALC_PREFERENCES_H
#define MARS_CALC_PREFERENCES_H

#include "calc_engine.h"

/** @brief Fresh-launch defaults and the supported window bound, in logical pixels and precision bits. */
enum {
    CALC_PREFERENCES_DEFAULT_PRECISION = 320, /**< Initial working precision, displayed as 97 decimal digits. */
    CALC_PREFERENCES_DEFAULT_SKIN = 5, /**< Saturn in the shared, contiguous skin catalogue. */
    CALC_WINDOW_DEFAULT_WIDTH = 830, /**< Compact full keypad: eight columns, including two optional columns. */
    CALC_WINDOW_DEFAULT_HEIGHT = 942, /**< Full ten-row keypad below the initial stack and answer display. */
    CALC_WINDOW_SIZE_LIMIT = 32768 /**< Largest accepted saved width or height. */
};

/** @brief Copyable preferences; skin identifiers follow the contiguous shared Lab catalogue. */
typedef struct {
    calc_mode_t mode; /**< Infix or RPN entry convention. */
    unsigned precision; /**< Working precision in bits, from 53 to 262144. */
    unsigned skin; /**< Shared skin identifier from 0 to 63; unavailable skins fall back to Saturn in the GUI. */
    calc_angle_mode_t angles; /**< Circular angle convention; radians by default. */
    unsigned width; /**< Window width in logical pixels; zero requests the default width when saving. */
    unsigned height; /**< Window height in logical pixels; zero requests the default height when saving. */
    bool sound; /**< Enable keypad clicks; off by default and independent of numerical/session state. */
} calc_preferences_t;

/**
 * @brief Set initial RPN, 97-digit (320-bit), Saturn, radians, silent and 830 by 942 window preferences.
 * @param preferences Required destination; NULL is accepted without action.
 */
void calc_preferences_defaults(calc_preferences_t *preferences);

/**
 * @brief Resolve the preferences filename without creating anything.
 * @return Owned absolute path released with string_free(), or NULL when no valid configuration root is available.
 * @note MARS_CALCULATOR_CONFIG overrides the filename. Otherwise uses XDG_CONFIG_HOME/marscalc/preferences.conf,
 * falling back to HOME/.config/marscalc/preferences.conf. Relative configuration roots are ignored.
 */
string_t *calc_preferences_path(void);

/**
 * @brief Load at most 4096 bytes of preferences, starting with the default values.
 * @param path Borrowed absolute filename. @param preferences Required destination.
 * @return True for a missing file or a completed read; false on invalid arguments, oversized/NUL-containing input,
 * allocation or file errors. Defaults remain available after failure. Unknown or malformed fields are ignored.
 * @note Reads never create directories or files. A valid later occurrence of a field replaces its earlier value.
 */
bool calc_preferences_load(const string_t *path, calc_preferences_t *preferences);

/**
 * @brief Atomically replace preferences after writing and syncing a private staging file.
 * @param path Borrowed absolute filename; missing parent directories are created.
 * @param preferences Borrowed validated values; never retained.
 * @return True after publication; false on invalid values, allocation or filesystem failure. Normal failure
 * removes owned staging files and preserves the previous destination when replacement has not succeeded.
 * @note Concurrent instances use last-successful-save semantics. Each save writes a fixed-size record, not a log.
 * Width and height must not exceed CALC_WINDOW_SIZE_LIMIT; zero saves the corresponding default dimension.
 */
bool calc_preferences_save(const string_t *path, const calc_preferences_t *preferences);

#endif
