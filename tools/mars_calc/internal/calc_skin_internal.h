/**
 * @file calc_skin_internal.h
 * @brief Shared application declarations for native calculator palettes and themed SVG icons.
 *
 * GUI sources and native widget tests consume this declaration-only interface. The catalogue remains opaque;
 * palettes and artwork come from the maintained Lab assets. These functions do not evaluate calculator input.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_skin_internal.h"
#endif
#ifndef MARS_CALC_SKIN_INTERNAL_H
#define MARS_CALC_SKIN_INTERNAL_H

#include <gtk/gtk.h>

#include "string-t.h"

/** @brief Owned palette catalogue; release with calc_skins_free(). */
typedef struct _calc_skins_t calc_skins_t;

/**
 * @brief Load the shared Lab palette catalogue from one asset directory.
 * @param directory Borrowed directory containing css/theme.css, css/skins.css and skins/ artwork.
 * @return Owned catalogue released with calc_skins_free(), or NULL on missing/malformed assets or allocation failure.
 */
calc_skins_t *calc_skins_new(const char *directory);

/** @brief Release loaded palette text; accepts NULL. @param skins Owned catalogue. */
void calc_skins_free(calc_skins_t *skins);

/** @brief Count available palettes. @param skins Borrowed catalogue. @return Count, or zero for NULL. */
unsigned calc_skins_count(const calc_skins_t *skins);

/**
 * @brief Borrow one skin name for a native selector.
 * @param skins Borrowed catalogue. @param index Zero-based catalogue index.
 * @return Borrowed UTF-8 name valid until catalogue destruction, or NULL for an invalid index.
 */
const char *calc_skin_name(const calc_skins_t *skins, unsigned index);

/**
 * @brief Apply a palette and its shared artwork to native GTK widgets.
 * @param skins Borrowed catalogue. @param index Valid palette index.
 * @param provider Borrowed CSS provider already installed on the display. @param picture Borrowed background widget.
 * @return True after applying a valid palette with no GTK CSS parsing errors; false otherwise.
 */
bool calc_skin_apply(const calc_skins_t *skins, unsigned index, GtkCssProvider *provider, GtkPicture *picture);

/**
 * @brief Export one skin's colours as CSS custom properties for the served calculator controls.
 * @param skins Borrowed live palette catalogue; NULL is rejected.
 * @param index Zero-based palette index, less than calc_skins_count().
 * @return Owned CSS released with string_free(), or NULL for invalid arguments or allocation failure.
 * The palette is unchanged and no files are written. Call on the owning GTK main thread.
 */
string_t *calc_skin_palette_css(const calc_skins_t *skins, unsigned index);

/**
 * @brief Recolour the shared calculator SVG using the selected skin's existing palette.
 * @param skins Borrowed skin catalogue. @param index Zero-based skin index.
 * @return Owned complete SVG released with string_free(), or NULL on invalid arguments, malformed assets or allocation failure.
 * @note Geometry comes from the bundled SVG; colours are read from the same palette as native controls.
 */
string_t *calc_skin_icon_svg(const calc_skins_t *skins, unsigned index);

#endif
