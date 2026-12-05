/**
 * @file format_precision_internal.h
 * @brief Controlled precision synchronisation from the number module to format masks.
 *
 * Exposes only the type-independent display-budget contract. Public formatting callers use format-t.h;
 * numerical callers configure the existing number-t.h precision API.
 */
#ifndef MARS_SHARED_FORMAT_PRECISION_INTERNAL_H
#define MARS_SHARED_FORMAT_PRECISION_INTERNAL_H
#if !defined(MARS_SHARED_FORMAT_PRECISION_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Controlled facade requires MARS_SHARED_FORMAT_PRECISION_INTERNAL_ACCESS."
#endif

#define MARS_FORMAT_INTERNAL_ACCESS
#include "../format/format_precision.h"

#endif
