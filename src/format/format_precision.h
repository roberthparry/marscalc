/**
 * @file format_precision.h
 * @brief Private numerical display-budget synchronisation without mathematical type dependencies.
 *
 * The number module updates the shared display budget through the controlled internal facade whenever its global
 * arithmetic precision changes. Mask rendering reads the budget without retaining backend objects or callbacks.
 */
#ifndef MARS_FORMAT_PRECISION_H
#define MARS_FORMAT_PRECISION_H
#if !defined(MARS_FORMAT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Private header requires MARS_FORMAT_INTERNAL_ACCESS."
#endif

#define MARS_SHARED_FORMAT_PRECISION_INTERNAL_ACCESS
#include "format_precision_internal.h"

#endif
