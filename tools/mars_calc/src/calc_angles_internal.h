/**
 * @file calc_angles_internal.h
 * @brief Private multiprecision angle conversions and scalar DMS construction.
 *
 * Native calculator dispatch uses these helpers to adapt circular functions to the selected convention.
 * The generated catalogue also exposes explicit conversions and DMS entry. Inputs are borrowed and results
 * are owned numbers; precision follows the active numeric context and no global angular state is changed.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_angles_internal.h"
#endif
#ifndef MARS_CALC_ANGLES_INTERNAL_H
#define MARS_CALC_ANGLES_INTERNAL_H

#include "number-t.h"

/**
 * @brief Convert a real or complex radian value to degrees using native multiprecision arithmetic.
 * @param radians Borrowed input.
 * @return Owned degree value released with num_destroy(), or NUM_NAN on native failure.
 */
number_t calc_degrees(number_t radians);

/**
 * @brief Convert a real or complex degree value to radians using native multiprecision arithmetic.
 * @param degrees Borrowed input.
 * @return Owned radian value released with num_destroy(), or NUM_NAN on native failure.
 */
number_t calc_radians(number_t degrees);

/**
 * @brief Construct decimal degrees from a signed degree component and unsigned minutes and seconds.
 * @param degrees Borrowed finite real integer; its sign applies to the whole angle, including signed zero.
 * @param minutes Borrowed real integer in [0,60). @param seconds Borrowed finite real value in [0,60).
 * @return Owned decimal degrees released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Catalogue dispatch converts this degree result to the active angular convention afterwards.
 */
number_t calc_from_dms(number_t degrees, number_t minutes, number_t seconds);

#endif
