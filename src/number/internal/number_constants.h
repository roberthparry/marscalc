/**
 * @file number_constants.h
 * @brief Controlled identities for Number's shared immutable numerical constants.
 *
 * Concrete modules own their private constant storage; the numerical facade owns names and snapshot
 * construction. Identities occupy the reserved word of non-primitive handles, never primitive digits.
 * Ordinary callers use number-t.h. No backend layout or mutable constant storage crosses this boundary.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_CONSTANTS_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_CONSTANTS_INTERNAL_ACCESS immediately before this header"
#endif

#include "number-t.h"

/** @brief Stable internal identities; zero is reserved for ordinary owning handles. */
typedef enum _num_constant_id_t {
    NUM_CONST_NONE, /**< Ordinary value without a named immortal identity. */
    NUM_CONST_ZERO, /**< Shared exact zero. */
    NUM_CONST_ONE, /**< Shared exact one. */
    NUM_CONST_NEG_ONE, /**< Shared exact minus one. */
    NUM_CONST_HALF, /**< Shared exact one half. */
    NUM_CONST_ONE_AND_HALF, /**< Shared exact three halves. */
    NUM_CONST_ONE_THIRD, /**< Shared exact one third. */
    NUM_CONST_QUARTER, /**< Shared exact one quarter. */
    NUM_CONST_ONE_SIXTH, /**< Shared exact one sixth. */
    NUM_CONST_ONE_EIGHTH, /**< Shared exact one eighth. */
    NUM_CONST_ONE_TENTH, /**< Shared exact one tenth. */
    NUM_CONST_TWO, /**< Shared exact two. */
    NUM_CONST_TEN, /**< Shared exact ten. */
    NUM_CONST_PI, /**< Shared pi. */
    NUM_CONST_LN2, /**< Shared natural logarithm of two. */
    NUM_CONST_LN10, /**< Shared natural logarithm of ten. */
    NUM_CONST_E, /**< Shared natural exponential base. */
    NUM_CONST_2PI, /**< Shared twice pi. */
    NUM_CONST_PI_2, /**< Shared pi over two. */
    NUM_CONST_NEG_PI_2, /**< Shared minus pi over two. */
    NUM_CONST_PI_4, /**< Shared pi over four. */
    NUM_CONST_3PI_4, /**< Shared three pi over four. */
    NUM_CONST_PI_6, /**< Shared pi over six. */
    NUM_CONST_PI_3, /**< Shared pi over three. */
    NUM_CONST_2_PI, /**< Shared two over pi. */
    NUM_CONST_INV_E, /**< Shared reciprocal exponential base. */
    NUM_CONST_NEG_INV_E, /**< Shared negative reciprocal exponential base. */
    NUM_CONST_INVLN2, /**< Shared reciprocal natural logarithm of two. */
    NUM_CONST_EULER_MASCHERONI, /**< Shared Euler–Mascheroni constant. */
    NUM_CONST_PHI, /**< Shared golden ratio. */
    NUM_CONST_CATALAN, /**< Shared Catalan constant. */
    NUM_CONST_APERY, /**< Shared Apéry constant. */
    NUM_CONST_SQRT_HALF, /**< Shared square root of one half. */
    NUM_CONST_SQRT2, /**< Shared square root of two. */
    NUM_CONST_SQRT3, /**< Shared square root of three. */
    NUM_CONST_SQRT2_OVER_TWO, /**< Shared square root of two divided by two. */
    NUM_CONST_SQRT3_OVER_TWO, /**< Shared square root of three divided by two. */
    NUM_CONST_SQRT_2PI, /**< Shared square root of twice pi. */
    NUM_CONST_SQRT_PI, /**< Shared square root of pi. */
    NUM_CONST_SQRT_PI_OVER_TWO, /**< Shared square root of pi over two. */
    NUM_CONST_SQRT1ONPI, /**< Shared reciprocal square root of pi. */
    NUM_CONST_2_SQRTPI, /**< Shared two over the square root of pi. */
    NUM_CONST_NEG_TWO_OVER_SQRT_PI, /**< Shared minus two over the square root of pi. */
    NUM_CONST_INV_SQRT_2PI, /**< Shared reciprocal square root of twice pi. */
    NUM_CONST_LOG_SQRT_2PI, /**< Shared natural logarithm of the square root of twice pi. */
    NUM_CONST_LN_2PI, /**< Shared natural logarithm of twice pi. */
    NUM_CONST_PI_SQUARED, /**< Shared pi squared. */
    NUM_CONST_2PI_CUBED, /**< Shared cube of twice pi. */
    NUM_CONST_I, /**< Shared imaginary unit. */
    NUM_CONST_NEG_I, /**< Shared negative imaginary unit. */
    NUM_CONST_SPEED_OF_LIGHT, /**< Shared SI speed of light. */
    NUM_CONST_ELEMENTARY_CHARGE, /**< Shared SI elementary charge. */
    NUM_CONST_PLANCK, /**< Shared SI Planck constant. */
    NUM_CONST_BOLTZMANN, /**< Shared SI Boltzmann constant. */
    NUM_CONST_AVOGADRO, /**< Shared SI Avogadro constant. */
    NUM_CONST_STANDARD_GRAVITY, /**< Shared standard gravitational acceleration. */
    NUM_CONST_ASTRONOMICAL_UNIT, /**< Shared astronomical unit. */
    NUM_CONST_JULIAN_YEAR, /**< Shared Julian year in seconds. */
    NUM_CONST_NAN, /**< Shared quiet not-a-number. */
    NUM_CONST_INF, /**< Shared positive infinity. */
    NUM_CONST_NEG_INF, /**< Shared negative infinity. */
    NUM_CONST_COUNT /**< Exclusive identity bound. */
} num_constant_id_t;

/** @brief Copy a catalogue handle by its internal identity without materialising digits.
 * @param identity Catalogue index, possibly invalid. @return Shared handle, or invalid with EINVAL.
 * No reference count or allocation is involved; destroying a local handle cannot release its constant.
 */
number_t num_constant_handle(num_constant_id_t identity);
