/**
 * @file mars_precision.h
 * @brief Shared freestanding precision policy for native desktop and Lab controls.
 *
 * Defines the linear bit-valued slider axis, binary64/double-double/64-bit click steps and custom conversions once.
 * Functions allocate nothing, retain no state and are safe for native C and freestanding WebAssembly callers.
 */
#ifndef MARS_PRECISION_H
#define MARS_PRECISION_H

/**
 * @brief Convert a custom precision request to bits.
 * @param value Whole bits or decimal digits. @param digits Zero selects bits; one selects decimal digits.
 * @return Bits in 53..262144, or zero for invalid units, fractional/non-finite input or an out-of-range result.
 * Decimal requests round-trip through mars_precision_digits() to the requested count; bit requests stay exact.
 */
unsigned mars_precision_bits(double value, unsigned digits);

/** @brief Count displayed decimal digits. @param bits Requested bits, clamped to policy limits. @return ceil(bits*log10(2)). */
unsigned mars_precision_digits(double bits);

/** @brief Read the linear bit-valued slider. @param position Bits, rounded and clamped to 53..6656. @return Precision. */
unsigned mars_precision_slider_bits(double position);

/** @brief Position the slider on its bit axis. @param bits Requested precision. @return Bits clamped to 53..6656. */
unsigned mars_precision_slider_position(unsigned bits);

/**
 * @brief Select the next offered precision.
 * @param bits Current bits; values above the slider range select its maximum before stepping.
 * @param direction Positive increases; zero/negative decreases once inside the slider range.
 * @return Offered precision between 53 and 6656 bits; no global setting is changed.
 */
unsigned mars_precision_step(double bits, int direction);

#endif
