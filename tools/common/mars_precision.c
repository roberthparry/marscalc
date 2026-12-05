/**
 * @file mars_precision.c
 * @brief Shared allocation-free precision conversions and slider steps.
 *
 * Used by GTK calculator controls and Lab WebAssembly wrappers. Arithmetic on these small configuration
 * integers never represents calculator operands and never changes the numerical engine's global precision.
 */
#include "mars_precision.h"

/* Validate custom bits/digits with the same ceiling in both applications. */
unsigned mars_precision_bits(double value, unsigned digits)
{
    if (digits > 1 || !(value >= (digits ? 17 : 53)) || value > 262144 || value != (unsigned)value)
        return 0;
    double converted = digits ? value * 3.32192809488736234787 : value;
    /* Invert the displayed ceil(bits*log10(2)) count without rounding up twice. */
    unsigned bits = (unsigned)converted;
    return bits <= 262144 ? bits : 0;
}

/* Round the decimal presentation capacity upwards. */
unsigned mars_precision_digits(double bits)
{
    if (!(bits > 53))
        return 17;
    if (bits > 262144)
        bits = 262144;
    double digits = bits * 0.30102999566398119521;
    unsigned whole = (unsigned)digits;
    return whole + (digits > whole);
}

/* The slider's numerical axis is bits, so its native thumb position is linear in precision. */
unsigned mars_precision_slider_bits(double position)
{
    return !(position >= 53) ? 53 : position >= 6656 ? 6656 : (unsigned)(position + 0.5);
}

/* Preserve custom precision exactly inside the numerical axis and clamp only beyond its endpoints. */
unsigned mars_precision_slider_position(unsigned bits)
{
    return bits < 53 ? 53 : bits > 6656 ? 6656 : bits;
}

/* Step between binary64, double-double, 192 bits and successive 64-bit values. */
unsigned mars_precision_step(double bits, int direction)
{
    if (bits > 6656)
        return 6656;
    unsigned current = !(bits >= 53) ? 53 : (unsigned)bits;
    if (direction > 0) {
        if (current < 106)
            return 106;
        if (current < 192)
            return 192;
        return current >= 6656 ? 6656 : (current / 64 + 1) * 64;
    }
    if (current <= 106)
        return 53;
    if (current <= 192)
        return 106;
    return ((current - 1) / 64) * 64;
}
