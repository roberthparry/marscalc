/**
 * @file calc_format.c
 * @brief Selected-precision display and lossless clipboard presentation for guarded calculator values.
 *
 * Ordinary display uses selected-precision decimals while preserving native exact values, including 0.0 for zero.
 * Large integers use scientific notation without producing their complete decimal expansion for the GUI.
 * Explicit fraction and percentage views
 * change presentation only; DMS conversion belongs to calc_angles.c. Approximate complex components below
 * the selected relative precision are omitted using their normalised direction; exact components remain visible.
 * Fraction view uses mixed numbers for improper ratios and can reconstruct convincing bounded ratios without changing
 * the stored number. Clipboard output extracts
 * exact rational components and writes
 * ordinary numeric input syntax so copying and pasting does not lose exactness. Formatting borrows controller
 * values, uses temporary rounded copies where needed, restores the caller's numeric context and never reconstructs operands.
 */
#include <math.h>
#include <string.h>

#include "format-t.h"
#include "mars_precision.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "number_format_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"

static string_t *calc_decimal_component(number_t value, unsigned precision, bool result_point)
{
    if (num_is_zero(value))
        return num_display_kind(value) == NUM_DISPLAY_EXACT ? num_to_string(value) :
               string_new_with(signbit(num_to_double(value)) ? "-0.0" : "0.0");
    int digits = (int)mars_precision_digits(precision);
    string_t *text;
    if (!num_is_exact(value)) {
        size_t stored = num_get_prec_digits(value);
        if (stored && stored < (size_t)digits)
            digits = (int)stored;
        text = numi_format_value_text(value, 'n', digits);
    } else if (num_is_integer(value) && num_get_exponent2(value) < (long)precision) {
        text = num_to_string(value);
    } else {
        /* Keep every integer bit in the temporary so decimal rounding happens only once, including near ties. */
        size_t working = calc_guarded_precision(precision), saved = num_get_default_prec_bits();
        if (num_is_integer(value)) {
            size_t integer_bits = (size_t)num_get_exponent2(value) + 1;
            if (integer_bits > working)
                working = integer_bits;
        }
        num_set_default_prec_bits(working);
        number_t rounded = num_as_inexact_real_prec(value, working);
        text = num_is_finite(rounded) ? numi_format_value_text(rounded, 'n', digits) : NULL;
        num_destroy(&rounded);
        num_set_default_prec_bits(saved);
    }
    if (text && result_point && num_display_kind(value) == NUM_DISPLAY_FLOATING && !strpbrk(string_c_str(text), ".eE") &&
        string_append_cstr(text, ".0") < 0) {
        string_free(text);
        text = NULL;
    }
    return text;
}

static string_t *calc_decimal_real(number_t value, unsigned precision)
{
    return calc_decimal_component(value, precision, true);
}

/* Direction components provide a scale-independent display budget, including very large or small magnitudes. */
static void calc_complex_visibility(unsigned precision, number_t real, number_t imaginary,
                                    bool *show_real, bool *show_imaginary)
{
    *show_real = !num_is_zero(real);
    *show_imaginary = !num_is_zero(imaginary);
    if (!*show_real || !*show_imaginary || (num_is_exact(real) && num_is_exact(imaginary)))
        return;
    long real_exponent = num_get_exponent2(real), imaginary_exponent = num_get_exponent2(imaginary);
    unsigned long separation = real_exponent >= imaginary_exponent ?
        (unsigned long)real_exponent - (unsigned long)imaginary_exponent :
        (unsigned long)imaginary_exponent - (unsigned long)real_exponent;
    /* Each direction component exceeds 2^(-separation-2); clearly significant parts need no normalisation. */
    if (separation <= precision - 2)
        return;
    NUM_SCOPE(scope);
    /* Widen temporary machine-precision parts before normalising to avoid exponent underflow in their ratio. */
    unsigned working = calc_guarded_precision(precision);
    number_t wide_real = num_as_inexact_real_prec(real, working);
    number_t wide_imaginary = num_as_inexact_real_prec(imaginary, working);
    number_t wide = num_add(wide_real, num_mul(NUM_I, wide_imaginary));
    number_t direction = num_sgn(wide);
    number_t threshold = num_pow10(-(int)mars_precision_digits(precision));
    if (!num_is_finite(direction) || !num_is_finite(threshold))
        return;
    if (!num_is_exact(real))
        *show_real = !num_lt(num_abs(num_real_part(direction)), threshold);
    if (!num_is_exact(imaginary))
        *show_imaginary = !num_lt(num_abs(num_imag_part(direction)), threshold);
}

static string_t *calc_fraction_real(number_t value, unsigned precision)
{
    if (num_is_exact(value) && num_is_integer(value) && num_get_exponent2(value) >= (long)precision)
        return calc_decimal_real(value, precision);
    if (num_is_zero(value) && signbit(num_to_double(value)))
        return calc_decimal_real(value, precision);
    string_t *text = numi_format_fraction_text(value, precision, mars_precision_digits(precision), true);
    return text ? text : calc_decimal_real(value, precision);
}

/* A rounded imaginary coefficient of one omits its digits, including an ordinary decimal-point suffix. */
static bool displayed_unit(const char *text)
{
    if (*text++ != '1') return false;
    if (!*text) return true;
    if (*text++ != '.') return false;
    return !text[strspn(text, "0")];
}

static string_t *calc_value_presentation(number_t value, unsigned precision, bool fraction, bool grid,
                                          unsigned *imaginary_line)
{
    if (imaginary_line) *imaginary_line = 0;
    if (!num_is_finite(value) || precision < 53 || precision > 262144)
        return NULL;
    size_t saved = num_get_default_prec_bits();
    num_set_default_prec_bits(calc_guarded_precision(precision));
    number_t real, imaginary;
    if (!numi_format_borrow_parts(value, &real, &imaginary)) {
        num_set_default_prec_bits(saved);
        return NULL;
    }
    bool show_real, show_imaginary;
    calc_complex_visibility(precision, real, imaginary, &show_real, &show_imaginary);
    bool two_lines = grid && show_real && show_imaginary;
    string_t *(*component_text)(number_t, unsigned) = fraction ? calc_fraction_real : calc_decimal_real;
    string_t *text = show_real || !show_imaginary ? component_text(real, precision) : string_new();
    if (text && show_imaginary) {
        number_t visible_imaginary = imaginary;
        bool negative = num_lt(visible_imaginary, NUM_ZERO);
        string_t *imaginary_text = component_text(visible_imaginary, precision);
        const char *magnitude = imaginary_text ? string_c_str(imaginary_text) : "";
        if (negative && *magnitude == '-')
            ++magnitude;
        bool unit = num_eq(visible_imaginary, negative ? NUM_NEG_ONE : NUM_ONE) || displayed_unit(magnitude);
        string_t *complex = imaginary_text ?
            fmt_string("{real}{sign}{imaginary}{unit}", FMT(real, string_c_str(text)),
                        FMT(sign, two_lines ? (negative ? "\n- " : "\n+ ") :
                                  !show_real ? (negative ? "-" : "") : (negative ? " - " : " + ")),
                        FMT(imaginary, unit ? "" : magnitude), FMT(unit, grid ? "" : "i")) : NULL;
        string_free(imaginary_text);
        string_free(text);
        text = complex;
        if (text && imaginary_line) *imaginary_line = two_lines ? 2 : 1;
    }
    num_set_default_prec_bits(saved);
    return text;
}

/* Decimal rendering is independent of the owning exact value and never becomes a calculation operand. */
string_t *calc_value_text(number_t value, unsigned precision)
{
    return calc_value_presentation(value, precision, false, false, NULL);
}

/* Render visible components and identify the imaginary line without parsing a formatted decimal. */
string_t *calc_value_grid_text(number_t value, unsigned precision, bool fraction, unsigned *imaginary_line)
{
    return calc_value_presentation(value, precision, fraction, true, imaginary_line);
}

/* Keep the result's exact representation while presenting rational parts in decimal by default. */
string_t *calc_result_text(const calc_t *calculator)
{
    number_t value = calc_borrow_result(calculator);
    return calc_value_text(value, calc_precision(calculator));
}

static string_t *calc_fraction_text(const calc_t *calculator)
{
    number_t value = calc_borrow_result(calculator);
    return calc_value_presentation(value, calc_precision(calculator), true, false, NULL);
}

static string_t *calc_percent_text(const calc_t *calculator)
{
    number_t value = calc_borrow_result(calculator);
    if (!num_is_finite(value) || !num_is_real(value))
        return NULL;
    size_t saved = num_get_default_prec_bits(), bits = num_get_prec_bits(value);
    unsigned selected = calc_precision(calculator), working = calc_guarded_precision(selected);
    if (bits < working)
        bits = working;
    num_set_default_prec_bits(bits);
    number_t hundred = num_create_from_long(100), scaled = num_mul(value, hundred);
    string_t *decimal = num_is_zero(scaled) ? string_new_with(signbit(num_to_double(scaled)) ? "-0" : "0") :
                                           calc_decimal_component(scaled, selected, false);
    string_t *text = decimal ? fmt_string("{decimal}%", FMT(decimal)) : NULL;
    string_free(decimal);
    num_destroy(&scaled);
    num_destroy(&hundred);
    num_set_default_prec_bits(saved);
    return text;
}

static string_t *calc_dms_text(const calc_t *calculator)
{
    unsigned digits = mars_precision_digits(calc_precision(calculator));
    return calc_result_dms_text(calculator, digits > 6 ? digits - 6 : 0);
}

/* The four presentation choices share one bounded native dispatch without altering calculator state. */
string_t *calc_result_present(const calc_t *calculator, calc_presentation_t presentation)
{
    static string_t *(*const render[CALC_PRESENTATION_COUNT])(const calc_t *) = {
        [CALC_DECIMAL ] = calc_result_text,
        [CALC_FRACTION] = calc_fraction_text,
        [CALC_PERCENT ] = calc_percent_text,
        [CALC_DMS     ] = calc_dms_text
    };
    return calculator && (unsigned)presentation < CALC_PRESENTATION_COUNT ? render[presentation](calculator) : NULL;
}

static string_t *calc_real_input_text(number_t value)
{
    number_t numerator = NUM_NAN, denominator = NUM_NAN;
    bool approximate = !num_is_exact(value);
    if (approximate || !num_get_fraction_parts(value, &numerator, &denominator)) {
        int digits = (int)num_get_prec_digits(value) + 2;
        string_t *text = approximate ? numi_format_value_text(value, 'n', digits) : num_to_string(value);
        if (text && !num_is_exact(value) && num_is_zero(value) && string_append_cstr(text, ".0") < 0) {
            string_free(text);
            return NULL;
        }
        return text;
    }
    string_t *top = num_to_string(numerator), *bottom = num_to_string(denominator);
    string_t *text = top && bottom ?
        (num_eq(denominator, NUM_ONE) ? string_clone(top) : fmt_string("{top}/{bottom}", FMT(top), FMT(bottom))) : NULL;
    string_free(bottom);
    string_free(top);
    num_destroy(&denominator);
    num_destroy(&numerator);
    return text;
}

/* Clipboard text uses numeric input syntax rather than presentation-only fraction glyphs. */
string_t *calc_result_input_text(const calc_t *calculator)
{
    number_t value = calc_borrow_result(calculator);
    if (!num_is_finite(value))
        return NULL;
    number_t real, imaginary;
    if (!numi_format_borrow_parts(value, &real, &imaginary))
        return NULL;
    string_t *real_text = calc_real_input_text(real);
    if (!real_text || num_is_real(value))
        return real_text;
    string_t *imaginary_text = calc_real_input_text(imaginary);
    string_t *text = NULL;
    if (imaginary_text) {
        const char *coefficient = string_c_str(imaginary_text);
        bool negative = *coefficient == '-';
        if (negative) ++coefficient;
        if (!strcmp(coefficient, "1")) coefficient = "";
        /* Implicit multiplication has the same precedence as division in calculator input. */
        text = num_is_zero(real) ? fmt_string("{sign}{coefficient}i", FMT(sign, negative ? "-" : ""),
                                              FMT(coefficient)) :
               fmt_string("{real_text} {sign} {coefficient}i", FMT(real_text), FMT(sign, negative ? "-" : "+"),
                          FMT(coefficient));
    }
    string_free(imaginary_text);
    string_free(real_text);
    return text;
}
