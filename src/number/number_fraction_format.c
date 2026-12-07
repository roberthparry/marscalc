/**
 * @file number_fraction_format.c
 * @brief Bounded rational reconstruction for explicit numerical fraction presentation.
 *
 * Formats exact rational operands directly and checks inferred candidates against native real values without reparsing
 * the stored operand. Continued fractions identify small ratios; a linear repetition check also recognises groups
 * continuing to the selected decimal boundary. Optional mixed-number output uses exact quotient and remainder operations.
 * Every candidate is checked against the original binary value at the full selected precision. Large decimal
 * denominators and weak accidental matches are rejected. Only text is returned: values, replay sources and
 * the calling thread's precision remain unchanged. Calculator formatting uses the controlled number facade.
 */
#include <stdlib.h>
#include <string.h>

#include "computation-t.h"
#define MARS_SHARED_NUMBER_FORMAT_INTERNAL_ACCESS
#include "internal/number_format_internal.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

static bool number_fraction_allowed(mpq_srcptr candidate, mpz_srcptr bound)
{
    mpz_srcptr denominator = mpq_denref(candidate);
    if (mpz_cmp(denominator, bound) >= 0)
        return false;
    if (mpz_cmp_ui(denominator, 10000) < 0)
        return true;
    mpz_t remaining, factor;
    mpz_inits(remaining, factor, NULL);
    mpz_set_ui(factor, 2);
    mp_bitcnt_t twos = mpz_remove(remaining, denominator, factor);
    mpz_set_ui(factor, 5);
    mp_bitcnt_t fives = mpz_remove(remaining, remaining, factor);
    /* Reject long decimal denominators even after their obvious factors of two or five were cancelled. */
    bool allowed = !twos || !fives || mpz_cmp_ui(remaining, 1) != 0;
    mpz_clears(remaining, factor, NULL);
    return allowed;
}

static bool number_fraction_matches(mpq_srcptr original, mpq_srcptr candidate, mpq_srcptr tolerance,
                                    bool require_margin, mpz_t *scratch)
{
    mpz_mul(scratch[0], mpq_numref(original), mpq_denref(candidate));
    mpz_mul(scratch[1], mpq_denref(original), mpq_numref(candidate));
    mpz_sub(scratch[0], scratch[0], scratch[1]);
    mpz_abs(scratch[0], scratch[0]);
    mpz_mul(scratch[1], scratch[0], mpq_denref(tolerance));
    mpz_mul_ui(scratch[1], scratch[1], 65536);
    mpz_mul(scratch[2], mpq_denref(original), mpq_denref(candidate));
    mpz_mul(scratch[2], scratch[2], mpq_numref(tolerance));
    /* Allow one final displayed decimal unit, with a tiny allowance for the guarded binary conversion. */
    mpz_mul_ui(scratch[2], scratch[2], 65537);
    if (mpz_cmp(scratch[1], scratch[2]) > 0)
        return false;
    if (!require_margin)
        return true;
    /* A generic convergent of an irrational has error of order 1/q^2, rather than six extra decimal places. */
    mpz_mul(scratch[1], scratch[0], mpq_denref(candidate));
    mpz_mul_ui(scratch[1], scratch[1], 1000000);
    return mpz_cmp(scratch[1], mpq_denref(original)) <= 0;
}

static bool number_fraction_repetition(char *text, mpfr_exp_t exponent, bool negative, mpq_srcptr original,
                                       mpq_ptr candidate, mpz_srcptr bound, mpq_srcptr tolerance, mpz_t *scratch)
{
    size_t count = strlen(text);
    size_t trailing_zeroes = 0;
    while (trailing_zeroes < count && text[count - 1 - trailing_zeroes] == '0')
        ++trailing_zeroes;
    size_t *matches = calloc(count, sizeof *matches);
    bool found = false;
    if (!matches || count < 6)
        goto done;
    /* Z lengths on the reversed mantissa find repeated suffixes without a quadratic search over periods. */
    size_t left = 0, right = 0;
    computation_t *control = computation_current();
    for (size_t i = 1; i < count; ++i) {
        if (!(i % 1024) && control && !computation_checkpoint(control, 0))
            goto done;
        if (i < right)
            matches[i] = matches[i - left] < right - i ? matches[i - left] : right - i;
        while (i + matches[i] < count && text[count - 1 - matches[i]] == text[count - 1 - i - matches[i]])
            ++matches[i];
        if (i + matches[i] > right) {
            left = i;
            right = i + matches[i];
        }
    }
    for (size_t period = 1; period < count && !found; ++period) {
        if (!(period % 1024) && control && !computation_checkpoint(control, 0))
            goto done;
        size_t repeated = period + matches[period];
        if (matches[period] < 6 || period <= trailing_zeroes)
            continue;
        size_t prefix = count - repeated;
        /* A finite decimal's zero-filled tail supplies no evidence of a recurring fraction. */
        char saved = text[prefix + period];
        text[prefix + period] = '\0';
        mpz_set_str(mpq_numref(candidate), text, 10);
        text[prefix + period] = saved;
        mpz_set_ui(scratch[0], 0);
        if (prefix) {
            saved = text[prefix];
            text[prefix] = '\0';
            mpz_set_str(scratch[0], text, 10);
            text[prefix] = saved;
        }
        mpz_sub(mpq_numref(candidate), mpq_numref(candidate), scratch[0]);
        mpz_ui_pow_ui(mpq_denref(candidate), 10, period);
        mpz_sub_ui(mpq_denref(candidate), mpq_denref(candidate), 1);
        long scale = (long)exponent - (long)prefix;
        mpz_ui_pow_ui(scratch[0], 10, scale < 0 ? (unsigned long)-scale : (unsigned long)scale);
        mpz_mul(scale < 0 ? mpq_denref(candidate) : mpq_numref(candidate),
                scale < 0 ? mpq_denref(candidate) : mpq_numref(candidate), scratch[0]);
        if (negative)
            mpz_neg(mpq_numref(candidate), mpq_numref(candidate));
        mpq_canonicalize(candidate);
        found = number_fraction_allowed(candidate, bound) &&
                number_fraction_matches(original, candidate, tolerance, false, scratch);
    }
done:
    free(matches);
    return found;
}

static bool number_fraction_convergents(mpq_srcptr original, mpq_ptr candidate, mpz_srcptr bound,
                                         mpq_srcptr tolerance, mpz_t *scratch)
{
    mpz_t numerator, denominator, quotient, remainder, previous_top, top, next_top, previous_bottom, bottom, next_bottom;
    mpz_inits(numerator, denominator, quotient, remainder, previous_top, top, next_top,
               previous_bottom, bottom, next_bottom, NULL);
    mpz_abs(numerator, mpq_numref(original));
    mpz_set(denominator, mpq_denref(original));
    mpz_set_ui(top, 1);
    mpz_set_ui(previous_bottom, 1);
    computation_t *control = computation_current();
    bool found = false;
    for (unsigned i = 0; i < 8192 && mpz_sgn(denominator) && !found; ++i) {
        if (control && !computation_checkpoint(control, 1))
            break;
        mpz_fdiv_qr(quotient, remainder, numerator, denominator);
        mpz_mul(next_bottom, quotient, bottom);
        mpz_add(next_bottom, next_bottom, previous_bottom);
        if (mpz_cmp(next_bottom, bound) >= 0)
            break;
        mpz_mul(next_top, quotient, top);
        mpz_add(next_top, next_top, previous_top);
        mpz_set(mpq_numref(candidate), next_top);
        mpz_set(mpq_denref(candidate), next_bottom);
        if (mpz_sgn(mpq_numref(original)) < 0)
            mpz_neg(mpq_numref(candidate), mpq_numref(candidate));
        found = number_fraction_allowed(candidate, bound) &&
                number_fraction_matches(original, candidate, tolerance, true, scratch);
        mpz_swap(previous_top, top);
        mpz_swap(top, next_top);
        mpz_swap(previous_bottom, bottom);
        mpz_swap(bottom, next_bottom);
        mpz_swap(numerator, denominator);
        mpz_swap(denominator, remainder);
    }
    mpz_clears(numerator, denominator, quotient, remainder, previous_top, top, next_top,
                previous_bottom, bottom, next_bottom, NULL);
    return found;
}

/* Fraction rendering and reconstruction produce text only and never replace the borrowed operand. */
string_t *numi_format_fraction_text(number_t value, unsigned precision, unsigned digits, bool mixed)
{
    if (precision < 53 || precision > 262144 || digits < 17 || digits > 78914 ||
        !num_is_finite(value) || !num_is_real(value))
        return NULL;
    string_t *(*render)(const number_mpq_t *) = mixed ? number_mpq_to_mixed_text : number_mpq_to_text;
    if (num_is_exact(value))
        return number_kind_value(&value) == NUMBER_MPQ ? render(number_impl_const(&value)->value.mpq) : num_to_string(value);
    computation_t *control = computation_current();
    if (control && !computation_checkpoint(control, 0))
        return NULL;
    number_t converted = num_as_inexact_real_prec(value, precision + 32);
    string_t *text = NULL;
    if (number_kind_value(&converted) != NUMBER_MPFR)
        goto done;
    mpfr_srcptr real = number_mpfr_value(number_impl_const(&converted)->value.mpfr);
    if (!real || !mpfr_number_p(real))
        goto done;
    if (mpfr_zero_p(real)) {
        text = string_new_with(mpfr_signbit(real) ? "-0" : "0");
        goto done;
    }
    mpfr_exp_t exponent = mpfr_get_exp(real);
    if (exponent > (long)precision || exponent < -(long)precision)
        goto done;
    mpfr_exp_t decimal_exponent;
    char *buffer = mpfr_get_str(NULL, &decimal_exponent, 10, digits, real, MPFR_RNDN);
    if (!buffer)
        goto done;
    mpq_t original, candidate, tolerance;
    mpq_inits(original, candidate, tolerance, NULL);
    mpfr_get_q(original, real);
    mpz_t bound, scratch[3];
    mpz_inits(bound, scratch[0], scratch[1], scratch[2], NULL);
    mpz_ui_pow_ui(bound, 10, 2 * digits / 3);
    long scale = (long)digits - (long)decimal_exponent;
    mpq_set_ui(tolerance, 1, 1);
    mpz_ui_pow_ui(scale >= 0 ? mpq_denref(tolerance) : mpq_numref(tolerance), 10,
                   scale >= 0 ? (unsigned long)scale : (unsigned long)-scale);
    bool found = number_fraction_repetition(buffer + (*buffer == '-'), decimal_exponent, mpfr_signbit(real),
                                            original, candidate, bound, tolerance, scratch);
    if (!found && (!control || computation_checkpoint(control, 0))) {
        /* A rounded final digit can obscure a recurring tail; truncation reveals it without lowering precision. */
        mpfr_exp_t truncated_exponent;
        char *truncated = mpfr_get_str(NULL, &truncated_exponent, 10, digits, real, MPFR_RNDZ);
        if (truncated && (truncated_exponent != decimal_exponent || strcmp(truncated, buffer)))
            found = number_fraction_repetition(truncated + (*truncated == '-'), truncated_exponent,
                                                mpfr_signbit(real), original, candidate, bound, tolerance, scratch);
        if (truncated)
            mpfr_free_str(truncated);
    }
    if (!found)
        found = number_fraction_convergents(original, candidate, bound, tolerance, scratch);
    if (found && (!control || computation_checkpoint(control, 0))) {
        number_mpq_t *fraction = number_mpq_from_mpq(candidate);
        text = fraction ? render(fraction) : NULL;
        number_mpq_free(fraction);
    }
    mpz_clears(bound, scratch[0], scratch[1], scratch[2], NULL);
    mpq_clears(original, candidate, tolerance, NULL);
    mpfr_free_str(buffer);
done:
    num_destroy(&converted);
    return text;
}
