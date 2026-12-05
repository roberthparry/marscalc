/**
 * @file number_const_eval.c
 * @brief Directed MPFR evaluation and certified rounding of named real constants.
 *
 * Direct MPFR constants and single-operation formulas use MPFR's correctly rounded results. Composite formulas
 * enclose the mathematical value with outward rounding and increase working precision until both endpoints
 * round to the same destination value. Decimal consumers can request these enclosures independently of the
 * stored binary approximation. No coefficient tables or decimal approximations are used here.
 */
#include <string.h>

#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

static mpfr_rnd_t number_constant_reverse_rounding(mpfr_rnd_t rounding)
{
    return rounding == MPFR_RNDD ? MPFR_RNDU : rounding == MPFR_RNDU ? MPFR_RNDD : rounding;
}

typedef int (*number_mpfr_const_set_fn)(mpfr_t out, mpfr_rnd_t rnd);

static int number_mpfr_set_ui(mpfr_t out, unsigned long value, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, value, rnd);
    return 0;
}

static int number_mpfr_set_si(mpfr_t out, long value, mpfr_rnd_t rnd)
{
    mpfr_set_si(out, value, rnd);
    return 0;
}

static int number_mpfr_set_pi_fraction(mpfr_t out, unsigned long numerator, unsigned long denominator, int sign, mpfr_rnd_t rnd)
{
    mpfr_rnd_t inner = sign < 0 ? number_constant_reverse_rounding(rnd) : rnd;
    mpfr_const_pi(out, inner);
    if (numerator != 1u)
        mpfr_mul_ui(out, out, numerator, inner);
    if (denominator != 1u)
        mpfr_div_ui(out, out, denominator, inner);
    if (sign < 0)
        mpfr_neg(out, out, rnd);
    return 0;
}

static int number_mpfr_set_sqrt_ui_over_ui(mpfr_t out, unsigned long radicand, unsigned long denominator, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, radicand, rnd);
    mpfr_sqrt(out, out, rnd);
    if (denominator != 1u)
        mpfr_div_ui(out, out, denominator, rnd);
    return 0;
}

static int number_mpfr_const_zero(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_ui(out, 0u, rnd);
}

static int number_mpfr_const_one(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_ui(out, 1u, rnd);
}

static int number_mpfr_const_neg_one(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_si(out, -1l, rnd);
}

static int number_mpfr_const_two(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_ui(out, 2u, rnd);
}

static int number_mpfr_const_pi(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_pi_fraction(out, 1u, 1u, 1, rnd);
}

static int number_mpfr_const_2pi(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_pi_fraction(out, 2u, 1u, 1, rnd);
}

static int number_mpfr_const_pi_2(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_pi_fraction(out, 1u, 2u, 1, rnd);
}

static int number_mpfr_const_neg_pi_2(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_pi_fraction(out, 1u, 2u, -1, rnd);
}

static int number_mpfr_const_pi_4(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_pi_fraction(out, 1u, 4u, 1, rnd);
}

static int number_mpfr_const_3pi_4(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_pi_fraction(out, 3u, 4u, 1, rnd);
}

static int number_mpfr_const_pi_6(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_pi_fraction(out, 1u, 6u, 1, rnd);
}

static int number_mpfr_const_pi_3(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_pi_fraction(out, 1u, 3u, 1, rnd);
}

static int number_mpfr_const_half(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 1u, rnd);
    mpfr_div_2ui(out, out, 1u, rnd);
    return 0;
}

static int number_mpfr_const_quarter(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 1u, rnd);
    mpfr_div_2ui(out, out, 2u, rnd);
    return 0;
}

static int number_mpfr_const_one_eighth(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 1u, rnd);
    mpfr_div_2ui(out, out, 3u, rnd);
    return 0;
}

static int number_mpfr_const_one_and_half(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 3u, rnd);
    mpfr_div_2ui(out, out, 1u, rnd);
    return 0;
}

static int number_mpfr_const_one_third(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 1u, rnd);
    mpfr_div_ui(out, out, 3u, rnd);
    return 0;
}

static int number_mpfr_const_one_sixth(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 1u, rnd);
    mpfr_div_ui(out, out, 6u, rnd);
    return 0;
}

static int number_mpfr_const_one_tenth(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 1u, rnd);
    mpfr_div_ui(out, out, 10u, rnd);
    return 0;
}

static int number_mpfr_const_2_pi(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_const_pi(out, number_constant_reverse_rounding(rnd));
    mpfr_ui_div(out, 2u, out, rnd);
    return 0;
}

static int number_mpfr_const_e(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 1u, rnd);
    mpfr_exp(out, out, rnd);
    return 0;
}

static int number_mpfr_const_inv_e(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_si(out, -1, MPFR_RNDN);
    mpfr_exp(out, out, rnd);
    return 0;
}

static int number_mpfr_const_neg_inv_e(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_inv_e(out, number_constant_reverse_rounding(rnd));
    mpfr_neg(out, out, rnd);
    return 0;
}

static int number_mpfr_const_ln2(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_const_log2(out, rnd);
    return 0;
}

static int number_mpfr_const_ln10(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 10u, rnd);
    mpfr_log(out, out, rnd);
    return 0;
}

static int number_mpfr_const_invln2(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_ln2(out, number_constant_reverse_rounding(rnd));
    mpfr_ui_div(out, 1u, out, rnd);
    return 0;
}

static int number_mpfr_const_euler_mascheroni(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_const_euler(out, rnd);
    return 0;
}

static int number_mpfr_const_phi(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 5u, rnd);
    mpfr_sqrt(out, out, rnd);
    mpfr_add_ui(out, out, 1u, rnd);
    mpfr_div_2ui(out, out, 1u, rnd);
    return 0;
}

static int number_mpfr_const_sqrt_half(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_set_ui(out, 1u, rnd);
    mpfr_div_2ui(out, out, 1u, rnd);
    mpfr_sqrt(out, out, rnd);
    return 0;
}

static int number_mpfr_const_sqrt2(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_sqrt_ui_over_ui(out, 2u, 1u, rnd);
}

static int number_mpfr_const_sqrt3(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_sqrt_ui_over_ui(out, 3u, 1u, rnd);
}

static int number_mpfr_const_sqrt2_over_two(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_sqrt_ui_over_ui(out, 2u, 2u, rnd);
}

static int number_mpfr_const_sqrt3_over_two(mpfr_t out, mpfr_rnd_t rnd)
{
    return number_mpfr_set_sqrt_ui_over_ui(out, 3u, 2u, rnd);
}

static int number_mpfr_const_sqrt_2pi(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_2pi(out, rnd);
    mpfr_sqrt(out, out, rnd);
    return 0;
}

static int number_mpfr_const_sqrt_pi(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_pi(out, rnd);
    mpfr_sqrt(out, out, rnd);
    return 0;
}

static int number_mpfr_const_sqrt_pi_over_two(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_pi(out, rnd);
    mpfr_div_2ui(out, out, 1u, rnd);
    mpfr_sqrt(out, out, rnd);
    return 0;
}

static int number_mpfr_const_sqrt1onpi(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_pi(out, number_constant_reverse_rounding(rnd));
    mpfr_ui_div(out, 1u, out, rnd);
    mpfr_sqrt(out, out, rnd);
    return 0;
}

static int number_mpfr_const_2_sqrtpi(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_sqrt_pi(out, number_constant_reverse_rounding(rnd));
    mpfr_ui_div(out, 2u, out, rnd);
    return 0;
}

static int number_mpfr_const_neg_two_over_sqrt_pi(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_2_sqrtpi(out, number_constant_reverse_rounding(rnd));
    mpfr_neg(out, out, rnd);
    return 0;
}

static int number_mpfr_const_inv_sqrt_2pi(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_sqrt_2pi(out, number_constant_reverse_rounding(rnd));
    mpfr_ui_div(out, 1u, out, rnd);
    return 0;
}

static int number_mpfr_const_log_sqrt_2pi(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_sqrt_2pi(out, rnd);
    mpfr_log(out, out, rnd);
    return 0;
}

static int number_mpfr_const_ln_2pi(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_2pi(out, rnd);
    mpfr_log(out, out, rnd);
    return 0;
}

static int number_mpfr_const_pi_squared(mpfr_t out, mpfr_rnd_t rnd)
{
    number_mpfr_const_pi(out, rnd);
    mpfr_mul(out, out, out, rnd);
    return 0;
}

static int number_mpfr_const_2pi_cubed(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_t two_pi;

    mpfr_init2(two_pi, mpfr_get_prec(out));
    number_mpfr_const_2pi(two_pi, rnd);
    mpfr_mul(out, two_pi, two_pi, rnd);
    mpfr_mul(out, out, two_pi, rnd);
    mpfr_clear(two_pi);
    return 0;
}

static int number_mpfr_const_catalan(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_const_catalan(out, rnd);
    return 0;
}

static int number_mpfr_const_apery(mpfr_t out, mpfr_rnd_t rnd)
{
    mpfr_zeta_ui(out, 3, rnd);
    return 0;
}

static int number_mpfr_const_nan(mpfr_t out, mpfr_rnd_t rnd)
{
    (void)rnd;
    mpfr_set_nan(out);
    return 0;
}

static int number_mpfr_const_inf(mpfr_t out, mpfr_rnd_t rnd)
{
    (void)rnd;
    mpfr_set_inf(out, 1);
    return 0;
}

static int number_mpfr_const_ninf(mpfr_t out, mpfr_rnd_t rnd)
{
    (void)rnd;
    mpfr_set_inf(out, -1);
    return 0;
}

static const struct {
    number_mpfr_const_set_fn set;
    bool direct;
} number_mpfr_const_table[NUMBER_CONST_COUNT] = {
    [NUMBER_CONST_ZERO]                    = {number_mpfr_const_zero                         , true },
    [NUMBER_CONST_ONE]                     = {number_mpfr_const_one                          , true },
    [NUMBER_CONST_NEG_ONE]                 = {number_mpfr_const_neg_one                      , true },
    [NUMBER_CONST_HALF]                    = {number_mpfr_const_half                         , true },
    [NUMBER_CONST_ONE_AND_HALF]            = {number_mpfr_const_one_and_half                 , true },
    [NUMBER_CONST_ONE_THIRD]               = {number_mpfr_const_one_third                    , true },
    [NUMBER_CONST_QUARTER]                 = {number_mpfr_const_quarter                      , true },
    [NUMBER_CONST_ONE_SIXTH]               = {number_mpfr_const_one_sixth                    , true },
    [NUMBER_CONST_ONE_EIGHTH]              = {number_mpfr_const_one_eighth                   , true },
    [NUMBER_CONST_ONE_TENTH]               = {number_mpfr_const_one_tenth                    , true },
    [NUMBER_CONST_TWO]                     = {number_mpfr_const_two                          , true },
    [NUMBER_CONST_PI]                      = {number_mpfr_const_pi                           , true },
    [NUMBER_CONST_2PI]                     = {number_mpfr_const_2pi                          , true },
    [NUMBER_CONST_PI_2]                    = {number_mpfr_const_pi_2                         , true },
    [NUMBER_CONST_NEG_PI_2]                = {number_mpfr_const_neg_pi_2                     , true },
    [NUMBER_CONST_PI_4]                    = {number_mpfr_const_pi_4                         , true },
    [NUMBER_CONST_3PI_4]                   = {number_mpfr_const_3pi_4                        , false},
    [NUMBER_CONST_PI_6]                    = {number_mpfr_const_pi_6                         , false},
    [NUMBER_CONST_PI_3]                    = {number_mpfr_const_pi_3                         , false},
    [NUMBER_CONST_2_PI]                    = {number_mpfr_const_2_pi                         , false},
    [NUMBER_CONST_E]                       = {number_mpfr_const_e                            , true },
    [NUMBER_CONST_INV_E]                   = {number_mpfr_const_inv_e                        , true },
    [NUMBER_CONST_NEG_INV_E]               = {number_mpfr_const_neg_inv_e                    , true },
    [NUMBER_CONST_LN2]                     = {number_mpfr_const_ln2                          , true },
    [NUMBER_CONST_LN10]                    = {number_mpfr_const_ln10                         , true },
    [NUMBER_CONST_INVLN2]                  = {number_mpfr_const_invln2                       , false},
    [NUMBER_CONST_EULER_MASCHERONI]        = {number_mpfr_const_euler_mascheroni             , true },
    [NUMBER_CONST_PHI]                     = {number_mpfr_const_phi                          , false},
    [NUMBER_CONST_SQRT_HALF]               = {number_mpfr_const_sqrt_half                    , true },
    [NUMBER_CONST_SQRT2]                   = {number_mpfr_const_sqrt2                        , true },
    [NUMBER_CONST_SQRT3]                   = {number_mpfr_const_sqrt3                        , true },
    [NUMBER_CONST_SQRT2_OVER_TWO]          = {number_mpfr_const_sqrt2_over_two               , true },
    [NUMBER_CONST_SQRT3_OVER_TWO]          = {number_mpfr_const_sqrt3_over_two               , true },
    [NUMBER_CONST_SQRT_2PI]                = {number_mpfr_const_sqrt_2pi                     , false},
    [NUMBER_CONST_SQRT_PI]                 = {number_mpfr_const_sqrt_pi                      , false},
    [NUMBER_CONST_SQRT_PI_OVER_TWO]        = {number_mpfr_const_sqrt_pi_over_two             , false},
    [NUMBER_CONST_SQRT1ONPI]               = {number_mpfr_const_sqrt1onpi                    , false},
    [NUMBER_CONST_2_SQRTPI]                = {number_mpfr_const_2_sqrtpi                     , false},
    [NUMBER_CONST_NEG_TWO_OVER_SQRT_PI]    = {number_mpfr_const_neg_two_over_sqrt_pi         , false},
    [NUMBER_CONST_INV_SQRT_2PI]            = {number_mpfr_const_inv_sqrt_2pi                 , false},
    [NUMBER_CONST_LOG_SQRT_2PI]            = {number_mpfr_const_log_sqrt_2pi                 , false},
    [NUMBER_CONST_LN_2PI]                  = {number_mpfr_const_ln_2pi                       , false},
    [NUMBER_CONST_PI_SQUARED]              = {number_mpfr_const_pi_squared                   , false},
    [NUMBER_CONST_2PI_CUBED]               = {number_mpfr_const_2pi_cubed                    , false},
    [NUMBER_CONST_CATALAN]                 = {number_mpfr_const_catalan                      , true },
    [NUMBER_CONST_APERY]                   = {number_mpfr_const_apery                        , true },
    [NUMBER_CONST_NAN]                     = {number_mpfr_const_nan                          , true },
    [NUMBER_CONST_INF]                     = {number_mpfr_const_inf                          , true },
    [NUMBER_CONST_NINF]                    = {number_mpfr_const_ninf                         , true },
};

/* Enclose a named real constant using its monotone directed formula. */
bool number_mpfr_const_bounds(mpfr_ptr lower, mpfr_ptr upper, number_const_id_t id)
{
    if ((unsigned)id >= NUMBER_CONST_COUNT || !number_mpfr_const_table[id].set)
        return false;
    number_mpfr_const_table[id].set(lower, MPFR_RNDD);
    number_mpfr_const_table[id].set(upper, MPFR_RNDU);
    return true;
}

/* Return a correctly rounded constant, including composites with several intermediate operations. */
int number_mpfr_set_const_id(mpfr_ptr out, number_const_id_t id)
{
    if ((unsigned)id >= NUMBER_CONST_COUNT || !number_mpfr_const_table[id].set)
        return -1;
    if (number_mpfr_const_table[id].direct)
        return number_mpfr_const_table[id].set(out, MPFR_RNDN);
    mpfr_prec_t precision = mpfr_get_prec(out), guard = 32;
    if (precision > MPFR_PREC_MAX - guard) {
        mpfr_set_nan(out);
        return -1;
    }
    mpfr_t lower, upper, rounded_upper;
    mpfr_inits2(precision + guard, lower, upper, (mpfr_ptr)0);
    mpfr_init2(rounded_upper, precision);
    int result = -1;
    for (;;) {
        number_mpfr_const_bounds(lower, upper, id);
        mpfr_set(out, lower, MPFR_RNDN);
        mpfr_set(rounded_upper, upper, MPFR_RNDN);
        if (mpfr_equal_p(out, rounded_upper)) {
            result = 0;
            break;
        }
        if (guard > (MPFR_PREC_MAX - precision) / 2)
            break;
        guard *= 2;
        mpfr_set_prec(lower, precision + guard);
        mpfr_set_prec(upper, precision + guard);
    }
    mpfr_clears(lower, upper, rounded_upper, (mpfr_ptr)0);
    if (result)
        mpfr_set_nan(out);
    return result;
}

/* Certify decimal output independently of the retained, rounded binary approximation. */
string_t *number_constant_format(number_const_id_t id, mpfr_prec_t precision,
                                number_constant_render_fn render, void *context)
{
    if (!render || precision < MPFR_PREC_MIN || precision > MPFR_PREC_MAX - 32)
        return NULL;
    mpfr_prec_t guard = 32;
    mpfr_t lower, upper;
    mpfr_inits2(precision + guard, lower, upper, (mpfr_ptr)0);
    string_t *result = NULL;
    for (;;) {
        if (!number_mpfr_const_bounds(lower, upper, id) || !mpfr_number_p(lower) || !mpfr_number_p(upper))
            break;
        bool first_stable = true, last_stable = true;
        string_t *first = render(lower, MPFR_RNDD, context, &first_stable);
        string_t *last = first ? render(upper, MPFR_RNDU, context, &last_stable) : NULL;
        bool valid = first && last;
        bool same = valid && first_stable && last_stable && !strcmp(string_c_str(first), string_c_str(last));
        string_free(last);
        if (same) {
            result = first;
            break;
        }
        string_free(first);
        if (!valid || guard > (MPFR_PREC_MAX - precision) / 2)
            break;
        guard *= 2;
        mpfr_set_prec(lower, precision + guard);
        mpfr_set_prec(upper, precision + guard);
    }
    mpfr_clears(lower, upper, (mpfr_ptr)0);
    return result;
}

