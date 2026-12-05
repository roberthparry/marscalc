/**
 * @file number_random.c
 * @brief Uniform random real construction at the configured multiprecision.
 *
 * Fills a GMP integer with independent random bits from the existing libsodium source, masks unused limb bits,
 * and scales the integer exactly into [0, 1) in an MPFR payload. No fixed-precision intermediate or text parsing
 * limits the result. Returned values participate in the number module's ordinary ownership and scope rules.
 */

#include <sodium.h>

#include "number-t.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

/* Sample a p-bit integer and scale it by 2^-p at the current default precision. */
number_t num_rand(void)
{
    size_t precision = num_get_default_prec_bits();
    if (precision < (size_t)MPFR_PREC_MIN || precision > (size_t)MPFR_PREC_MAX || sodium_init() < 0)
        return number_invalid();
    number_mpfr_t *value = number_mpfr_new_prec(precision);
    if (!value)
        return number_invalid();

    mpz_t integer;
    mpz_init2(integer, (mp_bitcnt_t)precision);
    mp_size_t count = (mp_size_t)((precision - 1) / GMP_NUMB_BITS + 1);
    mp_ptr limbs = mpz_limbs_write(integer, count);
    randombytes_buf(limbs, (size_t)count * sizeof(*limbs));
#if GMP_NAIL_BITS != 0
    for (mp_size_t i = 0; i < count; ++i)
        limbs[i] &= GMP_NUMB_MASK;
#endif
    unsigned remainder = (unsigned)(precision % GMP_NUMB_BITS);
    if (remainder)
        limbs[count - 1] &= ((mp_limb_t)1 << remainder) - 1;
    mpz_limbs_finish(integer, count);
    mpfr_set_z(value->value, integer, MPFR_RNDN);
    mpfr_div_2ui(value->value, value->value, (unsigned long)precision, MPFR_RNDN);
    mpz_clear(integer);
    return number_take_mpfr(value);
}
