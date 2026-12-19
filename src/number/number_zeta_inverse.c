/**
 * @file number_zeta_inverse.c
 * @brief Precision-aware refinement of height-ordered non-real Riemann-zeta preimages.
 *
 * Native contour counts establish the ordinal independently of Newton's basin. MPC refinement then
 * uses the original target at increasing guard precision, checks the defining residual and requires
 * agreement after rounding. Counting failures remain failures; they never select a guessed branch.
 * This private Number backend also honours the active cooperative computation controller.
 */
#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>

#include "computation-t.h"
#include "number-t.h"
#define MARS_SHARED_NUMBER_ZETA_INVERSE_INTERNAL_ACCESS
#include "number_zeta_inverse_internal.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

static bool checkpoint(void *context)
{
    (void)context;
    computation_t *control = computation_current();
    return !control || computation_checkpoint(control, 1);
}

static bool capture(mpc_ptr out, number_t value)
{
    NUM_SCOPE(scope);
    number_t converted = num_as_complex_prec(value, (size_t)mpc_get_prec(out));
    return !num_is_nan(converted) &&
        !number_complex_get_mpc(out, number_impl_const(&converted)->value.cx, (size_t)mpc_get_prec(out));
}

/* Subtract one before narrowing: a target immediately beside one needs its own exclusion boundary. */
static bool coarse_target(number_t original, int index, long double target[2], long double *error,
                          long double *right)
{
    NUM_SCOPE(scope);
    number_t delta = num_sub(original, NUM_ONE);
    mpc_t value;
    mpc_init2(value, 128);
    bool ok = capture(value, delta);
    if (ok && mpfr_zero_p(mpc_realref(value)) && mpfr_zero_p(mpc_imagref(value)))
        *right = 4;
    else if (ok) {
        mpfr_exp_t real = mpfr_zero_p(mpc_realref(value)) ? LONG_MIN : mpfr_get_exp(mpc_realref(value));
        mpfr_exp_t imag = mpfr_zero_p(mpc_imagref(value)) ? LONG_MIN : mpfr_get_exp(mpc_imagref(value));
        mpfr_exp_t largest = real > imag ? real : imag;
        *right = largest >= 2 ? 2 : largest < -60 ? 65 : 4 - (long double)largest;
    }
    ok = ok && *right <= 64 && capture(value, original);
    if (ok) {
        target[0] = mpfr_get_ld(mpc_realref(value), MPFR_RNDN);
        target[1] = mpfr_get_ld(mpc_imagref(value), MPFR_RNDN);
        if (index < 0) target[1] = -target[1];
        long double norm = hypotl(target[0], target[1]);
        *error = num_is_zero(original) || num_eq(original, NUM_ONE) ? 0 :
            norm * ldexpl(1, 4 - LDBL_MANT_DIG) + 0x1p-120L;
        ok = isfinite(norm) && isfinite(*error);
    }
    mpc_clear(value);
    if (!ok) errno = ERANGE;
    return ok;
}

static bool inside(mpc_srcptr value, const number_zeta_box_t *box)
{
    return mpfr_cmp_ld(mpc_realref(value), box->left) > 0 &&
        mpfr_cmp_ld(mpc_realref(value), box->right) < 0 &&
        mpfr_cmp_ld(mpc_imagref(value), box->bottom) > 0 &&
        mpfr_cmp_ld(mpc_imagref(value), box->top) < 0;
}

static bool refine(mpc_ptr rounded, number_t original, int index, const number_zeta_box_t *box,
                   mpfr_prec_t work)
{
    mpc_t target, point, value, slope, correction;
    mpc_init2(target, work); mpc_init2(point, work); mpc_init2(value, work);
    mpc_init2(slope, work); mpc_init2(correction, work);
    mpfr_t magnitude;
    mpfr_init2(magnitude, work);
    bool ok = capture(target, original), converged = false;
    if (index < 0) mpc_conj(target, target, MPC_RNDNN);
    mpfr_set_ld(mpc_realref(point), (box->left + box->right) / 2, MPFR_RNDN);
    mpfr_set_ld(mpc_imagref(point), (box->bottom + box->top) / 2, MPFR_RNDN);
    mpfr_prec_t bits = mpc_get_prec(rounded);
    for (unsigned iteration = 0; ok && iteration < 64; ++iteration) {
        ok = checkpoint(NULL) && !number_mpc_zeta_pair(value, slope, point, MPC_RNDNN);
        if (!ok) break;
        mpc_sub(value, value, target, MPC_RNDNN);
        mpc_div(correction, value, slope, MPC_RNDNN);
        mpc_abs(magnitude, correction, MPFR_RNDU);
        if (!mpfr_number_p(magnitude)) { ok = false; break; }
        mpc_sub(point, point, correction, MPC_RNDNN);
        if (mpfr_zero_p(magnitude) || mpfr_get_exp(magnitude) < -bits - 40) {
            converged = inside(point, box);
            break;
        }
        /* A thin height enclosure is not a Newton trust region: intermediate corrections may
         * cross it while converging to its unique root. Only the final point must lie inside. */
        long double real = mpfr_get_ld(mpc_realref(point), MPFR_RNDN);
        long double imag = mpfr_get_ld(mpc_imagref(point), MPFR_RNDN);
        if (!isfinite(real) || !isfinite(imag) || real <= 0 ||
            real < box->left - 1 || real > box->right + 1 ||
            imag < box->bottom - 1 || imag > box->top + 1) { ok = false; break; }
    }
    if (ok && converged) {
        /* Re-evaluate at the final point; a small step alone does not establish a small residual. */
        ok = !number_mpc_zeta_pair(value, slope, point, MPC_RNDNN);
        mpc_sub(value, value, target, MPC_RNDNN);
        mpc_div(correction, value, slope, MPC_RNDNN);
        mpc_abs(magnitude, correction, MPFR_RNDU);
        ok = ok && mpfr_number_p(magnitude) &&
            (mpfr_zero_p(magnitude) || mpfr_get_exp(magnitude) < -bits - 32);
        if (ok) {
            if (index < 0) mpc_conj(point, point, MPC_RNDNN);
            mpc_set(rounded, point, MPC_RNDNN);
        }
    } else ok = false;
    mpfr_clear(magnitude);
    mpc_clear(correction); mpc_clear(slope); mpc_clear(value); mpc_clear(point); mpc_clear(target);
    return ok;
}

/* Keep counting, guarded refinement and result ownership inside the Number backend. */
number_t number_zetainvn_value(number_t target, int index)
{
    size_t bits = num_is_exact(target) ? num_get_default_prec_bits() : num_get_effective_prec_bits(target);
    if (!bits) bits = num_get_default_prec_bits();
    if (bits > 65536 || index > 512 || index < -512) { errno = ERANGE; return NUM_NAN; }
    long double point[2], error = 0, right = 0;
    number_zeta_box_t box;
    if (!coarse_target(target, index, point, &error, &right) ||
        !number_zeta_indexed_box(point, error, right, num_is_real(target),
            (unsigned)(index < 0 ? -index : index), checkpoint, NULL, &box))
        return NUM_NAN;
    mpc_t first, second;
    mpc_init2(first, (mpfr_prec_t)bits); mpc_init2(second, (mpfr_prec_t)bits);
    bool ok = refine(first, target, index, &box, (mpfr_prec_t)bits + 96) &&
        refine(second, target, index, &box, (mpfr_prec_t)bits + 160) && !mpc_cmp(first, second);
    number_t result = NUM_NAN;
    if (ok) {
        number_t *wrapped = number_wrap_complex_mpc(second, bits);
        if (wrapped) result = number_take(wrapped);
    } else if (errno != ECANCELED && errno != E2BIG && errno != ETIMEDOUT) errno = ERANGE;
    mpc_clear(second); mpc_clear(first);
    return result;
}
