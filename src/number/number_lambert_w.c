/**
 * @file number_lambert_w.c
 * @brief Guarded complex Lambert W evaluation at the caller's numerical precision.
 *
 * Seeds the selected integer branch using its local branch-point or logarithmic expansion, then refines
 * w exp(w) = z with MPC Halley steps. Convergence checks both the correction and the defining residual;
 * no double-double conversion limits the result. Scratch values are local and computation limits are honoured.
 */
#include "computation-t.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

static bool lambert_finite(mpc_srcptr z)
{
    return mpfr_number_p(mpc_realref(z)) && mpfr_number_p(mpc_imagref(z));
}

static void lambert_seed(mpc_ptr w, mpc_srcptr z, int branch, mpc_ptr probe, mpc_ptr scratch, mpfr_ptr real)
{
    mpfr_set_ui(real, 1, MPFR_RNDN);
    mpfr_exp(real, real, MPFR_RNDN);
    mpc_mul_fr(probe, z, real, MPC_RNDNN);
    mpc_add_ui(probe, probe, 1, MPC_RNDNN);
    mpc_abs(real, probe, MPFR_RNDN);
    bool local = mpfr_cmp_d(real, 0.25) < 0 &&
                 (branch == 0 || (branch == -1 && mpfr_sgn(mpc_imagref(z)) >= 0));
    if (local) {
        /* w = -1 + p - p²/3 + 11p³/72, with the sign of p selecting the branch. */
        mpc_mul_2ui(probe, probe, 1, MPC_RNDNN);
        mpc_sqrt(probe, probe, MPC_RNDNN);
        if (branch == -1) mpc_neg(probe, probe, MPC_RNDNN);
        mpc_sqr(scratch, probe, MPC_RNDNN);
        mpc_div_ui(w, scratch, 3, MPC_RNDNN);
        mpc_sub(w, probe, w, MPC_RNDNN);
        mpc_sub_ui(w, w, 1, MPC_RNDNN);
        mpc_mul(scratch, scratch, probe, MPC_RNDNN);
        mpc_mul_ui(scratch, scratch, 11, MPC_RNDNN);
        mpc_div_ui(scratch, scratch, 72, MPC_RNDNN);
        mpc_add(w, w, scratch, MPC_RNDNN);
    } else if (branch == 0) {
        mpc_abs(real, z, MPFR_RNDN);
        if (mpfr_cmp_d(real, 0.5) < 0) {
            mpc_set(w, z, MPC_RNDNN);
        } else if (mpfr_sgn(mpc_realref(z)) >= 0) {
            mpc_add_ui(w, z, 1, MPC_RNDNN);
            mpc_log(w, w, MPC_RNDNN);
        } else {
            mpc_log(w, z, MPC_RNDNN);
        }
    } else {
        mpc_log(probe, z, MPC_RNDNN);
        mpfr_const_pi(real, MPFR_RNDN);
        mpfr_mul_si(real, real, branch, MPFR_RNDN);
        mpfr_mul_2ui(real, real, 1, MPFR_RNDN);
        mpfr_add(mpc_imagref(probe), mpc_imagref(probe), real, MPFR_RNDN);
        mpc_log(scratch, probe, MPC_RNDNN);
        mpc_sub(w, probe, scratch, MPC_RNDNN);
        mpc_div(scratch, scratch, probe, MPC_RNDNN);
        mpc_add(w, w, scratch, MPC_RNDNN);
    }
}

/* Refine an integer Lambert branch without narrowing its input or result to double-double. */
int number_mpc_lambert_w(mpc_ptr out, mpc_srcptr z, int branch, mpc_rnd_t rounding)
{
    mpfr_prec_t bits = mpc_get_prec(out), work = bits + 64;
    mpc_t x, w, exponential, residual, denominator, scratch, correction;
    mpfr_t magnitude, tolerance, scale, step_scale;
    mpc_init2(x, work);
    mpc_init2(w, work);
    mpc_init2(exponential, work);
    mpc_init2(residual, work);
    mpc_init2(denominator, work);
    mpc_init2(scratch, work);
    mpc_init2(correction, work);
    mpfr_inits2(work, magnitude, tolerance, scale, step_scale, (mpfr_ptr)0);
    int status = -1;
    if (!lambert_finite(z)) goto done;
    if (mpc_cmp_si(z, 0) == 0) {
        if (branch == 0) { mpc_set(w, z, MPC_RNDNN); status = 0; }
        goto done;
    }

    /* Near -1/e the derivative vanishes: retain extra bits lost through cancellation in w exp(w) - z. */
    mpc_set(x, z, MPC_RNDNN);
    mpfr_set_ui(magnitude, 1, MPFR_RNDN);
    mpfr_exp(magnitude, magnitude, MPFR_RNDN);
    mpc_mul_fr(scratch, x, magnitude, MPC_RNDNN);
    mpc_add_ui(scratch, scratch, 1, MPC_RNDNN);
    mpc_abs(magnitude, scratch, MPFR_RNDN);
    if ((branch == 0 || branch == -1) && !mpfr_zero_p(magnitude) && mpfr_get_exp(magnitude) < 0) {
        mpfr_prec_t extra = -mpfr_get_exp(magnitude) / 2 + 8;
        if (extra > bits) extra = bits;
        work += extra;
        mpc_set_prec(x, work); mpc_set_prec(w, work); mpc_set_prec(exponential, work);
        mpc_set_prec(residual, work); mpc_set_prec(denominator, work);
        mpc_set_prec(scratch, work); mpc_set_prec(correction, work);
        mpfr_set_prec(magnitude, work); mpfr_set_prec(tolerance, work);
        mpfr_set_prec(scale, work); mpfr_set_prec(step_scale, work);
        mpc_set(x, z, MPC_RNDNN);
    }
    lambert_seed(w, x, branch, residual, scratch, magnitude);
    mpfr_set_ui_2exp(tolerance, 1, -bits - 8, MPFR_RNDN);
    mpc_abs(scale, x, MPFR_RNDN);
    mpfr_mul(scale, scale, tolerance, MPFR_RNDN);
    for (unsigned step = 0; step < 128; ++step) {
        computation_t *control = computation_current();
        if (control && !computation_checkpoint(control, 1)) break;
        mpc_exp(exponential, w, MPC_RNDNN);
        mpc_mul(residual, w, exponential, MPC_RNDNN);
        mpc_sub(residual, residual, x, MPC_RNDNN);
        mpc_add_ui(scratch, w, 1, MPC_RNDNN);
        mpc_mul(denominator, scratch, exponential, MPC_RNDNN);
        mpc_mul_2ui(scratch, scratch, 1, MPC_RNDNN);
        mpc_add_ui(correction, w, 2, MPC_RNDNN);
        mpc_mul(correction, correction, residual, MPC_RNDNN);
        mpc_div(correction, correction, scratch, MPC_RNDNN);
        mpc_sub(denominator, denominator, correction, MPC_RNDNN);
        mpc_div(correction, residual, denominator, MPC_RNDNN);
        if (!lambert_finite(correction)) break;
        mpc_sub(w, w, correction, MPC_RNDNN);
        mpc_abs(magnitude, correction, MPFR_RNDN);
        mpc_abs(step_scale, w, MPFR_RNDN);
        mpfr_add_ui(step_scale, step_scale, 1, MPFR_RNDN);
        mpfr_mul(step_scale, step_scale, tolerance, MPFR_RNDN);
        if (mpfr_cmp(magnitude, step_scale) > 0) continue;
        mpc_exp(exponential, w, MPC_RNDNN);
        mpc_mul(residual, w, exponential, MPC_RNDNN);
        mpc_sub(residual, residual, x, MPC_RNDNN);
        mpc_abs(magnitude, residual, MPFR_RNDN);
        if (mpfr_cmp(magnitude, scale) <= 0) { status = 0; break; }
    }
done:
    if (status == 0) mpc_set(out, w, rounding);
    else { mpfr_set_nan(mpc_realref(out)); mpfr_set_nan(mpc_imagref(out)); }
    mpfr_clears(magnitude, tolerance, scale, step_scale, (mpfr_ptr)0);
    mpc_clear(correction); mpc_clear(scratch); mpc_clear(denominator);
    mpc_clear(residual); mpc_clear(exponential); mpc_clear(w); mpc_clear(x);
    return status;
}
