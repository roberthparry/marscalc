/**
 * @file number_maths.c
 * @brief Generic elementary and special mathematical functions.
 *
 * Dispatches supported scalar functions across number representations and manages mathematical domain handling.
 * Forward functions and their selected inverses share their owning families. Guarded real and complex refinement
 * is private shared machinery used by ordinary per-function backend callbacks.
 * Dedicated cylindrical, polynomial and signal families live in companion units.
 *
 * This belongs to number_t's shared scalar layer. Preserve exactness, precision policy and the distinction between
 * borrowed aliases and independently owned numeric values.
 */

#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "computation-t.h"
#include "number-t.h"
#include "string-t.h"
#define MARS_SHARED_QFLOAT_INTERNAL_ACCESS
#include "internal/qfloat_internal.h"
#define MARS_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"

/* Ordinary forward and slope callbacks describe a branch to the shared guarded root refiner. */
typedef struct _number_root_problem_t number_root_problem_t;

struct _number_root_problem_t {
    number_t (*forward)(number_t);
    number_t (*slope)(number_t);
    number_t (*value_slope)(number_t, number_t *);
    number_t (*binary_forward)(number_t, number_t);
    number_t (*binary_slope)(number_t, number_t);
    number_t (*binary_value_slope)(number_t, number_t, number_t *);
    int (*mpfr_forward)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
    int (*mpfr_slope)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
    bool second_argument;
    bool increasing;
    bool grow_lower;
    bool grow_upper;
    bool stationary_zero;
    double anchor;
    bool (*prepare)(mpfr_srcptr, number_t, mpfr_ptr, mpfr_ptr, mpfr_ptr, mpfr_ptr, size_t, bool *);
    bool (*real_inverse)(mpfr_ptr, mpfr_srcptr, number_t, size_t);
    bool (*complex_inverse)(mpc_ptr, mpc_srcptr, size_t);
    bool (*parameter_valid)(number_t);
};

/* Forward declarations for the ordinary cross-family gamma and exponential-integral identities. */
static const number_root_problem_t digamma_root, lgamma_root, ei_root;

static bool inverse_checkpoint(void)
{
    computation_t *control = computation_current();
    return !control || computation_checkpoint(control, 1);
}

static number_t inverse_real_number(mpfr_srcptr x)
{
    return number_take_mpfr(number_mpfr_from_mpfr(x, (size_t)mpfr_get_prec(x)));
}

static bool inverse_real_copy(mpfr_ptr out, number_t x)
{
    if (!num_is_real(x)) return false;
    number_kind_t kind = number_kind_value(&x);
    if (kind == NUMBER_MPFR && !num_is_immortal(x)) {
        mpfr_srcptr value = number_mpfr_value(number_impl_const(&x)->value.mpfr);
        mpfr_set(out, value, MPFR_RNDN);
        return !mpfr_nan_p(out);
    }
    bool complex_storage = kind == NUMBER_COMPLEX || kind == NUMBER_QCOMPLEX || kind == NUMBER_CDOUBLE;
    number_t component = complex_storage ? num_real_part(x) : NUM_NAN;
    if (complex_storage) x = component;
    number_t real = num_as_inexact_real_prec(x, (size_t)mpfr_get_prec(out));
    bool ok = num_is_real(real) && !num_is_nan(real);
    if (ok) mpfr_set(out, number_mpfr_value(number_impl_const(&real)->value.mpfr), MPFR_RNDN);
    num_destroy(&real);
    if (complex_storage) num_destroy(&component);
    return ok;
}

static number_t inverse_forward(const number_root_problem_t *problem, number_t x, number_t parameter)
{
    if (problem->binary_forward)
        return problem->second_argument ? problem->binary_forward(parameter, x) : problem->binary_forward(x, parameter);
    return problem->forward(x);
}

static number_t inverse_slope(const number_root_problem_t *problem, number_t x, number_t parameter)
{
    return problem->binary_slope ? problem->binary_slope(x, parameter) : problem->slope(x);
}

static bool inverse_forward_real(mpfr_ptr out, const number_root_problem_t *problem, mpfr_srcptr x,
                                 number_t parameter, bool slope)
{
    int (*native)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t) = slope ? problem->mpfr_slope : problem->mpfr_forward;
    if (native) {
        native(out, x, MPFR_RNDN);
        return !mpfr_nan_p(out);
    }
    NUM_SCOPE(scope);
    number_t argument = inverse_real_number(x);
    number_t value = slope ? inverse_slope(problem, argument, parameter) : inverse_forward(problem, argument, parameter);
    return inverse_real_copy(out, value);
}

static number_t inverse_value_slope(const number_root_problem_t *problem, number_t x, number_t parameter,
                                     number_t *derivative)
{
    return problem->binary_value_slope ? problem->binary_value_slope(x, parameter, derivative) :
                                        problem->value_slope(x, derivative);
}

static bool inverse_value_slope_real(mpfr_ptr out, mpfr_ptr slope, const number_root_problem_t *problem,
                                     mpfr_srcptr x, number_t parameter)
{
    NUM_SCOPE(scope);
    number_t argument = inverse_real_number(x), derivative = NUM_NAN;
    number_t value = inverse_value_slope(problem, argument, parameter, &derivative);
    return inverse_real_copy(out, value) && inverse_real_copy(slope, derivative);
}

static bool inverse_real(mpfr_ptr out, const number_root_problem_t *problem, mpfr_srcptr target,
                          number_t parameter, size_t accuracy);

/* Set a native asymptotic starting value and certify the monotone branch before growing its bracket. */
static bool inverse_real_start(const number_root_problem_t *problem, mpfr_srcptr y, number_t parameter,
                                mpfr_ptr lo, mpfr_ptr hi, mpfr_ptr x, mpfr_ptr temporary, size_t accuracy,
                                bool *complete)
{
    mpfr_set_zero(lo, 1);
    mpfr_set_ui(hi, 1, MPFR_RNDN);
    mpfr_set_d(x, 0.5, MPFR_RNDN);
    *complete = false;
    return !problem->prepare || problem->prepare(y, parameter, lo, hi, x, temporary, accuracy, complete);
}

static bool inverse_real(mpfr_ptr out, const number_root_problem_t *problem, mpfr_srcptr target,
                          number_t parameter, size_t accuracy)
{
    mpfr_prec_t work = mpfr_get_prec(out);
    mpfr_t lo, hi, initial_lo, initial_hi, x, value, derivative, residual, next, bound, temporary;
    mpfr_inits2(work, lo, hi, initial_lo, initial_hi, x, value, derivative, residual, next, bound, temporary,
                (mpfr_ptr)0);
    bool ok = false, endpoint = false, increasing = problem->increasing;
    bool paired = problem->value_slope || problem->binary_value_slope;
    if (!mpfr_number_p(target) ||
        !inverse_real_start(problem, target, parameter, lo, hi, x, temporary, accuracy, &endpoint)) goto done;
    if (endpoint) { mpfr_set(out, x, MPFR_RNDN); ok = true; goto done; }
    for (unsigned i = 0; i < 8192; ++i) {
        if (!inverse_checkpoint() || !inverse_forward_real(value, problem, hi, parameter, false) || mpfr_nan_p(value)) goto done;
        int comparison = mpfr_cmp(value, target);
        if (comparison == 0) { mpfr_set(out, hi, MPFR_RNDN); ok = true; goto done; }
        if (increasing ? comparison > 0 : comparison < 0) break;
        if (!problem->grow_upper) goto done;
        mpfr_mul_ui(hi, hi, 2, MPFR_RNDN);
        if (!mpfr_number_p(hi) || i == 8191) goto done;
    }
    if (problem->grow_lower) {
        for (unsigned i = 0; i < 8192; ++i) {
            if (!inverse_checkpoint() || !inverse_forward_real(value, problem, lo, parameter, false)) goto done;
            if (mpfr_lessequal_p(value, target)) break;
            mpfr_mul_ui(lo, lo, 2, MPFR_RNDN);
            if (i == 8191) goto done;
        }
    }
    if (mpfr_lessequal_p(x, lo) || mpfr_greaterequal_p(x, hi)) {
        mpfr_add(x, lo, hi, MPFR_RNDN);
        mpfr_div_ui(x, x, 2, MPFR_RNDN);
    }
    mpfr_set(initial_lo, lo, MPFR_RNDN);
    mpfr_set(initial_hi, hi, MPFR_RNDN);
    mpfr_prec_t stage = work;
    /* Work backwards so the penultimate stage is half-sized rather than almost full-sized. */
    if (work > 512 && problem->mpfr_forward && problem->mpfr_slope)
        while (stage > 128) stage = (stage + 1) / 2;
    mpfr_ptr scratch[] = {value, derivative, residual, next, bound, temporary};
    for (;;) {
        mpfr_prec_round(x, stage, MPFR_RNDN);
        for (size_t j = 0; j < sizeof scratch / sizeof *scratch; ++j) mpfr_set_prec(scratch[j], stage);
        /* Coarse rounded signs must not narrow the next stage's certified branch bracket. */
        mpfr_set(lo, initial_lo, MPFR_RNDN);
        mpfr_set(hi, initial_hi, MPFR_RNDN);
        if (mpfr_lessequal_p(x, lo) || mpfr_greaterequal_p(x, hi)) {
            mpfr_add(x, lo, hi, MPFR_RNDN);
            mpfr_div_ui(x, x, 2, MPFR_RNDN);
        }
        size_t stage_accuracy = stage == work ? accuracy : (size_t)stage / 2 - 16;
        bool refined = false;
        for (size_t i = 0; i < stage_accuracy * 2 + 256; ++i) {
            if (!inverse_checkpoint()) goto done;
            bool evaluated = paired ? inverse_value_slope_real(value, derivative, problem, x, parameter) :
                                      inverse_forward_real(value, problem, x, parameter, false);
            if (!evaluated || !mpfr_number_p(value)) break;
            mpfr_sub(residual, value, target, MPFR_RNDN);
            if (mpfr_zero_p(residual)) { refined = true; break; }
            if (stage != work) {
                /* A rounded coarse value cannot resolve a smaller residual, especially near a stationary point. */
                mpfr_abs(bound, value, MPFR_RNDN);
                if (mpfr_cmp_ui(bound, 1) < 0) mpfr_set_ui(bound, 1, MPFR_RNDN);
                mpfr_mul_2si(bound, bound, -stage + 4, MPFR_RNDN);
                mpfr_abs(temporary, residual, MPFR_RNDN);
                if (mpfr_lessequal_p(temporary, bound)) { refined = true; break; }
            }
            if ((!paired && !inverse_forward_real(derivative, problem, x, parameter, true)) ||
                !mpfr_number_p(derivative) || mpfr_zero_p(derivative)) break;
            mpfr_div(next, residual, derivative, MPFR_RNDN);
            mpfr_abs(bound, x, MPFR_RNDN);
            mpfr_mul_2si(bound, bound, -(long)stage_accuracy - 8, MPFR_RNDN);
            mpfr_abs(temporary, next, MPFR_RNDN);
            if (mpfr_lessequal_p(temporary, bound)) {
                mpfr_abs(bound, target, MPFR_RNDN);
                if (mpfr_cmp_ui(bound, 1) < 0) mpfr_set_ui(bound, 1, MPFR_RNDN);
                mpfr_mul_2si(bound, bound, -(long)stage_accuracy - 8, MPFR_RNDN);
                mpfr_abs(temporary, residual, MPFR_RNDN);
                if (mpfr_lessequal_p(temporary, bound)) { refined = true; break; }
            }
            if ((mpfr_sgn(residual) > 0) == increasing) mpfr_set(hi, x, MPFR_RNDN);
            else mpfr_set(lo, x, MPFR_RNDN);
            mpfr_sub(next, x, next, MPFR_RNDN);
            if (!mpfr_number_p(next) || mpfr_lessequal_p(next, lo) || mpfr_greaterequal_p(next, hi)) {
                mpfr_add(next, lo, hi, MPFR_RNDN);
                mpfr_div_ui(next, next, 2, MPFR_RNDN);
            }
            mpfr_set(x, next, MPFR_RNDN);
        }
        if (stage == work) {
            if (refined) { mpfr_set(out, x, MPFR_RNDN); ok = true; }
            goto done;
        }
        /* Near a stationary endpoint the coarse slope can round to zero; increase precision before rejecting it. */
        stage = stage > work / 2 ? work : stage * 2;
    }
done:
    mpfr_clears(lo, hi, initial_lo, initial_hi, x, value, derivative, residual, next, bound, temporary, (mpfr_ptr)0);
    return ok;
}

static bool inverse_elementary(mpfr_ptr out, const number_root_problem_t *problem, mpfr_srcptr y,
                               number_t parameter, size_t accuracy)
{
    return problem->real_inverse ? problem->real_inverse(out, y, parameter, accuracy) :
                                   inverse_real(out, problem, y, parameter, accuracy);
}

static bool inverse_complex_copy(mpc_ptr out, number_t value)
{
    if (num_is_real(value)) {
        mpfr_set_zero(mpc_imagref(out), 1);
        return inverse_real_copy(mpc_realref(out), value);
    }
    const complex_t *parts = number_complex_value(&value);
    return parts && number_complex_get_mpc(out, parts, (size_t)mpc_get_prec(out)) == 0;
}

static bool inverse_complex_finite(mpc_srcptr x)
{
    return mpfr_number_p(mpc_realref(x)) && mpfr_number_p(mpc_imagref(x));
}

static bool inverse_complex_forward(mpc_ptr out, const number_root_problem_t *problem, mpc_srcptr x,
                                     number_t parameter, bool slope)
{
    NUM_SCOPE(scope);
    number_t argument = number_take(number_wrap_complex_mpc(x, (size_t)mpc_get_prec(x)));
    number_t value = slope ? inverse_slope(problem, argument, parameter) : inverse_forward(problem, argument, parameter);
    return inverse_complex_copy(out, value) && inverse_complex_finite(out);
}

static bool inverse_value_slope_complex(mpc_ptr out, mpc_ptr slope, const number_root_problem_t *problem,
                                         mpc_srcptr x, number_t parameter)
{
    NUM_SCOPE(scope);
    number_t argument = number_take(number_wrap_complex_mpc(x, (size_t)mpc_get_prec(x))), derivative = NUM_NAN;
    if (!problem->value_slope && !problem->binary_value_slope) {
        number_t value = inverse_forward(problem, argument, parameter);
        if (!inverse_complex_copy(out, value) || !inverse_complex_finite(out)) return false;
        derivative = inverse_slope(problem, argument, parameter);
        return inverse_complex_copy(slope, derivative) && inverse_complex_finite(slope);
    }
    number_t value = inverse_value_slope(problem, argument, parameter, &derivative);
    return inverse_complex_copy(out, value) && inverse_complex_finite(out) &&
           inverse_complex_copy(slope, derivative) && inverse_complex_finite(slope);
}

static bool inverse_complex(mpc_ptr out, const number_root_problem_t *problem, mpc_srcptr y, number_t parameter, size_t accuracy)
{
    if (problem->complex_inverse) return problem->complex_inverse(out, y, accuracy);
    mpfr_prec_t work = mpc_get_prec(out);
    mpc_t x, guess, forward, slope, accepted_slope, correction, residual, delta, stage_y, anchor, trial;
    mpc_init2(x, work); mpc_init2(guess, work); mpc_init2(forward, work); mpc_init2(slope, work);
    mpc_init2(accepted_slope, work);
    mpc_init2(correction, work); mpc_init2(residual, work); mpc_init2(delta, work); mpc_init2(stage_y, work);
    mpc_init2(anchor, work); mpc_init2(trial, work);
    mpfr_t t, next_t, step, distance, limit, scale;
    mpfr_inits2(work, t, next_t, step, distance, limit, scale, (mpfr_ptr)0);
    bool ok = false;
    if (problem->parameter_valid && !problem->parameter_valid(parameter)) goto done;
    mpfr_set_zero(mpc_imagref(x), 1);
    mpfr_set_zero(mpc_imagref(anchor), 1);
    mpfr_set(mpc_realref(anchor), mpc_realref(y), MPFR_RNDN);
    bool seeded = inverse_elementary(mpc_realref(x), problem, mpc_realref(anchor), parameter, accuracy + 32);
    if (seeded) {
        seeded = inverse_complex_forward(slope, problem, x, parameter, true);
        if (seeded) { mpc_abs(distance, slope, MPFR_RNDN); seeded = !mpfr_zero_p(distance); }
    }
    if (!seeded) {
        mpfr_set_d(mpc_realref(x), problem->anchor, MPFR_RNDN);
        if (!inverse_value_slope_complex(anchor, slope, problem, x, parameter)) goto done;
    }
    mpc_set(accepted_slope, slope, MPC_RNDNN);
    mpc_sub(delta, y, anchor, MPC_RNDNN);
    mpfr_set_zero(t, 1);
    mpfr_set_d(step, 0.125, MPFR_RNDN);
    for (unsigned segment = 0; segment < 1024; ++segment) {
        if (!inverse_checkpoint()) goto done;
        mpfr_add(next_t, t, step, MPFR_RNDN);
        if (mpfr_cmp_ui(next_t, 1) > 0) mpfr_set_ui(next_t, 1, MPFR_RNDN);
        if (mpfr_cmp_ui(next_t, 1) == 0) mpc_set(stage_y, y, MPC_RNDNN);
        else { mpc_mul_fr(stage_y, delta, next_t, MPC_RNDNN); mpc_add(stage_y, stage_y, anchor, MPC_RNDNN); }
        mpc_abs(distance, accepted_slope, MPFR_RNDN);
        if (mpfr_zero_p(distance)) goto done;
        mpfr_sub(scale, next_t, t, MPFR_RNDN);
        mpc_mul_fr(correction, delta, scale, MPC_RNDNN);
        mpc_div(correction, correction, accepted_slope, MPC_RNDNN);
        mpc_add(guess, x, correction, MPC_RNDNN);
        mpc_abs(limit, correction, MPFR_RNDN);
        mpfr_mul_ui(limit, limit, 8, MPFR_RNDN);
        mpfr_add_ui(limit, limit, 1, MPFR_RNDN);
        bool converged = false;
        for (unsigned iteration = 0; iteration < 32; ++iteration) {
            if (!inverse_checkpoint() ||
                !inverse_value_slope_complex(forward, slope, problem, guess, parameter)) break;
            mpc_abs(distance, slope, MPFR_RNDN);
            if (mpfr_zero_p(distance)) break;
            mpc_sub(residual, forward, stage_y, MPC_RNDNN);
            mpc_div(correction, residual, slope, MPC_RNDNN);
            mpc_abs(distance, correction, MPFR_RNDN);
            mpc_abs(scale, guess, MPFR_RNDN);
            if (mpfr_cmp_ui(scale, 1) < 0) mpfr_set_ui(scale, 1, MPFR_RNDN);
            mpfr_mul_2si(scale, scale, -(long)accuracy - 24, MPFR_RNDN);
            if (mpfr_lessequal_p(distance, scale)) {
                mpc_abs(distance, residual, MPFR_RNDN);
                mpc_abs(scale, stage_y, MPFR_RNDN);
                if (mpfr_cmp_ui(scale, 1) < 0) mpfr_set_ui(scale, 1, MPFR_RNDN);
                mpfr_mul_2si(scale, scale, -(long)accuracy - 24, MPFR_RNDN);
                if (mpfr_lessequal_p(distance, scale)) { converged = true; break; }
            }
            mpc_sub(guess, guess, correction, MPC_RNDNN);
            mpc_sub(trial, guess, x, MPC_RNDNN);
            mpc_abs(distance, trial, MPFR_RNDN);
            if (!inverse_complex_finite(guess) || mpfr_greater_p(distance, limit)) break;
        }
        if (!converged) {
            mpfr_div_ui(step, step, 2, MPFR_RNDN);
            if (mpfr_cmp_ui_2exp(step, 1, -32) < 0) goto done;
            continue;
        }
        mpc_set(x, guess, MPC_RNDNN);
        /* Retain the checked endpoint slope; failed trial steps must not replace it. */
        mpc_set(accepted_slope, slope, MPC_RNDNN);
        mpfr_set(t, next_t, MPFR_RNDN);
        if (mpfr_cmp_ui(t, 1) == 0) { mpc_set(out, x, MPC_RNDNN); ok = true; break; }
        mpfr_mul_ui(step, step, 2, MPFR_RNDN);
        if (mpfr_cmp_d(step, 0.25) > 0) mpfr_set_d(step, 0.25, MPFR_RNDN);
    }
done:
    mpfr_clears(t, next_t, step, distance, limit, scale, (mpfr_ptr)0);
    mpc_clear(x); mpc_clear(guess); mpc_clear(forward); mpc_clear(slope); mpc_clear(accepted_slope);
    mpc_clear(correction);
    mpc_clear(residual); mpc_clear(delta); mpc_clear(stage_y); mpc_clear(anchor); mpc_clear(trial);
    return ok;
}

static number_t number_math_result_like(number_t value, number_t source)
{
    number_kind_t kind = number_kind_value(&source);
    if (kind == NUMBER_DOUBLE) return num_create_from_double(num_to_double(value));
    if (kind == NUMBER_QFLOAT) return num_create_from_qfloat(num_to_qfloat(value));
    if (kind == NUMBER_QCOMPLEX || kind == NUMBER_CDOUBLE) {
        NUM_SCOPE(scope);
        number_t real = num_real_part(value), imaginary = num_imag_part(value);
        number_t result = kind == NUMBER_QCOMPLEX ?
                          num_create_from_qcomplex(qc_make(num_to_qfloat(real), num_to_qfloat(imaginary))) :
                          num_create_from_cdouble(num_to_double(real) + I * num_to_double(imaginary));
        return number_scope_result(&scope, result);
    }
    return num_clone(value);
}

/* Refine a selected scalar inverse without changing caller precision or representation. */
static int number_root_mpfr(mpfr_ptr value, number_t parameter, const number_root_problem_t *problem)
{
    NUM_SCOPE(scope);
    size_t target = (size_t)mpfr_get_prec(value), work = 2 * target + 160;
    bool ok = target <= 32768 && mpfr_number_p(value) && num_is_finite(parameter) && inverse_checkpoint() &&
              (!problem->parameter_valid || problem->parameter_valid(parameter));
    if (ok && problem->stationary_zero) {
        number_t input = inverse_real_number(value);
        number_t zero = number_const_return_like(&input, NUMBER_CONST_ZERO);
        number_t peak = inverse_forward(problem, zero, parameter);
        if (num_cmp(input, peak) == 0) {
            mpfr_set_zero(value, 1);
            return 0;
        }
    }
    if (!ok) { mpfr_set_nan(value); return -1; }
    mpfr_t input, result;
    mpfr_inits2((mpfr_prec_t)work, input, result, (mpfr_ptr)0);
    mpfr_set(input, value, MPFR_RNDN);
    ok = ok && inverse_elementary(result, problem, input, parameter, target);
    if (ok) mpfr_set(value, result, MPFR_RNDN);
    else mpfr_set_nan(value);
    mpfr_clears(input, result, (mpfr_ptr)0);
    return ok ? 0 : -1;
}

static int number_root_mpc(mpc_ptr out, mpc_srcptr value, number_t parameter, mpc_rnd_t rnd,
                           const number_root_problem_t *problem)
{
    size_t target = (size_t)mpc_get_prec(out), work = 2 * target + 160;
    bool ok = target <= 32768 && inverse_complex_finite(value) && num_is_finite(parameter) && inverse_checkpoint() &&
              (!problem->parameter_valid || problem->parameter_valid(parameter));
    if (!ok) { mpfr_set_nan(mpc_realref(out)); mpfr_set_nan(mpc_imagref(out)); return -1; }
    mpc_t input, result;
    mpc_init2(input, (mpfr_prec_t)work);
    mpc_init2(result, (mpfr_prec_t)work);
    mpc_set(input, value, MPC_RNDNN);
    if (ok && mpfr_zero_p(mpc_imagref(input))) {
        mpfr_set_zero(mpc_imagref(result), 1);
        ok = inverse_elementary(mpc_realref(result), problem, mpc_realref(input), parameter, target);
    } else if (ok) ok = inverse_complex(result, problem, input, parameter, target);
    if (ok) mpc_set(out, result, rnd);
    else { mpfr_set_nan(mpc_realref(out)); mpfr_set_nan(mpc_imagref(out)); }
    mpc_clear(input); mpc_clear(result);
    return ok ? 0 : -1;
}

static double number_root_double(double y, number_t parameter, const number_root_problem_t *problem)
{
    mpfr_t value;
    mpfr_init2(value, 53);
    mpfr_set_d(value, y, MPFR_RNDN);
    int status = number_root_mpfr(value, parameter, problem);
    double result = status ? NAN : mpfr_get_d(value, MPFR_RNDN);
    mpfr_clear(value);
    return result;
}

enum {
    NUMBER_LAMBERT_W_HALLEY_STEPS = 12,
    NUMBER_BERNOULLI_MIN_TERMS = 260,
    NUMBER_POLYGAMMA_GUARD_BITS = 128,
    NUMBER_POLYGAMMA_TERM_GUARD_BITS = 16,
    NUMBER_EI_GUARD_BITS = 32,
    NUMBER_EI_SERIES_MAX_TERMS = 100000,
    NUMBER_POLYLOG_SERIES_MAX_TERMS = 100000,
    NUMBER_BESSEL_GUARD_BITS = 64,
    NUMBER_BESSEL_MAX_EXTRA_BITS = 65536,
    NUMBER_BESSEL_MAX_SERIES_TERMS = 200000,
    NUMBER_LOMMEL_GUARD_BITS = 64,
    NUMBER_LOMMEL_MAX_EXTRA_BITS = 65536,
    NUMBER_LOMMEL_MAX_SERIES_TERMS = 200000
};

static void __attribute__((destructor)) number_shutdown(void)
{
    number_constants_shutdown();
    mpfr_free_cache();
}

typedef qfloat_t (*number_qfloat_unary_fn)(qfloat_t);
typedef qcomplex_t (*number_qcomplex_unary_fn)(qcomplex_t);
typedef double _Complex (*number_cdouble_unary_fn)(double _Complex);
typedef int (*number_mpfr_unary_mut_fn)(mpfr_t);
typedef int (*number_mpc_complex_unary_mut_fn)(mpc_ptr, mpc_srcptr, mpc_rnd_t);
typedef double (*number_double_unary_fn)(double);
typedef qfloat_t (*number_qfloat_binary_fn)(qfloat_t, qfloat_t);
typedef qcomplex_t (*number_qcomplex_binary_fn)(qcomplex_t, qcomplex_t);
typedef double _Complex (*number_cdouble_binary_fn)(double _Complex, double _Complex);
typedef int (*number_mpfr_binary_mut_fn)(mpfr_t, const mpfr_t);
typedef int (*number_mpc_complex_binary_mut_fn)(mpc_ptr, mpc_srcptr, mpc_srcptr, mpc_rnd_t);
typedef double (*number_double_binary_fn)(double, double);
typedef qfloat_t (*number_qfloat_ternary_fn)(qfloat_t, qfloat_t, qfloat_t);
typedef qcomplex_t (*number_qcomplex_ternary_fn)(qcomplex_t, qcomplex_t, qcomplex_t);
typedef int (*number_mpfr_ternary_mut_fn)(mpfr_t, const mpfr_t, const mpfr_t);
typedef int (*number_mpc_complex_ternary_mut_fn)(mpc_ptr, mpc_srcptr, mpc_srcptr, mpc_srcptr, mpc_rnd_t);
typedef double (*number_double_ternary_fn)(double, double, double);

typedef struct {
    num_display_t result_display;
    number_qfloat_unary_fn qreal;
    number_qcomplex_unary_fn qcomplex;
    number_mpfr_unary_mut_fn mpfr;
    number_mpc_complex_unary_mut_fn mpc_complex;
} number_unary_math_ops_t;

typedef struct {
    num_display_t result_display;
    number_qfloat_binary_fn qreal;
    number_qcomplex_binary_fn qcomplex;
    number_mpfr_binary_mut_fn mpfr;
    number_mpc_complex_binary_mut_fn mpc_complex;
} number_binary_math_ops_t;

typedef struct {
    num_display_t result_display;
    number_qfloat_ternary_fn qreal;
    number_qcomplex_ternary_fn qcomplex;
    number_mpfr_ternary_mut_fn mpfr;
    number_mpc_complex_ternary_mut_fn mpc_complex;
} number_ternary_math_ops_t;

static mpfr_prec_t number_bessel_work_precision(mpfr_srcptr out, mpfr_srcptr order, mpfr_srcptr argument)
{
    mpfr_prec_t precision = mpfr_get_prec(out);
    double magnitude;
    long extra = NUMBER_BESSEL_GUARD_BITS;

    if (mpfr_get_prec(order) > precision)
        precision = mpfr_get_prec(order);
    if (mpfr_get_prec(argument) > precision)
        precision = mpfr_get_prec(argument);

    magnitude = fabs(mpfr_get_d(argument, MPFR_RNDN));
    if (isfinite(magnitude) && magnitude > 1.0) {
        double cancellation_bits = ceil(1.5 * magnitude);

        if (cancellation_bits > NUMBER_BESSEL_MAX_EXTRA_BITS)
            cancellation_bits = NUMBER_BESSEL_MAX_EXTRA_BITS;
        extra += (long)cancellation_bits;
    }
    return precision + (mpfr_prec_t)extra;
}

static int number_bessel_integer_order(mpfr_srcptr order, long *value)
{
    if (!mpfr_integer_p(order) || !mpfr_fits_slong_p(order, MPFR_RNDN))
        return 0;
    *value = mpfr_get_si(order, MPFR_RNDN);
    return 1;
}

static int number_special_series_converged(mpfr_srcptr term, mpfr_srcptr sum, mpfr_prec_t target_precision)
{
    if (!mpfr_number_p(term) || !mpfr_number_p(sum))
        return 0;
    if (mpfr_zero_p(term))
        return 1;
    if (mpfr_zero_p(sum))
        return 0;
    mpfr_exp_t term_exponent = mpfr_get_exp(term), sum_exponent = mpfr_get_exp(sum);
    if (term_exponent >= sum_exponent)
        return 0;
    /* Unsigned subtraction preserves the positive gap even across the signed exponent range. */
    uintmax_t gap = (uintmax_t)sum_exponent - (uintmax_t)term_exponent;
    return gap > (uintmax_t)target_precision + 16u;
}

static int number_mpfr_bessel_J(mpfr_ptr out, mpfr_srcptr order, mpfr_srcptr argument, mpfr_rnd_t rounding)
{
    mpfr_prec_t target_precision;
    mpfr_prec_t work_precision;
    mpfr_t nu, x, half_x, q, gamma, term, sum, denominator, k_value;
    size_t maximum_terms = 10000u;
    long integer_order;
    int status = -1;

    if (!out || !order || !argument)
        return -1;
    if (mpfr_nan_p(order) || mpfr_nan_p(argument)) {
        mpfr_set_nan(out);
        return 0;
    }
    if (number_bessel_integer_order(order, &integer_order)) {
        mpfr_jn(out, integer_order, argument, rounding);
        return 0;
    }
    if (mpfr_sgn(argument) < 0 || mpfr_inf_p(argument)) {
        mpfr_set_nan(out);
        return 0;
    }
    if (mpfr_zero_p(argument)) {
        if (mpfr_sgn(order) > 0) {
            mpfr_set_zero(out, 1);
        } else {
            mpfr_t order_plus_one;

            mpfr_init2(order_plus_one, mpfr_get_prec(order) + 16);
            mpfr_add_ui(order_plus_one, order, 1u, MPFR_RNDN);
            mpfr_gamma(order_plus_one, order_plus_one, MPFR_RNDN);
            mpfr_set_inf(out, mpfr_sgn(order_plus_one) < 0 ? -1 : 1);
            mpfr_clear(order_plus_one);
        }
        return 0;
    }

    target_precision = mpfr_get_prec(out);
    work_precision = number_bessel_work_precision(out, order, argument);
    mpfr_inits2(work_precision, nu, x, half_x, q, gamma, term, sum, denominator, k_value, (mpfr_ptr)0);
    mpfr_set(nu, order, MPFR_RNDN);
    mpfr_set(x, argument, MPFR_RNDN);
    mpfr_div_2ui(half_x, x, 1u, MPFR_RNDN);
    mpfr_mul(q, half_x, half_x, MPFR_RNDN);

    mpfr_add_ui(gamma, nu, 1u, MPFR_RNDN);
    mpfr_gamma(gamma, gamma, MPFR_RNDN);
    if (mpfr_nan_p(gamma) || mpfr_zero_p(gamma) || mpfr_inf_p(gamma))
        goto done;
    mpfr_pow(term, half_x, nu, MPFR_RNDN);
    mpfr_div(term, term, gamma, MPFR_RNDN);
    mpfr_set(sum, term, MPFR_RNDN);

    {
        double magnitude = fabs(mpfr_get_d(x, MPFR_RNDN));

        if (isfinite(magnitude) && magnitude > 1.0) {
            double requested = 2.0 * magnitude + (double)target_precision + 64.0;

            if (requested > (double)maximum_terms)
                maximum_terms =
                    requested > NUMBER_BESSEL_MAX_SERIES_TERMS ? NUMBER_BESSEL_MAX_SERIES_TERMS : (size_t)requested;
        }
    }

    for (size_t k = 1u; k <= maximum_terms; ++k) {
        mpfr_set_ui(k_value, k, MPFR_RNDN);
        mpfr_add(denominator, nu, k_value, MPFR_RNDN);
        mpfr_mul(denominator, denominator, k_value, MPFR_RNDN);
        if (mpfr_zero_p(denominator))
            goto done;
        mpfr_mul(term, term, q, MPFR_RNDN);
        mpfr_div(term, term, denominator, MPFR_RNDN);
        mpfr_neg(term, term, MPFR_RNDN);
        mpfr_add(sum, sum, term, MPFR_RNDN);
        if (number_special_series_converged(term, sum, target_precision)) {
            mpfr_set(out, sum, rounding);
            status = 0;
            goto done;
        }
    }

done:
    if (status != 0)
        mpfr_set_nan(out);
    mpfr_clears(nu, x, half_x, q, gamma, term, sum, denominator, k_value, (mpfr_ptr)0);
    return status;
}

static mpfr_prec_t number_lommel_work_precision(mpfr_srcptr out, mpfr_srcptr mu, mpfr_srcptr nu, mpfr_srcptr argument)
{
    mpfr_prec_t precision = mpfr_get_prec(out);
    double magnitude;
    long extra = NUMBER_LOMMEL_GUARD_BITS;

    if (mpfr_get_prec(mu) > precision)
        precision = mpfr_get_prec(mu);
    if (mpfr_get_prec(nu) > precision)
        precision = mpfr_get_prec(nu);
    if (mpfr_get_prec(argument) > precision)
        precision = mpfr_get_prec(argument);

    magnitude = fabs(mpfr_get_d(argument, MPFR_RNDN));
    if (isfinite(magnitude) && magnitude > 1.0) {
        double cancellation_bits = ceil(1.5 * magnitude);

        if (cancellation_bits > NUMBER_LOMMEL_MAX_EXTRA_BITS)
            cancellation_bits = NUMBER_LOMMEL_MAX_EXTRA_BITS;
        extra += (long)cancellation_bits;
    }
    return precision + (mpfr_prec_t)extra;
}

static int number_lommel_negative_argument_allowed(mpfr_srcptr mu)
{
    return mpfr_integer_p(mu);
}

static int number_lommel_parameters_singular(mpfr_srcptr mu, mpfr_srcptr nu)
{
    mpfr_prec_t precision = mpfr_get_prec(mu) > mpfr_get_prec(nu) ? mpfr_get_prec(mu) : mpfr_get_prec(nu);
    mpfr_t combination;
    mpz_t integer;
    int singular = 0;

    mpfr_init2(combination, precision + 1);
    mpz_init(integer);

    mpfr_add(combination, mu, nu, MPFR_RNDN);
    if (mpfr_sgn(combination) < 0 && mpfr_integer_p(combination)) {
        mpfr_get_z(integer, combination, MPFR_RNDN);
        singular = mpz_odd_p(integer);
    }
    if (!singular) {
        mpfr_sub(combination, mu, nu, MPFR_RNDN);
        if (mpfr_sgn(combination) < 0 && mpfr_integer_p(combination)) {
            mpfr_get_z(integer, combination, MPFR_RNDN);
            singular = mpz_odd_p(integer);
        }
    }

    mpz_clear(integer);
    mpfr_clear(combination);
    return singular;
}

static int number_mpfr_lommel_S_series(mpfr_ptr out, mpfr_srcptr mu, mpfr_srcptr nu, mpfr_srcptr argument,
                                       mpfr_rnd_t rounding, int derivative)
{
    mpfr_prec_t target_precision;
    mpfr_prec_t work_precision;
    mpfr_t mu_value, nu_value, z, z_squared, exponent;
    mpfr_t denominator, term, contribution, sum, factor;
    size_t maximum_terms = 10000u;
    int status = -1;

    if (!out || !mu || !nu || !argument)
        return -1;
    if (mpfr_nan_p(mu) || mpfr_nan_p(nu) || mpfr_nan_p(argument) || mpfr_inf_p(mu) || mpfr_inf_p(nu) ||
        mpfr_inf_p(argument) || number_lommel_parameters_singular(mu, nu) ||
        (mpfr_sgn(argument) < 0 && !number_lommel_negative_argument_allowed(mu))) {
        mpfr_set_nan(out);
        return 0;
    }

    target_precision = mpfr_get_prec(out);
    work_precision = number_lommel_work_precision(out, mu, nu, argument);
    mpfr_inits2(work_precision, mu_value, nu_value, z, z_squared, exponent, denominator, term, contribution, sum,
                factor, (mpfr_ptr)0);
    mpfr_set(mu_value, mu, MPFR_RNDN);
    mpfr_set(nu_value, nu, MPFR_RNDN);
    mpfr_set(z, argument, MPFR_RNDN);
    mpfr_mul(z_squared, z, z, MPFR_RNDN);

    mpfr_add_ui(exponent, mu_value, 1u, MPFR_RNDN);
    mpfr_mul(denominator, exponent, exponent, MPFR_RNDN);
    mpfr_mul(factor, nu_value, nu_value, MPFR_RNDN);
    mpfr_sub(denominator, denominator, factor, MPFR_RNDN);
    if (mpfr_zero_p(denominator))
        goto done;

    if (mpfr_zero_p(z)) {
        if (derivative) {
            int mu_sign = mpfr_sgn(mu_value);

            if (mu_sign > 0 || mpfr_cmp_si(mu_value, -1) == 0) {
                mpfr_set_zero(out, 1);
                status = 0;
            } else if (mu_sign == 0) {
                mpfr_div(out, exponent, denominator, rounding);
                status = 0;
            }
        } else {
            int exponent_sign = mpfr_sgn(exponent);

            if (exponent_sign > 0) {
                mpfr_set_zero(out, 1);
                status = 0;
            } else if (exponent_sign == 0) {
                mpfr_ui_div(out, 1u, denominator, rounding);
                status = 0;
            }
        }
        goto done;
    }

    mpfr_pow(term, z, exponent, MPFR_RNDN);
    if (mpfr_nan_p(term) || mpfr_inf_p(term))
        goto done;
    mpfr_div(term, term, denominator, MPFR_RNDN);
    if (derivative) {
        mpfr_mul(contribution, term, exponent, MPFR_RNDN);
        mpfr_div(contribution, contribution, z, MPFR_RNDN);
    } else {
        mpfr_set(contribution, term, MPFR_RNDN);
    }
    mpfr_set(sum, contribution, MPFR_RNDN);

    {
        double magnitude = fabs(mpfr_get_d(z, MPFR_RNDN));

        if (isfinite(magnitude) && magnitude > 1.0) {
            double requested = 2.0 * magnitude + (double)target_precision + 64.0;

            if (requested > (double)maximum_terms)
                maximum_terms =
                    requested > NUMBER_LOMMEL_MAX_SERIES_TERMS ? NUMBER_LOMMEL_MAX_SERIES_TERMS : (size_t)requested;
        }
    }

    for (size_t k = 0u; k < maximum_terms; ++k) {
        mpfr_set_ui(exponent, 2u * k + 3u, MPFR_RNDN);
        mpfr_add(exponent, exponent, mu_value, MPFR_RNDN);
        mpfr_mul(denominator, exponent, exponent, MPFR_RNDN);
        mpfr_mul(factor, nu_value, nu_value, MPFR_RNDN);
        mpfr_sub(denominator, denominator, factor, MPFR_RNDN);
        if (mpfr_zero_p(denominator))
            goto done;

        mpfr_mul(term, term, z_squared, MPFR_RNDN);
        mpfr_div(term, term, denominator, MPFR_RNDN);
        mpfr_neg(term, term, MPFR_RNDN);
        if (derivative) {
            mpfr_mul(contribution, term, exponent, MPFR_RNDN);
            mpfr_div(contribution, contribution, z, MPFR_RNDN);
        } else {
            mpfr_set(contribution, term, MPFR_RNDN);
        }
        mpfr_add(sum, sum, contribution, MPFR_RNDN);
        if ((!derivative || !mpfr_zero_p(contribution)) &&
            number_special_series_converged(contribution, sum, target_precision)) {
            mpfr_set(out, sum, rounding);
            status = 0;
            goto done;
        }
    }

done:
    if (status != 0)
        mpfr_set_nan(out);
    mpfr_clears(mu_value, nu_value, z, z_squared, exponent, denominator, term, contribution, sum, factor, (mpfr_ptr)0);
    return status;
}

static int number_mpfr_lommel_S(mpfr_ptr out, mpfr_srcptr mu, mpfr_srcptr nu, mpfr_srcptr argument, mpfr_rnd_t rounding)
{
    return number_mpfr_lommel_S_series(out, mu, nu, argument, rounding, 0);
}

static int number_mpfr_lommel_S_derivative(mpfr_ptr out, mpfr_srcptr mu, mpfr_srcptr nu, mpfr_srcptr argument,
                                           mpfr_rnd_t rounding)
{
    return number_mpfr_lommel_S_series(out, mu, nu, argument, rounding, 1);
}

static int number_mpfr_apply_unary(mpfr_t value, int (*op)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t))
{
    if (!op)
        return -1;
    op(value, value, MPFR_RNDN);
    return 0;
}

static int number_mpfr_apply_binary(mpfr_t value, const mpfr_t other,
                                    int (*op)(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t))
{
    if (!op)
        return -1;
    op(value, value, other, MPFR_RNDN);
    return 0;
}

static int number_mpfr_log10_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_log10);
}

static int number_mpfr_sin_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_sin);
}

static int number_mpfr_cos_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_cos);
}

static int number_mpfr_tan_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_tan);
}

static int number_mpfr_atan_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_atan);
}

static int number_mpfr_asin_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_asin);
}

static int number_mpfr_acos_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_acos);
}

static int number_mpfr_sinh_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_sinh);
}

static int number_mpfr_cosh_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_cosh);
}

static int number_mpfr_tanh_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_tanh);
}

static int number_mpfr_asinh_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_asinh);
}

static int number_mpfr_acosh_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_acosh);
}

static int number_mpfr_atanh_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_atanh);
}

static int number_mpfr_gamma_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_gamma);
}

static int number_mpfr_lgamma_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_lngamma);
}

static int number_mpfr_digamma_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_digamma);
}

static int number_mpfr_erf_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_erf);
}

static int number_mpfr_erfc_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_erfc);
}

static int number_mpfr_Ei_mut(mpfr_t value)
{
    return number_mpfr_apply_unary(value, mpfr_eint);
}

/* Share the guarded complex block evaluator without reducing a real input's precision. */
static bool number_mpfr_polylog_blocks(mpfr_ptr out, unsigned order, mpfr_srcptr value)
{
    if (mpfr_get_prec(out) < 384 || !mpfr_number_p(value) || mpfr_cmpabs_ui(value, 1u) >= 0) return false;
    mpc_t input, result;
    mpc_init2(input, mpfr_get_prec(out)); mpc_init2(result, mpfr_get_prec(out));
    mpc_set_fr(input, value, MPC_RNDNN);
    bool ok = number_mpc_polylog_blocks(result, order, input);
    if (ok) mpfr_set(out, mpc_realref(result), MPFR_RNDN);
    mpc_clear(input); mpc_clear(result);
    return ok;
}

static int number_mpfr_dilog_mut(mpfr_t value)
{
    if (number_mpfr_polylog_blocks(value, 2u, value)) return 0;
    return number_mpfr_apply_unary(value, mpfr_li2);
}

static int number_mpfr_atan2_mut(mpfr_t value, const mpfr_t other)
{
    return number_mpfr_apply_binary(value, other, mpfr_atan2);
}

static int number_mpfr_pow_mut(mpfr_t value, const mpfr_t other)
{
    return number_mpfr_apply_binary(value, other, mpfr_pow);
}

static int number_mpfr_hypot_mut(mpfr_t value, const mpfr_t other)
{
    return number_mpfr_apply_binary(value, other, mpfr_hypot);
}

static int number_mpfr_beta_mut(mpfr_t value, const mpfr_t other)
{
    return number_mpfr_apply_binary(value, other, mpfr_beta);
}

static int number_mpfr_bessel_J_mut(mpfr_t order, const mpfr_t argument)
{
    return number_mpfr_bessel_J(order, order, argument, MPFR_RNDN);
}

static double number_double_bessel_J(double order, double argument)
{
    return qf_to_double(qf_bessel_J(qf_from_double(order), qf_from_double(argument)));
}

static int number_mpfr_lommel_S_mut(mpfr_t mu, const mpfr_t nu, const mpfr_t argument)
{
    return number_mpfr_lommel_S(mu, mu, nu, argument, MPFR_RNDN);
}

static int number_mpfr_lommel_S_derivative_mut(mpfr_t mu, const mpfr_t nu, const mpfr_t argument)
{
    return number_mpfr_lommel_S_derivative(mu, mu, nu, argument, MPFR_RNDN);
}

static double number_double_lommel_S(double mu, double nu, double argument)
{
    return qf_to_double(qf_lommel_S(qf_from_double(mu), qf_from_double(nu), qf_from_double(argument)));
}

static double number_double_lommel_S_derivative(double mu, double nu, double argument)
{
    return qf_to_double(
        qf_lommel_S_derivative_internal(qf_from_double(mu), qf_from_double(nu), qf_from_double(argument)));
}

static int number_mpfr_recip_after_unary(mpfr_t value, int (*op)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t))
{
    if (!op)
        return -1;
    op(value, value, MPFR_RNDN);
    mpfr_ui_div(value, 1u, value, MPFR_RNDN);
    return 0;
}

static int number_mpfr_unary_after_recip(mpfr_t value, int (*op)(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t))
{
    if (!op)
        return -1;
    if (mpfr_zero_p(value)) {
        mpfr_set_nan(value);
        return 0;
    }
    mpfr_ui_div(value, 1u, value, MPFR_RNDN);
    op(value, value, MPFR_RNDN);
    return 0;
}

static int number_mpfr_sec_mut(mpfr_t value)
{
    return number_mpfr_recip_after_unary(value, mpfr_cos);
}

static int number_mpfr_cosec_mut(mpfr_t value)
{
    return number_mpfr_recip_after_unary(value, mpfr_sin);
}

static int number_mpfr_cot_mut(mpfr_t value)
{
    mpfr_t cos_value;

    mpfr_init2(cos_value, mpfr_get_prec(value));
    mpfr_cos(cos_value, value, MPFR_RNDN);
    mpfr_sin(value, value, MPFR_RNDN);
    mpfr_div(value, cos_value, value, MPFR_RNDN);
    mpfr_clear(cos_value);
    return 0;
}

static int number_mpfr_sech_mut(mpfr_t value)
{
    return number_mpfr_recip_after_unary(value, mpfr_cosh);
}

static int number_mpfr_cosech_mut(mpfr_t value)
{
    return number_mpfr_recip_after_unary(value, mpfr_sinh);
}

static int number_mpfr_coth_mut(mpfr_t value)
{
    mpfr_t cosh_value;

    mpfr_init2(cosh_value, mpfr_get_prec(value));
    mpfr_cosh(cosh_value, value, MPFR_RNDN);
    mpfr_sinh(value, value, MPFR_RNDN);
    mpfr_div(value, cosh_value, value, MPFR_RNDN);
    mpfr_clear(cosh_value);
    return 0;
}

static int number_mpfr_asec_mut(mpfr_t value)
{
    return number_mpfr_unary_after_recip(value, mpfr_acos);
}

static int number_mpfr_acosec_mut(mpfr_t value)
{
    return number_mpfr_unary_after_recip(value, mpfr_asin);
}

static int number_mpfr_acot_mut(mpfr_t value)
{
    mpfr_t one;

    mpfr_init2(one, mpfr_get_prec(value));
    mpfr_set_ui(one, 1u, MPFR_RNDN);
    mpfr_atan2(value, one, value, MPFR_RNDN);
    mpfr_clear(one);
    return 0;
}

static int number_mpfr_asech_mut(mpfr_t value)
{
    return number_mpfr_unary_after_recip(value, mpfr_acosh);
}

static int number_mpfr_acosech_mut(mpfr_t value)
{
    return number_mpfr_unary_after_recip(value, mpfr_asinh);
}

static int number_mpfr_acoth_mut(mpfr_t value)
{
    return number_mpfr_unary_after_recip(value, mpfr_atanh);
}

static int number_mpfr_sqr_mut(mpfr_t value)
{
    mpfr_mul(value, value, value, MPFR_RNDN);
    return 0;
}

static int number_mpfr_floor_mut(mpfr_t value)
{
    mpfr_floor(value, value);
    return 0;
}

static int number_mpfr_logbeta_mut(mpfr_t value, const mpfr_t other)
{
    mpfr_beta(value, value, other, MPFR_RNDN);
    mpfr_log(value, value, MPFR_RNDN);
    return 0;
}

static int number_mpfr_binomial_mut(mpfr_t value, const mpfr_t other)
{
    mpfr_t a, b, t;
    int sign_a, sign_b, sign_t;
    mpfr_prec_t prec = mpfr_get_prec(value);

    if (mpfr_get_prec(other) > prec)
        prec = mpfr_get_prec(other);
    mpfr_inits2(prec, a, b, t, (mpfr_ptr)0);
    mpfr_set(a, value, MPFR_RNDN);
    mpfr_set(b, other, MPFR_RNDN);
    mpfr_add_ui(a, a, 1u, MPFR_RNDN);
    mpfr_lgamma(value, &sign_a, a, MPFR_RNDN);
    mpfr_add_ui(b, b, 1u, MPFR_RNDN);
    mpfr_lgamma(t, &sign_b, b, MPFR_RNDN);
    mpfr_sub(value, value, t, MPFR_RNDN);
    mpfr_sub(t, a, b, MPFR_RNDN);
    mpfr_add_ui(t, t, 1u, MPFR_RNDN);
    mpfr_lgamma(t, &sign_t, t, MPFR_RNDN);
    mpfr_sub(value, value, t, MPFR_RNDN);
    mpfr_exp(value, value, MPFR_RNDN);
    if (sign_a * sign_b * sign_t < 0)
        mpfr_neg(value, value, MPFR_RNDN);
    mpfr_clears(a, b, t, (mpfr_ptr)0);
    return 0;
}

static int number_mpfr_normal_pdf_mut(mpfr_t value)
{
    mpfr_t scale;

    mpfr_init2(scale, mpfr_get_prec(value));
    mpfr_const_pi(scale, MPFR_RNDN);
    mpfr_mul_ui(scale, scale, 2u, MPFR_RNDN);
    mpfr_sqrt(scale, scale, MPFR_RNDN);
    mpfr_ui_div(scale, 1u, scale, MPFR_RNDN);
    mpfr_mul(value, value, value, MPFR_RNDN);
    mpfr_div_2ui(value, value, 1u, MPFR_RNDN);
    mpfr_neg(value, value, MPFR_RNDN);
    mpfr_exp(value, value, MPFR_RNDN);
    mpfr_mul(value, value, scale, MPFR_RNDN);
    mpfr_clear(scale);
    return 0;
}

static int number_mpfr_normal_cdf_mut(mpfr_t value)
{
    mpfr_t sqrt2;

    mpfr_init2(sqrt2, mpfr_get_prec(value));
    mpfr_set_ui(sqrt2, 2u, MPFR_RNDN);
    mpfr_sqrt(sqrt2, sqrt2, MPFR_RNDN);
    mpfr_div(value, value, sqrt2, MPFR_RNDN);
    mpfr_neg(value, value, MPFR_RNDN);
    mpfr_erfc(value, value, MPFR_RNDN);
    mpfr_div_2ui(value, value, 1u, MPFR_RNDN);
    mpfr_clear(sqrt2);
    return 0;
}

static int number_mpfr_normal_logpdf_mut(mpfr_t value)
{
    mpfr_t log_scale;

    mpfr_init2(log_scale, mpfr_get_prec(value));
    mpfr_const_pi(log_scale, MPFR_RNDN);
    mpfr_mul_ui(log_scale, log_scale, 2u, MPFR_RNDN);
    mpfr_log(log_scale, log_scale, MPFR_RNDN);
    mpfr_div_2ui(log_scale, log_scale, 1u, MPFR_RNDN);
    mpfr_mul(value, value, value, MPFR_RNDN);
    mpfr_div_2ui(value, value, 1u, MPFR_RNDN);
    mpfr_neg(value, value, MPFR_RNDN);
    mpfr_sub(value, value, log_scale, MPFR_RNDN);
    mpfr_clear(log_scale);
    return 0;
}

static double number_double_logbeta(double a, double b)
{
    return lgamma(a) + lgamma(b) - lgamma(a + b);
}

static double number_double_beta(double a, double b)
{
    return exp(number_double_logbeta(a, b));
}

static double number_double_binomial(double n, double k)
{
    int sign_a, sign_b, sign_c;
    double a = lgamma_r(n + 1.0, &sign_a), b = lgamma_r(k + 1.0, &sign_b);
    double c = lgamma_r(n - k + 1.0, &sign_c);
    return (sign_a * sign_b * sign_c < 0 ? -1.0 : 1.0) * exp(a - b - c);
}

static double number_double_beta_pdf(double x, double a, double b)
{
    return exp((a - 1.0) * log(x) + (b - 1.0) * log1p(-x) - number_double_logbeta(a, b));
}

static double number_double_logbeta_pdf(double x, double a, double b)
{
    return (a - 1.0) * log(x) + (b - 1.0) * log1p(-x) - number_double_logbeta(a, b);
}

static double number_double_normal_pdf(double x)
{
    const double inv_sqrt_2pi = 0.39894228040143267794;

    return inv_sqrt_2pi * exp(-0.5 * x * x);
}

static double number_double_normal_cdf(double x)
{
    const double inv_sqrt2 = 0.70710678118654752440;

    return 0.5 * erfc(-x * inv_sqrt2);
}

static double number_double_normal_logpdf(double x)
{
    const double log_sqrt_2pi = 0.91893853320467274178;

    return -0.5 * x * x - log_sqrt_2pi;
}

static double _Complex number_cdouble_log10(double _Complex value)
{
    return clog(value) / log(10.0);
}

static double number_double_sec(double value)
{
    return 1.0 / cos(value);
}
static double number_double_cosec(double value)
{
    return 1.0 / sin(value);
}
static double number_double_cot(double value)
{
    return cos(value) / sin(value);
}
static double number_double_sech(double value)
{
    return 1.0 / cosh(value);
}
static double number_double_cosech(double value)
{
    return 1.0 / sinh(value);
}
static double number_double_coth(double value)
{
    return cosh(value) / sinh(value);
}
static double number_double_asec(double value)
{
    return value == 0.0 ? NAN : acos(1.0 / value);
}

static double number_double_acosec(double value)
{
    return value == 0.0 ? NAN : asin(1.0 / value);
}

static double number_double_acot(double value)
{
    return atan2(1.0, value);
}
static double number_double_asech(double value)
{
    return acosh(1.0 / value);
}
static double number_double_acosech(double value)
{
    return asinh(1.0 / value);
}
static double number_double_acoth(double value)
{
    return atanh(1.0 / value);
}

static bool number_cdouble_is_zero(double _Complex value)
{
    return creal(value) == 0.0 && cimag(value) == 0.0;
}

static double _Complex number_cdouble_nan(void)
{
    return NAN + NAN * I;
}

static double _Complex number_cdouble_sec(double _Complex value)
{
    return 1.0 / ccos(value);
}

static double _Complex number_cdouble_cosec(double _Complex value)
{
    return 1.0 / csin(value);
}

static double _Complex number_cdouble_cot(double _Complex value)
{
    return ccos(value) / csin(value);
}

static double _Complex number_cdouble_sech(double _Complex value)
{
    return 1.0 / ccosh(value);
}

static double _Complex number_cdouble_cosech(double _Complex value)
{
    return 1.0 / csinh(value);
}

static double _Complex number_cdouble_coth(double _Complex value)
{
    return ccosh(value) / csinh(value);
}

static double _Complex number_cdouble_asec(double _Complex value)
{
    if (number_cdouble_is_zero(value))
        return number_cdouble_nan();
    return cacos(1.0 / value);
}

static double _Complex number_cdouble_acosec(double _Complex value)
{
    if (number_cdouble_is_zero(value))
        return number_cdouble_nan();
    return casin(1.0 / value);
}

static double _Complex number_cdouble_acot(double _Complex value)
{
    return (clog(value + I) - clog(value - I)) / (2.0 * I);
}

static double _Complex number_cdouble_asech(double _Complex value)
{
    return cacosh(1.0 / value);
}

static double _Complex number_cdouble_acosech(double _Complex value)
{
    return casinh(1.0 / value);
}

static double _Complex number_cdouble_acoth(double _Complex value)
{
    return catanh(1.0 / value);
}

static int number_mpc_recip_after_unary(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd,
                                        int (*op)(mpc_ptr, mpc_srcptr, mpc_rnd_t))
{
    mpc_t tmp;

    if (!op)
        return -1;
    mpc_init2(tmp, mpc_get_prec(out));
    op(tmp, in, rnd);
    mpc_set_ui(out, 1u, rnd);
    mpc_div(out, out, tmp, rnd);
    mpc_clear(tmp);
    return 0;
}

static int number_mpc_unary_after_recip(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd,
                                        int (*op)(mpc_ptr, mpc_srcptr, mpc_rnd_t))
{
    mpc_t tmp;

    if (!op)
        return -1;
    if (mpfr_zero_p(mpc_realref(in)) && mpfr_zero_p(mpc_imagref(in))) {
        mpfr_set_nan(mpc_realref(out));
        mpfr_set_nan(mpc_imagref(out));
        return 0;
    }
    mpc_init2(tmp, mpc_get_prec(out));
    mpc_set_ui(tmp, 1u, rnd);
    mpc_div(tmp, tmp, in, rnd);
    op(out, tmp, rnd);
    mpc_clear(tmp);
    return 0;
}

static int number_mpc_sec(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_recip_after_unary(out, in, rnd, mpc_cos);
}

static int number_mpc_cosec(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_recip_after_unary(out, in, rnd, mpc_sin);
}

static int number_mpc_cot(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    mpc_t cos_value;
    mpc_t sin_value;

    mpc_init2(cos_value, mpc_get_prec(out));
    mpc_init2(sin_value, mpc_get_prec(out));
    mpc_cos(cos_value, in, rnd);
    mpc_sin(sin_value, in, rnd);
    mpc_div(out, cos_value, sin_value, rnd);
    mpc_clear(sin_value);
    mpc_clear(cos_value);
    return 0;
}

static int number_mpc_sech(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_recip_after_unary(out, in, rnd, mpc_cosh);
}

static int number_mpc_cosech(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_recip_after_unary(out, in, rnd, mpc_sinh);
}

static int number_mpc_coth(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    mpc_t cosh_value;
    mpc_t sinh_value;

    mpc_init2(cosh_value, mpc_get_prec(out));
    mpc_init2(sinh_value, mpc_get_prec(out));
    mpc_cosh(cosh_value, in, rnd);
    mpc_sinh(sinh_value, in, rnd);
    mpc_div(out, cosh_value, sinh_value, rnd);
    mpc_clear(sinh_value);
    mpc_clear(cosh_value);
    return 0;
}

/* The logarithmic identity avoids MPC's slow inverse-trigonometric series on dense reciprocals. */
static int number_mpc_inverse_reciprocal(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd, bool cosine)
{
    if (!mpfr_number_p(mpc_realref(in)) || !mpfr_number_p(mpc_imagref(in)) ||
        (mpfr_zero_p(mpc_realref(in)) && mpfr_zero_p(mpc_imagref(in)))) {
        mpc_set_nan(out);
        return 0;
    }
    mpfr_exp_t exponent = 0;
    const mpfr_srcptr components[] = {mpc_realref(in), mpc_imagref(in)};
    for (size_t i = 0; i < 2; ++i) {
        if (mpfr_zero_p(components[i])) continue;
        mpfr_exp_t part = mpfr_get_exp(components[i]);
        if (part > exponent) exponent = part;
        if (part < -exponent) exponent = -part;
    }
    mpfr_prec_t target = mpc_get_prec(out), work = target + target / 2 + 128;
    if (exponent > target || exponent > 16000) {
        /* MPC's component-aware algorithm is preferable for severely unequal component scales. */
        mpc_t reciprocal;
        mpc_init2(reciprocal, 2 * target + 128);
        mpc_ui_div(reciprocal, 1u, in, MPC_RNDNN);
        if (cosine) mpc_acos(out, reciprocal, rnd);
        else mpc_asin(out, reciprocal, rnd);
        mpc_clear(reciprocal);
        return 0;
    }
    work += 2 * exponent;
    mpc_t z, left, right, value;
    mpc_init2(z, work); mpc_init2(left, work); mpc_init2(right, work); mpc_init2(value, work);
    mpc_ui_div(z, 1u, in, MPC_RNDNN);
    mpc_ui_sub(left, 1u, z, MPC_RNDNN); mpc_add_ui(right, z, 1u, MPC_RNDNN);
    mpc_sqrt(left, left, MPC_RNDNN); mpc_sqrt(right, right, MPC_RNDNN);
    mpc_mul(left, left, right, MPC_RNDNN);
    mpc_mul_i(right, z, 1, MPC_RNDNN); mpc_add(value, left, right, MPC_RNDNN);
    mpc_log(value, value, MPC_RNDNN); mpc_mul_i(value, value, -1, MPC_RNDNN);
    if (cosine) {
        mpc_neg(value, value, MPC_RNDNN);
        mpfr_t half_pi;
        mpfr_init2(half_pi, work); mpfr_const_pi(half_pi, MPFR_RNDN);
        mpfr_div_2ui(half_pi, half_pi, 1u, MPFR_RNDN);
        mpfr_add(mpc_realref(value), mpc_realref(value), half_pi, MPFR_RNDN);
        mpfr_clear(half_pi);
    }
    mpc_set(out, value, rnd);
    mpc_clear(z); mpc_clear(left); mpc_clear(right); mpc_clear(value);
    return 0;
}

static int number_mpc_asec(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_inverse_reciprocal(out, in, rnd, true);
}

static int number_mpc_acosec(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_inverse_reciprocal(out, in, rnd, false);
}

static int number_mpc_acot(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    mpc_t plus_i;
    mpc_t minus_i;
    mpc_t log_plus;
    mpc_t log_minus;
    mpc_t i_unit;
    mpfr_prec_t prec = mpc_get_prec(out);

    mpc_init2(plus_i, prec);
    mpc_init2(minus_i, prec);
    mpc_init2(log_plus, prec);
    mpc_init2(log_minus, prec);
    mpc_init2(i_unit, prec);
    mpc_set_ui_ui(i_unit, 0u, 1u, rnd);
    mpc_add(plus_i, in, i_unit, rnd);
    mpc_sub(minus_i, in, i_unit, rnd);
    mpc_log(log_plus, plus_i, rnd);
    mpc_log(log_minus, minus_i, rnd);
    mpc_sub(out, log_plus, log_minus, rnd);
    mpc_mul_i(out, out, -1, rnd);
    mpc_div_2ui(out, out, 1u, rnd);
    mpc_clear(i_unit);
    mpc_clear(log_minus);
    mpc_clear(log_plus);
    mpc_clear(minus_i);
    mpc_clear(plus_i);
    return 0;
}

static int number_mpc_asech(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_unary_after_recip(out, in, rnd, mpc_acosh);
}

static int number_mpc_acosech(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_unary_after_recip(out, in, rnd, mpc_asinh);
}

static int number_mpc_acoth(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_unary_after_recip(out, in, rnd, mpc_atanh);
}

static number_t number_double_cdouble_unary(double value, number_cdouble_unary_fn fn)
{
    return fn ? num_create_from_cdouble(fn(value + 0.0 * I)) : number_invalid();
}

static number_t number_double_cdouble_binary(double a, double b, number_cdouble_binary_fn fn)
{
    return fn ? num_create_from_cdouble(fn(a + 0.0 * I, b + 0.0 * I)) : number_invalid();
}

static bool number_is_cdouble_value(const number_t *number)
{
    return number_kind_value(number) == NUMBER_CDOUBLE;
}

static double _Complex number_cdouble_math_value(const number_t *number)
{
    return number_impl_const(number)->value.cd.value;
}

static number_t number_apply_cdouble_unary(const number_t number, number_cdouble_unary_fn fn)
{
    return fn && number_is_cdouble_value(&number) ? num_create_from_cdouble(fn(number_cdouble_math_value(&number)))
                                                  : number_invalid();
}

static number_t number_apply_cdouble_binary(const number_t a, const number_t b, number_cdouble_binary_fn fn)
{
    return fn && number_is_cdouble_value(&a) && number_is_cdouble_value(&b)
               ? num_create_from_cdouble(fn(number_cdouble_math_value(&a), number_cdouble_math_value(&b)))
               : number_invalid();
}

static number_t number_qfloat_qcomplex_unary(qfloat_t value, number_qcomplex_unary_fn fn)
{
    return fn ? num_create_from_qcomplex(fn(qc_make(value, QF_ZERO))) : number_invalid();
}

static number_t number_qfloat_qcomplex_binary(qfloat_t a, qfloat_t b, number_qcomplex_binary_fn fn)
{
    return fn ? num_create_from_qcomplex(fn(qc_make(a, QF_ZERO), qc_make(b, QF_ZERO))) : number_invalid();
}

static int number_mpfr_E1_mut(mpfr_t value)
{
    mpfr_neg(value, value, MPFR_RNDN);
    mpfr_eint(value, value, MPFR_RNDN);
    mpfr_neg(value, value, MPFR_RNDN);
    return 0;
}

static int number_mpfr_logbeta_pdf_mut(mpfr_t value, const mpfr_t a, const mpfr_t b)
{
    mpfr_t x, alpha, beta, t;
    mpfr_prec_t prec = mpfr_get_prec(value);

    if (mpfr_get_prec(a) > prec)
        prec = mpfr_get_prec(a);
    if (mpfr_get_prec(b) > prec)
        prec = mpfr_get_prec(b);
    mpfr_inits2(prec, x, alpha, beta, t, (mpfr_ptr)0);
    mpfr_set(x, value, MPFR_RNDN);
    mpfr_set(alpha, a, MPFR_RNDN);
    mpfr_set(beta, b, MPFR_RNDN);
    mpfr_sub_ui(alpha, alpha, 1u, MPFR_RNDN);
    mpfr_log(value, x, MPFR_RNDN);
    mpfr_mul(value, value, alpha, MPFR_RNDN);
    mpfr_ui_sub(t, 1u, x, MPFR_RNDN);
    mpfr_sub_ui(beta, beta, 1u, MPFR_RNDN);
    mpfr_log(t, t, MPFR_RNDN);
    mpfr_mul(t, t, beta, MPFR_RNDN);
    mpfr_add(value, value, t, MPFR_RNDN);
    mpfr_beta(t, a, b, MPFR_RNDN);
    mpfr_log(t, t, MPFR_RNDN);
    mpfr_sub(value, value, t, MPFR_RNDN);
    mpfr_clears(x, alpha, beta, t, (mpfr_ptr)0);
    return 0;
}

static int number_mpfr_beta_pdf_mut(mpfr_t value, const mpfr_t a, const mpfr_t b)
{
    if (number_mpfr_logbeta_pdf_mut(value, a, b) != 0)
        return -1;
    mpfr_exp(value, value, MPFR_RNDN);
    return 0;
}

typedef enum {
    NUMBER_MPFR_GAMMAINC_LOWER,
    NUMBER_MPFR_GAMMAINC_UPPER,
    NUMBER_MPFR_GAMMAINC_P,
    NUMBER_MPFR_GAMMAINC_Q
} number_mpfr_gammainc_mode_t;

static bool number_mpfr_gamma_series(mpfr_ptr sum, mpfr_srcptr a, mpfr_srcptr x, mpfr_prec_t target)
{
    mpfr_prec_t precision = mpfr_get_prec(sum);
    if (precision < 640) return false;
    mpc_t order, argument, result;
    mpc_init2(order, precision); mpc_init2(argument, precision); mpc_init2(result, precision);
    mpfr_t absolute_sum;
    mpfr_init2(absolute_sum, precision);
    mpc_set_fr(order, a, MPC_RNDNN); mpc_set_fr(argument, x, MPC_RNDNN);
    bool ok = number_mpc_gamma_series(result, absolute_sum, order, argument, target + 16);
    if (ok) mpfr_set(sum, mpc_realref(result), MPFR_RNDN);
    mpfr_clear(absolute_sum);
    mpc_clear(order); mpc_clear(argument); mpc_clear(result);
    return ok;
}

/* Sum the positive lower tail without subtracting nearly equal complete and upper gamma values. */
static int number_mpfr_gammainc_lower_series(mpfr_ptr out, mpfr_srcptr a, mpfr_srcptr x, int regularised)
{
    mpfr_prec_t target = mpfr_get_prec(out), precision = target;
    mpfr_t term, sum, denominator, remainder, exponent, factor;
    int status = -1;

    if (mpfr_zero_p(x)) {
        mpfr_set_zero(out, 1);
        return 0;
    }
    if (mpfr_get_prec(a) > precision)
        precision = mpfr_get_prec(a);
    if (mpfr_get_prec(x) > precision)
        precision = mpfr_get_prec(x);
    /* Logarithmic prefactors can lose absolute bits when a is large. */
    mpfr_exp_t magnitude = mpfr_get_exp(a);
    mpfr_prec_t extra = 64;
    if (magnitude > 0) {
        if (magnitude > MPFR_PREC_MAX - extra)
            goto unavailable;
        extra += magnitude;
    }
    if (precision > MPFR_PREC_MAX - extra)
        goto unavailable;
    precision += extra;
    mpfr_inits2(precision, term, sum, denominator, remainder, exponent, factor, (mpfr_ptr)0);
    mpfr_set_ui(term, 1u, MPFR_RNDN);
    mpfr_set_ui(sum, 1u, MPFR_RNDN);
    bool converged = number_mpfr_gamma_series(sum, a, x, target);
    for (unsigned long n = 1u; !converged && n <= 200000u; ++n) {
        mpfr_add_ui(denominator, a, n, MPFR_RNDN);
        mpfr_div(factor, x, denominator, MPFR_RNDN);
        mpfr_mul(term, term, factor, MPFR_RNDN);
        mpfr_add(sum, sum, term, MPFR_RNDN);
        /* Later ratios decrease: the remaining sum is at most term*x/(a+n+1-x). */
        mpfr_add_ui(denominator, a, n + 1u, MPFR_RNDD);
        mpfr_sub(denominator, denominator, x, MPFR_RNDD);
        if (mpfr_sgn(denominator) <= 0)
            continue;
        mpfr_mul(remainder, term, x, MPFR_RNDU);
        mpfr_div(remainder, remainder, denominator, MPFR_RNDU);
        converged = number_special_series_converged(remainder, sum, target);
    }
    if (converged) {
        /* gamma(a,x) = exp(a*log(x)-x) * sum/a; P uses Gamma(a+1). */
        mpfr_log(exponent, x, MPFR_RNDN);
        mpfr_mul(exponent, exponent, a, MPFR_RNDN);
        mpfr_sub(exponent, exponent, x, MPFR_RNDN);
        if (regularised) {
            mpfr_add_ui(factor, a, 1u, MPFR_RNDN);
            mpfr_lngamma(factor, factor, MPFR_RNDN);
        } else {
            mpfr_log(factor, a, MPFR_RNDN);
        }
        mpfr_sub(exponent, exponent, factor, MPFR_RNDN);
        mpfr_log(factor, sum, MPFR_RNDN);
        mpfr_add(exponent, exponent, factor, MPFR_RNDN);
        mpfr_exp(factor, exponent, MPFR_RNDN);
        mpfr_set(out, factor, MPFR_RNDN);
        status = 0;
    }
    mpfr_clears(term, sum, denominator, remainder, exponent, factor, (mpfr_ptr)0);
    if (status == 0)
        return 0;
unavailable:
    mpfr_set_nan(out);
    return -1;
}

static int number_mpfr_gammainc_mut(mpfr_t value, const mpfr_t other, number_mpfr_gammainc_mode_t mode)
{
    mpfr_t gamma_a, upper, tmp;
    mpfr_prec_t prec = mpfr_get_prec(value);

    if (mpfr_get_prec(other) > prec)
        prec = mpfr_get_prec(other);
    mpfr_inits2(prec, gamma_a, upper, tmp, (mpfr_ptr)0);
    if ((mode == NUMBER_MPFR_GAMMAINC_UPPER || mode == NUMBER_MPFR_GAMMAINC_Q) &&
        mpfr_number_p(value) && mpfr_sgn(value) > 0 && mpfr_number_p(other) && mpfr_sgn(other) >= 0) {
        mpfr_add_ui(tmp, value, 1u, MPFR_RNDN);
        if (mpfr_cmp(other, tmp) <= 0) {
            mpfr_set_prec(gamma_a, prec + 64); mpfr_set_prec(upper, prec + 64);
            int status = number_mpfr_gammainc_lower_series(upper, value, other, false);
            if (!status) {
                mpfr_gamma(gamma_a, value, MPFR_RNDN);
                mpfr_sub(upper, gamma_a, upper, MPFR_RNDN);
                if (mpfr_sgn(upper) > 0 && mpfr_get_exp(upper) > mpfr_get_exp(gamma_a) - 32) {
                    if (mode == NUMBER_MPFR_GAMMAINC_Q) mpfr_div(upper, upper, gamma_a, MPFR_RNDN);
                    mpfr_set(value, upper, MPFR_RNDN);
                    mpfr_clears(gamma_a, upper, tmp, (mpfr_ptr)0);
                    return 0;
                }
            }
        }
    }
    if ((mode == NUMBER_MPFR_GAMMAINC_LOWER || mode == NUMBER_MPFR_GAMMAINC_P) &&
        mpfr_number_p(value) && mpfr_sgn(value) > 0 && mpfr_number_p(other) && mpfr_sgn(other) >= 0) {
        mpfr_add_ui(tmp, value, 1u, MPFR_RNDN);
        if (mpfr_cmp(other, tmp) <= 0) {
            int status = number_mpfr_gammainc_lower_series(value, value, other, mode == NUMBER_MPFR_GAMMAINC_P);
            mpfr_clears(gamma_a, upper, tmp, (mpfr_ptr)0);
            return status;
        }
    }
    if (mode != NUMBER_MPFR_GAMMAINC_UPPER) mpfr_gamma(gamma_a, value, MPFR_RNDN);
    mpfr_gamma_inc(upper, value, other, MPFR_RNDN);
    if (mode == NUMBER_MPFR_GAMMAINC_LOWER) {
        mpfr_sub(value, gamma_a, upper, MPFR_RNDN);
    } else if (mode == NUMBER_MPFR_GAMMAINC_UPPER) {
        mpfr_set(value, upper, MPFR_RNDN);
    } else if (mode == NUMBER_MPFR_GAMMAINC_P) {
        mpfr_sub(tmp, gamma_a, upper, MPFR_RNDN);
        mpfr_div(value, tmp, gamma_a, MPFR_RNDN);
    } else {
        mpfr_div(value, upper, gamma_a, MPFR_RNDN);
    }
    mpfr_clears(gamma_a, upper, tmp, (mpfr_ptr)0);
    return 0;
}

static int number_mpfr_gammainc_lower_mut(mpfr_t value, const mpfr_t other)
{
    return number_mpfr_gammainc_mut(value, other, NUMBER_MPFR_GAMMAINC_LOWER);
}

static int number_mpfr_gammainc_upper_mut(mpfr_t value, const mpfr_t other)
{
    return number_mpfr_gammainc_mut(value, other, NUMBER_MPFR_GAMMAINC_UPPER);
}

static int number_mpfr_gammainc_p_mut(mpfr_t value, const mpfr_t other)
{
    return number_mpfr_gammainc_mut(value, other, NUMBER_MPFR_GAMMAINC_P);
}

static int number_mpfr_gammainc_q_mut(mpfr_t value, const mpfr_t other)
{
    return number_mpfr_gammainc_mut(value, other, NUMBER_MPFR_GAMMAINC_Q);
}

static int number_mpc_gammainc_lower(mpc_ptr out, mpc_srcptr a, mpc_srcptr z, mpc_rnd_t rounding)
{
    return number_mpc_gammainc(out, a, z, NUMBER_GAMMA_LOWER, rounding);
}

static int number_mpc_gammainc_upper(mpc_ptr out, mpc_srcptr a, mpc_srcptr z, mpc_rnd_t rounding)
{
    return number_mpc_gammainc(out, a, z, NUMBER_GAMMA_UPPER, rounding);
}

static int number_mpc_gammainc_p(mpc_ptr out, mpc_srcptr a, mpc_srcptr z, mpc_rnd_t rounding)
{
    return number_mpc_gammainc(out, a, z, NUMBER_GAMMA_P, rounding);
}

static int number_mpc_gammainc_q(mpc_ptr out, mpc_srcptr a, mpc_srcptr z, mpc_rnd_t rounding)
{
    return number_mpc_gammainc(out, a, z, NUMBER_GAMMA_Q, rounding);
}

static size_t number_bernoulli_term_budget(mpfr_prec_t precision)
{
    size_t terms = (size_t)precision / 4u + 64u;
    return terms > NUMBER_BERNOULLI_MIN_TERMS ? terms : NUMBER_BERNOULLI_MIN_TERMS;
}

static bool number_mpfr_term_below_target(mpfr_srcptr term, mpfr_prec_t target_prec)
{
    mpfr_exp_t exponent;

    if (mpfr_zero_p(term))
        return true;
    exponent = mpfr_get_exp(term);
    return exponent <= -(mpfr_exp_t)(target_prec + NUMBER_POLYGAMMA_TERM_GUARD_BITS);
}

static bool number_mpc_term_below_target(mpc_srcptr term, mpfr_prec_t target_prec)
{
    /* |a+ib| <= |a|+|b| < 2^(max(component exponent)+1); reserve that extra bit. */
    mpfr_exp_t bound = -(mpfr_exp_t)(target_prec + NUMBER_POLYGAMMA_TERM_GUARD_BITS) - 1;
    return mpfr_number_p(mpc_realref(term)) && mpfr_number_p(mpc_imagref(term)) &&
           (mpfr_zero_p(mpc_realref(term)) || mpfr_get_exp(mpc_realref(term)) <= bound) &&
           (mpfr_zero_p(mpc_imagref(term)) || mpfr_get_exp(mpc_imagref(term)) <= bound);
}

static unsigned long number_polygamma_shift_target(mpfr_prec_t target_prec, unsigned order, bool positive)
{
    /* The least asymptotic term is about exp(-2*pi*z). The ordinary recurrence uses a sixth of the
     * bit count. Cheap polynomial shifts for low orders permit a third, reducing the coefficient prefix
     * without making changing-input calls spend most of their time on the longer shift sum. */
    unsigned long target = 32ul + (unsigned long)target_prec / 6ul;

    if (positive && target_prec >= 512 && target_prec <= 8192 && order <= 3)
        target = 32ul + (unsigned long)target_prec / 3ul;

    if (target < 64ul)
        target = 64ul;
    if (target > 65536ul)
        target = 65536ul;
    return target;
}

static int number_mpfr_polygamma_order_mut(mpfr_t value, unsigned int order);

static int number_mpfr_trigamma_mut(mpfr_t value)
{
    return number_mpfr_polygamma_order_mut(value, 1u);
}

static int number_mpfr_tetragamma_mut(mpfr_t value)
{
    return number_mpfr_polygamma_order_mut(value, 2u);
}

static int number_mpfr_polygamma_order_mut(mpfr_t value, unsigned int order)
{
    mpfr_prec_t target_prec;
    mpfr_prec_t prec;
    mpfr_t y, inv, inv2, power, term, sum, asymp, fact, coefficient, factorial_bound, power_bound, bound;
    unsigned long shift_target;
    size_t n;
    bool converged = false;

    if (order == 0u)
        return number_mpfr_digamma_mut(value);
    if (!mpfr_number_p(value) || (mpfr_sgn(value) <= 0 && mpfr_integer_p(value))) {
        mpfr_set_nan(value);
        return 0;
    }

    target_prec = mpfr_get_prec(value);
    prec = target_prec + NUMBER_POLYGAMMA_GUARD_BITS;
    shift_target = number_polygamma_shift_target(target_prec, order,
                                                target_prec >= 3072 && mpfr_sgn(value) > 0);
    mpfr_inits2(prec, y, inv, inv2, power, term, sum, asymp, fact, coefficient, (mpfr_ptr)0);
    mpfr_inits2(64, factorial_bound, power_bound, bound, (mpfr_ptr)0);
    mpfr_set(y, value, MPFR_RNDN);
    mpfr_set_zero(sum, 1);
    mpfr_set_zero(asymp, 1);
    mpfr_fac_ui(fact, order, MPFR_RNDN);

    bool blocked = target_prec >= 3072 && number_mpfr_reciprocal_sum(sum, y, order + 1u, shift_target);
    if (blocked) {
        mpfr_mul(sum, sum, fact, MPFR_RNDN);
        if (!(order & 1u)) mpfr_neg(sum, sum, MPFR_RNDN);
    }
    while (!blocked && mpfr_cmp_ui(y, shift_target) < 0) {
        mpfr_pow_ui(term, y, order + 1u, MPFR_RNDN);
        mpfr_div(term, fact, term, MPFR_RNDN);
        if ((order % 2u) == 0u)
            mpfr_sub(sum, sum, term, MPFR_RNDN);
        else
            mpfr_add(sum, sum, term, MPFR_RNDN);
        mpfr_add_ui(y, y, 1u, MPFR_RNDN);
    }

    mpfr_ui_div(inv, 1u, y, MPFR_RNDN);
    mpfr_sqr(inv2, inv, MPFR_RNDN);
    mpfr_abs(power_bound, inv, MPFR_RNDU);
    if (target_prec >= 2048) number_polygamma_prepare(power_bound, order, target_prec, prec);
    mpfr_fac_ui(term, order - 1u, MPFR_RNDN);
    mpfr_pow_ui(power, inv, order, MPFR_RNDN);
    mpfr_mul(term, term, power, MPFR_RNDN);
    mpfr_add(asymp, asymp, term, MPFR_RNDN);

    mpfr_pow_ui(power, inv, order + 1u, MPFR_RNDN);
    mpfr_mul(term, fact, power, MPFR_RNDN);
    mpfr_div_2ui(term, term, 1u, MPFR_RNDN);
    mpfr_add(asymp, asymp, term, MPFR_RNDN);

    mpfr_mul(power, power, inv, MPFR_RNDN);
    for (n = 1u; n <= number_bernoulli_term_budget(target_prec); ++n) {
        mpfr_abs(power_bound, power, MPFR_RNDU);
        mpfr_prec_t coefficient_precision = number_polygamma_coefficient_precision(
            factorial_bound, bound, power_bound, n, order, prec);
        if (mpfr_get_prec(coefficient) != coefficient_precision) mpfr_set_prec(coefficient, coefficient_precision);
        if (number_coefficient_bernoulli(coefficient, n) != 0) {
            mpfr_clears(y, inv, inv2, power, term, sum, asymp, fact, coefficient, (mpfr_ptr)0);
            mpfr_clears(factorial_bound, power_bound, bound, (mpfr_ptr)0);
            return -1;
        }
        for (unsigned int j = 1u; j < order; ++j)
            mpfr_mul_ui(coefficient, coefficient, (unsigned long)(2u * n + j), MPFR_RNDN);
        mpfr_mul(term, coefficient, power, MPFR_RNDN);
        mpfr_add(asymp, asymp, term, MPFR_RNDN);
        if (number_mpfr_term_below_target(term, target_prec)) {
            converged = true;
            break;
        }
        mpfr_mul(power, power, inv2, MPFR_RNDN);
    }

    if (!converged) {
        mpfr_clears(y, inv, inv2, power, term, sum, asymp, fact, coefficient, (mpfr_ptr)0);
        mpfr_clears(factorial_bound, power_bound, bound, (mpfr_ptr)0);
        return -1;
    }

    if ((order % 2u) == 0u)
        mpfr_neg(asymp, asymp, MPFR_RNDN);
    mpfr_add(sum, sum, asymp, MPFR_RNDN);
    mpfr_set(value, sum, MPFR_RNDN);
    mpfr_clears(y, inv, inv2, power, term, sum, asymp, fact, coefficient, (mpfr_ptr)0);
    mpfr_clears(factorial_bound, power_bound, bound, (mpfr_ptr)0);
    return 0;
}

static int number_mpc_polygamma_order(mpc_ptr out, mpc_srcptr z, unsigned int order, mpc_rnd_t rnd)
{
    mpfr_prec_t target_prec;
    mpfr_prec_t work_prec;
    unsigned long shift_target;
    mpc_t y, inv, inv2, power, term, sum, asymp;
    mpfr_t fact, coeff, radius2, factorial_bound, power_bound, bound;
    size_t n;
    bool converged = false;
    int rc = 0;

    if (order == 0u)
        return -1;

    target_prec = mpc_get_prec(out);
    work_prec = target_prec + NUMBER_POLYGAMMA_GUARD_BITS;
    shift_target = number_polygamma_shift_target(target_prec, order, mpfr_sgn(mpc_realref(z)) > 0);

    mpc_init2(y, work_prec);
    mpc_init2(inv, work_prec);
    mpc_init2(inv2, work_prec);
    mpc_init2(power, work_prec);
    mpc_init2(term, work_prec);
    mpc_init2(sum, work_prec);
    mpc_init2(asymp, work_prec);
    mpfr_init2(fact, work_prec);
    mpfr_init2(coeff, work_prec);
    mpfr_init2(radius2, work_prec);
    mpfr_inits2(64, factorial_bound, power_bound, bound, (mpfr_ptr)0);

    mpc_set(y, z, MPC_RNDNN);
    mpc_set_ui(sum, 0u, MPC_RNDNN);
    mpc_set_ui(asymp, 0u, MPC_RNDNN);
    mpfr_fac_ui(fact, order, MPFR_RNDN);

    bool blocked = number_mpc_reciprocal_sum(sum, y, order + 1u, shift_target);
    if (blocked) {
        mpc_mul_fr(sum, sum, fact, MPC_RNDNN);
        if (!(order & 1u)) mpc_neg(sum, sum, MPC_RNDNN);
    }
    while (!blocked) {
        mpc_norm(radius2, y, MPFR_RNDN);
        if (mpfr_cmp_ui(radius2, shift_target * shift_target) >= 0)
            break;
        mpc_pow_ui(term, y, order + 1u, MPC_RNDNN);
        mpc_fr_div(term, fact, term, MPC_RNDNN);
        if ((order % 2u) == 0u)
            mpc_sub(sum, sum, term, MPC_RNDNN);
        else
            mpc_add(sum, sum, term, MPC_RNDNN);
        mpc_add_ui(y, y, 1u, MPC_RNDNN);
    }

    mpc_ui_div(inv, 1u, y, MPC_RNDNN);
    mpc_sqr(inv2, inv, MPC_RNDNN);
    number_mpc_abs_upper(power_bound, inv);
    number_polygamma_prepare(power_bound, order, target_prec, work_prec);

    mpfr_fac_ui(coeff, order - 1u, MPFR_RNDN);
    mpc_pow_ui(power, inv, order, MPC_RNDNN);
    mpc_mul_fr(term, power, coeff, MPC_RNDNN);
    mpc_add(asymp, asymp, term, MPC_RNDNN);

    mpc_pow_ui(power, inv, order + 1u, MPC_RNDNN);
    mpc_mul_fr(term, power, fact, MPC_RNDNN);
    mpc_div_2ui(term, term, 1u, MPC_RNDNN);
    mpc_add(asymp, asymp, term, MPC_RNDNN);

    mpc_mul(power, power, inv, MPC_RNDNN);
    for (n = 1u; n <= number_bernoulli_term_budget(target_prec); ++n) {
        number_mpc_abs_upper(power_bound, power);
        mpfr_prec_t coefficient_precision = number_polygamma_coefficient_precision(
            factorial_bound, bound, power_bound, n, order, work_prec);
        if (mpfr_get_prec(coeff) != coefficient_precision) mpfr_set_prec(coeff, coefficient_precision);
        if (number_coefficient_bernoulli(coeff, n) != 0) {
            rc = -1;
            break;
        }
        for (unsigned int j = 1u; j < order; ++j)
            mpfr_mul_ui(coeff, coeff, (unsigned long)(2u * n + j), MPFR_RNDN);
        mpc_mul_fr(term, power, coeff, MPC_RNDNN);
        mpc_add(asymp, asymp, term, MPC_RNDNN);
        if (number_mpc_term_below_target(term, target_prec)) {
            converged = true;
            break;
        }
        mpc_mul(power, power, inv2, MPC_RNDNN);
    }

    if (rc == 0 && !converged)
        rc = -1;
    if (rc == 0) {
        if ((order % 2u) == 0u)
            mpc_neg(asymp, asymp, MPC_RNDNN);
        mpc_add(sum, sum, asymp, MPC_RNDNN);
        mpc_set(out, sum, rnd);
    }

    mpfr_clear(radius2);
    mpfr_clears(factorial_bound, power_bound, bound, (mpfr_ptr)0);
    mpfr_clear(coeff);
    mpfr_clear(fact);
    mpc_clear(asymp);
    mpc_clear(sum);
    mpc_clear(term);
    mpc_clear(power);
    mpc_clear(inv2);
    mpc_clear(inv);
    mpc_clear(y);
    return rc;
}

static int number_mpc_trigamma_mut(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd)
{
    return number_mpc_polygamma_order(out, z, 1u, rnd);
}

static int number_mpc_tetragamma_mut(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd)
{
    return number_mpc_polygamma_order(out, z, 2u, rnd);
}

static int number_mpc_digamma_positive(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd)
{
    mpfr_prec_t target_prec = mpc_get_prec(out);
    mpfr_prec_t work_prec = target_prec + NUMBER_POLYGAMMA_GUARD_BITS;
    unsigned long shift_target = number_polygamma_shift_target(target_prec, 0u, true);
    mpc_t y, inv, inv2, power, term, sum;
    mpfr_t coeff, radius2, factorial_bound, power_bound, bound;
    bool converged = false;
    int rc = 0;

    mpc_init2(y, work_prec);
    mpc_init2(inv, work_prec);
    mpc_init2(inv2, work_prec);
    mpc_init2(power, work_prec);
    mpc_init2(term, work_prec);
    mpc_init2(sum, work_prec);
    mpfr_init2(coeff, work_prec);
    mpfr_init2(radius2, work_prec);
    mpfr_inits2(64, factorial_bound, power_bound, bound, (mpfr_ptr)0);

    mpc_set(y, z, MPC_RNDNN);
    mpc_set_ui(sum, 0u, MPC_RNDNN);
    bool blocked = number_mpc_reciprocal_sum(sum, y, 1u, shift_target);
    if (blocked) mpc_neg(sum, sum, MPC_RNDNN);
    while (!blocked) {
        mpc_norm(radius2, y, MPFR_RNDN);
        if (mpfr_cmp_ui(radius2, shift_target * shift_target) >= 0)
            break;
        mpc_ui_div(term, 1u, y, MPC_RNDNN);
        mpc_sub(sum, sum, term, MPC_RNDNN);
        mpc_add_ui(y, y, 1u, MPC_RNDNN);
    }

    mpc_ui_div(inv, 1u, y, MPC_RNDNN);
    mpc_sqr(inv2, inv, MPC_RNDNN);
    number_mpc_abs_upper(power_bound, inv);
    number_polygamma_prepare(power_bound, 0u, target_prec, work_prec);
    mpc_log(term, y, MPC_RNDNN);
    mpc_add(sum, sum, term, MPC_RNDNN);
    mpc_div_2ui(term, inv, 1u, MPC_RNDNN);
    mpc_sub(sum, sum, term, MPC_RNDNN);
    mpc_set(power, inv2, MPC_RNDNN);

    for (size_t n = 1u; n <= number_bernoulli_term_budget(target_prec); ++n) {
        number_mpc_abs_upper(power_bound, power);
        mpfr_prec_t coefficient_precision = number_polygamma_coefficient_precision(
            factorial_bound, bound, power_bound, n, 0u, work_prec);
        if (mpfr_get_prec(coeff) != coefficient_precision) mpfr_set_prec(coeff, coefficient_precision);
        if (number_coefficient_bernoulli(coeff, n) != 0) {
            rc = -1;
            break;
        }
        mpfr_div_ui(coeff, coeff, 2u * n, MPFR_RNDN);
        mpc_mul_fr(term, power, coeff, MPC_RNDNN);
        mpc_sub(sum, sum, term, MPC_RNDNN);
        if (number_mpc_term_below_target(term, target_prec)) {
            converged = true;
            break;
        }
        mpc_mul(power, power, inv2, MPC_RNDNN);
    }

    if (rc == 0 && !converged)
        rc = -1;
    if (rc == 0)
        mpc_set(out, sum, rnd);

    mpfr_clear(radius2);
    mpfr_clears(factorial_bound, power_bound, bound, (mpfr_ptr)0);
    mpfr_clear(coeff);
    mpc_clear(sum);
    mpc_clear(term);
    mpc_clear(power);
    mpc_clear(inv2);
    mpc_clear(inv);
    mpc_clear(y);
    return rc;
}

int number_mpc_digamma_mut(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd)
{
    mpfr_prec_t target_prec = mpc_get_prec(out);
    mpfr_prec_t work_prec = target_prec + NUMBER_POLYGAMMA_GUARD_BITS;
    mpc_t reflected_argument, reflected_value, pi_z, cotangent, correction;
    mpfr_t pi;
    int rc;

    if (mpfr_cmp_d(mpc_realref(z), 0.5) >= 0)
        return number_mpc_digamma_positive(out, z, rnd);

    mpc_init2(reflected_argument, work_prec);
    mpc_init2(reflected_value, work_prec);
    mpc_init2(pi_z, work_prec);
    mpc_init2(cotangent, work_prec);
    mpc_init2(correction, work_prec);
    mpfr_init2(pi, work_prec);

    mpc_ui_sub(reflected_argument, 1u, z, MPC_RNDNN);
    rc = number_mpc_digamma_positive(reflected_value, reflected_argument, MPC_RNDNN);
    if (rc == 0) {
        mpfr_const_pi(pi, MPFR_RNDN);
        mpc_mul_fr(pi_z, z, pi, MPC_RNDNN);
        mpc_cos(cotangent, pi_z, MPC_RNDNN);
        mpc_sin(correction, pi_z, MPC_RNDNN);
        mpc_div(cotangent, cotangent, correction, MPC_RNDNN);
        mpc_mul_fr(correction, cotangent, pi, MPC_RNDNN);
        mpc_sub(reflected_value, reflected_value, correction, MPC_RNDNN);
        mpc_set(out, reflected_value, rnd);
    }

    mpfr_clear(pi);
    mpc_clear(correction);
    mpc_clear(cotangent);
    mpc_clear(pi_z);
    mpc_clear(reflected_value);
    mpc_clear(reflected_argument);
    return rc;
}

/* Scale the finite sum once for accuracy and oscillation before using bounded Bernoulli corrections. */
static unsigned long number_zeta_sum_terms(mpfr_prec_t precision, mpc_srcptr argument)
{
    unsigned long accuracy = 128ul + (precision > 512 ? (unsigned long)(precision - 512) / 8ul : 0ul);
    double height = fabs(mpfr_get_d(mpc_imagref(argument), MPFR_RNDU));
    unsigned long oscillation = isfinite(height) ? 64ul + (unsigned long)fmin(131072.0, ceil(height / 2.0))
                                                 : 128ul;
    return accuracy > oscillation ? accuracy : oscillation;
}

/* Evaluate a complex zeta value and optional slope through the shared bounded tail. */
int number_mpc_zeta_pair(mpc_ptr out, mpc_ptr slope, mpc_srcptr s, mpc_rnd_t rnd)
{
    mpfr_prec_t target = mpc_get_prec(out), work = target + 128;
    unsigned long count = number_zeta_sum_terms(target, s);
    mpc_t sum, derivative, endpoint;
    mpc_init2(sum, work);
    mpc_init2(derivative, work);
    mpc_init2(endpoint, work);
    mpc_set_ui(endpoint, count, MPC_RNDNN);
    number_zeta_finite_sum(sum, slope ? derivative : NULL, s, count);
    int status = number_zeta_tail(sum, slope ? derivative : NULL, s, endpoint, target,
                                  number_bernoulli_term_budget(target), NUMBER_POLYGAMMA_TERM_GUARD_BITS);
    if (!status) {
        mpc_set(out, sum, rnd);
        if (slope) mpc_set(slope, derivative, rnd);
    }
    mpc_clear(endpoint);
    mpc_clear(derivative);
    mpc_clear(sum);
    return status;
}

static int number_mpc_zeta_euler_maclaurin(mpc_ptr out, mpc_srcptr s, bool want_derivative, mpc_rnd_t rnd)
{
    mpc_t value, slope;
    mpc_init2(value, mpc_get_prec(out)); mpc_init2(slope, mpc_get_prec(out));
    int status = number_mpc_zeta_pair(value, want_derivative ? slope : NULL, s, rnd);
    if (!status) mpc_set(out, want_derivative ? slope : value, rnd);
    mpc_clear(slope); mpc_clear(value);
    return status;
}

static int number_mpc_zeta_mut(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_zeta_euler_maclaurin(out, in, false, rnd);
}

static int number_mpc_zetap_mut(mpc_ptr out, mpc_srcptr in, mpc_rnd_t rnd)
{
    return number_mpc_zeta_euler_maclaurin(out, in, true, rnd);
}

static int number_mpc_zetah_pair(mpc_ptr out, mpc_ptr slope, mpc_srcptr s, mpc_srcptr a, mpc_rnd_t rnd)
{
    bool want_derivative = slope != NULL;
    mpfr_prec_t target = mpc_get_prec(out), work = target + 128;
    unsigned long count = number_zeta_sum_terms(target, s);
    mpc_t sum, derivative, logarithm, term, temporary, endpoint;
    mpc_init2(sum, work); mpc_init2(derivative, work); mpc_init2(logarithm, work);
    mpc_init2(term, work); mpc_init2(temporary, work); mpc_init2(endpoint, work);
    mpc_set_ui(sum, 0u, MPC_RNDNN);
    mpc_set_ui(derivative, 0u, MPC_RNDNN);
    /* Value-only integral orders retain direct powers. The block recurrence differentiates rising factorials
     * without division, so derivative blocks also remain valid when an integral order makes a factor zero. */
    bool integral = mpfr_zero_p(mpc_imagref(s)) && mpfr_integer_p(mpc_realref(s));
    bool reuse = (integral && !want_derivative && mpfr_fits_slong_p(mpc_realref(s), MPFR_RNDN)) ||
                 (target >= 1024 && !integral);
    bool blocked = (!integral || want_derivative) &&
        number_zeta_shifted_sum(sum, want_derivative ? derivative : NULL, s, a, count);
    for (unsigned long n = 0ul; !blocked && n < count; ++n) {
        if (reuse) number_dirichlet_power(term, a, s, n);
        else {
            number_zeta_logarithm(logarithm, a, n);
            mpc_mul(term, s, logarithm, MPC_RNDNN);
            mpc_neg(term, term, MPC_RNDNN); mpc_exp(term, term, MPC_RNDNN);
        }
        mpc_add(sum, sum, term, MPC_RNDNN);
        if (want_derivative) {
            if (reuse) number_zeta_logarithm(logarithm, a, n);
            mpc_mul(temporary, term, logarithm, MPC_RNDNN);
            mpc_sub(derivative, derivative, temporary, MPC_RNDNN);
        }
    }
    mpc_add_ui(endpoint, a, count, MPC_RNDNN);
    int status = number_zeta_tail(sum, want_derivative ? derivative : NULL, s, endpoint, target,
                                  number_bernoulli_term_budget(target), NUMBER_POLYGAMMA_TERM_GUARD_BITS);
    if (!status) {
        mpc_set(out, sum, rnd);
        if (slope) mpc_set(slope, derivative, rnd);
    }
    mpc_clear(endpoint); mpc_clear(temporary); mpc_clear(term); mpc_clear(logarithm);
    mpc_clear(derivative); mpc_clear(sum);
    return status;
}

static int number_mpc_zetah_euler_maclaurin(mpc_ptr out, mpc_srcptr s, mpc_srcptr a,
                                            bool want_derivative, mpc_rnd_t rnd)
{
    if (!want_derivative) return number_mpc_zetah_pair(out, NULL, s, a, rnd);
    mpc_t slope;
    mpc_init2(slope, mpc_get_prec(out));
    int status = number_mpc_zetah_pair(out, slope, s, a, rnd);
    if (!status) mpc_set(out, slope, rnd);
    mpc_clear(slope);
    return status;
}

/* Positive integral orders share the ordinary polygamma kernel in the right half-plane. */
static unsigned number_zetah_polygamma_order(mpfr_srcptr s, mpfr_srcptr real_a)
{
    if (!mpfr_number_p(s) || !mpfr_integer_p(s) || mpfr_cmp_ui(s, 2) < 0 || mpfr_cmp_ui(s, 32) > 0 ||
        !mpfr_number_p(real_a) || mpfr_sgn(real_a) <= 0) return 0;
    return (unsigned)mpfr_get_ui(s, MPFR_RNDN);
}

static int number_mpc_zetah_mut(mpc_ptr out, mpc_srcptr s, mpc_srcptr a, mpc_rnd_t rnd)
{
    unsigned order = mpfr_zero_p(mpc_imagref(s)) && mpfr_number_p(mpc_imagref(a)) ?
                     number_zetah_polygamma_order(mpc_realref(s), mpc_realref(a)) : 0;
    if (order && !number_mpc_polygamma_order(out, a, order - 1, rnd)) {
        mpfr_t factorial;
        mpfr_init2(factorial, mpc_get_prec(out));
        mpfr_fac_ui(factorial, order - 1, MPFR_RNDN);
        mpc_div_fr(out, out, factorial, rnd);
        if (order & 1u) mpc_neg(out, out, rnd);
        mpfr_clear(factorial);
        return 0;
    }
    return number_mpc_zetah_euler_maclaurin(out, s, a, false, rnd);
}

static int number_mpc_zatahp_mut(mpc_ptr out, mpc_srcptr s, mpc_srcptr a, mpc_rnd_t rnd)
{
    return number_mpc_zetah_euler_maclaurin(out, s, a, true, rnd);
}

static int number_mpfr_zeta_mut(mpfr_t value)
{
    /* Stay below the coefficient and factorised-sum cache limits at very large precisions. */
    if (mpfr_get_prec(value) >= 1024 && mpfr_get_prec(value) <= 8192 &&
        mpfr_number_p(value) && mpfr_sgn(value) > 0 &&
        mpfr_cmp_ui(value, 64u) <= 0 && !mpfr_integer_p(value)) {
        mpfr_prec_t target = mpfr_get_prec(value);
        int status = number_zeta_real(value, NULL, value, NULL, number_bernoulli_term_budget(target),
                                      NUMBER_POLYGAMMA_TERM_GUARD_BITS);
        if (!status) return 0;
    }
    mpfr_zeta(value, value, MPFR_RNDN);
    return 0;
}

static int number_mpfr_zetap_mut(mpfr_t value)
{
    mpfr_prec_t precision = mpfr_get_prec(value);
    mpfr_t sum, slope;
    mpfr_inits2(precision, sum, slope, (mpfr_ptr)0);
    int rc = number_zeta_real(sum, slope, value, NULL, number_bernoulli_term_budget(precision),
                              NUMBER_POLYGAMMA_TERM_GUARD_BITS);
    if (!rc) mpfr_set(value, slope, MPFR_RNDN);
    mpfr_clears(sum, slope, (mpfr_ptr)0);
    return rc;
}

static int number_mpfr_zetah_common_mut(mpfr_t s, const mpfr_t a, bool want_derivative)
{
    mpfr_prec_t precision = mpfr_get_prec(s);
    if (mpfr_number_p(a) && mpfr_sgn(a) > 0) {
        mpfr_t sum, slope;
        mpfr_inits2(precision, sum, slope, (mpfr_ptr)0);
        int status = number_zeta_real(sum, want_derivative ? slope : NULL, s, a,
                                      number_bernoulli_term_budget(precision), NUMBER_POLYGAMMA_TERM_GUARD_BITS);
        if (!status) mpfr_set(s, want_derivative ? slope : sum, MPFR_RNDN);
        mpfr_clears(sum, slope, (mpfr_ptr)0);
        return status;
    }
    mpc_t complex_s;
    mpc_t complex_a;
    mpc_t out;
    int rc;

    mpc_init2(complex_s, precision);
    mpc_init2(complex_a, precision);
    mpc_init2(out, precision);
    mpc_set_fr(complex_s, s, MPC_RNDNN);
    mpc_set_fr(complex_a, a, MPC_RNDNN);
    rc = number_mpc_zetah_euler_maclaurin(out, complex_s, complex_a, want_derivative, MPC_RNDNN);
    if (rc == 0 && mpfr_zero_p(mpc_imagref(out)))
        mpfr_set(s, mpc_realref(out), MPFR_RNDN);
    else
        rc = -1;
    mpc_clear(out);
    mpc_clear(complex_a);
    mpc_clear(complex_s);
    return rc;
}

static int number_mpfr_zetah_mut(mpfr_t s, const mpfr_t a)
{
    unsigned order = number_zetah_polygamma_order(s, a);
    if (order) {
        mpfr_t value, factorial;
        mpfr_inits2(mpfr_get_prec(s), value, factorial, (mpfr_ptr)0);
        mpfr_set(value, a, MPFR_RNDN);
        int status = number_mpfr_polygamma_order_mut(value, order - 1);
        if (!status) {
            mpfr_fac_ui(factorial, order - 1, MPFR_RNDN);
            mpfr_div(s, value, factorial, MPFR_RNDN);
            if (order & 1u) mpfr_neg(s, s, MPFR_RNDN);
        }
        mpfr_clears(value, factorial, (mpfr_ptr)0);
        if (!status) return 0;
    }
    return number_mpfr_zetah_common_mut(s, a, false);
}

static int number_mpfr_zatahp_mut(mpfr_t s, const mpfr_t a)
{
    return number_mpfr_zetah_common_mut(s, a, true);
}

static double number_double_zeta(double value)
{
    mpfr_t input;
    mpfr_init2(input, 53);
    mpfr_set_d(input, value, MPFR_RNDN);
    mpfr_zeta(input, input, MPFR_RNDN);
    double result = mpfr_get_d(input, MPFR_RNDN);
    mpfr_clear(input);
    return result;
}

static double number_double_zetap(double value)
{
    if (!isfinite(value)) return value > 0 ? 0.0 : NAN;
    mpfr_t input;
    mpfr_init2(input, 53);
    mpfr_set_d(input, value, MPFR_RNDN);
    int status = number_mpfr_zetap_mut(input);
    double result = status ? NAN : mpfr_get_d(input, MPFR_RNDN);
    mpfr_clear(input);
    return result;
}

static double number_double_zetah_common(double s, double a, bool derivative)
{
    if (isnan(s) || isnan(a) || a <= 0.0) return NAN;
    if (a == 1.0) return derivative ? number_double_zetap(s) : number_double_zeta(s);
    if (s == 1.0) return derivative ? -INFINITY : INFINITY;
    if (isinf(a)) return s > 1.0 ? 0.0 : NAN;
    if (isinf(s)) return s > 0.0 && a >= 1.0 ? 0.0 : NAN;
    mpfr_t first, second;
    mpfr_inits2(53, first, second, (mpfr_ptr)0);
    mpfr_set_d(first, s, MPFR_RNDN);
    mpfr_set_d(second, a, MPFR_RNDN);
    int status = number_mpfr_zetah_common_mut(first, second, derivative);
    double result = status ? NAN : mpfr_get_d(first, MPFR_RNDN);
    mpfr_clears(first, second, (mpfr_ptr)0);
    return result;
}

static double number_double_zetah(double s, double a)
{
    return number_double_zetah_common(s, a, false);
}

static double number_double_zatahp(double s, double a)
{
    return number_double_zetah_common(s, a, true);
}

static int number_mpfr_lambert_w_mut(mpfr_t value, bool branch_m1)
{
    mpfr_prec_t prec = mpfr_get_prec(value);
    mpfr_t x, w, e, f, denom, tmp;
    int i;

    mpfr_inits2(prec, x, w, e, f, denom, tmp, (mpfr_ptr)0);

    mpfr_set(x, value, MPFR_RNDN);
    if (branch_m1) {
        mpfr_neg(w, x, MPFR_RNDN);
        mpfr_log(w, w, MPFR_RNDN);
        if (mpfr_cmp_si(w, -1) > 0)
            mpfr_set_si(w, -2, MPFR_RNDN);
    } else if (mpfr_cmp_ui(x, 1u) < 0) {
        mpfr_set(w, x, MPFR_RNDN);
    } else {
        mpfr_log(w, x, MPFR_RNDN);
    }

    for (i = 0; i < NUMBER_LAMBERT_W_HALLEY_STEPS; ++i) {
        mpfr_exp(e, w, MPFR_RNDN);
        mpfr_mul(f, w, e, MPFR_RNDN);
        mpfr_sub(f, f, x, MPFR_RNDN);

        mpfr_add_ui(denom, w, 1u, MPFR_RNDN);
        mpfr_mul(denom, denom, e, MPFR_RNDN);

        mpfr_add_ui(tmp, w, 2u, MPFR_RNDN);
        mpfr_mul(tmp, tmp, f, MPFR_RNDN);
        mpfr_add_ui(e, w, 1u, MPFR_RNDN);
        mpfr_mul_2ui(e, e, 1u, MPFR_RNDN);
        mpfr_div(tmp, tmp, e, MPFR_RNDN);
        mpfr_sub(denom, denom, tmp, MPFR_RNDN);

        mpfr_div(tmp, f, denom, MPFR_RNDN);
        mpfr_sub(w, w, tmp, MPFR_RNDN);
    }

    mpfr_set(value, w, MPFR_RNDN);
    mpfr_clears(x, w, e, f, denom, tmp, (mpfr_ptr)0);
    return 0;
}

static int number_mpfr_lambert_W0_mut(mpfr_t value)
{
    return number_mpfr_lambert_w_mut(value, false);
}

static int number_mpfr_lambert_Wm1_mut(mpfr_t value)
{
    return number_mpfr_lambert_w_mut(value, true);
}

static int number_mpc_lambert_W0_mut(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rounding)
{
    return number_mpc_lambert_w(out, z, 0, rounding);
}

static int number_mpc_lambert_Wm1_mut(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rounding)
{
    return number_mpc_lambert_w(out, z, -1, rounding);
}

typedef struct {
    const number_t *angle;
    number_const_id_t value_id;
    int sign;
    int imag;
} number_angle_fastpath_t;

static int number_try_get_pure_imag(const number_t number, number_t *imag_out);
static number_t number_apply_unary_math_with_double(const number_t number, number_double_unary_fn d_fn,
                                                    number_qfloat_unary_fn qf_fn, number_qcomplex_unary_fn qc_fn,
                                                    number_mpfr_unary_mut_fn mpfr_fn,
                                                    number_mpc_complex_unary_mut_fn mpc_fn);
static number_t number_apply_unary_mpc_complex(const number_t *number, const number_unary_math_ops_t *ops);

static size_t number_log_fastpath_precision(const number_t *number)
{
    size_t precision_bits = number ? num_get_prec_bits(*number) : 0u;

    if (number && number_kind_value(number) == NUMBER_COMPLEX && precision_bits <= 1u)
        precision_bits = num_get_default_prec_bits();
    if (precision_bits == 0u)
        precision_bits = num_get_default_prec_bits();
    return precision_bits;
}

static bool number_is_plain_mpfr_value(const number_t *number)
{
    const number_vtable_t *vt = number_vt(number);

    return number_kind_value(number) == NUMBER_MPFR && (!vt || !vt->is_immortal || !vt->is_immortal(number));
}

static bool number_is_plain_inexact_value(const number_t *number)
{
    const number_vtable_t *vt = number_vt(number);

    return number && number_is_valid_value(number) && vt && !vt->exact &&
           (!vt->is_immortal || !vt->is_immortal(number));
}

static number_t number_log_imag_multiple(const number_t *number, number_const_id_t angle_id, int sign)
{
    NUM_SCOPE(scope);
    size_t precision_bits;
    number_t imag_unit;
    number_t angle;
    number_t out;

    precision_bits = number_log_fastpath_precision(number);
    imag_unit = num_const_prec(NUM_I, precision_bits);
    angle = number_const_like(number, angle_id);
    if (num_get_prec_bits(angle) != 0u)
        num_set_prec_bits(&angle, precision_bits);
    out = num_mul(imag_unit, angle);
    if (sign < 0) {
        number_t neg = num_neg(out);

        num_destroy(&out);
        out = neg;
    }
    return number_scope_result(&scope, out);
}

static int number_try_get_exact_int(const number_t number, int *out)
{
    if (!out || !num_is_integer(number) || !num_is_real(number) || !num_is_finite(number))
        return 0;
    /* Every integer within these bounds is represented exactly by double. */
    double value = num_to_double(number);
    if (value < INT_MIN || value > INT_MAX || !isfinite(value))
        return 0;
    *out = (int)value;
    return 1;
}

/* Borrow or convert an exactly integral supported representation without modifying its owner. */
bool number_get_exact_integer_mpz(const number_t number, mpz_t out)
{
    const number_private_t *impl;

    if (!out || !num_is_exact(number) || !num_is_real(number) || !num_is_integer(number))
        return false;

    impl = number_impl_const(&number);
    if (impl->kind == NUMBER_MPZ) {
        if (number_mpz_ensure(impl->value.mpz) != 0)
            return false;
        mpz_set(out, impl->value.mpz->value);
        return true;
    }
    if (impl->kind == NUMBER_MPQ) {
        if (number_mpq_ensure(impl->value.mpq) != 0 || mpz_cmp_ui(mpq_denref(impl->value.mpq->value), 1u) != 0)
            return false;
        mpz_set(out, mpq_numref(impl->value.mpq->value));
        return true;
    }
    return false;
}

static mpz_srcptr number_mpz_src_if_mpz(const number_t *number)
{
    const number_private_t *impl;

    if (!number)
        return NULL;
    impl = number_impl_const(number);
    if (impl->kind != NUMBER_MPZ || number_mpz_ensure(impl->value.mpz) != 0)
        return NULL;
    return impl->value.mpz->value;
}

/* Capture a copied exact integer in the ordinary owning representation. */
number_t number_from_mpz_value(mpz_srcptr value)
{
    number_mpz_t *out = value ? number_mpz_from_mpz(value) : NULL;

    return out ? number_take_mpz(out) : NUM_NAN;
}

static void number_assign_take_mpz(number_t *dst, number_mpz_t *value)
{
    num_destroy(dst);
    dst->storage[0] = NUMBER_MPZ;
    number_impl(dst)->value.mpz = value;
    number_scope_register_value(dst);
}

static number_t number_return_like_signed(const number_t *like, number_const_id_t id, int sign)
{
    number_t value = sign < 0 ? number_neg_const_return_like(like, id) : number_const_return_like(like, id);
    return number_with_display(value, NUM_DISPLAY_FLOATING);
}

static const number_angle_fastpath_t number_exp_quarter_turn_fastpaths[] = {{&NUM_ZERO, NUMBER_CONST_ONE, 1, 0},
                                                                            {&NUM_ZERO, NUMBER_CONST_I, 1, 0},
                                                                            {&NUM_ZERO, NUMBER_CONST_NEG_ONE, 1, 0},
                                                                            {&NUM_ZERO, NUMBER_CONST_I, -1, 0}};

static int number_exp_quarter_turn(const number_t *number, number_t *out)
{
    number_t real;
    number_t imag;
    number_t ratio;
    int quarter_turns;
    int mod4;
    double ratio_d;

    if (num_is_real(*number))
        return 0;

    real = num_real_part(*number);
    if (!num_is_zero(real)) {
        num_destroy(&real);
        return 0;
    }

    imag = num_imag_part(*number);
    ratio = num_div(imag, NUM_PI_2);
    num_destroy(&real);
    num_destroy(&imag);

    if (!number_try_get_exact_int(ratio, &quarter_turns)) {
        ratio_d = num_to_double(ratio);
        if (!isfinite(ratio_d) || ratio_d < (double)INT_MIN || ratio_d > (double)INT_MAX) {
            num_destroy(&ratio);
            return 0;
        }
        double nearest = round(ratio_d);
        if (fabs(ratio_d - nearest) > 1e-12) {
            num_destroy(&ratio);
            return 0;
        }
        quarter_turns = (int)lround(ratio_d);
    }
    num_destroy(&ratio);

    mod4 = quarter_turns % 4;
    if (mod4 < 0)
        mod4 += 4;

    *out = number_return_like_signed(number, number_exp_quarter_turn_fastpaths[mod4].value_id,
                                     number_exp_quarter_turn_fastpaths[mod4].sign);
    return 1;
}

static number_t number_exp_backend(const number_t *number)
{
    const number_vtable_t *vt;
    number_t *promoted = NULL;
    number_t *result = NULL;

    vt = number_vt(number);
    if (!vt)
        return number_invalid();
    if (vt->exp_same)
        return number_take(vt->exp_same(number));

    promoted = number_coerce(number, NUMBER_MPFR);
    vt = number_vt(promoted);
    if (!vt || !vt->exp_same)
        goto done;
    result = vt->exp_same(promoted);
done:
    number_box_free(promoted);
    return number_take(result);
}

static number_t number_log_backend(const number_t *number)
{
    const number_vtable_t *vt;
    number_t *promoted = NULL;
    number_t *result = NULL;

    vt = number_vt(number);
    if (!vt)
        return number_invalid();
    if (vt->log_same)
        return number_take(vt->log_same(number));

    promoted = number_coerce(number, NUMBER_MPFR);
    vt = number_vt(promoted);
    if (!vt || !vt->log_same)
        goto done;
    result = vt->log_same(promoted);
done:
    number_box_free(promoted);
    return number_take(result);
}

static number_t number_apply_binary_same_mpfr(const number_t *a, const number_t *b, number_mpfr_binary_mut_fn fn)
{
    number_mpfr_t *copy;
    number_t *wrapped;

    if (!a || !b || !fn || number_kind_value(a) != NUMBER_MPFR || number_kind_value(b) != NUMBER_MPFR)
        return number_invalid();

    copy = number_mpfr_clone(number_impl_const(a)->value.mpfr);
    if (!copy || number_mpfr_ensure(copy, num_get_prec_bits(*a)) != 0 ||
        number_mpfr_ensure(number_impl_const(b)->value.mpfr, num_get_prec_bits(*b)) != 0 ||
        fn(copy->value, number_impl_const(b)->value.mpfr->value) != 0) {
        number_mpfr_free(copy);
        return number_invalid();
    }

    wrapped = number_wrap_mpfr(copy);
    return wrapped ? number_take(wrapped) : number_invalid();
}

static number_t number_take_mpc_complex_result(mpc_srcptr value, size_t precision_bits)
{
    number_t *wrapped;

    if (!value)
        return number_invalid();
    wrapped = number_wrap_complex_mpc(value, precision_bits);
    return wrapped ? number_take(wrapped) : number_invalid();
}

static number_t number_apply_complex_mpc_unary_direct(const number_t *number, number_mpc_complex_unary_mut_fn fn)
{
    const complex_t *value;
    size_t precision_bits;
    mpc_t in;
    mpc_t out;
    number_t result = number_invalid();

    if (!number || !fn || number_kind_value(number) != NUMBER_COMPLEX)
        return number_invalid();

    value = number_impl_const(number)->value.cx;
    if (!value)
        return number_invalid();

    precision_bits = num_get_prec_bits(*number);
    if (precision_bits == 0u)
        precision_bits = num_get_default_prec_bits();

    mpc_init2(in, (mpfr_prec_t)precision_bits);
    mpc_init2(out, (mpfr_prec_t)precision_bits);
    if (number_complex_get_mpc(in, value, precision_bits) == 0) {
        (void)fn(out, in, MPC_RNDNN);
        result = number_take_mpc_complex_result(out, precision_bits);
    }
    mpc_clear(out);
    mpc_clear(in);
    return result;
}

static number_t number_apply_nonreal_complex_unary_or_dispatch(const number_t number, number_double_unary_fn d_fn,
                                                               number_qfloat_unary_fn qf_fn,
                                                               number_qcomplex_unary_fn qc_fn,
                                                               number_mpfr_unary_mut_fn mpfr_fn,
                                                               number_mpc_complex_unary_mut_fn mpc_fn)
{
    if (number_kind_value(&number) == NUMBER_COMPLEX && !num_is_real(number) && mpc_fn)
        return number_apply_complex_mpc_unary_direct(&number, mpc_fn);
    return number_apply_unary_math_with_double(number, d_fn, qf_fn, qc_fn, mpfr_fn, mpc_fn);
}

static number_t number_apply_qcomplex_unary(const number_t number, number_qcomplex_unary_fn fn)
{
    const number_unary_math_ops_t ops = {.qreal = NULL, .qcomplex = fn, .mpfr = NULL, .mpc_complex = NULL};

    return number_apply_unary_mpc_complex(&number, &ops);
}

static bool number_lambert_W0_requires_complex(const number_t *number)
{
    return number && num_is_real(*number) && num_lt(*number, NUM_NEG_INV_E);
}

static bool number_lambert_Wm1_requires_complex(const number_t *number)
{
    return number && num_is_real(*number) && (num_lt(*number, NUM_NEG_INV_E) || num_ge(*number, NUM_ZERO));
}

typedef number_t (*number_unary_math_apply_fn)(const number_t *number, const number_unary_math_ops_t *ops);
typedef number_t (*number_binary_math_apply_fn)(const number_t *a, const number_t *b, number_kind_t target_kind,
                                                const number_binary_math_ops_t *ops);
typedef number_t (*number_ternary_math_apply_fn)(const number_t *x, const number_t *a, const number_t *b,
                                                 number_kind_t target_kind, const number_ternary_math_ops_t *ops);

static number_t number_apply_unary_qreal(const number_t *number, const number_unary_math_ops_t *ops)
{
    return ops && ops->qreal && number ? num_create_from_qfloat(ops->qreal(number_value_to_qfloat(number)))
                                       : number_invalid();
}

static number_t number_apply_unary_qcomplex(const number_t *number, const number_unary_math_ops_t *ops)
{
    return ops && ops->qcomplex && number ? num_create_from_qcomplex(ops->qcomplex(number_value_to_qcomplex(number)))
                                          : number_invalid();
}

static number_t number_apply_unary_mpfr_bridge(const number_t *number, const number_unary_math_ops_t *ops)
{
    number_t *promoted = NULL;
    number_mpfr_t *copy = NULL;

    if (!ops || !ops->mpfr || !number)
        return number_invalid();
    if (number_kind_value(number) == NUMBER_MPFR) {
        copy = number_mpfr_clone(number_impl_const(number)->value.mpfr);
        if (!copy || number_mpfr_ensure(copy, num_get_prec_bits(*number)) != 0 || ops->mpfr(copy->value) != 0) {
            number_mpfr_free(copy);
            return number_invalid();
        }
        promoted = number_wrap_mpfr(copy);
        return promoted ? number_take(promoted) : number_invalid();
    }
    promoted = number_coerce(number, NUMBER_MPFR);
    if (!promoted || number_mpfr_ensure(number_impl(promoted)->value.mpfr, num_get_prec_bits(*promoted)) != 0 ||
        ops->mpfr(number_impl(promoted)->value.mpfr->value) != 0) {
        number_box_free(promoted);
        return number_invalid();
    }
    return number_take(promoted);
}

static number_t number_apply_unary_mpc_complex(const number_t *number, const number_unary_math_ops_t *ops)
{
    number_t *promoted = NULL;
    size_t precision_bits;
    mpc_t in;
    mpc_t out;
    number_t result = number_invalid();

    if (!ops || !number)
        return number_invalid();
    if (!ops->mpc_complex)
        return ops->qcomplex ? num_create_from_qcomplex(ops->qcomplex(number_value_to_qcomplex(number)))
                             : number_invalid();
    promoted = number_coerce(number, NUMBER_COMPLEX);
    if (!promoted)
        return number_invalid();
    precision_bits = num_get_prec_bits(*promoted);
    if (precision_bits == 0u)
        precision_bits = num_get_default_prec_bits();
    mpc_init2(in, (mpfr_prec_t)precision_bits);
    mpc_init2(out, (mpfr_prec_t)precision_bits);
    if (number_complex_get_mpc(in, number_impl_const(promoted)->value.cx, precision_bits) == 0) {
        (void)ops->mpc_complex(out, in, MPC_RNDNN);
        result = number_take_mpc_complex_result(out, precision_bits);
    }
    mpc_clear(out);
    mpc_clear(in);
    number_box_free(promoted);
    return result;
}

static number_t number_apply_binary_qreal(const number_t *a, const number_t *b, number_kind_t target_kind,
                                          const number_binary_math_ops_t *ops)
{
    (void)target_kind;
    return ops && ops->qreal && a && b
               ? num_create_from_qfloat(ops->qreal(number_value_to_qfloat(a), number_value_to_qfloat(b)))
               : number_invalid();
}

static number_t number_apply_binary_qcomplex(const number_t *a, const number_t *b, number_kind_t target_kind,
                                             const number_binary_math_ops_t *ops)
{
    (void)target_kind;
    return ops && ops->qcomplex && a && b
               ? num_create_from_qcomplex(ops->qcomplex(number_value_to_qcomplex(a), number_value_to_qcomplex(b)))
               : number_invalid();
}

static number_t number_apply_binary_mpfr_bridge(const number_t *a, const number_t *b, number_kind_t target_kind,
                                                const number_binary_math_ops_t *ops)
{
    number_t *lhs = NULL;
    number_t *rhs = NULL;
    size_t precision_bits;

    if (!ops || !ops->mpfr || !a || !b)
        return number_invalid();
    lhs = number_coerce(a, target_kind);
    rhs = number_coerce(b, target_kind);
    precision_bits = lhs ? num_get_prec_bits(*lhs) : 0u;
    if (rhs && num_get_prec_bits(*rhs) > precision_bits) precision_bits = num_get_prec_bits(*rhs);
    if (!lhs || !rhs || number_mpfr_ensure(number_impl(lhs)->value.mpfr, precision_bits) != 0 ||
        number_mpfr_ensure(number_impl(rhs)->value.mpfr, precision_bits) != 0 ||
        ops->mpfr(number_impl(lhs)->value.mpfr->value, number_impl_const(rhs)->value.mpfr->value) != 0) {
        number_box_free(lhs);
        number_box_free(rhs);
        return number_invalid();
    }
    number_box_free(rhs);
    return number_take(lhs);
}

static number_t number_apply_binary_mpc_complex(const number_t *a, const number_t *b, number_kind_t target_kind,
                                                const number_binary_math_ops_t *ops)
{
    number_t *lhs = NULL;
    number_t *rhs = NULL;
    size_t precision_bits;
    mpc_t lhs_value;
    mpc_t rhs_value;
    mpc_t out_value;
    number_t result = number_invalid();

    if (!ops || !a || !b)
        return number_invalid();
    if (!ops->mpc_complex)
        return ops->qcomplex
                   ? num_create_from_qcomplex(ops->qcomplex(number_value_to_qcomplex(a), number_value_to_qcomplex(b)))
                   : number_invalid();
    (void)target_kind;
    lhs = number_coerce(a, NUMBER_COMPLEX);
    rhs = number_coerce(b, NUMBER_COMPLEX);
    if (!lhs || !rhs)
        goto fail;
    precision_bits = num_get_prec_bits(*lhs);
    if (num_get_prec_bits(*rhs) > precision_bits)
        precision_bits = num_get_prec_bits(*rhs);
    if (precision_bits == 0u)
        precision_bits = num_get_default_prec_bits();
    mpc_init2(lhs_value, (mpfr_prec_t)precision_bits);
    mpc_init2(rhs_value, (mpfr_prec_t)precision_bits);
    mpc_init2(out_value, (mpfr_prec_t)precision_bits);
    if (number_complex_get_mpc(lhs_value, number_impl_const(lhs)->value.cx, precision_bits) == 0 &&
        number_complex_get_mpc(rhs_value, number_impl_const(rhs)->value.cx, precision_bits) == 0) {
        (void)ops->mpc_complex(out_value, lhs_value, rhs_value, MPC_RNDNN);
        result = number_take_mpc_complex_result(out_value, precision_bits);
    }
    mpc_clear(out_value);
    mpc_clear(rhs_value);
    mpc_clear(lhs_value);
    number_box_free(rhs);
    number_box_free(lhs);
    return result;

fail:
    number_box_free(lhs);
    number_box_free(rhs);
    return number_invalid();
}

static number_t number_apply_ternary_qreal(const number_t *x, const number_t *a, const number_t *b,
                                           number_kind_t target_kind, const number_ternary_math_ops_t *ops)
{
    (void)target_kind;
    return ops && ops->qreal && x && a && b
               ? num_create_from_qfloat(
                     ops->qreal(number_value_to_qfloat(x), number_value_to_qfloat(a), number_value_to_qfloat(b)))
               : number_invalid();
}

static number_t number_apply_ternary_qcomplex(const number_t *x, const number_t *a, const number_t *b,
                                              number_kind_t target_kind, const number_ternary_math_ops_t *ops)
{
    (void)target_kind;
    return ops && ops->qcomplex && x && a && b
               ? num_create_from_qcomplex(ops->qcomplex(number_value_to_qcomplex(x), number_value_to_qcomplex(a),
                                                        number_value_to_qcomplex(b)))
               : number_invalid();
}

static number_t number_apply_ternary_mpfr_bridge(const number_t *x, const number_t *a, const number_t *b,
                                                 number_kind_t target_kind, const number_ternary_math_ops_t *ops)
{
    number_t *nx = NULL;
    number_t *na = NULL;
    number_t *nb = NULL;

    if (!ops || !ops->mpfr || !x || !a || !b)
        return number_invalid();
    nx = number_coerce(x, target_kind);
    na = number_coerce(a, target_kind);
    nb = number_coerce(b, target_kind);
    if (!nx || !na || !nb || number_mpfr_ensure(number_impl(nx)->value.mpfr, num_get_prec_bits(*nx)) != 0 ||
        number_mpfr_ensure(number_impl_const(na)->value.mpfr, num_get_prec_bits(*na)) != 0 ||
        number_mpfr_ensure(number_impl_const(nb)->value.mpfr, num_get_prec_bits(*nb)) != 0 ||
        ops->mpfr(number_impl(nx)->value.mpfr->value, number_impl_const(na)->value.mpfr->value,
                  number_impl_const(nb)->value.mpfr->value) != 0) {
        number_box_free(nx);
        number_box_free(na);
        number_box_free(nb);
        return number_invalid();
    }
    number_box_free(na);
    number_box_free(nb);
    return number_take(nx);
}

static number_t number_apply_ternary_mpc_complex(const number_t *x, const number_t *a, const number_t *b,
                                                 number_kind_t target_kind, const number_ternary_math_ops_t *ops)
{
    number_t *nx = NULL;
    number_t *na = NULL;
    number_t *nb = NULL;
    size_t precision_bits;
    mpc_t x_value;
    mpc_t a_value;
    mpc_t b_value;
    mpc_t out_value;
    number_t result = number_invalid();

    if (!ops || !x || !a || !b)
        return number_invalid();
    if (!ops->mpc_complex)
        return ops->qcomplex
                   ? num_create_from_qcomplex(ops->qcomplex(number_value_to_qcomplex(x), number_value_to_qcomplex(a),
                                                            number_value_to_qcomplex(b)))
                   : number_invalid();
    (void)target_kind;
    nx = number_coerce(x, NUMBER_COMPLEX);
    na = number_coerce(a, NUMBER_COMPLEX);
    nb = number_coerce(b, NUMBER_COMPLEX);
    if (!nx || !na || !nb)
        goto fail;
    precision_bits = num_get_prec_bits(*nx);
    if (num_get_prec_bits(*na) > precision_bits)
        precision_bits = num_get_prec_bits(*na);
    if (num_get_prec_bits(*nb) > precision_bits)
        precision_bits = num_get_prec_bits(*nb);
    if (precision_bits == 0u)
        precision_bits = num_get_default_prec_bits();
    mpc_init2(x_value, (mpfr_prec_t)precision_bits);
    mpc_init2(a_value, (mpfr_prec_t)precision_bits);
    mpc_init2(b_value, (mpfr_prec_t)precision_bits);
    mpc_init2(out_value, (mpfr_prec_t)precision_bits);
    if (number_complex_get_mpc(x_value, number_impl_const(nx)->value.cx, precision_bits) == 0 &&
        number_complex_get_mpc(a_value, number_impl_const(na)->value.cx, precision_bits) == 0 &&
        number_complex_get_mpc(b_value, number_impl_const(nb)->value.cx, precision_bits) == 0) {
        (void)ops->mpc_complex(out_value, x_value, a_value, b_value, MPC_RNDNN);
        result = number_take_mpc_complex_result(out_value, precision_bits);
    }
    mpc_clear(out_value);
    mpc_clear(b_value);
    mpc_clear(a_value);
    mpc_clear(x_value);
    number_box_free(na);
    number_box_free(nb);
    number_box_free(nx);
    return result;

fail:
    number_box_free(nx);
    number_box_free(na);
    number_box_free(nb);
    return number_invalid();
}

static number_t number_apply_unary_math(const number_t number, number_qfloat_unary_fn qf_fn,
                                        number_qcomplex_unary_fn qc_fn, number_mpfr_unary_mut_fn mpfr_fn,
                                        number_mpc_complex_unary_mut_fn mpc_fn)
{
    static const number_unary_math_apply_fn dispatch[] = {[NUMBER_MATH_INVALID] = NULL,
                                                          [NUMBER_MATH_QREAL] = number_apply_unary_qreal,
                                                          [NUMBER_MATH_QCOMPLEX] = number_apply_unary_qcomplex,
                                                          [NUMBER_MATH_MPFR] = number_apply_unary_mpfr_bridge,
                                                          [NUMBER_MATH_COMPLEX] = number_apply_unary_mpc_complex};
    const number_unary_math_ops_t ops = {.result_display = NUM_DISPLAY_FLOATING, .qreal = qf_fn,
                                       .qcomplex = qc_fn, .mpfr = mpfr_fn, .mpc_complex = mpc_fn};
    number_math_family_t family = number_math_family_value(&number);

    number_t result = (unsigned)family <= NUMBER_MATH_COMPLEX && dispatch[family] ? dispatch[family](&number, &ops) :
                                                                                 number_invalid();
    return number_with_display(result, ops.result_display);
}

static number_t number_apply_unary_math_with_double(const number_t number, number_double_unary_fn d_fn,
                                                    number_qfloat_unary_fn qf_fn, number_qcomplex_unary_fn qc_fn,
                                                    number_mpfr_unary_mut_fn mpfr_fn,
                                                    number_mpc_complex_unary_mut_fn mpc_fn)
{
    return number_is_valid_value(&number) && number_kind_value(&number) == NUMBER_DOUBLE && d_fn
               ? num_create_from_double(d_fn(number_impl_const(&number)->value.d))
               : number_apply_unary_math(number, qf_fn, qc_fn, mpfr_fn, mpc_fn);
}

static number_t number_apply_binary_math(const number_t a, const number_t b, number_qfloat_binary_fn qf_fn,
                                         number_qcomplex_binary_fn qc_fn, number_mpfr_binary_mut_fn mpfr_fn,
                                         number_mpc_complex_binary_mut_fn mpc_fn)
{
    static const number_binary_math_apply_fn dispatch[] = {[NUMBER_MATH_INVALID] = NULL,
                                                           [NUMBER_MATH_QREAL] = number_apply_binary_qreal,
                                                           [NUMBER_MATH_QCOMPLEX] = number_apply_binary_qcomplex,
                                                           [NUMBER_MATH_MPFR] = number_apply_binary_mpfr_bridge,
                                                           [NUMBER_MATH_COMPLEX] = number_apply_binary_mpc_complex};
    const number_binary_math_ops_t ops = {.result_display = NUM_DISPLAY_FLOATING, .qreal = qf_fn,
                                        .qcomplex = qc_fn, .mpfr = mpfr_fn, .mpc_complex = mpc_fn};
    number_math_family_t family = number_math_family_binary(number_math_family_value(&a), number_math_family_value(&b));
    number_kind_t target_kind = number_math_family_target_kind(family);

    number_t result = (unsigned)family <= NUMBER_MATH_COMPLEX && dispatch[family] ? dispatch[family](&a, &b, target_kind, &ops) :
                                                                                 number_invalid();
    return number_with_display(result, ops.result_display);
}

static number_t number_apply_binary_math_with_double(const number_t a, const number_t b, number_double_binary_fn d_fn,
                                                     number_qfloat_binary_fn qf_fn, number_qcomplex_binary_fn qc_fn,
                                                     number_mpfr_binary_mut_fn mpfr_fn,
                                                     number_mpc_complex_binary_mut_fn mpc_fn)
{
    return number_is_valid_value(&a) && number_is_valid_value(&b) && number_kind_value(&a) == NUMBER_DOUBLE &&
                   number_kind_value(&b) == NUMBER_DOUBLE && d_fn
               ? num_create_from_double(d_fn(number_impl_const(&a)->value.d, number_impl_const(&b)->value.d))
               : number_apply_binary_math(a, b, qf_fn, qc_fn, mpfr_fn, mpc_fn);
}

static number_t number_apply_root_unary(number_t y, number_double_unary_fn fast,
                                        number_qfloat_unary_fn qf, number_qcomplex_unary_fn qc,
                                        number_mpfr_unary_mut_fn mpfr, number_mpc_complex_unary_mut_fn mpc)
{
    NUM_SCOPE(scope);
    /* Keep rounded stationary endpoints at the original complex-double precision. */
    number_t argument = number_kind_value(&y) == NUMBER_CDOUBLE ? num_as_complex_prec(y, 53) : y;
    number_t value = number_apply_nonreal_complex_unary_or_dispatch(argument, fast, qf, qc, mpfr, mpc);
    return number_scope_result(&scope, number_math_result_like(value, y));
}

static number_t number_apply_root_binary(number_t y, number_t parameter, number_double_binary_fn fast,
                                         number_qfloat_binary_fn qf, number_qcomplex_binary_fn qc,
                                         number_mpfr_binary_mut_fn mpfr, number_mpc_complex_binary_mut_fn mpc)
{
    NUM_SCOPE(scope);
    number_t value = number_apply_binary_math_with_double(y, parameter, fast, qf, qc, mpfr, mpc);
    return number_scope_result(&scope, number_math_result_like(value, y));
}

static number_t number_apply_ternary_math(const number_t x, const number_t a, const number_t b,
                                          number_qfloat_ternary_fn qf_fn, number_qcomplex_ternary_fn qc_fn,
                                          number_mpfr_ternary_mut_fn mpfr_fn, number_mpc_complex_ternary_mut_fn mpc_fn)
{
    static const number_ternary_math_apply_fn dispatch[] = {[NUMBER_MATH_INVALID] = NULL,
                                                            [NUMBER_MATH_QREAL] = number_apply_ternary_qreal,
                                                            [NUMBER_MATH_QCOMPLEX] = number_apply_ternary_qcomplex,
                                                            [NUMBER_MATH_MPFR] = number_apply_ternary_mpfr_bridge,
                                                            [NUMBER_MATH_COMPLEX] = number_apply_ternary_mpc_complex};
    const number_ternary_math_ops_t ops = {.result_display = NUM_DISPLAY_FLOATING, .qreal = qf_fn,
                                         .qcomplex = qc_fn, .mpfr = mpfr_fn, .mpc_complex = mpc_fn};
    number_math_family_t family = number_math_family_binary(number_math_family_value(&x), number_math_family_value(&a));
    number_kind_t target_kind;

    family = number_math_family_binary(family, number_math_family_value(&b));
    target_kind = number_math_family_target_kind(family);
    number_t result = number_invalid();
    if ((unsigned)family <= NUMBER_MATH_COMPLEX && dispatch[family])
        result = dispatch[family](&x, &a, &b, target_kind, &ops);
    return number_with_display(result, ops.result_display);
}

static number_t number_apply_ternary_math_with_double(const number_t x, const number_t a, const number_t b,
                                                      number_double_ternary_fn d_fn, number_qfloat_ternary_fn qf_fn,
                                                      number_qcomplex_ternary_fn qc_fn,
                                                      number_mpfr_ternary_mut_fn mpfr_fn,
                                                      number_mpc_complex_ternary_mut_fn mpc_fn)
{
    return number_is_valid_value(&x) && number_is_valid_value(&a) && number_is_valid_value(&b) &&
                   number_kind_value(&x) == NUMBER_DOUBLE && number_kind_value(&a) == NUMBER_DOUBLE &&
                   number_kind_value(&b) == NUMBER_DOUBLE && d_fn
               ? num_create_from_double(d_fn(number_impl_const(&x)->value.d, number_impl_const(&a)->value.d,
                                             number_impl_const(&b)->value.d))
               : number_apply_ternary_math(x, a, b, qf_fn, qc_fn, mpfr_fn, mpc_fn);
}

number_t num_exp(const number_t number)
{
    number_t root;
    number_t root2;
    number_t out;

    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, cexp);
    if (number_is_plain_inexact_value(&number))
        return number_exp_backend(&number);

    if (!num_is_real(number)) {
        if (number_exp_quarter_turn(&number, &out))
            return out;
        return number_exp_backend(&number);
    }

    if (num_eq(number, NUM_ZERO))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_ONE), NUM_DISPLAY_FLOATING);
    if (num_eq(number, NUM_ONE))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_E), NUM_DISPLAY_FLOATING);
    if (num_eq(number, NUM_NEG_ONE))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_INV_E), NUM_DISPLAY_FLOATING);
    if (num_eq(number, NUM_HALF)) {
        number_t e = number_const_like(&number, NUMBER_CONST_E);
        number_t out = num_sqrt(e);

        num_destroy(&e);
        return out;
    }
    if (num_eq(number, NUM_QUARTER)) {
        number_t out;
        number_t e = number_const_like(&number, NUMBER_CONST_E);
        root = num_sqrt(e);
        num_destroy(&e);
        out = num_sqrt(root);
        num_destroy(&root);
        return out;
    }
    if (num_eq(number, NUM_ONE_EIGHTH)) {
        number_t out;
        number_t e = number_const_like(&number, NUMBER_CONST_E);
        root = num_sqrt(e);
        num_destroy(&e);
        root2 = num_sqrt(root);
        out = num_sqrt(root2);
        num_destroy(&root);
        num_destroy(&root2);
        return out;
    }
    return number_exp_backend(&number);
}

number_t num_log(const number_t number)
{
    number_kind_t kind = number_kind_value(&number);
    number_t imag;
    number_t neg_i;
    double d;
    qfloat_t qf;

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return d < 0.0 ? number_double_cdouble_unary(d, clog) : num_create_from_double(log(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, clog);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf, QF_ZERO) ? number_qfloat_qcomplex_unary(qf, qc_log) : num_create_from_qfloat(qf_log(qf));
    }
    if (number_is_plain_inexact_value(&number) && (!num_is_real(number) || !num_lt(number, NUM_ZERO)))
        return number_log_backend(&number);

    if (!num_is_real(number)) {
        if (number_try_get_pure_imag(number, &imag)) {
            if (num_eq(imag, NUM_ONE)) {
                num_destroy(&imag);
                return number_log_imag_multiple(&number, NUMBER_CONST_PI_2, 1);
            }
            if (num_eq(imag, NUM_NEG_ONE)) {
                num_destroy(&imag);
                return number_log_imag_multiple(&number, NUMBER_CONST_PI_2, -1);
            }
            num_destroy(&imag);
        }
        return number_log_backend(&number);
    }

    if (num_eq(number, NUM_ONE))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_ZERO), NUM_DISPLAY_FLOATING);
    if (num_eq(number, NUM_E))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_ONE), NUM_DISPLAY_FLOATING);
    if (num_eq(number, NUM_INV_E))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_NEG_ONE), NUM_DISPLAY_FLOATING);
    if (num_eq(number, NUM_TWO))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_LN2), NUM_DISPLAY_FLOATING);
    if (num_eq(number, NUM_HALF))
        return number_with_display(number_neg_const_return_like(&number, NUMBER_CONST_LN2), NUM_DISPLAY_FLOATING);
    if (num_eq(number, NUM_I))
        return number_log_imag_multiple(&number, NUMBER_CONST_PI_2, 1);
    if (num_eq(number, NUM_NEG_ONE))
        return number_log_imag_multiple(&number, NUMBER_CONST_PI, 1);
    neg_i = number_neg_const_return_like(&number, NUMBER_CONST_I);
    if (num_eq(number, neg_i)) {
        num_destroy(&neg_i);
        return number_log_imag_multiple(&number, NUMBER_CONST_PI_2, -1);
    }
    num_destroy(&neg_i);
    if (num_lt(number, NUM_ZERO))
        return number_apply_qcomplex_unary(number, qc_log);

    return number_log_backend(&number);
}

/* Provide the conventional ln shorthand for the principal natural logarithm. */
number_t num_ln(const number_t number)
{
    return num_log(number);
}

number_t num_log10(const number_t number)
{
    number_kind_t kind = number_kind_value(&number);
    number_t log_value;
    number_t ln10;
    number_t out;
    double d;
    qfloat_t qf;

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return d < 0.0 ? number_double_cdouble_unary(d, number_cdouble_log10) : num_create_from_double(log10(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, number_cdouble_log10);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf, QF_ZERO) ? number_qfloat_qcomplex_unary(qf, qc_log10) : num_create_from_qfloat(qf_log10(qf));
    }
    if (num_is_real(number) && num_lt(number, NUM_ZERO)) {
        log_value = num_log(number);
        ln10 = number_const_like(&number, NUMBER_CONST_LN10);
        out = num_div(log_value, ln10);
        num_destroy(&ln10);
        num_destroy(&log_value);
        return out;
    }
    return number_apply_unary_math_with_double(number, log10, qf_log10, qc_log10, number_mpfr_log10_mut, mpc_log10);
}

/* Provide the conventional lg shorthand for the principal common logarithm. */
number_t num_lg(const number_t number)
{
    return num_log10(number);
}

number_t num_sqrt(const number_t number)
{
    const number_vtable_t *vt;
    number_t *promoted = NULL;
    number_t *result = NULL;
    number_kind_t kind = number_impl_const(&number)->kind;
    double d;
    qfloat_t qf;

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return d < 0.0 ? number_double_cdouble_unary(d, csqrt) : num_create_from_double(sqrt(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, csqrt);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf, QF_ZERO) ? number_qfloat_qcomplex_unary(qf, qc_sqrt) : num_create_from_qfloat(qf_sqrt(qf));
    }
    if (kind == NUMBER_QCOMPLEX)
        return num_create_from_qcomplex(qc_sqrt(number_impl_const(&number)->value.qc));
    if ((kind == NUMBER_MPZ || kind == NUMBER_MPQ || kind == NUMBER_MPFR) && num_get_sign(number) < 0) {
        number_t positive = num_neg(number);
        number_t real = num_create_from_long(0);
        number_t imag = num_sqrt(positive);

        num_destroy(&positive);
        return number_take(number_wrap_complex_parts(real, imag));
    }
    vt = number_vt(&number);
    if (!vt)
        return number_invalid();
    if (vt->sqrt_same)
        return number_take(vt->sqrt_same(&number));

    promoted = number_coerce(&number, NUMBER_MPFR);
    vt = number_vt(promoted);
    if (!vt || !vt->sqrt_same)
        goto done;
    result = vt->sqrt_same(promoted);
done:
    number_box_free(promoted);
    return number_take(result);
}

/* Return the single principal root for an integer order greater than one. */
number_t num_root(const number_t number, const number_t order)
{
    number_t exponent;
    number_t order_value;
    number_t result;
    int order_int;

    if (!number_is_valid_value(&number) || !number_try_get_exact_int(order, &order_int) || order_int <= 1)
        return number_invalid();
    if (order_int == 2)
        return num_sqrt(number);

    order_value = num_create_from_long(order_int);
    exponent = num_div(NUM_ONE, order_value);
    num_destroy(&order_value);
    result = num_pow(number, exponent);
    num_destroy(&exponent);
    return result;
}

/* Return the single principal cube root. */
number_t num_cubrt(const number_t number)
{
    number_t three = num_create_from_long(3);
    number_t result = num_root(number, three);

    num_destroy(&three);
    return result;
}

static number_t number_pow_value(const number_t base, const number_t exponent)
{
    number_t half;
    number_t quarter;
    number_t eighth;
    number_t root;
    double bd;
    double ed;
    double rd;
    qfloat_t bqf;
    qfloat_t eqf;
    qfloat_t rqf;
    int exp_int;

    if (!number_is_valid_value(&base) || !number_is_valid_value(&exponent))
        return number_invalid();
    if (number_kind_value(&base) == NUMBER_DOUBLE && number_kind_value(&exponent) == NUMBER_DOUBLE) {
        bd = number_impl_const(&base)->value.d;
        ed = number_impl_const(&exponent)->value.d;
        rd = pow(bd, ed);
        return isnan(rd) && bd < 0.0 && isfinite(bd) && isfinite(ed) ? number_double_cdouble_binary(bd, ed, cpow)
                                                                     : num_create_from_double(rd);
    }
    if (number_kind_value(&base) == NUMBER_CDOUBLE && number_kind_value(&exponent) == NUMBER_CDOUBLE)
        return number_apply_cdouble_binary(base, exponent, cpow);
    if (number_kind_value(&base) == NUMBER_QFLOAT && number_kind_value(&exponent) == NUMBER_QFLOAT) {
        bqf = number_impl_const(&base)->value.qf;
        eqf = number_impl_const(&exponent)->value.qf;
        rqf = qf_pow(bqf, eqf);
        return qf_isnan(rqf) && qf_lt(bqf, QF_ZERO) ? number_qfloat_qcomplex_binary(bqf, eqf, qc_pow)
                                                    : num_create_from_qfloat(rqf);
    }
    if (number_is_plain_inexact_value(&base) && number_is_plain_inexact_value(&exponent) &&
        (!num_is_real(base) || !num_lt(base, NUM_ZERO)))
        return number_apply_binary_math(base, exponent, qf_pow, qc_pow, number_mpfr_pow_mut, mpc_pow);

    if (num_eq(exponent, NUM_ZERO))
        return number_const_return_like(&base, NUMBER_CONST_ONE);
    if (num_eq(exponent, NUM_ONE))
        return num_clone(base);
    if (num_eq(exponent, NUM_NEG_ONE))
        return num_inv(base);
    if (num_eq(exponent, NUM_TWO))
        return num_sqr(base);

    half = NUM_HALF;
    if (num_eq(exponent, half))
        return num_sqrt(base);
    quarter = NUM_QUARTER;
    if (num_eq(exponent, quarter)) {
        number_t result;
        root = num_sqrt(base);
        result = num_sqrt(root);
        num_destroy(&root);
        return result;
    }
    eighth = NUM_ONE_EIGHTH;
    if (num_eq(exponent, eighth)) {
        number_t root2;
        number_t result;
        root = num_sqrt(base);
        root2 = num_sqrt(root);
        result = num_sqrt(root2);
        num_destroy(&root);
        num_destroy(&root2);
        return result;
    }

    if (number_try_get_exact_int(exponent, &exp_int))
        return num_pow_int(base, exp_int);

    if (num_is_real(base) && num_lt(base, NUM_ZERO)) {
        const number_binary_math_ops_t ops = {
            .qreal = NULL,
            .qcomplex = qc_pow,
            .mpfr = NULL,
            .mpc_complex = mpc_pow,
        };

        return number_apply_binary_mpc_complex(&base, &exponent, NUMBER_COMPLEX, &ops);
    }

    return number_apply_binary_math(base, exponent, qf_pow, qc_pow, number_mpfr_pow_mut, mpc_pow);
}

/* Arithmetic powers inherit a floating category from either operand without changing exact storage. */
number_t num_pow(const number_t base, const number_t exponent)
{
    number_t value = number_pow_value(base, exponent);
    return number_with_display(value, number_binary_display(base, exponent, number_arithmetic_display));
}

static number_t number_pow_integer_value(const number_t base, int exponent)
{
    const number_vtable_t *vt = number_vt(&base);
    number_t magnitude;
    number_t result;
    number_t expnum;

    if (!number_is_valid_value(&base))
        return number_invalid();
    if (exponent == 1)
        return num_clone(base);
    if (exponent < 0) {
        if (exponent == INT_MIN) {
            number_t almost = num_pow_int(base, INT_MAX);

            magnitude = num_mul(almost, base);
            num_destroy(&almost);
        } else {
            magnitude = num_pow_int(base, -exponent);
        }
        result = num_inv(magnitude);
        num_destroy(&magnitude);
        return result;
    }
    if (vt && vt->pow_int)
        return number_take(vt->pow_int(&base, exponent));

    expnum = num_create_from_long(exponent);
    result = number_apply_binary_math(base, expnum, qf_pow, qc_pow, number_mpfr_pow_mut, mpc_pow);
    num_destroy(&expnum);
    return result;
}

/* Integer exponents retain their base's floating policy even when an exact fast path applies. */
number_t num_pow_int(const number_t base, int exponent)
{
    return number_with_display(number_pow_integer_value(base, exponent), number_impl_const(&base)->display);
}

number_t num_ldexp(const number_t number, int exponent2)
{
    const number_vtable_t *vt = number_vt(&number);
    number_t two;
    number_t scale;
    number_t result;

    if (!number_is_valid_value(&number))
        return number_invalid();
    if (vt && vt->ldexp_value)
        return number_take(vt->ldexp_value(&number, exponent2));

    two = num_create_from_long(2);
    scale = num_pow_int(two, exponent2);
    result = num_mul(number, scale);
    num_destroy(&two);
    num_destroy(&scale);
    return result;
}

/* Square exact values without promoting them to floating-point arithmetic. */
number_t num_sqr(const number_t number)
{
    number_kind_t kind = number_impl_const(&number)->kind;

    if (kind == NUMBER_DOUBLE)
        return num_create_from_double(number_impl_const(&number)->value.d * number_impl_const(&number)->value.d);
    if (kind == NUMBER_QFLOAT)
        return num_create_from_qfloat(qf_sqr(number_impl_const(&number)->value.qf));
    if (kind == NUMBER_INVALID)
        return number_invalid();
    if (kind == NUMBER_MPZ || kind == NUMBER_MPQ || kind == NUMBER_CDOUBLE ||
        kind == NUMBER_QCOMPLEX || kind == NUMBER_COMPLEX)
        return num_mul(number, number);
    return number_apply_unary_math(number, qf_sqr, NULL, number_mpfr_sqr_mut, NULL);
}

typedef enum { NUMBER_ROUND_DOWN, NUMBER_ROUND_UP, NUMBER_ROUND_NEAREST } number_round_direction_t;

/* GMP division preserves retained exact fractions even after the caller lowers the working precision. */
static number_t number_round_exact(number_t number, number_round_direction_t direction)
{
    if (number_impl_const(&number)->kind == NUMBER_MPZ)
        return num_clone(number);
    mpq_srcptr rational = number_mpq_value(number_impl_const(&number)->value.mpq);
    mpz_t integer, remainder;
    mpz_inits(integer, remainder, NULL);
    if (direction == NUMBER_ROUND_DOWN)
        mpz_fdiv_q(integer, mpq_numref(rational), mpq_denref(rational));
    else if (direction == NUMBER_ROUND_UP)
        mpz_cdiv_q(integer, mpq_numref(rational), mpq_denref(rational));
    else {
        mpz_tdiv_qr(integer, remainder, mpq_numref(rational), mpq_denref(rational));
        mpz_abs(remainder, remainder);
        mpz_mul_2exp(remainder, remainder, 1);
        if (mpz_cmp(remainder, mpq_denref(rational)) >= 0) {
            if (mpq_sgn(rational) < 0)
                mpz_sub_ui(integer, integer, 1);
            else
                mpz_add_ui(integer, integer, 1);
        }
    }
    number_t result = number_take_mpz(number_mpz_from_mpz(integer));
    mpz_clears(integer, remainder, NULL);
    return result;
}

/* Exact integer and rational floors do not depend on the floating-point precision budget. */
static number_t number_floor_value(const number_t number)
{
    const number_vtable_t *vt;
    number_kind_t kind = number_impl_const(&number)->kind;

    if (kind == NUMBER_MPZ || kind == NUMBER_MPQ)
        return number_round_exact(number, NUMBER_ROUND_DOWN);
    if (kind == NUMBER_DOUBLE)
        return num_create_from_double(floor(number_impl_const(&number)->value.d));
    if (kind == NUMBER_QFLOAT)
        return num_create_from_qfloat(qf_floor(number_impl_const(&number)->value.qf));
    if (kind == NUMBER_QCOMPLEX)
        return num_create_from_qcomplex(qc_floor(number_impl_const(&number)->value.qc));
    vt = number_vt(&number);
    if (vt && vt->floor_value)
        return number_take(vt->floor_value(&number));
    return number_apply_unary_math(number, qf_floor, qc_floor, number_mpfr_floor_mut, NULL);
}

/* Floor advertises an integer result independently of the operand's storage backend. */
number_t num_floor(const number_t number)
{
    return number_with_display(number_floor_value(number), NUM_DISPLAY_EXACT);
}

/* Round without converting exact values or adding half to a large floating-point argument. */
static number_t number_round_value(const number_t number)
{
    NUM_SCOPE(scope);
    if (!number_is_valid_value(&number))
        return number_invalid();
    number_kind_t kind = number_impl_const(&number)->kind;
    if (kind == NUMBER_MPZ || kind == NUMBER_MPQ)
        return number_scope_result(&scope, number_round_exact(number, NUMBER_ROUND_NEAREST));
    if (!num_is_finite(number))
        return number_scope_result(&scope, num_clone(number));
    if (!num_is_real(number)) {
        number_t real = num_round(num_real_part(number));
        number_t imag = num_round(num_imag_part(number));
        return number_scope_result(&scope, num_add(real, num_mul(NUM_I, imag)));
    }
    if (num_is_integer(number))
        return number_scope_result(&scope, num_clone(number));
    number_t magnitude = num_abs(number);
    number_t integer = num_floor(magnitude);
    number_t remainder = num_sub(magnitude, integer);
    number_t rounded = num_ge(remainder, NUM_HALF) ? num_add(integer, NUM_ONE) : num_clone(integer);
    return number_scope_result(&scope, num_lt(number, NUM_ZERO) ? num_neg(rounded) : rounded);
}

/* Ordinary rounding advertises an integer result without forcing storage conversion. */
number_t num_round(const number_t number)
{
    return number_with_display(number_round_value(number), NUM_DISPLAY_EXACT);
}

/* Scale using native number arithmetic, retaining exact decimal fractions where supported. */
number_t num_roundn(const number_t number, int n)
{
    NUM_SCOPE(scope);
    if (n == 0 || !num_is_finite(number))
        return number_scope_result(&scope, num_round(number));
    if (!num_is_real(number)) {
        number_t real = num_roundn(num_real_part(number), n);
        number_t imag = num_roundn(num_imag_part(number), n);
        return number_scope_result(&scope, num_add(real, num_mul(NUM_I, imag)));
    }
    size_t bits = num_get_effective_prec_bits(number);
    number_t ten = num_create_from_long(10L);
    /* Do not allocate an enormous exact power for an extreme digit count. */
    if (n < -4096 || n > 4096) {
        number_t wide_ten = num_as_inexact_real_prec(ten, bits + 64u);
        num_destroy(&ten);
        ten = wide_ten;
    }
    number_t scale = num_pow_int(ten, n);
    if (!num_is_finite(scale))
        return number_scope_result(&scope, n > 0 ? num_clone(number) : num_clone(NUM_NAN));
    if (num_is_zero(scale))
        return number_scope_result(&scope, num_clone(NUM_ZERO));
    number_t value = num_is_exact(number) ? num_clone(number) : num_as_inexact_real_prec(number, bits + 64u);
    number_t scaled = num_mul(value, scale);
    number_t rounded = num_round(scaled);
    number_t out = num_div(rounded, scale);
    if (!num_is_exact(number))
        num_set_prec_bits(&out, bits);
    return number_scope_result(&scope, out);
}

/* Count decimal digits from the magnitude, correcting logarithm rounding at powers of ten. */
number_t num_rounds(const number_t number, unsigned int n)
{
    NUM_SCOPE(scope);
    if (n == 0u)
        return number_scope_result(&scope, num_clone(NUM_NAN));
    if (!num_is_finite(number) || num_is_zero(number))
        return number_scope_result(&scope, num_clone(number));
    if (!num_is_real(number)) {
        number_t real = num_rounds(num_real_part(number), n);
        number_t imag = num_rounds(num_imag_part(number), n);
        return number_scope_result(&scope, num_add(real, num_mul(NUM_I, imag)));
    }
    number_t magnitude = num_abs(number);
    number_t logarithm = num_floor(num_log10(magnitude));
    double order_value = num_to_double(logarithm);
    if (!isfinite(order_value) || order_value <= INT_MIN || order_value >= INT_MAX)
        return number_scope_result(&scope, num_clone(NUM_NAN));
    int order = (int)order_value;
    number_t ten = num_create_from_long(10L);
    number_t base = order >= -4096 && order <= 4096 ? num_pow_int(ten, order) : num_pow10(order);
    if (num_lt(magnitude, base))
        --order;
    else if (num_ge(magnitude, num_mul(base, ten)))
        ++order;
    double places = (double)n - 1.0 - order;
    if (places > INT_MAX)
        return number_scope_result(&scope, num_clone(number));
    if (places < INT_MIN)
        return number_scope_result(&scope, num_clone(NUM_NAN));
    return number_scope_result(&scope, num_roundn(number, (int)places));
}

/* Obtain the ceiling through negated floor, retaining the result in the caller's scope. */
number_t num_ceil(const number_t number)
{
    NUM_SCOPE(scope);
    number_kind_t kind = number_impl_const(&number)->kind;
    if (kind == NUMBER_MPZ || kind == NUMBER_MPQ)
        return number_scope_result(&scope, number_round_exact(number, NUMBER_ROUND_UP));
    number_t neg = num_neg(number);
    number_t floor_neg = num_floor(neg);

    return number_scope_result(&scope, num_neg(floor_neg));
}

number_t num_pow10(int exponent10)
{
    number_mpfr_t *out = number_mpfr_new_prec(number_default_precision_bits);
    unsigned int exponent = exponent10 < 0 ? (unsigned int)-exponent10 : (unsigned int)exponent10;

    if (!out)
        return number_invalid();
    mpfr_ui_pow_ui(out->value, 10u, exponent, MPFR_RNDN);
    if (exponent10 < 0)
        mpfr_ui_div(out->value, 1u, out->value, MPFR_RNDN);
    return number_take(number_wrap_mpfr(out));
}

number_t num_mul_pow10(const number_t number, int exponent10)
{
    const number_vtable_t *vt = number_vt(&number);
    number_t scale;
    number_t result;

    if (!number_is_valid_value(&number))
        return number_invalid();
    if (vt && vt->mul_pow10_value)
        return number_take(vt->mul_pow10_value(&number, exponent10));
    scale = num_pow10(exponent10);
    result = num_mul(number, scale);
    num_destroy(&scale);
    return result;
}

number_t num_factorial(unsigned long n)
{
    mpz_t value;
    number_t out;

    mpz_init(value);
    mpz_fac_ui(value, n);
    out = number_from_mpz_value(value);
    mpz_clear(value);
    return out;
}

static number_t number_factorial_forward(number_t x)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_gamma(num_add(x, NUM_ONE)));
}

static number_t number_factorial_slope(number_t x)
{
    NUM_SCOPE(scope);
    number_t next = num_add(x, NUM_ONE);
    return number_scope_result(&scope, num_mul(num_gamma(next), num_digamma(next)));
}

static number_t number_factorial_pair(number_t x, number_t *derivative)
{
    number_t next = num_add(x, NUM_ONE);
    number_t value = num_gamma(next), logarithmic_slope = num_digamma(next);
    *derivative = num_mul(value, logarithmic_slope);
    num_destroy(&logarithmic_slope);
    num_destroy(&next);
    return value;
}

static bool number_factorialinv_real(mpfr_ptr out, mpfr_srcptr y, number_t parameter, size_t accuracy)
{

    if (mpfr_sgn(y) <= 0) return false;
    mpfr_log(out, y, MPFR_RNDN);
    if (!inverse_real(out, &lgamma_root, out, parameter, accuracy)) return false;
    mpfr_sub_ui(out, out, 1, MPFR_RNDN);
    return mpfr_number_p(out);
}

static const number_root_problem_t factorial_root = {
    .forward = number_factorial_forward,
    .slope = number_factorial_slope,
    .value_slope = number_factorial_pair,
    .increasing = true,
    .grow_upper = true,
    .anchor = 2.0,
    .real_inverse = number_factorialinv_real,
};

static int number_mpfr_factorialinv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &factorial_root);
}

static int number_mpc_factorialinv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &factorial_root);
}

static double number_double_factorialinv(double y)
{
    return number_root_double(y, NUM_ZERO, &factorial_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_factorialinv(number_t y)
{
    return number_apply_root_unary(y, number_double_factorialinv, qf_factorialinv, qc_factorialinv,
                                     number_mpfr_factorialinv_mut, number_mpc_factorialinv_mut);
}

number_t num_fibonacci(unsigned long n)
{
    mpz_t value;
    number_t out;

    mpz_init(value);
    mpz_fib_ui(value, n);
    out = number_from_mpz_value(value);
    mpz_clear(value);
    return out;
}

number_t num_isqrt(const number_t number)
{
    mpz_srcptr direct = number_mpz_src_if_mpz(&number);
    mpz_t value;
    number_t out = NUM_NAN;

    if (direct) {
        number_mpz_t *result;

        if (mpz_sgn(direct) < 0)
            return NUM_NAN;
        result = number_mpz_new();
        if (!result)
            return NUM_NAN;
        mpz_sqrt(result->value, direct);
        return number_take_mpz(result);
    }

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value) && mpz_sgn(value) >= 0) {
        mpz_sqrt(value, value);
        out = number_from_mpz_value(value);
    }
    mpz_clear(value);
    return out;
}

number_t num_gcd(const number_t a, const number_t b)
{
    mpz_srcptr ad = number_mpz_src_if_mpz(&a);
    mpz_srcptr bd = number_mpz_src_if_mpz(&b);
    mpz_t av;
    mpz_t bv;
    mpz_t gv;
    number_t out = NUM_NAN;

    if (ad && bd) {
        number_mpz_t *result = number_mpz_new();

        if (!result)
            return NUM_NAN;
        mpz_gcd(result->value, ad, bd);
        return number_take_mpz(result);
    }

    mpz_init(av);
    mpz_init(bv);
    mpz_init(gv);
    if (number_get_exact_integer_mpz(a, av) && number_get_exact_integer_mpz(b, bv)) {
        mpz_gcd(gv, av, bv);
        out = number_from_mpz_value(gv);
    }
    mpz_clear(gv);
    mpz_clear(bv);
    mpz_clear(av);
    return out;
}

number_t num_lcm(const number_t a, const number_t b)
{
    mpz_srcptr ad = number_mpz_src_if_mpz(&a);
    mpz_srcptr bd = number_mpz_src_if_mpz(&b);
    mpz_t av;
    mpz_t bv;
    mpz_t lv;
    number_t out = NUM_NAN;

    if (ad && bd) {
        number_mpz_t *result = number_mpz_new();

        if (!result)
            return NUM_NAN;
        mpz_lcm(result->value, ad, bd);
        return number_take_mpz(result);
    }

    mpz_init(av);
    mpz_init(bv);
    mpz_init(lv);
    if (number_get_exact_integer_mpz(a, av) && number_get_exact_integer_mpz(b, bv)) {
        mpz_lcm(lv, av, bv);
        out = number_from_mpz_value(lv);
    }
    mpz_clear(lv);
    mpz_clear(bv);
    mpz_clear(av);
    return out;
}

number_t num_mod(const number_t number, const number_t modulus)
{
    mpz_srcptr nd = number_mpz_src_if_mpz(&number);
    mpz_srcptr md = number_mpz_src_if_mpz(&modulus);
    mpz_t nv;
    mpz_t mv;
    mpz_t rv;
    number_t out = NUM_NAN;

    if (nd && md) {
        number_mpz_t *result;

        if (mpz_sgn(md) == 0)
            return NUM_NAN;
        result = number_mpz_new();
        if (!result)
            return NUM_NAN;
        mpz_tdiv_r(result->value, nd, md);
        return number_take_mpz(result);
    }

    mpz_init(nv);
    mpz_init(mv);
    mpz_init(rv);
    if (number_get_exact_integer_mpz(number, nv) && number_get_exact_integer_mpz(modulus, mv) && mpz_sgn(mv) != 0) {
        mpz_tdiv_r(rv, nv, mv);
        out = number_from_mpz_value(rv);
    }
    mpz_clear(rv);
    mpz_clear(mv);
    mpz_clear(nv);
    return out;
}

int num_divmod(const number_t number, const number_t divisor, number_t *quotient, number_t *remainder)
{
    mpz_srcptr nd = number_mpz_src_if_mpz(&number);
    mpz_srcptr dd = number_mpz_src_if_mpz(&divisor);
    mpz_t nv;
    mpz_t divisor_value;
    mpz_t qv;
    mpz_t rv;
    int rc = -1;

    if (!quotient || !remainder || quotient == remainder)
        return -1;
    if (nd && dd) {
        number_mpz_t *q;
        number_mpz_t *r;

        if (mpz_sgn(dd) == 0)
            return -1;
        q = number_mpz_new();
        r = number_mpz_new();
        if (!q || !r) {
            number_mpz_free(q);
            number_mpz_free(r);
            return -1;
        }
        mpz_tdiv_qr(q->value, r->value, nd, dd);
        number_assign_take_mpz(quotient, q);
        number_assign_take_mpz(remainder, r);
        return 0;
    }

    mpz_init(nv);
    mpz_init(divisor_value);
    mpz_init(qv);
    mpz_init(rv);
    if (number_get_exact_integer_mpz(number, nv) && number_get_exact_integer_mpz(divisor, divisor_value) &&
        mpz_sgn(divisor_value) != 0) {
        number_t q;
        number_t r;

        mpz_tdiv_qr(qv, rv, nv, divisor_value);
        q = number_from_mpz_value(qv);
        r = number_from_mpz_value(rv);
        if (!num_is_nan(q) && !num_is_nan(r)) {
            number_assign(quotient, q);
            number_assign(remainder, r);
            rc = 0;
        } else {
            num_destroy(&q);
            num_destroy(&r);
        }
    }
    mpz_clear(rv);
    mpz_clear(qv);
    mpz_clear(divisor_value);
    mpz_clear(nv);
    return rc;
}

int num_gcdext(const number_t a, const number_t b, number_t *gcd_out, number_t *x_out, number_t *y_out)
{
    mpz_t av;
    mpz_t bv;
    mpz_t gv;
    mpz_t xv;
    mpz_t yv;
    int rc = -1;

    mpz_init(av);
    mpz_init(bv);
    mpz_init(gv);
    mpz_init(xv);
    mpz_init(yv);
    if (number_get_exact_integer_mpz(a, av) && number_get_exact_integer_mpz(b, bv)) {
        number_t g;
        number_t x;
        number_t y;

        mpz_gcdext(gv, xv, yv, av, bv);
        g = number_from_mpz_value(gv);
        x = number_from_mpz_value(xv);
        y = number_from_mpz_value(yv);
        if (!num_is_nan(g) && !num_is_nan(x) && !num_is_nan(y)) {
            if (gcd_out)
                number_assign(gcd_out, g);
            else
                num_destroy(&g);
            if (x_out)
                number_assign(x_out, x);
            else
                num_destroy(&x);
            if (y_out)
                number_assign(y_out, y);
            else
                num_destroy(&y);
            rc = 0;
        } else {
            num_destroy(&g);
            num_destroy(&x);
            num_destroy(&y);
        }
    }
    mpz_clear(yv);
    mpz_clear(xv);
    mpz_clear(gv);
    mpz_clear(bv);
    mpz_clear(av);
    return rc;
}

number_t num_powmod(const number_t base, const number_t exponent, const number_t modulus)
{
    mpz_srcptr bd = number_mpz_src_if_mpz(&base);
    mpz_srcptr ed = number_mpz_src_if_mpz(&exponent);
    mpz_srcptr md = number_mpz_src_if_mpz(&modulus);
    mpz_t bv;
    mpz_t ev;
    mpz_t mv;
    mpz_t outv;
    number_t out = NUM_NAN;

    if (bd && ed && md) {
        number_mpz_t *result;

        if (mpz_sgn(ed) < 0 || mpz_sgn(md) <= 0)
            return NUM_NAN;
        result = number_mpz_new();
        if (!result)
            return NUM_NAN;
        mpz_powm(result->value, bd, ed, md);
        return number_take_mpz(result);
    }

    mpz_init(bv);
    mpz_init(ev);
    mpz_init(mv);
    mpz_init(outv);
    if (number_get_exact_integer_mpz(base, bv) && number_get_exact_integer_mpz(exponent, ev) &&
        number_get_exact_integer_mpz(modulus, mv) && mpz_sgn(ev) >= 0 && mpz_sgn(mv) > 0) {
        mpz_powm(outv, bv, ev, mv);
        out = number_from_mpz_value(outv);
    }
    mpz_clear(outv);
    mpz_clear(mv);
    mpz_clear(ev);
    mpz_clear(bv);
    return out;
}

number_t num_modinv(const number_t number, const number_t modulus)
{
    mpz_t nv;
    mpz_t mv;
    mpz_t outv;
    number_t out = NUM_NAN;

    mpz_init(nv);
    mpz_init(mv);
    mpz_init(outv);
    if (number_get_exact_integer_mpz(number, nv) && number_get_exact_integer_mpz(modulus, mv) && mpz_sgn(mv) > 0 &&
        mpz_invert(outv, nv, mv) != 0) {
        out = number_from_mpz_value(outv);
    }
    mpz_clear(outv);
    mpz_clear(mv);
    mpz_clear(nv);
    return out;
}

bool num_is_prime(const number_t number)
{
    mpz_t value;
    bool rc = false;

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value) && mpz_sgn(value) > 0)
        rc = mpz_probab_prime_p(value, 25) > 0;
    mpz_clear(value);
    return rc;
}

number_primality_t num_prove_prime(const number_t number)
{
    mpz_t value;
    number_primality_t rc = NUMBER_PRIMALITY_UNKNOWN;

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value)) {
        if (mpz_sgn(value) <= 0)
            rc = NUMBER_PRIMALITY_COMPOSITE;
        else
            rc = mpz_probab_prime_p(value, 50) == 0 ? NUMBER_PRIMALITY_COMPOSITE : NUMBER_PRIMALITY_PRIME;
    }
    mpz_clear(value);
    return rc;
}

number_t num_next_prime(const number_t number)
{
    mpz_t value;
    number_t out = NUM_NAN;

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value)) {
        if (mpz_cmp_ui(value, 2u) < 0)
            mpz_set_ui(value, 2u);
        else
            mpz_nextprime(value, value);
        out = number_from_mpz_value(value);
    }
    mpz_clear(value);
    return out;
}

number_t num_prev_prime(const number_t number)
{
    mpz_t value;
    number_t out = NUM_NAN;

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value) && mpz_cmp_ui(value, 2u) >= 0) {
        if (mpz_cmp_ui(value, 2u) != 0) {
            mpz_sub_ui(value, value, 1u);
            while (mpz_cmp_ui(value, 2u) >= 0 && mpz_probab_prime_p(value, 25) == 0)
                mpz_sub_ui(value, value, 1u);
        }
        if (mpz_cmp_ui(value, 2u) >= 0)
            out = number_from_mpz_value(value);
    }
    mpz_clear(value);
    return out;
}

static int number_factors_append(number_factors_t *factors, mpz_srcptr prime, unsigned long exponent)
{
    number_factor_t *grown;
    number_t prime_number;

    if (!factors || !prime || exponent == 0u)
        return -1;
    prime_number = number_from_mpz_value(prime);
    if (num_is_nan(prime_number))
        return -1;
    grown = realloc(factors->items, (factors->count + 1u) * sizeof(*grown));
    if (!grown) {
        num_destroy(&prime_number);
        return -1;
    }
    factors->items = grown;
    factors->items[factors->count].prime = prime_number;
    factors->items[factors->count].exponent = exponent;
    factors->count++;
    return 0;
}

/* Return a complete factorisation only; stopping discards every partial factor. */
number_factors_t *num_factors(const number_t number)
{
    computation_t *control = computation_current();
    number_factors_t *factors;
    mpz_t work;
    mpz_t prime;
    mpz_t quotient;
    mpz_t remainder;

    if (control && !computation_checkpoint(control, 0))
        return NULL;
    mpz_init(work);
    if (!number_get_exact_integer_mpz(number, work) || mpz_sgn(work) <= 0) {
        mpz_clear(work);
        return NULL;
    }

    factors = calloc(1u, sizeof(*factors));
    if (!factors) {
        mpz_clear(work);
        return NULL;
    }

    mpz_init_set_ui(prime, 2u);
    mpz_init(quotient);
    mpz_init(remainder);
    while (mpz_cmp_ui(work, 1u) > 0) {
        unsigned long exponent = 0u;

        if (control && !computation_checkpoint(control, 1))
            goto stopped;
        if (mpz_probab_prime_p(work, 25) > 0) {
            if (number_factors_append(factors, work, 1u) != 0) {
                num_factors_free(factors);
                factors = NULL;
            }
            break;
        }

        for (;;) {
            if (control && !computation_checkpoint(control, 1))
                goto stopped;
            mpz_tdiv_qr(quotient, remainder, work, prime);
            if (mpz_sgn(remainder) != 0)
                break;
            exponent++;
            mpz_set(work, quotient);
        }
        if (exponent > 0u && number_factors_append(factors, prime, exponent) != 0) {
            num_factors_free(factors);
            factors = NULL;
            break;
        }

        if (mpz_cmp_ui(prime, 2u) == 0)
            mpz_set_ui(prime, 3u);
        else
            mpz_nextprime(prime, prime);
    }
    goto done;

stopped:
    num_factors_free(factors);
    factors = NULL;
done:
    mpz_clear(remainder);
    mpz_clear(quotient);
    mpz_clear(prime);
    mpz_clear(work);
    return factors;
}

void num_factors_free(number_factors_t *factors)
{
    if (!factors)
        return;
    for (size_t i = 0u; i < factors->count; ++i)
        num_destroy(&factors->items[i].prime);
    free(factors->items);
    free(factors);
}

size_t num_bit_length(const number_t number)
{
    mpz_t value;
    size_t bits = 0u;

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value) && mpz_sgn(value) != 0)
        bits = mpz_sizeinbase(value, 2);
    mpz_clear(value);
    return bits;
}

bool num_test_bit(const number_t number, size_t bit_index)
{
    mpz_t value;
    bool rc = false;

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value))
        rc = mpz_tstbit(value, (mp_bitcnt_t)bit_index) != 0;
    mpz_clear(value);
    return rc;
}

number_t num_set_bit(const number_t number, size_t bit_index)
{
    mpz_t value;
    number_t out = NUM_NAN;

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value)) {
        mpz_setbit(value, (mp_bitcnt_t)bit_index);
        out = number_from_mpz_value(value);
    }
    mpz_clear(value);
    return out;
}

number_t num_clear_bit(const number_t number, size_t bit_index)
{
    mpz_t value;
    number_t out = NUM_NAN;

    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value)) {
        mpz_clrbit(value, (mp_bitcnt_t)bit_index);
        out = number_from_mpz_value(value);
    }
    mpz_clear(value);
    return out;
}

number_t num_bit_not(const number_t number)
{
    mpz_t value;
    mpz_t mask;
    number_t out = NUM_NAN;

    mpz_init(value);
    mpz_init(mask);
    if (number_get_exact_integer_mpz(number, value) && mpz_sgn(value) >= 0) {
        mp_bitcnt_t bits = mpz_sizeinbase(value, 2);

        if (mpz_sgn(value) == 0) {
            mpz_set_ui(value, 1u);
        } else {
            mpz_set_ui(mask, 1u);
            mpz_mul_2exp(mask, mask, bits);
            mpz_sub_ui(mask, mask, 1u);
            mpz_xor(value, value, mask);
        }
        out = number_from_mpz_value(value);
    }
    mpz_clear(mask);
    mpz_clear(value);
    return out;
}

static number_t number_apply_mpz_binary(const number_t a, const number_t b, void (*op)(mpz_ptr, mpz_srcptr, mpz_srcptr))
{
    mpz_t av;
    mpz_t bv;
    mpz_t outv;
    number_t out = NUM_NAN;

    mpz_init(av);
    mpz_init(bv);
    mpz_init(outv);
    if (op && number_get_exact_integer_mpz(a, av) && number_get_exact_integer_mpz(b, bv)) {
        op(outv, av, bv);
        out = number_from_mpz_value(outv);
    }
    mpz_clear(outv);
    mpz_clear(bv);
    mpz_clear(av);
    return out;
}

number_t num_bit_and(const number_t a, const number_t b)
{
    return number_apply_mpz_binary(a, b, mpz_and);
}

number_t num_bit_or(const number_t a, const number_t b)
{
    return number_apply_mpz_binary(a, b, mpz_ior);
}

number_t num_bit_xor(const number_t a, const number_t b)
{
    return number_apply_mpz_binary(a, b, mpz_xor);
}

number_t num_shl(const number_t number, long bits)
{
    mpz_t value;
    number_t out = NUM_NAN;

    if (bits < 0)
        return num_shr(number, -bits);
    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value)) {
        mpz_mul_2exp(value, value, (mp_bitcnt_t)bits);
        out = number_from_mpz_value(value);
    }
    mpz_clear(value);
    return out;
}

number_t num_shr(const number_t number, long bits)
{
    mpz_t value;
    number_t out = NUM_NAN;

    if (bits < 0)
        return num_shl(number, -bits);
    mpz_init(value);
    if (number_get_exact_integer_mpz(number, value)) {
        mpz_tdiv_q_2exp(value, value, (mp_bitcnt_t)bits);
        out = number_from_mpz_value(value);
    }
    mpz_clear(value);
    return out;
}

number_t num_hypot(const number_t a, const number_t b)
{
    return number_apply_binary_math_with_double(a, b, hypot, qf_hypot, qc_hypot, number_mpfr_hypot_mut, NULL);
}

static int number_try_get_pure_imag(const number_t number, number_t *imag_out)
{
    NUM_SCOPE(scope);
    number_t real;

    if (num_is_real(number))
        return 0;
    real = num_real_part(number);
    bool pure = num_is_zero(real);
    num_destroy(&real);
    if (!pure)
        return 0;
    *imag_out = num_scope_detach(num_imag_part(number));
    return 1;
}

int num_sincos(const number_t x, number_t *sin_out, number_t *cos_out)
{
    const number_vtable_t *vt = number_vt(&x);

    if (!sin_out || !cos_out || !number_is_valid_value(&x))
        return -1;
    if (number_sincos_identity(x, sin_out, cos_out))
        return 0;
    if (num_is_exact(x) && num_is_zero(x)) {
        *sin_out = number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);
        *cos_out = number_with_display(NUM_ONE, NUM_DISPLAY_FLOATING);
        return 0;
    }
    if (number_is_plain_mpfr_value(&x) && vt && vt->sincos_value)
        return vt->sincos_value(&x, sin_out, cos_out);
    if (vt && vt->sincos_value)
        return vt->sincos_value(&x, sin_out, cos_out);
    return -1;
}

/* Return native exact angle identities before selecting numerical evaluation. */
number_t num_sin(const number_t number)
{
    number_t out;

    if (number_sincos_identity(number, &out, NULL))
        return out;
    if (num_is_exact(number) && num_is_zero(number))
        return number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, csin);
    if (number_is_plain_inexact_value(&number))
        return number_apply_nonreal_complex_unary_or_dispatch(number, sin, qf_sin, qc_sin, number_mpfr_sin_mut,
                                                              mpc_sin);
    return number_apply_nonreal_complex_unary_or_dispatch(number, sin, qf_sin, qc_sin, number_mpfr_sin_mut, mpc_sin);
}

/* Evaluate normalised sinc at the active real or complex precision. */
number_t num_sinc(number_t x)
{
    NUM_SCOPE(scope);
    if (num_is_zero(x))
        return number_scope_result(&scope, number_with_display(NUM_ONE, NUM_DISPLAY_FLOATING));
    size_t precision = num_get_effective_prec_bits(x), defaults = num_get_default_prec_bits();
    if (precision < defaults) precision = defaults;
    number_t angle = num_mul(num_const_prec(NUM_PI, precision), x);
    return number_scope_result(&scope, num_div(num_sin(angle), angle));
}

static number_t number_sinc_pair(number_t x, number_t *derivative)
{
    if (num_is_zero(x)) {
        *derivative = num_clone(NUM_ZERO);
        return num_clone(NUM_ONE);
    }
    size_t precision = num_get_effective_prec_bits(x), defaults = num_get_default_prec_bits();
    if (precision < defaults) precision = defaults;
    number_t pi = num_const_prec(NUM_PI, precision), angle = num_mul(pi, x);
    number_t sine = num_sin(angle), cosine = num_cos(angle), value = num_div(sine, angle);
    number_t numerator = num_sub(cosine, value);
    *derivative = num_div(numerator, x);
    num_destroy(&numerator); num_destroy(&cosine); num_destroy(&sine);
    num_destroy(&angle); num_destroy(&pi);
    return value;
}

static number_t number_sinc_slope(number_t x)
{
    number_t derivative, value = number_sinc_pair(x, &derivative);
    num_destroy(&value);
    return derivative;
}

static bool number_invsinc_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)lo;
    (void)hi;
    (void)temporary;
    (void)accuracy;
    if (mpfr_sgn(y) < 0 || mpfr_cmp_ui(y, 1) > 0) return false;
    if (mpfr_zero_p(y)) { mpfr_set_ui(x, 1, MPFR_RNDN); *complete = true; }
    else if (mpfr_cmp_ui(y, 1) == 0) { mpfr_set_zero(x, 1); *complete = true; }
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t sinc_root = {
    .forward = num_sinc,
    .slope = number_sinc_slope,
    .value_slope = number_sinc_pair,
    .anchor = 0.5,
    .prepare = number_invsinc_prepare,
};

static int number_mpfr_invsinc_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &sinc_root);
}

static int number_mpc_invsinc_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &sinc_root);
}

static double number_double_invsinc(double y)
{
    return number_root_double(y, NUM_ZERO, &sinc_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_invsinc(number_t y)
{
    return number_apply_root_unary(y, number_double_invsinc, qf_invsinc, qc_invsinc,
                                     number_mpfr_invsinc_mut, number_mpc_invsinc_mut);
}

/* Preserve exact special-angle cosine values across materialised constants and arithmetic. */
number_t num_cos(const number_t number)
{
    number_t out;

    if (number_sincos_identity(number, NULL, &out))
        return out;
    if (num_is_exact(number) && num_is_zero(number))
        return number_with_display(NUM_ONE, NUM_DISPLAY_FLOATING);
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, ccos);
    if (number_is_plain_inexact_value(&number))
        return number_apply_nonreal_complex_unary_or_dispatch(number, cos, qf_cos, qc_cos, number_mpfr_cos_mut,
                                                              mpc_cos);
    return number_apply_nonreal_complex_unary_or_dispatch(number, cos, qf_cos, qc_cos, number_mpfr_cos_mut, mpc_cos);
}

/* Use exact circular components for recognised angles, retaining the established pole convention. */
number_t num_tan(const number_t number)
{
    number_t out;

    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, ctan);
    number_t sine, cosine;
    if (number_sincos_identity(number, &sine, &cosine)) {
        if (num_is_zero(cosine))
            out = num_get_sign(sine) < 0 ? NUM_NINF : NUM_INF;
        else if (num_is_zero(sine))
            out = NUM_ZERO;
        else if (num_eq(sine, cosine))
            out = NUM_ONE;
        else {
            number_t opposite = num_neg(cosine);
            out = num_eq(sine, opposite) ? NUM_NEG_ONE : num_div(sine, cosine);
            num_destroy(&opposite);
        }
        num_destroy(&cosine);
        num_destroy(&sine);
        return number_with_display(out, NUM_DISPLAY_FLOATING);
    }
    if (number_is_plain_inexact_value(&number))
        return number_apply_nonreal_complex_unary_or_dispatch(number, tan, qf_tan, qc_tan, number_mpfr_tan_mut,
                                                              mpc_tan);
    return number_apply_nonreal_complex_unary_or_dispatch(number, tan, qf_tan, qc_tan, number_mpfr_tan_mut, mpc_tan);
}

number_t num_sec(const number_t number)
{
    number_t sine, cosine;
    if (number_sincos_identity(number, &sine, &cosine)) {
        number_t out = num_div(NUM_ONE, cosine);
        num_destroy(&cosine);
        num_destroy(&sine);
        return out;
    }
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, number_cdouble_sec);
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_sec, qf_sec, qc_sec,
                                                          number_mpfr_sec_mut, number_mpc_sec);
}

number_t num_cosec(const number_t number)
{
    number_t sine, cosine;
    if (number_sincos_identity(number, &sine, &cosine)) {
        number_t out = num_div(NUM_ONE, sine);
        num_destroy(&cosine);
        num_destroy(&sine);
        return out;
    }
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, number_cdouble_cosec);
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_cosec, qf_cosec, qc_cosec,
                                                          number_mpfr_cosec_mut, number_mpc_cosec);
}

number_t num_cot(const number_t number)
{
    number_t sine, cosine;
    if (number_sincos_identity(number, &sine, &cosine)) {
        number_t out = num_div(cosine, sine);
        num_destroy(&cosine);
        num_destroy(&sine);
        return out;
    }
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, number_cdouble_cot);
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_cot, qf_cot, qc_cot,
                                                          number_mpfr_cot_mut, number_mpc_cot);
}

number_t num_versin(const number_t number)
{
    number_t cos_value = num_cos(number);
    number_t out = num_sub(NUM_ONE, cos_value);

    num_destroy(&cos_value);
    return out;
}

number_t num_vercos(const number_t number)
{
    number_t cos_value = num_cos(number);
    number_t out = num_add(NUM_ONE, cos_value);

    num_destroy(&cos_value);
    return out;
}

number_t num_coversin(const number_t number)
{
    number_t sin_value = num_sin(number);
    number_t out = num_sub(NUM_ONE, sin_value);

    num_destroy(&sin_value);
    return out;
}

number_t num_covercos(const number_t number)
{
    number_t sin_value = num_sin(number);
    number_t out = num_add(NUM_ONE, sin_value);

    num_destroy(&sin_value);
    return out;
}

number_t num_haversin(const number_t number)
{
    number_t versin_value = num_versin(number);
    number_t out = num_div(versin_value, NUM_TWO);

    num_destroy(&versin_value);
    return out;
}

number_t num_havercos(const number_t number)
{
    number_t vercos_value = num_vercos(number);
    number_t out = num_div(vercos_value, NUM_TWO);

    num_destroy(&vercos_value);
    return out;
}

number_t num_hacoversin(const number_t number)
{
    number_t coversin_value = num_coversin(number);
    number_t out = num_div(coversin_value, NUM_TWO);

    num_destroy(&coversin_value);
    return out;
}

number_t num_hacovercos(const number_t number)
{
    number_t covercos_value = num_covercos(number);
    number_t out = num_div(covercos_value, NUM_TWO);

    num_destroy(&covercos_value);
    return out;
}

/* Return native inverse-tangent identities before numerical dispatch. */
number_t num_atan(const number_t number)
{
    if (num_is_real(number)) {
        if (num_eq(number, NUM_ONE))
            return NUM_PI_4;
        if (num_eq(number, NUM_NEG_ONE))
            return num_neg(NUM_PI_4);
        if (num_is_zero(number))
            return number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);
    }
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, catan);
    return number_apply_nonreal_complex_unary_or_dispatch(number, atan, qf_atan, qc_atan, number_mpfr_atan_mut,
                                                          mpc_atan);
}

number_t num_asec(const number_t number)
{
    number_kind_t kind = number_kind_value(&number);
    double d;
    qfloat_t qf;

    if (kind != NUMBER_DOUBLE && kind != NUMBER_CDOUBLE && kind != NUMBER_QFLOAT && num_is_real(number) &&
        num_gt(number, NUM_NEG_ONE) && num_lt(number, NUM_ONE)) {
        const number_unary_math_ops_t ops = {
            .qreal = NULL, .qcomplex = qc_asec, .mpfr = NULL, .mpc_complex = number_mpc_asec};

        return number_apply_unary_mpc_complex(&number, &ops);
    }

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return fabs(d) < 1.0 ? number_double_cdouble_unary(d, number_cdouble_asec)
                             : num_create_from_double(number_double_asec(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, number_cdouble_asec);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf_abs(qf), QF_ONE) ? number_qfloat_qcomplex_unary(qf, qc_asec)
                                         : num_create_from_qfloat(qf_asec(qf));
    }
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_asec, qf_asec, qc_asec,
                                                          number_mpfr_asec_mut, number_mpc_asec);
}

number_t num_acosec(const number_t number)
{
    number_kind_t kind = number_kind_value(&number);
    double d;
    qfloat_t qf;

    if (kind != NUMBER_DOUBLE && kind != NUMBER_CDOUBLE && kind != NUMBER_QFLOAT && num_is_real(number) &&
        num_gt(number, NUM_NEG_ONE) && num_lt(number, NUM_ONE)) {
        const number_unary_math_ops_t ops = {
            .qreal = NULL, .qcomplex = qc_acosec, .mpfr = NULL, .mpc_complex = number_mpc_acosec};

        return number_apply_unary_mpc_complex(&number, &ops);
    }

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return fabs(d) < 1.0 ? number_double_cdouble_unary(d, number_cdouble_acosec)
                             : num_create_from_double(number_double_acosec(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, number_cdouble_acosec);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf_abs(qf), QF_ONE) ? number_qfloat_qcomplex_unary(qf, qc_acosec)
                                         : num_create_from_qfloat(qf_acosec(qf));
    }
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_acosec, qf_acosec, qc_acosec,
                                                          number_mpfr_acosec_mut, number_mpc_acosec);
}

number_t num_acot(const number_t number)
{
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, number_cdouble_acot);
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_acot, qf_acot, qc_acot,
                                                          number_mpfr_acot_mut, number_mpc_acot);
}

number_t num_atan2(const number_t y, const number_t x)
{
    if (number_kind_value(&y) == NUMBER_MPFR && number_kind_value(&x) == NUMBER_MPFR)
        return number_apply_binary_same_mpfr(&y, &x, number_mpfr_atan2_mut);
    return number_apply_binary_math_with_double(y, x, atan2, qf_atan2, qc_atan2, number_mpfr_atan2_mut, NULL);
}

/* Return the principal inverse sine. */
number_t num_asin(const number_t number)
{
    if (num_is_real(number)) {
        if (num_eq(number, NUM_ONE))
            return NUM_PI_2;
        if (num_eq(number, NUM_NEG_ONE))
            return NUM_NEG_PI_2;
        if (num_eq(number, NUM_HALF))
            return NUM_PI_6;
        if (num_is_zero(number))
            return number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);
    }
    number_kind_t kind = number_kind_value(&number);
    double d;
    qfloat_t qf;

    if (kind != NUMBER_DOUBLE && kind != NUMBER_CDOUBLE && kind != NUMBER_QFLOAT && num_is_real(number) &&
        (num_lt(number, NUM_NEG_ONE) || num_gt(number, NUM_ONE))) {
        const number_unary_math_ops_t ops = {
            .qreal = NULL, .qcomplex = qc_asin, .mpfr = NULL, .mpc_complex = mpc_asin};

        return number_apply_unary_mpc_complex(&number, &ops);
    }

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return d < -1.0 || d > 1.0 ? number_double_cdouble_unary(d, casin) : num_create_from_double(asin(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, casin);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf, qf_from_double(-1.0)) || qf_gt(qf, qf_from_double(1.0))
                   ? number_qfloat_qcomplex_unary(qf, qc_asin)
                   : num_create_from_qfloat(qf_asin(qf));
    }
    return number_apply_nonreal_complex_unary_or_dispatch(number, asin, qf_asin, qc_asin, number_mpfr_asin_mut,
                                                          mpc_asin);
}

/* Return the principal inverse cosine. */
number_t num_acos(const number_t number)
{
    if (num_is_real(number)) {
        if (num_eq(number, NUM_ONE))
            return number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);
        if (num_eq(number, NUM_NEG_ONE))
            return NUM_PI;
        if (num_eq(number, NUM_HALF))
            return NUM_PI_3;
        if (num_is_zero(number))
            return NUM_PI_2;
    }
    number_kind_t kind = number_kind_value(&number);
    double d;
    qfloat_t qf;

    if (kind != NUMBER_DOUBLE && kind != NUMBER_CDOUBLE && kind != NUMBER_QFLOAT && num_is_real(number) &&
        (num_lt(number, NUM_NEG_ONE) || num_gt(number, NUM_ONE))) {
        const number_unary_math_ops_t ops = {
            .qreal = NULL, .qcomplex = qc_acos, .mpfr = NULL, .mpc_complex = mpc_acos};

        return number_apply_unary_mpc_complex(&number, &ops);
    }

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return d < -1.0 || d > 1.0 ? number_double_cdouble_unary(d, cacos) : num_create_from_double(acos(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, cacos);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf, qf_from_double(-1.0)) || qf_gt(qf, qf_from_double(1.0))
                   ? number_qfloat_qcomplex_unary(qf, qc_acos)
                   : num_create_from_qfloat(qf_acos(qf));
    }
    return number_apply_nonreal_complex_unary_or_dispatch(number, acos, qf_acos, qc_acos, number_mpfr_acos_mut,
                                                          mpc_acos);
}

number_t num_arcversin(const number_t number)
{
    number_t arg = num_sub(NUM_ONE, number);
    number_t out = num_acos(arg);

    num_destroy(&arg);
    return out;
}

number_t num_arcvercos(const number_t number)
{
    number_t arg = num_sub(number, NUM_ONE);
    number_t out = num_acos(arg);

    num_destroy(&arg);
    return out;
}

number_t num_arccoversin(const number_t number)
{
    number_t arg = num_sub(NUM_ONE, number);
    number_t out = num_asin(arg);

    num_destroy(&arg);
    return out;
}

number_t num_arccovercos(const number_t number)
{
    number_t arg = num_sub(number, NUM_ONE);
    number_t out = num_asin(arg);

    num_destroy(&arg);
    return out;
}

number_t num_archaversin(const number_t number)
{
    number_t twice = num_mul(NUM_TWO, number);
    number_t arg = num_sub(NUM_ONE, twice);
    number_t out = num_acos(arg);

    num_destroy(&arg);
    num_destroy(&twice);
    return out;
}

number_t num_archavercos(const number_t number)
{
    number_t twice = num_mul(NUM_TWO, number);
    number_t arg = num_sub(twice, NUM_ONE);
    number_t out = num_acos(arg);

    num_destroy(&arg);
    num_destroy(&twice);
    return out;
}

number_t num_archacoversin(const number_t number)
{
    number_t twice = num_mul(NUM_TWO, number);
    number_t arg = num_sub(NUM_ONE, twice);
    number_t out = num_asin(arg);

    num_destroy(&arg);
    num_destroy(&twice);
    return out;
}

number_t num_archacovercos(const number_t number)
{
    number_t twice = num_mul(NUM_TWO, number);
    number_t arg = num_sub(twice, NUM_ONE);
    number_t out = num_asin(arg);

    num_destroy(&arg);
    num_destroy(&twice);
    return out;
}

/* Pure imaginary angles share the exact circular identities of their real coefficient. */
static bool number_hyperbolic_identity(const number_t *number, number_t *sinh_out, number_t *cosh_out)
{
    number_t imaginary, sine, cosine;
    if (!number_try_get_pure_imag(*number, &imaginary))
        return false;
    bool known = number_sincos_identity(imaginary, &sine, &cosine);
    num_destroy(&imaginary);
    if (!known)
        return false;
    if (sinh_out)
        *sinh_out = num_is_zero(sine) ? number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING) : num_mul(NUM_I, sine);
    if (cosh_out)
        *cosh_out = cosine;
    else
        num_destroy(&cosine);
    num_destroy(&sine);
    return true;
}

number_t num_sinh(const number_t number)
{
    number_t out;

    if (number_hyperbolic_identity(&number, &out, NULL))
        return out;

    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, csinh);
    if (number_is_plain_inexact_value(&number))
        return number_apply_nonreal_complex_unary_or_dispatch(number, sinh, qf_sinh, qc_sinh, number_mpfr_sinh_mut,
                                                              mpc_sinh);
    return number_apply_nonreal_complex_unary_or_dispatch(number, sinh, qf_sinh, qc_sinh, number_mpfr_sinh_mut,
                                                          mpc_sinh);
}

number_t num_cosh(const number_t number)
{
    number_t out;

    if (number_hyperbolic_identity(&number, NULL, &out))
        return out;

    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, ccosh);
    if (number_is_plain_inexact_value(&number))
        return number_apply_nonreal_complex_unary_or_dispatch(number, cosh, qf_cosh, qc_cosh, number_mpfr_cosh_mut,
                                                              mpc_cosh);
    return number_apply_nonreal_complex_unary_or_dispatch(number, cosh, qf_cosh, qc_cosh, number_mpfr_cosh_mut,
                                                          mpc_cosh);
}

int num_sinhcosh(const number_t x, number_t *sinh_out, number_t *cosh_out)
{
    const number_vtable_t *vt = number_vt(&x);

    if (!sinh_out || !cosh_out || !number_is_valid_value(&x))
        return -1;
    if (number_hyperbolic_identity(&x, sinh_out, cosh_out))
        return 0;
    if (number_is_plain_mpfr_value(&x) && vt && vt->sinhcosh_value)
        return vt->sinhcosh_value(&x, sinh_out, cosh_out);
    if (vt && vt->sinhcosh_value)
        return vt->sinhcosh_value(&x, sinh_out, cosh_out);
    return -1;
}

number_t num_tanh(const number_t number)
{
    number_t sine, cosine;
    number_t out;

    if (number_hyperbolic_identity(&number, &sine, &cosine)) {
        out = num_is_zero(cosine) ? NUM_NAN : num_div(sine, cosine);
        num_destroy(&cosine);
        num_destroy(&sine);
        return out;
    }

    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, ctanh);
    if (number_is_plain_inexact_value(&number))
        return number_apply_nonreal_complex_unary_or_dispatch(number, tanh, qf_tanh, qc_tanh, number_mpfr_tanh_mut,
                                                              mpc_tanh);
    return number_apply_nonreal_complex_unary_or_dispatch(number, tanh, qf_tanh, qc_tanh, number_mpfr_tanh_mut,
                                                          mpc_tanh);
}

number_t num_sech(const number_t number)
{
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, number_cdouble_sech);
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_sech, qf_sech, qc_sech,
                                                          number_mpfr_sech_mut, number_mpc_sech);
}

number_t num_cosech(const number_t number)
{
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, number_cdouble_cosech);
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_cosech, qf_cosech, qc_cosech,
                                                          number_mpfr_cosech_mut, number_mpc_cosech);
}

number_t num_coth(const number_t number)
{
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, number_cdouble_coth);
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_coth, qf_coth, qc_coth,
                                                          number_mpfr_coth_mut, number_mpc_coth);
}

number_t num_asinh(const number_t number)
{
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, casinh);
    return number_apply_nonreal_complex_unary_or_dispatch(number, asinh, qf_asinh, qc_asinh, number_mpfr_asinh_mut,
                                                          mpc_asinh);
}

number_t num_acosh(const number_t number)
{
    number_kind_t kind = number_kind_value(&number);
    double d;
    qfloat_t qf;

    if (kind != NUMBER_DOUBLE && kind != NUMBER_CDOUBLE && kind != NUMBER_QFLOAT && num_is_real(number) &&
        num_lt(number, NUM_ONE)) {
        const number_unary_math_ops_t ops = {
            .qreal = NULL, .qcomplex = qc_acosh, .mpfr = NULL, .mpc_complex = mpc_acosh};

        return number_apply_unary_mpc_complex(&number, &ops);
    }

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return d < 1.0 ? number_double_cdouble_unary(d, cacosh) : num_create_from_double(acosh(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, cacosh);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf, qf_from_double(1.0)) ? number_qfloat_qcomplex_unary(qf, qc_acosh)
                                              : num_create_from_qfloat(qf_acosh(qf));
    }
    return number_apply_nonreal_complex_unary_or_dispatch(number, acosh, qf_acosh, qc_acosh, number_mpfr_acosh_mut,
                                                          mpc_acosh);
}

number_t num_atanh(const number_t number)
{
    number_kind_t kind = number_kind_value(&number);
    double d;
    qfloat_t qf;

    if (kind != NUMBER_DOUBLE && kind != NUMBER_CDOUBLE && kind != NUMBER_QFLOAT && num_is_real(number) &&
        (num_lt(number, NUM_NEG_ONE) || num_gt(number, NUM_ONE))) {
        const number_unary_math_ops_t ops = {
            .qreal = NULL, .qcomplex = qc_atanh, .mpfr = NULL, .mpc_complex = mpc_atanh};

        return number_apply_unary_mpc_complex(&number, &ops);
    }

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return d < -1.0 || d > 1.0 ? number_double_cdouble_unary(d, catanh) : num_create_from_double(atanh(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, catanh);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_lt(qf, qf_from_double(-1.0)) || qf_gt(qf, qf_from_double(1.0))
                   ? number_qfloat_qcomplex_unary(qf, qc_atanh)
                   : num_create_from_qfloat(qf_atanh(qf));
    }
    return number_apply_nonreal_complex_unary_or_dispatch(number, atanh, qf_atanh, qc_atanh, number_mpfr_atanh_mut,
                                                          mpc_atanh);
}

number_t num_asech(const number_t number)
{
    number_kind_t kind = number_kind_value(&number);
    double d;
    qfloat_t qf;

    if (kind != NUMBER_DOUBLE && kind != NUMBER_CDOUBLE && kind != NUMBER_QFLOAT && num_is_real(number) &&
        (num_le(number, NUM_ZERO) || num_gt(number, NUM_ONE))) {
        const number_unary_math_ops_t ops = {
            .qreal = NULL, .qcomplex = qc_asech, .mpfr = NULL, .mpc_complex = number_mpc_asech};

        return number_apply_unary_mpc_complex(&number, &ops);
    }

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return d <= 0.0 || d > 1.0 ? number_double_cdouble_unary(d, number_cdouble_asech)
                                   : num_create_from_double(number_double_asech(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, number_cdouble_asech);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_le(qf, QF_ZERO) || qf_gt(qf, QF_ONE) ? number_qfloat_qcomplex_unary(qf, qc_asech)
                                                       : num_create_from_qfloat(qf_asech(qf));
    }
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_asech, qf_asech, qc_asech,
                                                          number_mpfr_asech_mut, number_mpc_asech);
}

number_t num_acosech(const number_t number)
{
    if (number_is_cdouble_value(&number))
        return number_apply_cdouble_unary(number, number_cdouble_acosech);
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_acosech, qf_acosech, qc_acosech,
                                                          number_mpfr_acosech_mut, number_mpc_acosech);
}

number_t num_acoth(const number_t number)
{
    number_kind_t kind = number_kind_value(&number);
    double d;
    qfloat_t qf;

    if (kind != NUMBER_DOUBLE && kind != NUMBER_CDOUBLE && kind != NUMBER_QFLOAT && num_is_real(number) &&
        num_ge(number, NUM_NEG_ONE) && num_le(number, NUM_ONE)) {
        const number_unary_math_ops_t ops = {
            .qreal = NULL, .qcomplex = qc_acoth, .mpfr = NULL, .mpc_complex = number_mpc_acoth};

        return number_apply_unary_mpc_complex(&number, &ops);
    }

    if (kind == NUMBER_DOUBLE) {
        d = number_impl_const(&number)->value.d;
        return fabs(d) <= 1.0 ? number_double_cdouble_unary(d, number_cdouble_acoth)
                              : num_create_from_double(number_double_acoth(d));
    }
    if (kind == NUMBER_CDOUBLE)
        return number_apply_cdouble_unary(number, number_cdouble_acoth);
    if (kind == NUMBER_QFLOAT) {
        qf = number_impl_const(&number)->value.qf;
        return qf_le(qf_abs(qf), QF_ONE) ? number_qfloat_qcomplex_unary(qf, qc_acoth)
                                         : num_create_from_qfloat(qf_acoth(qf));
    }
    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_acoth, qf_acoth, qc_acoth,
                                                          number_mpfr_acoth_mut, number_mpc_acoth);
}

/* Preserve the selected real or complex precision when evaluating gamma. */
number_t num_gamma(const number_t number)
{
    return number_apply_nonreal_complex_unary_or_dispatch(number, tgamma, qf_gamma, qc_gamma, number_mpfr_gamma_mut,
                                                          number_mpc_gamma);
}

/* Evaluate real or analytic complex log gamma without a fixed-precision fallback. */
number_t num_lgamma(const number_t number)
{
    return number_apply_nonreal_complex_unary_or_dispatch(number, lgamma, qf_lgamma, qc_lgamma, number_mpfr_lgamma_mut,
                                                          number_mpc_lgamma);
}

static bool number_lgammainv_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)complete;
    if (mpfr_sgn(y) >= 0) {
        /* The selected root is at least two, so the gamma minimum need not be recomputed. */
        mpfr_set_ui(lo, 1, MPFR_RNDN);
    } else {
        mpfr_set_zero(temporary, 1);
        if (!inverse_real(lo, &digamma_root, temporary, NUM_ZERO, accuracy + 32)) return false;
        mpfr_lngamma(temporary, lo, MPFR_RNDN);
        if (mpfr_less_p(y, temporary)) return false;
    }
    mpfr_set_ui(hi, 2, MPFR_RNDN);
    mpfr_set_ui(x, 2, MPFR_RNDN);
    if (mpfr_cmp_ui(y, 2) > 0) {
        mpfr_log(temporary, y, MPFR_RNDN);
        mpfr_div(x, y, temporary, MPFR_RNDN);
        mpfr_add_ui(x, x, 2, MPFR_RNDN);
        mpfr_set(hi, x, MPFR_RNDN);
    }
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t lgamma_root = {
    .forward = num_lgamma,
    .slope = num_digamma,
    .mpfr_forward = mpfr_lngamma,
    .mpfr_slope = mpfr_digamma,
    .increasing = true,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_lgammainv_prepare,
};

static int number_mpfr_lgammainv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &lgamma_root);
}

static int number_mpc_lgammainv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &lgamma_root);
}

static double number_double_lgammainv(double y)
{
    return number_root_double(y, NUM_ZERO, &lgamma_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_lgammainv(number_t y)
{
    return number_apply_root_unary(y, number_double_lgammainv, qf_lgammainv, qc_lgammainv,
                                     number_mpfr_lgammainv_mut, number_mpc_lgammainv_mut);
}

static bool number_lgammainv_m1_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                        mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)complete;
    mpfr_set_zero(lo, 1);
    if (mpfr_sgn(y) >= 0) {
        mpfr_set_ui(hi, 1, MPFR_RNDN);
        mpfr_neg(temporary, y, MPFR_RNDN);
        mpfr_exp(x, temporary, MPFR_RNDN);
    } else {
        mpfr_set_zero(temporary, 1);
        if (!inverse_real(hi, &digamma_root, temporary, NUM_ZERO, accuracy + 32)) return false;
        mpfr_lngamma(temporary, hi, MPFR_RNDN);
        if (mpfr_less_p(y, temporary)) return false;
        mpfr_add_ui(x, hi, 1, MPFR_RNDN);
        mpfr_div_ui(x, x, 2, MPFR_RNDN);
    }
    return mpfr_number_p(x) && mpfr_sgn(x) > 0;
}

static const number_root_problem_t lgamma_m1_root = {
    .forward = num_lgamma,
    .slope = num_digamma,
    .mpfr_forward = mpfr_lngamma,
    .mpfr_slope = mpfr_digamma,
    .increasing = false,
    .anchor = 0.5,
    .prepare = number_lgammainv_m1_prepare,
};

static int number_mpfr_lgammainv_m1_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &lgamma_m1_root);
}

static int number_mpc_lgammainv_m1_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &lgamma_m1_root);
}

static double number_double_lgammainv_m1(double y)
{
    return number_root_double(y, NUM_ZERO, &lgamma_m1_root);
}

/* Invert log gamma on the decreasing positive branch without exponentiating its target. */
number_t num_lgammainv_m1(number_t y)
{
    return number_apply_root_unary(y, number_double_lgammainv_m1, qf_lgammainv_m1, qc_lgammainv_m1,
                                    number_mpfr_lgammainv_m1_mut, number_mpc_lgammainv_m1_mut);
}

number_t num_digamma(const number_t number)
{
    return number_apply_nonreal_complex_unary_or_dispatch(number, NULL, qf_digamma, qc_digamma, number_mpfr_digamma_mut,
                                                          number_mpc_digamma_mut);
}

static bool number_digammainv_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)lo;
    (void)temporary;
    (void)accuracy;
    (void)complete;
    if (mpfr_cmp_si(y, -2) < 0) { mpfr_ui_div(x, 1, y, MPFR_RNDN); mpfr_neg(x, x, MPFR_RNDN); }
    else { mpfr_exp(x, y, MPFR_RNDN); mpfr_add_d(x, x, 0.5, MPFR_RNDN); }
    if (mpfr_cmp_ui(x, 1) > 0) mpfr_mul_ui(hi, x, 2, MPFR_RNDN);
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static int root_real_trigamma(mpfr_ptr out, mpfr_srcptr x, mpfr_rnd_t rounding)
{
    mpfr_set(out, x, rounding);
    return number_mpfr_trigamma_mut(out);
}

static const number_root_problem_t digamma_root = {
    .forward = num_digamma,
    .slope = num_trigamma,
    .mpfr_forward = mpfr_digamma,
    .mpfr_slope = root_real_trigamma,
    .increasing = true,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_digammainv_prepare,
};

static int number_mpfr_digammainv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &digamma_root);
}

static int number_mpc_digammainv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &digamma_root);
}

static double number_double_digammainv(double y)
{
    return number_root_double(y, NUM_ZERO, &digamma_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_digammainv(number_t y)
{
    return number_apply_root_unary(y, number_double_digammainv, qf_digammainv, qc_digammainv,
                                     number_mpfr_digammainv_mut, number_mpc_digammainv_mut);
}

/* Evaluate q-digamma through the qfloat or qcomplex backend. */
number_t number_qdigamma(const number_t q, const number_t z)
{
    if (num_is_nan(q) || num_is_nan(z))
        return num_clone(NUM_NAN);
    if (!num_is_real(q) || !num_is_real(z))
        return num_create_from_qcomplex(
            qc_qdigamma(number_value_to_qcomplex(&q), number_value_to_qcomplex(&z)));
    return num_create_from_qfloat(qf_qdigamma(number_value_to_qfloat(&q), number_value_to_qfloat(&z)));
}

/* Preserve the conventional num_ spelling for q-digamma. */
number_t num_qdigamma(const number_t q, const number_t z)
{
    return number_qdigamma(q, z);
}

/* Evaluate the first polygamma without narrowing multiprecision operands. */
number_t num_trigamma(const number_t number)
{
    if (num_is_real(number) && num_is_inf(number) && num_get_sign(number) > 0)
        return number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);

    return number_apply_nonreal_complex_unary_or_dispatch(number, NULL, qf_trigamma, qc_trigamma,
                                                          number_mpfr_trigamma_mut, number_mpc_trigamma_mut);
}

static bool number_trigammainv_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)lo;
    (void)temporary;
    (void)accuracy;
    (void)complete;
    if (mpfr_sgn(y) <= 0) return false;
    if (mpfr_cmp_ui(y, 1) > 0) { mpfr_sqrt(x, y, MPFR_RNDN); mpfr_ui_div(x, 1, x, MPFR_RNDN); }
    else mpfr_ui_div(x, 1, y, MPFR_RNDN);
    if (mpfr_cmp_ui(x, 1) > 0) mpfr_mul_ui(hi, x, 2, MPFR_RNDN);
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t trigamma_root = {
    .forward = num_trigamma,
    .slope = num_tetragamma,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_trigammainv_prepare,
};

static int number_mpfr_trigammainv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &trigamma_root);
}

static int number_mpc_trigammainv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &trigamma_root);
}

static double number_double_trigammainv(double y)
{
    return number_root_double(y, NUM_ZERO, &trigamma_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_trigammainv(number_t y)
{
    return number_apply_root_unary(y, number_double_trigammainv, qf_trigammainv, qc_trigammainv,
                                     number_mpfr_trigammainv_mut, number_mpc_trigammainv_mut);
}

/* Evaluate the second polygamma through the same guarded asymptotic kernel. */
number_t num_tetragamma(const number_t number)
{
    if (num_is_real(number) && num_is_inf(number) && num_get_sign(number) > 0)
        return number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);

    return number_apply_nonreal_complex_unary_or_dispatch(number, NULL, qf_tetragamma, qc_tetragamma,
                                                          number_mpfr_tetragamma_mut, number_mpc_tetragamma_mut);
}

static number_t number_polygamma_three(number_t x)
{
    NUM_SCOPE(scope);
    if (num_gt(num_real_part(x), NUM_ZERO))
        return number_scope_result(&scope, num_polygamma(3, x));
    return number_scope_result(&scope, num_mul(num_create_from_long(6), num_zetah(num_create_from_long(4), x)));
}

static bool number_tetragammainv_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)lo;
    (void)accuracy;
    (void)complete;
    if (mpfr_sgn(y) >= 0) return false;
    mpfr_neg(temporary, y, MPFR_RNDN);
    if (mpfr_cmp_ui(temporary, 1) > 0) {
        mpfr_ui_div(x, 2, temporary, MPFR_RNDN);
        mpfr_cbrt(x, x, MPFR_RNDN);
    } else {
        mpfr_ui_div(x, 1, temporary, MPFR_RNDN);
        mpfr_sqrt(x, x, MPFR_RNDN);
    }
    if (mpfr_cmp_ui(x, 1) > 0) mpfr_mul_ui(hi, x, 2, MPFR_RNDN);
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t tetragamma_root = {
    .forward = num_tetragamma,
    .slope = number_polygamma_three,
    .increasing = true,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_tetragammainv_prepare,
};

static int number_mpfr_tetragammainv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &tetragamma_root);
}

static int number_mpc_tetragammainv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &tetragamma_root);
}

static double number_double_tetragammainv(double y)
{
    return number_root_double(y, NUM_ZERO, &tetragamma_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_tetragammainv(number_t y)
{
    return number_apply_root_unary(y, number_double_tetragammainv, qf_tetragammainv, qc_tetragammainv,
                                     number_mpfr_tetragammainv_mut, number_mpc_tetragammainv_mut);
}

/* Evaluate polygamma orders through the ordinary real or complex scalar kernels. */
number_t num_polygamma(unsigned int order, const number_t number)
{
    number_kind_t kind;
    number_t *promoted = NULL;
    number_mpfr_t *copy = NULL;
    number_t *wrapped = NULL;

    if (order == 0u)
        return num_digamma(number);
    if (num_is_real(number) && num_is_inf(number) && num_get_sign(number) > 0)
        return number_with_display(NUM_ZERO, NUM_DISPLAY_FLOATING);
    if (order == 1u)
        return num_trigamma(number);
    if (order == 2u)
        return num_tetragamma(number);
    kind = number_kind_value(&number);
    if ((kind == NUMBER_COMPLEX || kind == NUMBER_CDOUBLE) && num_is_real(number)) {
        number_t real = num_real_part(number);
        number_t result = num_polygamma(order, real);
        num_destroy(&real);
        return result;
    }
    if (kind == NUMBER_COMPLEX) {
        const complex_t *value = number_impl_const(&number)->value.cx;
        size_t precision_bits = num_get_prec_bits(number);
        mpc_t in;
        mpc_t out;
        number_t result = number_invalid();

        if (precision_bits == 0u)
            precision_bits = num_get_default_prec_bits();
        mpc_init2(in, (mpfr_prec_t)precision_bits);
        mpc_init2(out, (mpfr_prec_t)precision_bits);
        if (number_complex_get_mpc(in, value, precision_bits) == 0 &&
            number_mpc_polygamma_order(out, in, order, MPC_RNDNN) == 0)
            result = number_take_mpc_complex_result(out, precision_bits);
        mpc_clear(out);
        mpc_clear(in);
        return result;
    }
    if (!num_is_real(number))
        return num_create_from_qcomplex(qc_polygamma(order, number_value_to_qcomplex(&number)));

    if (kind == NUMBER_QFLOAT)
        return num_create_from_qfloat(qf_polygamma(order, number_impl_const(&number)->value.qf));
    if (kind == NUMBER_QCOMPLEX)
        return num_create_from_qcomplex(qc_polygamma(order, number_impl_const(&number)->value.qc));
    if (kind == NUMBER_MPFR) {
        copy = number_mpfr_clone(number_impl_const(&number)->value.mpfr);
        if (!copy || number_mpfr_ensure(copy, num_get_prec_bits(number)) != 0 ||
            number_mpfr_polygamma_order_mut(copy->value, order) != 0) {
            number_mpfr_free(copy);
            return number_invalid();
        }
        wrapped = number_wrap_mpfr(copy);
        return wrapped ? number_take(wrapped) : number_invalid();
    }

    promoted = number_coerce(&number, NUMBER_MPFR);
    if (!promoted || number_mpfr_ensure(number_impl(promoted)->value.mpfr, num_get_prec_bits(*promoted)) != 0 ||
        number_mpfr_polygamma_order_mut(number_impl(promoted)->value.mpfr->value, order) != 0) {
        number_box_free(promoted);
        return number_invalid();
    }
    return number_take(promoted);
}

/* Evaluate the Riemann zeta function while preserving the selected numeric backend. */
number_t num_zeta(const number_t number)
{
    if (num_is_nan(number))
        return NUM_NAN;
    if (num_is_real(number) && num_is_inf(number))
        return num_get_sign(number) > 0 ? num_clone(NUM_ONE) : NUM_NAN;

    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_zeta, qf_zeta, qc_zeta,
                                                          number_mpfr_zeta_mut, number_mpc_zeta_mut);
}

static bool number_zetainv_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)accuracy;
    (void)complete;
    mpfr_set_ui(lo, 1, MPFR_RNDN);
    mpfr_set_ui(hi, 2, MPFR_RNDN);
    mpfr_set_d(x, 1.5, MPFR_RNDN);
    if (mpfr_cmp_ui(y, 1) <= 0) return false;
    if (mpfr_cmp_ui(y, 2) < 0) {
        mpfr_sub_ui(temporary, y, 1, MPFR_RNDN);
        mpfr_log2(x, temporary, MPFR_RNDN);
        mpfr_neg(x, x, MPFR_RNDN);
        if (mpfr_cmp_ui(x, 2) < 0) mpfr_set_ui(x, 2, MPFR_RNDN);
        mpfr_add_ui(hi, x, 1, MPFR_RNDN);
    }
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t zeta_root = {
    .forward = num_zeta,
    .slope = num_zetap,
    .value_slope = num_zeta_pair,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_zetainv_prepare,
};

static int number_mpfr_zetainv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &zeta_root);
}

static int number_mpc_zetainv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &zeta_root);
}

static double number_double_zetainv(double y)
{
    return number_root_double(y, NUM_ZERO, &zeta_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_zetainv(number_t y)
{
    if (num_is_real(y) && num_is_finite(y) && num_le(y, NUM_ONE))
        return num_zetainvn(y, NUM_ONE);
    return number_apply_root_unary(y, number_double_zetainv, qf_zetainv, qc_zetainv,
                                     number_mpfr_zetainv_mut, number_mpc_zetainv_mut);
}

/* Select a non-real inverse by height, with an exactly integral non-zero ordinal. */
number_t num_zetainvn(number_t y, number_t n)
{
    int index;
    if (!num_is_finite(y) || !number_try_get_exact_int(n, &index) || !index)
        return NUM_NAN;
    return number_zetainvn_value(y, index);
}

/* Share the finite sum and analytic Euler–Maclaurin recurrence between zeta and its derivative. */
number_t num_zeta_pair(const number_t number, number_t *derivative)
{
    if (!derivative) return num_zeta(number);
    *derivative = NUM_NAN;
    number_math_family_t family = number_math_family_value(&number);
    if (!num_is_finite(number) || family < NUMBER_MATH_MPFR) {
        *derivative = num_zetap(number);
        return num_zeta(number);
    }
    size_t bits = num_get_prec_bits(number);
    if (!bits) bits = num_get_default_prec_bits();
    number_t value = NUM_NAN;
    if (family == NUMBER_MATH_MPFR) {
        number_t *input = number_coerce(&number, NUMBER_MPFR);
        mpfr_t sum, slope;
        mpfr_inits2(bits, sum, slope, (mpfr_ptr)0);
        int status = input ? number_zeta_real(sum, slope, number_impl_const(input)->value.mpfr->value,
            NULL, number_bernoulli_term_budget(bits), NUMBER_POLYGAMMA_TERM_GUARD_BITS) : -1;
        if (!status) {
            value = number_take(number_wrap_mpfr(number_mpfr_from_mpfr(sum, bits)));
            *derivative = number_take(number_wrap_mpfr(number_mpfr_from_mpfr(slope, bits)));
        }
        mpfr_clears(sum, slope, (mpfr_ptr)0);
        number_box_free(input);
    } else {
        number_t *input = number_coerce(&number, NUMBER_COMPLEX);
        mpc_t argument, sum, slope;
        mpc_init2(argument, bits); mpc_init2(sum, bits); mpc_init2(slope, bits);
        if (input && !number_complex_get_mpc(argument, number_impl_const(input)->value.cx, bits) &&
            !number_mpc_zeta_pair(sum, slope, argument, MPC_RNDNN)) {
            value = number_take_mpc_complex_result(sum, bits);
            *derivative = number_take_mpc_complex_result(slope, bits);
        }
        mpc_clear(slope); mpc_clear(sum); mpc_clear(argument);
        number_box_free(input);
    }
    return value;
}

/* Evaluate the Hurwitz zeta function while preserving the selected numeric backend. */
number_t num_zetah(const number_t s, const number_t a)
{
    if (num_is_nan(s) || num_is_nan(a))
        return NUM_NAN;
    if (num_is_real(a) && num_is_inf(a)) {
        if (num_get_sign(a) < 0) return NUM_NAN;
        number_t one = num_clone(NUM_ONE);
        number_t result = num_gt(s, one) ? num_clone(NUM_ZERO) : NUM_NAN;

        num_destroy(&one);
        return result;
    }
    return number_apply_binary_math_with_double(s, a, number_double_zetah, qf_zetah, qc_zetah,
                                                number_mpfr_zetah_mut, number_mpc_zetah_mut);
}

/* Share the ordinary Hurwitz series and order derivative at the wider operand precision. */
static number_t number_zetah_pair(number_t s, number_t a, number_t *derivative)
{
    *derivative = NUM_NAN;
    size_t bits = num_get_prec_bits(s), other = num_get_prec_bits(a);
    if (bits < other) bits = other;
    if (!bits) bits = num_get_default_prec_bits();
    number_t value = NUM_NAN;
    if (num_is_real(s) && num_is_real(a)) {
        mpfr_t order, shift, sum, slope;
        mpfr_inits2((mpfr_prec_t)bits, order, shift, sum, slope, (mpfr_ptr)0);
        if (inverse_real_copy(order, s) && inverse_real_copy(shift, a) &&
            !number_zeta_real(sum, slope, order, shift, number_bernoulli_term_budget(bits),
                              NUMBER_POLYGAMMA_TERM_GUARD_BITS)) {
            value = inverse_real_number(sum);
            *derivative = inverse_real_number(slope);
        }
        mpfr_clears(order, shift, sum, slope, (mpfr_ptr)0);
    } else {
        mpc_t order, shift, sum, slope;
        mpc_init2(order, (mpfr_prec_t)bits); mpc_init2(shift, (mpfr_prec_t)bits);
        mpc_init2(sum, (mpfr_prec_t)bits); mpc_init2(slope, (mpfr_prec_t)bits);
        if (inverse_complex_copy(order, s) && inverse_complex_copy(shift, a) &&
            !number_mpc_zetah_pair(sum, slope, order, shift, MPC_RNDNN)) {
            value = number_take_mpc_complex_result(sum, bits);
            *derivative = number_take_mpc_complex_result(slope, bits);
        }
        mpc_clear(order); mpc_clear(shift); mpc_clear(sum); mpc_clear(slope);
    }
    return value;
}

static bool root_hurwitz_s_parameter(number_t a)
{
    return num_is_real(a) && num_ge(a, NUM_ONE);
}

static bool root_hurwitz_a_parameter(number_t s)
{
    return num_is_real(s) && num_gt(s, NUM_ONE);
}

static number_t root_hurwitz_a_slope(number_t x, number_t s)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_neg(num_mul(s, num_zetah(num_add(s, NUM_ONE), x))));
}

static bool number_invzetah_s_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)temporary;
    (void)accuracy;
    (void)complete;
    mpfr_set_ui(lo, 1, MPFR_RNDN);
    mpfr_set_ui(hi, 2, MPFR_RNDN);
    mpfr_set_d(x, 1.5, MPFR_RNDN);
    if (mpfr_sgn(y) <= 0 || (num_cmp(parameter, NUM_ONE) == 0 && mpfr_cmp_ui(y, 1) <= 0)) return false;
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t zetah_s_root = {
    .binary_forward = num_zetah,
    .binary_slope = num_zatahp,
    .binary_value_slope = number_zetah_pair,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_invzetah_s_prepare,
    .parameter_valid = root_hurwitz_s_parameter,
};

static int number_mpfr_invzetah_s_mut(mpfr_t y, const mpfr_t parameter)
{
    NUM_SCOPE(scope);
    return number_root_mpfr(y, inverse_real_number(parameter), &zetah_s_root);
}

static int number_mpc_invzetah_s_mut(mpc_ptr out, mpc_srcptr y, mpc_srcptr parameter, mpc_rnd_t rnd)
{
    NUM_SCOPE(scope);
    number_t fixed = number_take(number_wrap_complex_mpc(parameter, (size_t)mpc_get_prec(parameter)));
    return number_root_mpc(out, y, fixed, rnd, &zetah_s_root);
}

static double number_double_invzetah_s(double y, double parameter)
{
    NUM_SCOPE(scope);
    return number_root_double(y, num_create_from_double(parameter), &zetah_s_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_invzetah_s(number_t y, number_t a)
{
    return number_apply_root_binary(y, a, number_double_invzetah_s, qf_invzetah_s, qc_invzetah_s,
                                     number_mpfr_invzetah_s_mut, number_mpc_invzetah_s_mut);
}

static bool number_invzetah_a_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)lo;
    (void)hi;
    (void)x;
    (void)temporary;
    (void)accuracy;
    (void)complete;
    if (mpfr_sgn(y) <= 0) return false;
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t zetah_a_root = {
    .binary_forward = num_zetah,
    .binary_slope = root_hurwitz_a_slope,
    .second_argument = true,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_invzetah_a_prepare,
    .parameter_valid = root_hurwitz_a_parameter,
};

static int number_mpfr_invzetah_a_mut(mpfr_t y, const mpfr_t parameter)
{
    NUM_SCOPE(scope);
    return number_root_mpfr(y, inverse_real_number(parameter), &zetah_a_root);
}

static int number_mpc_invzetah_a_mut(mpc_ptr out, mpc_srcptr y, mpc_srcptr parameter, mpc_rnd_t rnd)
{
    NUM_SCOPE(scope);
    number_t fixed = number_take(number_wrap_complex_mpc(parameter, (size_t)mpc_get_prec(parameter)));
    return number_root_mpc(out, y, fixed, rnd, &zetah_a_root);
}

static double number_double_invzetah_a(double y, double parameter)
{
    NUM_SCOPE(scope);
    return number_root_double(y, num_create_from_double(parameter), &zetah_a_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_invzetah_a(number_t y, number_t s)
{
    return number_apply_root_binary(y, s, number_double_invzetah_a, qf_invzetah_a, qc_invzetah_a,
                                     number_mpfr_invzetah_a_mut, number_mpc_invzetah_a_mut);
}

/* Evaluate the first Riemann zeta derivative while preserving the selected numeric backend. */
number_t num_zetap(const number_t number)
{
    if (num_is_nan(number))
        return NUM_NAN;
    if (num_is_real(number) && num_is_inf(number))
        return num_get_sign(number) > 0 ? num_clone(NUM_ZERO) : NUM_NAN;

    return number_apply_nonreal_complex_unary_or_dispatch(number, number_double_zetap, qf_zetap,
                                                          qc_zetap, number_mpfr_zetap_mut,
                                                          number_mpc_zetap_mut);
}

/* The finite difference only supplies a Newton slope; acceptance uses the unmodified forward residual. */
static number_t number_zetap_slope(number_t x)
{
    NUM_SCOPE(scope);
    size_t bits = num_get_effective_prec_bits(x);
    number_t scale = num_abs(num_sub(x, NUM_ONE));
    if (num_is_zero(scale)) return number_scope_result(&scope, num_clone(NUM_NAN));
    if (num_gt(scale, NUM_ONE)) scale = NUM_ONE;
    number_t h = num_ldexp(scale, -(int)(bits / 3));
    number_t difference = num_sub(num_zetap(num_add(x, h)), num_zetap(num_sub(x, h)));
    return number_scope_result(&scope, num_div(difference, num_mul(num_create_from_long(2), h)));
}

/* Supply guarded numerical evaluation of a formal second zeta derivative. */
number_t number_zeta_second_derivative(number_t x)
{
    NUM_SCOPE(scope);
    size_t target = num_get_effective_prec_bits(x);
    if (target < 53) target = 53;
    if (target > 32768 || !num_is_finite(x) || !inverse_checkpoint())
        return number_scope_result(&scope, num_clone(NUM_NAN));
    size_t work = 2 * target + 160;
    number_t argument = NUM_NAN;
    if (num_is_real(x)) {
        mpfr_t value;
        mpfr_init2(value, (mpfr_prec_t)work);
        if (inverse_real_copy(value, x)) argument = inverse_real_number(value);
        mpfr_clear(value);
    } else {
        mpc_t value;
        mpc_init2(value, (mpfr_prec_t)work);
        if (inverse_complex_copy(value, x)) argument = number_take(number_wrap_complex_mpc(value, work));
        mpc_clear(value);
    }
    number_t result = number_zetap_slope(argument);
    if (num_set_prec_bits(&result, target) != 0) result = num_clone(NUM_NAN);
    return number_scope_result(&scope, result);
}

static bool number_zetapinv_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)temporary;
    (void)accuracy;
    (void)complete;
    mpfr_set_ui(lo, 1, MPFR_RNDN);
    mpfr_set_ui(hi, 2, MPFR_RNDN);
    mpfr_set_d(x, 1.5, MPFR_RNDN);
    if (mpfr_sgn(y) >= 0) return false;
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t zetap_root = {
    .forward = num_zetap,
    .slope = number_zetap_slope,
    .increasing = true,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_zetapinv_prepare,
};

static int number_mpfr_zetapinv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &zetap_root);
}

static int number_mpc_zetapinv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &zetap_root);
}

static double number_double_zetapinv(double y)
{
    return number_root_double(y, NUM_ZERO, &zetap_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_zetapinv(number_t y)
{
    return number_apply_root_unary(y, number_double_zetapinv, qf_zetapinv, qc_zetapinv,
                                     number_mpfr_zetapinv_mut, number_mpc_zetapinv_mut);
}

/* Evaluate the first Hurwitz zeta derivative while preserving the selected numeric backend. */
number_t num_zatahp(const number_t s, const number_t a)
{
    if (num_is_nan(s) || num_is_nan(a))
        return NUM_NAN;
    if (num_is_real(a) && num_is_inf(a)) {
        if (num_get_sign(a) < 0) return NUM_NAN;
        number_t one = num_clone(NUM_ONE);
        number_t result = num_gt(s, one) ? num_clone(NUM_ZERO) : NUM_NAN;

        num_destroy(&one);
        return result;
    }
    return number_apply_binary_math_with_double(s, a, number_double_zatahp, qf_zatahp, qc_zatahp,
                                                number_mpfr_zatahp_mut, number_mpc_zatahp_mut);
}

static mpfr_prec_t number_polylog_target_bits(mpfr_prec_t precision)
{
    mpfr_prec_t bits = precision > 0 ? precision : 128;
    return bits > MPFR_PREC_MAX - 16 ? MPFR_PREC_MAX : bits + 16;
}

static int number_mpfr_polylog_series_int(mpfr_t out, int order, const mpfr_t z)
{
    if (order >= 2 && number_mpfr_polylog_blocks(out, (unsigned)order, z)) return 0;
    mpfr_prec_t precision = mpfr_get_prec(out);
    mpfr_t sum, term, add, denom, abs_add, abs_sum, threshold;

    if (order < 0)
        return -1;
    if (!mpfr_number_p(z)) { mpfr_set_nan(out); return 0; }

    mpfr_inits2(precision, sum, term, add, denom, abs_add, abs_sum, threshold, (mpfr_ptr)0);
    mpfr_prec_t target_bits = number_polylog_target_bits(precision);
    mpfr_set_zero(sum, 0);
    mpfr_set(term, z, MPFR_RNDN);

    for (unsigned long k = 1ul; k < NUMBER_POLYLOG_SERIES_MAX_TERMS; ++k) {
        unsigned long small = number_series_integer_power(k, (unsigned long)order);
        if (small) mpfr_div_ui(add, term, small, MPFR_RNDN);
        else {
            mpfr_ui_pow_ui(denom, k, (unsigned long)order, MPFR_RNDN);
            mpfr_div(add, term, denom, MPFR_RNDN);
        }
        mpfr_add(sum, sum, add, MPFR_RNDN);

        mpfr_abs(abs_add, add, MPFR_RNDN);
        mpfr_abs(abs_sum, sum, MPFR_RNDN);
        mpfr_add_ui(threshold, abs_sum, 1u, MPFR_RNDD);
        if (number_series_small(abs_add, threshold, target_bits, 0u)) {
            mpfr_set(out, sum, MPFR_RNDN);
            mpfr_clears(sum, term, add, denom, abs_add, abs_sum, threshold, (mpfr_ptr)0);
            return 0;
        }

        mpfr_mul(term, term, z, MPFR_RNDN);
    }

    mpfr_set(out, sum, MPFR_RNDN);
    mpfr_clears(sum, term, add, denom, abs_add, abs_sum, threshold, (mpfr_ptr)0);
    return 0;
}

static int number_mpfr_polylog_int_mut(mpfr_t value, int order)
{
    mpfr_prec_t precision = mpfr_get_prec(value);
    mpfr_t tmp, abs_value, cutoff;
    int rc = 0;

    if (order < 0)
        return -1;
    if (order == 0) {
        mpfr_init2(tmp, precision);
        mpfr_ui_sub(tmp, 1u, value, MPFR_RNDN);
        mpfr_div(value, value, tmp, MPFR_RNDN);
        mpfr_clear(tmp);
        return 0;
    }
    if (order == 1) {
        mpfr_init2(tmp, precision);
        mpfr_ui_sub(tmp, 1u, value, MPFR_RNDN);
        mpfr_log(value, tmp, MPFR_RNDN);
        mpfr_neg(value, value, MPFR_RNDN);
        mpfr_clear(tmp);
        return 0;
    }
    if (order == 2)
        return number_mpfr_dilog_mut(value);

    mpfr_inits2(precision, tmp, abs_value, cutoff, (mpfr_ptr)0);
    mpfr_abs(abs_value, value, MPFR_RNDN);
    mpfr_set_d(cutoff, 0.95, MPFR_RNDN);
    if (mpfr_cmp(abs_value, cutoff) >= 0) {
        mpfr_set_nan(value);
        rc = 0;
    } else {
        mpfr_set(tmp, value, MPFR_RNDN);
        rc = number_mpfr_polylog_series_int(value, order, tmp);
    }
    mpfr_clears(tmp, abs_value, cutoff, (mpfr_ptr)0);
    return rc;
}

static int number_mpc_polylog_series_int(mpc_ptr out, int order, mpc_srcptr z, mpc_rnd_t rnd)
{
    if (rnd == MPC_RNDNN && order >= 2 && number_mpc_polylog_blocks(out, (unsigned)order, z)) return 0;
    mpfr_prec_t precision = mpc_get_prec(out);
    mpc_t sum, term, add;
    mpfr_t denom, abs_add, abs_sum, threshold;

    if (order < 0)
        return -1;
    if (!mpfr_number_p(mpc_realref(z)) || !mpfr_number_p(mpc_imagref(z))) { mpc_set_nan(out); return 0; }

    mpc_init2(sum, precision);
    mpc_init2(term, precision);
    mpc_init2(add, precision);
    mpfr_inits2(precision, denom, abs_add, abs_sum, threshold, (mpfr_ptr)0);
    mpfr_prec_t target_bits = number_polylog_target_bits(precision);
    mpc_set_ui_ui(sum, 0u, 0u, rnd);
    mpc_set(term, z, rnd);

    for (unsigned long k = 1ul; k < NUMBER_POLYLOG_SERIES_MAX_TERMS; ++k) {
        unsigned long small = number_series_integer_power(k, (unsigned long)order);
        if (small) mpc_div_ui(add, term, small, rnd);
        else {
            mpfr_ui_pow_ui(denom, k, (unsigned long)order, MPFR_RNDN);
            mpc_div_fr(add, term, denom, rnd);
        }
        mpc_add(sum, sum, add, rnd);

        number_mpc_abs_upper(abs_add, add);
        number_mpc_abs_lower(abs_sum, sum);
        mpfr_add_ui(threshold, abs_sum, 1u, MPFR_RNDD);
        if (number_series_small(abs_add, threshold, target_bits, 0u)) {
            mpc_set(out, sum, rnd);
            mpc_clear(add);
            mpc_clear(term);
            mpc_clear(sum);
            mpfr_clears(denom, abs_add, abs_sum, threshold, (mpfr_ptr)0);
            return 0;
        }

        mpc_mul(term, term, z, rnd);
    }

    mpc_set(out, sum, rnd);
    mpc_clear(add);
    mpc_clear(term);
    mpc_clear(sum);
    mpfr_clears(denom, abs_add, abs_sum, threshold, (mpfr_ptr)0);
    return 0;
}

static int number_mpc_Ei(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd)
{
    if (!mpfr_number_p(mpc_realref(z)) || !mpfr_number_p(mpc_imagref(z))) {
        mpfr_set_nan(mpc_realref(out));
        mpfr_set_nan(mpc_imagref(out));
        return 0;
    }
    mpfr_prec_t target_precision = mpc_get_prec(out);
    mpfr_prec_t work_precision = target_precision + NUMBER_EI_GUARD_BITS;
    mpc_t work_z;
    mpc_t sum;
    mpc_t term;
    mpfr_t euler;
    mpfr_t term_magnitude;
    mpfr_t sum_magnitude;

    mpc_init2(work_z, work_precision);
    mpc_init2(sum, work_precision);
    mpc_init2(term, work_precision);
    mpfr_inits2(work_precision, euler, term_magnitude, sum_magnitude, (mpfr_ptr)0);

    mpc_set(work_z, z, MPC_RNDNN);
    mpc_log(sum, work_z, MPC_RNDNN);
    mpfr_const_euler(euler, MPFR_RNDN);
    mpfr_add(mpc_realref(sum), mpc_realref(sum), euler, MPFR_RNDN);
    mpc_set(term, work_z, MPC_RNDNN);

    for (unsigned long k = 1ul; k < NUMBER_EI_SERIES_MAX_TERMS; ++k) {
        unsigned long next = k + 1ul;

        mpc_add(sum, sum, term, MPC_RNDNN);
        number_mpc_abs_upper(term_magnitude, term);
        number_mpc_abs_lower(sum_magnitude, sum);
        if (!mpfr_number_p(term_magnitude) || !mpfr_number_p(sum_magnitude) ||
            number_special_series_converged(term_magnitude, sum_magnitude, target_precision))
            break;

        mpc_mul_ui(term, term, k, MPC_RNDNN);
        mpc_mul(term, term, work_z, MPC_RNDNN);
        mpc_div_ui(term, term, next * next, MPC_RNDNN);
    }

    mpc_set(out, sum, rnd);
    mpfr_clears(sum_magnitude, term_magnitude, euler, (mpfr_ptr)0);
    mpc_clear(term);
    mpc_clear(sum);
    mpc_clear(work_z);
    return 0;
}

static int number_mpc_E1(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd)
{
    mpfr_prec_t precision = mpc_get_prec(out);
    int side = mpfr_sgn(mpc_imagref(z));
    mpc_t negative;
    int status;

    mpc_init2(negative, precision);
    mpc_neg(negative, z, MPC_RNDNN);
    status = number_mpc_Ei(out, negative, rnd);
    if (status == 0) {
        mpc_neg(out, out, rnd);
        /* E1(z) = -Ei(-z) - i*pi*sign(Im(z)) away from the real axis. */
        if (side) {
            mpfr_t correction;
            mpfr_init2(correction, precision);
            mpfr_const_pi(correction, MPFR_RNDN);
            if (side < 0)
                mpfr_neg(correction, correction, MPFR_RNDN);
            mpfr_sub(mpc_imagref(out), mpc_imagref(out), correction, MPC_RND_IM(rnd));
            mpfr_clear(correction);
        }
    }
    mpc_clear(negative);
    return status;
}

/* Evaluate the principal complex dilogarithm for shared native special-function consumers. */
int number_mpc_dilog(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd)
{
    mpfr_prec_t precision = mpc_get_prec(out);
    mpfr_t abs_z, abs_one_minus_z, pi2_over_6;
    mpc_t inv_z, log_neg_z, log_sq, half_log_sq, inner, one_minus_z;
    mpc_t log_z, log_one_minus_z, log_product, pi2_complex;

    if (mpfr_nan_p(mpc_realref(z)) || mpfr_nan_p(mpc_imagref(z))) { mpc_set_nan(out); return 0; }
    if (mpc_cmp_si_si(z, 0l, 0l) == 0) {
        mpc_set_ui_ui(out, 0u, 0u, rnd);
        return 0;
    }
    if (mpc_cmp_si_si(z, 1l, 0l) == 0) {
        mpfr_init2(pi2_over_6, precision);
        mpfr_const_pi(pi2_over_6, MPFR_RNDN);
        mpfr_mul(pi2_over_6, pi2_over_6, pi2_over_6, MPFR_RNDN);
        mpfr_div_ui(pi2_over_6, pi2_over_6, 6u, MPFR_RNDN);
        mpc_set_fr(out, pi2_over_6, rnd);
        mpfr_clear(pi2_over_6);
        return 0;
    }
    if (mpfr_zero_p(mpc_imagref(z)) && mpfr_cmp_ui(mpc_realref(z), 1u) <= 0) {
        mpfr_li2(mpc_realref(out), mpc_realref(z), MPFR_RNDN);
        mpfr_set_zero(mpc_imagref(out), 0);
        return 0;
    }

    mpfr_inits2(precision, abs_z, abs_one_minus_z, pi2_over_6, (mpfr_ptr)0);
    mpc_init2(inv_z, precision);
    mpc_init2(log_neg_z, precision);
    mpc_init2(log_sq, precision);
    mpc_init2(half_log_sq, precision);
    mpc_init2(inner, precision);
    mpc_init2(one_minus_z, precision);
    mpc_init2(log_z, precision);
    mpc_init2(log_one_minus_z, precision);
    mpc_init2(log_product, precision);
    mpc_init2(pi2_complex, precision);
    mpc_abs(abs_z, z, MPFR_RNDN);
    mpc_ui_sub(one_minus_z, 1u, z, rnd);
    mpc_abs(abs_one_minus_z, one_minus_z, MPFR_RNDN);
    bool reflect = mpfr_cmp_d(abs_one_minus_z, 0.9) < 0 && mpfr_less_p(abs_one_minus_z, abs_z);

    if (mpfr_cmp_ui(abs_z, 1u) > 0 && !reflect) {
        mpc_ui_div(inv_z, 1u, z, rnd);
        mpc_neg(log_neg_z, z, rnd);
        mpc_log(log_neg_z, log_neg_z, rnd);
        mpc_mul(log_sq, log_neg_z, log_neg_z, rnd);
        mpc_div_ui(half_log_sq, log_sq, 2u, rnd);
        number_mpc_dilog(inner, inv_z, rnd);
        mpfr_const_pi(pi2_over_6, MPFR_RNDN);
        mpfr_mul(pi2_over_6, pi2_over_6, pi2_over_6, MPFR_RNDN);
        mpfr_div_ui(pi2_over_6, pi2_over_6, 6u, MPFR_RNDN);
        mpc_set_fr(pi2_complex, pi2_over_6, rnd);
        mpc_add(out, inner, pi2_complex, rnd);
        mpc_add(out, out, half_log_sq, rnd);
        mpc_neg(out, out, rnd);
        goto done;
    }

    if (reflect) {
        number_mpc_dilog(inner, one_minus_z, rnd);
        mpc_log(log_z, z, rnd);
        mpc_log(log_one_minus_z, one_minus_z, rnd);
        mpc_mul(log_product, log_z, log_one_minus_z, rnd);
        mpfr_const_pi(pi2_over_6, MPFR_RNDN);
        mpfr_mul(pi2_over_6, pi2_over_6, pi2_over_6, MPFR_RNDN);
        mpfr_div_ui(pi2_over_6, pi2_over_6, 6u, MPFR_RNDN);
        mpc_set_fr(pi2_complex, pi2_over_6, rnd);
        mpc_sub(out, pi2_complex, log_product, rnd);
        mpc_sub(out, out, inner, rnd);
        goto done;
    }

    number_mpc_polylog_series_int(out, 2, z, rnd);

done:
    mpc_clear(pi2_complex);
    mpc_clear(log_product);
    mpc_clear(log_one_minus_z);
    mpc_clear(log_z);
    mpc_clear(one_minus_z);
    mpc_clear(inner);
    mpc_clear(half_log_sq);
    mpc_clear(log_sq);
    mpc_clear(log_neg_z);
    mpc_clear(inv_z);
    mpfr_clears(abs_z, abs_one_minus_z, pi2_over_6, (mpfr_ptr)0);
    return 0;
}

static int number_mpc_polylog_int(mpc_ptr out, int order, mpc_srcptr z, mpc_rnd_t rnd)
{
    mpfr_prec_t precision = mpc_get_prec(out);
    mpfr_t abs_z, cutoff;
    mpc_t denominator;
    int rc = 0;

    if (order < 0)
        return -1;
    if (order == 0) {
        mpc_init2(denominator, precision);
        mpc_ui_sub(denominator, 1u, z, rnd);
        mpc_div(out, z, denominator, rnd);
        mpc_clear(denominator);
        return 0;
    }
    if (order == 1) {
        mpc_init2(denominator, precision);
        mpc_ui_sub(denominator, 1u, z, rnd);
        mpc_log(out, denominator, rnd);
        mpc_neg(out, out, rnd);
        mpc_clear(denominator);
        return 0;
    }
    if (order == 2)
        return number_mpc_dilog(out, z, rnd);

    mpfr_inits2(precision, abs_z, cutoff, (mpfr_ptr)0);
    mpc_abs(abs_z, z, MPFR_RNDN);
    mpfr_set_d(cutoff, 0.95, MPFR_RNDN);
    if (mpfr_cmp(abs_z, cutoff) >= 0) {
        mpc_set_nan(out);
        rc = 0;
    } else {
        rc = number_mpc_polylog_series_int(out, order, z, rnd);
    }
    mpfr_clears(abs_z, cutoff, (mpfr_ptr)0);
    return rc;
}

static number_t number_dilog_real_gt_one(const number_t *number)
{
    number_t *promoted = NULL;
    number_t result = number_invalid();
    size_t precision_bits;
    mpfr_t x, one_minus_x, x_minus_one, li2_one_minus_x, log_x;
    mpfr_t log_x_minus_one, pi, real, imag;
    mpc_t out;

    if (!number)
        return number_invalid();
    precision_bits = num_get_prec_bits(*number);
    if (precision_bits == 0u)
        precision_bits = num_get_default_prec_bits();
    promoted = number_coerce(number, NUMBER_MPFR);
    if (!promoted || number_mpfr_ensure(number_impl(promoted)->value.mpfr, precision_bits) != 0)
        goto done;

    mpfr_inits2((mpfr_prec_t)precision_bits, x, one_minus_x, x_minus_one, li2_one_minus_x, log_x, log_x_minus_one, pi,
                real, imag, (mpfr_ptr)0);
    mpc_init2(out, (mpfr_prec_t)precision_bits);

    mpfr_set(x, number_impl_const(promoted)->value.mpfr->value, MPFR_RNDN);
    mpfr_ui_sub(one_minus_x, 1u, x, MPFR_RNDN);
    mpfr_li2(li2_one_minus_x, one_minus_x, MPFR_RNDN);
    mpfr_sub_ui(x_minus_one, x, 1u, MPFR_RNDN);
    mpfr_log(log_x, x, MPFR_RNDN);
    mpfr_log(log_x_minus_one, x_minus_one, MPFR_RNDN);
    mpfr_const_pi(pi, MPFR_RNDN);

    mpfr_mul(real, pi, pi, MPFR_RNDN);
    mpfr_div_ui(real, real, 6u, MPFR_RNDN);
    mpfr_sub(real, real, li2_one_minus_x, MPFR_RNDN);
    mpfr_mul(log_x_minus_one, log_x_minus_one, log_x, MPFR_RNDN);
    mpfr_sub(real, real, log_x_minus_one, MPFR_RNDN);
    mpfr_mul(imag, pi, log_x, MPFR_RNDN);
    mpfr_neg(imag, imag, MPFR_RNDN);

    mpc_set_fr_fr(out, real, imag, MPC_RNDNN);
    result = number_take_mpc_complex_result(out, precision_bits);

    mpc_clear(out);
    mpfr_clears(x, one_minus_x, x_minus_one, li2_one_minus_x, log_x, log_x_minus_one, pi, real, imag, (mpfr_ptr)0);

done:
    number_box_free(promoted);
    return result;
}

static number_t number_mpc_polylog_number(const number_t *number, int order)
{
    number_t *promoted = NULL;
    number_t result = number_invalid();
    size_t precision_bits;
    mpc_t in, out;

    if (!number)
        return number_invalid();
    promoted = number_coerce(number, NUMBER_COMPLEX);
    if (!promoted)
        return number_invalid();
    precision_bits = num_get_prec_bits(*promoted);
    if (precision_bits == 0u)
        precision_bits = num_get_default_prec_bits();

    mpc_init2(in, (mpfr_prec_t)precision_bits);
    mpc_init2(out, (mpfr_prec_t)precision_bits);
    if (number_complex_get_mpc(in, number_impl_const(promoted)->value.cx, precision_bits) == 0 &&
        number_mpc_polylog_int(out, order, in, MPC_RNDNN) == 0)
        result = number_take_mpc_complex_result(out, precision_bits);

    mpc_clear(out);
    mpc_clear(in);
    number_box_free(promoted);
    return result;
}

static number_t number_mpfr_polylog_number(const number_t *number, int order)
{
    number_t *promoted = NULL;

    if (!number)
        return number_invalid();
    promoted = number_coerce(number, NUMBER_MPFR);
    if (!promoted || number_mpfr_ensure(number_impl(promoted)->value.mpfr, num_get_prec_bits(*promoted)) != 0 ||
        number_mpfr_polylog_int_mut(number_impl(promoted)->value.mpfr->value, order) != 0) {
        number_box_free(promoted);
        return number_invalid();
    }
    return number_take(promoted);
}

static size_t number_max_prec6(const number_t *a, const number_t *b1, const number_t *b2, const number_t *c,
                               const number_t *x, const number_t *y)
{
    const number_t *values[6] = {a, b1, b2, c, x, y};
    size_t precision_bits = 0u;

    for (size_t i = 0u; i < 6u; ++i) {
        size_t candidate = values[i] ? num_get_prec_bits(*values[i]) : 0u;
        if (candidate > precision_bits)
            precision_bits = candidate;
    }
    return precision_bits ? precision_bits : num_get_default_prec_bits();
}

static number_t number_mpfr_appell_F1_number(const number_t *a, const number_t *b1, const number_t *b2,
                                             const number_t *c, const number_t *x, const number_t *y)
{
    number_t *na = NULL;
    number_t *nb1 = NULL;
    number_t *nb2 = NULL;
    number_t *nc = NULL;
    number_t *nx = NULL;
    number_t *ny = NULL;
    size_t precision_bits;

    if (!a || !b1 || !b2 || !c || !x || !y)
        return number_invalid();
    na = number_coerce(a, NUMBER_MPFR);
    nb1 = number_coerce(b1, NUMBER_MPFR);
    nb2 = number_coerce(b2, NUMBER_MPFR);
    nc = number_coerce(c, NUMBER_MPFR);
    nx = number_coerce(x, NUMBER_MPFR);
    ny = number_coerce(y, NUMBER_MPFR);
    if (!na || !nb1 || !nb2 || !nc || !nx || !ny)
        goto fail;

    precision_bits = number_max_prec6(na, nb1, nb2, nc, nx, ny);
    if (number_mpfr_ensure(number_impl(na)->value.mpfr, precision_bits) != 0 ||
        number_mpfr_ensure(number_impl(nb1)->value.mpfr, precision_bits) != 0 ||
        number_mpfr_ensure(number_impl(nb2)->value.mpfr, precision_bits) != 0 ||
        number_mpfr_ensure(number_impl(nc)->value.mpfr, precision_bits) != 0 ||
        number_mpfr_ensure(number_impl(nx)->value.mpfr, precision_bits) != 0 ||
        number_mpfr_ensure(number_impl(ny)->value.mpfr, precision_bits) != 0 ||
        number_mpfr_appell_F1(number_impl(na)->value.mpfr->value, number_impl_const(na)->value.mpfr->value,
                              number_impl_const(nb1)->value.mpfr->value, number_impl_const(nb2)->value.mpfr->value,
                              number_impl_const(nc)->value.mpfr->value, number_impl_const(nx)->value.mpfr->value,
                              number_impl_const(ny)->value.mpfr->value) != 0)
        goto fail;

    number_box_free(nb1);
    number_box_free(nb2);
    number_box_free(nc);
    number_box_free(nx);
    number_box_free(ny);
    return number_take(na);

fail:
    number_box_free(na);
    number_box_free(nb1);
    number_box_free(nb2);
    number_box_free(nc);
    number_box_free(nx);
    number_box_free(ny);
    return number_invalid();
}

static number_t number_mpc_appell_F1_number(const number_t *a, const number_t *b1, const number_t *b2,
                                            const number_t *c, const number_t *x, const number_t *y)
{
    number_t *values[6] = {NULL, NULL, NULL, NULL, NULL, NULL};
    const number_t *inputs[6] = {a, b1, b2, c, x, y};
    mpc_t z[6];
    mpc_t out;
    size_t precision_bits = 0u;
    number_t result = number_invalid();
    bool mpc_initialised = false;

    if (!a || !b1 || !b2 || !c || !x || !y)
        return number_invalid();
    for (size_t i = 0u; i < 6u; ++i) {
        values[i] = number_coerce(inputs[i], NUMBER_COMPLEX);
        if (!values[i])
            goto done;
        if (num_get_prec_bits(*values[i]) > precision_bits)
            precision_bits = num_get_prec_bits(*values[i]);
    }
    if (precision_bits == 0u)
        precision_bits = num_get_default_prec_bits();

    for (size_t i = 0u; i < 6u; ++i)
        mpc_init2(z[i], (mpfr_prec_t)precision_bits);
    mpc_init2(out, (mpfr_prec_t)precision_bits);
    mpc_initialised = true;

    for (size_t i = 0u; i < 6u; ++i) {
        if (number_complex_get_mpc(z[i], number_impl_const(values[i])->value.cx, precision_bits) != 0)
            goto done;
    }
    if (number_mpc_appell_F1(out, z[0], z[1], z[2], z[3], z[4], z[5], MPC_RNDNN) == 0)
        result = number_take_mpc_complex_result(out, precision_bits);

done:
    if (mpc_initialised) {
        mpc_clear(out);
        for (size_t i = 0u; i < 6u; ++i)
            mpc_clear(z[i]);
    }
    for (size_t i = 0u; i < 6u; ++i)
        number_box_free(values[i]);
    return result;
}

/* Evaluate the principal dilogarithm without matching NaN components to finite special values. */
number_t num_dilog(const number_t number)
{
    if (num_is_nan(number)) return NUM_NAN;
    if (!num_is_real(number))
        return number_mpc_polylog_number(&number, 2);
    if (num_gt(number, NUM_ONE))
        return number_dilog_real_gt_one(&number);
    return number_apply_unary_math(number, qf_dilog, qc_dilog, number_mpfr_dilog_mut, number_mpc_dilog);
}



static number_t number_dilog_slope(number_t x)
{
    if (num_is_zero(x)) return number_with_display(NUM_ONE, NUM_DISPLAY_FLOATING);
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_neg(num_div(num_ln(num_sub(NUM_ONE, x)), x)));
}

static bool number_diloginv_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)hi;
    (void)accuracy;
    mpfr_const_pi(temporary, MPFR_RNDN);
    mpfr_sqr(temporary, temporary, MPFR_RNDN);
    mpfr_div_ui(temporary, temporary, 6, MPFR_RNDN);
    if (mpfr_greater_p(y, temporary)) return false;
    if (mpfr_equal_p(y, temporary)) { mpfr_set_ui(x, 1, MPFR_RNDN); *complete = true; }
    else { mpfr_set_si(lo, -1, MPFR_RNDN); mpfr_set(x, y, MPFR_RNDN); }
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t dilog_root = {
    .forward = num_dilog,
    .slope = number_dilog_slope,
    .increasing = true,
    .grow_lower = true,
    .anchor = 0.5,
    .prepare = number_diloginv_prepare,
};

static int number_mpfr_diloginv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &dilog_root);
}

static int number_mpc_diloginv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &dilog_root);
}

static double number_double_diloginv(double y)
{
    return number_root_double(y, NUM_ZERO, &dilog_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_diloginv(number_t y)
{
    return number_apply_root_unary(y, number_double_diloginv, qf_diloginv, qc_diloginv,
                                     number_mpfr_diloginv_mut, number_mpc_diloginv_mut);
}

/* Evaluate the order-two Clausen function at native precision. */
number_t num_clausen2(const number_t theta)
{
    return num_clausen(2ul, theta);
}

static number_t number_clausen_slope(number_t x)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_neg(num_ln(num_mul(num_create_from_long(2), num_sin(num_div(x,
                                                                                      num_create_from_long(2)))))));
}

static bool number_clausen2inv_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)lo;
    (void)accuracy;
    NUM_SCOPE(scope);
    mpfr_const_pi(hi, MPFR_RNDN);
    mpfr_div_ui(hi, hi, 3, MPFR_RNDN);
    number_t maximum = num_clausen2(inverse_real_number(hi));
    if (!inverse_real_copy(temporary, maximum) || mpfr_sgn(y) < 0 || mpfr_greater_p(y, temporary)) return false;
    mpfr_div_ui(x, hi, 2, MPFR_RNDN);
    if (mpfr_zero_p(y)) { mpfr_set_zero(x, 1); *complete = true; }
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t clausen2_root = {
    .forward = num_clausen2,
    .slope = number_clausen_slope,
    .increasing = true,
    .anchor = 0.5,
    .prepare = number_clausen2inv_prepare,
};

static int number_mpfr_clausen2inv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &clausen2_root);
}

static int number_mpc_clausen2inv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &clausen2_root);
}

static double number_double_clausen2inv(double y)
{
    return number_root_double(y, NUM_ZERO, &clausen2_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_clausen2inv(number_t y)
{
    return number_apply_root_unary(y, number_double_clausen2inv, qf_clausen2inv, qc_clausen2inv,
                                     number_mpfr_clausen2inv_mut, number_mpc_clausen2inv_mut);
}

/* Evaluate the order-one polylogarithm using the number's native precision. */
number_t num_polylog1(const number_t number)
{
    if (num_is_nan(number)) return NUM_NAN;
    number_t one_minus_number = num_sub(NUM_ONE, number);
    number_t logarithm = num_log(one_minus_number);
    number_t result = num_neg(logarithm);

    num_destroy(&logarithm);
    num_destroy(&one_minus_number);
    return result;
}

static number_t number_polylog1_slope(number_t x)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_inv(num_sub(NUM_ONE, x)));
}

/* A Taylor sum preserves every component of expm1(-y), including subnormal-sized complex targets. */
static bool inverse_complex_polylog1(mpc_ptr out, mpc_srcptr y, size_t accuracy)
{
    mpfr_prec_t work = mpc_get_prec(out);
    mpfr_t size, bound;
    mpfr_inits2(work, size, bound, (mpfr_ptr)0);
    mpfr_const_pi(bound, MPFR_RNDN);
    mpfr_abs(size, mpc_imagref(y), MPFR_RNDN);
    if (mpfr_greaterequal_p(size, bound)) {
        mpfr_clears(size, bound, (mpfr_ptr)0);
        return false;
    }
    mpc_abs(size, y, MPFR_RNDN);
    bool ok = true;
    if (mpfr_cmp_d(size, 0.5) >= 0) {
        mpc_neg(out, y, MPC_RNDNN);
        mpc_exp(out, out, MPC_RNDNN);
        mpc_ui_sub(out, 1, out, MPC_RNDNN);
    } else {
        mpc_t term, argument;
        mpc_init2(term, work);
        mpc_init2(argument, work);
        mpc_neg(argument, y, MPC_RNDNN);
        mpc_set(term, argument, MPC_RNDNN);
        mpc_set(out, term, MPC_RNDNN);
        ok = false;
        for (size_t n = 2; n < accuracy * 2 + 256; ++n) {
            if (!inverse_checkpoint()) break;
            mpc_mul(term, term, argument, MPC_RNDNN);
            mpc_div_ui(term, term, (unsigned long)n, MPC_RNDNN);
            mpc_add(out, out, term, MPC_RNDNN);
            mpc_abs(size, term, MPFR_RNDN);
            mpc_abs(bound, out, MPFR_RNDN);
            mpfr_mul_2si(bound, bound, -(long)accuracy - 32, MPFR_RNDN);
            if (mpfr_lessequal_p(size, bound)) { ok = true; break; }
        }
        mpc_neg(out, out, MPC_RNDNN);
        mpc_clear(argument);
        mpc_clear(term);
    }
    mpfr_clears(size, bound, (mpfr_ptr)0);
    return ok && inverse_complex_finite(out);
}

static bool number_polylog1inv_real(mpfr_ptr out, mpfr_srcptr y, number_t parameter, size_t accuracy)
{
    (void)parameter;
    (void)accuracy;
    mpfr_neg(out, y, MPFR_RNDN);
    mpfr_expm1(out, out, MPFR_RNDN);
    mpfr_neg(out, out, MPFR_RNDN);
    return mpfr_number_p(out);
}

static const number_root_problem_t polylog1_root = {
    .forward = num_polylog1,
    .slope = number_polylog1_slope,
    .increasing = true,
    .grow_upper = true,
    .anchor = 2.0,
    .real_inverse = number_polylog1inv_real,
    .complex_inverse = inverse_complex_polylog1,
};

static int number_mpfr_polylog1inv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &polylog1_root);
}

static int number_mpc_polylog1inv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &polylog1_root);
}

static double number_double_polylog1inv(double y)
{
    return number_root_double(y, NUM_ZERO, &polylog1_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_polylog1inv(number_t y)
{
    return number_apply_root_unary(y, number_double_polylog1inv, qf_polylog1inv, qc_polylog1inv,
                                     number_mpfr_polylog1inv_mut, number_mpc_polylog1inv_mut);
}

/* Evaluate supported integer-order polylogarithms with explicit NaN propagation. */
number_t num_polylog(const number_t order, const number_t number)
{
    int order_int;

    if (num_is_nan(order) || num_is_nan(number)) return NUM_NAN;
    if (!number_try_get_exact_int(order, &order_int))
        return NUM_NAN;
    if (order_int < 0)
        return NUM_NAN;
    if (order_int == 2)
        return num_dilog(number);
    if (order_int == 1)
        return num_polylog1(number);
    if (!num_is_real(number))
        return number_mpc_polylog_number(&number, order_int);
    if (number_kind_value(&number) == NUMBER_QFLOAT)
        return num_create_from_qfloat(qf_polylog(qf_from_double((double)order_int), number_value_to_qfloat(&number)));
    if (number_kind_value(&number) == NUMBER_QCOMPLEX)
        return num_create_from_qcomplex(
            qc_polylog(qc_make(qf_from_double((double)order_int), QF_ZERO), number_value_to_qcomplex(&number)));
    return number_mpfr_polylog_number(&number, order_int);
}

/* Evaluate the finite logarithmic sum with ordinary number operations. */
number_t num_harmonic_poly(const number_t degree, const number_t argument)
{
    number_t sum = num_clone(NUM_ZERO);
    number_t power = num_clone(argument);
    int integer_degree;

    if (!number_try_get_exact_int(degree, &integer_degree) || integer_degree < 0) {
        num_destroy(&power);
        num_destroy(&sum);
        return NUM_NAN;
    }
    for (int k = 1; k <= integer_degree; ++k) {
        number_t denominator = num_create_from_long((long)k);
        number_t term = num_div(power, denominator);
        number_t next_sum = num_add(sum, term);
        number_t next_power = num_mul(power, argument);

        num_destroy(&denominator);
        num_destroy(&term);
        num_destroy(&sum);
        num_destroy(&power);
        sum = next_sum;
        power = next_power;
        if (k == integer_degree)
            break;
    }
    num_destroy(&power);
    return sum;
}

number_t num_lauricella_F(const number_t a, const number_t *b, const number_t c, const number_t *x,
                          size_t variable_count)
{
    qfloat_t *b_qf = NULL;
    qfloat_t *x_qf = NULL;
    qcomplex_t *b_qc = NULL;
    qcomplex_t *x_qc = NULL;
    bool any_complex = !num_is_real(a) || !num_is_real(c);

    if (variable_count > 0u && (!b || !x))
        return NUM_NAN;
    for (size_t i = 0u; i < variable_count; ++i)
        any_complex = any_complex || !num_is_real(b[i]) || !num_is_real(x[i]);

    if (!any_complex && variable_count == 2u && number_kind_value(&a) != NUMBER_QFLOAT &&
        number_kind_value(&b[0]) != NUMBER_QFLOAT && number_kind_value(&b[1]) != NUMBER_QFLOAT &&
        number_kind_value(&c) != NUMBER_QFLOAT && number_kind_value(&x[0]) != NUMBER_QFLOAT &&
        number_kind_value(&x[1]) != NUMBER_QFLOAT) {
        return number_mpfr_appell_F1_number(&a, &b[0], &b[1], &c, &x[0], &x[1]);
    }

    if (any_complex) {
        if (variable_count == 2u && number_kind_value(&a) != NUMBER_QCOMPLEX &&
            number_kind_value(&b[0]) != NUMBER_QCOMPLEX && number_kind_value(&b[1]) != NUMBER_QCOMPLEX &&
            number_kind_value(&c) != NUMBER_QCOMPLEX && number_kind_value(&x[0]) != NUMBER_QCOMPLEX &&
            number_kind_value(&x[1]) != NUMBER_QCOMPLEX) {
            return number_mpc_appell_F1_number(&a, &b[0], &b[1], &c, &x[0], &x[1]);
        }
        if (variable_count > 0u) {
            b_qc = malloc(variable_count * sizeof(*b_qc));
            x_qc = malloc(variable_count * sizeof(*x_qc));
            if (!b_qc || !x_qc)
                goto complex_failure;
        }
        for (size_t i = 0u; i < variable_count; ++i) {
            b_qc[i] = number_value_to_qcomplex(&b[i]);
            x_qc[i] = number_value_to_qcomplex(&x[i]);
        }
        qcomplex_t result =
            qc_lauricella_F(number_value_to_qcomplex(&a), b_qc, number_value_to_qcomplex(&c), x_qc, variable_count);
        free(x_qc);
        free(b_qc);
        return num_create_from_qcomplex(result);
    }

    if (variable_count > 0u) {
        b_qf = malloc(variable_count * sizeof(*b_qf));
        x_qf = malloc(variable_count * sizeof(*x_qf));
        if (!b_qf || !x_qf)
            goto real_failure;
    }
    for (size_t i = 0u; i < variable_count; ++i) {
        b_qf[i] = number_value_to_qfloat(&b[i]);
        x_qf[i] = number_value_to_qfloat(&x[i]);
    }
    qfloat_t result =
        qf_lauricella_F(number_value_to_qfloat(&a), b_qf, number_value_to_qfloat(&c), x_qf, variable_count);
    free(x_qf);
    free(b_qf);
    return num_create_from_qfloat(result);

complex_failure:
    free(x_qc);
    free(b_qc);
    return NUM_NAN;

real_failure:
    free(x_qf);
    free(b_qf);
    return NUM_NAN;
}

number_t num_legendre_chi(const number_t order, const number_t number)
{
    int order_int;
    number_t canonical_order;
    number_t neg_number;
    number_t pos;
    number_t neg;
    number_t diff;
    number_t out;

    if (!number_try_get_exact_int(order, &order_int))
        return NUM_NAN;
    if (order_int < 0)
        return NUM_NAN;

    number_math_family_t family = number_math_family_value(&number);
    if (order_int >= 2 && (family == NUMBER_MATH_MPFR || family == NUMBER_MATH_COMPLEX)) {
        number_t *promoted = number_coerce(&number, num_is_real(number) ? NUMBER_MPFR : NUMBER_COMPLEX);
        if (!promoted) return number_invalid();
        size_t precision = num_get_prec_bits(*promoted);
        int status = -1;
        if (num_is_real(number)) {
            number_mpfr_t *real = number_impl(promoted)->value.mpfr;
            if (!number_mpfr_ensure(real, precision))
                status = number_mpfr_chi_series(real->value, (unsigned long)order_int, real->value);
            if (!status) return number_take(promoted);
        } else {
            mpc_t input, output;
            mpc_init2(input, (mpfr_prec_t)precision); mpc_init2(output, (mpfr_prec_t)precision);
            number_t result = number_invalid();
            if (!number_complex_get_mpc(input, number_impl_const(promoted)->value.cx, precision)) {
                status = number_mpc_chi_series(output, (unsigned long)order_int, input);
                if (!status) result = number_take_mpc_complex_result(output, precision);
            }
            mpc_clear(input); mpc_clear(output);
            if (!status) { number_box_free(promoted); return result; }
        }
        number_box_free(promoted);
        if (status < 0) return number_invalid();
    }

    canonical_order = num_create_from_long((long)order_int);
    neg_number = num_neg(number);
    pos = num_polylog(canonical_order, number);
    neg = num_polylog(canonical_order, neg_number);
    diff = num_sub(pos, neg);
    out = num_div(diff, NUM_TWO);

    num_destroy(&diff);
    num_destroy(&neg);
    num_destroy(&pos);
    num_destroy(&neg_number);
    num_destroy(&canonical_order);
    return out;
}

/* Refine the established real or complex inverse-gamma branch at the participating precision. */
number_t num_gammainv(const number_t number)
{
    return number_apply_nonreal_complex_unary_or_dispatch(number, NULL, qf_gammainv, qc_gammainv,
                                                          number_mpfr_gammainv_mut, number_mpc_gammainv);
}

static bool number_gammainv_m1_real(mpfr_ptr out, mpfr_srcptr y, number_t parameter, size_t accuracy)
{
    if (!mpfr_number_p(y) || mpfr_sgn(y) <= 0) return false;
    mpfr_t logarithm;
    mpfr_init2(logarithm, mpfr_get_prec(out));
    mpfr_log(logarithm, y, MPFR_RNDN);
    bool ok = inverse_real(out, &lgamma_m1_root, logarithm, parameter, accuracy);
    mpfr_clear(logarithm);
    return ok;
}

static bool number_gammainv_m1_complex(mpc_ptr out, mpc_srcptr y, size_t accuracy)
{
    mpc_t logarithm;
    mpc_init2(logarithm, mpc_get_prec(out));
    mpc_log(logarithm, y, MPC_RNDNN);
    bool ok = inverse_complex_finite(logarithm) &&
              inverse_complex(out, &lgamma_m1_root, logarithm, NUM_ZERO, accuracy);
    mpc_clear(logarithm);
    return ok;
}

static const number_root_problem_t gamma_m1_root = {
    .forward = num_gamma,
    .real_inverse = number_gammainv_m1_real,
    .complex_inverse = number_gammainv_m1_complex,
};

static int number_mpfr_gammainv_m1_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &gamma_m1_root);
}

static int number_mpc_gammainv_m1_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &gamma_m1_root);
}

static double number_double_gammainv_m1(double y)
{
    return number_root_double(y, NUM_ZERO, &gamma_m1_root);
}

/* Recover the smaller positive gamma preimage, with logarithmic residuals at the operand precision. */
number_t num_gammainv_m1(number_t y)
{
    return number_apply_root_unary(y, number_double_gammainv_m1, qf_gammainv_m1, qc_gammainv_m1,
                                    number_mpfr_gammainv_m1_mut, number_mpc_gammainv_m1_mut);
}

static number_t number_error_math(number_t number, number_double_unary_fn fast,
                                  number_qfloat_unary_fn real, number_mpfr_unary_mut_fn mpfr,
                                  number_mpc_complex_unary_mut_fn complex_function)
{
    if (number_math_family_value(&number) == NUMBER_MATH_QCOMPLEX) {
        const number_unary_math_ops_t ops = {.mpc_complex = complex_function};
        return number_apply_unary_mpc_complex(&number, &ops);
    }
    return number_apply_unary_math_with_double(number, fast, real, NULL, mpfr, complex_function);
}

/* Preserve native real and complex precision while evaluating the error function. */
number_t num_erf(const number_t number)
{
    return number_error_math(number, erf, qf_erf, number_mpfr_erf_mut, number_mpc_erf);
}

/* Evaluate complementary values without a fixed-precision complex fallback. */
number_t num_erfc(const number_t number)
{
    return number_error_math(number, erfc, qf_erfc, number_mpfr_erfc_mut, number_mpc_erfc);
}

/* Refine an inverse error-function seed at the selected real or complex precision. */
number_t num_erfinv(const number_t number)
{
    return number_error_math(number, number_double_erfinv, qf_erfinv, number_mpfr_erfinv_mut, number_mpc_erfinv);
}

/* Refine inverse erfc directly and verify its defining residual. */
number_t num_erfcinv(const number_t number)
{
    return number_error_math(number, number_double_erfcinv, qf_erfcinv, number_mpfr_erfcinv_mut, number_mpc_erfcinv);
}

/* Evaluate the principal Lambert branch using the participating real or complex backend. */
number_t num_lambert_W0(const number_t number)
{
    if (num_eq(number, NUM_NEG_INV_E))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_NEG_ONE), NUM_DISPLAY_FLOATING);
    if (number_lambert_W0_requires_complex(&number))
        return number_apply_unary_mpc_complex(&number, &(number_unary_math_ops_t){
            .qcomplex = qc_productlog, .mpc_complex = number_mpc_lambert_W0_mut});
    return number_apply_nonreal_complex_unary_or_dispatch(number, NULL, qf_lambert_W0, qc_productlog,
                                                          number_mpfr_lambert_W0_mut, number_mpc_lambert_W0_mut);
}

/* Preserve arbitrary precision on the lower real branch and its complex continuation. */
number_t num_lambert_Wm1(const number_t number)
{
    if (num_eq(number, NUM_NEG_INV_E))
        return number_with_display(number_const_return_like(&number, NUMBER_CONST_NEG_ONE), NUM_DISPLAY_FLOATING);
    if (number_lambert_Wm1_requires_complex(&number))
        return number_apply_unary_mpc_complex(&number, &(number_unary_math_ops_t){
            .qcomplex = qc_lambert_Wm1, .mpc_complex = number_mpc_lambert_Wm1_mut});
    return number_apply_nonreal_complex_unary_or_dispatch(number, NULL, qf_lambert_Wm1, qc_lambert_Wm1,
                                                          number_mpfr_lambert_Wm1_mut, number_mpc_lambert_Wm1_mut);
}

/* Evaluate a selected integer Lambert branch without converting multiprecision inputs to qcomplex. */
number_t num_lambert_Wn(const number_t branch, const number_t number)
{
    int branch_int;

    if (!number_try_get_exact_int(branch, &branch_int))
        return NUM_NAN;
    if (branch_int == 0)
        return num_lambert_W0(number);
    if (branch_int == -1)
        return num_lambert_Wm1(number);

    number_t *promoted = number_coerce(&number, NUMBER_COMPLEX);
    if (!promoted) return number_invalid();
    size_t bits = num_get_prec_bits(*promoted);
    if (!bits) bits = num_get_default_prec_bits();
    mpc_t input, output;
    mpc_init2(input, (mpfr_prec_t)bits);
    mpc_init2(output, (mpfr_prec_t)bits);
    number_t result = number_invalid();
    if (number_complex_get_mpc(input, number_impl_const(promoted)->value.cx, bits) == 0) {
        number_mpc_lambert_w(output, input, branch_int, MPC_RNDNN);
        result = number_take_mpc_complex_result(output, bits);
    }
    mpc_clear(output);
    mpc_clear(input);
    number_box_free(promoted);
    return result;
}

/* Retain the exact reciprocal-binomial value for positive integer arguments. */
number_t num_beta(const number_t a, const number_t b)
{
    if (num_is_exact(a) && num_is_exact(b)) {
        mpz_t m;
        mpz_t n;
        number_t out = NUM_NAN;

        mpz_inits(m, n, NULL);
        if (number_get_exact_integer_mpz(a, m) && number_get_exact_integer_mpz(b, n) &&
            mpz_sgn(m) > 0 && mpz_sgn(n) > 0) {
            if (mpz_cmp(m, n) > 0)
                mpz_swap(m, n);
            /* With n >= m the denominator is at least 2^(m-1); skip work that must exceed its size budget. */
            if (mpz_fits_ulong_p(m) && mpz_get_ui(m) - 1ul <= num_get_default_prec_bits()) {
                number_mpq_t *value = number_mpq_new();

                if (value) {
                    /* B(m,n) = 1 / (n * C(m+n-1,m-1)); the sum never narrows to a machine integer. */
                    mpz_ptr denominator = mpq_denref(value->value);
                    mpz_add(denominator, m, n);
                    mpz_sub_ui(denominator, denominator, 1ul);
                    mpz_bin_ui(denominator, denominator, mpz_get_ui(m) - 1ul);
                    mpz_mul(denominator, denominator, n);
                    mpz_set_ui(mpq_numref(value->value), 1ul);
                    out = number_take_mpq(value);
                }
            }
        }
        mpz_clears(n, m, NULL);
        if (!num_is_nan(out))
            return number_with_display(out, NUM_DISPLAY_FLOATING);
    }

    return number_apply_binary_math_with_double(a, b, number_double_beta, qf_beta, qc_beta, number_mpfr_beta_mut, NULL);
}

/* Preserve the real fast paths and use the guarded cylinder series for complex values and branch cuts. */
number_t num_bessel_J(const number_t order, const number_t argument)
{
    number_math_family_t family = number_math_family_binary(number_math_family_value(&order),
                                                           number_math_family_value(&argument));
    if (family == NUMBER_MATH_QCOMPLEX || family == NUMBER_MATH_COMPLEX ||
        (num_is_real(argument) && num_lt(argument, NUM_ZERO) && !num_is_integer(order)))
        return number_bessel_J_complex(order, argument);
    return number_apply_binary_math_with_double(order, argument, number_double_bessel_J, qf_bessel_J, NULL,
                                                number_mpfr_bessel_J_mut, NULL);
}

/* Evaluate real or complex Lommel s without narrowing a complex multiprecision operand. */
number_t num_lommel_S(const number_t mu, const number_t nu, const number_t argument)
{
    number_math_family_t family = number_math_family_binary(number_math_family_value(&mu),
        number_math_family_binary(number_math_family_value(&nu), number_math_family_value(&argument)));
    if (family == NUMBER_MATH_QCOMPLEX || family == NUMBER_MATH_COMPLEX) {
        const number_ternary_math_ops_t ops = {.mpc_complex = number_mpc_lommel_S};
        return number_apply_ternary_mpc_complex(&mu, &nu, &argument, NUMBER_COMPLEX, &ops);
    }
    return number_apply_ternary_math_with_double(mu, nu, argument, number_double_lommel_S, qf_lommel_S, NULL,
                                                 number_mpfr_lommel_S_mut, NULL);
}

number_t num_lommel_S_derivative_internal(const number_t mu, const number_t nu, const number_t argument)
{
    number_math_family_t family = number_math_family_binary(number_math_family_value(&mu),
        number_math_family_binary(number_math_family_value(&nu), number_math_family_value(&argument)));
    if (family == NUMBER_MATH_QCOMPLEX || family == NUMBER_MATH_COMPLEX) {
        const number_ternary_math_ops_t ops = {.mpc_complex = number_mpc_lommel_S_derivative};
        return number_apply_ternary_mpc_complex(&mu, &nu, &argument, NUMBER_COMPLEX, &ops);
    }
    return number_apply_ternary_math_with_double(mu, nu, argument, number_double_lommel_S_derivative,
                                                 qf_lommel_S_derivative_internal, NULL,
                                                 number_mpfr_lommel_S_derivative_mut, NULL);
}

number_t num_logbeta(const number_t a, const number_t b)
{
    return number_apply_binary_math_with_double(a, b, number_double_logbeta, qf_logbeta, qc_logbeta,
                                                number_mpfr_logbeta_mut, NULL);
}

static number_t number_binomial_product(number_t upper, unsigned count)
{
    NUM_SCOPE(scope);
    number_t result = num_clone(NUM_ONE);
    computation_t *control = computation_current();
    for (unsigned j = 0; j < count; ++j) {
        if (control && !computation_checkpoint(control, 1))
            return number_scope_result(&scope, NUM_NAN);
        number_t index = num_create_from_long(j), divisor = num_create_from_long(j + 1u);
        number_t factor = num_sub(upper, index), product = num_mul(result, factor);
        number_t next = num_div(product, divisor);
        num_destroy(&product);
        num_destroy(&factor);
        num_destroy(&divisor);
        num_destroy(&index);
        num_destroy(&result);
        result = next;
        if (num_is_zero(result) || !num_is_finite(result))
            break;
    }
    return number_scope_result(&scope, result);
}

/* Preserve exact coefficients and remove gamma poles for integral lower arguments. */
number_t num_binomial(const number_t a, const number_t b)
{
    mpz_t n;
    mpz_t k;
    mpz_t value;
    number_t out = NUM_NAN;

    mpz_init(n);
    mpz_init(k);
    if (number_get_exact_integer_mpz(a, n) && number_get_exact_integer_mpz(b, k) &&
        mpz_sgn(k) >= 0 && mpz_fits_ulong_p(k)) {
        mpz_init(value);
        mpz_bin_ui(value, n, mpz_get_ui(k));
        out = number_from_mpz_value(value);
        mpz_clear(value);
    }
    mpz_clear(k);
    mpz_clear(n);
    if (!num_is_nan(out))
        return out;

    if (num_is_finite(a) && num_is_real(b) && num_is_integer(b) && num_lt(b, NUM_ZERO))
        return NUM_ZERO;
    int count;
    if (num_is_finite(a) && number_try_get_exact_int(b, &count)) {
        if (count == 1)
            return num_clone(a);
        /* Bound the polynomial work; larger orders retain the logarithmic gamma evaluation. */
        if (count <= 4096)
            return number_binomial_product(a, (unsigned)count);
    }

    return number_apply_binary_math_with_double(a, b, number_double_binomial, qf_binomial, qc_binomial,
                                                number_mpfr_binomial_mut, NULL);
}

number_t num_beta_pdf(const number_t x, const number_t a, const number_t b)
{
    return number_apply_ternary_math_with_double(x, a, b, number_double_beta_pdf, qf_beta_pdf, qc_beta_pdf,
                                                 number_mpfr_beta_pdf_mut, NULL);
}

number_t num_logbeta_pdf(const number_t x, const number_t a, const number_t b)
{
    return number_apply_ternary_math_with_double(x, a, b, number_double_logbeta_pdf, qf_logbeta_pdf, qc_logbeta_pdf,
                                                 number_mpfr_logbeta_pdf_mut, NULL);
}

/* Preserve complex working precision in the Gaussian density. */
number_t num_normal_pdf(const number_t number)
{
    return number_error_math(number, number_double_normal_pdf, qf_normal_pdf,
                              number_mpfr_normal_pdf_mut, number_mpc_normal_pdf);
}

static number_t number_normal_pdf_slope(number_t x)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_neg(num_mul(x, num_normal_pdf(x))));
}

static bool number_normal_inverse_real(mpfr_ptr out, mpfr_srcptr y, size_t accuracy, bool logarithmic)
{
    mpfr_t logarithm, rounded_peak;
    mpfr_init2(logarithm, mpfr_get_prec(out));
    mpfr_init2(rounded_peak, (mpfr_prec_t)accuracy);
    mpfr_const_pi(out, MPFR_RNDN);
    mpfr_mul_ui(out, out, 2, MPFR_RNDN);
    mpfr_log(out, out, MPFR_RNDN);
    /* A rounded forward peak represents the zero endpoint, whose inverse is ill-conditioned. */
    mpfr_div_si(logarithm, out, -2, MPFR_RNDN);
    if (!logarithmic) mpfr_exp(logarithm, logarithm, MPFR_RNDN);
    mpfr_set(rounded_peak, logarithm, MPFR_RNDN);
    if (mpfr_equal_p(y, rounded_peak)) {
        mpfr_set_zero(out, 1);
        mpfr_clears(logarithm, rounded_peak, (mpfr_ptr)0);
        return true;
    }
    if (!logarithmic) {
        if (mpfr_sgn(y) <= 0) {
            mpfr_clears(logarithm, rounded_peak, (mpfr_ptr)0);
            return false;
        }
        mpfr_log(logarithm, y, MPFR_RNDN);
    } else mpfr_set(logarithm, y, MPFR_RNDN);
    mpfr_mul_ui(logarithm, logarithm, 2, MPFR_RNDN);
    mpfr_add(out, out, logarithm, MPFR_RNDN);
    mpfr_neg(out, out, MPFR_RNDN);
    bool valid = mpfr_sgn(out) >= 0;
    if (valid) mpfr_sqrt(out, out, MPFR_RNDN);
    mpfr_clears(logarithm, rounded_peak, (mpfr_ptr)0);
    return valid && mpfr_number_p(out);
}

static bool number_normal_pdfinv_real(mpfr_ptr out, mpfr_srcptr y, number_t parameter, size_t accuracy)
{
    (void)parameter;
    return number_normal_inverse_real(out, y, accuracy, false);
}

/* The principal logarithm and square root continue the positive real germ along the same straight target path. */
static bool number_normal_inverse_complex(mpc_ptr out, mpc_srcptr y, bool logarithmic)
{
    mpfr_t constant;
    mpfr_init2(constant, mpc_get_prec(out));
    mpfr_const_pi(constant, MPFR_RNDN);
    mpfr_mul_ui(constant, constant, 2, MPFR_RNDN);
    mpfr_log(constant, constant, MPFR_RNDN);
    if (logarithmic) mpc_set(out, y, MPC_RNDNN);
    else mpc_log(out, y, MPC_RNDNN);
    mpc_mul_ui(out, out, 2, MPC_RNDNN);
    mpfr_add(mpc_realref(out), mpc_realref(out), constant, MPFR_RNDN);
    mpc_neg(out, out, MPC_RNDNN);
    mpc_sqrt(out, out, MPC_RNDNN);
    mpfr_clear(constant);
    return inverse_complex_finite(out);
}

static bool number_normal_pdfinv_complex(mpc_ptr out, mpc_srcptr y, size_t accuracy)
{
    (void)accuracy;
    return number_normal_inverse_complex(out, y, false);
}

static const number_root_problem_t normal_pdf_root = {
    .forward = num_normal_pdf,
    .slope = number_normal_pdf_slope,
    .grow_upper = true,
    .stationary_zero = true,
    .anchor = 2.0,
    .real_inverse = number_normal_pdfinv_real,
    .complex_inverse = number_normal_pdfinv_complex,
};

static int number_mpfr_normal_pdfinv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &normal_pdf_root);
}

static int number_mpc_normal_pdfinv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &normal_pdf_root);
}

static double number_double_normal_pdfinv(double y)
{
    return number_root_double(y, NUM_ZERO, &normal_pdf_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_normal_pdfinv(number_t y)
{
    return number_apply_root_unary(y, number_double_normal_pdfinv, qf_normal_pdfinv, qc_normal_pdfinv,
                                     number_mpfr_normal_pdfinv_mut, number_mpc_normal_pdfinv_mut);
}

/* Evaluate the Gaussian cumulative distribution through complementary error functions. */
number_t num_normal_cdf(const number_t number)
{
    return number_error_math(number, number_double_normal_cdf, qf_normal_cdf,
                              number_mpfr_normal_cdf_mut, number_mpc_normal_cdf);
}

/* Preserve complex working precision in the analytic Gaussian log density. */
number_t num_normal_logpdf(const number_t number)
{
    return number_error_math(number, number_double_normal_logpdf, qf_normal_logpdf,
                              number_mpfr_normal_logpdf_mut, number_mpc_normal_logpdf);
}

static bool number_normal_logpdfinv_real(mpfr_ptr out, mpfr_srcptr y, number_t parameter, size_t accuracy)
{
    (void)parameter;
    return number_normal_inverse_real(out, y, accuracy, true);
}

static bool number_normal_logpdfinv_complex(mpc_ptr out, mpc_srcptr y, size_t accuracy)
{
    (void)accuracy;
    return number_normal_inverse_complex(out, y, true);
}

static const number_root_problem_t normal_logpdf_root = {
    .forward = num_normal_logpdf,
    .slope = num_neg,
    .grow_upper = true,
    .stationary_zero = true,
    .anchor = 2.0,
    .real_inverse = number_normal_logpdfinv_real,
    .complex_inverse = number_normal_logpdfinv_complex,
};

static int number_mpfr_normal_logpdfinv_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &normal_logpdf_root);
}

static int number_mpc_normal_logpdfinv_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &normal_logpdf_root);
}

static double number_double_normal_logpdfinv(double y)
{
    return number_root_double(y, NUM_ZERO, &normal_logpdf_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_normal_logpdfinv(number_t y)
{
    return number_apply_root_unary(y, number_double_normal_logpdfinv, qf_normal_logpdfinv, qc_normal_logpdfinv,
                                     number_mpfr_normal_logpdfinv_mut, number_mpc_normal_logpdfinv_mut);
}

/* Share the principal Lambert implementation and its precision and domain policy. */
number_t num_productlog(const number_t number)
{
    return num_lambert_W0(number);
}

/* Evaluate the lower incomplete gamma with native guarded real or complex arithmetic. */
number_t num_gammainc_lower(const number_t a, const number_t b)
{
    return number_apply_binary_math(a, b, qf_gammainc_lower, qc_gammainc_lower,
                                    number_mpfr_gammainc_lower_mut, number_mpc_gammainc_lower);
}

/* Evaluate the upper incomplete gamma, choosing a guarded complement when appropriate. */
number_t num_gammainc_upper(const number_t a, const number_t b)
{
    return number_apply_binary_math(a, b, qf_gammainc_upper, qc_gammainc_upper,
                                    number_mpfr_gammainc_upper_mut, number_mpc_gammainc_upper);
}

/* Preserve native precision while normalising the lower gamma tail. */
number_t num_gammainc_P(const number_t a, const number_t b)
{
    return number_apply_binary_math(a, b, qf_gammainc_P, qc_gammainc_P,
                                    number_mpfr_gammainc_p_mut, number_mpc_gammainc_p);
}

/* Preserve native precision while normalising the upper gamma tail. */
number_t num_gammainc_Q(const number_t a, const number_t b)
{
    return number_apply_binary_math(a, b, qf_gammainc_Q, qc_gammainc_Q,
                                    number_mpfr_gammainc_q_mut, number_mpc_gammainc_q);
}

number_t num_Ei(const number_t number)
{
    return number_apply_nonreal_complex_unary_or_dispatch(number, NULL, qf_Ei, qc_Ei, number_mpfr_Ei_mut,
                                                          number_mpc_Ei);
}

static number_t number_ei_slope(number_t x)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_div(num_exp(x), x));
}

static bool number_invEi_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)lo;
    (void)hi;
    (void)accuracy;
    (void)complete;
    if (mpfr_sgn(y) < 0) {
        mpfr_const_euler(temporary, MPFR_RNDN);
        mpfr_sub(x, y, temporary, MPFR_RNDN);
        mpfr_exp(x, x, MPFR_RNDN);
    }
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t ei_root = {
    .forward = num_Ei,
    .slope = number_ei_slope,
    .increasing = true,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_invEi_prepare,
};

static int number_mpfr_invEi_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &ei_root);
}

static int number_mpc_invEi_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &ei_root);
}

static double number_double_invEi(double y)
{
    return number_root_double(y, NUM_ZERO, &ei_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_invEi(number_t y)
{
    return number_apply_root_unary(y, number_double_invEi, qf_invEi, qc_invEi,
                                     number_mpfr_invEi_mut, number_mpc_invEi_mut);
}

/* Evaluate Li(x) through the public number operations. */
number_t num_Li(const number_t number)
{
    number_t logarithm = num_log(number);
    number_t result = num_Ei(logarithm);

    num_destroy(&logarithm);
    return result;
}

static number_t number_li_slope(number_t x)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_inv(num_ln(x)));
}

static bool number_invLi_real(mpfr_ptr out, mpfr_srcptr y, number_t parameter, size_t accuracy)
{

    if (!inverse_real(out, &ei_root, y, parameter, accuracy)) return false;
    mpfr_exp(out, out, MPFR_RNDN);
    return mpfr_number_p(out);
}

static const number_root_problem_t Li_root = {
    .forward = num_Li,
    .slope = number_li_slope,
    .increasing = true,
    .grow_upper = true,
    .anchor = 2.0,
    .real_inverse = number_invLi_real,
};

static int number_mpfr_invLi_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &Li_root);
}

static int number_mpc_invLi_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &Li_root);
}

static double number_double_invLi(double y)
{
    return number_root_double(y, NUM_ZERO, &Li_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_invLi(number_t y)
{
    return number_apply_root_unary(y, number_double_invLi, qf_invLi, qc_invLi,
                                     number_mpfr_invLi_mut, number_mpc_invLi_mut);
}

number_t num_E1(const number_t number)
{
    return number_apply_nonreal_complex_unary_or_dispatch(number, NULL, qf_E1, qc_E1, number_mpfr_E1_mut,
                                                          number_mpc_E1);
}

static number_t number_e1_slope(number_t x)
{
    NUM_SCOPE(scope);
    return number_scope_result(&scope, num_neg(num_div(num_exp(num_neg(x)), x)));
}

static bool number_invE1_prepare(mpfr_srcptr y, number_t parameter, mpfr_ptr lo, mpfr_ptr hi,
                                       mpfr_ptr x, mpfr_ptr temporary, size_t accuracy, bool *complete)
{
    (void)parameter;
    (void)lo;
    (void)accuracy;
    (void)complete;
    if (mpfr_sgn(y) <= 0) return false;
    if (mpfr_cmp_ui(y, 1) > 0) {
        mpfr_const_euler(temporary, MPFR_RNDN);
        mpfr_add(x, y, temporary, MPFR_RNDN);
        mpfr_neg(x, x, MPFR_RNDN);
        mpfr_exp(x, x, MPFR_RNDN);
    }
    if (mpfr_cmp_ui(x, 1) > 0) mpfr_mul_ui(hi, x, 2, MPFR_RNDN);
    return mpfr_number_p(x) && mpfr_number_p(hi);
}

static const number_root_problem_t E1_root = {
    .forward = num_E1,
    .slope = number_e1_slope,
    .grow_upper = true,
    .anchor = 2.0,
    .prepare = number_invE1_prepare,
};

static int number_mpfr_invE1_mut(mpfr_t y)
{
    return number_root_mpfr(y, NUM_ZERO, &E1_root);
}

static int number_mpc_invE1_mut(mpc_ptr out, mpc_srcptr y, mpc_rnd_t rnd)
{
    return number_root_mpc(out, y, NUM_ZERO, rnd, &E1_root);
}

static double number_double_invE1(double y)
{
    return number_root_double(y, NUM_ZERO, &E1_root);
}

/* Evaluate the selected inverse with the ordinary scalar backend dispatch. */
number_t num_invE1(number_t y)
{
    return number_apply_root_unary(y, number_double_invE1, qf_invE1, qc_invE1,
                                     number_mpfr_invE1_mut, number_mpc_invE1_mut);
}
