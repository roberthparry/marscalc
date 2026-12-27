/**
 * @file number_lambert.c
 * @brief Public real Lambert branches, principal germ and selected complex continuations.
 *
 * The numerical facade recognises exact named -1/e and principal W(e) before floating capture. Numr
 * supplies original real-only operands to the native Numf enclosure solver. Non-axis Cartesian
 * principal targets in the bounded one-eighth rectangle use the Numc disk/residual solver.
 * The selected branch frontend additionally covers finite Cartesian targets and axes using a
 * native local root disk and disjoint phase windows. Signed zeros and named axial identities are
 * handled before numerical continuation. Logarithmic seeds preserve targets outside binary64's range;
 * local root disks and phase windows must settle before a numerical result is returned.
 * Inputs and precision defaults are unchanged, and completed results follow normal Number scopes.
 */
#include <errno.h>

#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

static number_t known_branch(number_t source, const number_backend_t *backend, bool lower)
{
    if (backend->kind == NUMBER_COMPLEX) {
        if (!lower) {
            const numc_t *value = num_payload(&source);
            return num_complex_publish(numc_lambert_principal(numc_component(value, NUMC_REAL),
                numc_component(value, NUMC_IMAGINARY), num_get_effective_prec_bits(source)));
        }
        errno = EDOM;
        return (number_t){0};
    }
    numf_constant_t identity;
    if (backend->kind == NUMBER_FLOAT && numf_constant_identity(num_payload(&source), &identity)) {
        if (identity == NUMF_CONST_NEG_INV_E)
            return num_clone(NUM_NEG_ONE);
        if (!lower && identity == NUMF_CONST_E)
            return num_clone(NUM_ONE);
    }
    numr_t real = num_real_borrow(source);
    if (!lower && numr_is_zero(&real)) {
        numf_t *zero = numf_small(0, num_get_effective_prec_bits(source));
        return num_float_publish(numf_scaled_take(zero, 0, numr_signbit(&real)));
    }
    return num_float_publish(numf_lambert_w(&real, lower, num_get_effective_prec_bits(source)));
}

static int named_identity(const numr_t *source, numf_constant_t *identity)
{
    if (!numr_is_named(source))
        return 0;
    numf_t *owned = NULL;
    const numf_t *value = numr_float_operand(source, 1, &owned);
    int status = value ? numf_constant_identity(value, identity) : -1;
    numf_free(owned);
    return status;
}

static number_t axial_result(const numr_t *real, const numr_t *imaginary, int branch, size_t precision)
{
    bool lower_side = numr_signbit(imaginary);
    bool principal = branch == 0;
    bool decreasing = numr_sign(real) < 0 &&
        ((branch == -1 && !lower_side) || (branch == 1 && lower_side));
    if (!principal && !decreasing) {
        errno = EDOM;
        return (number_t){0};
    }
    numf_constant_t identity;
    int named = named_identity(real, &identity);
    if (named < 0)
        return (number_t){0};
    numf_t *r = NULL, *i = NULL;
    if (named && identity == NUMF_CONST_NEG_PI_2) {
        r = numf_small(0, precision);
        bool negative = principal ? lower_side : branch == -1;
        i = r ? numf_constant_work(negative ? NUMF_CONST_NEG_PI_2 : NUMF_CONST_PI_2, precision) : NULL;
    } else {
        if (named && identity == NUMF_CONST_NEG_INV_E)
            r = numf_small(-1, precision);
        else if (named && principal && identity == NUMF_CONST_E)
            r = numf_small(1, precision);
        else
            r = numf_lambert_w(real, decreasing, precision);
        i = r ? numf_small(0, precision) : NULL;
        if (i)
            i = numf_scaled_take(i, 0, lower_side != decreasing);
    }
    numc_t *value = r && i ? numc_capture_floats(r, i) : NULL;
    numf_free(r);
    numf_free(i);
    return num_complex_publish(value);
}

static number_t selected_branch(number_t source, int branch)
{
    if (!number_work_poll())
        return (number_t){0};
    const number_backend_t *backend = num_backend_of(&source);
    if (!backend) {
        errno = EINVAL;
        return (number_t){0};
    }
    if ((backend->kind != NUMBER_COMPLEX && (branch == 0 || branch == -1)) ||
        (backend->kind == NUMBER_COMPLEX && branch == 0)) {
        number_t known = known_branch(source, backend, branch == -1);
        if (num_is_valid(known) || errno != EDOM)
            return known;
    }
    numr_t scalar, zero = num_real_borrow(NUM_ZERO);
    const numr_t *real, *imaginary;
    if (backend->kind == NUMBER_COMPLEX) {
        const numc_t *value = num_payload(&source);
        real = numc_component(value, NUMC_REAL);
        imaginary = numc_component(value, NUMC_IMAGINARY);
    } else {
        scalar = num_real_borrow(source);
        real = &scalar;
        imaginary = &zero;
    }
    if (numr_is_zero(real) && numr_is_zero(imaginary)) {
        if (!branch)
            return num_clone(source);
        errno = EDOM;
        return (number_t){0};
    }
    size_t precision = num_get_effective_prec_bits(source);
    if (numr_is_zero(imaginary)) {
        number_t axial = axial_result(real, imaginary, branch, precision);
        if (num_is_valid(axial) || errno != EDOM)
            return axial;
    }
    return num_complex_publish(numc_lambert_branch(real, imaginary, branch, precision));
}

/* Principal real identities and bounded complex continuation share the integer-selected root policy. */
number_t num_lambert_W0(const number_t source)
{
    return selected_branch(source, 0);
}

/* Preserve the decreasing real branch and continue its minus-one complex branch through the same selector. */
number_t num_lambert_Wm1(const number_t source)
{
    return selected_branch(source, -1);
}

/* Product log shares the principal operation, including its wider bounded Cartesian domain. */
number_t num_productlog(const number_t source)
{
    return selected_branch(source, 0);
}

/* Validate the integer label without changing source precision before shared native continuation. */
number_t num_lambert_Wn(const number_t label, const number_t source)
{
    int branch;
    if (!num_int_argument(label, &branch))
        return (number_t){0};
    return selected_branch(source, branch);
}
