/**
 * @file number_clausen.c
 * @brief Public forward and selected-inverse Clausen dispatch retaining original independent components.
 *
 * The real finite family owns periodic reduction, stable endpoint work and exact named zero
 * identities. The complex family owns holomorphic continuation and vertical cuts. This coordinator
 * publishes one final owner at effective source precision without exposing concrete representations
 * or evaluating a real-only source through complex arithmetic. Forward and selected-inverse entries
 * share representation dispatch while retaining their distinct zero-side and domain policies. Explicit
 * forward orders reuse the finite and Cartesian coefficient families; no reference engine supplies results.
 */
#include <errno.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS
#include "number_clausen.h"

typedef struct {
    numf_t *(*real)(unsigned long, const numr_t *, size_t);
    numc_t *(*cartesian)(unsigned long, const numc_t *, size_t);
    bool preserve_zero_side;
} operation_t;

/* Adapt the selected inverse's fixed order to the common representation/lifetime dispatcher. */
static numf_t *inverse_real(unsigned long order, const numr_t *source, size_t precision)
{
    (void)order;
    return numf_clausen2_inverse(source, precision);
}

static numc_t *inverse_cartesian(unsigned long order, const numc_t *source, size_t precision)
{
    (void)order;
    return numc_clausen2_inverse(source, precision);
}

static const operation_t operations[] = {
    [0] = {numf_clausen_order, numc_clausen_order, true},
    [1] = {inverse_real,      inverse_cartesian,  false},
};

static number_t apply(const number_t theta, unsigned operation, unsigned long order)
{
    const number_backend_t *backend = num_backend_of(&theta);
    if (!backend || !order) {
        errno = EINVAL;
        return (number_t){0};
    }
    const operation_t *selected = operations + operation;
    size_t precision = num_get_effective_prec_bits(theta);
    if (backend->kind != NUMBER_COMPLEX) {
        numr_t source = num_real_borrow(theta);
        return num_float_publish(selected->real(order, &source, precision));
    }
    const numc_t *source = num_payload(&theta);
    if (!numc_is_real(source))
        return num_complex_publish(selected->cartesian(order, source, precision));
    numf_t *real = selected->real(order, numc_component(source, NUMC_REAL), precision);
    numf_t *zero = real ? numf_scaled_take(numf_small(0, precision), 0,
                                          selected->preserve_zero_side &&
                                          numr_signbit(numc_component(source, NUMC_IMAGINARY))) : NULL;
    numc_t *result = zero ? numc_capture_floats(real, zero) : NULL;
    numf_free(real);
    numf_free(zero);
    return num_complex_publish(result);
}

/* Select real or holomorphic Clausen work without rounding original source coordinates first. */
number_t num_clausen2(const number_t theta)
{
    return apply(theta, 0, 2);
}

/* Select an explicit integer order through the same original-source representation dispatcher. */
number_t num_clausen(unsigned long order, const number_t theta)
{
    return apply(theta, 0, order);
}

/* Select the increasing real inverse or its certified Cartesian continuation at source precision. */
number_t num_clausen2inv(const number_t source)
{
    return apply(source, 1, 2);
}
