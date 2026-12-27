/**
 * @file numc_beta_density.c
 * @brief Shared principal complex beta densities retaining original coordinates and real or complex shapes.
 *
 * Principal coordinate logarithms and complex shape products share guarded Cartesian work. The
 * existing Beta facade supplies source-preserving analytic normalisation and mathematical zero
 * proofs at an explicit private budget. Existing logarithm bounds propagate through products and
 * normalisation before final endpoint rounding. Other arguments retain independently widened
 * rounded agreement, without implying universal rounding certification. Both shape families share
 * this kernel; public real-support rules and exact polynomial identities remain in the facade.
 */
#include <errno.h>
#include <stdint.h>
#include <stddef.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

typedef struct {
    const numr_t *components;
    const number_t *shapes;
    size_t precision;
    size_t maximum_work;
    bool logarithmic;
    bool real_one[2];
    bool unit[2];
    bool middle;
    bool uniform;
} density_request_t;

enum {
    X_REAL, X_IMAGINARY, A_REAL, A_IMAGINARY, B_REAL, B_IMAGINARY,
    ALPHA_REAL, ALPHA_IMAGINARY, BETA_REAL, BETA_IMAGINARY,
    COMPLEMENT_REAL, COMPLEMENT_IMAGINARY, OFFSET_REAL, NEGATIVE_REAL, LOG_X_REAL, LOG_X_IMAGINARY,
    LOG_COMPLEMENT_REAL, LOG_COMPLEMENT_IMAGINARY, FIRST_REAL, FIRST_IMAGINARY,
    SECOND_REAL, SECOND_IMAGINARY, LOG_BETA_REAL, LOG_BETA_IMAGINARY,
    LOG_DENSITY_REAL, LOG_DENSITY_IMAGINARY, DENSITY_REAL, DENSITY_IMAGINARY, VALUE_COUNT
};

static __int128 maximum(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

/* At n=1,2,3, psi(n+it)-psi(n) is bounded by2*|t| using the convergent
 * reciprocal-square majorant. Our shape segment has |t|<1/8 and its sum has |t|<1/4,
 * hence either shape derivative of log(density) has magnitude below16. Integrating
 * along the original imaginary displacements bounds log-density change by2^(top+5).
 * Here |Log(x)|,|Log(1-x)|<8 and the linear density has magnitude below16. */
int numc_beta_density_near_linear(const numr_t components[6], bool logarithmic, size_t precision,
                                   numc_t **result)
{
    if (!components || !result || !num_precision_valid(precision)) { errno = EINVAL; return -1; }
    if (precision > 63808) return 0;
    const numf_t *coordinate[] = {numr_ordinary_float_borrow(components),
                                numr_ordinary_float_borrow(components + 1)};
    if (!coordinate[0] || !coordinate[1] || numf_classification(coordinate[0]) != NUMF_CLASS_FINITE ||
        numf_classification(coordinate[1]) != NUMF_CLASS_FINITE || numf_top(coordinate[0]) > 2 ||
        numf_top(coordinate[1]) < -3 || numf_top(coordinate[1]) > 2) return 0;
    __int128 imaginary_top = INT64_MIN;
    for (unsigned index = 3; index <= 5; index += 2) {
        if (numr_is_zero(components + index)) continue;
        const numf_t *imaginary = numr_ordinary_float_borrow(components + index);
        if (!imaginary || numf_classification(imaginary) != NUMF_CLASS_FINITE) return 0;
        imaginary_top = maximum(imaginary_top, numf_top(imaginary));
    }
    if (imaginary_top > -(__int128)precision - 8 || imaginary_top == INT64_MIN) return 0;
    if (numr_is_named(components + 2) || numr_is_named(components + 4)) return 0;
    number_t a = numr_borrow_number(components + 2), b = numr_borrow_number(components + 4);
    bool reverse = num_eq(a, NUM_ONE) && num_eq(b, NUM_TWO);
    if (!reverse && !(num_eq(a, NUM_TWO) && num_eq(b, NUM_ONE))) return 0;
    size_t working = precision + (logarithmic ? 64 : 32);
    numf_t *work[2] = {reverse ? numr_complement_work(components, working) :
                               numf_with_precision(coordinate[0], working),
                       numf_scaled(coordinate[1], 1, reverse, working)};
    numf_t *rounded[2] = {0};
    int status = -1;
    if (!work[0] || !work[1]) goto finish;
    work[0] = numf_scaled_take(work[0], 1, false);
    if (!work[0]) goto finish;
    __int128 error = maximum(imaginary_top + 11, -(__int128)working + 5);
    if (logarithmic) {
        numf_t *logarithm[2] = {0};
        __int128 logarithm_error;
        status = numc_logarithm_work_parts(work[0], work[1], working, logarithm, &logarithm_error);
        numf_clear(work, 2);
        work[0] = logarithm[0]; work[1] = logarithm[1];
        if (status <= 0) goto finish;
        error = maximum(imaginary_top + 8, maximum(logarithm_error, -(__int128)working + 8));
    }
    for (unsigned part = 0; part < 2; ++part) {
        status = numf_round_absolute(work[part], error, precision, rounded + part);
        if (status <= 0) goto finish;
    }
    *result = numc_capture_floats(rounded[0], rounded[1]);
    status = *result ? 1 : -1;
finish:
    numf_clear(work, 2); numf_clear(rounded, 2);
    return status;
}

static int density_parts(const density_request_t *request, size_t working, numf_t **rounded)
{
    numf_t *v[VALUE_COUNT] = {0};
    number_t normalisation = {0};
    numc_t *unit_logarithm = NULL;
    int status = -1;
    if (request->uniform) {
        rounded[0] = numf_small(request->logarithmic ? 0 : 1, request->precision);
        rounded[1] = rounded[0] ? numf_small(0, request->precision) : NULL;
        if (rounded[0] && rounded[1]) return 2;
        numf_clear(rounded, 2);
        return -1;
    }
    for (unsigned index = 0; index < 6; ++index) {
        v[index] = numr_float_copy(request->components + index, working + 32);
        if (!v[index]) goto finish;
    }
    for (unsigned index = 0; index < 2; ++index) {
        unsigned original = A_REAL + 2 * index, coefficient = ALPHA_REAL + 2 * index;
        v[coefficient] = numr_complement_work(request->components + original, working + 32);
        if (v[coefficient]) v[coefficient] = numf_scaled_take(v[coefficient], 0, true);
        v[coefficient + 1] = numf_with_precision(v[original + 1], working + 32);
        if (!v[coefficient] || !v[coefficient + 1]) goto finish;
        if (numf_is_zero(v[coefficient]) && !request->real_one[index]) { status = 0; goto finish; }
    }
    v[COMPLEMENT_REAL] = numr_complement_work(request->components, working + 32);
    v[COMPLEMENT_IMAGINARY] = numf_scaled(v[X_IMAGINARY], 0, true, working + 32);
    if (!v[COMPLEMENT_REAL] || !v[COMPLEMENT_IMAGINARY]) goto finish;
    __int128 log_error[2];
    int first_bound = 0;
    if (numf_top(v[COMPLEMENT_REAL]) < -8) {
        v[OFFSET_REAL] = numf_scaled(v[COMPLEMENT_REAL], 0, true, working + 32);
        if (!v[OFFSET_REAL] || !numc_elementary_work_parts(v[OFFSET_REAL], v[X_IMAGINARY], NUMF_LOG1P,
                working, v + LOG_X_REAL, v + LOG_X_IMAGINARY)) goto finish;
    } else {
        first_bound = numc_logarithm_work_parts(v[X_REAL], v[X_IMAGINARY], working,
                                                v + LOG_X_REAL, log_error);
        if (first_bound < 0) goto finish;
    }
    int second_bound = 0;
    if (numf_top(v[X_REAL]) < -8) {
        v[NEGATIVE_REAL] = numf_scaled(v[X_REAL], 0, true, working + 32);
        if (!v[NEGATIVE_REAL] || !numc_elementary_work_parts(v[NEGATIVE_REAL], v[COMPLEMENT_IMAGINARY],
                NUMF_LOG1P, working, v + LOG_COMPLEMENT_REAL, v + LOG_COMPLEMENT_IMAGINARY)) goto finish;
    } else second_bound = numc_logarithm_work_parts(v[COMPLEMENT_REAL], v[COMPLEMENT_IMAGINARY], working,
                                                    v + LOG_COMPLEMENT_REAL, log_error + 1);
    if (second_bound < 0) goto finish;
    const numf_t *alpha[] = {v[ALPHA_REAL], v[ALPHA_IMAGINARY]};
    const numf_t *beta[] = {v[BETA_REAL], v[BETA_IMAGINARY]};
    const numf_t *log_x[] = {v[LOG_X_REAL], v[LOG_X_IMAGINARY]};
    const numf_t *log_complement[] = {v[LOG_COMPLEMENT_REAL], v[LOG_COMPLEMENT_IMAGINARY]};
    if (!numc_product_work_parts(alpha, log_x, working, v + FIRST_REAL) ||
        !numc_product_work_parts(beta, log_complement, working, v + SECOND_REAL))
        goto finish;
    unsigned proved_zeros = 0;
    bool unit_shape = request->unit[0] || request->unit[1];
    unsigned other = request->unit[0] ? B_REAL : A_REAL;
    const numc_t *pair = NULL;
    numr_t real_normalisation = {0}, zero = num_real_borrow(NUM_ZERO);
    bool complex_normalisation = false;
    if (unit_shape) {
        if (request->logarithmic) {
            numc_t *original = numc_create(request->components + other, request->components + other + 1);
            unit_logarithm = original ? numc_elementary(original, NUMF_LOG, working + 32) : NULL;
            numc_free(original);
            if (!unit_logarithm) goto finish;
            pair = unit_logarithm;
            complex_normalisation = true;
        }
    } else {
        normalisation = num_logbeta_work(request->shapes[0], request->shapes[1], working + 32, &proved_zeros);
        if (!num_is_valid(normalisation)) goto finish;
        const number_backend_t *backend = num_backend_of(&normalisation);
        complex_normalisation = backend->kind == NUMBER_COMPLEX;
        pair = complex_normalisation ? num_payload(&normalisation) : NULL;
        if (!complex_normalisation) real_normalisation = num_real_borrow(normalisation);
    }
    for (unsigned part = 0; part < 2; ++part) {
        const numr_t *component = complex_normalisation ? numc_component(pair, part) :
                                                          (part ? &zero : &real_normalisation);
        v[LOG_BETA_REAL + part] = unit_shape && !request->logarithmic ? numf_small(0, working + 32) :
                                                                 numr_float_copy(component, working + 32);
        if (unit_shape && request->logarithmic && v[LOG_BETA_REAL + part])
            v[LOG_BETA_REAL + part] = numf_scaled_take(v[LOG_BETA_REAL + part], 0, true);
        v[LOG_DENSITY_REAL + part] = numf_binary(v[FIRST_REAL + part], v[SECOND_REAL + part],
                                                  NUMF_ADD, working);
        if (!v[LOG_BETA_REAL + part] || !v[LOG_DENSITY_REAL + part] ||
            !numf_replace(v + LOG_DENSITY_REAL + part,
                numf_binary(v[LOG_DENSITY_REAL + part], v[LOG_BETA_REAL + part], NUMF_SUBTRACT, working)))
            goto finish;
    }
    bool real_result = request->middle && (proved_zeros & 4) && (!request->logarithmic || (proved_zeros & 2));
    bool bounded = first_bound && second_bound && (proved_zeros & 8);
    __int128 error = INT64_MIN;
    if (bounded) {
        /* A Cartesian product has two scalar terms. Propagating the shared logarithm radius
         * through each coefficient costs fewer than eight such radii. Four product/sum roundings
         * and the q+32-bit coefficient captures fit below32 working ulps of their largest term.
         * The already enclosed normalisation is correctly rounded at q+32, adding one such ulp. */
        __int128 peak = INT64_MIN;
        for (unsigned index = 0; index < 2; ++index) {
            unsigned coefficient = ALPHA_REAL + 2 * index;
            __int128 top = maximum(numf_top(v[coefficient]), numf_top(v[coefficient + 1]));
            error = maximum(error, top + log_error[index] + 5);
        }
        for (unsigned index = FIRST_REAL; index <= SECOND_IMAGINARY; ++index)
            peak = maximum(peak, numf_top(v[index]));
        error = maximum(error, peak - working + 5);
        __int128 normalisation_top = maximum(numf_top(v[LOG_BETA_REAL]), numf_top(v[LOG_BETA_IMAGINARY]));
        error = maximum(error, normalisation_top - working - 30);
        error = maximum(error, maximum(peak, normalisation_top) - working + 5);
    }
    unsigned result = LOG_DENSITY_REAL;
    if (!request->logarithmic) {
        if (bounded && error >= -3) { status = 0; goto finish; }
        if (!numc_elementary_work_parts(v[LOG_DENSITY_REAL], v[LOG_DENSITY_IMAGINARY], NUMF_EXP, working,
                                         v + DENSITY_REAL, v + DENSITY_IMAGINARY)) goto finish;
        if (unit_shape) {
            /* Keep the unit-shape normalising factor outside the exponential. A pure imaginary
             * factor must not turn an accurately retained tiny phase into pi/2 cancellation. */
            const numf_t *numerator[] = {v[DENSITY_REAL], v[DENSITY_IMAGINARY]};
            const numf_t *factor[] = {v[other], v[other + 1]};
            numf_t *product[2] = {0};
            if (!numc_product_work_parts(numerator, factor, working, product)) goto finish;
            numf_clear(v + DENSITY_REAL, 2);
            v[DENSITY_REAL] = product[0]; v[DENSITY_IMAGINARY] = product[1];
        }
        result = DENSITY_REAL;
        if (bounded) {
            __int128 output_top = maximum(numf_top(v[DENSITY_REAL]), numf_top(v[DENSITY_IMAGINARY]));
            __int128 argument_top = maximum(0, maximum(numf_top(v[LOG_DENSITY_REAL]),
                                                       numf_top(v[LOG_DENSITY_IMAGINARY])));
            unsigned bits = 64u - (unsigned)__builtin_clzll(working);
            error = maximum(error + output_top + 8, output_top + argument_top - working + 24 + bits);
        }
    }
    for (unsigned part = 0; part < 2; ++part) {
        if (part && real_result) rounded[part] = numf_small(0, request->precision);
        else if (bounded) {
            int state = numf_round_absolute(v[result + part], error + 2, request->precision, rounded + part);
            if (state < 1) { status = state; goto finish; }
        }
        else if (numf_is_zero(v[result + part])) { status = 0; goto finish; }
        else rounded[part] = numf_with_precision(v[result + part], request->precision);
        if (!rounded[part]) goto finish;
    }
    status = bounded ? 2 : 1;
finish:
    numc_free(unit_logarithm);
    num_destroy(&normalisation);
    numf_clear(v, VALUE_COUNT);
    if (status < 1) numf_clear(rounded, 2);
    return status;
}

static void *density_workspace(void *context)
{
    const density_request_t *request = context;
    numf_t *previous[2] = {0};
    numc_t *result = NULL;
    for (size_t extra = 96; extra <= 32768 && request->precision <= request->maximum_work - extra; extra *= 2) {
        numf_t *rounded[2] = {0};
        int status = density_parts(request, request->precision + extra, rounded);
        if (status < 0) break;
        bool accepted = status == 2 || (status == 1 && numf_same_rounding(previous[0], rounded[0]) &&
                                                       numf_same_rounding(previous[1], rounded[1]));
        numf_clear(previous, 2);
        if (accepted) {
            result = numc_capture_floats(rounded[0], rounded[1]);
            numf_clear(rounded, 2);
            break;
        }
        previous[0] = rounded[0]; previous[1] = rounded[1];
        errno = ERANGE;
    }
    numf_clear(previous, 2);
    return result;
}

/* Original shape envelopes remain borrowed until the complete independent Cartesian parent is published. */
numc_t *numc_beta_density_general(const numr_t components[6], const number_t shapes[2],
                                  bool logarithmic, size_t precision)
{
    if (!components || !shapes || !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    bool real_shapes = numr_is_zero(components + 3) && numr_is_zero(components + 5);
    if (precision > (real_shapes ? 63808u : 63552u)) { errno = ERANGE; return NULL; }
    density_request_t request = {.components = components, .shapes = shapes, .precision = precision,
                                  .maximum_work = real_shapes ? 63904 : 63648, .logarithmic = logarithmic};
    for (unsigned index = 0; index < 6; ++index)
        if (numr_kind(components + index) == NUMR_INVALID) { errno = EINVAL; return NULL; }
    for (unsigned index = 0; index < 2; ++index) {
        request.real_one[index] = !numr_is_named(components + 2 + 2 * index) &&
            num_eq(numr_borrow_number(components + 2 + 2 * index), NUM_ONE);
        request.unit[index] = request.real_one[index] && numr_is_zero(components + 3 + 2 * index);
    }
    request.middle = !numr_is_named(components) && num_eq(numr_borrow_number(components), NUM_HALF);
    request.uniform = request.unit[0] && request.unit[1];
    return numf_workspace_run(density_workspace, &request);
}

/* Positive real shapes lend their original envelopes to the same principal complex-coordinate kernel. */
numc_t *numc_beta_density(const numc_t *source, const numr_t shapes[2], bool logarithmic, size_t precision)
{
    if (!source || !shapes || !numr_kind(shapes) || !numr_kind(shapes + 1) ||
        !num_precision_valid(precision)) { errno = EINVAL; return NULL; }
    if (numc_is_real(source) || numr_sign(shapes) <= 0 || numr_sign(shapes + 1) <= 0) {
        errno = EDOM;
        return NULL;
    }
    numr_t zero = num_real_borrow(NUM_ZERO);
    numr_t components[] = {*numc_component(source, NUMC_REAL), *numc_component(source, NUMC_IMAGINARY),
                           shapes[0], zero, shapes[1], zero};
    const number_t originals[] = {numr_borrow_number(shapes), numr_borrow_number(shapes + 1)};
    return numc_beta_density_general(components, originals, logarithmic, precision);
}
