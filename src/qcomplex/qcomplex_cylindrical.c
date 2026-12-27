/**
 * @file qcomplex_cylindrical.c
 * @brief Complex double-double adapters for Bessel and Struve functions.
 *
 * Groups Bessel J/I/K/Y, Lommel s and Struve H/L entry points that use guarded number-layer kernels. Each adapter
 * preserves its existing domain checks, conversion, rounding and numeric-scope cleanup. The numerical kernels
 * remain in the number module; this file does not introduce another special-function implementation.
 */

#include "number-t.h"

/* These entry points define an exactly negative real argument on the upper bank, regardless of zero sign. */
static qcomplex_t upper_axis_argument(qcomplex_t argument)
{
    if (qf_eq(argument.im, QF_ZERO))
        argument.im = QF_ZERO;
    return argument;
}

/* Round guarded principal Bessel J to complex double-double precision. */
qcomplex_t qc_bessel_J(qcomplex_t order, qcomplex_t argument)
{
    NUM_SCOPE(scope);
    number_t value = num_bessel_J(num_create_from_qcomplex(order),
                                num_create_from_qcomplex(upper_axis_argument(argument)));
    return num_is_finite(value) ? qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value))) : QC_NAN;
}

/* Round the principal complex Lommel series to double-double precision. */
qcomplex_t qc_lommel_S(qcomplex_t mu, qcomplex_t nu, qcomplex_t argument)
{
    NUM_SCOPE(scope);
    number_t value = num_lommel_S(num_create_from_qcomplex(mu), num_create_from_qcomplex(nu),
                                  num_create_from_qcomplex(upper_axis_argument(argument)));
    return num_is_finite(value) ? qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value))) : QC_NAN;
}

/* Round principal modified Bessel I to complex double-double precision. */
qcomplex_t qc_bessel_I(qcomplex_t order, qcomplex_t argument)
{
    NUM_SCOPE(scope);
    number_t value = num_bessel_I(num_create_from_qcomplex(order),
                                num_create_from_qcomplex(upper_axis_argument(argument)));
    if (num_is_nan(value))
        return QC_NAN;
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Round the principal complex modified Bessel K after guarded evaluation. */
qcomplex_t qc_bessel_K(qcomplex_t order, qcomplex_t argument)
{
    NUM_SCOPE(scope);
    number_t value = num_bessel_K(num_create_from_qcomplex(order), num_create_from_qcomplex(argument));
    qcomplex_t result = qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
    num_destroy(&value);
    return result;
}

/* Round the native principal Bessel Y value to complex double-double precision. */
qcomplex_t qc_bessel_Y(qcomplex_t order, qcomplex_t argument)
{
    NUM_SCOPE(scope);
    number_t value = num_bessel_Y(num_create_from_qcomplex(order),
                                num_create_from_qcomplex(upper_axis_argument(argument)));
    qcomplex_t result = num_is_nan(value) ? QC_NAN :
                        qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));

    num_destroy(&value);
    return result;
}

/* Round principal ordinary Struve H to complex double-double precision. */
qcomplex_t qc_struve_H(qcomplex_t order, qcomplex_t argument)
{
    NUM_SCOPE(scope);
    number_t value = num_struve_H(num_create_from_qcomplex(order),
                                num_create_from_qcomplex(upper_axis_argument(argument)));
    if (num_is_nan(value))
        return QC_NAN;
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}

/* Round the guarded principal modified Struve L to complex double-double precision. */
qcomplex_t qc_struve_L(qcomplex_t order, qcomplex_t argument)
{
    NUM_SCOPE(scope);
    number_t value = num_struve_L(num_create_from_qcomplex(order),
                                num_create_from_qcomplex(upper_axis_argument(argument)));
    if (num_is_nan(value))
        return QC_NAN;
    return qc_make(num_to_qfloat(num_real_part(value)), num_to_qfloat(num_imag_part(value)));
}
